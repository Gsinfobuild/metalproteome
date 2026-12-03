"""Package completed runs and verify every archived payload."""

from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import re
from tempfile import NamedTemporaryFile
from zipfile import ZIP_DEFLATED, ZipFile


CHUNK_SIZE = 1024 * 1024
FOLDERS = ("report", "tables", "sequences", "statistics", "figures", "provenance")


def hash_stream(source, destination=None) -> tuple[str, int]:
    digest = sha256()
    size = 0
    while chunk := source.read(CHUNK_SIZE):
        digest.update(chunk)
        size += len(chunk)
        if destination is not None:
            destination.write(chunk)
    return digest.hexdigest(), size


def valid_name(name: str) -> bool:
    parts = PurePosixPath(name).parts
    return bool(parts) and name == "/".join(parts) and not any(
        part in (".", "..", "/") or re.search(r'[<>:"\\|?*\x00-\x1f]', part)
        for part in parts
    )


def bundle_paths(run_dir: Path):
    yield run_dir / "README.txt"
    for name in FOLDERS:
        directory = run_dir / name
        if not directory.is_dir() or directory.is_symlink():
            raise ValueError(f"Completed run is missing the {name} directory.")
        yield from sorted(path for path in directory.rglob("*") if path.is_file() or path.is_symlink())


def export_bundle(run_dir: Path, destination: Path) -> Path:
    status_path = run_dir / "provenance" / "run.json"
    status = json.loads(status_path.read_text(encoding="utf-8"))
    if status.get("status") != "complete":
        raise ValueError("Export requires a completed run.")
    paths = list(bundle_paths(run_dir))
    if destination.resolve() in {path.resolve() for path in paths}:
        raise ValueError("ZIP destination overlaps a result file.")

    destination.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=destination.parent, suffix=".tmp", delete=False) as temporary:
        temp_path = Path(temporary.name)
    try:
        manifest = {"schema_version": 1, "status": status["status"], "files": []}
        with ZipFile(temp_path, mode="w", compression=ZIP_DEFLATED, allowZip64=True) as archive:
            for path in paths:
                relative = path.relative_to(run_dir)
                name = relative.as_posix()
                if not valid_name(name) or any((run_dir / parent).is_symlink() for parent in (relative, *relative.parents)):
                    raise ValueError(f"Unsafe result path {name!r}.")
                with path.open("rb") as source, archive.open(name, "w", force_zip64=True) as target:
                    digest, size = hash_stream(source, target)
                manifest["files"].append({"path": name, "sha256": digest, "bytes": size})
            payload = json.dumps(manifest, indent=2).encode("utf-8")
            archive.writestr("manifest.json", payload)
            checksums = [f"{item['sha256']}  {item['path']}" for item in manifest["files"]]
            checksums.append(f"{sha256(payload).hexdigest()}  manifest.json")
            archive.writestr("checksums.sha256", "\n".join(checksums) + "\n")
        verify_bundle(temp_path)
        temp_path.replace(destination)
    finally:
        temp_path.unlink(missing_ok=True)
    return destination


def verify_bundle(path: Path) -> dict:
    with ZipFile(path) as archive:
        members = archive.namelist()
        if len(members) != len({name.casefold() for name in members}) or not all(map(valid_name, members)):
            raise ValueError("Archive contains unsafe or duplicate paths.")
        if not {"manifest.json", "checksums.sha256"} <= set(members):
            raise ValueError("Archive is missing its manifest or checksums.")
        payload = archive.read("manifest.json")
        manifest = json.loads(payload)
        if not isinstance(manifest, dict) or manifest.get("schema_version") != 1 or manifest.get("status") != "complete":
            raise ValueError("Unsupported manifest schema or run status.")
        records = manifest.get("files")
        if not isinstance(records, list) or not records:
            raise ValueError("Manifest contains no payload records.")

        expected = {"manifest.json": sha256(payload).hexdigest()}
        payload_members = set(members) - {"manifest.json", "checksums.sha256"}
        for record in records:
            name = record.get("path") if isinstance(record, dict) else None
            if not isinstance(name, str) or name not in payload_members or name in expected:
                raise ValueError("Manifest contains an invalid or duplicate file entry.")
            digest = record.get("sha256")
            size = record.get("bytes")
            if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest) or type(size) is not int:
                raise ValueError(f"Invalid file metadata for {name!r}.")
            expected[name] = digest
            info = archive.getinfo(name)
            if info.file_size != size:
                raise ValueError(f"Size mismatch for {name!r}.")
            with archive.open(info) as source:
                actual, _ = hash_stream(source)
            if actual != digest:
                raise ValueError(f"SHA-256 mismatch for {name!r}.")

        if payload_members != set(expected) - {"manifest.json"}:
            raise ValueError("Archive has files absent from the manifest.")
        actual_checksums = archive.read("checksums.sha256").decode("utf-8").splitlines()
        expected_checksums = [f"{digest}  {name}" for name, digest in expected.items()]
        if sorted(actual_checksums) != sorted(expected_checksums):
            raise ValueError("Checksum inventory does not match the manifest.")
        return manifest
