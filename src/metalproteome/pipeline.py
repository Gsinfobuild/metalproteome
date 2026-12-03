"""Run analysis with a single, atomic result publication step."""

from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version
from io import StringIO
import json
from pathlib import Path
from platform import python_version
from tempfile import TemporaryDirectory

from .bundle import export_bundle
from .core import IONS, Analysis, analyze
from .report import write_results


def run(fasta: Path, output: Path, profile: str, evidence: Path | None = None,
        annotations: Path | None = None) -> tuple[Analysis, Path]:
    if output.exists():
        raise ValueError(f"Output already exists: {output}. Use a new run directory.")
    inputs = {}

    def load(path: Path | None, kind: str) -> StringIO | None:
        if path is None:
            return None
        data = path.read_bytes()
        inputs[kind] = {"name": path.name, "sha256": sha256(data).hexdigest(), "bytes": len(data)}
        return StringIO(data.decode("utf-8-sig"), newline=None)

    fasta_text = load(fasta, "fasta")
    analysis = analyze(fasta_text, profile, load(evidence, "evidence"), load(annotations, "annotations"))
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent, prefix=".metalproteome-") as temporary:
        staged = Path(temporary) / "run"
        staged.mkdir()
        write_results(staged, analysis)
        provenance = staged / "provenance"
        provenance.mkdir()
        run_record = {
            "status": "complete",
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "profile": profile,
            "configured_ions": list(IONS),
            "inputs": inputs,
            "versions": {"python": python_version(), **{package: version(package)
                         for package in ("metalproteome", "matplotlib", "openpyxl")}},
            "stages": {
                "plant_motif_screen": "complete" if profile == "plant" else "not_applicable",
                "site_import": "complete" if evidence is not None else "no_input",
                "annotation_import": "complete" if annotations is not None else "no_input",
                "enrichment": "not_available_in_this_release",
            },
        }
        (provenance / "run.json").write_text(json.dumps(run_record, indent=2), encoding="utf-8")
        export_bundle(staged, staged / "results_bundle.zip")
        staged.rename(output)
    return analysis, output / "results_bundle.zip"
