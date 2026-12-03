"""Fetch metadata for public cross-references already matched to a reference protein."""

from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
from hashlib import sha256
from io import StringIO
import json
import re
from time import time

from .core import Annotation
from .public_data import cache_root, fetch_public, publish_cache


INTERPRO_URL = "https://ftp.ebi.ac.uk/pub/databases/interpro/current_release/entry.list"
QUICKGO_URL = "https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/"
PDBE_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/"
DETAIL_FIELDS = ("database", "identifier", "name", "kind", "details", "url")
CACHE_SECONDS = 24 * 60 * 60
QUICKGO_BATCH_SIZE = 500


def interpro_details(_identifiers: list[str]):
    raw, headers = fetch_public(INTERPRO_URL, accept="text/plain", timeout=25)
    table = csv.DictReader(StringIO(raw.decode("utf-8-sig")), delimiter="\t")
    if table.fieldnames != ["ENTRY_AC", "ENTRY_TYPE", "ENTRY_NAME"]:
        raise ValueError("Unexpected InterPro catalogue columns.")
    rows = [dict(database="InterPro", identifier=row["ENTRY_AC"], name=row["ENTRY_NAME"],
                 kind=row["ENTRY_TYPE"].replace("_", " "), details="",
                 url=f"https://www.ebi.ac.uk/interpro/entry/InterPro/{row['ENTRY_AC']}/") for row in table]
    if not rows:
        raise ValueError("The InterPro catalogue is empty.")
    return rows, headers.get("Last-Modified", "")


def quickgo_details(identifiers: list[str]):
    rows = []
    for offset in range(0, len(identifiers), QUICKGO_BATCH_SIZE):
        batch = identifiers[offset:offset + QUICKGO_BATCH_SIZE]
        requested = set(batch)
        raw, _ = fetch_public(QUICKGO_URL + ",".join(batch), timeout=25)
        for term in json.loads(raw)["results"]:
            identifier = term["id"]
            if identifier not in requested:
                continue
            kind = term.get("aspect", "").replace("_", " ")
            if term.get("isObsolete"):
                kind = f"Obsolete {kind}".strip()
            rows.append(dict(database="QuickGO", identifier=identifier, name=term["name"], kind=kind,
                             details=term.get("definition", {}).get("text", ""),
                             url=f"https://www.ebi.ac.uk/QuickGO/term/{identifier}"))
    return rows, ""


def pdbe_details(identifiers: list[str]):
    rows = []
    for offset in range(0, len(identifiers), 200):
        batch = identifiers[offset:offset + 200]
        raw, _ = fetch_public(PDBE_URL, data=",".join(batch).lower().encode("ascii"), timeout=25)
        for key, entries in json.loads(raw).items():
            identifier = key.upper()
            if identifier not in batch or not entries:
                continue
            record = entries[0]
            release = str(record.get("release_date", ""))
            date = f"Released {release[:4]}-{release[4:6]}-{release[6:8]}" if re.fullmatch(r"\d{8}", release) else ""
            rows.append(dict(database="PDBe", identifier=identifier, name=record["title"],
                             kind=", ".join(record.get("experimental_method") or ()), details=date,
                             url=f"https://www.ebi.ac.uk/pdbe/entry/pdb/{key.lower()}"))
    return rows, ""


def cached_details(source: str, identifiers: list[str], lookup):
    # One shared download serves all InterPro lookups. The other APIs are queried in batches by ID.
    key = "catalog" if source == "InterPro" else sha256("\n".join(identifiers).encode()).hexdigest()[:24]
    cache = cache_root() / "metadata-v1" / source / f"{key}.json"
    try:
        payload = json.loads(cache.read_text(encoding="utf-8"))
        age = time() - payload["retrieved_epoch"]
        if (0 <= age < CACHE_SECONDS and isinstance(payload["source_version"], str)
                and isinstance(payload["records"], list)):
            return payload, True
    except (OSError, KeyError, TypeError, ValueError):
        pass

    records, source_version = lookup(identifiers)
    payload = {"retrieved_epoch": time(), "source_version": source_version, "records": records}
    try:
        publish_cache(cache, lambda path: path.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8"))
    except OSError:
        pass
    return payload, False


def look_up_source(source: str, ids: list[str], lookup):
    if not ids:
        return [], {"database": source, "status": "no_cross_references", "requested": 0, "retrieved": 0}
    try:
        payload, cached = cached_details(source, ids, lookup)
        requested = set(ids)
        by_id = {row["identifier"]: row for row in payload["records"] if row["identifier"] in requested}
        retrieved = datetime.fromtimestamp(payload["retrieved_epoch"], timezone.utc).isoformat()
    except (OSError, ValueError, TypeError, KeyError, AttributeError, IndexError):
        return [], {"database": source, "status": "unavailable", "requested": len(ids), "retrieved": 0}
    return list(by_id.values()), {
        "database": source, "status": "complete" if len(by_id) == len(ids) else "partial",
        "requested": len(ids), "retrieved": len(by_id), "cache_hit": cached,
        "retrieved_utc": retrieved,
        "source_last_modified": payload["source_version"],
    }


def metadata_for_annotations(annotations: list[Annotation]) -> tuple[list[dict], list[dict]]:
    def identifiers(field: str, pattern: str) -> list[str]:
        return sorted({identifier for annotation in annotations for identifier in getattr(annotation, field).split(";")
                       if re.fullmatch(pattern, identifier)})

    sources = [
        ("InterPro", identifiers("interpro_ids", r"IPR\d{6}"), interpro_details),
        ("QuickGO", identifiers("go_terms", r"GO:\d{7}"), quickgo_details),
        ("PDBe", identifiers("pdb_ids", r"[0-9][A-Z0-9]{3}"), pdbe_details),
    ]
    results, states = [], []
    with ThreadPoolExecutor(max_workers=len(sources)) as pool:
        futures = [pool.submit(look_up_source, *source) for source in sources]
        for future in futures:
            rows, state = future.result()
            results.extend(sorted(rows, key=lambda item: item["identifier"]))
            states.append(state)
    return results, states
