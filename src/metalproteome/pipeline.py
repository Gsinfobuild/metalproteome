"""Run analysis with a single, atomic result publication step."""

from dataclasses import asdict
from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version
from io import StringIO
import json
from pathlib import Path
from platform import python_version
from tempfile import TemporaryDirectory

from .bundle import export_bundle
from .core import IONS, Analysis, analyze, summarize_coverage
from .database_details import metadata_for_annotations
from .metal_counts import read_benchmark, summarize_metals
from .reference import REVIEWED, ReferenceSnapshot, fetch_snapshot, organism_for, reference_evidence, validate_laboratory_upload
from .report import write_results


def run(fasta: Path, output: Path, profile: str, evidence: Path | None = None,
        annotations: Path | None = None, *, snapshot: ReferenceSnapshot | None = None,
        benchmark: Path | None = None) -> tuple[Analysis, Path]:
    if output.exists():
        raise ValueError(f"Output already exists: {output}. Use a new run directory.")
    if benchmark is not None and profile != "plant" and snapshot is None:
        raise ValueError("Benchmark comparisons are available for plant and cataloged laboratory reference runs.")
    inputs = {}

    def load(path: Path | None, kind: str) -> StringIO | None:
        if path is None:
            return None
        data = path.read_bytes()
        inputs[kind] = {"name": path.name, "sha256": sha256(data).hexdigest(), "bytes": len(data)}
        return StringIO(data.decode("utf-8-sig"), newline=None)

    benchmark_text = load(benchmark, "benchmark")
    external_totals = read_benchmark(benchmark_text) if benchmark_text is not None else {}
    fasta_text = load(fasta, "fasta")
    analysis = analyze(fasta_text, profile, load(evidence, "evidence"), load(annotations, "annotations"))
    reference = None
    if snapshot is not None:
        uploaded = fasta != snapshot.fasta
        if uploaded and snapshot.organism.profile == "mycobacterial_reference":
            validate_laboratory_upload(snapshot, analysis.proteins)
        sites, functions, matched = reference_evidence(snapshot, analysis.proteins, match_plant_sequences=uploaded)
        analysis.sites.extend(sites)
        analysis.annotations.extend(functions)
        analysis.coverage = summarize_coverage(profile, analysis.proteins, analysis.sites)
        analysis.database_details, analysis.database_sources = metadata_for_annotations(functions)
        if not uploaded:
            analysis.organism = snapshot.organism.label
        reference = asdict(snapshot.organism) | {
            "input_mode": "uploaded_fasta" if uploaded else "reference_proteome",
            "uniprot_release": snapshot.release,
            "uniprot_release_date": snapshot.release_date,
            "uniprot_evidence_sha256": snapshot.evidence_sha256,
            "uniprot_cache_hit": snapshot.cache_hit,
            "uniprot_fetch_seconds": round(snapshot.fetch_seconds, 3),
            "entries_with_binding_cofactor_or_functional_annotations": len(snapshot.entries),
            "reviewed_entries": sum(entry.get("entryType") == REVIEWED for entry in snapshot.entries),
            "exact_sequence_matches": matched,
            "annotation_sources": ["UniProtKB", "Gene Ontology", "InterPro", "Pfam", "PDB"],
            "database_metadata": analysis.database_sources,
            "source_url": f"https://www.uniprot.org/proteomes/{snapshot.organism.proteome_id}",
            "data_license": "https://creativecommons.org/licenses/by/4.0/",
        }
    if profile == "plant" or snapshot is not None:
        analysis.metal_report = summarize_metals(analysis, external_totals)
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
            "reference": reference,
            "external_benchmark_input_proteins": (analysis.metal_report.external_input_proteins
                                                  if analysis.metal_report else None),
            "versions": {"python": python_version(), **{package: version(package)
                         for package in ("metalproteome", "matplotlib", "openpyxl")}},
            "stages": {
                "plant_motif_screen": "complete" if profile == "plant" else "not_applicable",
                "site_import": "complete" if evidence is not None else "no_input",
                "annotation_import": "complete" if annotations is not None else "no_input",
                "reviewed_reference_lookup": "complete" if reference is not None else "no_input",
                "enrichment": "not_available_in_this_release",
            },
        }
        (provenance / "run.json").write_text(json.dumps(run_record, indent=2), encoding="utf-8")
        export_bundle(staged, staged / "results_bundle.zip")
        staged.rename(output)
    return analysis, output / "results_bundle.zip"


def run_reference(proteome_id: str, output: Path, evidence: Path | None = None,
                  annotations: Path | None = None, *, fasta: Path | None = None,
                  profile: str | None = None, benchmark: Path | None = None) -> tuple[Analysis, Path]:
    if output.exists():
        raise ValueError(f"Output already exists: {output}. Use a new run directory.")
    organism = organism_for(proteome_id)
    if fasta is not None:
        if profile is None or (profile == "plant") != (organism.profile == "plant"):
            raise ValueError("Choose a reference from the same group as the uploaded FASTA.")
    else:
        profile = organism.profile
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent, prefix=".metalproteome-reference-") as temporary:
        snapshot = fetch_snapshot(organism, Path(temporary))
        return run(fasta or snapshot.fasta, output, profile, evidence, annotations, snapshot=snapshot, benchmark=benchmark)
