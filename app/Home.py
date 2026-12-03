"""Local Streamlit interface for MetalProteome."""

import csv
from dataclasses import asdict
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import streamlit as st

from metalproteome.core import IONS, NO_ION_COVERAGE, PROFILES, UPLOAD_PROFILES, has_ion_coverage
from metalproteome.metal_counts import COUNTING_NOTE, benchmark_context
from metalproteome.pipeline import run, run_reference
from metalproteome.reference import organisms
from metalproteome.report import site_rows


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
MYCOBACTERIAL_TAXONOMY = (
    ("Mycobacterium tuberculosis", 1773),
    ("Mycobacterium leprae", 1769),
    ("Mycobacterium ulcerans", 1809),
    ("Mycobacterium avium", 1764),
    ("Mycobacterium kansasii", 1768),
    ("Mycobacterium abscessus", 36809),
    ("Mycobacterium marinum", 1781),
    ("Mycobacterium smegmatis (ATCC 700084 / mc(2)155)", 246196),
    ("Mycobacterium avium subsp. hominissuis (MAC109)", 439334),
    ("Mycobacterium tuberculosis H37Rv", 83332),
    ("Mycobacterium leprae (strain TN)", 272631),
)

st.set_page_config(page_title="MetalProteome", page_icon="⚛", layout="wide")
st.title("MetalProteome")
st.caption("Proteome-wide metal-binding evidence and functional annotation")

with st.sidebar:
    st.header("New analysis")
    use_reference = st.radio("Proteome source", ["Upload FASTA", "UniProt reference"], horizontal=True) == "UniProt reference"
    reference = None
    upload_reference = None
    fasta = None
    profile = "plant"
    if use_reference:
        groups = {"All reference organisms": None, "Plant": "plant",
                  "Mycobacterial laboratory reference": "mycobacterial_reference"}
        group = st.selectbox("Organism group", list(groups))
        selected_profile = groups[group]
        choices = [row for row in organisms() if selected_profile is None or row.profile == selected_profile]
        default = next((i for i, row in enumerate(choices) if row.species == "Arabidopsis thaliana"), 0)
        reference = st.selectbox("Reference organism", choices, index=default,
                                 format_func=lambda row: f"{row.label} · {row.proteome_id}")
        st.caption(f"UniProt {reference.proteome_id} · Assembly {reference.assembly}")
        if reference.source:
            st.markdown(f"[Laboratory strain record]({reference.source})")
    else:
        profile = st.selectbox("Proteome type", list(UPLOAD_PROFILES), format_func=UPLOAD_PROFILES.__getitem__)
        fasta = st.file_uploader("Protein FASTA", type=["fasta", "faa", "fa"])
        lookup_choices = [row for row in organisms() if (row.profile == "plant") == (profile == "plant")]
        upload_reference = st.selectbox("Reference evidence (optional)", lookup_choices, index=None,
                                        placeholder="Select a UniProt reference to match your FASTA",
                                        format_func=lambda row: f"{row.label} · {row.proteome_id}")
        if profile == "microbe":
            taxon = re.match(r"uniprotkb_taxonomy_id_([0-9]+)(?:_|\.|$)", fasta.name, re.IGNORECASE) if fasta else None
            if taxon:
                labeled_plant = next((row for row in organisms() if row.profile == "plant"
                                      and str(row.taxon_id) == taxon[1]), None)
                if labeled_plant:
                    st.warning(f"The filename is labeled {labeled_plant.scientific_name} (taxon ID {taxon[1]}). "
                               "Check that this is the intended file and choose Plants for a plant proteome.")
            st.caption("For nonpathogenic microbial proteomes. Supply a site-evidence TSV or match the FASTA to a laboratory reference.")
    evidence = st.file_uploader("Site evidence TSV", type=["tsv"], help="Optional curated or precomputed evidence")
    annotations = st.file_uploader("Functional annotation TSV", type=["tsv"], help="Optional validated annotations")
    benchmark = None
    if reference is not None or profile == "plant" or upload_reference is not None:
        with st.expander("External benchmark"):
            benchmark = st.file_uploader("Benchmark totals TSV", type=["tsv"],
                                        help="Use metal and proteins columns. Use Any metal for the total and Input proteins for the optional input size.")
    qc_only = profile == "microbe" and upload_reference is None and evidence is None
    run_label = "Run FASTA quality checks" if qc_only else "Run analysis"
    submit = st.button(run_label, type="primary", disabled=fasta is None and reference is None)
    demo = st.button("Open example run")
    st.caption("Reference lookup can add reviewed evidence and automated candidates for matching sequences.")
    with st.expander("Mycobacterial taxonomy"):
        st.caption("Species and strain records from NCBI Taxonomy. MAC109 links to its subspecies record.")
        st.markdown("\n".join(
            f"- [*{name}*](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={taxon_id}&mode=info)"
            for name, taxon_id in MYCOBACTERIAL_TAXONOMY
        ))

if submit or demo:
    st.session_state.pop("results", None)
    try:
        progress = "Checking FASTA and verifying ZIP…" if qc_only and not demo else "Running analysis and verifying ZIP…"
        with st.status(progress, expanded=False) as status:
            with TemporaryDirectory(prefix="metalproteome-") as directory:
                work = Path(directory)
                if demo:
                    fasta_path = EXAMPLES / "plant_demo.fasta"
                    evidence_path = EXAMPLES / "site_evidence.tsv"
                    annotation_path = EXAMPLES / "functional_annotation.tsv"
                    run_profile = "plant"
                    analysis, archive = run(fasta_path, work / "results", run_profile, evidence_path, annotation_path)
                    input_name = fasta_path.name
                else:
                    evidence_path = work / "evidence.tsv" if evidence else None
                    annotation_path = work / "annotation.tsv" if annotations else None
                    benchmark_path = work / "benchmark.tsv" if benchmark else None
                    if evidence_path is not None:
                        evidence_path.write_bytes(evidence.getvalue())
                    if annotation_path is not None:
                        annotation_path.write_bytes(annotations.getvalue())
                    if benchmark_path is not None:
                        benchmark_path.write_bytes(benchmark.getvalue())
                    if reference is not None:
                        analysis, archive = run_reference(reference.proteome_id, work / "results", evidence_path,
                                                          annotation_path, benchmark=benchmark_path)
                        input_name = f"{reference.proteome_id}.fasta"
                    else:
                        fasta_path = work / "input.fasta"
                        fasta_path.write_bytes(fasta.getvalue())
                        if upload_reference is None:
                            analysis, archive = run(fasta_path, work / "results", profile, evidence_path,
                                                    annotation_path, benchmark=benchmark_path)
                        else:
                            analysis, archive = run_reference(upload_reference.proteome_id, work / "results",
                                                              evidence_path, annotation_path, fasta=fasta_path, profile=profile,
                                                              benchmark=benchmark_path)
                        input_name = fasta.name
                st.session_state["results"] = {
                    "demo": demo,
                    "input": input_name,
                    "organism": analysis.organism or PROFILES[analysis.profile],
                    "input_count": len(analysis.proteins),
                    "assigned_count": len({site.protein_id for site in analysis.sites if site.ion}),
                    "coverage": analysis.coverage,
                    "sites": site_rows(analysis),
                    "functions": [vars(item) for item in analysis.annotations],
                    "database_details": analysis.database_details,
                    "database_sources": analysis.database_sources,
                    "metal_report": asdict(analysis.metal_report) if analysis.metal_report else None,
                    "figure": (archive.parent / "figures" / "ions.png").read_bytes(),
                    "zip": archive.read_bytes(),
                }
            completed = "Analysis complete" if any(map(has_ion_coverage, analysis.coverage)) else "FASTA quality checks complete"
            status.update(label=f"{completed}. ZIP verified.", state="complete")
    except (OSError, ValueError, csv.Error) as error:
        st.error(str(error))

result = st.session_state.get("results")
if result is None:
    st.info("Upload a FASTA, choose a UniProt reference, or open the synthetic example.")
    st.stop()

st.header("Proteome results")
result_organism = result.get("organism") or PROFILES.get(result.get("profile"), "Proteome")
st.caption(f"{result['input']} · {result_organism}")
if result["demo"]:
    st.info("Synthetic example. The sequences and imported evidence are demonstration data.")

metrics = st.columns(3)
assessed_ions = sum(map(has_ion_coverage, result["coverage"]))
metrics[0].metric("Input proteins", result["input_count"])
metrics[1].metric("Proteins with an assigned ion", result["assigned_count"] if assessed_ions else "Unassessed")
metrics[2].metric("Ions with screening or evidence", assessed_ions)
if assessed_ions:
    with_evidence = {site["protein_id"] for site in result["sites"]}
    st.caption(f"{len(with_evidence) - result['assigned_count']:,} proteins with candidate evidence only.")

metal_report = result.get("metal_report")
extra_tabs = ["Metal counts"] if metal_report else []
overview, *metal_tabs, sites, annotations_tab, export = st.tabs(
    ["Overview", *extra_tabs, "Binding evidence", "Functional annotation", "Export"])
with overview:
    if assessed_ions:
        st.image(result["figure"], caption="Assigned proteins and unresolved candidates by ion")
    else:
        st.info(NO_ION_COVERAGE)
    st.subheader("Ion coverage")
    st.dataframe(result["coverage"], hide_index=True)
if metal_report:
    with metal_tabs[0]:
        st.caption(COUNTING_NOTE)
        st.dataframe(metal_report["counts"], hide_index=True, column_config={
            "metal": "Metal", "assessment": "Assessment", "assigned_proteins": "Assigned",
            "experimental_proteins": "With experimental assignment",
            "supported_inference_only_proteins": "With supported inference only",
            "candidate_only_proteins": "Candidate only", "proteins_with_evidence": "With any evidence",
            "heme_or_iron_sulfur_proteins": "With heme or iron–sulfur evidence",
        })
        if metal_report["binding_modes"]:
            with st.expander("Binding modes"):
                st.caption("A protein can appear in multiple binding modes.")
                st.dataframe(metal_report["binding_modes"], hide_index=True)
        if metal_report["comparison"]:
            st.subheader("External benchmark")
            st.caption(benchmark_context(result["input_count"], metal_report["external_input_proteins"]))
            st.dataframe(metal_report["comparison"], hide_index=True, column_config={
                "metal": "Metal", "assessment": "Assessment", "external_proteins": "External count",
                "assigned_proteins": "Assigned", "proteins_with_evidence": "With any evidence",
            })
with sites:
    ion = st.selectbox("Filter by ion", ["All", "Unresolved", *IONS])
    shown = result["sites"]
    if ion == "Unresolved":
        shown = [site for site in shown if not site["ion"]]
    elif ion != "All":
        shown = [site for site in shown if site["ion"] == ion or ion in site["possible_ions"].split(";")]
    st.caption(f"{len(shown):,} evidence records")
    if shown:
        st.dataframe(shown, hide_index=True)
    else:
        st.info("No site records match this filter.")
with annotations_tab:
    if result["functions"]:
        st.caption("Matched reference records include UniProtKB cross-references and available localization annotations.")
        st.dataframe(result["functions"], hide_index=True)
    else:
        st.info("This run contains no functional annotations.")
    sources = [source for source in result.get("database_sources", []) if source["requested"]]
    if sources:
        with st.expander("Database details"):
            st.caption("Metadata for public cross-references on sequence-matched UniProtKB records.")
            for source in sources:
                st.write(f"{source['database']} returned {source['retrieved']:,} of {source['requested']:,} records "
                         f"· {source['status']}")
            if result["database_details"]:
                st.dataframe(result["database_details"], hide_index=True,
                             column_config={"url": st.column_config.LinkColumn("Database record", display_text="Open")})
with export:
    st.write("The ZIP contains the offline report, per-ion FASTAs, tables and workbook, figures, statistics, and run provenance.")
    file_name = f"{Path(result['input']).stem}_metalbinding.zip"
    st.download_button("Download results ZIP", result["zip"], file_name=file_name, mime="application/zip", type="primary")
