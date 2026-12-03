"""Local Streamlit interface for MetalProteome."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import streamlit as st

from metalproteome.core import IONS, PROFILES, UPLOAD_PROFILES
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
        if profile == "microbe":
            st.caption("For nonpathogenic microbial proteomes. Supply a site-evidence TSV for ion assignments.")
    evidence = st.file_uploader("Site evidence TSV", type=["tsv"], help="Optional curated or precomputed evidence")
    annotations = st.file_uploader("Functional annotation TSV", type=["tsv"], help="Optional validated annotations")
    submit = st.button("Run analysis", type="primary", disabled=fasta is None and reference is None)
    demo = st.button("Open example run")
    st.caption("Plant motif screens flag zinc, calcium, and iron–sulfur candidates. Reference runs also read reviewed UniProtKB evidence.")
    with st.expander("Mycobacterial taxonomy"):
        st.caption("Species and strain records from NCBI Taxonomy. MAC109 links to its subspecies record.")
        st.markdown("\n".join(
            f"- [*{name}*](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={taxon_id}&mode=info)"
            for name, taxon_id in MYCOBACTERIAL_TAXONOMY
        ))

if submit or demo:
    st.session_state.pop("results", None)
    try:
        with st.status("Running analysis and verifying ZIP…", expanded=False) as status:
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
                    if evidence_path is not None:
                        evidence_path.write_bytes(evidence.getvalue())
                    if annotation_path is not None:
                        annotation_path.write_bytes(annotations.getvalue())
                    if reference is not None:
                        analysis, archive = run_reference(reference.proteome_id, work / "results", evidence_path, annotation_path)
                        input_name = f"{reference.proteome_id}.fasta"
                    else:
                        fasta_path = work / "input.fasta"
                        fasta_path.write_bytes(fasta.getvalue())
                        analysis, archive = run(fasta_path, work / "results", profile, evidence_path, annotation_path)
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
                    "figure": (archive.parent / "figures" / "ions.png").read_bytes(),
                    "zip": archive.read_bytes(),
                }
            status.update(label="Analysis complete. ZIP verified.", state="complete")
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
metrics[0].metric("Input proteins", result["input_count"])
metrics[1].metric("Proteins with an assigned ion", result["assigned_count"])
metrics[2].metric("Ions with screening or evidence", sum(
    row["motif_screened"] > 0 or row["proteins_with_imported_evidence"] > 0 or row.get("reference_evidence_proteins", 0) > 0
    for row in result["coverage"]
))

overview, sites, annotations_tab, export = st.tabs(["Overview", "Binding sites", "Functional annotation", "Export"])
with overview:
    st.image(result["figure"], caption="Assigned proteins and unresolved candidates by ion")
    st.subheader("Ion coverage")
    st.dataframe(result["coverage"], hide_index=True)
with sites:
    ion = st.selectbox("Filter by ion", ["All", "Unresolved", *IONS])
    shown = result["sites"]
    if ion == "Unresolved":
        shown = [site for site in shown if not site["ion"]]
    elif ion != "All":
        shown = [site for site in shown if site["ion"] == ion or ion in site["possible_ions"].split(";")]
    st.caption(f"{len(shown):,} site records")
    if shown:
        st.dataframe(shown, hide_index=True)
    else:
        st.info("No site records match this filter.")
with annotations_tab:
    if result["functions"]:
        st.dataframe(result["functions"], hide_index=True)
    else:
        st.info("This run contains no functional annotations.")
with export:
    st.write("The ZIP contains the offline report, per-ion FASTAs, tables and workbook, figures, statistics, and run provenance.")
    file_name = f"{Path(result['input']).stem}_metalbinding.zip"
    st.download_button("Download results ZIP", result["zip"], file_name=file_name, mime="application/zip", type="primary")
