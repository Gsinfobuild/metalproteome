"""Local Streamlit interface for MetalProteome."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory

import streamlit as st

from metalproteome.core import IONS, PROFILES
from metalproteome.pipeline import run
from metalproteome.report import site_rows


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"

st.set_page_config(page_title="MetalProteome", page_icon="⚛", layout="wide")
st.title("MetalProteome")
st.caption("Proteome-wide metal-binding evidence and functional annotation")

with st.sidebar:
    st.header("New analysis")
    profile = st.selectbox("Organism profile", list(PROFILES), format_func=PROFILES.__getitem__)
    fasta = st.file_uploader("Protein FASTA", type=["fasta", "faa", "fa"])
    evidence = st.file_uploader("Site evidence TSV", type=["tsv"], help="Optional curated or precomputed evidence")
    annotations = st.file_uploader("Functional annotation TSV", type=["tsv"], help="Optional validated annotations")
    submit = st.button("Run analysis", type="primary", disabled=fasta is None)
    demo = st.button("Open example run")
    st.caption("The plant profile screens for exploratory zinc motifs. All 18 ions accept site evidence imports.")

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
                else:
                    fasta_path = work / "input.fasta"
                    fasta_path.write_bytes(fasta.getvalue())
                    evidence_path = work / "evidence.tsv" if evidence else None
                    annotation_path = work / "annotation.tsv" if annotations else None
                    if evidence_path is not None:
                        evidence_path.write_bytes(evidence.getvalue())
                    if annotation_path is not None:
                        annotation_path.write_bytes(annotations.getvalue())
                    run_profile = profile

                analysis, archive = run(fasta_path, work / "results", run_profile, evidence_path, annotation_path)
                st.session_state["results"] = {
                    "demo": demo,
                    "input": fasta_path.name if demo else fasta.name,
                    "profile": run_profile,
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
    st.info("Upload a FASTA in the sidebar or open the synthetic example.")
    st.stop()

st.header("Proteome results")
st.caption(f"{result['input']} · {PROFILES[result['profile']]}")
if result["demo"]:
    st.info("Synthetic example. The sequences and imported evidence are demonstration data.")

metrics = st.columns(3)
metrics[0].metric("Input proteins", result["input_count"])
metrics[1].metric("Proteins with an assigned ion", result["assigned_count"])
metrics[2].metric("Ions with screening or imported evidence", sum(
    row["motif_screened"] > 0 or row["proteins_with_imported_evidence"] > 0 for row in result["coverage"]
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
