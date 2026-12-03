from io import BytesIO, StringIO
from pathlib import Path
from zipfile import ZipFile

from openpyxl import load_workbook
import pytest

from metalproteome.bundle import export_bundle, verify_bundle
from metalproteome.core import IONS, Site, analyze, read_fasta, summarize_coverage
from metalproteome.metal_counts import read_benchmark, summarize_metals
from metalproteome.pipeline import run


ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"


def test_fasta_preserves_ids_and_normalizes_coordinates():
    proteins = read_fasta(StringIO(">first description\nmacX*\n>second\nMACX\n"))
    assert proteins["first"].sequence == "MACX"
    assert proteins["first"].header == "first description"
    assert proteins["first"].qc_flags == ("noncanonical_residues", "terminal_stop_removed")
    assert proteins["second"].qc_flags == ("noncanonical_residues", "duplicate_sequence")


@pytest.mark.parametrize("source, error", [
    ("ACD\n", "before first FASTA header"),
    (">a\nACD\n>a\nACD\n", "Duplicate FASTA identifier"),
    (">a\nA*C\n", "Invalid residue"),
    (">a\n", "Missing sequence"),
])
def test_invalid_fasta(source, error):
    with pytest.raises(ValueError, match=error):
        read_fasta(StringIO(source))


def test_scope_and_positional_motif_detection():
    source = (EXAMPLES / "plant_demo.fasta").read_text(encoding="utf-8")
    plants = analyze(StringIO(source), "plant")
    laboratory_reference = analyze(StringIO(source), "smegmatis")
    zinc = [site for site in plants.sites if site.protein_id == "DEMO-ZF"]
    assert len(zinc) == 1
    assert zinc[0].ion == ""
    assert zinc[0].possible_ions == ("Zn2+",)
    assert zinc[0].residues == ("C4", "C7", "H20", "H25")
    calcium = [site for site in plants.sites if site.protein_id == "DEMO-CA"]
    assert len(calcium) == 2
    assert all(site.ion == "" and site.possible_ions == ("Ca2+",) for site in calcium)
    iron = next(site for site in plants.sites if site.protein_id == "DEMO-FES")
    assert iron.ion == "" and iron.possible_ions == ("Fe3+", "Fe2+")
    assert iron.binding_mode == "iron_sulfur"
    assert not laboratory_reference.sites
    assert all(row["motif_screened"] == 0 for row in laboratory_reference.coverage)


def test_import_rejects_residue_and_hash_mismatch():
    fasta = (EXAMPLES / "plant_demo.fasta").read_text(encoding="utf-8")
    sites = (EXAMPLES / "site_evidence.tsv").read_text(encoding="utf-8")
    with pytest.raises(ValueError, match="Residue 'D3' does not match"):
        analyze(StringIO(fasta), "plant", StringIO(sites.replace("C3;H7", "D3;H7")))
    with pytest.raises(ValueError, match="Sequence SHA-256 mismatch"):
        analyze(StringIO(fasta.replace("MACDAEHQLELPDMT", "MACDAEHQLELPNMT")), "plant", StringIO(sites))


@pytest.fixture(scope="module")
def completed_run(tmp_path_factory):
    workspace = tmp_path_factory.mktemp("completed")
    directory = workspace / "run"
    benchmark = workspace / "benchmark.tsv"
    benchmark.write_text("metal\tproteins\nInput proteins\t5\nAny metal\t4\nFe\t2\nCu\t1\n", encoding="utf-8")
    result, archive = run(EXAMPLES / "plant_demo.fasta", directory, "plant",
                          EXAMPLES / "site_evidence.tsv", EXAMPLES / "functional_annotation.tsv", benchmark=benchmark)
    return directory, result, archive


def test_run_exports_all_views(completed_run):
    directory, result, archive = completed_run
    with ZipFile(archive) as bundle:
        assert len(result.coverage) == 18
        assert len(IONS) == 18
        assert "DEMO-DUAL" in bundle.read("sequences/multi_metal.fasta").decode()
        assert bundle.read("sequences/by_ion/Ca2plus/tier1.fasta") == b""
        assert b"DEMO-DUAL" in bundle.read("sequences/by_ion/Ca2plus/candidates.fasta")
        assert b"DEMO-DUAL" in bundle.read("sequences/by_ion/Zn2plus/tier1.fasta")
        assert b"DEMO-NONE" in bundle.read("sequences/no_call_in_assessed_scope.fasta")
        assert b"../figures/ions.svg" in bundle.read("report/index.html")
        assert b'id="benchmark"' in bundle.read("report/index.html")
        assert b"Cu\tUnassessed\t1\t\t\n" in bundle.read("tables/benchmark_comparison.tsv")
        assert {"tables/metal_counts.tsv", "tables/metal_binding_modes.tsv"} <= set(bundle.namelist())
        annotations_header = bundle.read("tables/functional_annotation.tsv").splitlines()[0].decode().split("\t")
        assert {"ec_numbers", "interpro_ids", "pfam_ids", "pdb_ids", "subcellular_locations"} <= set(annotations_header)
        for stem in ("ions", "functions"):
            assert {f"figures/{stem}.{extension}" for extension in ("svg", "pdf", "png", "tsv")} <= set(bundle.namelist())
    assert verify_bundle(archive)["status"] == "complete"
    workbook = load_workbook(directory / "tables" / "results.xlsx", read_only=True)
    assert {"Annotations", "Metal counts", "Metal binding modes", "External comparison"} <= set(workbook.sheetnames)
    workbook.close()


def test_metal_counts_merge_valence_and_deduplicate_proteins_across_evidence_tiers():
    analysis = analyze(StringIO(">A\nMCH\n>B\nMCC\n>C\nMDH\n"), "plant")
    analysis.sites = [
        Site("A", "1", "Fe2+", (), 1, (), "direct", "fixture", "imported"),
        Site("A", "2", "Fe3+", (), 2, (), "heme", "fixture", "imported"),
        Site("A", "3", "", ("Fe2+", "Fe3+"), 3, (), "iron_sulfur", "fixture", "imported"),
        Site("B", "1", "", ("Fe2+", "Fe3+"), 3, (), "iron_sulfur", "fixture", "imported"),
        Site("B", "2", "Zn2+", (), 2, (), "direct", "fixture", "imported"),
        Site("C", "1", "Fe3+", (), 2, (), "direct", "fixture", "imported"),
    ]
    analysis.coverage = summarize_coverage(analysis.profile, analysis.proteins, analysis.sites)
    report = summarize_metals(analysis, {"Fe": 3, "Cu": 1})
    counts = {row["metal"]: row for row in report.counts}
    assert counts["Fe"] == {
        "metal": "Fe", "assessment": "Assessed", "assigned_proteins": 2, "experimental_proteins": 1,
        "supported_inference_only_proteins": 1, "candidate_only_proteins": 1,
        "proteins_with_evidence": 3, "heme_or_iron_sulfur_proteins": 2,
    }
    assert counts["Any metal"]["proteins_with_evidence"] == 3
    assert counts["Any metal"]["candidate_only_proteins"] == 0
    assert report.comparison[1]["assigned_proteins"] is None


@pytest.mark.parametrize("rows, message", [
    ("Fe\t2\nFe\t3\n", "repeated benchmark label"),
    ("Fe\t-2\n", "nonnegative whole protein count"),
    ("Input proteins\t2\nFe\t3\n", "exceeds the external input protein count"),
])
def test_benchmark_rejects_invalid_totals(rows, message):
    with pytest.raises(ValueError, match=message):
        read_benchmark(StringIO("metal\tproteins\n" + rows))


def test_repackage_and_detect_tampering(tmp_path, completed_run):
    directory, _, original = completed_run
    rebuilt = export_bundle(directory, tmp_path / "rebuilt.zip")
    assert verify_bundle(original) == verify_bundle(rebuilt)
    tampered = tmp_path / "tampered.zip"
    with ZipFile(rebuilt) as source, ZipFile(tampered, "w") as out:
        for name in source.namelist():
            data = source.read(name)
            out.writestr(name, data + b"changed" if name == "README.txt" else data)
    with pytest.raises(ValueError, match="Size mismatch"):
        verify_bundle(tampered)


def test_streamlit_example_run():
    testing = pytest.importorskip("streamlit.testing.v1")
    app = testing.AppTest.from_file(str(ROOT / "app" / "Home.py"), default_timeout=30).run()
    assert not app.exception
    taxonomy = next(item.value for item in app.markdown if "Mycobacterium tuberculosis" in item.value)
    assert taxonomy.count("www.ncbi.nlm.nih.gov/Taxonomy/") == 11
    assert "Mycobacterium marinum" in taxonomy
    assert "Mycobacterium smegmatis (ATCC 700084 / mc(2)155)" in taxonomy
    assert "Mycobacterium avium subsp. hominissuis (MAC109)" in taxonomy
    assert "Mycobacterium tuberculosis H37Rv" in taxonomy
    assert "Mycobacterium leprae (strain TN)" in taxonomy
    next(button for button in app.button if button.label == "Open example run").click().run()
    assert not app.exception
    assert not app.error
    assert [item.value for item in app.metric] == ["5", "1", "6"]
    assert app.get("download_button")
    app.radio[0].set_value("UniProt reference").run()
    assert not app.exception
    selector = next(item for item in app.selectbox if item.label == "Reference organism")
    assert len(selector.options) == 102
    assert "Arabidopsis thaliana" in selector.options[selector.index]
    smegmatis = next(i for i, option in enumerate(selector.options) if "UP000000757" in option)
    assert "Mycobacterium smegmatis" in selector.options[smegmatis]
    selector.select_index(smegmatis).run()
    assert any("UniProt UP000000757" in item.value for item in app.caption)
    assert not next(button for button in app.button if button.label == "Run analysis").disabled
    next(item for item in app.selectbox if item.label == "Organism group").set_value("Plant").run()
    selector = next(item for item in app.selectbox if item.label == "Reference organism")
    assert len(selector.options) == 100
    saved = dict(app.session_state["results"])
    saved.pop("organism")
    saved["profile"] = "plant"
    saved["coverage"] = [{key: value for key, value in row.items() if key != "reference_evidence_proteins"}
                         for row in saved["coverage"]]
    app.session_state["results"] = saved
    app.run()
    assert not app.exception


@pytest.mark.parametrize(("profile", "label", "expected_origin", "assigned"), [
    ("plant", "Plants", "motif_screen", 0),
    ("microbe", "Microbes", "imported", 1),
    ("microbe", "Microbes", None, 0),
])
def test_streamlit_upload_uses_provided_fasta(profile, label, expected_origin, assigned):
    testing = pytest.importorskip("streamlit.testing.v1")
    app = testing.AppTest.from_file(str(ROOT / "app" / "Home.py"), default_timeout=30).run()
    if not hasattr(app, "file_uploader"):
        pytest.skip("This Streamlit version lacks file-uploader app testing.")
    assert app.radio[0].value == "Upload FASTA"
    selector = next(item for item in app.selectbox if item.label == "Proteome type")
    assert selector.options == ["Plants", "Microbes"]
    selector.set_value(profile).run()
    assert all(item.label != "Reference organism" for item in app.selectbox)

    filename = "uniprotkb_taxonomy_id_3702_example.fasta" if expected_origin is None else "my-proteome.faa"
    fasta = next(item for item in app.file_uploader if item.label == "Protein FASTA")
    fasta.set_value((filename, (EXAMPLES / "plant_demo.fasta").read_bytes(), "text/plain"))
    if expected_origin == "imported":
        evidence = next(item for item in app.file_uploader if item.label == "Site evidence TSV")
        evidence.set_value(("evidence.tsv", (EXAMPLES / "site_evidence.tsv").read_bytes(), "text/tab-separated-values"))
    if profile == "plant":
        benchmark = next(item for item in app.file_uploader if item.label == "Benchmark totals TSV")
        benchmark.set_value(("benchmark.tsv", b"metal\tproteins\nFe\t2\n", "text/tab-separated-values"))
    app.run()
    action = "Run FASTA quality checks" if expected_origin is None else "Run analysis"
    if expected_origin is None:
        assert any("filename is labeled Arabidopsis thaliana" in item.value for item in app.warning)
    next(button for button in app.button if button.label == action).click().run()
    assert not app.exception
    assert not app.error
    result = app.session_state["results"]
    assert result["input"] == filename
    assert result["organism"] == label
    assert result["input_count"] == 5
    assert result["assigned_count"] == assigned
    if profile == "plant":
        assert result["metal_report"]["comparison"] == [
            dict(metal="Fe", assessment="Assessed", external_proteins=2, assigned_proteins=0,
                 proteins_with_evidence=1),
        ]
    if expected_origin is None:
        assert not result["sites"]
        assert app.metric[1].value == "Unassessed"
        assert app.status[0].label == "FASTA quality checks complete. ZIP verified."
        assert any("No ion evidence available" in item.value for item in app.info)
        with ZipFile(BytesIO(result["zip"])) as bundle:
            assert b"Ion binding unassessed" in bundle.read("report/index.html")
    else:
        assert {site["origin"] for site in result["sites"]} == {expected_origin}
