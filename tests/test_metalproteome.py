from io import StringIO
from pathlib import Path
from zipfile import ZipFile

from openpyxl import load_workbook
import pytest

from metalproteome.bundle import export_bundle, verify_bundle
from metalproteome.core import IONS, analyze, read_fasta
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
    assert len(plants.sites) == 1
    assert plants.sites[0].ion == ""
    assert plants.sites[0].possible_ions == ("Zn2+",)
    assert plants.sites[0].residues == ("C4", "C7", "H20", "H25")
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
    directory = tmp_path_factory.mktemp("completed") / "run"
    result, archive = run(EXAMPLES / "plant_demo.fasta", directory, "plant",
                          EXAMPLES / "site_evidence.tsv", EXAMPLES / "functional_annotation.tsv")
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
        for stem in ("ions", "functions"):
            assert {f"figures/{stem}.{extension}" for extension in ("svg", "pdf", "png", "tsv")} <= set(bundle.namelist())
    assert verify_bundle(archive)["status"] == "complete"
    workbook = load_workbook(directory / "tables" / "results.xlsx", read_only=True)
    assert "Annotations" in workbook.sheetnames
    workbook.close()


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
    next(button for button in app.button if button.label == "Open example run").click().run()
    assert not app.exception
    assert not app.error
    assert [item.value for item in app.metric] == ["3", "1", "4"]
    assert app.get("download_button")
