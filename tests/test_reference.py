from io import StringIO
from pathlib import Path

import pytest

from metalproteome.core import IONS, read_fasta, summarize_coverage
from metalproteome.pipeline import run_reference
from metalproteome.reference import (
    REVIEWED, UNREVIEWED, ReferenceSnapshot, classify_ligand, organism_for, organisms, reference_evidence,
    validate_laboratory_upload,
)


def test_catalog_has_distinct_plant_species_and_vetted_laboratory_strains():
    plants = [item for item in organisms() if item.profile == "plant"]
    laboratory = [item for item in organisms() if item.profile == "mycobacterial_reference"]
    assert len(plants) == len({item.species for item in plants}) == 100
    assert len({item.proteome_id for item in organisms()}) == len(organisms())
    assert {item.proteome_id for item in laboratory} == {"UP000000757", "UP000279306"}
    assert all(item.source.startswith("https://www.atcc.org/products/") for item in laboratory)
    with pytest.raises(ValueError, match="Unknown cataloged"):
        organism_for("UP999999999")


@pytest.mark.parametrize("ion", IONS)
def test_all_requested_ions_can_be_represented_by_reviewed_ligand_labels(ion):
    symbol = ion.rstrip("+0123456789")
    charge = ion[len(symbol):]
    ligand = {"name": f"{symbol}({charge})", "id": "ChEBI:CHEBI:12345"}
    assert classify_ligand(ligand)[:3] == (ion, (), "direct")


def feature(position, name, chebi, evidence, label=""):
    point = {"value": position, "modifier": "EXACT"}
    return {"type": "Binding site", "location": {"start": point, "end": point},
            "ligand": {"name": name, "id": f"ChEBI:CHEBI:{chebi}", "label": label},
            "evidences": [{"evidenceCode": evidence, "source": "PubMed", "id": "synthetic"}]}


def test_exact_match_curated_sites_preserve_source_tier_and_cofactor_context():
    protein = "ACDEFGHIKLMNP"
    proteins = read_fasta(StringIO(f">sp|DEMO|REFERENCE\n{protein}\n>sp|MISMATCH|REFERENCE\n{protein}\n"))
    entry = {"primaryAccession": "DEMO", "entryType": REVIEWED, "sequence": {"value": protein}, "features": [
        feature(3, "Mg(2+)", 18420, "ECO:0000269", "1"),
        feature(4, "Mg(2+)", 18420, "ECO:0000269", "1"),
        feature(8, "Cu(+)", 49552, "ECO:0000250"),
        feature(7, "heme b", 60344, "ECO:0000269"),
        feature(2, "Co(2+)", 48828, "ECO:0000305"),
        feature(6, "ATP", 30616, "ECO:0000269"),
    ]}
    mismatch = entry | {"primaryAccession": "MISMATCH", "sequence": {"value": "ACDEFGHIKLMNA"}}
    reference = ReferenceSnapshot(organism_for("UP000006548"), Path("unused.fasta"), "fixture", "", "", [entry, mismatch])
    sites, _, count = reference_evidence(reference, proteins)
    assert count == 1
    assert all(site.protein_id == "sp|DEMO|REFERENCE" for site in sites)
    magnesium, copper, heme, cobalt = sites
    assert (magnesium.ion, magnesium.tier, magnesium.residues) == ("Mg2+", 1, ("D3", "E4"))
    assert (copper.ion, copper.tier) == ("Cu+", 2)
    assert (heme.ion, heme.possible_ions, heme.binding_mode) == ("", ("Fe3+", "Fe2+"), "heme")
    assert (cobalt.ion, cobalt.possible_ions, cobalt.tier) == ("", ("Co2+",), 3)
    rows = {row["ion"]: row for row in summarize_coverage("plant", proteins, sites)}
    assert rows["Mg2+"]["reference_evidence_proteins"] == 1
    assert rows["Fe2+"]["assigned_proteins"] == 0
    assert "ECO:0000269" in magnesium.source


def cofactor(name, chebi, code="ECO:0000269"):
    return {"name": name, "cofactorCrossReference": {"database": "ChEBI", "id": f"CHEBI:{chebi}"},
            "evidences": [{"evidenceCode": code, "source": "synthetic"}]}


def test_cofactor_annotations_can_add_coverage_without_inventing_residues():
    proteins = read_fasta(StringIO(">COFACTOR\nMDDEQK\n>ALTERNATIVES\nMKADLN\n>AUTOMATED\nMAHGLD\n"))
    entries = [
        {"primaryAccession": "COFACTOR", "entryType": REVIEWED, "sequence": {"value": "MDDEQK"}, "comments": [
            {"commentType": "COFACTOR", "cofactors": [cofactor("Mn(2+)", 29035)]},
        ]},
        {"primaryAccession": "ALTERNATIVES", "entryType": REVIEWED, "sequence": {"value": "MKADLN"}, "comments": [
            {"commentType": "COFACTOR", "cofactors": [cofactor("Mn(2+)", 29035), cofactor("Mg(2+)", 18420)]},
        ]},
        {"primaryAccession": "AUTOMATED", "entryType": UNREVIEWED, "sequence": {"value": "MAHGLD"}, "features": [
            feature(3, "Zn(2+)", 29105, "ECO:0000256"),
        ]},
    ]
    reference = ReferenceSnapshot(organism_for("UP000006548"), Path("unused.fasta"), "fixture", "", "", entries)
    sites, _, matched = reference_evidence(reference, proteins)
    assert matched == 3
    observed, manganese_candidate, magnesium_candidate, automated = sites
    assert (observed.ion, observed.tier, observed.evidence_scope, observed.residues) == ("Mn2+", 1, "protein", ())
    assert (manganese_candidate.ion, manganese_candidate.possible_ions, manganese_candidate.tier) == ("", ("Mn2+",), 3)
    assert (magnesium_candidate.ion, magnesium_candidate.possible_ions, magnesium_candidate.tier) == ("", ("Mg2+",), 3)
    assert (automated.ion, automated.possible_ions, automated.tier) == ("", ("Zn2+",), 3)
    assert automated.residues == ("H3",)


def test_plant_upload_matches_a_unique_identical_sequence_with_a_different_identifier():
    proteins = read_fasta(StringIO(">LOCAL\nMADCGH\n"))
    entry = {"primaryAccession": "REFERENCE", "entryType": REVIEWED, "sequence": {"value": "MADCGH"},
             "features": [feature(4, "Zn(2+)", 29105, "ECO:0000269")]}
    reference = ReferenceSnapshot(organism_for("UP000006548"), Path("unused.fasta"), "fixture", "", "", [entry])
    assert not reference_evidence(reference, proteins)[0]
    sites, _, matched = reference_evidence(reference, proteins, match_plant_sequences=True)
    assert matched == 1
    assert (sites[0].protein_id, sites[0].tier, sites[0].residues) == ("LOCAL", 2, ("C4",))
    reference.entries.append(entry | {"primaryAccession": "SECOND"})
    assert not reference_evidence(reference, proteins, match_plant_sequences=True)[0]


def test_microbial_upload_lookup_requires_all_inputs_to_match_vetted_reference(tmp_path):
    fasta = tmp_path / "reference.fasta"
    fasta.write_text(">sp|LAB|REFERENCE\nMADCGH\n", encoding="utf-8")
    snapshot = ReferenceSnapshot(organism_for("UP000000757"), fasta, "fixture", "", "", [])
    validate_laboratory_upload(snapshot, read_fasta(StringIO(">LAB\nMADCGH\n")))
    with pytest.raises(ValueError, match="Only 1 of 2 uploaded proteins matched"):
        validate_laboratory_upload(snapshot, read_fasta(StringIO(">LAB\nMADCGH\n>OTHER\nMADCGH\n")))


def test_reference_lookup_analyzes_the_uploaded_fasta(tmp_path, monkeypatch):
    uploaded = tmp_path / "upload.fasta"
    uploaded.write_text(">LOCAL_ID\nMADCGH\n", encoding="utf-8")
    canonical = tmp_path / "reference.fasta"
    canonical.write_text(">REF\nMADCGH\n>ONLY_REFERENCE\nMLAG\n", encoding="utf-8")
    entry = {"primaryAccession": "REF", "entryType": REVIEWED, "sequence": {"value": "MADCGH"},
             "features": [feature(4, "Zn(2+)", 29105, "ECO:0000269")]}
    snapshot = ReferenceSnapshot(organism_for("UP000006548"), canonical, "fixture", "", "", [entry])
    monkeypatch.setattr("metalproteome.pipeline.fetch_snapshot", lambda organism, folder: snapshot)
    analysis, archive = run_reference(snapshot.organism.proteome_id, tmp_path / "run", fasta=uploaded, profile="plant")
    assert list(analysis.proteins) == ["LOCAL_ID"]
    assert [(site.ion, site.tier) for site in analysis.sites] == [("Zn2+", 2)]
    assert archive.is_file()
