from io import StringIO
from pathlib import Path

import pytest

from metalproteome.core import IONS, read_fasta, summarize_coverage
from metalproteome.reference import (
    REVIEWED, ReferenceSnapshot, classify_ligand, organism_for, organisms, reference_evidence,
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
