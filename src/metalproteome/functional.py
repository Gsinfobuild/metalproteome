"""Read functional cross-references on sequence-matched UniProtKB entries."""

from collections import defaultdict
import re

from .core import Annotation, Protein, Site


# Ion-specific GO molecular functions. Iron and copper valence stay unresolved.
ION_BINDING_GO = {
    "GO:0000287": ("Mg2+",),
    "GO:0005506": ("Fe3+", "Fe2+"),
    "GO:0005507": ("Cu2+", "Cu+"),
    "GO:0005509": ("Ca2+",),
    "GO:0008270": ("Zn2+",),
    "GO:0016151": ("Ni2+",),
    "GO:0030145": ("Mn2+",),
    "GO:0050897": ("Co2+",),
}

# Use selected signatures tied to metal coordination or a metal-bearing cofactor.
METAL_INTERPRO = {
    "IPR001344": (("Mg2+",), "chlorophyll"),
    "IPR002048": (("Ca2+",), "unspecified"),
    "IPR002387": (("Cu2+", "Cu+"), "unspecified"),
    "IPR007087": (("Zn2+",), "unspecified"),
    "IPR010241": (("Fe3+", "Fe2+"), "iron_sulfur"),
    "IPR013087": (("Zn2+",), "unspecified"),
    "IPR023329": (("Mg2+",), "chlorophyll"),
}


def functional_annotation(entry: dict, protein: Protein) -> Annotation:
    names = entry.get("proteinDescription", {})
    name_records = [names.get("recommendedName", {}), *names.get("submissionNames", ()),
                    *names.get("alternativeNames", ())]
    labels = [name.get("fullName", {}).get("value", "") for name in name_records]
    ec_numbers = {item["value"] for name in name_records for item in name.get("ecNumbers", ()) if item.get("value")}
    by_database = defaultdict(set)
    for xref in entry.get("uniProtKBCrossReferences", ()):
        if xref.get("id") and xref.get("database"):
            by_database[xref["database"]].add(xref["id"])

    locations = set()
    for comment in entry.get("comments", ()):
        if comment.get("commentType") == "SUBCELLULAR LOCATION" and not comment.get("molecule"):
            for record in comment.get("subcellularLocations", ()):
                location = record.get("location", {}).get("value")
                if location:
                    locations.add(location)

    return Annotation(
        protein_id=protein.protein_id,
        function=next((label for label in labels if label), ""),
        go_terms=";".join(sorted(by_database["GO"])),
        kegg_orthologs="",
        source=f"UniProtKB:{entry['primaryAccession']}; {entry['entryType']}",
        ec_numbers=";".join(sorted(ec_numbers)),
        interpro_ids=";".join(sorted(by_database["InterPro"])),
        pfam_ids=";".join(sorted(by_database["Pfam"])),
        pdb_ids=";".join(sorted(by_database["PDB"])),
        subcellular_locations=";".join(sorted(locations)),
    )


def functional_candidates(entry: dict, protein: Protein, known_sites: list[Site]) -> list[Site]:
    source_evidence = defaultdict(set)
    modes = defaultdict(set)
    for xref in entry.get("uniProtKBCrossReferences", ()):
        identifier = xref.get("id")
        if xref.get("database") == "InterPro" and identifier in METAL_INTERPRO:
            ions, mode = METAL_INTERPRO[identifier]
            source_evidence[ions].add(f"InterPro:{identifier}")
            if mode != "unspecified":
                modes[ions].add(mode)
        elif xref.get("database") == "GO" and identifier in ION_BINDING_GO:
            properties = {item["key"]: item["value"] for item in xref.get("properties", ())}
            term = properties.get("GoTerm", "")
            code = properties.get("GoEvidenceType", "")
            qualifier = properties.get("Qualifier", "")
            if (term.startswith("F:") and code and not code.startswith("ND:")
                    and not re.search(r"\bNOT\b", f"{term} {qualifier}", re.IGNORECASE)):
                source_evidence[ION_BINDING_GO[identifier]].add(f"{identifier} {code}")

    if any(feature.get("type") == "Zinc finger" for feature in entry.get("features", ())):
        source_evidence[("Zn2+",)].add("UniProtKB zinc-finger feature")

    known = {ion for site in known_sites for ion in ((site.ion,) if site.ion else site.possible_ions)}
    accession = entry["primaryAccession"]
    return [
        Site(protein.protein_id, f"uniprot:{accession}:functional-{index}", "", ions, 3, (),
             next(iter(modes[ions])) if len(modes[ions]) == 1 else "unspecified",
             "; ".join([f"UniProtKB:{accession}", entry["entryType"], *sorted(sources)]),
             "uniprot", evidence_scope="protein")
        for index, (ions, sources) in enumerate(sorted(source_evidence.items()), 1) if known.isdisjoint(ions)
    ]
