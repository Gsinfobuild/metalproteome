"""Fetch cataloged reference proteomes and associate reviewed UniProtKB sites."""

from collections import defaultdict
import csv
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from importlib.resources import files
import json
from pathlib import Path
import re
import shutil
from urllib.parse import urlencode, urlsplit
from urllib.request import Request, urlopen

from .core import IONS, Annotation, Protein, Site


API = "https://rest.uniprot.org/uniprotkb"
ION_NAMES = {re.sub(r"([0-9]*\+)$", r"(\1)", ion).lower(): ion for ion in IONS}
ION_NAMES.update({ion.lower(): ion for ion in IONS})
ION_NAMES.update({"cu(1+)": "Cu+", "au(1+)": "Au+"})
SUPPORTED_EVIDENCE = frozenset({"ECO:0000250", "ECO:0000255"})
REVIEWED = "UniProtKB reviewed (Swiss-Prot)"


@dataclass(frozen=True)
class Organism:
    profile: str
    species: str
    scientific_name: str
    common_name: str
    strain: str
    taxon_id: int
    proteome_id: str
    assembly: str
    catalog_release: str
    source: str

    @property
    def label(self) -> str:
        name = self.species if self.profile == "mycobacterial_reference" else self.scientific_name
        detail = self.strain if self.profile == "mycobacterial_reference" else self.common_name
        return f"{name} · {detail}" if detail else name


@dataclass
class ReferenceSnapshot:
    organism: Organism
    fasta: Path
    release: str
    release_date: str
    evidence_sha256: str
    entries: list[dict]


@lru_cache(maxsize=1)
def organisms() -> tuple[Organism, ...]:
    resource = files("metalproteome").joinpath("data", "organisms.tsv")
    with resource.open(encoding="utf-8", newline="") as stream:
        return tuple(Organism(**(row | {"taxon_id": int(row["taxon_id"])}))
                     for row in csv.DictReader(stream, delimiter="\t"))


def organism_for(proteome_id: str) -> Organism:
    for organism in organisms():
        if organism.proteome_id == proteome_id:
            return organism
    raise ValueError(f"Unknown cataloged UniProt proteome {proteome_id!r}.")


def endpoint(path: str, **parameters) -> str:
    return f"{API}/{path}?{urlencode(parameters)}"


def reference_request(url: str):
    parsed = urlsplit(url)
    if (parsed.scheme != "https" or parsed.netloc != "rest.uniprot.org"
            or parsed.path not in ("/uniprotkb/search", "/uniprotkb/stream")):
        raise ValueError("Unexpected URL in the UniProt reference response.")
    return urlopen(Request(url, headers={"User-Agent": "MetalProteome/0.2"}), timeout=90)


def fetch_snapshot(organism: Organism, folder: Path) -> ReferenceSnapshot:
    if organism_for(organism.proteome_id) != organism:
        raise ValueError("The reference must match a cataloged organism and assembly.")
    query = f"proteome:{organism.proteome_id}"
    fasta = folder / f"{organism.proteome_id}.fasta"
    with reference_request(endpoint("stream", query=query, format="fasta")) as source:
        release = source.headers.get("X-UniProt-Release")
        release_date = source.headers.get("X-UniProt-Release-Date", "")
        with fasta.open("wb") as target:
            shutil.copyfileobj(source, target)
    if not release:
        raise ValueError("UniProt did not return a release identifier for the proteome.")

    url = endpoint("search", query=f"({query}) AND reviewed:true AND ft_binding:*", size=500, format="json",
                   fields="accession,sequence,protein_name,ft_binding,go_id")
    entries = []
    seen = set()
    digest = sha256()
    while url:
        if url in seen:
            raise ValueError("Repeated UniProt evidence page. Please retry the reference run.")
        seen.add(url)
        with reference_request(url) as source:
            if source.headers.get("X-UniProt-Release") != release:
                raise ValueError("The UniProt release changed during download. Please retry the reference run.")
            raw = source.read()
            digest.update(raw)
            payload = json.loads(raw)
            entries.extend(payload["results"])
            next_link = re.search(r'<([^>]+)>;\s*rel="next"', source.headers.get("Link", ""))
            url = next_link[1] if next_link else ""
    return ReferenceSnapshot(organism, fasta, release, release_date, digest.hexdigest(), entries)


def classify_ligand(ligand: dict):
    name = ligand.get("name", "").strip()
    chebi = str(ligand.get("id", "")).replace("ChEBI:", "", 1)
    if not re.fullmatch(r"CHEBI:[0-9]+", chebi):
        return None
    key = name.lower().replace("–", "-").replace("−", "-")
    if key in ION_NAMES:
        return ION_NAMES[key], (), "direct", name, chebi
    if re.search(r"\b[234]fe-[234]s\b", key):
        return "", ("Fe3+", "Fe2+"), "iron_sulfur", name, chebi
    if re.fullmatch(r"heme(?: [a-z][0-9]?)?|siroheme", key):
        return "", ("Fe3+", "Fe2+"), "heme", name, chebi
    if re.fullmatch(r"chlorophyll [ab]", key):
        return "Mg2+", (), "chlorophyll", name, chebi
    return None


def feature_sites(entry: dict, protein: Protein) -> list[Site]:
    groups = defaultdict(list)
    for number, feature in enumerate(entry.get("features", ()), 1):
        if feature.get("type") != "Binding site":
            continue
        ligand = feature.get("ligand", {})
        classification = classify_ligand(ligand)
        if classification is None:
            continue
        location = feature.get("location", {})
        start, end = location.get("start", {}), location.get("end", {})
        if start.get("modifier") != "EXACT" or end.get("modifier") != "EXACT" or location.get("sequence"):
            continue
        first, last = start.get("value"), end.get("value")
        if type(first) is not int or type(last) is not int or not 1 <= first <= last <= len(protein.sequence):
            continue
        evidence = feature.get("evidences", ())
        codes = {item.get("evidenceCode") for item in evidence}
        tier = 1 if "ECO:0000269" in codes else 2 if codes & SUPPORTED_EVIDENCE else 3
        citations = {" ".join(item.get(key, "") for key in ("evidenceCode", "source", "id")).strip()
                     for item in evidence}
        label = ligand.get("label")
        key = (classification, str(label) if label else f"feature-{number}")
        groups[key].append((first, last, tier, citations))

    accession = entry["primaryAccession"]
    sites = []
    for index, ((classification, label), features) in enumerate(groups.items(), 1):
        ion, possible, mode, ligand, chebi = classification
        tier = max(feature[2] for feature in features)
        if tier == 3 and ion:
            ion, possible = "", (ion,)
        positions = sorted({first for first, last, _, _ in features if first == last})
        residues = tuple(f"{protein.sequence[pos - 1]}{pos}" for pos in positions)
        spans = ", ".join(sorted({f"{first}–{last}" for first, last, _, _ in features if first != last}))
        citations = sorted(set().union(*(feature[3] for feature in features)) - {""})
        source = "; ".join([f"UniProtKB:{accession}", chebi, f"site {label}", *citations])
        if spans:
            source += f"; annotated spans {spans}"
        sites.append(Site(protein.protein_id, f"uniprot:{accession}:{index}", ion, possible, tier,
                          residues, mode, source, "uniprot", ligand))
    return sites


def reference_evidence(snapshot: ReferenceSnapshot, proteins: dict[str, Protein]) -> tuple[list[Site], list[Annotation], int]:
    proteins_by_accession = defaultdict(list)
    for protein_id, protein in proteins.items():
        parts = protein_id.split("|")
        accession = parts[1] if len(parts) == 3 and parts[0] in ("sp", "tr") else protein_id
        proteins_by_accession[accession].append(protein)
    sites, annotations = [], []
    matched = set()
    seen = set()
    for entry in snapshot.entries:
        accession = entry.get("primaryAccession")
        if not accession or accession in seen or entry.get("entryType") != REVIEWED:
            continue
        seen.add(accession)
        sequence = entry.get("sequence", {}).get("value")
        for protein in proteins_by_accession[accession]:
            if protein.sequence != sequence:
                continue
            matched.add(protein.protein_id)
            evidence = feature_sites(entry, protein)
            if not evidence:
                continue
            sites.extend(evidence)
            names = entry.get("proteinDescription", {})
            function = names.get("recommendedName", {}).get("fullName", {}).get("value", "")
            xrefs = entry.get("uniProtKBCrossReferences", ())
            go = ";".join(sorted({item["id"] for item in xrefs if item.get("database") == "GO"}))
            annotations.append(Annotation(protein.protein_id, function, go, "", f"UniProtKB:{accession}"))
    return sites, annotations, len(matched)
