"""Fetch cataloged reference proteomes and associate UniProtKB metal evidence."""

from collections import defaultdict
import csv
from dataclasses import dataclass, replace
from functools import lru_cache
from hashlib import sha256
from importlib.resources import files
import json
from pathlib import Path
import re
import shutil
from urllib.parse import urlencode, urlsplit
from urllib.request import Request, urlopen

from .core import IONS, Annotation, Protein, Site, read_fasta


API = "https://rest.uniprot.org/uniprotkb"
ION_NAMES = {re.sub(r"([0-9]*\+)$", r"(\1)", ion).lower(): ion for ion in IONS}
ION_NAMES.update({ion.lower(): ion for ion in IONS})
ION_NAMES.update({"cu(1+)": "Cu+", "au(1+)": "Au+"})
SUPPORTED_EVIDENCE = frozenset({"ECO:0000250", "ECO:0000255"})
REVIEWED = "UniProtKB reviewed (Swiss-Prot)"
UNREVIEWED = "UniProtKB unreviewed (TrEMBL)"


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

    url = endpoint("search", query=f"({query}) AND (ft_binding:* OR cc_cofactor:*)", size=500, format="json",
                   fields="accession,sequence,protein_name,ft_binding,cc_cofactor,go_id")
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


def evidence_tier(evidence: tuple | list, reviewed: bool) -> int:
    if reviewed:
        codes = {item.get("evidenceCode") for item in evidence}
        if "ECO:0000269" in codes:
            return 1
        if codes & SUPPORTED_EVIDENCE:
            return 2
    return 3


def evidence_citations(evidence: tuple | list) -> set[str]:
    return {" ".join(item.get(key, "") for key in ("evidenceCode", "source", "id")).strip()
            for item in evidence} - {""}


def feature_sites(entry: dict, protein: Protein) -> list[Site]:
    groups = defaultdict(list)
    reviewed = entry["entryType"] == REVIEWED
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
        tier = evidence_tier(evidence, reviewed)
        citations = evidence_citations(evidence)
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
        citations = sorted(set().union(*(feature[3] for feature in features)))
        source = "; ".join([f"UniProtKB:{accession}", entry["entryType"], chebi, f"site {label}", *citations])
        if spans:
            source += f"; annotated spans {spans}"
        sites.append(Site(protein.protein_id, f"uniprot:{accession}:{index}", ion, possible, tier,
                          residues, mode, source, "uniprot", ligand))
    return sites


def cofactor_sites(entry: dict, protein: Protein, sites: list[Site]) -> list[Site]:
    strongest = {}
    for site in sites:
        strongest[site.ligand] = min(site.tier, strongest.get(site.ligand, 4))
    accession = entry["primaryAccession"]
    results = []
    classified = []
    for comment in entry.get("comments", ()):
        if comment.get("commentType") != "COFACTOR":
            continue
        for cofactor in comment.get("cofactors", ()):
            reference = cofactor.get("cofactorCrossReference", {})
            if reference.get("database") != "ChEBI":
                continue
            ligand = classify_ligand({"name": cofactor["name"], "id": reference["id"]})
            if ligand is not None:
                classified.append((ligand, cofactor.get("evidences", ())))

    competing = len({info[0] for info, _ in classified if info[0] and info[2] == "direct"}) > 1
    for (ion, possible, mode, ligand, chebi), evidence in classified:
        tier = evidence_tier(evidence, entry["entryType"] == REVIEWED)
        if competing and mode == "direct":
            tier = 3
        if strongest.get(ligand, 4) <= tier:
            continue
        if tier == 3 and ion:
            ion, possible = "", (ion,)
        source = "; ".join([f"UniProtKB:{accession}", entry["entryType"], chebi, "cofactor annotation",
                            *sorted(evidence_citations(evidence))])
        results.append(Site(protein.protein_id, f"uniprot:{accession}:cofactor-{len(results) + 1}", ion,
                            possible, tier, (), "unspecified" if mode == "direct" else mode, source,
                            "uniprot", ligand, "protein"))
        strongest[ligand] = tier
    return results


def protein_accession(protein_id: str) -> str:
    parts = protein_id.split("|")
    return parts[1] if len(parts) == 3 and parts[0] in ("sp", "tr") else protein_id


def validate_laboratory_upload(snapshot: ReferenceSnapshot, proteins: dict[str, Protein]):
    with snapshot.fasta.open(encoding="utf-8-sig") as source:
        reference = read_fasta(source)
    identities = {(protein_accession(key), protein.digest) for key, protein in reference.items()}
    matched = sum((protein_accession(key), protein.digest) in identities for key, protein in proteins.items())
    if matched != len(proteins):
        raise ValueError(f"Only {matched:,} of {len(proteins):,} uploaded proteins matched the selected laboratory reference. "
                         "Each record needs the reference UniProt accession and exact sequence for this lookup.")


def reference_evidence(snapshot: ReferenceSnapshot, proteins: dict[str, Protein], *,
                       match_plant_sequences: bool = False) -> tuple[list[Site], list[Annotation], int]:
    by_accession = {}
    by_sequence = defaultdict(list)
    for entry in snapshot.entries:
        accession = entry.get("primaryAccession")
        if accession and entry.get("entryType") in (REVIEWED, UNREVIEWED) and accession not in by_accession:
            by_accession[accession] = entry
            sequence = entry.get("sequence", {}).get("value")
            if match_plant_sequences and snapshot.organism.profile == "plant" and sequence:
                by_sequence[sequence].append(entry)

    sites, annotations = [], []
    matched = 0
    for protein in proteins.values():
        entry = by_accession.get(protein_accession(protein.protein_id))
        sequence_only = entry is None
        if sequence_only:
            alternatives = by_sequence.get(protein.sequence, ())
            if len(alternatives) != 1:
                continue
            entry = alternatives[0]
        if protein.sequence != entry.get("sequence", {}).get("value"):
            continue
        matched += 1
        evidence = feature_sites(entry, protein)
        evidence.extend(cofactor_sites(entry, protein, evidence))
        if not evidence:
            continue
        if sequence_only:
            evidence = [replace(site, tier=max(site.tier, 2), source=site.source + "; exact sequence match to another accession")
                        for site in evidence]
        sites.extend(evidence)
        accession = entry["primaryAccession"]
        names = entry.get("proteinDescription", {})
        function = names.get("recommendedName", {}).get("fullName", {}).get("value", "")
        xrefs = entry.get("uniProtKBCrossReferences", ())
        go = ";".join(sorted({item["id"] for item in xrefs if item.get("database") == "GO"}))
        annotations.append(Annotation(protein.protein_id, function, go, "", f"UniProtKB:{accession}"))
    return sites, annotations, matched
