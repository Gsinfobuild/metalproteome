"""Parse proteomes and normalize evidence against the submitted sequences."""

from bisect import bisect_left
from collections import Counter
import csv
from dataclasses import dataclass, field
from hashlib import sha256
import re
from typing import TYPE_CHECKING, Iterable, TextIO

if TYPE_CHECKING:
    from .metal_counts import MetalReport


IONS = (
    "Ca2+", "Cu2+", "Fe3+", "Mg2+", "Mn2+", "Zn2+", "Cd2+", "Fe2+", "Ni2+",
    "Hg2+", "Co2+", "Cu+", "Au+", "Ba2+", "Pb2+", "Pt2+", "Sm3+", "Sr2+",
)
UPLOAD_PROFILES = {"plant": "Plants", "microbe": "Microbes"}
PROFILES = {**UPLOAD_PROFILES, "smegmatis": "M. smegmatis mc²155 laboratory reference",
            "mycobacterial_reference": "Mycobacterial laboratory reference"}
BINDING_MODES = {
    "direct", "heme", "iron_sulfur", "chlorophyll", "nucleotide_associated",
    "other_cofactor", "unspecified",
}
CANONICAL = frozenset("ACDEFGHIKLMNPQRSTVWY")
RESIDUES = CANONICAL | frozenset("BJOUXZ")
SITE_COLUMNS = (
    "protein_id", "sequence_sha256", "site_id", "ion", "possible_ions", "tier",
    "residues", "binding_mode", "source",
)
ANNOTATION_COLUMNS = ("protein_id", "sequence_sha256", "function", "go_terms", "kegg_orthologs", "source")

# A permissive Cys2/His2 spacing heuristic, used for candidate generation only.
# Coordination chemistry: https://pubmed.ncbi.nlm.nih.gov/9602113/
ZINC_FINGER = re.compile(r"(?=(C)[A-Z]{2,4}(C)[A-Z]{11,13}(H)[A-Z]{3,5}(H))")
# Paired canonical EF loops and the small plant-type 2Fe-2S ferredoxin pattern.
EF_HAND = re.compile(r"(?=(D).[DN].[DNS]..[ILVM][DNS]..(E))")
FERREDOXIN = re.compile(r"(?=(C)[A-Z]{4}(C)[A-Z]{2}(C)[A-Z]{27,29}(C))")
PLANT_MOTIF_IONS = frozenset({"Zn2+", "Ca2+", "Fe2+", "Fe3+"})
MOTIF_TERMS = {
    "c2h2": ("Cys2/His2 motif candidate", "https://pubmed.ncbi.nlm.nih.gov/9602113/"),
    "ef_hand": ("Paired EF-hand calcium-binding candidate", "https://pmc.ncbi.nlm.nih.gov/articles/PMC4780646/"),
    "ferredoxin": ("Plant-type 2Fe–2S ferredoxin candidate", "https://pmc.ncbi.nlm.nih.gov/articles/PMC4002152/"),
}


@dataclass(frozen=True)
class Protein:
    protein_id: str
    header: str
    sequence: str
    digest: str
    qc_flags: tuple[str, ...]


@dataclass(frozen=True)
class Site:
    protein_id: str
    site_id: str
    ion: str
    possible_ions: tuple[str, ...]
    tier: int
    residues: tuple[str, ...]
    binding_mode: str
    source: str
    origin: str
    ligand: str = ""
    evidence_scope: str = "site"


@dataclass(frozen=True)
class Annotation:
    protein_id: str
    function: str
    go_terms: str
    kegg_orthologs: str
    source: str
    ec_numbers: str = ""
    interpro_ids: str = ""
    pfam_ids: str = ""
    pdb_ids: str = ""
    subcellular_locations: str = ""


@dataclass
class Analysis:
    profile: str
    proteins: dict[str, Protein]
    sites: list[Site]
    annotations: list[Annotation]
    coverage: list[dict]
    organism: str = ""
    database_details: list[dict] = field(default_factory=list)
    database_sources: list[dict] = field(default_factory=list)
    metal_report: "MetalReport | None" = None


def read_fasta(lines: Iterable[str]) -> dict[str, Protein]:
    proteins = {}
    seen_sequences = set()
    header = None
    chunks = []

    def save_record():
        protein_id = header.split()[0]
        if protein_id in proteins:
            raise ValueError(f"Duplicate FASTA identifier {protein_id!r}. Assign unique identifiers before analysis.")
        submitted_sequence = "".join(chunks)
        if not submitted_sequence.isascii():
            raise ValueError(f"Non-ASCII residue in {protein_id!r}.")
        sequence = submitted_sequence.upper().removesuffix("*")
        if not sequence:
            raise ValueError(f"Missing sequence for {protein_id!r}.")
        invalid = set(sequence) - RESIDUES
        if invalid:
            raise ValueError(f"Invalid residue(s) in {protein_id!r}: {', '.join(sorted(invalid))}.")
        flags = []
        if set(sequence) - CANONICAL:
            flags.append("noncanonical_residues")
        if chunks[-1].endswith("*"):
            flags.append("terminal_stop_removed")
        digest = sha256(sequence.encode("ascii")).hexdigest()
        if digest in seen_sequences:
            flags.append("duplicate_sequence")
        seen_sequences.add(digest)
        proteins[protein_id] = Protein(protein_id, header, sequence, digest, tuple(flags))

    for number, line in enumerate(lines, 1):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                save_record()
            header = line[1:].strip()
            if not header:
                raise ValueError(f"Empty FASTA header at line {number}.")
            chunks = []
        elif header is None:
            raise ValueError(f"Sequence before first FASTA header at line {number}.")
        else:
            chunks.append("".join(line.split()))
    if header is not None:
        save_record()
    if not proteins:
        raise ValueError("The FASTA contains no protein records.")
    return proteins


def input_rows(handle: TextIO, fields: tuple[str, ...], kind: str):
    reader = csv.DictReader(handle, delimiter="\t", strict=True)
    if reader.fieldnames is None or set(reader.fieldnames) != set(fields) or len(reader.fieldnames) != len(fields):
        raise ValueError(f"{kind} TSV must have these columns: {', '.join(fields)}.")
    for row in reader:
        if None in row or any(value is None for value in row.values()):
            raise ValueError(f"{kind} TSV, line {reader.line_num}: incorrect number of fields.")
        yield reader.line_num, {key: value.strip() for key, value in row.items()}


def matched_protein(row: dict, proteins: dict[str, Protein]) -> Protein:
    protein = proteins.get(row["protein_id"])
    if protein is None:
        raise ValueError(f"Unknown protein {row['protein_id']!r}.")
    if protein.digest != row["sequence_sha256"].lower():
        raise ValueError(f"Sequence SHA-256 mismatch for {protein.protein_id!r}.")
    if not row["source"]:
        raise ValueError("A source accession or citation is required.")
    return protein


def matching_residues(value: str, protein: Protein) -> tuple[str, ...]:
    positions = {}
    for token in value.split(";") if value else ():
        if not re.fullmatch(r"[A-Z][1-9][0-9]*", token):
            raise ValueError(f"Invalid residue label {token!r}. Use one-letter notation, such as C42.")
        position = int(token[1:])
        if position > len(protein.sequence) or protein.sequence[position - 1] != token[0]:
            raise ValueError(f"Residue {token!r} does not match {protein.protein_id!r}.")
        positions[position] = token
    return tuple(positions[pos] for pos in sorted(positions))


def read_sites(handle: TextIO, proteins: dict[str, Protein]) -> list[Site]:
    sites = []
    keys = set()
    for line, row in input_rows(handle, SITE_COLUMNS, "Evidence"):
        try:
            protein = matched_protein(row, proteins)
            ion = row["ion"]
            possible = set(row["possible_ions"].split(";")) if row["possible_ions"] else set()
            tier = int(row["tier"])
            if (ion and ion not in IONS) or possible - set(IONS):
                raise ValueError("Unsupported ion label. Use the labels shown in the run's coverage table.")
            if tier not in (1, 2, 3) or (ion and tier == 3) or (ion and possible) or (not ion and not possible):
                raise ValueError("Supply one assigned ion at tier 1 or 2, or list possible ions with an empty ion field.")
            if row["binding_mode"] not in BINDING_MODES:
                raise ValueError(f"Unknown binding mode {row['binding_mode']!r}.")
            key = (protein.protein_id, row["site_id"])
            if not key[1] or key[1].startswith(("motif:", "uniprot:")) or key in keys or ";" in key[1]:
                raise ValueError("Provide a unique site ID without semicolons or a reserved motif: or uniprot: prefix.")
            residues = matching_residues(row["residues"], protein)
            sites.append(Site(*key, ion, tuple(item for item in IONS if item in possible), tier,
                              residues, row["binding_mode"], row["source"], "imported"))
            keys.add(key)
        except ValueError as error:
            raise ValueError(f"Evidence TSV, line {line}: {error}") from error
    return sites


def read_annotations(handle: TextIO, proteins: dict[str, Protein]) -> list[Annotation]:
    annotations = []
    for line, row in input_rows(handle, ANNOTATION_COLUMNS, "Annotation"):
        try:
            protein = matched_protein(row, proteins)
        except ValueError as error:
            raise ValueError(f"Annotation TSV, line {line}: {error}") from error
        annotations.append(Annotation(protein.protein_id, row["function"], row["go_terms"],
                                      row["kegg_orthologs"], row["source"]))
    return annotations


def canonical_matches(pattern: re.Pattern, sequence: str):
    return [match for match in pattern.finditer(sequence)
            if set(sequence[match.start():match.end(pattern.groups)]) <= CANONICAL]


def motif_records(sequence: str):
    for match in canonical_matches(ZINC_FINGER, sequence):
        yield "c2h2", match.start(), match.end(4), tuple(match.start(group) for group in range(1, 5)), ("Zn2+",), "direct", ""

    loops = [match.start() for match in canonical_matches(EF_HAND, sequence)]
    for start in loops:
        before = bisect_left(loops, start - 52)
        after = bisect_left(loops, start + 24)
        left_pair = before < len(loops) and loops[before] <= start - 24
        right_pair = after < len(loops) and loops[after] <= start + 52
        if left_pair or right_pair:
            yield "ef_hand", start, start + 12, tuple(start + i for i in (0, 2, 4, 11)), ("Ca2+",), "direct", ""

    if len(sequence) <= 240:
        for match in canonical_matches(FERREDOXIN, sequence):
            yield "ferredoxin", match.start(), match.end(4), tuple(match.start(group) for group in range(1, 5)), ("Fe3+", "Fe2+"), "iron_sulfur", "2Fe–2S candidate"


def motif_sites(proteins: dict[str, Protein]) -> list[Site]:
    found = []
    cache = {}
    for protein in proteins.values():
        if protein.digest not in cache:
            cache[protein.digest] = list(motif_records(protein.sequence))
        for kind, start, end, positions, possible, mode, ligand in cache[protein.digest]:
            residues = tuple(f"{protein.sequence[pos]}{pos + 1}" for pos in positions)
            label, citation = MOTIF_TERMS[kind]
            found.append(Site(protein.protein_id, f"motif:{kind}:{start + 1}-{end}", "", possible, 3,
                              residues, mode, f"{label}; {citation}", "motif_screen", ligand))
    return found


def summarize_coverage(profile: str, proteins: dict[str, Protein], sites: list[Site]) -> list[dict]:
    assigned = {(site.ion, site.protein_id) for site in sites if site.ion}
    candidates = {(ion, site.protein_id) for site in sites for ion in site.possible_ions}

    def counts_from(origin: str) -> Counter:
        records = {(ion, site.protein_id) for site in sites if site.origin == origin
                   for ion in ((site.ion,) if site.ion else site.possible_ions)}
        return Counter(ion for ion, _ in records)

    assigned_counts = Counter(ion for ion, _ in assigned)
    candidate_counts = Counter(ion for ion, _ in candidates)
    imported_counts = counts_from("imported")
    reference_counts = counts_from("uniprot")
    return [dict(ion=ion, motif_screened=len(proteins) if profile == "plant" and ion in PLANT_MOTIF_IONS else 0,
                 proteins_with_imported_evidence=imported_counts[ion], reference_evidence_proteins=reference_counts[ion],
                 assigned_proteins=assigned_counts[ion], candidate_proteins=candidate_counts[ion]) for ion in IONS]


def has_ion_coverage(row: dict) -> bool:
    return any(row.get(field, 0) > 0 for field in (
        "motif_screened", "proteins_with_imported_evidence", "reference_evidence_proteins",
    ))


NO_ION_COVERAGE = "No ion evidence available. The run completed FASTA quality checks, and ion binding was unassessed."


def analyze(fasta: TextIO, profile: str, evidence: TextIO | None = None,
            annotations: TextIO | None = None) -> Analysis:
    if profile not in PROFILES:
        raise ValueError(f"Unknown organism profile {profile!r}.")
    proteins = read_fasta(fasta)
    sites = read_sites(evidence, proteins) if evidence is not None else []
    functions = read_annotations(annotations, proteins) if annotations is not None else []
    if profile == "plant":
        motif_results = motif_sites(proteins)
        sites.extend(motif_results)
        motif_annotations = dict.fromkeys((site.protein_id, site.site_id.split(":")[1]) for site in motif_results)
        for protein_id, kind in motif_annotations:
            label, citation = MOTIF_TERMS[kind]
            functions.append(Annotation(protein_id, label, "", "", citation))

    return Analysis(profile, proteins, sites, functions, summarize_coverage(profile, proteins, sites))
