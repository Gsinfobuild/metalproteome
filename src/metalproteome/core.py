"""Parse proteomes and normalize evidence against the submitted sequences."""

from collections import Counter
import csv
from dataclasses import dataclass
from hashlib import sha256
import re
from typing import Iterable, TextIO


IONS = (
    "Ca2+", "Cu2+", "Fe3+", "Mg2+", "Mn2+", "Zn2+", "Cd2+", "Fe2+", "Ni2+",
    "Hg2+", "Co2+", "Cu+", "Au+", "Ba2+", "Pb2+", "Pt2+", "Sm3+", "Sr2+",
)
PROFILES = {"plant": "Plant", "smegmatis": "M. smegmatis mc²155 laboratory reference"}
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


@dataclass(frozen=True)
class Annotation:
    protein_id: str
    function: str
    go_terms: str
    kegg_orthologs: str
    source: str


@dataclass
class Analysis:
    profile: str
    proteins: dict[str, Protein]
    sites: list[Site]
    annotations: list[Annotation]
    coverage: list[dict]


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
            if not key[1] or key[1].startswith("motif:") or key in keys:
                raise ValueError("Provide a unique site ID per protein without the reserved 'motif:' prefix.")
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


def motif_sites(proteins: dict[str, Protein]) -> list[Site]:
    found = []
    cache = {}
    for protein in proteins.values():
        if protein.digest not in cache:
            matches = []
            for match in ZINC_FINGER.finditer(protein.sequence):
                end = match.end(4)
                if set(protein.sequence[match.start():end]) <= CANONICAL:
                    residues = tuple(f"{match[group]}{match.start(group) + 1}" for group in range(1, 5))
                    matches.append((match.start() + 1, end, residues))
            cache[protein.digest] = matches
        for start, end, residues in cache[protein.digest]:
            found.append(Site(protein.protein_id, f"motif:c2h2:{start}-{end}", "", ("Zn2+",), 3,
                              residues, "direct", "Plant Cys2/His2 spacing heuristic", "motif_screen"))
    return found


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
        for protein_id in dict.fromkeys(site.protein_id for site in motif_results):
            functions.append(Annotation(protein_id, "Cys2/His2 motif candidate", "", "", "Plant motif screen"))

    assigned = Counter((site.ion, site.protein_id) for site in sites if site.ion)
    candidates = {(ion, site.protein_id) for site in sites for ion in site.possible_ions}
    imported = {(ion, site.protein_id) for site in sites if site.origin == "imported"
                for ion in (site.possible_ions if not site.ion else (site.ion,))}
    assigned_counts = Counter(ion for ion, _ in assigned)
    candidate_counts = Counter(ion for ion, _ in candidates)
    imported_counts = Counter(ion for ion, _ in imported)
    coverage = [dict(ion=ion, motif_screened=len(proteins) if profile == "plant" and ion == "Zn2+" else 0,
                     proteins_with_imported_evidence=imported_counts[ion], assigned_proteins=assigned_counts[ion],
                     candidate_proteins=candidate_counts[ion]) for ion in IONS]
    return Analysis(profile, proteins, sites, functions, coverage)
