"""Summarize existing evidence by chemical element and compare external totals."""

from collections import defaultdict
import csv
from dataclasses import dataclass
import re
from typing import TextIO

from .core import IONS, Analysis, has_ion_coverage


ALL_METALS = "Any metal"
INPUT_PROTEINS = "Input proteins"
ELEMENT_FOR_ION = {ion: re.sub(r"[0-9+]+$", "", ion) for ion in IONS}
METALS = tuple(dict.fromkeys((ALL_METALS, "Fe", "Zn", "Cu", *ELEMENT_FOR_ION.values())))
COUNT_FIELDS = ("metal", "assessment", "assigned_proteins", "experimental_proteins", "supported_inference_only_proteins",
                "candidate_only_proteins", "proteins_with_evidence", "heme_or_iron_sulfur_proteins")
MODE_FIELDS = ("metal", "binding_mode", "proteins")
BENCHMARK_FIELDS = ("metal", "assessment", "external_proteins", "assigned_proteins", "proteins_with_evidence")
COUNTING_NOTE = ("Each label counts unique proteins across oxidation states. Proteins can appear under multiple metals. "
                 "Assessed means at least one ion for the element had screening or evidence.")


@dataclass
class MetalReport:
    counts: list[dict]
    binding_modes: list[dict]
    comparison: list[dict]
    external_input_proteins: int | None


def read_benchmark(source: TextIO) -> dict[str, int]:
    table = csv.DictReader(source, delimiter="\t")
    if table.fieldnames != ["metal", "proteins"]:
        raise ValueError("Benchmark TSV must have metal and proteins columns, in that order.")
    totals = {}
    for row in table:
        metal = (row["metal"] or "").strip()
        count = (row["proteins"] or "").strip()
        if metal not in (*METALS, INPUT_PROTEINS) or metal in totals:
            raise ValueError(f"Unknown or repeated benchmark label {metal!r} on line {table.line_num}.")
        if None in row or re.fullmatch(r"[0-9]+", count) is None:
            raise ValueError(f"Expected a nonnegative whole protein count on line {table.line_num}.")
        totals[metal] = int(count)
    if not set(totals).intersection(METALS):
        raise ValueError("Benchmark TSV must include at least one metal total.")
    external_input = totals.get(INPUT_PROTEINS)
    if external_input is not None and any(count > external_input for count in totals.values()):
        raise ValueError("A benchmark total exceeds the external input protein count.")
    return totals


def summarize_metals(analysis: Analysis, benchmark: dict[str, int]) -> MetalReport:
    assigned, experimental, candidates = defaultdict(set), defaultdict(set), defaultdict(set)
    by_mode = defaultdict(set)
    covered = {ELEMENT_FOR_ION[row["ion"]] for row in analysis.coverage if has_ion_coverage(row)}
    if covered:
        covered.add(ALL_METALS)

    for site in analysis.sites:
        ions = (site.ion,) if site.ion else site.possible_ions
        for metal in {ALL_METALS, *(ELEMENT_FOR_ION[ion] for ion in ions)}:
            if site.ion:
                assigned[metal].add(site.protein_id)
                if site.tier == 1:
                    experimental[metal].add(site.protein_id)
            else:
                candidates[metal].add(site.protein_id)
            by_mode[metal, site.binding_mode].add(site.protein_id)

    counts, comparison = [], []
    for metal in METALS:
        with_evidence = assigned[metal] | candidates[metal]
        cofactors = by_mode.get((metal, "heme"), set()) | by_mode.get((metal, "iron_sulfur"), set())
        assessment = "Assessed" if metal in covered else "Unassessed"
        row = dict(metal=metal, assessment=assessment, assigned_proteins=len(assigned[metal]),
                   experimental_proteins=len(experimental[metal]),
                   supported_inference_only_proteins=len(assigned[metal] - experimental[metal]),
                   candidate_only_proteins=len(candidates[metal] - assigned[metal]),
                   proteins_with_evidence=len(with_evidence), heme_or_iron_sulfur_proteins=len(cofactors))
        counts.append(row)
        if metal in benchmark:
            comparison.append(dict(metal=metal, assessment=assessment, external_proteins=benchmark[metal],
                                   assigned_proteins=row["assigned_proteins"] if metal in covered else None,
                                   proteins_with_evidence=row["proteins_with_evidence"] if metal in covered else None))

    binding_modes = [dict(metal=metal, binding_mode=mode, proteins=len(proteins))
                     for (metal, mode), proteins in sorted(by_mode.items())]
    return MetalReport(counts, binding_modes, comparison, benchmark.get(INPUT_PROTEINS))


def benchmark_context(input_count: int, external_count: int | None) -> str:
    if external_count is None:
        return f"MetalProteome analyzed {input_count:,} proteins. External input size was unspecified."
    return (f"MetalProteome analyzed {input_count:,} proteins. The benchmark lists {external_count:,} input proteins. "
            "Verify matching accessions or sequences for a protein-level comparison.")
