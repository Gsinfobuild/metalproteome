"""Produce tables, sequence views, an offline report, and figure files."""

from collections import Counter, defaultdict
import csv
from dataclasses import asdict
from html import escape
from pathlib import Path
from textwrap import shorten, wrap

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell

from .core import Analysis, IONS, NO_ION_COVERAGE, PROFILES, has_ion_coverage
from .database_details import DETAIL_FIELDS
from .metal_counts import BENCHMARK_FIELDS, COUNT_FIELDS, COUNTING_NOTE, MODE_FIELDS, benchmark_context


SITE_FIELDS = ("protein_id", "site_id", "ion", "possible_ions", "tier", "residues", "binding_mode", "source",
               "origin", "ligand", "evidence_scope")
ANNOTATION_FIELDS = ("protein_id", "function", "go_terms", "kegg_orthologs", "source", "ec_numbers",
                     "interpro_ids", "pfam_ids", "pdb_ids", "subcellular_locations")
COVERAGE_FIELDS = ("ion", "motif_screened", "proteins_with_imported_evidence", "reference_evidence_proteins",
                   "assigned_proteins", "candidate_proteins")
CALL_FIELDS = ("protein_id", "ion", "best_tier", "site_ids")
QC_FIELDS = ("protein_id", "header", "length", "sequence_sha256", "qc_flags")
EXCEL_ROW_LIMIT = 1_048_575


def write_tsv(path: Path, fields: tuple, records: list[dict]):
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def site_rows(analysis: Analysis) -> list[dict]:
    return [asdict(site) | {"possible_ions": ";".join(site.possible_ions), "residues": ";".join(site.residues)}
            for site in analysis.sites]


def call_rows(analysis: Analysis) -> list[dict]:
    grouped = defaultdict(list)
    for site in analysis.sites:
        if site.ion:
            grouped[site.protein_id, site.ion].append(site)
    return [dict(protein_id=protein_id, ion=ion, best_tier=min(site.tier for site in sites),
                 site_ids=";".join(site.site_id for site in sites))
            for (protein_id, ion), sites in sorted(grouped.items())]


def write_workbook(path: Path, tables: list[tuple[str, tuple, list[dict]]]):
    workbook = Workbook(write_only=True)
    index = workbook.create_sheet("Contents")
    index.append(["Table", "Data rows", "Location"])
    for name, fields, records in tables:
        if len(records) > EXCEL_ROW_LIMIT:
            index.append([name, len(records), "Full table in TSV"])
            continue
        index.append([name, len(records), name])
        sheet = workbook.create_sheet(name)
        sheet.freeze_panes = "A2"
        sheet.append(fields)
        for record in records:
            cells = []
            for field in fields:
                value = record[field]
                if isinstance(value, str):
                    cell = WriteOnlyCell(sheet, value=value)
                    cell.data_type = "s"
                    cells.append(cell)
                else:
                    cells.append(value)
            sheet.append(cells)
    workbook.save(path)


def write_fasta(path: Path, analysis: Analysis, headers: dict[str, str]):
    with path.open("w", encoding="utf-8", newline="\n") as output:
        for protein_id, details in headers.items():
            protein = analysis.proteins[protein_id]
            output.write(f">{protein.header}{details}\n")
            output.write("\n".join(wrap(protein.sequence, width=80, break_on_hyphens=False)) + "\n")


def sequence_views(directory: Path, analysis: Analysis, calls: list[dict]) -> dict[str, set[str]]:
    assigned = defaultdict(set)
    by_bucket = defaultdict(dict)
    for call in calls:
        protein_id, ion, tier = call["protein_id"], call["ion"], call["best_tier"]
        assigned[protein_id].add(ion)
        by_bucket[ion, tier][protein_id] = f" | ion={ion};tier={tier}"
    possible = defaultdict(set)
    motif_screened = analysis.profile == "plant"
    for site in analysis.sites:
        possible[site.protein_id].update(site.possible_ions)

    for ion in IONS:
        ion_dir = directory / "by_ion" / ion.replace("+", "plus")
        ion_dir.mkdir(parents=True)
        for tier in (1, 2):
            write_fasta(ion_dir / f"tier{tier}.fasta", analysis, by_bucket[ion, tier])
        candidates = {protein_id: f" | possible_ion={ion};status=unresolved"
                      for protein_id, ions in possible.items() if ion in ions}
        write_fasta(ion_dir / "candidates.fasta", analysis, candidates)

    def ordered_ions(ions: set[str]) -> str:
        return ",".join(ion for ion in IONS if ion in ions)

    multi_metal = {key: f" | ions={ordered_ions(ions)}" for key, ions in assigned.items() if len(ions) > 1}
    unresolved = {key: f" | possible_ions={ordered_ions(ions)}" for key, ions in possible.items() if ions}
    proteins_with_sites = set(assigned) | set(unresolved)
    no_evidence = {key: "" for key in analysis.proteins if key not in proteins_with_sites}
    write_fasta(directory / "multi_metal.fasta", analysis, multi_metal)
    write_fasta(directory / "unresolved.fasta", analysis, unresolved)
    write_fasta(directory / "no_call_in_assessed_scope.fasta", analysis, no_evidence if motif_screened else {})
    write_fasta(directory / "unassessed.fasta", analysis, {} if motif_screened else no_evidence)
    return assigned


def save_figure(figure: Figure, directory: Path, basename: str):
    FigureCanvasAgg(figure)
    for extension in ("svg", "pdf", "png"):
        figure.savefig(directory / f"{basename}.{extension}", dpi=300)


def make_figures(directory: Path, coverage: list[dict], functions: list[dict]):
    fig = Figure(figsize=(10, 4.3), layout="constrained")
    ax = fig.subplots()
    if any(map(has_ion_coverage, coverage)):
        positions = range(len(coverage))
        ax.bar([x - .19 for x in positions], [row["assigned_proteins"] for row in coverage], .38,
               label="Assigned", color="#086b5e")
        ax.bar([x + .19 for x in positions], [row["candidate_proteins"] for row in coverage], .38,
               label="Candidate", color="#b56724")
        ax.set_xticks(positions, [row["ion"] for row in coverage], rotation=45, ha="right")
        ax.set_ylabel("Proteins")
        ax.set_title("Ion assignments and unresolved candidates")
        ax.legend()
        ax.set_ylim(bottom=0, top=max(1, ax.get_ylim()[1]))
    else:
        ax.text(.5, .5, "Ion binding unassessed", ha="center", va="center")
        ax.set_axis_off()
    save_figure(fig, directory, "ions")
    write_tsv(directory / "ions.tsv", COVERAGE_FIELDS, coverage)

    fig = Figure(figsize=(8, 3.5), layout="constrained")
    ax = fig.subplots()
    displayed = functions[:12]
    if displayed:
        ax.barh(range(len(displayed)), [row["proteins"] for row in displayed], color="#086b5e")
        ax.set_yticks(range(len(displayed)), [shorten(row["function"], 56, placeholder="…") for row in displayed])
        ax.invert_yaxis()
        ax.set_xlabel("Proteins with site evidence and annotation")
    else:
        ax.text(.5, .5, "No functional annotations for proteins with site evidence", ha="center")
        ax.set_axis_off()
    ax.set_title("Functional annotations")
    save_figure(fig, directory, "functions")
    write_tsv(directory / "functions.tsv", ("function", "proteins"), displayed)


def html_table(fields: tuple, rows: list[dict], table_id: str) -> str:
    heading = "".join(f'<th scope="col">{escape(field.replace("_", " ").capitalize())}</th>' for field in fields)
    body = "".join("<tr>" + "".join(f"<td>{escape(str(row[field])) if row[field] is not None else '—'}</td>"
                                    for field in fields) + "</tr>"
                   for row in rows)
    return f'<div class="table"><table id="{table_id}"><thead><tr>{heading}</tr></thead><tbody>{body}</tbody></table></div>'


def write_report(path: Path, analysis: Analysis, sites: list[dict], assigned_count: int):
    assessed = any(map(has_ion_coverage, analysis.coverage))
    assignment_summary = f"{assigned_count:,} with an assigned ion" if assessed else "Ion binding unassessed"
    coverage_summary = ("Reviewed UniProtKB binding-site and cofactor evidence can support assignments. "
                        "Automated, GO and domain annotations add exploratory candidates. "
                        "Protein-level evidence carries no residue positions.") if assessed else NO_ION_COVERAGE
    database_link = ('<p><a href="../tables/database_details.tsv">Database details</a> include InterPro entries, '
                     'QuickGO term definitions, and PDBe structure summaries when available.</p>'
                     if analysis.database_details else "")
    metal_section = ""
    if metal_report := analysis.metal_report:
        metal_section = f"<h2>Metal counts</h2><p>{COUNTING_NOTE}</p>" + html_table(COUNT_FIELDS, metal_report.counts, "metals")
        if metal_report.binding_modes:
            metal_section += ('<details><summary>Binding modes</summary><p>A protein can appear in multiple binding modes.</p>'
                              + html_table(MODE_FIELDS, metal_report.binding_modes, "binding-modes") + "</details>")
        if metal_report.comparison:
            context = benchmark_context(len(analysis.proteins), metal_report.external_input_proteins)
            metal_section += (f"<h2>External benchmark</h2><p>{context} Treat the reported totals as a comparison of counts.</p>"
                              + html_table(BENCHMARK_FIELDS, metal_report.comparison, "benchmark"))
    path.write_text(f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>MetalProteome results</title>
<style>
:root {{ color-scheme: light dark; font: 16px/1.5 system-ui, sans-serif; }}
body {{ max-width: 1120px; margin: 32px auto; padding: 0 20px; }}
h1, h2 {{ line-height: 1.15; }} h2 {{ margin-top: 38px; }}
header {{ border-bottom: 3px solid #207767; padding-bottom: 12px; }}
.figures {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 400px), 1fr)); gap: 16px; }}
img {{ max-width: 100%; background: white; }} .table {{ overflow: auto; }}
table {{ border-collapse: collapse; width: 100%; text-align: left; }}
th, td {{ border-bottom: 1px solid #8886; padding: .4rem .6rem; overflow-wrap: anywhere; }}
input {{ font: inherit; margin: .4rem; padding: .3rem; }}
</style>
<header><h1>MetalProteome results</h1><p>{escape(analysis.organism or PROFILES[analysis.profile])} · {len(analysis.proteins):,} input proteins · {assignment_summary}</p></header>
<h2>Ion coverage</h2><p>{coverage_summary}</p>
{html_table(COVERAGE_FIELDS, analysis.coverage, 'coverage')}
{metal_section}
<h2>Figures</h2><div class="figures"><img src="../figures/ions.svg" alt="Proteins with assigned or candidate ions by ion"><img src="../figures/functions.svg" alt="Counts by functional annotation"></div>
<h2>Binding evidence</h2><label for="query">Filter by protein, ion, or evidence</label><input id="query" type="search">
<p>{len(sites):,} evidence records. See <a href="../tables/master_table.tsv">protein × ion assignments</a>, <a href="../tables/functional_annotation.tsv">functional annotation</a>, or the <a href="../tables/results.xlsx">workbook</a>.</p>
{database_link}
{html_table(SITE_FIELDS, sites, 'sites')}
<script>
const query = document.getElementById('query');
const rows = Array.from(document.querySelectorAll('#sites tbody tr'));
query.addEventListener('input', () => {{
  const term = query.value.trim().toLowerCase();
  rows.forEach(row => {{ row.hidden = !row.textContent.toLowerCase().includes(term); }});
}});
</script></html>
""", encoding="utf-8")


def write_results(directory: Path, analysis: Analysis):
    tables = directory / "tables"
    statistics = directory / "statistics"
    figures = directory / "figures"
    report = directory / "report"
    sequences = directory / "sequences"
    for folder in (tables, statistics, figures, report, sequences):
        folder.mkdir()

    sites = site_rows(analysis)
    calls = call_rows(analysis)
    annotations = [asdict(annotation) for annotation in analysis.annotations]
    qc = [dict(protein_id=p.protein_id, header=p.header, length=len(p.sequence), sequence_sha256=p.digest,
               qc_flags=";".join(p.qc_flags)) for p in analysis.proteins.values()]
    assigned = sequence_views(sequences, analysis, calls)

    tiers = Counter((call["ion"], call["best_tier"]) for call in calls)
    combination_counts = Counter(";".join(ion for ion in IONS if ion in ions)
                                 for ions in assigned.values() if len(ions) > 1)
    residue_counts = Counter((site.ion or "unresolved", residue[0])
                             for site in analysis.sites for residue in site.residues)
    proteins_with_sites = {site.protein_id for site in analysis.sites}
    unique_functions = {(item.function, item.protein_id) for item in analysis.annotations
                        if item.function and item.protein_id in proteins_with_sites}
    functions = [dict(function=label, proteins=count) for label, count in
                 sorted(Counter(label for label, _ in unique_functions).items(), key=lambda pair: (-pair[1], pair[0]))]

    workbook_tables = [
        ("Coverage", COVERAGE_FIELDS, analysis.coverage), ("Assignments", CALL_FIELDS, calls),
        ("Sites", SITE_FIELDS, sites), ("Annotations", ANNOTATION_FIELDS, annotations),
        ("Protein QC", QC_FIELDS, qc), ("Function counts", ("function", "proteins"), functions),
    ]
    if analysis.database_details:
        write_tsv(tables / "database_details.tsv", DETAIL_FIELDS, analysis.database_details)
        workbook_tables.append(("Database details", DETAIL_FIELDS, analysis.database_details))
    if metal_report := analysis.metal_report:
        for filename, sheet, fields, rows in (
            ("metal_counts", "Metal counts", COUNT_FIELDS, metal_report.counts),
            ("metal_binding_modes", "Metal binding modes", MODE_FIELDS, metal_report.binding_modes),
        ):
            write_tsv(tables / f"{filename}.tsv", fields, rows)
            workbook_tables.append((sheet, fields, rows))
        if metal_report.comparison:
            write_tsv(tables / "benchmark_comparison.tsv", BENCHMARK_FIELDS, metal_report.comparison)
            workbook_tables.append(("External comparison", BENCHMARK_FIELDS, metal_report.comparison))
    write_tsv(tables / "ion_coverage.tsv", COVERAGE_FIELDS, analysis.coverage)
    write_tsv(tables / "master_table.tsv", CALL_FIELDS, calls)
    write_tsv(tables / "sites.tsv", SITE_FIELDS, sites)
    write_tsv(tables / "functional_annotation.tsv", ANNOTATION_FIELDS, annotations)
    write_tsv(tables / "protein_qc.tsv", QC_FIELDS, qc)
    write_tsv(tables / "data_dictionary.tsv", ("field", "definition"), [
        {"field": field, "definition": description} for field, description in (
            ("protein_id", "First whitespace-delimited token of the submitted FASTA header"),
            ("header", "Original FASTA header"),
            ("length", "Residue count after normalization and terminal stop removal"),
            ("sequence_sha256", "SHA-256 of the uppercase normalized protein sequence"),
            ("qc_flags", "Semicolon-separated flags for sequence normalization or quality"),
            ("site_id", "Unique site identifier within the submitted protein"),
            ("ion", "Assigned ion, or blank at an unresolved site"),
            ("possible_ions", "Semicolon-separated exploratory or alternate ion labels"),
            ("tier", "1 imported experimental assertion, 2 imported supported inference, 3 exploratory"),
            ("best_tier", "Strongest assigned evidence tier across the listed sites"),
            ("site_ids", "Semicolon-separated IDs for sites supporting an assignment"),
            ("residues", "Semicolon-separated one-letter amino acids and one-based positions"),
            ("binding_mode", "Direct coordination or the specified cofactor association"),
            ("source", "Evidence citation or name of the exploratory screen"),
            ("origin", "Analyst evidence import, built-in motif screen, or UniProtKB lookup"),
            ("ligand", "Recorded chemical ligand or cofactor label when available"),
            ("evidence_scope", "Localized site or protein-level evidence without a defined binding site"),
            ("motif_screened", "Input proteins screened by an available motif method for the ion"),
            ("proteins_with_imported_evidence", "Unique proteins named by imported records for the ion"),
            ("reference_evidence_proteins", "Unique proteins with matching reviewed or automated UniProtKB evidence for the ion"),
            ("assigned_proteins", "Unique proteins with a specific ion assignment"),
            ("candidate_proteins", "Unique proteins with the ion listed as a possibility at any unresolved site"),
            ("metal", "Chemical element across configured oxidation states or Any metal across all configured ions"),
            ("assessment", "Assessed when at least one ion for the element had screening or evidence"),
            ("experimental_proteins", "Unique proteins with a tier 1 assignment for the metal"),
            ("supported_inference_only_proteins", "Unique proteins with tier 2 assignments and no tier 1 assignment for the metal"),
            ("candidate_only_proteins", "Unique proteins with candidate evidence and no assignment for the metal"),
            ("proteins_with_evidence", "Unique proteins with a specific assignment or candidate evidence for the metal"),
            ("heme_or_iron_sulfur_proteins", "Unique proteins with heme or iron-sulfur evidence for the metal"),
            ("external_proteins", "Aggregate protein count supplied in the external benchmark TSV"),
            ("function", "Imported functional description or exploratory motif label"),
            ("go_terms", "Imported semicolon-separated Gene Ontology terms"),
            ("kegg_orthologs", "Imported semicolon-separated KEGG Orthology identifiers"),
            ("ec_numbers", "Semicolon-separated enzyme classifications reported by UniProtKB"),
            ("interpro_ids", "Semicolon-separated InterPro family, domain or site identifiers"),
            ("pfam_ids", "Semicolon-separated Pfam family identifiers"),
            ("pdb_ids", "Semicolon-separated PDB cross-references reported by UniProtKB"),
            ("subcellular_locations", "Semicolon-separated locations annotated on the matched UniProtKB entry"),
            ("ions", "Semicolon-separated combination of assigned ions"),
            ("proteins", "Count of unique proteins in the row's category"),
            ("residue", "One-letter amino acid code"),
            ("observations", "Residue labels counted across site records"),
        )
    ])
    write_tsv(statistics / "counts_by_ion_tier.tsv", ("ion", "best_tier", "proteins"),
              [dict(ion=ion, best_tier=tier, proteins=tiers[ion, tier]) for ion in IONS for tier in (1, 2)])
    write_tsv(statistics / "multi_metal_combinations.tsv", ("ions", "proteins"),
              [dict(ions=ions, proteins=count) for ions, count in sorted(combination_counts.items())])
    write_tsv(statistics / "residue_composition.tsv", ("ion", "residue", "observations"),
              [dict(ion=ion, residue=residue, observations=count) for (ion, residue), count in sorted(residue_counts.items())])
    write_tsv(statistics / "function_counts.tsv", ("function", "proteins"), functions)
    write_workbook(tables / "results.xlsx", workbook_tables)
    make_figures(figures, analysis.coverage, functions)
    write_report(report / "index.html", analysis, sites, len(assigned))
    (directory / "README.txt").write_text(
        "MetalProteome results\n\nOpen report/index.html after extracting the ZIP.\n"
        "\nTier 1 is recorded experimental evidence. Tier 2 is supported inference. Tier 3 is exploratory. "
        "Imported tiers are analyst-supplied. Reviewed UniProtKB tiers use evidence codes. Automated records are exploratory. "
        "Sequence checks verify identity and residue numbering. Protein-level cofactor comments have no residue positions.\n"
        "\nThe master table contains one row per assigned protein and ion. Its best_tier is the minimum "
        "tier across assigned sites. The sites table also records unresolved possible ions. Residues are "
        "one-based labels on the submitted protein after terminal stop removal, separated by semicolons.\n"
        "\nThe plant profile screens for Cys2/His2, paired EF-hand, and 2Fe–2S ferredoxin motif candidates. "
        "A no-call FASTA covers that assessed scope. Microbial uploads and laboratory references report evidence coverage. "
        "No file in this run represents a confirmed negative or an independently validated all-ion scan.\n"
        "\nFunctional annotations come from imports, motifs, or matched reference entries. "
        "When available, database_details.tsv describes public cross-references and provenance/run.json records lookup coverage. "
        "Function and residue counts "
        "are descriptive. Enrichment requires a separately validated background.\n",
        encoding="utf-8",
    )
