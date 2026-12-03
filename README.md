# MetalProteome

MetalProteome turns a protein FASTA and optional site evidence into an offline report and a verified results ZIP. The first release supports plant FASTAs and reporting on the BSL-1 *M. smegmatis* mc²155 laboratory reference.

The built-in plant screen finds exploratory Cys₂/His₂ zinc-motif candidates. Specific ion assignments come from imported, sequence-checked evidence. The report tracks all 18 ions and shows screening and imported evidence coverage for each. The laboratory-reference profile uses evidence imports. See the [coordination study](https://pubmed.ncbi.nlm.nih.gov/9602113/) and [laboratory reference](https://genomes.atcc.org/genomes/3d9241ec40a3434b).

## Install and run on Windows

From the repository root, with Python 3.11 or newer on your PATH, run these commands in PowerShell.

```powershell
python -m venv .venv
& '.\.venv\Scripts\python.exe' -m pip install -e '.[dev,web]'
& '.\.venv\Scripts\python.exe' -m pytest -q
& '.\.venv\Scripts\python.exe' -m streamlit run app/Home.py --server.address 127.0.0.1
```

Open **Open example run** in the app to explore synthetic sequences and evidence. For your own proteome, select a profile and upload a FASTA. You can add evidence and functional annotations from local TSV files. The app keeps uploads and results on the local machine.

## CLI example

```powershell
& '.\.venv\Scripts\metalproteome.exe' run --profile plant --input examples/plant_demo.fasta --evidence examples/site_evidence.tsv --annotations examples/functional_annotation.tsv --out results/plant-demo
& '.\.venv\Scripts\metalproteome.exe' verify results/plant-demo/results_bundle.zip
& '.\.venv\Scripts\metalproteome.exe' export --run-dir results/plant-demo --out results/plant-demo-repacked.zip
```

`run` requires a new output directory. `export` repackages a completed run and can replace its previous ZIP. Unzip the archive and open `report/index.html`. The archive contains the XLSX and TSV tables, per-ion FASTAs, unresolved and multi-metal lists, descriptive statistics, plot source tables, SVG/PDF/PNG figures, and provenance. Results from actual proteomes should be kept outside the tracked examples.

## Input formats

- **FASTA** uses a unique first token on each header. Original headers are kept. Sequence hashes use uppercase residues without whitespace or a terminal stop symbol. The `tables/protein_qc.tsv` output lists the SHA-256 for every input protein, so a FASTA-only run can prepare the mapping for later imports.
- **Site evidence TSV** uses the headers in [`examples/site_evidence.tsv`](examples/site_evidence.tsv). Match `protein_id` and `sequence_sha256` to the exact submitted sequence and give each site a stable ID. Use one assigned `ion` for tier 1 or 2, or leave `ion` blank and list semicolon-separated `possible_ions`. Write one-letter residues and one-based positions such as `C42;H57`. `source` should identify the evidence release or citation. Supported `binding_mode` values are `direct`, `heme`, `iron_sulfur`, `chlorophyll`, `nucleotide_associated`, `other_cofactor`, and `unspecified`.
- **Functional annotation TSV** uses the headers in [`examples/functional_annotation.tsv`](examples/functional_annotation.tsv). Include the same sequence keys plus a functional description, optional semicolon-separated GO terms or KEGG orthologs, and a source.

Imported tiers retain the analyst's classification. The program validates the sequence hash and residue mapping. Tier 3 is exploratory. A single possible ion at an unresolved site remains a candidate. A no-call FASTA describes the motif screen's scope. Enrichment and de novo prediction for all 18 ions are future phases in [PROMPT.md](PROMPT.md).
