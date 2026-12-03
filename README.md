# MetalProteome

MetalProteome turns a protein FASTA or a cataloged reference proteome into an offline report and a verified results ZIP. Choose from 100 land-plant species and two mycobacterial laboratory strains, *M. smegmatis* mc²155 and *M. aurum* NCTC 10437.

The plant screen flags exploratory Cys₂/His₂ zinc, paired EF-hand calcium, and plant-type iron–sulfur candidates. Reference lookup uses UniProtKB binding features and protein-level cofactor annotations. Reviewed evidence can support an assignment. Automated UniProtKB annotations appear as exploratory candidates. Specific assignments across the 18 configured ions depend on available experimental, curated, or imported evidence. Coverage varies by proteome and ion. [Zinc coordination](https://pubmed.ncbi.nlm.nih.gov/9602113/) · [EF-hand calcium sites](https://pmc.ncbi.nlm.nih.gov/articles/PMC4780646/) · [Plant-type ferredoxins](https://pmc.ncbi.nlm.nih.gov/articles/PMC4002152/)

## Install and run on Windows

From the repository root, with Python 3.11 or newer on your PATH, run these commands in PowerShell.

```powershell
python -m venv .venv
& '.\.venv\Scripts\python.exe' -m pip install -e '.[dev,web]'
& '.\.venv\Scripts\python.exe' -m pytest -q
& '.\.venv\Scripts\python.exe' -m streamlit run app/Home.py --server.address 127.0.0.1
```

Open **Open example run** in the app to explore synthetic sequences and evidence. Choose **UniProt reference** and search the **Reference organism** picker by name or proteome ID, such as `UP000000757` for *M. smegmatis* mc²155. To use your own protein FASTA, choose **Upload FASTA**, then **Plants** or **Microbes**. **Reference evidence** compares an upload with a supported reference while keeping the submitted FASTA as the analysis input. For laboratory microbial lookups, every uploaded record must match the selected reference by UniProt accession and exact sequence. Other nonpathogenic microbial uploads use a supplied site-evidence TSV for ion assignments. Both upload profiles accept a functional annotation TSV. The app keeps uploads and results on the local machine.

Open **Mycobacterial taxonomy** in the sidebar to look up the listed species and strains in NCBI Taxonomy.

## CLI example

```powershell
& '.\.venv\Scripts\metalproteome.exe' run --profile plant --input examples/plant_demo.fasta --evidence examples/site_evidence.tsv --annotations examples/functional_annotation.tsv --out results/plant-demo
& '.\.venv\Scripts\metalproteome.exe' verify results/plant-demo/results_bundle.zip
& '.\.venv\Scripts\metalproteome.exe' export --run-dir results/plant-demo --out results/plant-demo-repacked.zip
& '.\.venv\Scripts\metalproteome.exe' organisms --group plant
& '.\.venv\Scripts\metalproteome.exe' run --reference UP000006548 --out results/arabidopsis-reference
& '.\.venv\Scripts\metalproteome.exe' run --input my_plant.fasta --match-reference UP000006548 --out results/my-plant
```

`run` requires a new output directory. `export` repackages a completed run and can replace its previous ZIP. Unzip the archive and open `report/index.html`. The archive contains the XLSX and TSV tables, per-ion FASTAs, unresolved and multi-metal lists, descriptive statistics, plot source tables, SVG/PDF/PNG figures, and provenance. Results from actual proteomes should be kept outside the tracked examples.

## Metal counts and external benchmarks

The **Metal counts** tab summarizes plant runs and cataloged laboratory-reference runs. It counts each protein once per element across oxidation states and once in **Any metal** across all configured ions. Assignments are broken down into proteins with experimental assignments and proteins with supported inferences only. Candidate-only and heme or iron–sulfur counts help explain differences between tools. Binding modes can overlap for a protein. **Unassessed** indicates that the run lacked screening or evidence for the element.

Under **External benchmark**, upload a tab-separated file with `metal` and `proteins` headers, or use `--benchmark` on the CLI. Enter the reported total as `Any metal`, element totals as `Fe`, `Zn`, `Cu` or another configured element, and optionally the input size as `Input proteins`. Use one row per label. The report places external totals next to both assignment counts and counts with any evidence. A protein-level comparison requires matching accessions or sequences and comparable evidence criteria. The ZIP includes `metal_counts.tsv`, `metal_binding_modes.tsv`, and `benchmark_comparison.tsv` when a benchmark is supplied. These tables also appear in the workbook and offline report.

## Reference catalog and evidence

The [catalog](src/metalproteome/data/organisms.tsv) uses one reference proteome per land-plant species selected from UniProt release 2026_04, including model species and major crops. The two laboratory references match the strains listed by ATCC. The first run for a given UniProt release downloads and caches the selected reference FASTA and evidence. Repeat runs check the current release before reusing the snapshot. Each run records its assembly, identifiers, release, checksums, and fetch time. The catalog adapts UniProt data under CC BY 4.0. [UniProt reference proteomes](https://www.uniprot.org/help/proteome) · [UniProt license](https://www.uniprot.org/help/license) · [ATCC mc²155](https://www.atcc.org/products/700084) · [ATCC NCTC 10437](https://www.atcc.org/products/23366)

Records retain their ligand and ECO codes. A unique exact sequence match with a different FASTA identifier can support plant evidence transfer at Tier 2 or 3. Protein-level cofactor records leave residue positions blank, and competing metal cofactors are candidates unless site evidence supports an assignment. Selected ion-specific GO terms, InterPro signatures, and annotated zinc-finger features add protein-level candidates with the contributing identifiers recorded. Heme and iron–sulfur annotations retain unresolved iron oxidation state. Chlorophyll annotations record Mg as cofactor-associated. Coverage tables count reference, imported, and motif evidence independently. An upload with no ion evidence is marked **Unassessed** and still produces its FASTA quality report. [UniProtKB ligand annotation model](https://academic.oup.com/bioinformatics/article/39/1/btac793/6885442) · [InterPro entries](https://www.ebi.ac.uk/training/online/courses/interpro-functional-and-structural-analysis/what-is-an-interpro-entry/)

The annotation TSV and workbook include GO terms, EC numbers, InterPro and Pfam identifiers, PDB cross-references, and subcellular locations where available for the matched UniProtKB entry. The **Database details** table provides InterPro entry names and types, QuickGO term definitions, and PDBe structure titles and experimental methods. These lookups use public cross-reference IDs from matched UniProtKB entries. Uploads stay local. Metadata lookups are cached for 24 hours, and a missing provider is recorded in the run provenance. Functional and domain candidates remain Tier 3. [InterPro data downloads](https://www.ebi.ac.uk/training/online/courses/interpro-quick-tour/getting-data-from-interpro/) · [QuickGO API](https://www.ebi.ac.uk/QuickGO/api/example.html) · [PDBe API](https://www.ebi.ac.uk/pdbe/pdbe-rest-api)

Caches live in `.local-tools/metalproteome-cache` under the working directory. Set `METALPROTEOME_CACHE_DIR` to use a different location.

## Input formats

- **FASTA** uses a unique first token on each header. Original headers are kept. Sequence hashes use uppercase residues without whitespace or a terminal stop symbol. The `tables/protein_qc.tsv` output lists the SHA-256 for every input protein, so a FASTA-only run can prepare the mapping for later imports.
- **Site evidence TSV** uses the headers in [`examples/site_evidence.tsv`](examples/site_evidence.tsv). Match `protein_id` and `sequence_sha256` to the exact submitted sequence and give each site a stable ID. Use one assigned `ion` for tier 1 or 2, or leave `ion` blank and list semicolon-separated `possible_ions`. Write one-letter residues and one-based positions such as `C42;H57`. `source` should identify the evidence release or citation. Supported `binding_mode` values are `direct`, `heme`, `iron_sulfur`, `chlorophyll`, `nucleotide_associated`, `other_cofactor`, and `unspecified`.
- **Functional annotation TSV** uses the headers in [`examples/functional_annotation.tsv`](examples/functional_annotation.tsv). Include the same sequence keys plus a functional description, optional semicolon-separated GO terms or KEGG orthologs, and a source.

Imported tiers retain the analyst's classification. The program validates the sequence hash and residue mapping. Tier 3 is exploratory. A single possible ion at an unresolved site remains a candidate. A no-call FASTA describes the motif screen's scope. Enrichment and additional de novo predictors are future phases in [PROMPT.md](PROMPT.md).
