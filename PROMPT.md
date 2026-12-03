# MetalProteome development brief

Build a local tool that accepts a whole protein FASTA and profile metadata, evaluates metal-binding evidence for the 18 specified ions, reports function and provenance, and automatically exports a verified results ZIP. Support plant studies and laboratory-reference mycobacterial studies. Start with Arabidopsis and a BSL-1 *M. smegmatis* reference.

First phase. Deliver FASTA QC, an exploratory plant motif screen, imports for site-level evidence and functional annotations, the results tables, per-ion and unresolved FASTAs, statistics, figures, an offline report, a CLI, and a local Streamlit UI. Use evidence tiers and report which ions actually have coverage. Support testable export and verification independently of analysis.

Second phase. Add calcium and plant-type iron–sulfur motif candidates, a versioned reference catalog for 100 land-plant species and the vetted laboratory strains, and exact sequence matching to reviewed UniProtKB binding records. Preserve cofactors and ambiguous oxidation states. Record data provenance and evidence coverage by ion.

Following phases. Add adapters for InterPro and curated homology, then assess structure and machine-learning adapters against family-held-out benchmarks. Add profile-specific localization and enrichment using a documented background. Keep probabilities unset until calibrated for the relevant ion and profile.
