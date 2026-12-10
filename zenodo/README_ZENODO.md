# Zenodo Replication Package — *Mammalian host–virus interfaces split between biophysically remodeling barriers and invariant hijacked cofactors*

**Authors:** Sergei L. Kosakovsky Pond, Steven Weaver, Anton Nekrutenko, and Darren P. Martin  
**Correspondence:** `spond@temple.edu`  
**Zenodo DOI (Version 2.0.0):** `10.5281/zenodo.25030536` (`https://doi.org/10.5281/zenodo.25030536`) | **Concept DOI (All Versions):** `10.5281/zenodo.24950758` (`https://doi.org/10.5281/zenodo.24950758`)  
**Code License:** MIT | **Data, Structural Annotations, Figures, and Manuscript License:** CC-BY-4.0

---

## 1. Overview

This Zenodo replication package contains the complete primary datasets across **80 mammalian host–virus gene families** (`5,526` orthologous coding sequences, `56,020` aligned codon columns), heavy-atom contact and unbound Shrake–Rupley relative solvent accessibility (`RSA`) maps across **74 three-dimensional human–viral Protein Data Bank complexes** (`23,943` resolved human residues, `2,111` direct $\le 4.5$\,\AA\ viral contacts), evolutionary inference outputs (`WALRUS` and `S-PRIME` in HyPhy 3), neutral, Grantham-purifying, and planted-selection indel simulation suites (`75` simulated alignments), quantitative synthesis scripts, figure and LaTeX table generators, manuscript LaTeX sources, and agentic workflow / adversarial peer-review prompts for the study:

> **Mammalian host–virus interfaces split between biophysically remodeling barriers and invariant hijacked cofactors**  
> Sergei L. Kosakovsky Pond, Steven Weaver, Anton Nekrutenko, and Darren P. Martin

Every single statistic, odds ratio, bootstrap standard error, false-positive rate, power/precision metric, regression coefficient, table cell, and plotted glyph in the manuscript and Supporting Information is generated deterministically from the executed data files and scripts included in this archive (zero synthetic curves or hardcoded numbers).

---

## 2. Package Directory Structure

```text
unalignable-arms-race-zenodo-v2.0/
├── .zenodo.json                         # Zenodo deposit metadata (creators, license, keywords, identifiers)
├── CITATION.cff                         # Citation File Format (v1.2.0) metadata
├── README.md                            # Repository quick reference
├── zenodo/
│   ├── README_ZENODO.md                 # Comprehensive Zenodo replication guide (this file)
│   ├── DATA_PROVENANCE.md               # Auditable provenance & accession ledger for all 80 genes & 74 PDBs
│   ├── AGENT_PROMPTS_AND_WORKFLOW.md    # End-to-end agentic prompts, style linting, and BARS review log
│   ├── REPRODUCE.sh                     # One-command reproduction script (--from-results or --from-scratch)
│   ├── PACKAGE_SUMMARY.json             # File counts, total byte sizes, and verification status
│   ├── MANIFEST.sha256                  # SHA-256 cryptographic checksums of every archived file
│   └── prompts/                         # Style specifications, deterministic prose linter, & review logs
├── data/
│   ├── assemblies_and_species.tsv       # Mammalian genome assembly metadata (species, order, accession)
│   ├── raw_cds/                         # 80 unaligned mammalian CDS FASTAs (*_unaligned.fa) & taxon manifests
│   └── ground_truth/
│       ├── option_a_pdb_screen.json         # Pre-inference UniProt (596 genes) x RCSB PDB (14,191 entries) screen
│       ├── option_a_cohort_manifest.json    # Locked 80-gene host-virus panel & functional cohort assignments
│       ├── option_a_ground_truth.json       # Exact heavy-atom PDB contact distances & loop coordinates (all 80 loci)
│       ├── option_a_rsa.json                # Unbound monomer & homooligomer Shrake-Rupley RSA (23,943 residues)
│       └── pdb_cache/                       # Cached RCSB mmCIF coordinate files (*.cif.gz) for all admitted complexes
├── results/
│   ├── walrus/                          # HyPhy 3 WALRUS JSONs & MAP codon MSAs across all 80 host-virus loci
│   ├── prime/                           # HyPhy 3 S-PRIME (5PROP, --shrinkage 0.5) JSONs across all 80 loci
│   ├── legacy_foil/                     # Symmetrized MAFFT v7 (--auto) codon MSAs + HyPhy 3 characterize JSONs
│   ├── nospr/                           # SPR-disabled (--no-spr) sensitivity JSONs and MSAs
│   ├── neutral_indel_sims/              # 25 strictly neutral (omega = 1.0) indel simulations (WALRUS, MAFFT, S-PRIME)
│   ├── purifying_indel_sims/            # 25 Grantham-weighted purifying-selection (omega <= 0.49) indel simulations
│   ├── power_indel_sims/                # 25 planted omega > 1 + two-state toggling indel simulations & origin truths
│   ├── option_a_80gene_master_synthesis.json  # Master 80-gene / 74-PDB ledger consumed by table & figure scripts
│   ├── power_adjusted_cohort_glm.json         # Fourfold T4 & effective-taxa Negative Binomial regressions (80 genes)
│   ├── sprime_biophysical_validation.json     # S-PRIME symmetry, RSA, and 24-receptor partition metrics
│   ├── remodeled_viral_contacts_53.json       # Unfiltered catalog of all 53 remodeled <= 4.5 A contacts
│   └── bars_v4_statistical_audit.json         # Firth penalized models, cluster CIs, contact x partner interaction, & ISG15 split
├── scripts/
│   ├── screen_expanded_arms_race_pdb.py # Pre-inference Swiss-Prot x RCSB PDB heavy-atom structural screen
│   ├── curate_option_a_panel.py         # Mammalian RefSeq ortholog curation, atomic distances, and unbound RSA
│   ├── run_option_a_batch.py            # End-to-end HyPhy 3 WALRUS + S-PRIME batch runner
│   ├── synthesize_option_a.py           # Master quantitative synthesis across all 80 genes, 74 PDBs, & 75 sims
│   ├── power_adjusted_cohort_glm.py     # Neutral T4-adjusted Negative Binomial & Logit cohort models
│   ├── sprime_biophysical_validation.py # Formal S-PRIME biophysical axis & 3D compartment validation
│   ├── bars_v4_statistical_audit.py     # Firth logistic models, cluster bootstraps, LOO, & contact interaction
│   ├── generate_candidate_tables.py     # Generates Table 2, S5 Table, & remodeled_viral_contacts_53.json
│   ├── generate_science_tables.py       # Generates manuscript/table1_summary.tex & tables_supplement_generated.tex
│   ├── generate_science_figures.py      # Generates all 6 Type-42 vector PDF and 280-dpi PNG figures
│   └── build_zenodo_package.py          # Assembles checksummed Zenodo archive & verifies SHA-256 manifest
├── figures/                             # 280-dpi white-background PNG renders of Fig 1-4 and S1-S2 Fig
└── manuscript/
    ├── main.tex / main.pdf              # PLOS Biology main manuscript source and compiled PDF
    ├── supplement.tex / supplement.pdf  # Supporting Information (S1 Text, S1-S2 Fig, S1-S5 Table) source & PDF
    ├── table1_summary.tex               # Auto-generated Table 1 (streamlined 2-panel format)
    ├── table2_candidates.tex            # Auto-generated Table 2 (18 newly nominated candidates)
    ├── tables_supplement_generated.tex  # Auto-generated S1-S4 Tables
    ├── table_s5_all_contacts.tex        # Auto-generated S5 Table (all 53 remodeled contacts + raw p & Grantham D)
    ├── references.bib                   # Complete BibTeX bibliography
    └── figures/                         # Type-42 TrueType vector PDFs embedded in main.pdf & supplement.pdf
```

---

## 3. Software & Environment Requirements

### Fast Synthesis, Table/Figure Regeneration, Style Linting, and PDF Compilation (`< 30 seconds`)
- **Python** `>= 3.9` with:
  - `numpy` (`>= 1.22`)
  - `scipy` (`>= 1.8`)
  - `pandas` (`>= 1.5`)
  - `statsmodels` (`>= 0.13`)
  - `matplotlib` (`>= 3.5`)
  - `pypdf` (`>= 3.0`, fallback PDF merger alongside optional Ghostscript `gs`)
- **TeX Live** (`2020+` recommended) with `pdflatex`, `bibtex`, `newtx`, `booktabs`, `longtable`, `adjustbox`, and `lineno`.

### Full Raw-Sequence End-to-End Re-Execution (`--from-scratch`)
- **HyPhy 3** (`v3.0.0`, commit/tag supporting `walrus` / `characterize`, `joint-align`, and `prime`; open-source C++20 engine at <https://github.com/veg/hyphy-3>)
- **MAFFT** (`v7.490+`, `--auto` mode for progressive baseline comparisons)

---

## 4. Step-by-Step Reproduction Instructions

### Mode A: Verify Checksums and Regenerate All Syntheses, Tables, Figures, Lint Checks, and PDFs (`~25 seconds`)

From the archive root:

```bash
# 1. Verify cryptographic integrity of all archived files
shasum -a 256 -c zenodo/MANIFEST.sha256

# 2. Regenerate master JSON syntheses, LaTeX tables, vector/PNG figures, prose lint check, and PDFs
bash zenodo/REPRODUCE.sh --from-results
```

### Mode B: Full End-to-End Re-Inference from Raw Unaligned FASTA & Simulation Seeds

Provide paths to `hyphy3` and `mafft` binaries (defaults to `hyphy3` and `mafft` on `$PATH`):

```bash
HYPHY3_BIN=/path/to/hyphy3 MAFFT_BIN=/path/to/mafft THREADS=16 \
  bash zenodo/REPRODUCE.sh --from-scratch
```

This executes:
1. Primary `WALRUS` (`-u --coevolution --keep-pseudogenes`) and `S-PRIME` (`--tree auto --property-set 5PROP --shrinkage 0.5`) across all 80 mammalian host–virus unaligned CDS datasets (`data/raw_cds/*_unaligned.fa`).
2. Symmetrized `MAFFT v7 + hyphy3 characterize -a`, `--no-spr` topological-routing sensitivity runs, and all 75 indel simulation benchmarks (25 strictly neutral $\omega = 1.0$, 25 Grantham-weighted purifying $\omega \le 0.49$, and 25 planted positive-selection $\omega > 1$ + two-state toggling alignments).
3. Master statistical synthesis (`synthesize_option_a.py`), LaTeX table generation (`generate_science_tables.py`), vector figure generation (`generate_science_figures.py`), deterministic prose linting (`03_lint_manuscript_style.py`), and LaTeX compilation (`main.pdf` and `supplement.pdf`).
