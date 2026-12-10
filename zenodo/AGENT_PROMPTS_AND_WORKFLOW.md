# Agentic Workflow, Prompts, Style Governance, and Adversarial Peer Review Log

To support full methodological transparency in AI-assisted computational biology, this document records the exact prompts, human-directed checkpoints, stylistic and scientific integrity guardrails, and adversarial review rounds used during the execution, visualization, prose revision, and statistical auditing of this study. Drafting, visualization, and statistical verification workflows were assisted by Google Antigravity (Google DeepMind) powered by Gemini models (`Neon`, `Carbon`, and `Hydrogen`).

All quantitative claims, statistical tests, and figures were verified by the human authors against executed code and primary data on disk.

---

## 1. Non-Negotiable Scientific Integrity Guardrails

Across every stage of pipeline development and manuscript preparation, agentic code generation operated under an explicit **Zero Synthetic Mockery Mandate**:

1. **Zero Synthetic Curves or Hardcoded Numbers:** No parametric curves, synthetic placeholders, or manually typed $p$-values, odds ratios, or regression coefficients are permitted in any figure, table, or manuscript sentence. Every reported quantity is read programmatically from executed JSON/FASTA/mmCIF outputs (`scripts/synthesize_full_study.py`, `scripts/generate_science_tables.py`, `scripts/generate_science_figures.py`).
2. **Pre-Inference Rule-Locking:** Candidate screening (`scripts/screen_tier1_panel.py`) and atomic ground-truth coordinate extraction (`scripts/build_atomic_ground_truth.py`) were executed prior to consulting any evolutionary rate ($\omega$), BUSTED-E, MEME, FEL, or S-PRIME output.
3. **Adversarial Numerical Auditing:** All external model outputs are audited down to raw log-likelihoods and component null distributions (for example, catching and repairing `--ohmic` dense-network log-likelihood overflows on three short conserved hub alignments via `--tree auto`, and uncovering the missing $K = 210$ order-statistic multiplicity correction in `exchangeability_p_value`).

---

## 2. Chronological Agentic Workflow & Prompts

### Stage 1 — Pre-Registered Structural Screen, Unaligned CDS Curation, and HyPhy 3 Execution
- **Objective:** Programmatically intersect human Swiss-Prot host–virus proteins (`KW-0051`, `KW-1183`, `KW-0945`) with RCSB PDB co-structures (`<= 3.5 Å`), lock 25 Tier-1 mammalian loci spanning four functional arms (antiviral effectors, viral entry receptors, *PRDM9* tandem repeats, and virus-matched hijacked cellular hubs), curate unaligned mammalian coding DNA preserving native frameshifted/premature-stop pseudogenes, run `HyPhy 3 WALRUS` (`-u --coevolution --keep-pseudogenes`) and `S-PRIME` (`--property-set 5PROP --shrinkage 0.5`), and aggregate 7,045 canonical TOGA2 mammalian orthogroups.
- **Executed Scripts:** `scripts/screen_tier1_panel.py`, `scripts/curate_pilot_quartet.py`, `scripts/curate_tier1_21genes.py`, `scripts/build_atomic_ground_truth.py`, `scripts/run_tier1_gene.py`, `scripts/synthesize_full_study.py`.

### Stage 2 — Publication Figure Design & Pixel-Level Visual QA
- **Prompt Specification:** Bundled verbatim in [`zenodo/prompts/01_figure_aesthetic_specification.md`](prompts/01_figure_aesthetic_specification.md).
- **Key Directives:**
  - Restrained *Nature* / *PLOS Biology* editorial aesthetic: desaturated 5-hue semantic color system (`INDIGO #2B4C7E`, `SAGE #2E7D73`, `OCHRE #C2882A`, `TERRA #B5493A`, `PLUM #6C5B7B`, plus `CRIMSON #9E2A2B` reserved strictly for pruned alignment artifacts and verified pseudogenes).
  - Soft off-white rounded module cards (`#F8F9FB`) with hairline borders (`#D8DFE8`), Type-42 TrueType vector PDF embedding (`pdf.fonttype = 42`), and mandatory pixel-level inspection of 280-dpi PNG renders to eliminate overlapping labels, clipped legends, or missing font glyphs.
- **Executed Script:** `scripts/generate_science_figures.py`.

### Stage 3 — Biology-First Prose Revision, *PLOS Biology* Formatting, and Deterministic Style Linting
- **Prompt Specification & Deterministic Linter:** Bundled verbatim in [`zenodo/prompts/02_prose_revision_specification.md`](prompts/02_prose_revision_specification.md) and [`zenodo/prompts/03_lint_manuscript_style.py`](prompts/03_lint_manuscript_style.py).
- **Key Directives:**
  - Biology-first paragraph mechanics (biological premise $\rightarrow$ physical intuition $\rightarrow$ quantitative statistic), consistent one-concept-one-name lexicon across text and figures, and adaptation to *PLOS Biology* Research Article structure (`Abstract`, `Author summary`, `Introduction`, `Results`, `Discussion`, `Materials and methods`, `Supporting information`).
  - Zero errors and zero warnings under `03_lint_manuscript_style.py` (`--abstract-only`, `main.tex`, and `supplement.tex`), enforcing sentence-length limits (`<= 42` words in Abstract, `<= 55` words in body), acronym hygiene, and elimination of LLM clichés and tool anthropomorphism.

### Stage 4 — Adversarial Agentic Peer Review (BARS Round 1) & Computational Remediation
- **Review Document:** Bundled verbatim in [`zenodo/prompts/04_BARS_adversarial_review_round1.md`](prompts/04_BARS_adversarial_review_round1.md).
- **User Prompt:** *"Execute a full computational + manuscript remediation across all 5 items."*
- **Computational Remediations Executed (`scripts/run_remediation_analyses.py`):**
  1. Replaced composite site-union calls with single-pass Benjamini–Hochberg Simes FDR ($q \le 0.10$) and converted every statistical test in the study to two-sided $p$-values.
  2. Computed 100%-coverage (`5,416 / 5,416` residues) unbound human-chain Shrake–Rupley `RSA` across all 19 PDB structures (`>= 20%` solvent-accessible non-contact $> 8.0$\,\AA\ surfaces vs. `< 20%` buried cores), adding gene-stratified Cochran–Mantel–Haenszel (CMH) tests and continuous-RSA + gene fixed-effects logistic regressions.
  3. Ran symmetrized `MAFFT v7 (--auto) + hyphy3 characterize -a` across all 25 Tier-1 loci and simulated 25 strictly neutral ($\omega = 1.0$) indel-rich mammalian datasets.
  4. Audited all 10 SPR-routed topological incongruence tracts against multi-paralog RefSeq coding sequences and ran `--no-spr` sensitivity analyses across all 8 affected loci.
  5. Partitioned Tier-2 TOGA2 (`7,045` genes) into four disjoint strata using official Swiss-Prot `KW-1183` (*Host cell receptor for virus entry*), separating viral entry receptors (`n = 17`) from clean intracellular hijacked hubs (`n = 163`), antiviral effectors (`n = 49`), and proteome background (`n = 6,816`), and audited verified pseudogenes (`7` vs. `0`) separately from stop-free branch core-invasion flags.

### Stage 5 — Adversarial Agentic Peer Review (BARS Round 2) & First-Principles Calibration
- **Review Document:** Bundled verbatim in [`zenodo/prompts/05_BARS_adversarial_review_round2.md`](prompts/05_BARS_adversarial_review_round2.md).
- **User Prompt:** *"Round 2 of BARS: manuscript/BARS_review_v2.md"*
- **Computational Remediations Executed (`scripts/run_v2_remediation.py`):**
  1. **Exact Root-Cause & First-Principles Šidák-$210$ Order-Statistic Calibration:** Decomposing the 25 neutral ($\omega = 1.0$) indel simulations by component test (`FEL = 0.00%`, `MEME = 0.13%`, 2-test rate Simes `= 0.10%` WALRUS vs. `0.32%` MAFFT; uncalibrated `exchangeability_p_value = 9.31%`) traced the Round-1 neutral FPR inflation (`2.50%`) to `ex_stat` maximizing a 1-df $G$-statistic over $K = \binom{20}{2} + 20 = 210$ amino-acid pair/target hypotheses without order-statistic correction. Applying the exact zero-parameter Šidák-$210$ correction $p_{\mathrm{exch,\check{S}id\acute{a}k}} = 1 - (1 - p_{\mathrm{exch,raw}})^{210}$ reduced 3-test Simes neutral FPR 12-fold to **`0.21%` (`13 / 6,249`)** in WALRUS versus **`0.86%` (`54 / 6,253`)** in MAFFT (`4.15-fold` reduction, $p = 3.9 \times 10^{-7}$), while neutral `S-PRIME` ($\lambda = 0.5$) achieved `0.00%` false-positive rate.
  2. **Planted Positive-Selection ($\omega > 1$) & Two-State Toggling Power/FDR Simulations:** Simulated 25 indel-rich datasets (`results/power_indel_sims/`) with known ancestral codon homology, demonstrating higher precision and lower empirical FDR in `WALRUS` (`86.7%` precision / `13.3%` FDR under Šidák-210 3-test Simes; `81.8%` precision under 2-test rate Simes) than `MAFFT` (`70.6%` precision / `29.4%` FDR under Šidák-210; `42.9%` precision / `57.1%` FDR under 2-test rate Simes), while showing that 2-test rate Simes misses closed-alphabet two-state toggling (`0.0%` recall vs. `17.7%` under Šidák-210 3-test Simes).
  3. **Class-Stratified & Multi-PDB Receptor Interface Enrichment:** Reported effectors (`n = 8` / `n = 7` full-domain), viral entry receptors (`n = 5`, including multi-PDB viral union footprints), `4.5–8.0 Å` proximal shells, gene-clustered & 10-codon spatial-block bootstrap standard errors, head-to-head `WALRUS` vs. `MAFFT` and `--no-spr` CMH/GLM metrics, double-zero `NA` odds-ratio hygiene, and complete Tier-2 TOGA2 `HC3` heteroscedasticity-consistent regressions across all background contrasts.

### Stage 6 — Dedicated 80-Gene / 74-PDB Host–Virus Structural Expansion (Option A)
- **User Prompt:** *"I have a separate paper now on HyPhy-3 and TOGA; should we focus this exclusively on arms races? Option A"*
- **Computational Expansion Executed (`scripts/screen_expanded_arms_race_pdb.py`, `scripts/curate_option_a_panel.py`, `scripts/run_option_a_batch.py`, `scripts/synthesize_option_a.py`):**
  1. Removed the `7,045`-gene TOGA2 proteome overlap and non-viral meiotic *PRDM9* control to dedicate the study exclusively to mammalian host–virus arms races and viral mimicry.
  2. Programmatically screened all `596` reviewed human Swiss-Prot `KW-0051` / `KW-1183` / `KW-0945` proteins across `14,191` RCSB PDB entries (`<= 3.5 Å`, non-chimeric human chains, `>= 5` heavy-atom contacts `<= 4.5 Å` to authentic mammalian/vertebrate viral partners), curated mammalian RefSeq orthologous CDS (`>= 25` species) across `80` host–virus gene families (`24` antiviral effectors/sensors, `24` viral entry receptors, and `32` hijacked cellular hubs; `74` 3D PDB complexes, `23,943` resolved residues, `2,111` direct `<= 4.5 Å` contacts), and executed `WALRUS` + `S-PRIME` across every locus.
  3. Uncovered three structural discoveries enabled by the `74`-PDB scale-up: (i) `0/862` (`0.00%`) selected contacts and `0/862` (`0.00%`) `S-PRIME` shifts across all `30` cooperative viral cofactors (`3` selected `KW-0945` contacts restricted to host-protective `XRCC5` and `TP53`); (ii) `1.80`-fold RSA-adjusted contact enrichment (`p = 0.015`) on `33` viral-protein-bound defense/receptor interfaces versus conserved nucleic-acid clefts (`0.88`-fold, `p = 0.73`) on `8` dsRNA/dsDNA sensors; and (iii) a `10`-active vs. `14`-invariant split among `24` entry receptors governed by developmental morphogen/adhesion pleiotropy.

### Stage 7 — Editorial Streamlining, Frameless Figure Redesign, Candidate Tables, & BARS Round 4 Reconciliation (v2.0)
- **Additional Prompts & Review Logs:** Bundled in [`zenodo/prompts/08_clear_compelling_paper_writing_prompt.md`](prompts/08_clear_compelling_paper_writing_prompt.md), [`zenodo/prompts/09_science_manuscript_and_figures.md`](prompts/09_science_manuscript_and_figures.md), and [`zenodo/prompts/10_BARS_adversarial_review_round4.md`](prompts/10_BARS_adversarial_review_round4.md).
- **Executed Computational & Editorial Upgrades:**
  1. **Power-Adjusted Cohort GLMs & Biophysical Validation:** Computed neutral fourfold-degenerate synonymous Fitch/Sankoff parsimony tree depth ($\log T_4$) and effective non-gap taxa ($\log N_{\mathrm{eff}}$) across all `80` loci (`scripts/power_adjusted_cohort_glm.py`), confirming site-selection (`RR = 4.71`, $p = 6.3 \times 10^{-8}$) and `S-PRIME` (`RR = 24.5`, $p = 2.9 \times 10^{-7}$) barrier enrichment, and validated `S-PRIME` core-to-contact RSA/zone inversion (`scripts/sprime_biophysical_validation.py`).
  2. **Frameless Multi-Idiom Visual Redesign (`Fig 1–4`):** Redesigned all four main figures on frameless pure-white canvases with explicit legends (`Fig 2` 3D interface + cladogram logos; `Fig 3` symmetry breaking + 3-zone entry-receptor partition; `Fig 4` 3-track *NLRP1* browser + *OAS1/OAS2* sliding-window/SPR tree switch + *TRIM5/MX1* exon loss maps + 26-gene local-tract browser) and added `Table 2` + unfiltered `S5 Table` (`scripts/generate_candidate_tables.py`).
  3. **BARS v4 Statistical Audits (`scripts/bars_v4_statistical_audit.py`):** Replaced L2 GLMs with Jeffreys-prior Firth penalized models, added formal `41`-complex `contact × partner_type` interaction testing and `74`-PDB contact-level `log T4` NB regression, decomposed all `53` contacts with raw unshrunk $p_{\mathrm{rate}}$ and Grantham distance $D$, diagnosed `TRIM5`'s `BUSTED-E` error-sink absorption, cluster-validated `S-PRIME` asymmetry (`262` unique sites, 5,000-rep bootstrap), separated `ISG15` dual structures (`5TL6` vs. `3SDL`), removed circular pseudogene cohort claims, and reconciled all text/supplement tables cleanly under zero `03_lint_manuscript_style.py` and LaTeX warnings.
