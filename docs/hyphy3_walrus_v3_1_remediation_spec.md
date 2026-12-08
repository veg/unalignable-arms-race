# Engineering Specification: HyPhy 3 (`WALRUS` & `S-PRIME`) v3.1 Statistical & Numerical Remediation

**Target Repository:** `/Users/sergei/Development/hyphy-3`  
**Originating Empirical Benchmark:** Mammalian host–virus & tandem-repeat study (`/Users/sergei/Projects/unalignable-arms-race`, 25 focal mammalian loci + 7,423 TOGA2 mammalian orthogroups + 75 indel-rich neutral, Grantham-purifying, and planted-selection simulations)  
**Primary Source Files Affected:**
- `/Users/sergei/Development/hyphy-3/include/hyphy/analyses/characterize.hpp`
- `/Users/sergei/Development/hyphy-3/include/hyphy/analyses/joint_align.hpp`
- `/Users/sergei/Development/hyphy-3/include/hyphy/analyses/prime.hpp`
- `/Users/sergei/Development/hyphy-3/src/apps/hyphy_characterize.cpp`
- `/Users/sergei/Development/hyphy-3/src/apps/hyphy_prime.cpp`
- `/Users/sergei/Development/hyphy-3/src/core/cli_common.cpp`

---

## Executive Summary & Motivation

Large-scale stress-testing of `hyphy3 characterize -u` (`WALRUS`) and `hyphy3 prime` (`S-PRIME`) across 25 unaligned mammalian host–virus/repeat coding datasets, 7,423 TOGA2 mammalian transcripts, and three 25-gene indel simulation suites (strictly neutral $\omega = 1.0$, Grantham-weighted conservative purifying $\omega \le 0.49$, and planted positive selection + two-state toggling) validated end-to-end stability (`0` crashes across 7,423 TOGA2 runs) and high specificity in tandem repeats (*PRDM9*) and pseudogene frame-repair. However, adversarial statistical auditing uncovered **four concrete statistical/numerical defects and two JSON telemetry omissions** in v3.0.0 that required external Python post-processing in the study and should be fixed upstream in `hyphy-3`:

1. **Order-statistic & baseline misspecification in `exchangeability_p_value` (`characterize.hpp:7265–7290, 7740–7773`):** Unadjusted 1-df $\chi^2$ evaluation after maximizing over $K = \binom{20}{2} + 20 = 210$ pair/target hypotheses produces **`9.31%` standalone neutral FPR** (`2.50%` 3-test Simes neutral FPR), while fixed genetic-code-agnostic baselines (`p0_pair = 0.22`, `p0_conv = 0.15`) flag conservative hydrophobic core packing swaps (`I<->V`, `L<->V`, `F<->L`) at `2.46%` inside buried crystal cores.
2. **Stop-free draft-assembly artifacts misclassified as Loss-of-Function (`characterize.hpp:7505–7528`):** Because `exp_core_pur` floors at `0.25`, any 3-codon assembly truncation or exon-projection glitch on an intact ORF triggers `lof_flagged = true` ($p_{\mathrm{LoF}} < 10^{-20}$), firing at **identical rates on ultra-conserved housekeeping hubs (`4.00` branches/gene, e.g. star-nosed mole *ELOB* $p = 2.2 \times 10^{-40}$) and antiviral effectors (`3.79` branches/gene, $p = 0.81$)**.
3. **Sub-$\chi^2_1$ power collapse from linear `PP_c * LRT` scalar shrinkage (`joint_align.hpp:2275–2318`, `characterize.hpp:5307–5360`):** Scaling two point-alignment LRT statistics linearly by column homology posterior `PP_c` shrinks the test statistic rather than marginalizing the likelihood, depressing planted-simulation recall at $q \le 0.10$ to **`2.0%` on rate-diversifying sites (`7.2%` overall)** and zeroing out heavily gapped loops (*BST2* `0%`, 22-primate *APOBEC3G* `0/13`).
4. **`G-PRIME` `-2.0e22` log-likelihood collapse under `--tree <nwk> --ohmic` (`prime.hpp`, `cli_common.cpp:213–221`):** Passing `--ohmic` alongside an explicit Newick tree on short, conserved alignments (*ELOB*, *ANP32A*, *YWHAZ*, and 17/25 neutral sims) causes `G-PRIME` to return sentinel `log_likelihood = -2e22` (violating nesting with MG94 at $\boldsymbol{\lambda} = \mathbf{0}$), whereas `--tree auto` without `--ohmic` converges cleanly (`-5791.29`, `-7115.96`, `-4464.83`).
5. **Undocumented truncation/Bonferroni telemetry in serialized JSON (`characterize.hpp:3663, 3884, 8105`):** Capping tested Wheatstone proposals at `proposals.resize(4)` (`bonf_factor = 4`, producing identical `p_value = 4/2001 = 0.001999` across genes of lengths 368–2,231) and capping `coevolution_pairs` at `25` without recording uncapped totals or filtering assembly-artifact branches creates apparent anomalies during forensic review.

---

## Workstream 1: Calibrated Codon-Graph Exchangeability & Single-Pass Simes Combination

### 1.1 Exact Location & Current Defect (`include/hyphy/analyses/characterize.hpp`)
- **Lines 7265–7290:**
  ```cpp
  Scalar p0_pair = 0.22;
  ...
  Scalar p0_conv = 0.15;
  ...
  ex_stat *= entry.column_homology_posterior;
  entry.exchangeability_stat = ex_stat;
  entry.exchangeability_p_value = (ex_stat <= 1e-6) ? 1.0 : stats::chi2_p_value(ex_stat, 1.0);
  ```
- **Lines 7746–7768:**
  `p_simes[c]` computes 2-test Simes on `{active_perv_p, meme_p_value}`, then conditionally overwrites `p_simes[c] = std::min(p_simes[c], s.exchangeability_p_value)` without Simes' $3\times$ step-up factor and only when `!is_perv_pos && !is_epi_pos && !is_perv_neg && is_exch` (post-selection conditioning).

### 1.2 Required Mathematical & Algorithmic Implementation
1. **Locus-Specific Codon-Graph Stationary Flux Baselines $p_{0,\mathrm{pair}}(a_1, a_2)$ and $p_{0,\mathrm{conv}}(a)$:**
   - Before the per-site loop in Stage 4A, construct the locus's baseline $20 \times 20$ amino-acid instantaneous flux matrix $F$ from the fitted gene-wide MG94 baseline model $(\hat{\kappa}, \hat{\boldsymbol{\pi}}, \hat{\omega}_0)$:
     $$F_{ab} = \sum_{i \in \mathcal{C}_a} \sum_{j \in \mathcal{C}_b} \pi_i Q^{(0)}_{ij} \cdot \exp(-\gamma D_{\mathrm{Grantham}}(a, b)), \quad a \ne b$$
     where $\gamma \ge 0$ is fitted in closed form (1D golden-section search on $[0, 0.05]$) by matching the empirical pair transition counts across the gene's purifying core sites ($\hat{\beta}_c < \hat{\alpha}_c, p_{\mathrm{FEL},c} \le 0.10$; fallback $\gamma = 0.015$ if $<10$ core transitions exist).
   - Given the observed site amino-acid occupancy weights $u_a = p_{\mathrm{aa}}[a] / \sum_b p_{\mathrm{aa}}[b]$ at site $c$, compute the conditional null pair flux fraction for any candidate pair $(a_1, a_2)$:
     $$p_{0,\mathrm{pair}}(a_1, a_2 \mid c) = \mathrm{clamp}\!\left(\frac{u_{a_1} \tilde{F}_{a_1 a_2} + u_{a_2} \tilde{F}_{a_2 a_1}}{\sum_{x} u_x \sum_{y \ne x} \tilde{F}_{xy}},\ 0.22,\ 0.85\right)$$
     and the conditional null target arrival fraction $p_{0,\mathrm{conv}}(a \mid c) = \mathrm{clamp}\!\left(\frac{\sum_{x \ne a} u_x \tilde{F}_{xa}}{\sum_x u_x \sum_{y \ne x} \tilde{F}_{xy}},\ 0.15,\ 0.65\right)$.
   - **Why this works:** Single-transition conservative hydrophobic pairs (`I<->V`, `L<->V`, `F<->L`) at an `{I, V}`-occupied core site naturally have $p_{0,\mathrm{pair}}(I,V \mid c) \approx 0.55$–$0.75$ under the genetic code + Grantham purifying baseline, suppressing spurious core calls while preserving radical/charge/H-bond toggles (`Q<->R`, `H<->Y`, `A<->S`, `F<->Y` under high turnover).

2. **Multiplicity Calibration Across the $K = 210$ Maximized Pair/Target Hypotheses:**
   - Preserve `exchangeability_raw_p_value` in `UnifiedSiteAtlasEntry` and JSON for diagnostic transparency.
   - Compute multiplicity-calibrated `exchangeability_p_value` using the zero-parameter Šidák order-statistic bound over the effective candidate set:
     $$p_{\mathrm{exch,cal}}(c) = -\mathrm{expm1}\!\big(K_{\mathrm{eff}}\,\mathrm{log1p}(-p_{\mathrm{exch,raw}}(c))\big)$$
     with default $K_{\mathrm{eff}} = 210.0$ ($190$ unordered pairs $+ 20$ targets). Verify on 25 neutral ($\omega = 1.0$) and 25 Grantham-purifying ($\omega \le 0.49$) simulations that standalone `exchangeability_bh_q <= 0.10` and 3-test `simes_omnibus_q <= 0.10` achieve empirical site FPR $\le 0.25\%$.

3. **Biochemical Toggle Classification & Proper Single-Pass Non-Purifying Simes Omnibus:**
   - Label `exchangeability_mode` as `"Conservative Toggle (A<->B)"` when $D_{\mathrm{Grantham}}(a_1, a_2) \le 50$ and neither charge nor aromatic/hydroxyl H-bond class changes under $\hat{\beta}_{\mathrm{perv}} \le \hat{\alpha}$, and do **not** promote conservative purifying toggles into diversifying site counts (`sites_simes_diversifying`).
   - Compute directional diversifying component $p$-values unconditionally at every non-artifact site $c$:
     - $p_1(c) = p_{\mathrm{perv}}(c)$ if $\hat{\beta}_{\mathrm{perv}}(c) > \hat{\alpha}(c)$ else $1.0$
     - $p_2(c) = p_{\mathrm{MEME}}(c)$ if $\hat{\beta}^+(c) > \hat{\alpha}(c)$ else $1.0$
     - $p_3(c) = p_{\mathrm{exch,cal}}(c)$ if not significantly purifying ($\neg[\hat{\beta}_{\mathrm{perv}} < \hat{\alpha} \wedge p_{\mathrm{perv}} \le 0.10]$) and not `"Conservative Toggle"`, else $1.0$ (or `toggle_p_joint` when `TOGGLE-BS` is active and smaller)
     - (Optional $p_4(c) = p_{\mathrm{cFEL}}(c)$ when `clade_macro_regime.triggered`)
   - Combine $\{p_1(c), p_2(c), p_3(c)\}$ via exact Simes step-up `compute_simes_p_value({p1, p2, p3})` ($\min_{1 \le j \le m} m p_{(j)} / j$) followed by a single Benjamini–Hochberg pass (`simes_omnibus_div_q`), keeping a separate 2-test rate-diversifying `rate_simes_bh_q` field in JSON so downstream users have both rate-only and rate+toggle FDR vectors out of the box.

---

## Workstream 2: Frame/Stop-Gated Pseudogene vs. Stop-Free Core-Anomaly Disambiguation

### 2.1 Exact Location & Current Defect (`include/hyphy/analyses/characterize.hpp`)
- **Lines 187, 808, 2638–2766, 7505–7528:**
  `bp.lof_flagged` triggers whenever `lof_bayes_factor >= 25.0 && lof_p_value * B <= 0.05 && invaded.size() >= 3` against `exp_core_pur = std::max(0.25, bg_density * branch_eff_len[bi])`. On conserved genes, 3 localized mismatches from a draft-assembly scaffold truncation or intronless retrocopy on an otherwise intact ORF trigger `[LoF Alert!]` and increment `branches_loss_of_constraint`.

### 2.2 Required Implementation
1. **Link `input_admission_audit` Frame/Stop Metadata to Phylogeny Branches:**
   - Map each admitted taxon's `repaired_frameshifts` and `internal_stops_frame0` onto its terminal `BranchProfile` (`bp.has_frame_or_stop_disruption`, `bp.repaired_frameshifts`, `bp.masked_internal_stops`).
   - Propagate `bp.all_descendants_frame_disrupted = true` post-order to internal branches whose entire descendant leaf clade carries verified frame/stop disruptions (capturing shared ancestral pseudogenization stems such as odontocete *MX1* `Node44`!).

2. **Three-Tier Branch Constraint Classification (`bp.constraint_anomaly_tier`):**
   - Compute spatial dispersion of `invaded` core sites along the alignment of length $C$: let $W_{\mathrm{span}} = (\max_{s \in \mathrm{invaded}} s - \min_{s \in \mathrm{invaded}} s + 1) / C$ and check whether $\ge 70\%$ of invaded core sites cluster within a single $\le 30$-codon window or within $15\%$ of either alignment terminus (`is_localized_cluster`).
   - Classify branches into three explicit tiers:
     1. `"Verified_Pseudogene"`: `bp.has_frame_or_stop_disruption || bp.all_descendants_frame_disrupted` (regardless of whether terminal branch length is ultra-short below an eroded stem like *Globicephala melas* *MX1* or truncated downstream of conserved N-terminal exons like *Felis catus* *TRIM5*).
     2. `"Localized_Core_Cluster_Suspect"`: Stop-free branch passing the core-excess threshold (`BF >= 25`, Bonferroni `p <= 0.05`, `invaded >= 3`) where `is_localized_cluster == true`. Label in CLI/HTML as **`Assembly / Exon Alert (Stop-Free)`** (amber badge, **not** crimson `LoF Alert`).
     3. `"Dispersed_Core_Relaxation"`: Stop-free branch passing the core-excess threshold where invaded sites span $\ge 3$ distinct regions ($W_{\mathrm{span}} \ge 0.25$, `!is_localized_cluster`) **and** branch RELAX shows relaxation ($k_b < 0.65$). Label as **`Candidate Relaxed / Eroding Lineage (Stop-Free)`**.
   - Update `summary_counts`: report `branches_verified_pseudogene`, `branches_dispersed_core_relaxation`, and `branches_localized_assembly_alert` separately (keeping `lof_flagged` true **only** for `"Verified_Pseudogene"` and `"Dispersed_Core_Relaxation"`, or gating strict LoF on frame/stop evidence).

---

## Workstream 3: Top-$K$ POA Path Log-Likelihood Marginalization (Replacing Scalar `PP_c * LRT` Shrinkage)

### 3.1 Exact Location & Current Defect (`include/hyphy/analyses/joint_align.hpp` & `characterize.hpp`)
- **`joint_align.hpp:2300`:**
  ```cpp
  Scalar ens_lrt = r.column_homology_posterior * (w_map * sr_map.lrt + w_in * sr_rigid.lrt);
  ```
- **`characterize.hpp:5307–5360`:** `MEME` and `dFEL` run solely on the single point alignment `res.joint_align.map_alignment` without marginalizing over alternative local indel paths.

### 3.2 Required Mathematical & Algorithmic Implementation
1. **Log-Sum-Exp Likelihood Marginalization Across Competing Local Alignments in Indel Windows:**
   - Within each local indel window $w$, collect up to $K \le 4$ distinct candidate window alignments $\{\mathcal{A}_{w,1}, \dots, \mathcal{A}_{w,K}\}$ (always including $\mathcal{A}_{\mathrm{MAP}}$, $\mathcal{A}_{\mathrm{rigid}}$ when distinct, and up to 2 top alternative POA/pair-HMM traceback paths when $\mathrm{PP}_c < 0.95$), with normalized window posterior weights $\pi_{w,k} = \frac{\tilde{w}_k}{\sum_{j=1}^K \tilde{w}_j}$.
   - For any site parameter vector $\boldsymbol{\theta}$ (pervasive $(\alpha, \beta)$ in FEL/dFEL, or episodic $(\alpha, \beta^-, \beta^+, p^+)$ in MEME), evaluate the column log-likelihood $\ell_k(\boldsymbol{\theta}) = \ln P(\mathbf{x}_{c_k} \mid T, \boldsymbol{\theta})$ on each candidate path's induced column $\mathbf{x}_{c_k}$ (incorporating an error/indel-mismatch floor $\epsilon_{\mathrm{err}} = 10^{-4}(1 - \mathrm{PP}_c)$ at leaf conditionals for taxa whose residue assignment shifts across paths) and optimize the **marginalized log-likelihood**:
     $$\ell_{\mathrm{marg}}(\boldsymbol{\theta}) = \ln \sum_{k=1}^K \pi_{w,k} \exp\!\big(\ell_k(\boldsymbol{\theta})\big)$$
   - Compute the likelihood-ratio test statistic directly from the maximized marginal likelihoods:
     $$\mathrm{LRT}_{\mathrm{marg}}(c) = 2\Big[\max_{\boldsymbol{\theta} \in \Theta_1} \ell_{\mathrm{marg}}(\boldsymbol{\theta}) - \max_{\boldsymbol{\theta} \in \Theta_0} \ell_{\mathrm{marg}}(\boldsymbol{\theta})\Big]$$
   - **Performance budget:** Restrict multi-path evaluation strictly to columns with `in_indel_window && column_homology_posterior < 0.98` (typically $10\%$–$25\%$ of columns), reusing precomputed branch transition spectral decompositions (`W_tensor`) so runtime overhead stays $< 15\%$.
   - **Expected outcome:** Spurious rate bursts supported only by $\mathcal{A}_{\mathrm{rigid}}$ ($\pi_{\mathrm{rigid}} \ll 1$) continue to vanish (`artifact_eliminated = true`), while genuine positive selection inside gapped loops (*TRIM5* `v1–v4`, *BST2*, *APOBEC3G* Loop 7, and planted-selection simulations) is no longer crushed by multiplying $\mathrm{LRT}$ by $\mathrm{PP}_c$, boosting planted rate-site recall $\ge 3\times$ while holding loop empirical FDR $\le 15\%$.

---

## Workstream 4: `G-PRIME` Numerical Stability Guard Under `--tree <nwk> --ohmic`

### 4.1 Exact Location & Reproduction (`src/apps/hyphy_prime.cpp`, `include/hyphy/analyses/prime.hpp`, `src/core/cli_common.cpp`)
- **Minimal Reproduction Case:**
  Run on `/Users/sergei/Projects/unalignable-arms-race/results/walrus/ELOB.walrus.msa.fa` + `ELOB.walrus.nwk`:
  ```bash
  hyphy3 prime --alignment ELOB.walrus.msa.fa --tree ELOB.walrus.nwk --ohmic --property-set 5PROP --shrinkage 0.5
  ```
  Observed v3.0.0 bug: `model_fits["G-PRIME"]["log_likelihood"] == -2e22` (`0` sites fitted properly), whereas omitting `--ohmic` with `--tree auto` yields finite `log_likelihood == -5791.29` (`ANP32A`: `-7115.96`; `YWHAZ`: `-4464.83`).

### 4.2 Required Fix
1. Audit `TreeEngine::resolve_tree` (`cli_common.cpp:213`) when both a user Newick `--tree` (especially an extended/polytomy-containing WALRUS Newick) and `--ohmic` are passed: check for zero/negative/NaN shunt or collapsed-polytomy branch lengths, duplicate internal node IDs, or non-finite rate-matrix scaling when $Q_{\text{G-PRIME}}(\boldsymbol{\lambda})$ exponentiates $\exp(-\sum_p \lambda_p \Delta z_p)$ along near-zero branches.
2. Clamp $\sum_p \lambda_p d_p(a, b) \in [-30.0, +30.0]$ inside the `G-PRIME` and `S-PRIME` instantaneous rate matrix builder so $\exp(\cdot)$ can never overflow to `Inf` or underflow transition probabilities to `NaN` during L-BFGS / Nelder–Mead line search.
3. Enforce the **exact nesting invariant** in `PRIMEAnalyzer::create_and_fit`: because standard MG94 is the $\boldsymbol{\lambda} = \mathbf{0}$ special case of `G-PRIME`, initialize `G-PRIME` optimization from $(\hat{\beta}_{\mathrm{MG94}}, \boldsymbol{\lambda} = \mathbf{0})$ with baseline log-likelihood $\ell_0 = \ell_{\mathrm{MG94}} > -10^{10}$. Reject any optimizer step that yields non-finite $\ell$ or $\ell < \ell_0 - 10^{-6}$, guaranteeing $\ell_{\text{G-PRIME}} \ge \ell_{\mathrm{MG94}} > -\infty$ on 100% of alignments.

---

## Workstream 5: JSON Schema & Reproducibility Telemetry Additions (`characterize.hpp`)

Add the following backward-compatible fields to `CharacterizeEngine::to_json` (keeping all existing v3.0.0 keys intact):
1. **`recombination_bridges[i]` (`characterize.hpp:660–672, 3663, 3873–3885`):**
   - `network_bridges_total` ($W_g$, total Ohmic Wheatstone bridges on the locus)
   - `proposals_tested_bonferroni_m` ($M_g = \text{proposals.size()} \le 4$)
   - `permutation_replicates_b` ($B = 2000$)
   - `permutation_exceedances` (`exceed_count`)
   - `p_value_raw` (`(exceed_count + 1.0) / (B + 1.0)`)
   - `p_value` (existing Bonferroni-corrected `min(1.0, M_g * p_value_raw)`)
2. **`coevolution_pairs` & `summary_counts` (`characterize.hpp:767–780, 8095–8112`):**
   - Add `summary_counts.coevolution_pairs_total_q10` and `summary_counts.coevolution_pairs_total_q20` (uncapped counts before the `std::min<size_t>(25, ...)` JSON serialization cap) and add CLI flag `--max-coev-pairs <int>` (default `25`, `0` = uncapped).
   - Exclude branches classified as `"Localized_Core_Cluster_Suspect"` (Workstream 2) when computing pairwise branch substitution cosine similarity so shared draft-assembly truncations (e.g. *Condylura cristata* + *Otolemur garnettii* in *ELOB*) cannot generate spurious epistatic coevolution pairs.

---

## Acceptance Test Suite (Must Pass Before Merge)

1. **Neutral Indel Calibration Gate (`25` simulated mammalian alignments, $\omega = 1.0$, `6,249` columns):**
   - `fel_bh_q <= 0.10`: FPR $\le 0.05\%$
   - `meme_bh_q <= 0.10`: FPR $\le 0.20\%$
   - `exchangeability_bh_q <= 0.10`: FPR $\le 0.25\%$ (down from `9.31%` in v3.0.0)
   - `simes_omnibus_q <= 0.10` (diversifying): FPR $\le 0.30\%$ (down from `2.50%` in v3.0.0)
2. **Grantham-Weighted Purifying Indel Gate (`25` simulated mammalian alignments, $\omega_{\mathrm{cons}} = 0.35, \omega_{\mathrm{mod}} = 0.12, \omega_{\mathrm{rad}} = 0.02$, max $\omega = 0.49$, `6,324` columns):**
   - `simes_omnibus_q <= 0.10` (diversifying): FPR $\le 0.25\%$
   - Empirical buried receptor cores (`ACE2`, `DPP4`, `CD4`, `TFRC`, `NPC1`, `> 8.0 Å, RSA < 20%`): diversifying Simes call rate drops from `2.46%` to $< 0.80\%$, while preserving radical/H-bond contact toggles (`NPC1 F504<->Y504`, `ACE2 H41<->Y41`, `OAS1 Q47<->R47`).
3. **Planted Indel-Loop Power & Precision Gate (`25` alignments, `600` rate-diversifying + `300` toggling sites across 3 loop indel hotspots):**
   - Overall precision at `simes_omnibus_q <= 0.10` $\ge 85.0\%$ (loop empirical FDR $\le 20.0\%$).
   - Rate-diversifying recall increases $\ge 3\times$ over v3.0.0 (`2.0%` $\rightarrow \ge 6.0\%$–$10.0\%$) via Workstream 3 log-sum-exp marginalization, while *PRDM9* tandem-repeat specificity (`>= 24/48` DNA contacts vs. `<= 1/288` non-DNA repeat sites) is preserved.
4. **Housekeeping Hub Pseudogene Specificity Gate (`PPIA`, `ELOB`, `ANP32A`, `RAE1`, `YWHAZ` vs. `TRIM5`, `MX1`, `PRDM9`):**
   - `100%` (`7/7`) of sequence-verified frame-disrupted pseudogenes (*Felis catus TRIM5*, 4 delphinid *MX1*, 2 canid *PRDM9*) classified as `"Verified_Pseudogene"`.
   - `0` stop-free branches with localized scaffold/exon clusters on the 5 housekeeping hubs classified as `"Verified_Pseudogene"` or crimson `LoF Alert` (reclassified to `"Localized_Core_Cluster_Suspect"`), and *ELOB* spurious coevolution pairs drop from `25` (capped) to $\le 2$.
5. **`PRIME` Numerical Nesting Gate:**
   - `hyphy3 prime --alignment <msa> --tree <nwk> --ohmic --property-set 5PROP --shrinkage 0.5` finishes with finite `G-PRIME` $\ell \ge \ell_{\mathrm{MG94}} - 10^{-6}$ (zero `-2e22` sentinels) across all 25 empirical alignments (`ELOB`, `ANP32A`, `YWHAZ` included) and all 50 neutral/purifying simulations.
