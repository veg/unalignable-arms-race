#!/usr/bin/env python3
"""
Compute differential detection power covariates and power-adjusted regression
models across all 80 empirical host-virus gene families.

Reads strictly from authentic data on disk:
  - results/option_a_80gene_master_synthesis.json
  - results/walrus/<GENE>.walrus.json
  - results/walrus/<GENE>.walrus.msa.fa

Outputs:
  - results/power_adjusted_cohort_glm.json
"""

from __future__ import annotations

import json
import math
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import mannwhitneyu

ROOT_DIR = Path(__file__).resolve().parent.parent
SYNTH_PATH = ROOT_DIR / "results" / "option_a_80gene_master_synthesis.json"
WALRUS_DIR = ROOT_DIR / "results" / "walrus"
OUTPUT_PATH = ROOT_DIR / "results" / "power_adjusted_cohort_glm.json"

FOUR_FOLD_PREFIXES = frozenset({"CT", "GT", "TC", "CC", "AC", "GC", "CG", "GG"})
NUCLEOTIDES = ("A", "C", "G", "T")
VALID_NT_SET = frozenset(NUCLEOTIDES)
INF_COST = 10**9
JC_P_CAP = 0.749999


def parse_fasta(path: Path) -> dict[str, str]:
    """Parse an aligned FASTA file into {taxon_name: uppercase_sequence}."""
    seqs: dict[str, str] = {}
    current_name: str | None = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_name is not None:
                    seqs[current_name] = "".join(chunks).upper()
                current_name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line)
        if current_name is not None:
            seqs[current_name] = "".join(chunks).upper()
    return seqs


def parse_newick(nwk: str) -> tuple[list[tuple[list[int], str]], int]:
    """Parse a Newick string into post-order node list [(children, label), ...] and root index."""
    s = nwk.strip().rstrip(";")
    idx = 0
    n = len(s)
    nodes: list[tuple[list[int], str]] = []

    def _parse_node() -> int:
        nonlocal idx
        children: list[int] = []
        if idx < n and s[idx] == "(":
            idx += 1
            while True:
                children.append(_parse_node())
                if idx < n and s[idx] == ",":
                    idx += 1
                elif idx < n and s[idx] == ")":
                    idx += 1
                    break
                else:
                    raise ValueError(f"Malformed Newick at pos {idx}: {s[idx:idx + 30]}")
        start = idx
        while idx < n and s[idx] not in ",();":
            idx += 1
        token = s[start:idx].strip()
        label = token.split(":")[0].strip().strip("'\"")
        nid = len(nodes)
        nodes.append((children, label))
        return nid

    root = _parse_node()
    return nodes, root


def fitch_sankoff_score(
    nodes: list[tuple[list[int], str]],
    root: int,
    leaf_states: dict[str, str | None],
) -> int:
    """Exact unit-cost Fitch/Sankoff parsimony substitutions on binary or multifurcating trees."""
    dp: list[list[int]] = [[0, 0, 0, 0] for _ in range(len(nodes))]
    for nid, (children, label) in enumerate(nodes):
        if not children:
            state = leaf_states.get(label)
            if state in VALID_NT_SET:
                dp[nid] = [0 if nt == state else INF_COST for nt in NUCLEOTIDES]
            else:
                dp[nid] = [0, 0, 0, 0]
        else:
            costs = [0, 0, 0, 0]
            for cid in children:
                cdp = dp[cid]
                min_child = min(cdp)
                for si in range(4):
                    costs[si] += min(cdp[si], min_child + 1)
            dp[nid] = costs
    return min(dp[root])


def compute_fourfold_covariates(
    seqs: dict[str, str],
    nodes: list[tuple[list[int], str]],
    root: int,
    msa_codons: int,
) -> tuple[float, float, int, int, int]:
    """
    Compute T4_pars and d4_jc across conserved (>= 80% shared 4-fold prefix) sites.

    Returns:
      (T4_pars, d4_jc, n_conserved_4f_sites, n_saturated_pairs, n_total_pairs)
    """
    taxa = list(seqs.keys())
    n_taxa = len(taxa)
    pars_scores: list[int] = []
    site_chars: list[list[str | None]] = []

    for c in range(msa_codons):
        start = 3 * c
        end = start + 3
        codons = [seqs[t][start:end] for t in taxa]
        valid_codons = [cd for cd in codons if len(cd) == 3 and all(b in VALID_NT_SET for b in cd)]
        if not valid_codons:
            continue
        prefix_counts = Counter(cd[:2] for cd in valid_codons)
        top_prefix, top_count = prefix_counts.most_common(1)[0]
        if top_prefix not in FOUR_FOLD_PREFIXES:
            continue
        if top_count / n_taxa < 0.80:
            continue

        leaf_map: dict[str, str | None] = {}
        char_vec: list[str | None] = []
        for taxon, cd in zip(taxa, codons):
            if len(cd) == 3 and all(b in VALID_NT_SET for b in cd) and cd[:2] == top_prefix:
                nt3 = cd[2]
                leaf_map[taxon] = nt3
                char_vec.append(nt3)
            else:
                leaf_map[taxon] = None
                char_vec.append(None)

        pars_scores.append(fitch_sankoff_score(nodes, root, leaf_map))
        site_chars.append(char_vec)

    if not pars_scores:
        raise ValueError("Zero conserved 4-fold degenerate sites found")

    t4_pars = float(np.mean(pars_scores))

    # All-pairs Jukes-Cantor distance across conserved 4-fold degenerate sites
    arr = np.array(site_chars, dtype=object).T  # shape: (n_taxa, n_sites)
    jc_dists: list[float] = []
    n_saturated = 0
    for i in range(n_taxa):
        row_i = arr[i]
        for j in range(i + 1, n_taxa):
            row_j = arr[j]
            both = (row_i != None) & (row_j != None)  # noqa: E711
            n_shared = int(both.sum())
            if n_shared == 0:
                continue
            p_diff = float((row_i[both] != row_j[both]).sum()) / n_shared
            if p_diff >= 0.75:
                n_saturated += 1
            p_bounded = min(p_diff, JC_P_CAP)
            jc_dists.append(-0.75 * math.log(1.0 - (4.0 / 3.0) * p_bounded))

    if not jc_dists:
        raise ValueError("Zero valid taxon pairs for d4_jc computation")

    d4_jc = float(np.mean(jc_dists))
    return t4_pars, d4_jc, len(pars_scores), n_saturated, len(jc_dists)


def build_gene_dataframe() -> pd.DataFrame:
    """Load all 80 genes from synthesis + walrus JSON/MSA files and compute covariates."""
    if not SYNTH_PATH.exists():
        raise FileNotFoundError(f"Missing synthesis JSON: {SYNTH_PATH}")

    with SYNTH_PATH.open("r", encoding="utf-8") as fh:
        synth = json.load(fh)

    genes = synth["genes"]
    if len(genes) != 80:
        raise ValueError(f"Expected 80 genes in synthesis JSON, got {len(genes)}")

    rows: list[dict[str, Any]] = []
    for g in genes:
        gene = g["gene"]
        walrus_json_path = WALRUS_DIR / f"{gene}.walrus.json"
        walrus_msa_path = WALRUS_DIR / f"{gene}.walrus.msa.fa"
        if not walrus_json_path.exists():
            raise FileNotFoundError(f"Missing walrus JSON for {gene}: {walrus_json_path}")
        if not walrus_msa_path.exists():
            raise FileNotFoundError(f"Missing walrus MSA for {gene}: {walrus_msa_path}")

        with walrus_json_path.open("r", encoding="utf-8") as fh:
            w = json.load(fh)

        seqs = parse_fasta(walrus_msa_path)
        nwk = w["alignment_and_network"]["tree_newick"]
        nodes, root = parse_newick(nwk)

        leaf_labels = {label for children, label in nodes if not children}
        if leaf_labels != set(seqs.keys()):
            raise ValueError(f"Taxon mismatch between Newick and MSA for {gene}")

        msa_codons = int(g["msa_codons"])
        seq_lengths = {len(s) for s in seqs.values()}
        if seq_lengths != {3 * msa_codons}:
            raise ValueError(f"MSA length mismatch for {gene}: {seq_lengths} vs 3*{msa_codons}")

        t4_pars, d4_jc, n_4f_sites, n_sat_pairs, n_tot_pairs = compute_fourfold_covariates(
            seqs, nodes, root, msa_codons
        )

        admitted_taxa = int(g["admitted_taxa"])
        mean_gap_pct = float(g["mean_gap_pct"])
        eff_taxa = admitted_taxa * (1.0 - mean_gap_pct / 100.0)

        site_atlas = w["site_atlas"]
        branch_profiles = w["branch_profiles"]
        mean_hom = float(np.mean([float(sa["column_homology_posterior"]) for sa in site_atlas]))
        total_t = float(np.sum([float(bp["branch_length_subs"]) for bp in branch_profiles]))
        testable_codons = int(
            sum(
                1
                for sa in site_atlas
                if float(sa["gap_fraction"]) < 0.5 and sa["classification"] != "Invariant"
            )
        )

        if testable_codons <= 0:
            raise ValueError(f"Non-positive testable_codons for {gene}: {testable_codons}")

        arm = g["arm"]
        is_effector = 1 if arm == "Antiviral_Effector_Sensor" else 0
        is_receptor = 1 if arm == "Viral_Entry_Receptor" else 0
        is_barrier = 1 if (is_effector == 1 or is_receptor == 1) else 0

        rows.append(
            {
                "gene": gene,
                "arm": arm,
                "is_barrier": is_barrier,
                "is_effector": is_effector,
                "is_receptor": is_receptor,
                "admitted_taxa": admitted_taxa,
                "mean_gap_pct": mean_gap_pct,
                "eff_taxa": eff_taxa,
                "msa_codons": msa_codons,
                "testable_codons": testable_codons,
                "mean_hom": mean_hom,
                "total_T": total_t,
                "T4_pars": t4_pars,
                "d4_jc": d4_jc,
                "n_conserved_4f_sites": n_4f_sites,
                "n_jc_saturated_pairs": n_sat_pairs,
                "n_jc_total_pairs": n_tot_pairs,
                "innov_sites": int(g["innov_sites"]),
                "rate_2test_sites": int(g["rate_2test_sites"]),
                "prime_strict_changing_sites": int(g["prime_strict_changing_sites"]),
                "busted_e_p": float(g["busted_e_p"]),
                "busted_bh_q80": float(g["busted_bh_q80"]),
                "busted_sig": 1 if float(g["busted_bh_q80"]) <= 0.05 else 0,
            }
        )

    df = pd.DataFrame(rows)
    df["log_T4"] = np.log(df["T4_pars"])
    df["log_d4"] = np.log(df["d4_jc"])
    df["log_T"] = np.log(df["total_T"])
    df["log_eff_taxa"] = np.log(df["eff_taxa"])
    df["log_msa"] = np.log(df["msa_codons"])
    df["log_testable_codons"] = np.log(df["testable_codons"])

    numeric_cols = df.select_dtypes(include=[np.number]).columns
    nan_counts = df[numeric_cols].isna().sum()
    if int(nan_counts.sum()) != 0:
        raise ValueError(f"NaNs detected in gene dataframe: {nan_counts[nan_counts > 0].to_dict()}")
    if len(df) != 80:
        raise ValueError(f"Expected 80 rows in dataframe, got {len(df)}")

    return df


def summarize_covariates(df: pd.DataFrame) -> dict[str, Any]:
    """Compute cohort medians, IQRs, and Mann-Whitney U p-values for all covariates."""
    covariates = [
        "T4_pars",
        "d4_jc",
        "eff_taxa",
        "msa_codons",
        "mean_hom",
        "total_T",
        "testable_codons",
        "admitted_taxa",
        "mean_gap_pct",
        "n_conserved_4f_sites",
        "innov_sites",
        "rate_2test_sites",
        "prime_strict_changing_sites",
    ]

    groups = {
        "All_80": df,
        "Barrier_Combined": df[df["is_barrier"] == 1],
        "Antiviral_Effector_Sensor": df[df["arm"] == "Antiviral_Effector_Sensor"],
        "Viral_Entry_Receptor": df[df["arm"] == "Viral_Entry_Receptor"],
        "Hijacked_Cellular_Hub": df[df["arm"] == "Hijacked_Cellular_Hub"],
    }

    cohort_stats: dict[str, Any] = {}
    for gname, sub in groups.items():
        g_dict: dict[str, Any] = {"n_genes": int(len(sub))}
        for cov in covariates:
            vals = sub[cov].to_numpy(dtype=float)
            q25, med, q75 = np.percentile(vals, [25.0, 50.0, 75.0])
            g_dict[cov] = {
                "median": float(med),
                "q25": float(q25),
                "q75": float(q75),
                "iqr": float(q75 - q25),
                "mean": float(np.mean(vals)),
                "min": float(np.min(vals)),
                "max": float(np.max(vals)),
            }
        cohort_stats[gname] = g_dict

    contrasts = {
        "barrier_vs_hub": (groups["Barrier_Combined"], groups["Hijacked_Cellular_Hub"]),
        "effectors_vs_hubs": (groups["Antiviral_Effector_Sensor"], groups["Hijacked_Cellular_Hub"]),
        "receptors_vs_hubs": (groups["Viral_Entry_Receptor"], groups["Hijacked_Cellular_Hub"]),
        "effectors_vs_receptors": (groups["Antiviral_Effector_Sensor"], groups["Viral_Entry_Receptor"]),
    }

    mwu_results: dict[str, Any] = {}
    for cname, (g1, g2) in contrasts.items():
        c_dict: dict[str, Any] = {}
        for cov in covariates:
            res = mannwhitneyu(
                g1[cov].to_numpy(dtype=float),
                g2[cov].to_numpy(dtype=float),
                alternative="two-sided",
            )
            c_dict[cov] = {
                "u_statistic": float(res.statistic),
                "p_value": float(res.pvalue),
            }
        mwu_results[cname] = c_dict

    return {
        "cohort_summaries": cohort_stats,
        "mann_whitney_tests": mwu_results,
    }


def _clean_mle_retvals(retvals: dict[str, Any]) -> dict[str, Any]:
    """Convert statsmodels mle_retvals into JSON-serializable primitives."""
    cleaned: dict[str, Any] = {}
    for k, v in retvals.items():
        if isinstance(v, (bool, np.bool_)):
            cleaned[k] = bool(v)
        elif isinstance(v, (int, np.integer)):
            cleaned[k] = int(v)
        elif isinstance(v, (float, np.floating)):
            cleaned[k] = float(v)
        elif isinstance(v, str):
            cleaned[k] = v
        elif isinstance(v, np.ndarray):
            cleaned[k] = [float(x) if np.isfinite(x) else str(x) for x in v.ravel()]
        else:
            cleaned[k] = str(v)
    return cleaned


def _extract_fit_dict(
    res: Any,
    model_family: str,
    model_name: str,
    outcome: str,
    predictors: list[str],
    offset_col: str | None,
) -> dict[str, Any]:
    """Extract coefficients, RRs/ORs, 95% CIs, p-values, and verify convergence and zero NaNs."""
    converged = bool(res.mle_retvals.get("converged", False))
    if not converged:
        raise RuntimeError(f"Model {model_name} ({outcome}) failed to converge: {res.mle_retvals}")

    params = res.params
    bse = res.bse
    tvalues = res.tvalues
    pvalues = res.pvalues
    conf = res.conf_int(alpha=0.05)

    for arr_name, series in [("params", params), ("bse", bse), ("tvalues", tvalues), ("pvalues", pvalues)]:
        if np.isnan(series.to_numpy(dtype=float)).any():
            raise ValueError(f"NaN detected in {arr_name} for {model_name} ({outcome})")
    if np.isnan(conf.to_numpy(dtype=float)).any():
        raise ValueError(f"NaN detected in conf_int for {model_name} ({outcome})")

    ratio_key = "rr" if model_family == "NegativeBinomial" else "or"
    terms: dict[str, Any] = {}
    for term in params.index:
        coef = float(params[term])
        ci_low = float(conf.loc[term, 0])
        ci_high = float(conf.loc[term, 1])
        entry: dict[str, Any] = {
            "coef": coef,
            "se": float(bse[term]),
            "z": float(tvalues[term]),
            "p_value": float(pvalues[term]),
            "ci_95_low": ci_low,
            "ci_95_high": ci_high,
        }
        if term != "alpha":
            entry[ratio_key] = float(math.exp(coef))
            entry[f"{ratio_key}_ci_95_low"] = float(math.exp(ci_low))
            entry[f"{ratio_key}_ci_95_high"] = float(math.exp(ci_high))
        terms[term] = entry

    out: dict[str, Any] = {
        "model_family": model_family,
        "model_name": model_name,
        "outcome": outcome,
        "predictors": predictors,
        "offset_col": offset_col,
        "n_obs": int(res.nobs),
        "converged": converged,
        "llf": float(res.llf),
        "llnull": float(res.llnull) if hasattr(res, "llnull") else None,
        "aic": float(res.aic),
        "bic": float(res.bic),
        "mle_retvals": _clean_mle_retvals(res.mle_retvals),
        "terms": terms,
    }
    if model_family == "NegativeBinomial" and "alpha" in terms:
        out["alpha"] = terms["alpha"]["coef"]
    return out


def fit_all_models(df: pd.DataFrame) -> dict[str, Any]:
    """Fit all requested Negative Binomial and Logit MLE GLMs and verify convergence."""
    nb_outcomes = ["innov_sites", "rate_2test_sites", "prime_strict_changing_sites"]
    nb_specs = [
        (
            "primary_neutral_power",
            ["is_barrier", "log_T4", "log_eff_taxa", "log_msa", "mean_hom"],
            "msa_codons",
        ),
        (
            "primary_3arm_neutral_power",
            ["is_effector", "is_receptor", "log_T4", "log_eff_taxa", "log_msa", "mean_hom"],
            "msa_codons",
        ),
        (
            "conservative_sensitivity_total_T",
            ["is_barrier", "log_T", "log_eff_taxa", "log_msa"],
            "msa_codons",
        ),
        (
            "testable_codon_offset_unadjusted",
            ["is_barrier"],
            "testable_codons",
        ),
        (
            "msa_codon_offset_unadjusted",
            ["is_barrier"],
            "msa_codons",
        ),
    ]

    nb_results: dict[str, dict[str, Any]] = {}
    for outcome in nb_outcomes:
        nb_results[outcome] = {}
        y = df[outcome].astype(float)
        for spec_name, predictors, offset_col in nb_specs:
            X = sm.add_constant(df[predictors].astype(float), has_constant="add")
            offset = np.log(df[offset_col].astype(float))
            model = sm.NegativeBinomial(y, X, offset=offset)
            res = model.fit(disp=False, maxiter=1000)
            nb_results[outcome][spec_name] = _extract_fit_dict(
                res,
                model_family="NegativeBinomial",
                model_name=spec_name,
                outcome=outcome,
                predictors=predictors,
                offset_col=offset_col,
            )

    logit_specs = [
        ("power_adjusted", ["is_barrier", "log_d4", "log_eff_taxa", "log_msa"]),
        ("unadjusted", ["is_barrier"]),
    ]
    logit_results: dict[str, Any] = {}
    y_bin = df["busted_sig"].astype(float)
    for spec_name, predictors in logit_specs:
        X = sm.add_constant(df[predictors].astype(float), has_constant="add")
        model = sm.Logit(y_bin, X)
        res = model.fit(disp=False, maxiter=1000)
        logit_results[spec_name] = _extract_fit_dict(
            res,
            model_family="Logit",
            model_name=spec_name,
            outcome="busted_sig",
            predictors=predictors,
            offset_col=None,
        )

    return {
        "negative_binomial_models": nb_results,
        "logistic_models": logit_results,
    }


def main() -> None:
    df = build_gene_dataframe()
    cov_summary = summarize_covariates(df)
    model_results = fit_all_models(df)

    # Verify all models converged
    all_converged = True
    for outcome_dict in model_results["negative_binomial_models"].values():
        for m in outcome_dict.values():
            all_converged = all_converged and m["converged"]
    for m in model_results["logistic_models"].values():
        all_converged = all_converged and m["converged"]
    if not all_converged:
        raise RuntimeError("Not all MLE fits converged")

    payload = {
        "metadata": {
            "n_genes": int(len(df)),
            "zero_nans_verified": True,
            "all_models_converged": bool(all_converged),
            "four_fold_prefixes": sorted(FOUR_FOLD_PREFIXES),
            "four_fold_site_criterion": "dominant_prefix_in_4fold_and_count_ge_0.80_of_taxa",
            "jc_p_cap_for_saturated_pairs": JC_P_CAP,
            "total_jc_saturated_pairs": int(df["n_jc_saturated_pairs"].sum()),
            "total_jc_pairs": int(df["n_jc_total_pairs"].sum()),
            "busted_sig_criterion": "busted_bh_q80 <= 0.05",
            "sources": {
                "synthesis_json": str(SYNTH_PATH),
                "walrus_dir": str(WALRUS_DIR),
            },
        },
        "covariates": cov_summary,
        "models": model_results,
        "per_gene_data": df.to_dict(orient="records"),
    }

    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT_PATH.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    print(f"Saved results to: {OUTPUT_PATH}")
    print(f"Genes processed: {len(df)} | Zero NaNs: True | All converged: {all_converged}")
    print("\n--- Negative Binomial Models ---")
    for outcome, specs in model_results["negative_binomial_models"].items():
        for spec_name, res in specs.items():
            arm_terms = [t for t in res["terms"] if t.startswith("is_")]
            summary_parts = []
            for t in arm_terms:
                td = res["terms"][t]
                summary_parts.append(
                    f"{t}: RR={td['rr']:.3f} [{td['rr_ci_95_low']:.3f}, {td['rr_ci_95_high']:.3f}], p={td['p_value']:.3e}"
                )
            print(f"{outcome:28s} | {spec_name:32s} | conv={res['converged']} | " + "; ".join(summary_parts))

    print("\n--- Logistic Models (busted_sig) ---")
    for spec_name, res in model_results["logistic_models"].items():
        td = res["terms"]["is_barrier"]
        print(
            f"busted_sig                   | {spec_name:32s} | conv={res['converged']} | "
            f"is_barrier: OR={td['or']:.3f} [{td['or_ci_95_low']:.3f}, {td['or_ci_95_high']:.3f}], p={td['p_value']:.3e}"
        )


if __name__ == "__main__":
    main()
