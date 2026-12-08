#!/usr/bin/env python3
"""
Round-2 Computational Remediation & Calibration Suite (BARS v2):
  1. Component-level neutral FPR decomposition, first-principles Sidak-210 order-statistic
     calibration of exchangeability_p_value, 2-test rate-diversifying Simes (dFEL/FEL + MEME),
     and neutral S-PRIME (--shrinkage 0.5) FPR calibration across all 25 neutral (omega = 1.0)
     indel-rich mammalian simulations.
  2. 25 planted positive-selection (omega > 1 pervasive & episodic) + closed-alphabet two-state
     toggling indel-rich mammalian simulations tracking exact ancestral origin homology to
     benchmark Alignment Column Homology Purity, Recall (Power), Precision, and Empirical FDR
     for WALRUS vs. symmetrized MAFFT v7 + hyphy3.
  3. Multi-PDB viral receptor union footprint audit across diverse solved viral ligands
     (ACE2: 6M0J/2AJF/3KBH; DPP4: 4L72/4QZV; CD4: 1GC1/2NXY/4JZW; TFRC: 3KAS/6OAS/6UR0; NPC1: 5F1B).
  4. Tier-2 TOGA2 ascertainment funnel (7,423 -> 7,045) and UniProt KW-0051 / KW-1183 canonical
     length missingness audit, plus exact tip + clade branch mapping for admitted pseudogenes.
"""

import concurrent.futures
import gzip
import json
import math
import os
import subprocess
import sys
from collections import Counter, defaultdict

import numpy as np
from scipy.linalg import expm
from scipy.stats import fisher_exact, mannwhitneyu

sys.path.insert(0, "/Users/sergei/Projects/unalignable-arms-race/scripts")
from build_atomic_ground_truth import (
    CODON_TABLE,
    compute_structure_contacts,
    query_rcsb_entries,
    read_fasta_dict,
)
from run_remediation_analyses import (
    AA_TO_CODONS,
    SENSE_CODONS,
    build_mafft_codon_msa,
    parse_newick_simple,
)
from synthesize_full_study import ARM_ORDER, cmh_test_two_sided, fit_logistic_contact_rsa_gene_fe, map_msa_to_human

ROOT = "/Users/sergei/Projects/unalignable-arms-race"
HYPHY3 = "/Users/sergei/Development/hyphy-3/build/hyphy3"
GT = json.load(open(os.path.join(ROOT, "data/ground_truth/tier1_25gene_ground_truth.json")))
BENCH_V1 = json.load(open(os.path.join(ROOT, "results/remediation_benchmarks.json")))
RSA_ALL = {g: {int(k): v for k, v in mp.items()} for g, mp in BENCH_V1["unbound_rsa_by_gene"].items()}
VIP_JSON = os.path.join(ROOT, "data/ground_truth/uniprot_human_vips.json")
TOGA_GZ = os.path.join(ROOT, "data/toga2_completed_summaries.jsonl.gz")

WALRUS_DIR = os.path.join(ROOT, "results/walrus")
PRIME_DIR = os.path.join(ROOT, "results/prime")
NEUTRAL_DIR = os.path.join(ROOT, "results/neutral_indel_sims")
POWER_DIR = os.path.join(ROOT, "results/power_indel_sims")
OUT_V2 = os.path.join(ROOT, "results/remediation_v2_benchmarks.json")
os.makedirs(POWER_DIR, exist_ok=True)


def bh_adjust(pvals):
    n = len(pvals)
    if n == 0:
        return np.array([], dtype=np.float64)
    p = np.asarray(pvals, dtype=np.float64)
    order = np.argsort(p)
    q = np.ones(n, dtype=np.float64)
    rm = 1.0
    for r in range(n - 1, -1, -1):
        idx = order[r]
        rm = min(rm, p[idx] * n / float(r + 1))
        q[idx] = min(1.0, rm)
    return q


def compute_calibrated_site_q_vectors(j_full):
    """
    Return dict of single-pass BH q-value arrays across all sites in `j_full["site_atlas"]`:
      - fel_div_q: pervasive diversifying (dFEL if directional_drift_active else FEL, beta_pervasive > alpha)
      - meme_div_q: episodic diversifying (MEME, beta_plus > alpha)
      - rate_2test_q: 2-test rate-diversifying Simes (dFEL/FEL + MEME)
      - exch_raw_q: uncalibrated non-purifying exchangeability_p_value
      - simes3_raw_q: uncalibrated 3-test Simes
      - exch_sidak210_q: Sidak-210 order-statistic calibrated exchangeability (K = C(20,2) + 20 = 210)
      - simes3_sidak210_q: Sidak-210 calibrated 3-test non-purifying Simes
    """
    sites = j_full["site_atlas"]
    drift = bool(j_full.get("compositional_audit", {}).get("directional_drift_active", False))
    n = len(sites)
    p_fel = np.ones(n, dtype=np.float64)
    p_meme = np.ones(n, dtype=np.float64)
    p_2t = np.ones(n, dtype=np.float64)
    p_ex_raw = np.ones(n, dtype=np.float64)
    p_3t_raw = np.ones(n, dtype=np.float64)
    p_ex_sid = np.ones(n, dtype=np.float64)
    p_3t_sid = np.ones(n, dtype=np.float64)

    for i, s in enumerate(sites):
        if s.get("artifact_eliminated"):
            continue
        a = s.get("alpha") or 0.0
        bp = s.get("beta_pervasive") or 0.0
        fp = s.get("dfel_p_value") if drift else s.get("fel_p_value")
        if fp is None:
            fp = s.get("fel_p_value") if s.get("fel_p_value") is not None else 1.0
        fp = max(0.0, min(1.0, float(fp)))
        pur = (bp < a) and (fp <= 0.10)

        p1 = fp if (bp > a) else 1.0
        mp = s.get("meme_p_value") if s.get("meme_p_value") is not None else 1.0
        p2 = max(0.0, min(1.0, float(mp))) if ((s.get("beta_plus") or 0.0) > a) else 1.0

        ex_raw = s.get("exchangeability_p_value") if s.get("exchangeability_p_value") is not None else 1.0
        ex_raw = max(0.0, min(1.0, float(ex_raw)))
        p3_raw = ex_raw if (not pur) else 1.0
        # Exact first-principles Sidak order-statistic correction for maximizing ex_stat over
        # K = C(20, 2) + 20 = 190 unordered AA pairs + 20 convergent target amino acids = 210 hypotheses
        ex_sid = -math.expm1(210.0 * math.log1p(-ex_raw)) if ex_raw < 1.0 else 1.0
        p3_sid = max(0.0, min(1.0, ex_sid)) if (not pur) else 1.0

        p_fel[i] = p1
        p_meme[i] = p2
        lo2, hi2 = (p1, p2) if p1 <= p2 else (p2, p1)
        p_2t[i] = min(1.0, min(2.0 * lo2, hi2))

        p_ex_raw[i] = p3_raw
        a_raw = sorted((p1, p2, p3_raw))
        p_3t_raw[i] = min(1.0, min(3.0 * a_raw[0], 1.5 * a_raw[1], a_raw[2]))

        p_ex_sid[i] = p3_sid
        a_sid = sorted((p1, p2, p3_sid))
        p_3t_sid[i] = min(1.0, min(3.0 * a_sid[0], 1.5 * a_sid[1], a_sid[2]))

    return {
        "fel_div_q": bh_adjust(p_fel),
        "meme_div_q": bh_adjust(p_meme),
        "rate_2test_q": bh_adjust(p_2t),
        "exch_raw_q": bh_adjust(p_ex_raw),
        "simes3_raw_q": bh_adjust(p_3t_raw),
        "exch_sidak210_q": bh_adjust(p_ex_sid),
        "simes3_sidak210_q": bh_adjust(p_3t_sid),
    }


# ==============================================================================
# 1. Neutral Indel Simulation Component FPR & S-PRIME (--shrinkage 0.5) Calibration
# ==============================================================================
def run_one_neutral_sprime(gene):
    raw_fa = os.path.join(NEUTRAL_DIR, f"sim_{gene}_unaligned.fa")
    w_msa = os.path.join(NEUTRAL_DIR, f"sim_{gene}.walrus.msa.fa")
    w_nwk = os.path.join(NEUTRAL_DIR, f"sim_{gene}.walrus.nwk")
    ja_json = os.path.join(NEUTRAL_DIR, f"sim_{gene}.joint.json")
    p_json = os.path.join(NEUTRAL_DIR, f"sim_{gene}.walrus.prime.json")

    if not (os.path.exists(w_msa) and os.path.getsize(w_msa) > 200 and os.path.exists(w_nwk)):
        subprocess.run(
            [HYPHY3, "joint-align", "-u", raw_fa, "--out-msa", w_msa, "--out-tree", w_nwk, "-o", ja_json, "--threads", "4", "-q"],
            check=True,
        )
    need_prime = not (os.path.exists(p_json) and os.path.getsize(p_json) > 1000)
    if not need_prime:
        try:
            ll_chk = json.load(open(p_json))["model_fits"]["G-PRIME"]["log_likelihood"]
            if ll_chk is None or ll_chk < -1e10:
                need_prime = True
        except Exception:
            need_prime = True
    if need_prime:
        subprocess.run(
            [HYPHY3, "prime", "--alignment", w_msa, "--tree", "auto", "--property-set", "5PROP",
             "--shrinkage", "0.5", "--threads", "6", "--output", p_json, "--no-progress"],
            check=True,
        )

    p = json.load(open(p_json))
    ll_fin = p["model_fits"]["G-PRIME"]["log_likelihood"]
    assert ll_fin is not None and ll_fin > -1e10, f"Non-finite G-PRIME logL on {gene}: {ll_fin}"
    pdata = p["site_results"]["data"]
    props = [pm["name"] for pm in p["properties"]]
    nrows = p["site_results"]["row_count"]
    strict_chg = strict_con = marg_chg = marg_con = 0
    for idx in range(nrows):
        has_sc = has_scon = has_mc = has_mcon = False
        for pn in props:
            cls = pdata[f"class_{pn}"][idx]
            lam = pdata[f"lambda_{pn}"][idx]
            adjp = pdata[f"adj_p_{pn}"][idx]
            if cls == "Changing":
                has_sc = True
            elif cls == "Conserved":
                has_scon = True
            if adjp is not None and adjp <= 0.10 and lam is not None:
                if lam < 0:
                    has_mc = True
                elif lam > 0:
                    has_mcon = True
        strict_chg += int(has_sc)
        strict_con += int(has_scon)
        marg_chg += int(has_mc)
        marg_con += int(has_mcon)
    return {
        "gene": gene,
        "codons": nrows,
        "sprime_strict_changing_fp": strict_chg,
        "sprime_strict_conserved_fp": strict_con,
        "sprime_marginal_changing_fp": marg_chg,
        "sprime_marginal_conserved_fp": marg_con,
    }


def evaluate_neutral_calibration(all_genes):
    print("\n=== 1. RUNNING NEUTRAL S-PRIME (--shrinkage 0.5) & COMPONENT FPR DECOMPOSITION ===")
    sprime_reps = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        for res in ex.map(run_one_neutral_sprime, all_genes):
            print(f"  Neutral S-PRIME {res['gene']:10s}: codons={res['codons']:3d}, strict_chg={res['sprime_strict_changing_fp']}, marg_chg={res['sprime_marginal_changing_fp']}")
            sprime_reps.append(res)

    keys = ["fel_div_q", "meme_div_q", "rate_2test_q", "exch_raw_q", "simes3_raw_q", "exch_sidak210_q", "simes3_sidak210_q"]
    summary = {}
    per_rep = []
    for mode in ("walrus", "mafft"):
        tot_cols = 0
        fp_counts = {k: 0 for k in keys}
        fwer_counts = {k: 0 for k in keys}
        for g in all_genes:
            jf = json.load(open(os.path.join(NEUTRAL_DIR, f"sim_{g}.{mode}.json")))
            qvecs = compute_calibrated_site_q_vectors(jf)
            nc = len(jf["site_atlas"])
            tot_cols += nc
            for k in keys:
                fp_k = int(np.sum(qvecs[k] <= 0.10))
                fp_counts[k] += fp_k
                fwer_counts[k] += int(fp_k > 0)
        summary[mode] = {
            "total_codons": tot_cols,
            "tests": {
                k: {
                    "fp": fp_counts[k],
                    "fpr_pct": round(100.0 * fp_counts[k] / max(1, tot_cols), 4),
                    "fwer_genes": fwer_counts[k],
                    "fwer_pct": round(100.0 * fwer_counts[k] / len(all_genes), 2),
                }
                for k in keys
            },
        }

    for g, sp in zip(all_genes, sprime_reps):
        jw = json.load(open(os.path.join(NEUTRAL_DIR, f"sim_{g}.walrus.json")))
        jm = json.load(open(os.path.join(NEUTRAL_DIR, f"sim_{g}.mafft.json")))
        qw = compute_calibrated_site_q_vectors(jw)
        qm = compute_calibrated_site_q_vectors(jm)
        per_rep.append({
            "gene_template": g,
            "walrus_codons": len(jw["site_atlas"]),
            "mafft_codons": len(jm["site_atlas"]),
            "walrus_simes3_sidak210_fp": int(np.sum(qw["simes3_sidak210_q"] <= 0.10)),
            "mafft_simes3_sidak210_fp": int(np.sum(qm["simes3_sidak210_q"] <= 0.10)),
            "walrus_rate_2test_fp": int(np.sum(qw["rate_2test_q"] <= 0.10)),
            "mafft_rate_2test_fp": int(np.sum(qm["rate_2test_q"] <= 0.10)),
            "walrus_simes3_raw_fp": int(np.sum(qw["simes3_raw_q"] <= 0.10)),
            "mafft_simes3_raw_fp": int(np.sum(qm["simes3_raw_q"] <= 0.10)),
            "walrus_sprime_strict_changing_fp": sp["sprime_strict_changing_fp"],
            "walrus_sprime_marginal_changing_fp": sp["sprime_marginal_changing_fp"],
        })

    sp_tot = sum(r["codons"] for r in sprime_reps)
    sp_sc = sum(r["sprime_strict_changing_fp"] for r in sprime_reps)
    sp_scon = sum(r["sprime_strict_conserved_fp"] for r in sprime_reps)
    sp_mc = sum(r["sprime_marginal_changing_fp"] for r in sprime_reps)
    summary["walrus_sprime_shrinkage_0p5"] = {
        "total_codons": sp_tot,
        "strict_changing_fp": sp_sc,
        "strict_changing_fpr_pct": round(100.0 * sp_sc / max(1, sp_tot), 4),
        "strict_changing_fwer_genes": sum(1 for r in sprime_reps if r["sprime_strict_changing_fp"] > 0),
        "strict_conserved_fp": sp_scon,
        "strict_conserved_fpr_pct": round(100.0 * sp_scon / max(1, sp_tot), 4),
        "marginal_changing_fp": sp_mc,
        "marginal_changing_fpr_pct": round(100.0 * sp_mc / max(1, sp_tot), 4),
    }

    comparisons = {}
    for k in keys:
        wf, wc = summary["walrus"]["tests"][k]["fp"], summary["walrus"]["total_codons"]
        mf, mc = summary["mafft"]["tests"][k]["fp"], summary["mafft"]["total_codons"]
        or_v, pv = fisher_exact([[mf, mc - mf], [wf, wc - wf]], alternative="two-sided")
        comparisons[k] = {
            "mafft_vs_walrus_or": round(float(or_v), 3) if math.isfinite(or_v) else None,
            "fisher_p_two_sided": float(pv),
        }
    summary["mafft_vs_walrus_fisher"] = comparisons
    summary["replicates"] = per_rep
    print("  NEUTRAL SUMMARY WALRUS:", summary["walrus"]["tests"])
    print("  NEUTRAL SUMMARY MAFFT :", summary["mafft"]["tests"])
    print("  NEUTRAL S-PRIME       :", summary["walrus_sprime_shrinkage_0p5"])
    return summary


# ==============================================================================
# 2. 25 Planted Positive-Selection (omega > 1) + Two-State Toggling Power/FDR Sims
# ==============================================================================
def build_codon_Q_omega(omega, kappa=2.4, neutral_scale=None):
    """Build 61x61 MG94 codon rate matrix for a given dN/dS = omega, scaled by the neutral (omega=1) synonymous clock."""
    n = len(SENSE_CODONS)
    Q = np.zeros((n, n), dtype=np.float64)
    transitions = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
    for i, c1 in enumerate(SENSE_CODONS):
        aa1 = CODON_TABLE[c1]
        for j, c2 in enumerate(SENSE_CODONS):
            if i == j:
                continue
            diffs = [(k, c1[k], c2[k]) for k in range(3) if c1[k] != c2[k]]
            if len(diffs) == 1:
                _, b1, b2 = diffs[0]
                base = kappa if (b1, b2) in transitions else 1.0
                if aa1 != CODON_TABLE[c2]:
                    base *= omega
                Q[i, j] = base
        Q[i, i] = -np.sum(Q[i])
    scale = neutral_scale if neutral_scale is not None else float(-np.mean(np.diag(Q)))
    Q /= scale
    return Q, scale


def build_codon_Q_toggle(aa_pair, omega_pair=5.5, omega_out=0.03, kappa=2.4, neutral_scale=1.0):
    """
    Build 61x61 closed-alphabet two-state super-toggling codon rate matrix between a 1-step-adjacent
    amino-acid pair `aa_pair = (A1, A2)` (e.g., ('K','E'), ('R','Q'), ('N','D'), ('S','R')):
      - Synonymous substitutions within A1 or A2: rate 1 (or kappa)
      - Nonsynonymous toggles between A1 and A2: rate omega_pair * (1 or kappa)
      - Escapes outside {A1, A2}: strongly purified at omega_out * (1 or kappa)
      - Return into {A1, A2} from outside: rate 2.0 * (1 or kappa)
    """
    s_pair = set(aa_pair)
    n = len(SENSE_CODONS)
    Q = np.zeros((n, n), dtype=np.float64)
    transitions = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
    for i, c1 in enumerate(SENSE_CODONS):
        aa1 = CODON_TABLE[c1]
        for j, c2 in enumerate(SENSE_CODONS):
            if i == j:
                continue
            aa2 = CODON_TABLE[c2]
            diffs = [(k, c1[k], c2[k]) for k in range(3) if c1[k] != c2[k]]
            if len(diffs) == 1:
                _, b1, b2 = diffs[0]
                base = kappa if (b1, b2) in transitions else 1.0
                if aa1 == aa2:
                    mult = 1.0
                elif aa1 in s_pair and aa2 in s_pair:
                    mult = omega_pair
                elif aa1 in s_pair and aa2 not in s_pair:
                    mult = omega_out
                else:
                    mult = 2.0
                Q[i, j] = base * mult
        Q[i, i] = -np.sum(Q[i])
    Q /= neutral_scale
    return Q


_, NEUTRAL_CLOCK_SCALE = build_codon_Q_omega(1.0)
RATE_MATS = {
    "purifying": build_codon_Q_omega(0.20, neutral_scale=NEUTRAL_CLOCK_SCALE)[0],
    "neutral": build_codon_Q_omega(1.00, neutral_scale=NEUTRAL_CLOCK_SCALE)[0],
    "pervasive_pos": build_codon_Q_omega(3.50, neutral_scale=NEUTRAL_CLOCK_SCALE)[0],
    "episodic_bg": build_codon_Q_omega(0.30, neutral_scale=NEUTRAL_CLOCK_SCALE)[0],
    "episodic_fg": build_codon_Q_omega(8.00, neutral_scale=NEUTRAL_CLOCK_SCALE)[0],
}
TOGGLE_PAIRS = [("K", "E"), ("R", "Q"), ("N", "D"), ("S", "R")]
for idx_tp, tp in enumerate(TOGGLE_PAIRS):
    RATE_MATS[f"toggle_{idx_tp}"] = build_codon_Q_toggle(tp, omega_pair=5.5, omega_out=0.03, neutral_scale=NEUTRAL_CLOCK_SCALE)

MAT_EIG = {}
for mk, Qm in RATE_MATS.items():
    ev, V = np.linalg.eig(Qm)
    MAT_EIG[mk] = (np.real(ev), np.real(V), np.real(np.linalg.inv(V)))


def trans_prob_matrix(mat_key, t):
    ev, V, Vinv = MAT_EIG[mat_key]
    P = V @ np.diag(np.exp(ev * max(1e-5, t))) @ Vinv
    P = np.clip(P, 0.0, 1.0)
    P /= np.sum(P, axis=1, keepdims=True)
    return P


def simulate_planted_power_dataset(gene, seed):
    """
    Simulate L0 = 180 root codons along the empirical Tier-1 phylogeny of `gene` with 3 indel-hotspot
    surface loops ([38..52], [92..106], [137..151]; 45 hotspot codons + 135 ordered codons):
      - 24 rate-diversifying sites: 12 pervasive (omega = 3.5; 6 loop, 6 ordered) + 12 episodic (omega+ = 8.0 on 30% branches; 6 loop, 6 ordered)
      - 12 two-state toggling sites (omega_pair = 5.5, omega_out = 0.03; 6 loop, 6 ordered)
      - 105 purifying sites (omega = 0.20) + 39 neutral sites (omega = 1.0) = 144 null root sites (80%)
      - Lineage whole-codon insertions/deletions concentrated in the 3 surface-loop hotspots; inserted codons evolve neutrally (omega = 1.0).
    Tracks exact ground-truth `origin_id` for every non-gap codon in every extant tip!
    """
    rng = np.random.default_rng(seed)
    truth_json = os.path.join(POWER_DIR, f"pow_{gene}_truth.json")
    raw_fa = os.path.join(POWER_DIR, f"pow_{gene}_unaligned.fa")
    if os.path.exists(truth_json) and os.path.exists(raw_fa) and os.path.getsize(raw_fa) > 500:
        return raw_fa, truth_json

    w = json.load(open(os.path.join(WALRUS_DIR, f"{gene}.walrus.json")))
    tree_p = os.path.join(WALRUS_DIR, f"{gene}.walrus.nwk")
    nwk = open(tree_p).read().strip() if os.path.exists(tree_p) else w["alignment_and_network"]["tree_newick"]
    root = parse_newick_simple(nwk)

    L0 = 180
    hotspot_set = set(range(38, 53)) | set(range(92, 107)) | set(range(137, 152))
    loop_pool = sorted(hotspot_set)
    ord_pool = [i for i in range(L0) if i not in hotspot_set]
    rng.shuffle(loop_pool)
    rng.shuffle(ord_pool)

    perv_sites = set(loop_pool[:6] + ord_pool[:6])
    epis_sites = set(loop_pool[6:12] + ord_pool[6:12])
    togg_sites = set(loop_pool[12:18] + ord_pool[12:18])
    rem_sites = loop_pool[18:] + ord_pool[18:]
    rng.shuffle(rem_sites)
    neut_sites = set(rem_sites[:39])

    site_meta = {}
    root_seq = []
    for r in range(L0):
        in_loop = r in hotspot_set
        if r in perv_sites:
            reg = "pervasive_pos"
            mkey = "pervasive_pos"
            c0 = int(rng.integers(0, len(SENSE_CODONS)))
        elif r in epis_sites:
            reg = "episodic_pos"
            mkey = "episodic_pos"
            c0 = int(rng.integers(0, len(SENSE_CODONS)))
        elif r in togg_sites:
            t_idx = r % len(TOGGLE_PAIRS)
            reg = f"toggle_{t_idx}"
            mkey = reg
            pair_cods = [SENSE_CODONS.index(cd) for aa in TOGGLE_PAIRS[t_idx] for cd in AA_TO_CODONS[aa]]
            c0 = int(rng.choice(pair_cods))
        elif r in neut_sites:
            reg = "neutral"
            mkey = "neutral"
            c0 = int(rng.integers(0, len(SENSE_CODONS)))
        else:
            reg = "purifying"
            mkey = "purifying"
            c0 = int(rng.integers(0, len(SENSE_CODONS)))
        site_meta[str(r)] = {"regime": reg, "in_hotspot": in_loop, "is_true_positive": reg not in ("purifying", "neutral")}
        root_seq.append((r, c0, mkey))

    n_branches = max(1, len(w["branch_profiles"]))
    emp_indels = w["alignment_and_network"]["branch_indel_events"]
    indel_prob_per_branch = min(0.42, max(0.05, emp_indels / (n_branches * 3.0)))

    next_ins_id = [-1]
    tips_nt = {}
    tips_origins = {}

    def evolve(node, parent_items, is_root=False):
        items = list(parent_items)
        if not is_root:
            t = max(1e-5, node["length"])
            P_cache = {mk: trans_prob_matrix(mk, t) for mk in ("purifying", "neutral", "pervasive_pos", "episodic_bg", "episodic_fg", "toggle_0", "toggle_1", "toggle_2", "toggle_3")}
            new_items = []
            for (oid, c_idx, mk) in items:
                if mk == "episodic_pos":
                    use_mk = "episodic_fg" if (rng.random() < 0.30) else "episodic_bg"
                else:
                    use_mk = mk
                P = P_cache[use_mk]
                c_new = int(rng.choice(len(SENSE_CODONS), p=P[c_idx]))
                new_items.append((oid, c_new, mk))
            items = new_items

            # Overlapping surface-loop whole-codon indels
            n_ev = rng.poisson(indel_prob_per_branch * (1.0 + 3.0 * min(0.5, t)))
            for _ in range(n_ev):
                if len(items) < 70:
                    break
                center = int(len(items) * rng.choice([0.25, 0.55, 0.80])) + int(rng.integers(-6, 7))
                pos = max(4, min(len(items) - 5, center))
                ilen = int(rng.choice([1, 2, 3, 4, 5], p=[0.30, 0.30, 0.20, 0.12, 0.08]))
                if rng.random() < 0.50:
                    ins = []
                    for _k in range(ilen):
                        iid = next_ins_id[0]
                        next_ins_id[0] -= 1
                        site_meta[str(iid)] = {"regime": "neutral_insertion", "in_hotspot": True, "is_true_positive": False}
                        ins.append((iid, int(rng.integers(0, len(SENSE_CODONS))), "neutral"))
                    items = items[:pos] + ins + items[pos:]
                else:
                    endp = min(len(items) - 3, pos + ilen)
                    if endp > pos:
                        items = items[:pos] + items[endp:]

        if not node["children"]:
            if node["name"]:
                tips_nt[node["name"]] = "".join(SENSE_CODONS[x[1]] for x in items)
                tips_origins[node["name"]] = [x[0] for x in items]
        else:
            for ch in node["children"]:
                evolve(ch, items, is_root=False)

    evolve(root, root_seq, is_root=True)
    with open(raw_fa, "w", encoding="utf-8") as out:
        for nm, s in tips_nt.items():
            out.write(f">{nm}\n{s}\n")
    json.dump({"L0": L0, "site_meta": site_meta, "tips_origins": tips_origins}, open(truth_json, "w"), indent=2)
    return raw_fa, truth_json


def score_msa_against_planted_truth(msa_fa, j_full, truth):
    seqs = read_fasta_dict(msa_fa)
    tips_origins = truth["tips_origins"]
    site_meta = truth["site_meta"]
    taxa = [t for t in seqs if t in tips_origins]
    n_cols = len(next(iter(seqs.values()))) // 3

    # Map every non-gap codon in (taxon, col) -> true origin_id
    col_origins = [Counter() for _ in range(n_cols)]
    for t in taxa:
        s = seqs[t]
        origs = tips_origins[t]
        seq_idx = 0
        for c in range(n_cols):
            cod = s[c * 3: (c + 1) * 3]
            if cod != "---":
                if seq_idx < len(origs):
                    col_origins[c][origs[seq_idx]] += 1
                seq_idx += 1

    purities = []
    hotspot_purities = []
    col_maj_origin = []
    for c in range(n_cols):
        cnt = col_origins[c]
        tot = sum(cnt.values())
        if tot == 0:
            col_maj_origin.append(None)
            continue
        maj_oid, maj_n = cnt.most_common(1)[0]
        pur = maj_n / float(tot)
        purities.append(pur)
        meta = site_meta[str(maj_oid)]
        if meta["in_hotspot"]:
            hotspot_purities.append(pur)
        col_maj_origin.append(maj_oid)

    qvecs = compute_calibrated_site_q_vectors(j_full)
    planted_all = {int(k) for k, v in site_meta.items() if int(k) >= 0 and v["is_true_positive"]}
    planted_rate = {int(k) for k, v in site_meta.items() if int(k) >= 0 and v["regime"] in ("pervasive_pos", "episodic_pos")}
    planted_togg = {int(k) for k, v in site_meta.items() if int(k) >= 0 and v["regime"].startswith("toggle_")}
    planted_loop = {int(k) for k, v in site_meta.items() if int(k) >= 0 and v["is_true_positive"] and v["in_hotspot"]}

    # Restrict recall denominator to planted sites surviving in >= 3 extant tips
    extant_counts = Counter(oid for orig_list in tips_origins.values() for oid in orig_list if oid >= 0)
    planted_all = {oid for oid in planted_all if extant_counts[oid] >= 3}
    planted_rate = {oid for oid in planted_rate if extant_counts[oid] >= 3}
    planted_togg = {oid for oid in planted_togg if extant_counts[oid] >= 3}
    planted_loop = {oid for oid in planted_loop if extant_counts[oid] >= 3}

    metrics = {
        "n_cols": n_cols,
        "mean_homology_purity": float(np.mean(purities)) if purities else 1.0,
        "hotspot_homology_purity": float(np.mean(hotspot_purities)) if hotspot_purities else 1.0,
        "extant_planted_all": len(planted_all),
        "extant_planted_rate": len(planted_rate),
        "extant_planted_toggle": len(planted_togg),
        "extant_planted_loop": len(planted_loop),
    }

    for qname in ("simes3_sidak210_q", "rate_2test_q", "simes3_raw_q"):
        q = qvecs[qname]
        tp_cols = fp_cols = loop_tp_cols = loop_fp_cols = 0
        rec_all, rec_rate, rec_togg, rec_loop = set(), set(), set(), set()
        for c in range(min(n_cols, len(q))):
            if q[c] <= 0.10:
                oid = col_maj_origin[c]
                if oid is None:
                    fp_cols += 1
                    continue
                meta = site_meta[str(oid)]
                # A called column is a true positive iff its majority homologous origin is a planted adaptive site
                # AND at least 50% of residues in the column genuinely share that ancestral origin (not a chimeric register collapse)
                tot_c = sum(col_origins[c].values())
                pur_c = col_origins[c][oid] / float(max(1, tot_c))
                if meta["is_true_positive"] and pur_c >= 0.50:
                    tp_cols += 1
                    if meta["in_hotspot"]:
                        loop_tp_cols += 1
                    if oid in planted_all:
                        rec_all.add(oid)
                    if oid in planted_rate:
                        rec_rate.add(oid)
                    if oid in planted_togg:
                        rec_togg.add(oid)
                    if oid in planted_loop:
                        rec_loop.add(oid)
                else:
                    fp_cols += 1
                    if meta["in_hotspot"]:
                        loop_fp_cols += 1
        metrics[qname] = {
            "tp_cols": tp_cols,
            "fp_cols": fp_cols,
            "loop_tp_cols": loop_tp_cols,
            "loop_fp_cols": loop_fp_cols,
            "recovered_all": len(rec_all),
            "recovered_rate": len(rec_rate),
            "recovered_toggle": len(rec_togg),
            "recovered_loop": len(rec_loop),
        }
    return metrics


def eval_one_power_sim(idx_gene):
    idx, gene = idx_gene
    raw_fa, truth_json = simulate_planted_power_dataset(gene, seed=20261225 + idx)
    mafft_fa = os.path.join(POWER_DIR, f"pow_{gene}.mafft.fa")
    mafft_json = os.path.join(POWER_DIR, f"pow_{gene}.mafft.json")
    walrus_msa = os.path.join(POWER_DIR, f"pow_{gene}.walrus.msa.fa")
    walrus_json = os.path.join(POWER_DIR, f"pow_{gene}.walrus.json")

    if not (os.path.exists(mafft_fa) and os.path.getsize(mafft_fa) > 500):
        build_mafft_codon_msa(raw_fa, mafft_fa)
    if not (os.path.exists(mafft_json) and os.path.getsize(mafft_json) > 1000):
        subprocess.run([HYPHY3, "characterize", "-a", mafft_fa, "--threads", "3", "--no-html", "-q", "-o", mafft_json], check=True)
    if not (os.path.exists(walrus_json) and os.path.getsize(walrus_json) > 1000 and os.path.exists(walrus_msa)):
        subprocess.run([HYPHY3, "characterize", "-u", raw_fa, "--no-spr", "--threads", "3", "--no-html", "-q",
                        "--out-msa", walrus_msa, "-o", walrus_json], check=True)

    truth = json.load(open(truth_json))
    m_res = score_msa_against_planted_truth(mafft_fa, json.load(open(mafft_json)), truth)
    w_res = score_msa_against_planted_truth(walrus_msa, json.load(open(walrus_json)), truth)
    return {"gene_template": gene, "walrus": w_res, "mafft": m_res}


def run_planted_power_suite(all_genes):
    print("\n=== 2. RUNNING 25 PLANTED POSITIVE-SELECTION & TOGGLING INDEL SIMULATIONS ===")
    reps = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
        for r in ex.map(eval_one_power_sim, list(enumerate(all_genes))):
            ws = r["walrus"]["simes3_sidak210_q"]
            ms = r["mafft"]["simes3_sidak210_q"]
            print(
                f"  Power {r['gene_template']:10s}: WALRUS TP={ws['tp_cols']:2d} FP={ws['fp_cols']:2d} (purity={100*r['walrus']['hotspot_homology_purity']:5.1f}%) | "
                f"MAFFT TP={ms['tp_cols']:2d} FP={ms['fp_cols']:2d} (purity={100*r['mafft']['hotspot_homology_purity']:5.1f}%)"
            )
            reps.append(r)

    pooled = {}
    for method in ("walrus", "mafft"):
        ext_all = sum(r[method]["extant_planted_all"] for r in reps)
        ext_rate = sum(r[method]["extant_planted_rate"] for r in reps)
        ext_togg = sum(r[method]["extant_planted_toggle"] for r in reps)
        ext_loop = sum(r[method]["extant_planted_loop"] for r in reps)
        m_out = {
            "total_cols": sum(r[method]["n_cols"] for r in reps),
            "mean_homology_purity_pct": round(100.0 * float(np.mean([r[method]["mean_homology_purity"] for r in reps])), 2),
            "hotspot_homology_purity_pct": round(100.0 * float(np.mean([r[method]["hotspot_homology_purity"] for r in reps])), 2),
            "extant_planted_all": ext_all,
            "extant_planted_rate": ext_rate,
            "extant_planted_toggle": ext_togg,
            "extant_planted_loop": ext_loop,
            "tests": {},
        }
        for qname in ("simes3_sidak210_q", "rate_2test_q", "simes3_raw_q"):
            tp = sum(r[method][qname]["tp_cols"] for r in reps)
            fp = sum(r[method][qname]["fp_cols"] for r in reps)
            ltp = sum(r[method][qname]["loop_tp_cols"] for r in reps)
            lfp = sum(r[method][qname]["loop_fp_cols"] for r in reps)
            rc_all = sum(r[method][qname]["recovered_all"] for r in reps)
            rc_rate = sum(r[method][qname]["recovered_rate"] for r in reps)
            rc_togg = sum(r[method][qname]["recovered_toggle"] for r in reps)
            rc_loop = sum(r[method][qname]["recovered_loop"] for r in reps)
            m_out["tests"][qname] = {
                "tp_cols": tp,
                "fp_cols": fp,
                "precision_pct": round(100.0 * tp / max(1, tp + fp), 2),
                "empirical_fdr_pct": round(100.0 * fp / max(1, tp + fp), 2),
                "loop_tp_cols": ltp,
                "loop_fp_cols": lfp,
                "loop_precision_pct": round(100.0 * ltp / max(1, ltp + lfp), 2),
                "loop_empirical_fdr_pct": round(100.0 * lfp / max(1, ltp + lfp), 2),
                "recall_all_pct": round(100.0 * rc_all / max(1, ext_all), 2),
                "recall_rate_pct": round(100.0 * rc_rate / max(1, ext_rate), 2),
                "recall_toggle_pct": round(100.0 * rc_togg / max(1, ext_togg), 2),
                "recall_loop_pct": round(100.0 * rc_loop / max(1, ext_loop), 2),
                "recovered_all": rc_all,
                "recovered_rate": rc_rate,
                "recovered_toggle": rc_togg,
                "recovered_loop": rc_loop,
            }
        pooled[method] = m_out
    pooled["replicates"] = reps
    print("  PLANTED POWER POOLED WALRUS:", pooled["walrus"]["tests"])
    print("  PLANTED POWER POOLED MAFFT :", pooled["mafft"]["tests"])
    return pooled


# ==============================================================================
# 3. Multi-PDB Viral Entry Receptor Union Footprint Audit
# ==============================================================================
def run_multi_pdb_receptor_audit():
    print("\n=== 3. MULTI-PDB VIRAL RECEPTOR UNION FOOTPRINT AUDIT ===")
    receptor_multi_pdbs = {
        "ACE2": ["6M0J", "2AJF", "3KBH"],   # SARS-CoV-2, SARS-CoV-1, HCoV-NL63
        "DPP4": ["4L72", "4QZV"],           # MERS-CoV, Bat CoV HKU4
        "CD4":  ["1GC1", "2NXY", "4JZW"],   # HIV-1 HXBc2, YU2, Clade C gp120
        "TFRC": ["3KAS", "6OAS", "6UR0"],   # Machupo GP1, Junin GP1, EEEV E2-E1
        "NPC1": ["5F1B"],                   # Ebola GP
    }
    all_pids = [pid for plist in receptor_multi_pdbs.values() for pid in plist]
    rcsb_entries = query_rcsb_entries(all_pids)

    per_rec = {}
    cmh_sid = []
    cmh_sp = []
    glm_sid = []
    tot_c = tot_ci = tot_csp = tot_sf = tot_sfi = tot_sfsp = 0

    for g, pids in receptor_multi_pdbs.items():
        g_gt = GT[g]
        up_acc = g_gt["uniprot"]
        hum_aa = g_gt["human_ref_seq"]
        dmin_union, p_sums = compute_structure_contacts(
            g, up_acc, hum_aa, {"pdbs": pids, "partner_mode": "viral"}, rcsb_entries
        )
        h2c = map_msa_to_human(os.path.join(WALRUS_DIR, f"{g}.walrus.msa.fa"))[4]
        jw = json.load(open(os.path.join(WALRUS_DIR, f"{g}.walrus.json")))
        q_sid = compute_calibrated_site_q_vectors(jw)["simes3_sidak210_q"]
        p = json.load(open(os.path.join(PRIME_DIR, f"{g}.prime.json")))
        pdata = p["site_results"]["data"]
        props = [pm["name"] for pm in p["properties"]]
        sp_sites = {pdata["site"][k] for k in range(p["site_results"]["row_count"]) if any(pdata[f"class_{pn}"][k] == "Changing" for pn in props)}
        rmap = RSA_ALL[g]

        # Restrict comparison to the pre-registered resolved ectodomain residues so RSA denominator is 100% covered
        base_res = set(g_gt["resolved_residues_1idx"])
        c45_u = sorted(hp for hp in base_res if hp in h2c and dmin_union.get(hp, 999.0) <= 4.5)
        gt8_u = sorted(hp for hp in base_res if hp in h2c and dmin_union.get(hp, 999.0) > 8.0)
        sf_u = [hp for hp in gt8_u if rmap.get(hp, 0.0) >= 0.20]

        ci = sum(1 for hp in c45_u if q_sid[h2c[hp] - 1] <= 0.10)
        csp = sum(1 for hp in c45_u if h2c[hp] in sp_sites)
        sfi = sum(1 for hp in sf_u if q_sid[h2c[hp] - 1] <= 0.10)
        sfsp = sum(1 for hp in sf_u if h2c[hp] in sp_sites)

        tot_c += len(c45_u); tot_ci += ci; tot_csp += csp
        tot_sf += len(sf_u); tot_sfi += sfi; tot_sfsp += sfsp
        cmh_sid.append((ci, len(c45_u) - ci, sfi, len(sf_u) - sfi))
        cmh_sp.append((csp, len(c45_u) - csp, sfsp, len(sf_u) - sfsp))
        for hp in c45_u:
            glm_sid.append((1.0, rmap.get(hp, 0.35), g, float(q_sid[h2c[hp] - 1] <= 0.10)))
        for hp in gt8_u:
            glm_sid.append((0.0, rmap.get(hp, 0.15), g, float(q_sid[h2c[hp] - 1] <= 0.10)))

        per_rec[g] = {
            "pdbs_used": [x["pdb_id"] for x in p_sums],
            "single_pdb_contacts": len(g_gt["contact_4p5A_1idx"]),
            "union_contacts_4p5A": len(c45_u),
            "union_selected_sidak3": ci,
            "union_selected_sidak3_pct": round(100.0 * ci / max(1, len(c45_u)), 2),
            "union_sprime_strict": csp,
            "union_sprime_strict_pct": round(100.0 * csp / max(1, len(c45_u)), 2),
            "accessible_gt8A_total": len(sf_u),
            "accessible_gt8A_selected_sidak3": sfi,
            "accessible_gt8A_selected_sidak3_pct": round(100.0 * sfi / max(1, len(sf_u)), 2),
            "accessible_gt8A_sprime_strict": sfsp,
            "accessible_gt8A_sprime_strict_pct": round(100.0 * sfsp / max(1, len(sf_u)), 2),
        }
        print(f"  Multi-PDB {g:5s} ({','.join(per_rec[g]['pdbs_used'])}): <=4.5A={ci}/{len(c45_u)} ({100*ci/max(1,len(c45_u)):.1f}%) [S-PRIME {csp}/{len(c45_u)}] vs Acc>8A={sfi}/{len(sf_u)} ({100*sfi/max(1,len(sf_u)):.1f}%) [S-PRIME {sfsp}/{len(sf_u)}]")

    or_cmh_s, p_cmh_s = cmh_test_two_sided(cmh_sid)
    or_cmh_p, p_cmh_p = cmh_test_two_sided(cmh_sp)
    glm_res = fit_logistic_contact_rsa_gene_fe(glm_sid)
    out = {
        "per_receptor": per_rec,
        "pooled_union_contacts": tot_c,
        "pooled_union_selected_sidak3": tot_ci,
        "pooled_union_selected_sidak3_pct": round(100.0 * tot_ci / max(1, tot_c), 2),
        "pooled_union_sprime_strict": tot_csp,
        "pooled_union_sprime_strict_pct": round(100.0 * tot_csp / max(1, tot_c), 2),
        "pooled_accessible_gt8A": tot_sf,
        "pooled_accessible_gt8A_selected_sidak3": tot_sfi,
        "pooled_accessible_gt8A_selected_sidak3_pct": round(100.0 * tot_sfi / max(1, tot_sf), 2),
        "pooled_accessible_gt8A_sprime_strict": tot_sfsp,
        "pooled_accessible_gt8A_sprime_strict_pct": round(100.0 * tot_sfsp / max(1, tot_sf), 2),
        "cmh_sidak3_union_vs_accessible": {"or": or_cmh_s, "p_two_sided": p_cmh_s},
        "cmh_sprime_union_vs_accessible": {"or": or_cmh_p, "p_two_sided": p_cmh_p},
        "glm_sidak3_union_rsa_gene_fe": glm_res,
    }
    print("  MULTI-PDB RECEPTOR POOLED:", out["cmh_sidak3_union_vs_accessible"], out["cmh_sprime_union_vs_accessible"], out["glm_sidak3_union_rsa_gene_fe"])
    return out


# ==============================================================================
# 4. Tier-2 TOGA2 Ascertainment Funnel & UniProt KW-0051 / KW-1183 Missingness
# ==============================================================================
def run_toga2_ascertainment_and_missingness_audit():
    print("\n=== 4. TIER-2 TOGA2 ASCERTAINMENT FUNNEL & KW-0051/KW-1183 MISSINGNESS AUDIT ===")
    tot_lines = n_err = n_lt_taxa = n_lt_cod = n_pass_tx = 0
    by_gs = {}
    all_raw_gs = set()
    with gzip.open(TOGA_GZ, "rt") as f:
        for ln in f:
            if not ln.strip():
                continue
            tot_lines += 1
            r = json.loads(ln)
            gs = r.get("gene_symbol", "")
            if gs:
                all_raw_gs.add(gs)
            if r.get("error"):
                n_err += 1
                continue
            if r.get("num_taxa", 0) < 25:
                n_lt_taxa += 1
                continue
            if r.get("num_codons", 0) < 50:
                n_lt_cod += 1
                continue
            n_pass_tx += 1
            if gs:
                if gs not in by_gs or (r["num_taxa"], r["num_codons"]) > (by_gs[gs]["num_taxa"], by_gs[gs]["num_codons"]):
                    by_gs[gs] = r

    # Fetch Swiss-Prot human canonical protein lengths for KW-0051 and KW-1183 via curl
    def fetch_kw_lengths(kw_id):
        url = f"https://rest.uniprot.org/uniprotkb/search?query=(organism_id:9606)+AND+(reviewed:true)+AND+(keyword:{kw_id})&fields=accession,gene_primary,length&format=tsv&size=500"
        res = subprocess.run(["curl", "-sS", "--max-time", "20", url], capture_output=True, text=True, check=True)
        mp = {}
        for ln in res.stdout.splitlines()[1:]:
            pts = ln.split("\t")
            if len(pts) >= 3 and pts[1].strip() and pts[2].strip().isdigit():
                mp[pts[1].strip()] = int(pts[2].strip())
        return mp

    kw0051_len = fetch_kw_lengths("KW-0051")
    kw1183_len = fetch_kw_lengths("KW-1183")
    vips = json.load(open(VIP_JSON))
    av_set = set(vips["antiviral_genes"])
    rec_set = set(vips["viral_receptor_kw1183_genes"]) - av_set

    def audit_kw(gene_set, len_map):
        inc = [len_map[g] for g in gene_set if g in by_gs and g in len_map]
        filt_in_raw = [g for g in gene_set if g in all_raw_gs and g not in by_gs]
        unqueued = [len_map[g] for g in gene_set if g not in by_gs and g in len_map]
        p_mwu = float(mannwhitneyu(inc, unqueued, alternative="two-sided")[1]) if inc and unqueued else None
        return {
            "uniprot_total": len(gene_set),
            "in_toga2_7045": sum(1 for g in gene_set if g in by_gs),
            "in_raw_7423_but_filtered": len(filt_in_raw),
            "filtered_genes": sorted(filt_in_raw),
            "not_in_completed_7423_batch": sum(1 for g in gene_set if g not in all_raw_gs),
            "median_aa_included": int(np.median(inc)) if inc else None,
            "median_aa_excluded": int(np.median(unqueued)) if unqueued else None,
            "length_mwu_two_sided_p": p_mwu,
        }

    out = {
        "completed_transcript_runs": tot_lines,
        "runtime_errors": n_err,
        "excluded_lt25_taxa": n_lt_taxa,
        "excluded_lt50_codons": n_lt_cod,
        "passing_transcripts": n_pass_tx,
        "unique_passing_human_genes": len(by_gs),
        "unique_raw_human_genes": len(all_raw_gs),
        "kw0051_antiviral_missingness": audit_kw(av_set, kw0051_len),
        "kw1183_receptor_missingness": audit_kw(rec_set, kw1183_len),
    }
    print("  TOGA2 FUNNEL & MISSINGNESS:", json.dumps(out, indent=2))
    return out


def verify_and_repair_empirical_sprime(all_genes):
    print("\n=== 0. AUDITING ALL 25 EMPIRICAL TIER-1 S-PRIME LOG-LIKELIHOODS ===")
    for g in all_genes:
        p_json = os.path.join(PRIME_DIR, f"{g}.prime.json")
        sense_msa = os.path.join(PRIME_DIR, f"{g}.walrus.sense.fa")
        p = json.load(open(p_json))
        ll = p["model_fits"]["G-PRIME"]["log_likelihood"]
        if ll is None or ll < -1e10:
            print(f"  Repairing {g}.prime.json (previous --ohmic overflow logL={ll:.2e}) with --tree auto...")
            subprocess.run(
                [HYPHY3, "prime", "--alignment", sense_msa, "--tree", "auto", "--property-set", "5PROP",
                 "--shrinkage", "0.5", "--threads", "8", "--output", p_json, "--no-progress"],
                check=True,
            )
            p2 = json.load(open(p_json))
            ll2 = p2["model_fits"]["G-PRIME"]["log_likelihood"]
            assert ll2 is not None and ll2 > -1e10, f"Empirical S-PRIME repair failed for {g}: {ll2}"
            print(f"  Repaired {g}.prime.json: finite G-PRIME logL = {ll2:.2f}")


def main():
    all_genes = [g for _, gl in ARM_ORDER for g in gl]
    verify_and_repair_empirical_sprime(all_genes)
    neutral_cal = evaluate_neutral_calibration(all_genes)
    power_cal = run_planted_power_suite(all_genes)
    multi_pdb = run_multi_pdb_receptor_audit()
    toga2_funnel = run_toga2_ascertainment_and_missingness_audit()

    out = {
        "neutral_indel_calibration": neutral_cal,
        "planted_power_indel_simulations": power_cal,
        "multi_pdb_receptor_union_audit": multi_pdb,
        "toga2_ascertainment_and_missingness": toga2_funnel,
    }
    with open(OUT_V2, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print("\nSaved complete Round-2 remediation benchmarks ->", OUT_V2)


if __name__ == "__main__":
    main()
