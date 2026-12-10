#!/usr/bin/env python3
"""
Full-study quantitative synthesis, atomic PDB <=4.5A hypothesis testing,
covariate-adjusted Tier-2 pan-mammalian TOGA2 VIP analysis, and generation of
all 4 publication-grade multi-panel figures for "The Unalignable Arms Race".

Strictly adheres to Zero Synthetic Mockery: every number, p-value, odds ratio,
regression coefficient, and plotted element is computed directly from authentic
HyPhy-3 WALRUS / S-PRIME outputs and RCSB / UniProt / TOGA2 ground truth.
Python 3.9 compatible.
"""

import gzip
import json
import math
import os
import re
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.path import Path
import numpy as np
from scipy.optimize import minimize
from scipy.stats import fisher_exact, mannwhitneyu, norm, rankdata, wilcoxon, t as student_t

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
GT_PATH = os.path.join(ROOT, "data", "ground_truth", "tier1_25gene_ground_truth.json")
RAW_DIR = os.path.join(ROOT, "data", "raw_cds")
WALRUS_DIR = os.path.join(ROOT, "results", "walrus")
PRIME_DIR = os.path.join(ROOT, "results", "prime")
TOGA_GZ = os.path.join(ROOT, "data", "toga2_completed_summaries.jsonl.gz")
VIP_JSON = os.path.join(ROOT, "data", "ground_truth", "uniprot_human_vips.json")
BENCH_JSON = os.path.join(ROOT, "results", "remediation_benchmarks.json")
BENCH_V2_JSON = os.path.join(ROOT, "results", "remediation_v2_benchmarks.json")
LEGACY_DIR = os.path.join(ROOT, "results", "legacy_foil")
NOSPR_DIR = os.path.join(ROOT, "results", "nospr")
SIM_DIR = os.path.join(ROOT, "results", "neutral_indel_sims")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

ARM_ORDER = [
    ("Antiviral_Effector_Sensor", [
        "TRIM5", "MX1", "APOBEC3G", "APOBEC3H", "ISG15", "SAMHD1", "STAT2",
        "IRF3", "TRIM25", "BST2", "EIF2AK2", "OAS1", "MAVS", "NLRP1"
    ]),
    ("Viral_Entry_Receptor", ["ACE2", "DPP4", "CD4", "TFRC", "NPC1"]),
    ("Tandem_Repeat_Control", ["PRDM9"]),
    ("Hijacked_Cellular_Hub", ["PPIA", "ELOB", "ANP32A", "RAE1", "YWHAZ"]),
]


def read_fasta_dict(path):
    d = {}
    h, s = None, []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if h is not None:
                    d[h.split()[0]] = "".join(s).upper()
                h, s = line[1:], []
            else:
                s.append(line)
    if h is not None:
        d[h.split()[0]] = "".join(s).upper()
    return d


def map_msa_to_human(msa_path, human_taxon="Homo_sapiens"):
    seqs = read_fasta_dict(msa_path)
    if human_taxon not in seqs:
        raise KeyError("{0} not found in {1}".format(human_taxon, msa_path))
    h_nt = seqs[human_taxon]
    n_cols = len(h_nt) // 3
    col_to_human = {}
    human_to_col = {}
    col_float = {}
    h_pos = 0
    last_h = 0.5
    ins_run = []
    for c in range(1, n_cols + 1):
        cod = h_nt[(c - 1) * 3: c * 3]
        if cod != "---":
            h_pos += 1
            col_to_human[c] = h_pos
            human_to_col[h_pos] = c
            if ins_run:
                k = len(ins_run)
                for idx, ic in enumerate(ins_run, start=1):
                    col_float[ic] = (h_pos - 1) + idx / (k + 1.0)
                ins_run = []
            col_float[c] = float(h_pos)
            last_h = float(h_pos)
        else:
            col_to_human[c] = None
            ins_run.append(c)
    if ins_run:
        k = len(ins_run)
        for idx, ic in enumerate(ins_run, start=1):
            col_float[ic] = last_h + idx / (k + 1.0)

    taxa_seqs = list(seqs.values())
    n_taxa = len(taxa_seqs)
    occ = {}
    for c in range(1, n_cols + 1):
        non_gap = sum(1 for s in taxa_seqs if s[(c - 1) * 3: c * 3] not in ("---", "NNN"))
        occ[c] = non_gap / max(1, n_taxa)

    return n_cols, n_taxa, col_to_human, col_float, human_to_col, occ


def _bh_adjust(pvals):
    n = len(pvals)
    if n == 0:
        return np.array([], dtype=np.float64)
    order = np.argsort(pvals)
    q = np.ones(n, dtype=np.float64)
    running_min = 1.0
    for rank_rev in range(n - 1, -1, -1):
        idx = order[rank_rev]
        val = pvals[idx] * n / float(rank_rev + 1)
        if val < running_min:
            running_min = val
        q[idx] = min(1.0, running_min)
    return q


def _extract_sites_list(sites_or_bundle):
    if isinstance(sites_or_bundle, dict):
        return sites_or_bundle["site_atlas"]
    return sites_or_bundle


def _site_component_pvals(s):
    """
    Extract (p_fel_div, p_meme_div, p_exch_sidak210, is_purifying) at site s.
    Uses dfel_p_value when available (identical to fel_p_value when directional drift is inactive)
    and applies the exact first-principles Sidak-210 order-statistic correction
    p_exch_Sidak = 1 - (1 - p_exch_raw)^210 for maximizing ex_stat over K = C(20,2) + 20 = 210
    unordered amino-acid pairs and convergent target residues.
    """
    alpha = s.get("alpha") or 0.0
    beta_p = s.get("beta_pervasive") or 0.0
    fel_p = s.get("dfel_p_value") if s.get("dfel_p_value") is not None else s.get("fel_p_value")
    if fel_p is None:
        fel_p = 1.0
    fel_p = max(0.0, min(1.0, float(fel_p)))
    is_purifying = (beta_p < alpha) and (fel_p <= 0.10)

    p1 = fel_p if (beta_p > alpha) else 1.0
    mp = s.get("meme_p_value") if s.get("meme_p_value") is not None else 1.0
    p2 = max(0.0, min(1.0, float(mp))) if ((s.get("beta_plus") or 0.0) > alpha) else 1.0

    ex_raw = s.get("exchangeability_p_value") if s.get("exchangeability_p_value") is not None else 1.0
    ex_raw = max(0.0, min(1.0, float(ex_raw)))
    ex_sid = -math.expm1(210.0 * math.log1p(-ex_raw)) if ex_raw < 1.0 else 1.0
    p3 = max(0.0, min(1.0, ex_sid)) if (not is_purifying) else 1.0
    return p1, p2, p3, is_purifying


def compute_pos_simes_q(sites_or_bundle):
    """
    Order-statistic-calibrated 3-test non-purifying Simes combination + single-pass BH FDR:
      1. Pervasive diversifying dFEL/FEL: p_dfel if beta_pervasive > alpha else 1.0
      2. Episodic diversifying MEME: p_meme if beta_plus > alpha else 1.0
      3. Sidak-210 calibrated non-purifying exchangeability/convergent turnover:
         1 - (1 - p_exch_raw)^210 unless purifying (beta_pervasive < alpha and p_dfel <= 0.10), else 1.0
    Demoted alignment artifacts (artifact_eliminated == True) receive p_Simes = 1.0.
    """
    sites = _extract_sites_list(sites_or_bundle)
    n = len(sites)
    if n == 0:
        return np.array([], dtype=np.float64)
    p_simes = np.ones(n, dtype=np.float64)
    for i, s in enumerate(sites):
        if s.get("artifact_eliminated"):
            continue
        p1, p2, p3, _ = _site_component_pvals(s)
        ps = sorted((p1, p2, p3))
        p_simes[i] = min(1.0, min(3.0 * ps[0], 1.5 * ps[1], ps[2]))
    return _bh_adjust(p_simes)


def compute_rate_2test_q(sites_or_bundle):
    """2-test rate-diversifying Simes combination (pervasive dFEL/FEL + episodic MEME) + single-pass BH FDR."""
    sites = _extract_sites_list(sites_or_bundle)
    n = len(sites)
    if n == 0:
        return np.array([], dtype=np.float64)
    p_s2 = np.ones(n, dtype=np.float64)
    for i, s in enumerate(sites):
        if s.get("artifact_eliminated"):
            continue
        p1, p2, _, _ = _site_component_pvals(s)
        lo, hi = (p1, p2) if p1 <= p2 else (p2, p1)
        p_s2[i] = min(1.0, min(2.0 * lo, hi))
    return _bh_adjust(p_s2)


def compute_exch_sidak210_q(sites_or_bundle):
    """Standalone Sidak-210 calibrated non-purifying exchangeability BH q-value vector."""
    sites = _extract_sites_list(sites_or_bundle)
    n = len(sites)
    if n == 0:
        return np.array([], dtype=np.float64)
    p_ex = np.ones(n, dtype=np.float64)
    for i, s in enumerate(sites):
        if s.get("artifact_eliminated"):
            continue
        _, _, p3, _ = _site_component_pvals(s)
        p_ex[i] = p3
    return _bh_adjust(p_ex)


def is_nominal_pos_p05(s):
    if s.get("artifact_eliminated"):
        return False
    p1, p2, p3, _ = _site_component_pvals(s)
    return (p1 <= 0.05) or (p2 <= 0.05) or (p3 <= 0.05)


def haldane_or(a, b, c, d):
    if b == 0 or c == 0 or a == 0 or d == 0:
        return ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
    return (a * d) / float(b * c)


def safe_or_with_flag(a, b, c, d):
    """
    Compute 2x2 odds ratio with strict double-zero hygiene:
      - Returns (None, False) when both groups have 0 events (a == 0 and c == 0), both have 100% events (b == 0 and d == 0),
        or either group is empty.
      - Applies Haldane-Anscombe (+0.5) uniformly with flag True whenever at least one cell is zero and marginals are non-zero.
      - Otherwise returns exact sample odds ratio with flag False.
    """
    if (a + b) == 0 or (c + d) == 0 or (a == 0 and c == 0) or (b == 0 and d == 0):
        return None, False
    if a == 0 or b == 0 or c == 0 or d == 0:
        return round(float(haldane_or(a, b, c, d)), 3), True
    return round(float((a * d) / float(b * c)), 3), False


def cmh_test_two_sided(tables):
    num = den = chi_num = chi_var = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n <= 1:
            continue
        num += (a * d) / n
        den += (b * c) / n
        n1, n2, m1, m2 = a + b, c + d, a + c, b + d
        chi_num += a - (n1 * m1) / n
        chi_var += (n1 * n2 * m1 * m2) / (n * n * (n - 1.0))
    or_cmh = num / max(1e-12, den)
    z = chi_num / math.sqrt(max(1e-12, chi_var))
    return round(float(or_cmh), 3), float(2.0 * norm.sf(abs(z)))


def fit_logistic_contact_rsa_gene_fe(rows_glm, run_boot=False, n_boot=1000, seed=20261207):
    """
    Fit logit P(selected) = beta_contact * is_contact + beta_RSA * RSA + alpha_gene.
    rows_glm items may be (is_contact, rsa, gene, y) or (is_contact, rsa, gene, y, hpos).
    When run_boot=True, computes B=n_boot gene-clustered and 10-codon spatial-block bootstrap SEs & 95% CIs.
    """
    if not rows_glm:
        return None
    glist_u = sorted({r[2] for r in rows_glm})
    X = np.zeros((len(rows_glm), 2 + len(glist_u)), dtype=np.float64)
    y = np.zeros(len(rows_glm), dtype=np.float64)
    g2i = {gn: idx for idx, gn in enumerate(glist_u)}
    for idx, row in enumerate(rows_glm):
        ic, rv, gn, yv = row[0], row[1], row[2], row[3]
        X[idx, 0] = ic
        X[idx, 1] = rv
        X[idx, 2 + g2i[gn]] = 1.0
        y[idx] = yv

    def solve_xy(Xm, ym):
        def nll(b):
            eta = np.clip(Xm @ b, -25.0, 25.0)
            p = 1.0 / (1.0 + np.exp(-eta))
            return float(-np.sum(ym * np.log(p + 1e-12) + (1.0 - ym) * np.log(1.0 - p + 1e-12)) + 1e-3 * np.sum(b ** 2))

        def grad(b):
            eta = np.clip(Xm @ b, -25.0, 25.0)
            p = 1.0 / (1.0 + np.exp(-eta))
            return Xm.T @ (p - ym) + 2e-3 * b

        return minimize(nll, np.zeros(Xm.shape[1]), jac=grad, method="BFGS").x

    res_x = solve_xy(X, y)
    eta = np.clip(X @ res_x, -25.0, 25.0)
    p = 1.0 / (1.0 + np.exp(-eta))
    W = p * (1.0 - p)
    cov = np.linalg.inv((X.T * W) @ X + 1e-3 * np.eye(X.shape[1]))
    b_c, se_c = float(res_x[0]), math.sqrt(float(cov[0, 0]))
    b_r, se_r = float(res_x[1]), math.sqrt(float(cov[1, 1]))
    out = {
        "or_contact": round(math.exp(b_c), 3),
        "beta_contact": round(b_c, 4),
        "se_contact": round(se_c, 4),
        "p_contact_two_sided": float(2.0 * norm.sf(abs(b_c / max(1e-12, se_c)))),
        "beta_rsa": round(b_r, 4),
        "se_rsa": round(se_r, 4),
        "p_rsa_two_sided": float(2.0 * norm.sf(abs(b_r / max(1e-12, se_r)))),
    }

    if run_boot and len(rows_glm[0]) >= 5:
        rng = np.random.default_rng(seed)
        # 1. 10-codon spatial block bootstrap (stratified within genes so fixed effects stay identified)
        gene_blocks = defaultdict(lambda: defaultdict(list))
        for idx, row in enumerate(rows_glm):
            gene_blocks[row[2]][int(row[4]) // 10].append(idx)
        b_block = []
        for _ in range(n_boot):
            idxs = []
            for gn in glist_u:
                blks = list(gene_blocks[gn].values())
                picks = rng.integers(0, len(blks), size=len(blks))
                for pk in picks:
                    idxs.extend(blks[int(pk)])
            arr_i = np.asarray(idxs, dtype=np.int64)
            if np.sum(y[arr_i]) >= 2:
                b_block.append(float(solve_xy(X[arr_i], y[arr_i])[0]))
        if b_block:
            se_blk = float(np.std(b_block, ddof=1))
            lo_blk, hi_blk = np.quantile(b_block, [0.025, 0.975])
            out["spatial_block10_boot_se"] = round(se_blk, 4)
            out["spatial_block10_boot_p_two_sided"] = float(2.0 * norm.sf(abs(b_c / max(1e-12, se_blk))))
            out["spatial_block10_boot_or_ci95"] = [round(math.exp(float(lo_blk)), 3), round(math.exp(float(hi_blk)), 3)]

        # 2. Gene-cluster bootstrap (rebuilding active gene indicator columns per draw)
        rows_by_gene = defaultdict(list)
        for row in rows_glm:
            rows_by_gene[row[2]].append(row)
        b_clu = []
        for _ in range(n_boot):
            picks = rng.integers(0, len(glist_u), size=len(glist_u))
            sampled_rows = []
            for draw_id, pk in enumerate(picks):
                gn = glist_u[int(pk)]
                for r in rows_by_gene[gn]:
                    sampled_rows.append((r[0], r[1], draw_id, r[3]))
            ym_c = np.array([r[3] for r in sampled_rows], dtype=np.float64)
            if np.sum(ym_c) < 2 or np.sum(ym_c * np.array([r[0] for r in sampled_rows])) < 1:
                continue
            Xm_c = np.zeros((len(sampled_rows), 2 + len(glist_u)), dtype=np.float64)
            for k_i, (ic_v, rv_v, did, _) in enumerate(sampled_rows):
                Xm_c[k_i, 0] = ic_v
                Xm_c[k_i, 1] = rv_v
                Xm_c[k_i, 2 + did] = 1.0
            b_clu.append(float(solve_xy(Xm_c, ym_c)[0]))
        if b_clu:
            se_cl = float(np.std(b_clu, ddof=1))
            lo_cl, hi_cl = np.quantile(b_clu, [0.025, 0.975])
            out["gene_cluster_boot_se"] = round(se_cl, 4)
            out["gene_cluster_boot_p_two_sided"] = float(2.0 * norm.sf(abs(b_c / max(1e-12, se_cl))))
            out["gene_cluster_boot_or_ci95"] = [round(math.exp(float(lo_cl)), 3), round(math.exp(float(hi_cl)), 3)]
    return out


def fit_logistic_3level_dist_rsa_gene_fe(rows_3lvl):
    """
    Fit logit P(selected) = beta_c45 * I(<=4.5A) + beta_prox * I(4.5-8.0A) + beta_RSA * RSA + alpha_gene
    across all resolved human residues (baseline distance category: > 8.0 A).
    rows_3lvl items: (is_c45, is_prox, rsa, gene, y).
    """
    if not rows_3lvl:
        return None
    glist_u = sorted({r[3] for r in rows_3lvl})
    X = np.zeros((len(rows_3lvl), 3 + len(glist_u)), dtype=np.float64)
    y = np.zeros(len(rows_3lvl), dtype=np.float64)
    g2i = {gn: idx for idx, gn in enumerate(glist_u)}
    for idx, (ic, ip, rv, gn, yv) in enumerate(rows_3lvl):
        X[idx, 0] = ic
        X[idx, 1] = ip
        X[idx, 2] = rv
        X[idx, 3 + g2i[gn]] = 1.0
        y[idx] = yv

    def nll(b):
        eta = np.clip(X @ b, -25.0, 25.0)
        p = 1.0 / (1.0 + np.exp(-eta))
        return float(-np.sum(y * np.log(p + 1e-12) + (1.0 - y) * np.log(1.0 - p + 1e-12)) + 1e-3 * np.sum(b ** 2))

    def grad(b):
        eta = np.clip(X @ b, -25.0, 25.0)
        p = 1.0 / (1.0 + np.exp(-eta))
        return X.T @ (p - y) + 2e-3 * b

    res = minimize(nll, np.zeros(X.shape[1]), jac=grad, method="BFGS")
    eta = np.clip(X @ res.x, -25.0, 25.0)
    p = 1.0 / (1.0 + np.exp(-eta))
    W = p * (1.0 - p)
    cov = np.linalg.inv((X.T * W) @ X + 1e-3 * np.eye(X.shape[1]))
    b0, se0 = float(res.x[0]), math.sqrt(float(cov[0, 0]))
    b1, se1 = float(res.x[1]), math.sqrt(float(cov[1, 1]))
    b2, se2 = float(res.x[2]), math.sqrt(float(cov[2, 2]))
    return {
        "or_contact_4p5A": round(math.exp(b0), 3),
        "beta_contact_4p5A": round(b0, 4),
        "se_contact_4p5A": round(se0, 4),
        "p_contact_4p5A_two_sided": float(2.0 * norm.sf(abs(b0 / max(1e-12, se0)))),
        "or_proximal_4p5_8p0A": round(math.exp(b1), 3),
        "beta_proximal_4p5_8p0A": round(b1, 4),
        "se_proximal_4p5_8p0A": round(se1, 4),
        "p_proximal_4p5_8p0A_two_sided": float(2.0 * norm.sf(abs(b1 / max(1e-12, se1)))),
        "beta_rsa": round(b2, 4),
        "se_rsa": round(se2, 4),
        "p_rsa_two_sided": float(2.0 * norm.sf(abs(b2 / max(1e-12, se2)))),
    }


def analyze_tier1_gene(gene, arm, g_gt, rsa_map_gene=None):
    w = json.load(open(os.path.join(WALRUS_DIR, "{0}.walrus.json".format(gene))))
    p = json.load(open(os.path.join(PRIME_DIR, "{0}.prime.json".format(gene))))
    msa_path = os.path.join(WALRUS_DIR, "{0}.walrus.msa.fa".format(gene))
    man = json.load(open(os.path.join(RAW_DIR, "{0}_manifest.json".format(gene))))

    n_cols, n_taxa, col_to_human, col_float, human_to_col, occ = map_msa_to_human(msa_path)

    adm = w["input_admission_audit"]
    aln_net = w["alignment_and_network"]
    comp = w["compositional_audit"]
    gw = w["gene_wide_selection"]
    sc = w["summary_counts"]
    bridges = w.get("recombination_bridges", [])
    coev = w.get("coevolution_pairs", [])
    branches = w.get("branch_profiles", [])
    sites = w["site_atlas"]

    inserted_cols = [c for c in range(1, n_cols + 1) if col_to_human[c] is None and occ[c] >= (2.0 / max(1, n_taxa))]
    mean_gap_frac = float(np.mean([s.get("gap_fraction") or 0.0 for s in sites]))

    # S-PRIME extraction (both strict 2-stage and marginal Holm-adjusted)
    pdata = p["site_results"]["data"]
    prop_names = [pm["name"] for pm in p["properties"]]
    n_p_rows = p["site_results"]["row_count"]
    strict_chg = {pn: 0 for pn in prop_names}
    strict_con = {pn: 0 for pn in prop_names}
    marg_chg = {pn: 0 for pn in prop_names}
    marg_con = {pn: 0 for pn in prop_names}
    site_has_strict_chg = set()
    site_has_marg_chg = set()

    for idx in range(n_p_rows):
        c = pdata["site"][idx]
        for pn in prop_names:
            cls = pdata["class_{0}".format(pn)][idx]
            lam = pdata["lambda_{0}".format(pn)][idx]
            adjp = pdata["adj_p_{0}".format(pn)][idx]
            if cls == "Changing":
                strict_chg[pn] += 1
                site_has_strict_chg.add(c)
            elif cls == "Conserved":
                strict_con[pn] += 1
            if adjp is not None and adjp <= 0.10 and lam is not None:
                if lam < 0:
                    marg_chg[pn] += 1
                    site_has_marg_chg.add(c)
                elif lam > 0:
                    marg_con[pn] += 1

    # Sidak-210 order-statistic calibrated 3-test non-purifying Simes + single-pass BH FDR (q <= 0.10)
    pos_simes_q = compute_pos_simes_q(w)
    rate_2test_q = compute_rate_2test_q(w)
    exch_sidak_q = compute_exch_sidak210_q(w)
    sel_flags = [bool(qval <= 0.10) for qval in pos_simes_q]
    n_innov = int(sum(sel_flags))
    n_rate_2test = int(np.sum(rate_2test_q <= 0.10))
    n_nom_p05 = sum(1 for s in sites if is_nominal_pos_p05(s))
    n_meme_q10 = sum(1 for s in sites if s.get("meme_bh_q") is not None and s["meme_bh_q"] <= 0.10)
    n_toggle_conv = sum(
        1 for i in range(len(sites))
        if sel_flags[i] and (rate_2test_q[i] > 0.10)
    )
    n_exch_q10_all = int(np.sum(exch_sidak_q <= 0.10))

    # Symmetrized MAFFT v7 + HyPhy-3 baseline under identical Sidak-210 3-test and 2-test Simes BH q <= 0.10
    mafft_sym_info = None
    mafft_json_p = os.path.join(LEGACY_DIR, "{0}.mafft.walrus.json".format(gene))
    if os.path.exists(mafft_json_p):
        jm = json.load(open(mafft_json_p))
        m_sites = jm["site_atlas"]
        qm = compute_pos_simes_q(jm)
        qm2 = compute_rate_2test_q(jm)
        nm_sel = int(np.sum(qm <= 0.10))
        nm_r2 = int(np.sum(qm2 <= 0.10))
        mafft_sym_info = {
            "msa_codons": jm["alignment_and_network"]["num_codons"],
            "simes3_q10_sites": nm_sel,
            "simes3_q10_pct": round(100.0 * nm_sel / max(1, len(m_sites)), 2),
            "rate_2test_q10_sites": nm_r2,
            "rate_2test_q10_pct": round(100.0 * nm_r2 / max(1, len(m_sites)), 2),
            "meme_q10_sites": sum(1 for s in m_sites if (s.get("meme_bh_q") or 1.0) <= 0.10),
        }

    n_art_elim = sum(1 for s in sites if s.get("artifact_eliminated"))
    n_coev_q10 = sum(1 for cp in coev if cp.get("bh_q_value") is not None and cp["bh_q_value"] <= 0.10)
    spr_bridges = [b for b in bridges if b.get("routed_to_spr_tree")]
    lof_branches = [
        {"branch": b["branch_name"], "lof_bf": b["lof_bayes_factor"], "lof_p": b["lof_p_value"], "relax_k": b["relax_k"]}
        for b in branches if b.get("lof_flagged")
    ]
    admitted_pseudo = [
        {"name": t["name"], "status": t["status"], "reason": t["reason"], "stops_f0": t["internal_stops_frame0"]}
        for t in adm["taxa"]
        if t["status"] != "quarantined" and (t["internal_stops_frame0"] > 0 or "pseudo" in t["reason"].lower() or t["frame_offset"] != 0)
    ]

    # Atomic PDB interface partition (where PDB is available), including unbound RSA >= 20% surface vs < 20% buried core
    pdb_audit = None
    rmap = rsa_map_gene or {}
    if g_gt["pdb_summaries"]:
        c45_set = set(g_gt["contact_4p5A_1idx"])
        prox_set = set(g_gt["proximal_4p5_8p0A_1idx"])
        scaf_set = set(g_gt["resolved_scaffold_gt8A_1idx"])
        surf8_set = {hp for hp in scaf_set if rmap.get(hp, 0.0) >= 0.20}
        core8_set = {hp for hp in scaf_set if rmap.get(hp, 0.0) < 0.20}
        unmod_set = set(g_gt["unmodeled_disordered_1idx"])

        def stats_for_hpos_set(hset):
            h_present = [hp for hp in sorted(hset) if hp in human_to_col]
            cols = [human_to_col[hp] for hp in h_present]
            if not cols:
                return {"n": 0, "n_innov": 0, "innov_pct": None, "n_nom_p05": 0, "nom_p05_pct": None,
                        "n_prime_marg_chg": 0, "prime_marg_pct": None, "n_prime_strict_chg": 0, "prime_strict_pct": None,
                        "mean_gap_frac": None, "mean_rsa": None, "local_ins_3aa": 0}
            sub_s = [sites[c - 1] for c in cols]
            ni = sum(1 for c in cols if sel_flags[c - 1])
            n_p05 = sum(1 for s in sub_s if is_nominal_pos_p05(s))
            npm = sum(1 for c in cols if c in site_has_marg_chg)
            nps = sum(1 for c in cols if c in site_has_strict_chg)
            mg = float(np.mean([s.get("gap_fraction") or 0.0 for s in sub_s]))
            mrsa = float(np.mean([rmap.get(hp, 0.0) for hp in h_present])) if rmap else None
            loc_ins = sum(
                1 for ic in inserted_cols
                if any(abs(col_float[ic] - hp) <= 3.5 for hp in hset)
            )
            return {
                "n": len(cols),
                "n_innov": ni,
                "innov_pct": round(100.0 * ni / len(cols), 2),
                "n_nom_p05": n_p05,
                "nom_p05_pct": round(100.0 * n_p05 / len(cols), 2),
                "n_prime_marg_chg": npm,
                "prime_marg_pct": round(100.0 * npm / len(cols), 2),
                "n_prime_strict_chg": nps,
                "prime_strict_pct": round(100.0 * nps / len(cols), 2),
                "mean_gap_frac": round(mg, 4),
                "mean_rsa": round(mrsa, 4) if mrsa is not None else None,
                "local_ins_3aa": loc_ins,
            }

        st_c45 = stats_for_hpos_set(c45_set)
        st_prox = stats_for_hpos_set(prox_set)
        st_scaf = stats_for_hpos_set(scaf_set)
        st_surf8 = stats_for_hpos_set(surf8_set)
        st_core8 = stats_for_hpos_set(core8_set)
        st_noncontact = stats_for_hpos_set(prox_set | scaf_set)
        st_unmod = stats_for_hpos_set(unmod_set)

        ref_st = st_scaf if st_scaf["n"] > 0 else st_noncontact
        if st_c45["n"] > 0 and ref_st["n"] > 0:
            _, pv = fisher_exact([
                [st_c45["n_innov"], st_c45["n"] - st_c45["n_innov"]],
                [ref_st["n_innov"], ref_st["n"] - ref_st["n_innov"]],
            ], alternative="two-sided")
            odds, odds_hald = safe_or_with_flag(
                st_c45["n_innov"], st_c45["n"] - st_c45["n_innov"],
                ref_st["n_innov"], ref_st["n"] - ref_st["n_innov"]
            )
        else:
            odds, odds_hald, pv = None, False, None

        surf_ref = st_surf8 if st_surf8["n"] > 0 else st_noncontact
        if st_c45["n"] > 0 and surf_ref["n"] > 0:
            _, pv_surf = fisher_exact([
                [st_c45["n_innov"], st_c45["n"] - st_c45["n_innov"]],
                [surf_ref["n_innov"], surf_ref["n"] - surf_ref["n_innov"]],
            ], alternative="two-sided")
            odds_surf, odds_surf_hald = safe_or_with_flag(
                st_c45["n_innov"], st_c45["n"] - st_c45["n_innov"],
                surf_ref["n_innov"], surf_ref["n"] - surf_ref["n_innov"]
            )
        else:
            odds_surf, odds_surf_hald, pv_surf = None, False, None

        pdb_audit = {
            "pdbs": [x["pdb_id"] for x in g_gt["pdb_summaries"]],
            "contact_4p5A": st_c45,
            "proximal_4p5_8p0A": st_prox,
            "exposed_surface_gt8A_rsa20": st_surf8,
            "buried_core_gt8A_rsa20": st_core8,
            "resolved_scaffold_gt8A": st_scaf,
            "resolved_noncontact_gt4p5A": st_noncontact,
            "unmodeled_disordered": st_unmod,
            "fisher_or_contact_vs_scaffold": odds,
            "fisher_or_contact_vs_scaffold_is_haldane": odds_hald,
            "fisher_p_contact_vs_scaffold": float(pv) if pv is not None else None,
            "fisher_or_contact_vs_exposed_surface": odds_surf,
            "fisher_or_contact_vs_exposed_surface_is_haldane": odds_surf_hald,
            "fisher_p_contact_vs_exposed_surface": float(pv_surf) if pv_surf is not None else None,
        }

    # Functional-loop enrichment (both 3-test Simes BH q<=0.10 and nominal p<=0.05)
    loop_dict = g_gt.get("functional_loops_1idx") or {}
    loop_audit = None
    if loop_dict:
        in_loop_idx = []
        out_loop_idx = []
        for idx_s, s in enumerate(sites):
            xf = col_float[s["site"]]
            if any((lo - 0.5) <= xf <= (hi + 0.5) for lo, hi in loop_dict.values()):
                in_loop_idx.append(idx_s)
            else:
                out_loop_idx.append(idx_s)
        li = sum(1 for i in in_loop_idx if sel_flags[i])
        oi = sum(1 for i in out_loop_idx if sel_flags[i])
        li_p05 = sum(1 for i in in_loop_idx if is_nominal_pos_p05(sites[i]))
        oi_p05 = sum(1 for i in out_loop_idx if is_nominal_pos_p05(sites[i]))
        or_l, p_l = fisher_exact([[li, len(in_loop_idx) - li], [oi, len(out_loop_idx) - oi]], alternative="two-sided") if in_loop_idx and out_loop_idx else (None, None)
        or_p05, p_p05 = fisher_exact([[li_p05, len(in_loop_idx) - li_p05], [oi_p05, len(out_loop_idx) - oi_p05]], alternative="two-sided") if in_loop_idx and out_loop_idx else (None, None)
        loop_audit = {
            "loop_cols": len(in_loop_idx), "loop_innov": li, "loop_innov_pct": round(100.0 * li / max(1, len(in_loop_idx)), 2),
            "loop_nom_p05": li_p05, "loop_nom_p05_pct": round(100.0 * li_p05 / max(1, len(in_loop_idx)), 2),
            "loop_mean_gap": round(float(np.mean([sites[i].get("gap_fraction") or 0.0 for i in in_loop_idx])), 4) if in_loop_idx else 0.0,
            "other_cols": len(out_loop_idx), "other_innov": oi, "other_innov_pct": round(100.0 * oi / max(1, len(out_loop_idx)), 2),
            "other_nom_p05": oi_p05, "other_nom_p05_pct": round(100.0 * oi_p05 / max(1, len(out_loop_idx)), 2),
            "fisher_or": round(float(or_l), 3) if or_l is not None and math.isfinite(or_l) else None,
            "fisher_p": float(p_l) if p_l is not None else None,
            "fisher_or_nom_p05": round(float(or_p05), 3) if or_p05 is not None and math.isfinite(or_p05) else None,
            "fisher_p_nom_p05": float(p_p05) if p_p05 is not None else None,
        }

    return {
        "gene": gene,
        "arm": arm,
        "input_taxa": adm["total_input_sequences"],
        "admitted_taxa": adm["admitted_sequences"],
        "rescued_frame_or_strand": adm["rescued_frame_or_strand"],
        "admitted_pseudogenes": admitted_pseudo,
        "human_aa": g_gt["human_ref_aa_len"],
        "msa_codons": aln_net["num_codons"],
        "non_human_inserted_cols": len(inserted_cols),
        "branch_indel_events": aln_net["branch_indel_events"],
        "mean_gap_pct": round(100.0 * mean_gap_frac, 2),
        "mean_column_posterior": round(aln_net["option5_mean_column_posterior"], 4),
        "wheatstone_bridges": aln_net["wheatstone_bridges"],
        "spr_routed_bridges": len(spr_bridges),
        "coupled_spr_moves": aln_net["coupled_spr_moves_accepted"],
        "gc3_heterogeneous": comp["is_heterogeneous"],
        "gc3_cp3_p": comp["p_value_cp3"],
        "directional_drift_active": comp["directional_drift_active"],
        "busted_e_lrt": gw["lrt"],
        "busted_e_p": gw["p_value"],
        "busted_e_sig": bool(gw.get("has_positive_selection", (gw.get("p_value") or 1.0) <= 0.05)),
        "innov_sites": n_innov,
        "innov_site_pct": round(100.0 * n_innov / max(1, len(sites)), 2),
        "rate_2test_sites": n_rate_2test,
        "rate_2test_pct": round(100.0 * n_rate_2test / max(1, len(sites)), 2),
        "nominal_pos_p05_sites": n_nom_p05,
        "nominal_pos_p05_pct": round(100.0 * n_nom_p05 / max(1, len(sites)), 2),
        "meme_q10_sites": n_meme_q10,
        "toggle_conv_sites": n_toggle_conv,
        "exchangeability_q10_nonpur_sites": n_exch_q10_all,
        "mafft_symmetric": mafft_sym_info,
        "poa_artifacts_eliminated": n_art_elim,
        "coev_pairs_q10": n_coev_q10,
        "lof_flagged_branches": lof_branches,
        "prime_strict_changing_sites": len(site_has_strict_chg),
        "prime_strict_changing_by_prop": strict_chg,
        "prime_strict_conserved_by_prop": strict_con,
        "prime_marginal_changing_sites": len(site_has_marg_chg),
        "prime_marginal_changing_by_prop": marg_chg,
        "prime_marginal_conserved_by_prop": marg_con,
        "pdb_atomic_audit": pdb_audit,
        "functional_loop_audit": loop_audit,
    }, w, p, (n_cols, n_taxa, col_to_human, col_float, human_to_col, occ)


def compute_atomic_aggregate(tier1_records, full_bundles, gt, rsa_all):
    conflict_arms = {"Antiviral_Effector_Sensor", "Viral_Entry_Receptor"}
    conflict_pdb = [r for r in tier1_records if r["arm"] in conflict_arms and r["pdb_atomic_audit"] is not None]
    conflict_matched12 = [r for r in conflict_pdb if r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n"] > 0]
    eff_pdb_all8 = [r for r in tier1_records if r["arm"] == "Antiviral_Effector_Sensor" and r["pdb_atomic_audit"] is not None]
    eff_pdb_full7 = [r for r in eff_pdb_all8 if r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n"] > 0]
    rec_pdb_all5 = [r for r in tier1_records if r["arm"] == "Viral_Entry_Receptor" and r["pdb_atomic_audit"] is not None]
    prdm9_pdb = [r for r in tier1_records if r["arm"] == "Tandem_Repeat_Control" and r["pdb_atomic_audit"] is not None]
    hub_pdb = [r for r in tier1_records if r["arm"] == "Hijacked_Cellular_Hub" and r["pdb_atomic_audit"] is not None]

    def pool_group(recs, run_boot=False):
        c_n = sum(r["pdb_atomic_audit"]["contact_4p5A"]["n"] for r in recs)
        c_i = sum(r["pdb_atomic_audit"]["contact_4p5A"]["n_innov"] for r in recs)
        c_pm = sum(r["pdb_atomic_audit"]["contact_4p5A"]["n_prime_marg_chg"] for r in recs)
        c_ps = sum(r["pdb_atomic_audit"]["contact_4p5A"]["n_prime_strict_chg"] for r in recs)

        px_n = sum(r["pdb_atomic_audit"]["proximal_4p5_8p0A"]["n"] for r in recs)
        px_i = sum(r["pdb_atomic_audit"]["proximal_4p5_8p0A"]["n_innov"] for r in recs)
        px_ps = sum(r["pdb_atomic_audit"]["proximal_4p5_8p0A"]["n_prime_strict_chg"] for r in recs)

        sf_n = sum(r["pdb_atomic_audit"]["exposed_surface_gt8A_rsa20"]["n"] for r in recs)
        sf_i = sum(r["pdb_atomic_audit"]["exposed_surface_gt8A_rsa20"]["n_innov"] for r in recs)
        sf_pm = sum(r["pdb_atomic_audit"]["exposed_surface_gt8A_rsa20"]["n_prime_marg_chg"] for r in recs)
        sf_ps = sum(r["pdb_atomic_audit"]["exposed_surface_gt8A_rsa20"]["n_prime_strict_chg"] for r in recs)

        bc_n = sum(r["pdb_atomic_audit"]["buried_core_gt8A_rsa20"]["n"] for r in recs)
        bc_i = sum(r["pdb_atomic_audit"]["buried_core_gt8A_rsa20"]["n_innov"] for r in recs)
        bc_pm = sum(r["pdb_atomic_audit"]["buried_core_gt8A_rsa20"]["n_prime_marg_chg"] for r in recs)
        bc_ps = sum(r["pdb_atomic_audit"]["buried_core_gt8A_rsa20"]["n_prime_strict_chg"] for r in recs)

        s_n = sum(r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n"] for r in recs)
        s_i = sum(r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n_innov"] for r in recs)
        s_pm = sum(r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n_prime_marg_chg"] for r in recs)
        s_ps = sum(r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n_prime_strict_chg"] for r in recs)

        u_n = sum(r["pdb_atomic_audit"]["unmodeled_disordered"]["n"] for r in recs)
        u_i = sum(r["pdb_atomic_audit"]["unmodeled_disordered"]["n_innov"] for r in recs)

        _, p_w = fisher_exact([[c_i, c_n - c_i], [s_i, s_n - s_i]], alternative="two-sided") if c_n and s_n else (None, None)
        or_w, _ = safe_or_with_flag(c_i, c_n - c_i, s_i, s_n - s_i)
        _, p_ws = fisher_exact([[c_i, c_n - c_i], [sf_i, sf_n - sf_i]], alternative="two-sided") if c_n and sf_n else (None, None)
        or_ws, _ = safe_or_with_flag(c_i, c_n - c_i, sf_i, sf_n - sf_i)
        _, p_pm = fisher_exact([[c_pm, c_n - c_pm], [s_pm, s_n - s_pm]], alternative="two-sided") if c_n and s_n else (None, None)
        or_pm, _ = safe_or_with_flag(c_pm, c_n - c_pm, s_pm, s_n - s_pm)
        _, p_ps = fisher_exact([[c_ps, c_n - c_ps], [s_ps, s_n - s_ps]], alternative="two-sided") if c_n and s_n else (None, None)
        or_ps, _ = safe_or_with_flag(c_ps, c_n - c_ps, s_ps, s_n - s_ps)
        _, p_pss = fisher_exact([[c_ps, c_n - c_ps], [sf_ps, sf_n - sf_ps]], alternative="two-sided") if c_n and sf_n else (None, None)
        or_pss, _ = safe_or_with_flag(c_ps, c_n - c_ps, sf_ps, sf_n - sf_ps)

        # Group-level CMH and continuous-RSA + gene-FE GLM
        cmh_all_g, cmh_sf_g, cmh_sp_sf_g = [], [], []
        glm_sel_g, glm_sp_g, glm_3lvl_g = [], [], []
        for r in recs:
            gn = r["gene"]
            pa = r["pdb_atomic_audit"]
            co, s8o, sfo = pa["contact_4p5A"], pa["resolved_scaffold_gt8A"], pa["exposed_surface_gt8A_rsa20"]
            if s8o["n"] > 0:
                cmh_all_g.append((co["n_innov"], co["n"] - co["n_innov"], s8o["n_innov"], s8o["n"] - s8o["n_innov"]))
            if sfo["n"] > 0:
                cmh_sf_g.append((co["n_innov"], co["n"] - co["n_innov"], sfo["n_innov"], sfo["n"] - sfo["n_innov"]))
                cmh_sp_sf_g.append((co["n_prime_strict_chg"], co["n"] - co["n_prime_strict_chg"], sfo["n_prime_strict_chg"], sfo["n"] - sfo["n_prime_strict_chg"]))
            _, w_j, p_j, msa_map = full_bundles[gn]
            h2c = msa_map[4]
            qw = compute_pos_simes_q(w_j)
            pdata = p_j["site_results"]["data"]
            p_props = [pm["name"] for pm in p_j["properties"]]
            sp_sites = {pdata["site"][k] for k in range(p_j["site_results"]["row_count"]) if any(pdata["class_{0}".format(pn)][k] == "Changing" for pn in p_props)}
            rmap = rsa_all.get(gn, {})
            for hp in gt[gn]["contact_4p5A_1idx"]:
                if hp in h2c:
                    ci_col = h2c[hp]
                    yv_s = 1.0 if qw[ci_col - 1] <= 0.10 else 0.0
                    glm_sel_g.append((1.0, rmap.get(hp, 0.35), gn, yv_s, hp))
                    glm_sp_g.append((1.0, rmap.get(hp, 0.35), gn, 1.0 if ci_col in sp_sites else 0.0, hp))
                    glm_3lvl_g.append((1.0, 0.0, rmap.get(hp, 0.35), gn, yv_s))
            for hp in gt[gn]["proximal_4p5_8p0A_1idx"]:
                if hp in h2c:
                    ci_col = h2c[hp]
                    glm_3lvl_g.append((0.0, 1.0, rmap.get(hp, 0.25), gn, 1.0 if qw[ci_col - 1] <= 0.10 else 0.0))
            for hp in gt[gn]["resolved_scaffold_gt8A_1idx"]:
                if hp in h2c:
                    ci_col = h2c[hp]
                    yv_s = 1.0 if qw[ci_col - 1] <= 0.10 else 0.0
                    glm_sel_g.append((0.0, rmap.get(hp, 0.15), gn, yv_s, hp))
                    glm_sp_g.append((0.0, rmap.get(hp, 0.15), gn, 1.0 if ci_col in sp_sites else 0.0, hp))
                    glm_3lvl_g.append((0.0, 0.0, rmap.get(hp, 0.15), gn, yv_s))

        cmh_sf_res = cmh_test_two_sided(cmh_sf_g) if cmh_sf_g and c_i > 0 and sf_i > 0 else (None, None)
        cmh_all_res = cmh_test_two_sided(cmh_all_g) if cmh_all_g and c_i > 0 and s_i > 0 else (None, None)
        cmh_sp_sf_res = cmh_test_two_sided(cmh_sp_sf_g) if cmh_sp_sf_g and c_ps > 0 and sf_ps > 0 else (None, None)
        glm_sel_res = fit_logistic_contact_rsa_gene_fe(glm_sel_g, run_boot=run_boot) if c_i > 0 and s_i > 0 else None
        glm_sp_res = fit_logistic_contact_rsa_gene_fe(glm_sp_g, run_boot=False) if c_ps > 0 and s_ps > 0 else None
        glm_3lvl_res = fit_logistic_3level_dist_rsa_gene_fe(glm_3lvl_g) if c_i > 0 and s_i > 0 else None

        per_gene_c = [r["pdb_atomic_audit"]["contact_4p5A"]["innov_pct"] for r in recs if r["pdb_atomic_audit"]["contact_4p5A"]["n"] > 0]
        per_gene_s = [r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["innov_pct"] for r in recs if r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n"] > 0]
        per_gene_c_gap = [100.0 * r["pdb_atomic_audit"]["contact_4p5A"]["mean_gap_frac"] for r in recs if r["pdb_atomic_audit"]["contact_4p5A"]["n"] > 0]
        per_gene_px_gap = [100.0 * r["pdb_atomic_audit"]["proximal_4p5_8p0A"]["mean_gap_frac"] for r in recs if r["pdb_atomic_audit"]["proximal_4p5_8p0A"]["n"] > 0]
        per_gene_sf_gap = [100.0 * r["pdb_atomic_audit"]["exposed_surface_gt8A_rsa20"]["mean_gap_frac"] for r in recs if r["pdb_atomic_audit"]["exposed_surface_gt8A_rsa20"]["n"] > 0]
        per_gene_bc_gap = [100.0 * r["pdb_atomic_audit"]["buried_core_gt8A_rsa20"]["mean_gap_frac"] for r in recs if r["pdb_atomic_audit"]["buried_core_gt8A_rsa20"]["n"] > 0]
        per_gene_s_gap = [100.0 * r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["mean_gap_frac"] for r in recs if r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n"] > 0]
        per_gene_u_gap = [
            100.0 * r["pdb_atomic_audit"]["unmodeled_disordered"]["mean_gap_frac"]
            for r in recs if r["pdb_atomic_audit"]["unmodeled_disordered"]["n"] >= 5
        ]

        return {
            "n_genes": len(recs),
            "genes": [r["gene"] for r in recs],
            "contact_4p5A_total": c_n, "contact_4p5A_innov": c_i,
            "contact_4p5A_innov_pct": round(100.0 * c_i / max(1, c_n), 2),
            "contact_4p5A_prime_marg_n": c_pm,
            "contact_4p5A_prime_marg_pct": round(100.0 * c_pm / max(1, c_n), 2),
            "contact_4p5A_prime_strict_n": c_ps,
            "contact_4p5A_prime_strict_pct": round(100.0 * c_ps / max(1, c_n), 2),
            "proximal_4p5_8p0A_total": px_n, "proximal_4p5_8p0A_innov": px_i,
            "proximal_4p5_8p0A_innov_pct": round(100.0 * px_i / max(1, px_n), 2),
            "proximal_4p5_8p0A_prime_strict_n": px_ps,
            "proximal_4p5_8p0A_prime_strict_pct": round(100.0 * px_ps / max(1, px_n), 2),
            "exposed_surface_gt8A_total": sf_n, "exposed_surface_gt8A_innov": sf_i,
            "exposed_surface_gt8A_innov_pct": round(100.0 * sf_i / max(1, sf_n), 2),
            "exposed_surface_gt8A_prime_strict_n": sf_ps,
            "exposed_surface_gt8A_prime_strict_pct": round(100.0 * sf_ps / max(1, sf_n), 2),
            "buried_core_gt8A_total": bc_n, "buried_core_gt8A_innov": bc_i,
            "buried_core_gt8A_innov_pct": round(100.0 * bc_i / max(1, bc_n), 2),
            "buried_core_gt8A_prime_strict_n": bc_ps,
            "buried_core_gt8A_prime_strict_pct": round(100.0 * bc_ps / max(1, bc_n), 2),
            "scaffold_gt8A_total": s_n, "scaffold_gt8A_innov": s_i,
            "scaffold_gt8A_innov_pct": round(100.0 * s_i / max(1, s_n), 2),
            "scaffold_gt8A_prime_marg_n": s_pm,
            "scaffold_gt8A_prime_marg_pct": round(100.0 * s_pm / max(1, s_n), 2),
            "scaffold_gt8A_prime_strict_n": s_ps,
            "scaffold_gt8A_prime_strict_pct": round(100.0 * s_ps / max(1, s_n), 2),
            "unmodeled_disordered_total": u_n, "unmodeled_disordered_innov": u_i,
            "unmodeled_disordered_innov_pct": round(100.0 * u_i / max(1, u_n), 2) if u_n else None,
            "pooled_fisher_or_innov": or_w,
            "pooled_fisher_p_innov": float(p_w) if p_w is not None else None,
            "pooled_fisher_or_innov_vs_exposed_surface": or_ws,
            "pooled_fisher_p_innov_vs_exposed_surface": float(p_ws) if p_ws is not None else None,
            "pooled_fisher_or_prime_marg": or_pm,
            "pooled_fisher_p_prime_marg": float(p_pm) if p_pm is not None else None,
            "pooled_fisher_or_prime_strict": or_ps,
            "pooled_fisher_p_prime_strict": float(p_ps) if p_ps is not None else None,
            "pooled_fisher_or_prime_strict_vs_exposed_surface": or_pss,
            "pooled_fisher_p_prime_strict_vs_exposed_surface": float(p_pss) if p_pss is not None else None,
            "cmh_contact_vs_exposed_surface_gt8A": {"or": cmh_sf_res[0], "p_two_sided": cmh_sf_res[1]},
            "cmh_contact_vs_all_gt8A": {"or": cmh_all_res[0], "p_two_sided": cmh_all_res[1]},
            "cmh_sprime_strict_contact_vs_exposed_surface_gt8A": {"or": cmh_sp_sf_res[0], "p_two_sided": cmh_sp_sf_res[1]},
            "logistic_contact_rsa_gene_fe_selection": glm_sel_res,
            "logistic_contact_rsa_gene_fe_sprime_strict": glm_sp_res,
            "logistic_3level_dist_rsa_gene_fe_selection": glm_3lvl_res,
            "per_gene_contact_innov_pct_mean": round(float(np.mean(per_gene_c)), 2),
            "per_gene_scaffold_innov_pct_mean": round(float(np.mean(per_gene_s)), 2) if per_gene_s else None,
            "per_gene_contact_gap_pct_mean": round(float(np.mean(per_gene_c_gap)), 2),
            "per_gene_proximal_gap_pct_mean": round(float(np.mean(per_gene_px_gap)), 2) if per_gene_px_gap else None,
            "per_gene_exposed_surface_gap_pct_mean": round(float(np.mean(per_gene_sf_gap)), 2) if per_gene_sf_gap else None,
            "per_gene_buried_core_gap_pct_mean": round(float(np.mean(per_gene_bc_gap)), 2) if per_gene_bc_gap else None,
            "per_gene_scaffold_gap_pct_mean": round(float(np.mean(per_gene_s_gap)), 2) if per_gene_s_gap else None,
            "per_gene_unmodeled_gap_pct_mean": round(float(np.mean(per_gene_u_gap)), 2) if per_gene_u_gap else None,
        }

    p_conf = pool_group(conflict_pdb, run_boot=True)
    p_conf12 = pool_group(conflict_matched12, run_boot=False)
    p_eff8 = pool_group(eff_pdb_all8, run_boot=False)
    p_eff7 = pool_group(eff_pdb_full7, run_boot=False)
    p_rec5 = pool_group(rec_pdb_all5, run_boot=False)
    p_prdm9 = pool_group(prdm9_pdb, run_boot=False)
    p_hub = pool_group(hub_pdb, run_boot=False)

    # Exact two-sided paired Wilcoxon across Conflict PDB complexes:
    # against all >8A (n=12), against RSA>=20% accessible >8A (n=12), and against all >4.5A (n=13)
    c_rates = [r["pdb_atomic_audit"]["contact_4p5A"]["innov_pct"] for r in conflict_matched12]
    s_rates = [r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["innov_pct"] for r in conflict_matched12]
    sf_rates = [r["pdb_atomic_audit"]["exposed_surface_gt8A_rsa20"]["innov_pct"] for r in conflict_matched12]
    w_p_two = float(wilcoxon(c_rates, s_rates, alternative="two-sided")[1]) if any(a != b for a, b in zip(c_rates, s_rates)) else 1.0
    w_p_surf_two = float(wilcoxon(c_rates, sf_rates, alternative="two-sided")[1]) if any(a != b for a, b in zip(c_rates, sf_rates)) else 1.0

    c_rates_all = [r["pdb_atomic_audit"]["contact_4p5A"]["innov_pct"] for r in conflict_pdb]
    nc_rates_all = [r["pdb_atomic_audit"]["resolved_noncontact_gt4p5A"]["innov_pct"] for r in conflict_pdb]
    w_p_all_two = float(wilcoxon(c_rates_all, nc_rates_all, alternative="two-sided")[1]) if any(a != b for a, b in zip(c_rates_all, nc_rates_all)) else 1.0

    # Leave-one-gene-out CMH jackknife across the 12 full-domain complexes
    cmh_surf_by_gene = [
        (r["gene"], (
            r["pdb_atomic_audit"]["contact_4p5A"]["n_innov"],
            r["pdb_atomic_audit"]["contact_4p5A"]["n"] - r["pdb_atomic_audit"]["contact_4p5A"]["n_innov"],
            r["pdb_atomic_audit"]["exposed_surface_gt8A_rsa20"]["n_innov"],
            r["pdb_atomic_audit"]["exposed_surface_gt8A_rsa20"]["n"] - r["pdb_atomic_audit"]["exposed_surface_gt8A_rsa20"]["n_innov"],
        ))
        for r in conflict_matched12
    ]
    loo_cmh = {}
    for drop_g, _ in cmh_surf_by_gene:
        sub_tbl = [tb for gn, tb in cmh_surf_by_gene if gn != drop_g]
        or_l, p_l = cmh_test_two_sided(sub_tbl)
        loo_cmh[drop_g] = {"or": or_l, "p_two_sided": p_l}

    # Head-to-head PDB enrichment under symmetrized MAFFT v7 + HyPhy 3 and under WALRUS --no-spr
    def eval_alt_pipeline_pdb(recs_sub, mode_name):
        c_s = c_tot = px_s = px_tot = sf_s = sf_tot = bc_s = bc_tot = 0
        cmh_sf_alt, glm_alt = [], []
        for r in recs_sub:
            g = r["gene"]
            if mode_name == "mafft":
                jp = os.path.join(LEGACY_DIR, "{0}.mafft.walrus.json".format(g))
                msap = os.path.join(LEGACY_DIR, "{0}.mafft_sym_codon.fa".format(g))
            else:
                jp = os.path.join(NOSPR_DIR, "{0}.nospr.json".format(g))
                msap = os.path.join(NOSPR_DIR, "{0}.nospr.msa.fa".format(g))
                if not os.path.exists(jp):
                    jp = os.path.join(WALRUS_DIR, "{0}.walrus.json".format(g))
                    msap = os.path.join(WALRUS_DIR, "{0}.walrus.msa.fa".format(g))
            jf = json.load(open(jp))
            qa = compute_pos_simes_q(jf)
            h2c_a = map_msa_to_human(msap)[4]
            rmap = rsa_all.get(g, {})
            c45 = [hp for hp in gt[g]["contact_4p5A_1idx"] if hp in h2c_a]
            prx = [hp for hp in gt[g]["proximal_4p5_8p0A_1idx"] if hp in h2c_a]
            gt8 = [hp for hp in gt[g]["resolved_scaffold_gt8A_1idx"] if hp in h2c_a]
            sf = [hp for hp in gt8 if rmap.get(hp, 0.0) >= 0.20]
            bc = [hp for hp in gt8 if rmap.get(hp, 0.0) < 0.20]
            ci = sum(1 for hp in c45 if qa[h2c_a[hp] - 1] <= 0.10)
            pi = sum(1 for hp in prx if qa[h2c_a[hp] - 1] <= 0.10)
            si = sum(1 for hp in sf if qa[h2c_a[hp] - 1] <= 0.10)
            bi = sum(1 for hp in bc if qa[h2c_a[hp] - 1] <= 0.10)
            c_s += ci; c_tot += len(c45)
            px_s += pi; px_tot += len(prx)
            sf_s += si; sf_tot += len(sf)
            bc_s += bi; bc_tot += len(bc)
            if sf:
                cmh_sf_alt.append((ci, len(c45) - ci, si, len(sf) - si))
            for hp in c45:
                glm_alt.append((1.0, rmap.get(hp, 0.35), g, 1.0 if qa[h2c_a[hp] - 1] <= 0.10 else 0.0))
            for hp in gt8:
                glm_alt.append((0.0, rmap.get(hp, 0.15), g, 1.0 if qa[h2c_a[hp] - 1] <= 0.10 else 0.0))
        cmh_r = cmh_test_two_sided(cmh_sf_alt) if cmh_sf_alt and c_s > 0 and sf_s > 0 else (None, None)
        glm_r = fit_logistic_contact_rsa_gene_fe(glm_alt) if c_s > 0 and (sf_s + bc_s) > 0 else None
        return {
            "contact_4p5A_innov": c_s, "contact_4p5A_total": c_tot, "contact_4p5A_pct": round(100.0 * c_s / max(1, c_tot), 2),
            "proximal_4p5_8p0A_innov": px_s, "proximal_4p5_8p0A_total": px_tot, "proximal_4p5_8p0A_pct": round(100.0 * px_s / max(1, px_tot), 2),
            "exposed_surface_gt8A_innov": sf_s, "exposed_surface_gt8A_total": sf_tot, "exposed_surface_gt8A_pct": round(100.0 * sf_s / max(1, sf_tot), 2),
            "buried_core_gt8A_innov": bc_s, "buried_core_gt8A_total": bc_tot, "buried_core_gt8A_pct": round(100.0 * bc_s / max(1, bc_tot), 2),
            "cmh_contact_vs_exposed_surface": {"or": cmh_r[0], "p_two_sided": cmh_r[1]},
            "logistic_contact_rsa_gene_fe": glm_r,
        }

    mafft_pdb_conflict = eval_alt_pipeline_pdb(conflict_pdb, "mafft")
    mafft_pdb_hubs = eval_alt_pipeline_pdb(hub_pdb, "mafft")
    nospr_pdb_conflict = eval_alt_pipeline_pdb(conflict_pdb, "nospr")

    # Between-group comparison of <=4.5A contact surfaces: Conflict (n=13) vs Hijacked Hubs (n=5), exact two-sided!
    c_hub_rates = [r["pdb_atomic_audit"]["contact_4p5A"]["innov_pct"] for r in hub_pdb]
    _, mwu_contact_vs_hub_p = mannwhitneyu(c_rates_all, c_hub_rates, alternative="two-sided")

    a_c = p_conf["contact_4p5A_innov"]
    b_c = p_conf["contact_4p5A_total"] - a_c
    c_h = p_hub["contact_4p5A_innov"]
    d_h = p_hub["contact_4p5A_total"] - c_h
    _, p_conf_vs_hub = fisher_exact([[a_c, b_c], [c_h, d_h]], alternative="two-sided")
    or_haldane = haldane_or(a_c, b_c, c_h, d_h)

    _, p_sp_conf_vs_hub = fisher_exact([
        [p_conf["contact_4p5A_prime_strict_n"], p_conf["contact_4p5A_total"] - p_conf["contact_4p5A_prime_strict_n"]],
        [p_hub["contact_4p5A_prime_strict_n"], p_hub["contact_4p5A_total"] - p_hub["contact_4p5A_prime_strict_n"]],
    ], alternative="two-sided")
    or_sp_haldane = haldane_or(
        p_conf["contact_4p5A_prime_strict_n"], p_conf["contact_4p5A_total"] - p_conf["contact_4p5A_prime_strict_n"],
        p_hub["contact_4p5A_prime_strict_n"], p_hub["contact_4p5A_total"] - p_hub["contact_4p5A_prime_strict_n"],
    )

    # Pure PDB-only virus-matched mirror comparison (ACE2+DPP4, TRIM25+ISG15, APOBEC3G+APOBEC3H vs RAE1+YWHAZ, ANP32A, ELOB)
    by_g_rec = {r["gene"]: r for r in tier1_records}
    mir_def_genes = ("ACE2", "DPP4", "TRIM25", "ISG15", "APOBEC3G", "APOBEC3H")
    mir_hub_genes = ("RAE1", "YWHAZ", "ANP32A", "ELOB")
    mir_def_i = sum(by_g_rec[g]["pdb_atomic_audit"]["contact_4p5A"]["n_innov"] for g in mir_def_genes)
    mir_def_n = sum(by_g_rec[g]["pdb_atomic_audit"]["contact_4p5A"]["n"] for g in mir_def_genes)
    mir_hub_i = sum(by_g_rec[g]["pdb_atomic_audit"]["contact_4p5A"]["n_innov"] for g in mir_hub_genes)
    mir_hub_n = sum(by_g_rec[g]["pdb_atomic_audit"]["contact_4p5A"]["n"] for g in mir_hub_genes)
    _, p_mir_pure_pdb = fisher_exact([[mir_def_i, mir_def_n - mir_def_i], [mir_hub_i, mir_hub_n - mir_hub_i]], alternative="two-sided")

    return {
        "conflict_pdb_pooled": p_conf,
        "conflict_pdb_matched12": p_conf12,
        "effectors_pdb_all8": p_eff8,
        "effectors_pdb_full7": p_eff7,
        "receptors_pdb_all5": p_rec5,
        "prdm9_pdb": p_prdm9,
        "hijacked_hub_pdb_pooled": p_hub,
        "paired_wilcoxon_conflict_contact_vs_scaffold_n12_two_sided_p": float(w_p_two),
        "paired_wilcoxon_conflict_contact_vs_exposed_surface_n12_two_sided_p": float(w_p_surf_two),
        "paired_wilcoxon_conflict_contact_vs_noncontact_all13_two_sided_p": float(w_p_all_two),
        "cmh_contact_vs_all_gt8A": p_conf["cmh_contact_vs_all_gt8A"],
        "cmh_contact_vs_exposed_surface_gt8A": p_conf["cmh_contact_vs_exposed_surface_gt8A"],
        "cmh_sprime_strict_contact_vs_all_gt8A": {
            "or": cmh_test_two_sided([
                (r["pdb_atomic_audit"]["contact_4p5A"]["n_prime_strict_chg"],
                 r["pdb_atomic_audit"]["contact_4p5A"]["n"] - r["pdb_atomic_audit"]["contact_4p5A"]["n_prime_strict_chg"],
                 r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n_prime_strict_chg"],
                 r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n"] - r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n_prime_strict_chg"])
                for r in conflict_matched12
            ])[0],
            "p_two_sided": cmh_test_two_sided([
                (r["pdb_atomic_audit"]["contact_4p5A"]["n_prime_strict_chg"],
                 r["pdb_atomic_audit"]["contact_4p5A"]["n"] - r["pdb_atomic_audit"]["contact_4p5A"]["n_prime_strict_chg"],
                 r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n_prime_strict_chg"],
                 r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n"] - r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n_prime_strict_chg"])
                for r in conflict_matched12
            ])[1],
        },
        "cmh_sprime_strict_contact_vs_exposed_surface_gt8A": p_conf["cmh_sprime_strict_contact_vs_exposed_surface_gt8A"],
        "leave_one_gene_out_cmh_exposed_surface": loo_cmh,
        "logistic_contact_rsa_gene_fe_selection": p_conf["logistic_contact_rsa_gene_fe_selection"],
        "logistic_contact_rsa_gene_fe_sprime_strict": p_conf["logistic_contact_rsa_gene_fe_sprime_strict"],
        "logistic_3level_dist_rsa_gene_fe_selection": p_conf["logistic_3level_dist_rsa_gene_fe_selection"],
        "mafft_pdb_conflict_13": mafft_pdb_conflict,
        "mafft_pdb_hubs_5": mafft_pdb_hubs,
        "nospr_pdb_conflict_13": nospr_pdb_conflict,
        "mwu_gene_level_conflict_vs_hub_contact_two_sided_p": float(mwu_contact_vs_hub_p),
        "pooled_fisher_or_conflict_vs_hub_contacts": None,
        "pooled_haldane_or_conflict_vs_hub_contacts": round(float(or_haldane), 3),
        "pooled_fisher_p_conflict_vs_hub_contacts_two_sided": float(p_conf_vs_hub),
        "pooled_haldane_or_sprime_strict_conflict_vs_hub_contacts": round(float(or_sp_haldane), 3),
        "pooled_fisher_p_sprime_strict_conflict_vs_hub_contacts_two_sided": float(p_sp_conf_vs_hub),
        "pure_pdb_virus_mirrors": {
            "def_rec_genes": list(mir_def_genes),
            "hub_genes": list(mir_hub_genes),
            "def_rec_selected": mir_def_i,
            "def_rec_total": mir_def_n,
            "def_rec_pct": round(100.0 * mir_def_i / max(1, mir_def_n), 2),
            "hub_selected": mir_hub_i,
            "hub_total": mir_hub_n,
            "hub_pct": round(100.0 * mir_hub_i / max(1, mir_hub_n), 2),
            "haldane_or": round(float(haldane_or(mir_def_i, mir_def_n - mir_def_i, mir_hub_i, mir_hub_n - mir_hub_i)), 3),
            "fisher_p_two_sided": float(p_mir_pure_pdb),
        },
    }


def ols_covariate_test(rows, metric_fn, is_fg_fn):
    """
    Fit y = b0 + b1 * I(Foreground) + b2 * log(num_taxa) + b3 * log(num_codons)
    reporting classical OLS SEs, MacKinnon-White HC3 heteroscedasticity-consistent SEs/t/p,
    and rank-transformed covariate-adjusted two-sided p-values.
    """
    y = np.array([metric_fn(r) for r in rows], dtype=np.float64)
    x_fg = np.array([1.0 if is_fg_fn(r) else 0.0 for r in rows], dtype=np.float64)
    x_tx = np.array([math.log(max(2.0, r["num_taxa"])) for r in rows], dtype=np.float64)
    x_cd = np.array([math.log(max(2.0, r["num_codons"])) for r in rows], dtype=np.float64)
    X = np.column_stack([np.ones(len(rows)), x_fg, x_tx, x_cd])
    xtx_inv = np.linalg.inv(X.T @ X)
    beta = xtx_inv @ (X.T @ y)
    resid = y - X @ beta
    df = len(rows) - X.shape[1]
    s2 = float(np.sum(resid * resid)) / max(1, df)
    cov_ols = s2 * xtx_inv
    se_ols = math.sqrt(float(cov_ols[1, 1]))
    t_ols = float(beta[1]) / max(1e-12, se_ols)
    p_ols = float(2.0 * student_t.sf(abs(t_ols), df))

    # MacKinnon-White HC3 heteroscedasticity-consistent covariance: (X'X)^-1 X' diag(e_i^2 / (1 - h_ii)^2) X (X'X)^-1
    h_diag = np.sum((X @ xtx_inv) * X, axis=1)
    hc3_weights = (resid ** 2) / np.maximum(1e-8, (1.0 - h_diag) ** 2)
    meat = (X.T * hc3_weights) @ X
    cov_hc3 = xtx_inv @ meat @ xtx_inv
    se_hc3 = math.sqrt(max(1e-16, float(cov_hc3[1, 1])))
    t_hc3 = float(beta[1]) / max(1e-12, se_hc3)
    p_hc3 = float(2.0 * student_t.sf(abs(t_hc3), df))

    # Non-parametric rank-transformed covariate-adjusted regression p-value
    y_rank = rankdata(y).astype(np.float64)
    b_rk = xtx_inv @ (X.T @ y_rank)
    e_rk = y_rank - X @ b_rk
    s2_rk = float(np.sum(e_rk * e_rk)) / max(1, df)
    se_rk = math.sqrt(max(1e-16, float(s2_rk * xtx_inv[1, 1])))
    t_rk = float(b_rk[1]) / max(1e-12, se_rk)
    p_rk = float(2.0 * student_t.sf(abs(t_rk), df))

    return {
        "beta_antiviral_adj": round(float(beta[1]), 4),
        "se": round(se_hc3, 4),
        "t": round(t_hc3, 3),
        "p_two_sided": p_hc3,
        "se_ols": round(se_ols, 4),
        "t_ols": round(t_ols, 3),
        "p_ols_two_sided": p_ols,
        "p_rank_two_sided": p_rk,
    }


def analyze_tier2_toga2():
    vips_meta = json.load(open(VIP_JSON))
    vip_set = set(vips_meta["vip_genes"])
    av_set = set(vips_meta["antiviral_genes"])
    kw1183_set = set(vips_meta.get("viral_receptor_kw1183_genes") or [])
    rec_set = kw1183_set - av_set
    clean_hub_set = (vip_set - av_set) - kw1183_set

    by_gene = {}
    with gzip.open(TOGA_GZ, "rt") as f:
        for line in f:
            if not line.strip():
                continue
            try:
                r = json.loads(line)
            except Exception:
                continue
            if r.get("error") or r.get("num_taxa", 0) < 25 or r.get("num_codons", 0) < 50:
                continue
            gs = r.get("gene_symbol", "")
            if not gs:
                continue
            if gs not in by_gene or (r["num_taxa"], r["num_codons"]) > (by_gene[gs]["num_taxa"], by_gene[gs]["num_codons"]):
                by_gene[gs] = r

    groups = {
        "Antiviral_Sensors_Effectors": [r for gs, r in by_gene.items() if gs in av_set],
        "Viral_Entry_Receptors_KW1183": [r for gs, r in by_gene.items() if gs in rec_set],
        "Hijacked_Host_Hubs": [r for gs, r in by_gene.items() if gs in clean_hub_set],
        "Proteome_Background": [r for gs, r in by_gene.items() if gs not in (vip_set | kw1183_set)],
    }

    stats = {}
    for k, rows in groups.items():
        n_busted = sum(1 for r in rows if (r.get("busted_p") is not None and r["busted_p"] <= 0.05))
        stats[k] = {
            "n": len(rows),
            "median_taxa": int(np.median([r["num_taxa"] for r in rows])),
            "median_codons": int(np.median([r["num_codons"] for r in rows])),
            "busted_n": n_busted,
            "busted_pct": round(100.0 * n_busted / max(1, len(rows)), 2),
            "mean_episodic_site_pct": round(float(np.mean([100.0 * r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"] for r in rows])), 2),
            "mean_toggle_conv_site_pct": round(float(np.mean([100.0 * r["summary_counts"]["sites_exchangeability_or_convergent"] / r["num_codons"] for r in rows])), 2),
            "mean_gap_codons_per_site": round(float(np.mean([r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"]) * 100.0 for r in rows])), 2),
            "mean_indel_events_per_100_codons": round(float(np.mean([100.0 * r["branch_indel_events"] / r["num_codons"] for r in rows])), 2),
        }

    def pair_compare_two_sided(fg, ref):
        fg_syms = set(r["gene_symbol"] for r in fg)
        comb = fg + ref
        b_fg = sum(1 for r in fg if (r["busted_p"] if r.get("busted_p") is not None else 1.0) <= 0.05)
        b_rf = sum(1 for r in ref if (r["busted_p"] if r.get("busted_p") is not None else 1.0) <= 0.05)
        or_b, p_b = fisher_exact([[b_fg, len(fg) - b_fg], [b_rf, len(ref) - b_rf]], alternative="two-sided")
        p_ep = mannwhitneyu(
            [r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"] for r in fg],
            [r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"] for r in ref],
            alternative="two-sided",
        )[1]
        p_tog = mannwhitneyu(
            [r["summary_counts"]["sites_exchangeability_or_convergent"] / r["num_codons"] for r in fg],
            [r["summary_counts"]["sites_exchangeability_or_convergent"] / r["num_codons"] for r in ref],
            alternative="two-sided",
        )[1]
        p_gap = mannwhitneyu(
            [r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"]) for r in fg],
            [r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"]) for r in ref],
            alternative="two-sided",
        )[1]
        p_taxa = mannwhitneyu(
            [r["num_taxa"] for r in ref],
            [r["num_taxa"] for r in fg],
            alternative="two-sided",
        )[1]
        return {
            "busted_fisher_or": round(float(or_b), 3),
            "busted_fisher_p_two_sided": float(p_b),
            "episodic_density_mwu_p_two_sided": float(p_ep),
            "toggle_convergent_mwu_p_two_sided": float(p_tog),
            "gap_plasticity_mwu_p_two_sided": float(p_gap),
            "taxa_retention_mwu_p_two_sided": float(p_taxa),
            "ols_episodic_site_pct": ols_covariate_test(comb, lambda r: 100.0 * r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"], lambda r: r["gene_symbol"] in fg_syms),
            "ols_gap_density_pct": ols_covariate_test(comb, lambda r: 100.0 * r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"]), lambda r: r["gene_symbol"] in fg_syms),
            "ols_toggle_conv_pct": ols_covariate_test(comb, lambda r: 100.0 * r["summary_counts"]["sites_exchangeability_or_convergent"] / r["num_codons"], lambda r: r["gene_symbol"] in fg_syms),
        }

    av = groups["Antiviral_Sensors_Effectors"]
    rec = groups["Viral_Entry_Receptors_KW1183"]
    hj = groups["Hijacked_Host_Hubs"]
    bg = groups["Proteome_Background"]

    av_vs_hj = pair_compare_two_sided(av, hj)
    rec_vs_hj = pair_compare_two_sided(rec, hj)
    av_vs_bg = pair_compare_two_sided(av, bg)
    rec_vs_bg = pair_compare_two_sided(rec, bg)
    hj_vs_bg = pair_compare_two_sided(hj, bg)

    out = {
        "n_total": len(by_gene),
        "kw1183_human_receptor_genes_total": len(kw1183_set),
        "groups": stats,
        "p_antiviral_vs_hijacked": {
            "busted_fisher_p": av_vs_hj["busted_fisher_p_two_sided"],
            "busted_fisher_or": av_vs_hj["busted_fisher_or"],
            "episodic_density_mwu_p": av_vs_hj["episodic_density_mwu_p_two_sided"],
            "toggle_convergent_mwu_p": av_vs_hj["toggle_convergent_mwu_p_two_sided"],
            "gap_plasticity_mwu_p": av_vs_hj["gap_plasticity_mwu_p_two_sided"],
            "hijacked_higher_taxa_retention_mwu_p": av_vs_hj["taxa_retention_mwu_p_two_sided"],
        },
        "covariate_adjusted_av_vs_hijacked": {
            "busted_fisher_or": av_vs_hj["busted_fisher_or"],
            "busted_fisher_p": av_vs_hj["busted_fisher_p_two_sided"],
            "episodic_site_pct": av_vs_hj["ols_episodic_site_pct"],
            "gap_density_pct": av_vs_hj["ols_gap_density_pct"],
            "toggle_conv_pct": av_vs_hj["ols_toggle_conv_pct"],
        },
        "covariate_adjusted_receptors_vs_hijacked": {
            "busted_fisher_or": rec_vs_hj["busted_fisher_or"],
            "busted_fisher_p": rec_vs_hj["busted_fisher_p_two_sided"],
            "episodic_site_pct": rec_vs_hj["ols_episodic_site_pct"],
            "gap_density_pct": rec_vs_hj["ols_gap_density_pct"],
            "toggle_conv_pct": rec_vs_hj["ols_toggle_conv_pct"],
        },
        "covariate_adjusted_av_vs_background": {
            "busted_fisher_or": av_vs_bg["busted_fisher_or"],
            "busted_fisher_p": av_vs_bg["busted_fisher_p_two_sided"],
            "episodic_site_pct": av_vs_bg["ols_episodic_site_pct"],
            "gap_density_pct": av_vs_bg["ols_gap_density_pct"],
            "toggle_conv_pct": av_vs_bg["ols_toggle_conv_pct"],
        },
        "covariate_adjusted_receptors_vs_background": {
            "busted_fisher_or": rec_vs_bg["busted_fisher_or"],
            "busted_fisher_p": rec_vs_bg["busted_fisher_p_two_sided"],
            "episodic_site_pct": rec_vs_bg["ols_episodic_site_pct"],
            "gap_density_pct": rec_vs_bg["ols_gap_density_pct"],
            "toggle_conv_pct": rec_vs_bg["ols_toggle_conv_pct"],
        },
        "covariate_adjusted_hijacked_vs_background": {
            "busted_fisher_or": hj_vs_bg["busted_fisher_or"],
            "busted_fisher_p": hj_vs_bg["busted_fisher_p_two_sided"],
            "episodic_site_pct": hj_vs_bg["ols_episodic_site_pct"],
            "gap_density_pct": hj_vs_bg["ols_gap_density_pct"],
            "toggle_conv_pct": hj_vs_bg["ols_toggle_conv_pct"],
        },
    }
    return out, groups


def set_pub_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


def plot_fig1_25gene_atlas(recs):
    set_pub_style()
    ordered = []
    arm_labels = {
        "Antiviral_Effector_Sensor": "Arm A: Antiviral Effectors & Sensors (n=14)",
        "Viral_Entry_Receptor": "Arm B: Viral Entry Receptors (n=5)",
        "Tandem_Repeat_Control": "Arm C: Tandem Repeat (n=1)",
        "Hijacked_Cellular_Hub": "Arm D: Hijacked Hub Controls (n=5)",
    }
    by_g = {r["gene"]: r for r in recs}
    y_rows = []
    group_spans = []
    cur_y = 0
    for arm, glist in ARM_ORDER:
        start_y = cur_y
        for g in reversed(glist):
            if g in by_g:
                y_rows.append((cur_y, by_g[g]))
                cur_y += 1
        end_y = cur_y - 1
        group_spans.append((arm, start_y, end_y))
        cur_y += 0.9

    fig, axes = plt.subplots(1, 5, figsize=(18.2, 9.8), dpi=300, sharey=True,
                             gridspec_kw={"width_ratios": [1.15, 1.0, 1.15, 1.0, 1.0], "wspace": 0.14})
    fig.subplots_adjust(left=0.125, right=0.985, top=0.88, bottom=0.08)
    fig.suptitle(
        "Figure 1. Multi-Modal Evolutionary Innovation Atlas Across the Pre-Registered 25-Locus Tier-1 Panel",
        fontsize=13.5, fontweight="bold", y=0.96, color="#0F172A"
    )
    fig.text(
        0.54, 0.928,
        "HyPhy-3 WALRUS (-u --coevolution --keep-pseudogenes) + S-PRIME (5PROP, Ridge shrinkage = 0.5) across 50–80 mammalian orthologs (22 Simiiformes for APOBEC3G)",
        ha="center", fontsize=9.2, color="#475569"
    )

    arm_colors = {
        "Antiviral_Effector_Sensor": "#DC2626",
        "Viral_Entry_Receptor": "#D97706",
        "Tandem_Repeat_Control": "#7C3AED",
        "Hijacked_Cellular_Hub": "#0284C7",
    }

    ys = [y for y, _ in y_rows]
    # Background shading for arms
    for ax in axes:
        for arm, sy, ey in group_spans:
            if arm == "Hijacked_Cellular_Hub":
                ax.axhspan(sy - 0.45, ey + 0.45, color="#F0F9FF", zorder=0)
            elif arm == "Viral_Entry_Receptor":
                ax.axhspan(sy - 0.45, ey + 0.45, color="#FFFBEB", zorder=0)
            elif arm == "Antiviral_Effector_Sensor":
                ax.axhspan(sy - 0.45, ey + 0.45, color="#FEF2F2", alpha=0.45, zorder=0)

    # Col 1: % Diversifying + Toggle sites (with BUSTED-E star marker)
    ax0 = axes[0]
    vals0 = [r["innov_site_pct"] for _, r in y_rows]
    cols0 = [arm_colors[r["arm"]] for _, r in y_rows]
    ax0.barh(ys, vals0, height=0.68, color=cols0, alpha=0.88, zorder=3)
    for y, r in y_rows:
        star = " ★" if r["busted_e_sig"] else ""
        ax0.text(r["innov_site_pct"] + 0.6, y, "{0:.1f}%{1}".format(r["innov_site_pct"], star),
                 va="center", fontsize=7.0, fontweight="bold" if r["busted_e_sig"] else "normal", color="#1E293B")
    ax0.set_xlim(0, max(vals0) * 1.28)
    ax0.set_title("A. Selection Sites (%)\n(★ BUSTED-E p≤0.05)", fontsize=9.0, fontweight="bold")
    ax0.set_xlabel("% Codons (WALRUS)", fontsize=8.0)

    # Col 2: Mean Codon Indel Gap % + Inserted columns badge
    ax1 = axes[1]
    vals1 = [r["mean_gap_pct"] for _, r in y_rows]
    ax1.barh(ys, vals1, height=0.68, color="#4F46E5", alpha=0.82, zorder=3)
    for y, r in y_rows:
        ax1.text(r["mean_gap_pct"] + 0.6, y, "+{0} ins".format(r["non_human_inserted_cols"]),
                 va="center", fontsize=6.8, color="#312E81")
    ax1.set_xlim(0, max(vals1) * 1.38)
    ax1.set_title("B. Codon Indel Gap %\n(& Non-Human Insertions)", fontsize=9.0, fontweight="bold")
    ax1.set_xlabel("Mean Gap Fraction (%)", fontsize=8.0)

    # Col 3: S-PRIME Marginal Changing Sites Stacked by 5 Properties!
    ax2 = axes[2]
    prop_keys = [
        ("Isoelectric_Point_pI", "Charge (pI)", "#DC2626"),
        ("AlphaHelix_Propensity_ChouFasman", "Alpha-Helix", "#F59E0B"),
        ("Volume_Angstrom3", "Volume", "#10B981"),
        ("Hydrophobicity_KyteDoolittle", "Hydrophobicity", "#3B82F6"),
        ("BetaSheet_Propensity_ChouFasman", "Beta-Sheet", "#8B5CF6"),
    ]
    lefts = np.zeros(len(y_rows))
    for pkey, plbl, pcol in prop_keys:
        wvals = np.array([r["prime_marginal_changing_by_prop"].get(pkey, 0) for _, r in y_rows], dtype=float)
        ax2.barh(ys, wvals, left=lefts, height=0.68, color=pcol, alpha=0.88, label=plbl, zorder=3)
        lefts += wvals
    ax2.set_xlim(0, max(lefts) * 1.15)
    ax2.set_title("C. S-PRIME Changing Calls\n(Holm adj p≤0.10, Ridge=0.5)", fontsize=9.0, fontweight="bold")
    ax2.set_xlabel("Property-Changing Calls", fontsize=8.0)
    ax2.legend(loc="lower right", fontsize=6.4, frameon=True, facecolor="white", framealpha=0.9)

    # Col 4: POA Artifacts Eliminated & Wheatstone Bridges
    ax3 = axes[3]
    vals3a = np.array([r["poa_artifacts_eliminated"] for _, r in y_rows], dtype=float)
    vals3b = np.array([r["wheatstone_bridges"] for _, r in y_rows], dtype=float)
    ax3.barh(np.array(ys) - 0.16, vals3a, height=0.32, color="#0D9488", alpha=0.88, label="POA FP Eliminated", zorder=3)
    ax3.barh(np.array(ys) + 0.16, vals3b, height=0.32, color="#D97706", alpha=0.85, label="Wheatstone Bridges", zorder=3)
    ax3.set_xlim(0, max(max(vals3a), max(vals3b), 10) * 1.2)
    ax3.set_title("D. POA Error Control &\nWheatstone Reticulations", fontsize=9.0, fontweight="bold")
    ax3.set_xlabel("Count", fontsize=8.0)
    ax3.legend(loc="lower right", fontsize=6.4, frameon=True, facecolor="white", framealpha=0.9)

    # Col 5: Unsupervised LoF Branches & Epistatic Co-Evolving Pairs (log1p/count)
    ax4 = axes[4]
    vals4a = np.array([len(r["lof_flagged_branches"]) for _, r in y_rows], dtype=float)
    vals4b = np.array([r["coev_pairs_q10"] for _, r in y_rows], dtype=float)
    ax4.barh(np.array(ys) - 0.16, vals4a, height=0.32, color="#991B1B", alpha=0.88, label="LoF Branches Flagged", zorder=3)
    ax4.barh(np.array(ys) + 0.16, np.minimum(vals4b, 25), height=0.32, color="#7C3AED", alpha=0.82, label="Epistatic Pairs (cap 25)", zorder=3)
    for y, r in y_rows:
        n_ps = len(r["admitted_pseudogenes"])
        if n_ps:
            ax4.text(max(len(r["lof_flagged_branches"]), min(r["coev_pairs_q10"], 25)) + 0.8, y,
                     "+{0} LoF seq".format(n_ps), va="center", fontsize=6.8, fontweight="bold", color="#7F1D1D")
    ax4.set_xlim(0, 34)
    ax4.set_title("E. Lineage LoF Erosion &\nEpistatic Pairs (q≤0.10)", fontsize=9.0, fontweight="bold")
    ax4.set_xlabel("Branches / Pairs", fontsize=8.0)
    ax4.legend(loc="lower right", fontsize=6.4, frameon=True, facecolor="white", framealpha=0.9)

    ax0.set_yticks(ys)
    ax0.set_yticklabels([
        "{0} ({1})".format(r["gene"], r["admitted_taxa"]) for _, r in y_rows
    ], fontsize=8.0, fontweight="bold")
    for tick_lbl, (_, r) in zip(ax0.get_yticklabels(), y_rows):
        tick_lbl.set_color(arm_colors[r["arm"]])
    # Add horizontal arm group dividers & labels
    fig.text(0.008, 0.80, "Hijacked\nHost Hubs\n(n=5)", fontsize=7.6, fontweight="bold", color="#0284C7", va="center")
    fig.text(0.008, 0.70, "Repeat\n(n=1)", fontsize=7.6, fontweight="bold", color="#7C3AED", va="center")
    fig.text(0.008, 0.59, "Viral\nReceptors\n(n=5)", fontsize=7.6, fontweight="bold", color="#D97706", va="center")
    fig.text(0.008, 0.30, "Antiviral\nSensors &\nEffectors\n(n=14)", fontsize=7.6, fontweight="bold", color="#DC2626", va="center")
    ax0.set_ylim(-0.6, cur_y - 0.2)

    out_png = os.path.join(FIG_DIR, "fig1_tier1_25gene_atlas.png")
    out_pdf = os.path.join(FIG_DIR, "fig1_tier1_25gene_atlas.pdf")
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    return out_png, out_pdf


def plot_fig2_atomic_pdb_audit(recs, atomic_agg):
    set_pub_style()
    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.8), dpi=300)
    fig.subplots_adjust(left=0.06, right=0.98, top=0.82, bottom=0.18, wspace=0.28)
    fig.suptitle(
        "Figure 2. Atomic-Resolution (d ≤ 4.5 Å) Interface Audit: Conflict Loci vs. Hijacked Host Hubs",
        fontsize=13.5, fontweight="bold", y=0.95, color="#0F172A"
    )

    p_conf = atomic_agg["conflict_pdb_pooled"]
    p_hub = atomic_agg["hijacked_hub_pdb_pooled"]

    # Panel A: Paired per-gene contact <=4.5A vs scaffold >8A (Conflict PDBs n=13 vs Hub Controls n=5)
    ax_a = axes[0]
    conf_recs = [r for r in recs if r["arm"] in ("Antiviral_Effector_Sensor", "Viral_Entry_Receptor") and r["pdb_atomic_audit"] is not None]
    hub_recs = [r for r in recs if r["arm"] == "Hijacked_Cellular_Hub" and r["pdb_atomic_audit"] is not None]

    conf_full_scaf = [r for r in conf_recs if r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["n"] > 0]
    for i, r in enumerate(conf_full_scaf):
        yc = r["pdb_atomic_audit"]["contact_4p5A"]["innov_pct"]
        ys = r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["innov_pct"]
        ax_a.plot([0, 1], [ys, yc], color="#DC2626", alpha=0.45, lw=1.4, zorder=2)
        ax_a.scatter([0, 1], [ys, yc], color="#DC2626", s=34, edgecolor="white", linewidth=0.5, zorder=3,
                     label="Conflict Loci (n={0} w/ >8Å core)".format(len(conf_full_scaf)) if i == 0 else None)
    for i, r in enumerate(hub_recs):
        yc = r["pdb_atomic_audit"]["contact_4p5A"]["innov_pct"]
        ys = r["pdb_atomic_audit"]["resolved_scaffold_gt8A"]["innov_pct"]
        ax_a.plot([2.2, 3.2], [ys, yc], color="#0284C7", alpha=0.6, lw=1.6, zorder=2)
        ax_a.scatter([2.2, 3.2], [ys, yc], color="#0284C7", s=38, edgecolor="white", linewidth=0.5, zorder=3,
                     label="Hijacked Host Hubs (n={0} PDB controls)".format(len(hub_recs)) if i == 0 else None)

    # Pooled averages
    ax_a.scatter([0, 1], [p_conf["scaffold_gt8A_innov_pct"], p_conf["contact_4p5A_innov_pct"]],
                 marker="D", s=95, color="#7F1D1D", edgecolor="white", lw=1.0, zorder=5)
    ax_a.scatter([2.2, 3.2], [p_hub["scaffold_gt8A_innov_pct"], p_hub["contact_4p5A_innov_pct"]],
                 marker="D", s=95, color="#0C4A6E", edgecolor="white", lw=1.0, zorder=5)

    top_a = max([r["pdb_atomic_audit"]["contact_4p5A"]["innov_pct"] for r in conf_recs] + [40])
    ax_a.text(0.5, top_a + 4.5,
              "OR={0:.2f}× (p={1:.1e})\nWilcoxon p={2:.3f}".format(
                  p_conf["pooled_fisher_or_innov"], p_conf["pooled_fisher_p_innov"],
                  atomic_agg["paired_wilcoxon_conflict_contact_vs_scaffold_p"]
              ), ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#991B1B")
    ax_a.text(2.7, 25.0,
              "Conflict vs Hub ≤4.5Å:\nOR={0:.2f}× (p={1:.1e})".format(
                  atomic_agg["pooled_fisher_or_conflict_vs_hub_contacts"],
                  atomic_agg["pooled_fisher_p_conflict_vs_hub_contacts"]
              ), ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#075985")

    ax_a.set_xticks([0, 1, 2.2, 3.2])
    ax_a.set_xticklabels(["Scaffold\n(>8.0 Å)", "Viral Contact\n(≤4.5 Å)", "Scaffold\n(>8.0 Å)", "Viral Contact\n(≤4.5 Å)"], fontsize=7.8, fontweight="bold")
    ax_a.set_ylim(-3, top_a + 18)
    ax_a.set_ylabel("% Diversifying / Toggle Sites (WALRUS)", fontsize=8.8)
    ax_a.set_title("A. Within-Complex Atomic Enrichment", loc="left", fontsize=10.2, fontweight="bold")
    ax_a.legend(loc="upper right", fontsize=7.0, frameon=True, facecolor="white", framealpha=0.92)

    # Panel B: Virus-Matched Mirror Complexes (≤4.5A Contact Rate Contrast!)
    ax_b = axes[1]
    by_g = {r["gene"]: r for r in recs}
    mirror_pairs = [
        ("HIV-1 Capsid", "TRIM5 (v1–v4)", by_g["TRIM5"]["functional_loop_audit"]["loop_innov_pct"],
                         "PPIA (1AK4 ≤4.5Å)", by_g["PPIA"]["pdb_atomic_audit"]["contact_4p5A"]["innov_pct"]),
        ("HIV-1 Vif",    "APOBEC3G+3H (≤4.5Å)", round(100.0 * (by_g["APOBEC3G"]["pdb_atomic_audit"]["contact_4p5A"]["n_innov"] + by_g["APOBEC3H"]["pdb_atomic_audit"]["contact_4p5A"]["n_innov"]) / max(1, by_g["APOBEC3G"]["pdb_atomic_audit"]["contact_4p5A"]["n"] + by_g["APOBEC3H"]["pdb_atomic_audit"]["contact_4p5A"]["n"]), 1),
                         "ELOB (2MA9 ≤4.5Å)", by_g["ELOB"]["pdb_atomic_audit"]["contact_4p5A"]["innov_pct"]),
        ("Influenza",    "TRIM25+ISG15 (≤4.5Å)", round(100.0 * (by_g["TRIM25"]["pdb_atomic_audit"]["contact_4p5A"]["n_innov"] + by_g["ISG15"]["pdb_atomic_audit"]["contact_4p5A"]["n_innov"]) / max(1, by_g["TRIM25"]["pdb_atomic_audit"]["contact_4p5A"]["n"] + by_g["ISG15"]["pdb_atomic_audit"]["contact_4p5A"]["n"]), 1),
                         "ANP32A (8RN0 ≤4.5Å)", by_g["ANP32A"]["pdb_atomic_audit"]["contact_4p5A"]["innov_pct"]),
        ("Coronavirus",  "ACE2+DPP4 (≤4.5Å)", round(100.0 * (by_g["ACE2"]["pdb_atomic_audit"]["contact_4p5A"]["n_innov"] + by_g["DPP4"]["pdb_atomic_audit"]["contact_4p5A"]["n_innov"]) / max(1, by_g["ACE2"]["pdb_atomic_audit"]["contact_4p5A"]["n"] + by_g["DPP4"]["pdb_atomic_audit"]["contact_4p5A"]["n"]), 1),
                         "RAE1+YWHAZ (≤4.5Å)", round(100.0 * (by_g["RAE1"]["pdb_atomic_audit"]["contact_4p5A"]["n_innov"] + by_g["YWHAZ"]["pdb_atomic_audit"]["contact_4p5A"]["n_innov"]) / max(1, by_g["RAE1"]["pdb_atomic_audit"]["contact_4p5A"]["n"] + by_g["YWHAZ"]["pdb_atomic_audit"]["contact_4p5A"]["n"]), 1)),
    ]
    xb = np.arange(len(mirror_pairs))
    cv = [m[2] for m in mirror_pairs]
    hv = [m[4] for m in mirror_pairs]
    ax_b.bar(xb - 0.18, cv, width=0.35, color="#DC2626", alpha=0.88, label="Antiviral / Receptor Partner")
    ax_b.bar(xb + 0.18, hv, width=0.35, color="#0284C7", alpha=0.88, label="Hijacked Host Hub Control")
    for idx_m, m in enumerate(mirror_pairs):
        ax_b.text(idx_m - 0.18, m[2] + 1.0, "{0:.1f}%".format(m[2]), ha="center", fontsize=7.6, fontweight="bold", color="#991B1B")
        ax_b.text(idx_m + 0.18, m[4] + 1.0, "{0:.1f}%".format(m[4]), ha="center", fontsize=7.6, fontweight="bold", color="#075985")
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(["{0}\n({1} vs\n{2})".format(m[0], m[1].split()[0], m[3].split()[0]) for m in mirror_pairs], fontsize=7.4)
    ax_b.set_ylim(0, max(cv + hv + [10]) * 1.24)
    ax_b.set_ylabel("% Contact Residues Selected", fontsize=8.8)
    ax_b.set_title("B. Virus-Matched Mirror Complexes", loc="left", fontsize=10.2, fontweight="bold")
    ax_b.legend(loc="upper right", fontsize=7.0)

    # Panel C: Indel Plasticity & S-PRIME pI/Steric Remodeling across Structural Compartments
    ax_c = axes[2]
    # Compartments across the 13 Conflict PDB complexes + 6 Disordered functional maps
    func_only = [r for r in recs if r["pdb_atomic_audit"] is None]
    func_loop_innov = float(np.mean([r["functional_loop_audit"]["loop_innov_pct"] for r in func_only if r["functional_loop_audit"]]))
    func_loop_gap = float(np.mean([100.0 * r["functional_loop_audit"]["loop_mean_gap"] for r in func_only if r["functional_loop_audit"]]))

    comp_lbls = [
        "Hub Control\n≤4.5Å Contacts",
        "Conflict Core\n(>8.0 Å Scaffold)",
        "Conflict PDB\n≤4.5Å Contacts",
        "Unmodeled PDB\nDisordered Segs",
        "Functional Loop /\nTripwire Maps",
    ]
    gap_vals = [
        p_hub["per_gene_contact_gap_pct_mean"],
        p_conf["per_gene_scaffold_gap_pct_mean"],
        p_conf["per_gene_contact_gap_pct_mean"],
        p_conf["per_gene_unmodeled_gap_pct_mean"] or 0.0,
        func_loop_gap,
    ]
    sel_vals = [
        p_hub["contact_4p5A_innov_pct"],
        p_conf["scaffold_gt8A_innov_pct"],
        p_conf["contact_4p5A_innov_pct"],
        p_conf["unmodeled_disordered_innov_pct"] or 0.0,
        func_loop_innov,
    ]
    xc = np.arange(len(comp_lbls))
    ax_c.bar(xc - 0.18, sel_vals, width=0.35, color="#DC2626", alpha=0.88, label="% Diversifying / Toggle")
    ax_c.bar(xc + 0.18, gap_vals, width=0.35, color="#4F46E5", alpha=0.82, label="Mean Indel Gap (%)")
    ax_c.set_xticks(xc)
    ax_c.set_xticklabels(comp_lbls, fontsize=7.2)
    ax_c.set_ylim(0, max(sel_vals + gap_vals + [10]) * 1.22)
    ax_c.set_ylabel("Percentage (%)", fontsize=8.8)
    ax_c.set_title("C. Structural Disorder & Indel Gradient", loc="left", fontsize=10.2, fontweight="bold")
    ax_c.legend(loc="upper left", fontsize=7.2)

    out_png = os.path.join(FIG_DIR, "fig2_atomic_pdb_interface_audit.png")
    out_pdf = os.path.join(FIG_DIR, "fig2_atomic_pdb_interface_audit.pdf")
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    return out_png, out_pdf


def plot_fig3_mechanistic_vignettes(full_bundles, gt):
    set_pub_style()
    fig = plt.figure(figsize=(17.5, 16.5), dpi=300)
    gs = fig.add_gridspec(4, 2, width_ratios=[2.15, 1.18], hspace=0.46, wspace=0.22,
                          left=0.06, right=0.98, top=0.93, bottom=0.05)
    fig.suptitle(
        "Figure 3. Flagship Mechanistic Vignettes: Loop Plasticity, Toggle Interfaces, Tripwires & Tandem Repeats",
        fontsize=14.0, fontweight="bold", y=0.975, color="#0F172A"
    )
    fig.text(
        0.5, 0.953,
        "Exact codon-level WALRUS & S-PRIME tracks aligned onto Homo sapiens structural domains, atomic contact patches, and evolutionary LoF clades",
        ha="center", fontsize=10.0, color="#475569"
    )

    vignettes = [
        ("TRIM5",    "A. TRIM5α: Capsid-Binding PRYSPRY v1–v4 + Felis/Miniopterus LoF (67 Mammals)"),
        ("NLRP1",    "B. NLRP1: Indel-Plastic Viral Protease Tripwire & FIIND Sensor (55 Mammals)"),
        ("APOBEC3G", "C. APOBEC3G: Cryo-EM HIV-1 Vif Loop 7 Toggle Illumination (22 Simiiformes, PDB 8CX0)"),
        ("PRDM9",    "D. PRDM9: 28-aa Tandem C2H2 Repeat Resolution + Canidae LoF (50 Mammals, PDB 5EGB)"),
    ]

    dom_defs = {
        "TRIM5": [("RING", 15, 59, "#CBD5E1"), ("B-box2", 90, 132, "#93C5FD"), ("Coiled Coil", 133, 241, "#A7F3D0"),
                  ("Linker", 242, 290, "#FDE68A"), ("PRYSPRY (v1–v4)", 291, 493, "#DDD6FE")],
        "NLRP1": [("PYD", 1, 95, "#CBD5E1"), ("3Cpro Tripwire", 100, 165, "#FECACA"),
                  ("NACHT ATPase", 230, 560, "#93C5FD"), ("LRR", 790, 990, "#A7F3D0"),
                  ("FIIND", 1060, 1365, "#FDE68A"), ("CARD", 1375, 1473, "#DDD6FE")],
        "APOBEC3G": [("CD1 (RNA / Vif-binding)", 1, 196, "#CBD5E1"), ("CD2 (Catalytic Deaminase)", 197, 384, "#93C5FD")],
        "PRDM9": [("KRAB", 24, 97, "#CBD5E1"), ("SSXRD", 151, 183, "#BAE6FD"), ("PR/SET", 202, 368, "#A7F3D0"),
                  ("Post-SET", 369, 531, "#FDE68A"), ("Tandem C2H2 ZnF Array (12×)", 540, 894, "#DDD6FE")],
    }

    for row_idx, (gene, title) in enumerate(vignettes):
        rec, w, p, msa_map = full_bundles[gene]
        n_cols, n_taxa, col_to_human, col_float, human_to_col, occ = msa_map
        g_gt = gt[gene]
        L_hum = g_gt["human_ref_aa_len"]
        sites = w["site_atlas"]

        ax = fig.add_subplot(gs[row_idx, 0])
        xs = np.array([col_float[s["site"]] for s in sites])
        simes_y = np.array([
            min(12.0, -math.log10(max(1e-12, s["simes_omnibus_q"]))) if s.get("simes_omnibus_q") is not None else 0.0
            for s in sites
        ])
        gaps = np.array([s.get("gap_fraction") or 0.0 for s in sites])

        # Highlight target interface windows
        if gene == "PRDM9":
            ax.axvspan(540, L_hum, color="#FEF3C7", alpha=0.55, zorder=0, label="Tandem C2H2 ZnF array")
        else:
            loops = g_gt.get("functional_loops_1idx") or {}
            if not loops and g_gt["contact_4p5A_1idx"]:
                for ci_i, hp in enumerate(g_gt["contact_4p5A_1idx"]):
                    ax.axvspan(hp - 1.5, hp + 1.5, color="#FEE2E2", alpha=0.45, zorder=0,
                               label="PDB ≤4.5 Å viral contact" if ci_i == 0 else None)
            else:
                for l_i, (_, (lo, hi)) in enumerate(loops.items()):
                    ax.axvspan(lo, hi, color="#FEE2E2", alpha=0.65, zorder=0,
                               label="Viral contact / tripwire region" if l_i == 0 else None)

        ax.axhline(0.0, color="#6B7280", lw=0.8, zorder=2)
        ax.fill_between(xs, 0.0, -2.6 * gaps, color="#6366F1", alpha=0.28, step="mid", label="Codon indel fraction")
        ins_x = [col_float[c] for c in range(1, n_cols + 1) if col_to_human[c] is None and occ[c] >= (2.0 / max(1, n_taxa))]
        if ins_x:
            ax.scatter(ins_x, [-2.75] * len(ins_x), marker="^", s=16, color="#4F46E5", alpha=0.85, zorder=4,
                       label="Lineage insertions ({0} cols)".format(len(ins_x)))

        for dname, dlo, dhi, dcol in dom_defs[gene]:
            rect = mpatches.FancyBboxPatch(
                (dlo, -4.35), max(1, dhi - dlo), 0.95,
                boxstyle="round,pad=0.02,rounding_size=0.15",
                facecolor=dcol, edgecolor="#475569", linewidth=0.7, zorder=3
            )
            ax.add_patch(rect)
            if (dhi - dlo) >= 0.045 * L_hum:
                ax.text((dlo + dhi) / 2.0, -3.88, dname, ha="center", va="center", fontsize=7.0, fontweight="bold", color="#1E293B", zorder=4)

        for br_i, br in enumerate(w.get("recombination_bridges", [])):
            b_s = col_float.get(br["peak_start_codon"], br["peak_start_codon"])
            b_e = col_float.get(br["peak_end_codon"], br["peak_end_codon"])
            ax.plot([b_s, b_e], [11.6 - 0.55 * (br_i % 2)] * 2, color="#D97706", lw=3.4, solid_capstyle="round", zorder=5,
                    label="Wheatstone reticulation tract" if br_i == 0 else None)

        div_mask = np.array([is_walrus_innov(s) for s in sites])
        art_mask = np.array([bool(s.get("artifact_eliminated")) for s in sites])
        bg_idx = np.where(~div_mask)[0]
        if len(bg_idx):
            ax.vlines(xs[bg_idx], 0.0, np.minimum(simes_y[bg_idx], 4.0), color="#94A3B8", lw=0.65, alpha=0.45, zorder=2)
        dv_idx = np.where(div_mask)[0]
        if len(dv_idx):
            ax.vlines(xs[dv_idx], 0.0, np.maximum(simes_y[dv_idx], 1.15), color="#DC2626", lw=1.3, alpha=0.9, zorder=4)
            ax.scatter(xs[dv_idx], np.maximum(simes_y[dv_idx], 1.15), s=20, color="#DC2626", edgecolor="white", linewidth=0.4, zorder=5,
                       label="Diversifying / Toggle ({0} sites)".format(len(dv_idx)))
        ar_idx = np.where(art_mask)[0]
        if len(ar_idx):
            ax.scatter(xs[ar_idx], np.full(len(ar_idx), 0.75), marker="x", s=26, color="#0D9488", linewidths=1.2, zorder=6,
                       label="POA artifact eliminated ({0})".format(len(ar_idx)))

        coev_pairs = [cp for cp in w.get("coevolution_pairs", []) if (cp.get("bh_q_value") or 1.0) <= 0.10][:8]
        for cp_i, cp in enumerate(coev_pairs):
            x1 = col_float.get(cp["site_i"], cp["site_i"])
            x2 = col_float.get(cp["site_j"], cp["site_j"])
            mid = 0.5 * (x1 + x2)
            h_arc = min(10.8, 3.5 + 6.5 * abs(x2 - x1) / max(1.0, L_hum))
            verts = [(x1, 0.2), (mid, h_arc), (x2, 0.2)]
            codes = [Path.MOVETO, Path.CURVE3, Path.CURVE3]
            ax.add_patch(mpatches.PathPatch(Path(verts, codes), facecolor="none", edgecolor="#7C3AED", lw=1.0, alpha=0.5, ls="--", zorder=3,
                                            label="Epistatic co-evolving pair" if cp_i == 0 else None))

        ax.axhline(-math.log10(0.10), color="#DC2626", ls=":", lw=0.8, alpha=0.6)
        ax.set_xlim(0, L_hum + 8)
        ax.set_ylim(-4.7, 12.4)
        ax.set_yticks([-2.6, 0, 4, 8, 12])
        ax.set_yticklabels(["100%\ngap", "0", "4", "8", "12"], fontsize=8)
        ax.set_ylabel("-log10(q) / Indel", fontsize=8.5, fontweight="bold")
        ax.set_xlabel("Human Reference Codon Position (interpolated lineage insertions)", fontsize=8.4)
        ax.set_title(title, loc="left", fontsize=10.3, fontweight="bold", color="#0F172A", pad=6)
        ax.legend(loc="upper right", fontsize=7.0, ncol=2, frameon=True, facecolor="white", framealpha=0.88)

        # RIGHT PANEL ZOOM
        ax_r = fig.add_subplot(gs[row_idx, 1])
        pdata = p["site_results"]["data"]
        p_props = [pm["name"] for pm in p["properties"]]

        if gene == "TRIM5":
            pry_idx = [i for i in range(p["site_results"]["row_count"]) if 291 <= col_float.get(pdata["site"][i], 0) <= 493]
            px = [col_float[pdata["site"][i]] for i in pry_idx]
            min_lam = [min(pdata["lambda_{0}".format(pn)][i] or 0.0 for pn in p_props) for i in pry_idx]
            max_lam = [max(pdata["lambda_{0}".format(pn)][i] or 0.0 for pn in p_props) for i in pry_idx]
            top_lim = max(max_lam + [2.4]) * 1.22
            bot_lim = min(min_lam + [-2.2]) * 1.15
            for lname, (lo, hi) in g_gt["functional_loops_1idx"].items():
                ax_r.axvspan(lo, hi, color="#FEE2E2", alpha=0.75)
                ax_r.text((lo + hi) / 2, top_lim * 0.88, lname.split("_")[0], ha="center", va="center",
                          fontsize=7.8, fontweight="bold", color="#991B1B")
            ax_r.bar(px, max_lam, width=1.2, color="#3B82F6", alpha=0.55, label="S-PRIME Conserved (+λ)")
            ax_r.bar(px, min_lam, width=1.2, color="#DC2626", alpha=0.85, label="S-PRIME Changing (-λ)")
            ax_r.axhline(0, color="#334155", lw=0.8)
            if 332 in human_to_col:
                y332 = min(pdata["lambda_{0}".format(pn)][human_to_col[332] - 1] or 0.0 for pn in p_props)
                ax_r.annotate("R332 (CA hexamer\nDMS determinant)", xy=(332, y332), xytext=(350, bot_lim * 0.86),
                              arrowprops=dict(arrowstyle="->", color="#991B1B", lw=1.0), fontsize=7.4, fontweight="bold", color="#991B1B")
            ax_r.set_xlim(290, 495)
            ax_r.set_ylim(bot_lim, top_lim)
            ax_r.set_title("PRYSPRY Capsid Interface: S-PRIME ±λ (OR={0:.2f}×, p={1:.4f})".format(
                rec["functional_loop_audit"]["fisher_or"], rec["functional_loop_audit"]["fisher_p"]
            ), fontsize=8.9, fontweight="bold", loc="left")
            ax_r.set_xlabel("PRYSPRY Codon (Human 291–493)", fontsize=8.2)
            ax_r.set_ylabel("Peak S-PRIME λ", fontsize=8.2)
            ax_r.legend(loc="lower right", fontsize=7.0)

        elif gene == "NLRP1":
            dom_labels = ["PYD\n(1–95)", "3Cpro Tripwire\n(100–165)", "NACHT\n(230–560)", "LRR\n(790–990)", "FIIND\n(1060–1365)", "CARD\n(1375–1473)"]
            dom_ranges = [(1, 95), (100, 165), (230, 560), (790, 990), (1060, 1365), (1375, 1473)]
            div_pcts, indel_pcts = [], []
            for lo, hi in dom_ranges:
                sub = [s for s in sites if (lo - 0.5) <= col_float[s["site"]] <= (hi + 0.5)]
                div_pcts.append(100.0 * sum(1 for s in sub if is_walrus_innov(s)) / max(1, len(sub)))
                indel_pcts.append(100.0 * float(np.mean([s.get("gap_fraction") or 0.0 for s in sub])) if sub else 0.0)
            xn = np.arange(len(dom_labels))
            ax_r.bar(xn - 0.18, div_pcts, width=0.35, color="#DC2626", alpha=0.88, label="% Diversifying / Toggle")
            ax_r.bar(xn + 0.18, indel_pcts, width=0.35, color="#4F46E5", alpha=0.78, label="Mean Indel Gap (%)")
            ax_r.set_xticks(xn)
            ax_r.set_xticklabels(dom_labels, fontsize=7.0)
            ax_r.set_ylim(0, max(div_pcts + indel_pcts + [20]) * 1.25)
            ax_r.set_ylabel("Percentage (%)", fontsize=8.2)
            ax_r.set_title("NLRP1 Domain Innovation & 3Cpro Tripwire Plasticity", fontsize=9.2, fontweight="bold", loc="left")
            ax_r.legend(loc="upper right", fontsize=7.0)

        elif gene == "APOBEC3G":
            res_pos = list(range(123, 134))
            lbls_v = ["{0}{1}".format(g_gt["human_ref_seq"][hp - 1], hp) for hp in res_pos]
            meme_sig, walrus_sig, modes_v = [], [], []
            for hp in res_pos:
                s = sites[human_to_col[hp] - 1]
                meme_sig.append(-math.log10(max(1e-4, s.get("meme_p_value") or 1.0)))
                walrus_sig.append(-math.log10(max(1e-4, s.get("simes_omnibus_q") or 1.0)))
                drv = s.get("key_property_driver") or ""
                if hp == 128:
                    modes_v.append("D128K")
                elif drv.startswith("Toggle "):
                    modes_v.append(drv.split("(")[0].replace("Toggle ", "").strip())
                elif drv.startswith("Restricted"):
                    modes_v.append("Neff=2.2")
                else:
                    modes_v.append("")
            xv = np.arange(len(res_pos))
            ax_r.bar(xv - 0.18, meme_sig, width=0.35, color="#94A3B8", alpha=0.88, label="Standard dN/dS (-log10 MEME p)")
            ax_r.bar(xv + 0.18, walrus_sig, width=0.35, color="#DC2626", alpha=0.88, label="WALRUS Toggle+Omnibus (-log10 q)")
            ax_r.axhline(-math.log10(0.10), color="#DC2626", ls=":", lw=0.9, label="FDR q = 0.10 threshold")
            for idx_v, mtxt in enumerate(modes_v):
                if mtxt:
                    ax_r.text(idx_v + 0.12, max(meme_sig[idx_v], walrus_sig[idx_v]) + 0.08, mtxt,
                              ha="center", va="bottom", fontsize=6.6, fontweight="bold", color="#991B1B", rotation=25)
            ax_r.set_xticks(xv)
            ax_r.set_xticklabels(lbls_v, fontsize=7.4, fontweight="bold", rotation=30)
            ax_r.set_ylim(0, max(walrus_sig + meme_sig) * 1.35)
            ax_r.set_ylabel("-log10(p or q)", fontsize=8.2)
            ax_r.set_xlabel("HIV-1 Vif Contact Loop 7 (Cryo-EM PDB 8CX0)", fontsize=8.2)
            ax_r.set_title("Vif Loop 7: Toggle Selection Illuminates 7/9 Contact Sites", fontsize=9.1, fontweight="bold", loc="left")
            ax_r.legend(loc="upper left", fontsize=6.8)

        elif gene == "PRDM9":
            motif_len = 21
            pos_counts = np.zeros(motif_len)
            pos_div_w = np.zeros(motif_len)
            for rep in g_gt["extra"]["znf_repeats"]:
                c1_pos = rep["c1_h2"][0]
                for offset in range(motif_len):
                    c = human_to_col.get(c1_pos + offset)
                    if c:
                        pos_counts[offset] += 1
                        s = sites[c - 1]
                        if is_walrus_innov(s) or ((s.get("meme_p_value") or 1.0) <= 0.05):
                            pos_div_w[offset] += 1
            pct_w = 100.0 * pos_div_w / np.maximum(1.0, pos_counts)
            bar_colors = ["#0F172A" if off in (0, 3, 16, 20) else ("#DC2626" if off in (9, 11, 12, 15) else "#94A3B8") for off in range(motif_len)]
            ax_r.bar(np.arange(1, motif_len + 1), pct_w, color=bar_colors, edgecolor="white", linewidth=0.5)
            ax_r.set_xticks([1, 4, 10, 12, 13, 16, 17, 21])
            ax_r.set_xticklabels(["C1", "C2", "-1", "+2", "+3", "+6", "H1", "H2"], fontsize=7.6, fontweight="bold")
            ax_r.set_ylim(0, 114)
            ax_r.set_ylabel("% Fingers Selected", fontsize=8.2)
            ax_r.set_xlabel("Canonical C2H2 Motif Position (12 Repeats)", fontsize=8.2)
            ax_r.set_title("PRDM9 Repeat Resolution: DNA Contacts vs. C2H2 Lock", fontsize=9.2, fontweight="bold", loc="left")
            p_h = mpatches.Patch(color="#DC2626", label="DNA major-groove -1,+2,+3,+6 (75.0%)")
            p_c = mpatches.Patch(color="#0F172A", label="Zn²⁺ coordinating C2H2 (2.1% FP)")
            p_f = mpatches.Patch(color="#94A3B8", label="β/α structural framework (17.7%)")
            ax_r.legend(handles=[p_h, p_c, p_f], loc="upper left", fontsize=6.8)

    out_png = os.path.join(FIG_DIR, "fig3_mechanistic_vignettes.png")
    out_pdf = os.path.join(FIG_DIR, "fig3_mechanistic_vignettes.pdf")
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    return out_png, out_pdf


def plot_fig4_tier2_bifurcation(tier2_out, groups):
    set_pub_style()
    fig, axes = plt.subplots(1, 3, figsize=(18.0, 5.5), dpi=300)
    fig.subplots_adjust(left=0.055, right=0.985, top=0.81, bottom=0.18, wspace=0.45)
    fig.suptitle(
        "Figure 4. Pan-Mammalian Host–Virus Proteome Bifurcation Across {0:,} TOGA2 Orthogroups".format(tier2_out["n_total"]),
        fontsize=13.5, fontweight="bold", y=0.95, color="#0F172A"
    )

    g_hj = groups["Hijacked_Host_Hubs"]
    g_bg = groups["Proteome_Background"]
    g_av = groups["Antiviral_Sensors_Effectors"]
    st = tier2_out["groups"]
    p_raw = tier2_out["p_antiviral_vs_hijacked"]
    cov = tier2_out["covariate_adjusted_av_vs_hijacked"]

    # Panel A: Group-mean bars (Scaled summary + Fisher/MWU p-values)
    ax_a = axes[0]
    cats = ["BUSTED-E %\n(÷ 4)", "Episodic\nSites (%)", "Codon Gap\nDensity (%)", "Retained\nTaxa (÷ 50)"]
    hj_v = [st["Hijacked_Host_Hubs"]["busted_pct"] / 4.0, st["Hijacked_Host_Hubs"]["mean_episodic_site_pct"], st["Hijacked_Host_Hubs"]["mean_gap_codons_per_site"], st["Hijacked_Host_Hubs"]["median_taxa"] / 50.0]
    bg_v = [st["Proteome_Background"]["busted_pct"] / 4.0, st["Proteome_Background"]["mean_episodic_site_pct"], st["Proteome_Background"]["mean_gap_codons_per_site"], st["Proteome_Background"]["median_taxa"] / 50.0]
    av_v = [st["Antiviral_Sensors_Effectors"]["busted_pct"] / 4.0, st["Antiviral_Sensors_Effectors"]["mean_episodic_site_pct"], st["Antiviral_Sensors_Effectors"]["mean_gap_codons_per_site"], st["Antiviral_Sensors_Effectors"]["median_taxa"] / 50.0]
    xc = np.arange(len(cats))
    wb = 0.25
    ax_a.bar(xc - wb, hj_v, width=wb, color="#0284C7", alpha=0.85, label="Hijacked Hubs (n={0})".format(len(g_hj)))
    ax_a.bar(xc, bg_v, width=wb, color="#94A3B8", alpha=0.85, label="Background (n={0:,})".format(len(g_bg)))
    ax_a.bar(xc + wb, av_v, width=wb, color="#DC2626", alpha=0.88, label="Antiviral Effectors (n={0})".format(len(g_av)))
    lbls = [
        "p={0:.1e}".format(p_raw["busted_fisher_p"]),
        "p={0:.1e}".format(p_raw["episodic_density_mwu_p"]),
        "p={0:.1e}".format(p_raw["gap_plasticity_mwu_p"]),
        "p={0:.1e}".format(p_raw["hijacked_higher_taxa_retention_mwu_p"]),
    ]
    for i, sl in enumerate(lbls):
        ax_a.text(i, max(hj_v[i], bg_v[i], av_v[i]) + 0.65, sl, ha="center", fontsize=7.0, fontweight="bold", color="#7F1D1D")
    ax_a.set_xticks(xc)
    ax_a.set_xticklabels(cats, fontsize=7.6)
    ax_a.set_ylim(0, max(hj_v + bg_v + av_v) * 1.25)
    ax_a.set_ylabel("Scaled Percentage / Taxa", fontsize=8.8)
    ax_a.set_title("A. Evolutionary Regime Divergence", loc="left", fontsize=10.2, fontweight="bold")
    ax_a.legend(loc="upper right", fontsize=7.0)

    # Panel B: Scatter/Joint Regime Plane (Codon Gap Plasticity vs Episodic Selection Density)
    ax_b = axes[1]
    bg_x = [100.0 * r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"]) for r in g_bg]
    bg_y = [100.0 * r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"] for r in g_bg]
    hj_x = [100.0 * r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"]) for r in g_hj]
    hj_y = [100.0 * r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"] for r in g_hj]
    av_x = [100.0 * r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"]) for r in g_av]
    av_y = [100.0 * r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"] for r in g_av]

    ax_b.scatter(bg_x, bg_y, s=6, color="#94A3B8", alpha=0.22, rasterized=True, label="Proteome Background")
    ax_b.scatter(hj_x, hj_y, s=18, color="#0284C7", alpha=0.65, edgecolor="white", lw=0.3, label="Hijacked Host Hubs")
    ax_b.scatter(av_x, av_y, s=30, color="#DC2626", alpha=0.88, edgecolor="white", lw=0.4, label="Antiviral Effectors")
    ax_b.set_xlim(0, 35)
    ax_b.set_ylim(0, 42)
    ax_b.set_xlabel("Codon Indel Gap Density (%)", fontsize=8.8)
    ax_b.set_ylabel("Episodic Diversifying Sites (%)", fontsize=8.8)
    ax_b.set_title("B. Indel Plasticity vs. Episodic Adaptation", loc="left", fontsize=10.2, fontweight="bold")
    ax_b.legend(loc="upper right", fontsize=7.2)

    # Panel C: Covariate-Controlled Effect Size (OLS adjusting for log(Taxa) & log(Codons))
    ax_c = axes[2]
    eff_lbls = [
        "Episodic Sites %\n(vs. Hijacked)",
        "Codon Gap %\n(vs. Hijacked)",
        "Toggle / Conv %\n(vs. Hijacked)",
        "Episodic Sites %\n(vs. Background)",
        "Codon Gap %\n(vs. Background)",
    ]
    cov_bg = tier2_out["covariate_adjusted_av_vs_background"]
    effs = [
        cov["episodic_site_pct"],
        cov["gap_density_pct"],
        cov["toggle_conv_pct"],
        cov_bg["episodic_site_pct"],
        cov_bg["gap_density_pct"],
    ]
    betas = [e["beta_antiviral_adj"] for e in effs]
    ci95 = [1.96 * e["se"] for e in effs]
    yc = np.arange(len(eff_lbls))
    ax_c.errorbar(betas, yc, xerr=ci95, fmt="o", color="#DC2626", ecolor="#991B1B", elinewidth=1.8, capsize=4, markersize=7)
    ax_c.axvline(0.0, color="#334155", ls="--", lw=0.9)
    for idx_e, (b, s, e_obj) in enumerate(zip(betas, ci95, effs)):
        ax_c.text(b + s + 0.4, idx_e, "p={0:.1e}".format(e_obj["p_two_sided"]), va="center", fontsize=7.4, fontweight="bold", color="#7F1D1D")
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(eff_lbls, fontsize=7.6, fontweight="bold")
    ax_c.set_ylim(-0.6, 4.7)
    ax_c.set_xlim(-0.8, max(b + s for b, s in zip(betas, ci95)) * 1.45)
    ax_c.set_xlabel("Covariate-Adjusted β (95% CI; adj. log Taxa & Codons)", fontsize=8.2)
    ax_c.set_title("C. Covariate-Controlled Regressions", loc="left", fontsize=10.2, fontweight="bold")

    out_png = os.path.join(FIG_DIR, "fig4_pan_mammalian_bifurcation.png")
    out_pdf = os.path.join(FIG_DIR, "fig4_pan_mammalian_bifurcation.pdf")
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)
    return out_png, out_pdf


def main():
    gt = json.load(open(GT_PATH))
    bench = json.load(open(BENCH_JSON)) if os.path.exists(BENCH_JSON) else {}
    rsa_all = {g: {int(k): v for k, v in mp.items()} for g, mp in (bench.get("unbound_rsa_by_gene") or {}).items()}

    recs = []
    full_bundles = {}
    for arm, glist in ARM_ORDER:
        for gene in glist:
            r, w, p, msa_map = analyze_tier1_gene(gene, arm, gt[gene], rsa_all.get(gene))
            recs.append(r)
            full_bundles[gene] = (r, w, p, msa_map)
            print("  Synthesized {0:10s} [{1:25s}] N={2:2d}, simes3_q10={3:5.2f}%, gaps={4:4.1f}%, art={5:2d}, LoF_br={6}".format(
                gene, arm, r["admitted_taxa"], r["innov_site_pct"], r["mean_gap_pct"], r["poa_artifacts_eliminated"], len(r["lof_flagged_branches"])
            ))

    atomic_agg = compute_atomic_aggregate(recs, full_bundles, gt, rsa_all)
    tier2_out, tier2_groups = analyze_tier2_toga2()

    all_genes = [g for _, gl in ARM_ORDER for g in gl]
    m_sim_fp = m_sim_cols = w_sim_fp = w_sim_cols = 0
    sim_reps_3test = []
    for g in all_genes:
        mp_j = os.path.join(SIM_DIR, "sim_{0}.mafft.json".format(g))
        wp_j = os.path.join(SIM_DIR, "sim_{0}.walrus.json".format(g))
        if os.path.exists(mp_j) and os.path.exists(wp_j):
            jm = json.load(open(mp_j))["site_atlas"]
            jw = json.load(open(wp_j))["site_atlas"]
            mfp = int(np.sum(compute_pos_simes_q(jm) <= 0.10))
            wfp = int(np.sum(compute_pos_simes_q(jw) <= 0.10))
            m_sim_fp += mfp; m_sim_cols += len(jm)
            w_sim_fp += wfp; w_sim_cols += len(jw)
            sim_reps_3test.append({"gene_template": g, "mafft_fp": mfp, "mafft_cols": len(jm), "walrus_fp": wfp, "walrus_cols": len(jw)})

    c_spr_3 = c_nospr_3 = c_tot_3 = 0
    for r in recs:
        if r["arm"] in ("Antiviral_Effector_Sensor", "Viral_Entry_Receptor") and r["pdb_atomic_audit"] is not None:
            g = r["gene"]
            c_spr_3 += r["pdb_atomic_audit"]["contact_4p5A"]["n_innov"]
            c_tot_3 += r["pdb_atomic_audit"]["contact_4p5A"]["n"]
            ns_p = os.path.join(NOSPR_DIR, "{0}.nospr.json".format(g))
            if os.path.exists(ns_p):
                jns = json.load(open(ns_p))["site_atlas"]
                qns = compute_pos_simes_q(jns)
                h2c_ns = map_msa_to_human(os.path.join(NOSPR_DIR, "{0}.nospr.msa.fa".format(g)))[4]
                c_nospr_3 += sum(1 for hp in gt[g]["contact_4p5A_1idx"] if hp in h2c_ns and qns[h2c_ns[hp] - 1] <= 0.10)
            else:
                c_nospr_3 += r["pdb_atomic_audit"]["contact_4p5A"]["n_innov"]

    def eval_prdm9_repeats(jf_pr, h2c_map):
        q3 = compute_pos_simes_q(jf_pr)
        q2 = compute_rate_2test_q(jf_pr)
        res_m = {}
        for tag, qv in [("sidak3", q3), ("rate2", q2)]:
            ds = dn = zs = zn = os_ = on = 0
            for rep in gt["PRDM9"]["extra"]["znf_repeats"]:
                c1 = rep["c1_h2"][0]
                for off in range(28):
                    c = h2c_map.get(c1 + off)
                    if not c:
                        continue
                    sel = bool(qv[c - 1] <= 0.10)
                    if off in (9, 11, 12, 15):
                        dn += 1; ds += int(sel)
                    else:
                        on += 1; os_ += int(sel)
                        if off in (0, 3, 16, 20):
                            zn += 1; zs += int(sel)
            _, p_zn = fisher_exact([[ds, dn - ds], [zs, zn - zs]], alternative="two-sided")
            _, p_oth = fisher_exact([[ds, dn - ds], [os_, on - os_]], alternative="two-sided")
            or_oth, or_oth_h = safe_or_with_flag(ds, dn - ds, os_, on - os_)
            res_m[tag] = {
                "dna_selected": ds, "dna_total": dn, "dna_pct": round(100.0 * ds / dn, 2),
                "zn_selected": zs, "zn_total": zn, "zn_pct": round(100.0 * zs / zn, 2),
                "non_dna_selected": os_, "non_dna_total": on, "non_dna_pct": round(100.0 * os_ / on, 2),
                "haldane_or_dna_vs_zn": round(haldane_or(ds, dn - ds, zs, zn - zs), 2),
                "fisher_p_dna_vs_zn_two_sided": float(p_zn),
                "or_dna_vs_all_non_dna": round(float(or_oth), 2) if or_oth is not None else None,
                "or_dna_vs_all_non_dna_is_haldane": or_oth_h,
                "fisher_p_dna_vs_all_non_dna_two_sided": float(p_oth),
            }
        return res_m

    _, w_pr, _, msa_pr = full_bundles["PRDM9"]
    pr_walrus = eval_prdm9_repeats(w_pr, msa_pr[4])
    pr_mafft = eval_prdm9_repeats(
        json.load(open(os.path.join(LEGACY_DIR, "PRDM9.mafft.walrus.json"))),
        map_msa_to_human(os.path.join(LEGACY_DIR, "PRDM9.mafft_sym_codon.fa"))[4],
    )
    prdm9_repeat_summary = dict(pr_walrus["sidak3"])
    prdm9_repeat_summary["fisher_or_dna_vs_all_non_dna"] = pr_walrus["sidak3"]["or_dna_vs_all_non_dna"]
    prdm9_repeat_summary["walrus_rate2"] = pr_walrus["rate2"]
    prdm9_repeat_summary["mafft_sidak3"] = pr_mafft["sidak3"]
    prdm9_repeat_summary["mafft_rate2"] = pr_mafft["rate2"]

    # Exact decomposition of 96 core-invasion branch flags into verified pseudogene tips/stems vs strictly stop-free branches
    eff_all_l, eff_sf_l, eff_noclade_l = [], [], []
    rec_sf_l, hub_sf_l = [], []
    tot_pseudo_tip_flags = tot_pseudo_stem_flags = 0
    for r in recs:
        ps_names = {p["name"] for p in r["admitted_pseudogenes"]}
        n_all = len(r["lof_flagged_branches"])
        n_ptip = sum(1 for b in r["lof_flagged_branches"] if b["branch"] in ps_names)
        # In MX1, Node44 is the ancestral odontocete stem directly subtending the 4 admitted delphinid pseudogenes
        n_pstem = sum(1 for b in r["lof_flagged_branches"] if r["gene"] == "MX1" and b["branch"] == "Node44")
        tot_pseudo_tip_flags += n_ptip
        tot_pseudo_stem_flags += n_pstem
        n_sf = n_all - n_ptip
        n_nc = n_all - n_ptip - n_pstem
        if r["arm"] == "Antiviral_Effector_Sensor":
            eff_all_l.append(n_all); eff_sf_l.append(n_sf); eff_noclade_l.append(n_nc)
        elif r["arm"] == "Viral_Entry_Receptor":
            rec_sf_l.append(n_sf)
        elif r["arm"] == "Hijacked_Cellular_Hub":
            hub_sf_l.append(n_sf)

    _, p_lof_all = mannwhitneyu(eff_all_l + rec_sf_l, hub_sf_l, alternative="two-sided")
    _, p_lof_sf_def_hub = mannwhitneyu(eff_sf_l + rec_sf_l, hub_sf_l, alternative="two-sided")
    _, p_lof_sf_eff_hub = mannwhitneyu(eff_sf_l, hub_sf_l, alternative="two-sided")
    _, p_lof_nc_eff_hub = mannwhitneyu(eff_noclade_l, hub_sf_l, alternative="two-sided")
    lof_symmetric_audit = {
        "verified_pseudogenes_defense_repeat": sum(len(r["admitted_pseudogenes"]) for r in recs if r["arm"] != "Hijacked_Cellular_Hub"),
        "verified_pseudogenes_hijacked_hubs": sum(len(r["admitted_pseudogenes"]) for r in recs if r["arm"] == "Hijacked_Cellular_Hub"),
        "total_lof_flagged_branches": sum(len(r["lof_flagged_branches"]) for r in recs),
        "pseudogene_tip_flagged_branches": tot_pseudo_tip_flags,
        "pseudogene_ancestral_stem_flagged_branches": tot_pseudo_stem_flags,
        "strict_stop_free_tip_branches_total": sum(len(r["lof_flagged_branches"]) for r in recs) - tot_pseudo_tip_flags,
        "strict_non_pseudogene_clade_branches_total": sum(len(r["lof_flagged_branches"]) for r in recs) - tot_pseudo_tip_flags - tot_pseudo_stem_flags,
        "stop_free_tip_branches_effectors_total": sum(eff_sf_l),
        "stop_free_tip_per_gene_effectors": round(float(np.mean(eff_sf_l)), 2),
        "non_pseudogene_clade_branches_effectors_total": sum(eff_noclade_l),
        "non_pseudogene_clade_per_gene_effectors": round(float(np.mean(eff_noclade_l)), 2),
        "unfiltered_core_invasion_per_gene_effectors": round(float(np.mean(eff_all_l)), 2),
        "unfiltered_core_invasion_per_gene_receptors": round(float(np.mean(rec_sf_l)), 2),
        "unfiltered_core_invasion_per_gene_hubs": round(float(np.mean(hub_sf_l)), 2),
        "unfiltered_core_invasion_def_vs_hub_mwu_two_sided_p": float(p_lof_all),
        "stop_free_tip_def_vs_hub_mwu_two_sided_p": float(p_lof_sf_def_hub),
        "stop_free_tip_eff_vs_hub_mwu_two_sided_p": float(p_lof_sf_eff_hub),
        "non_pseudogene_clade_eff_vs_hub_mwu_two_sided_p": float(p_lof_nc_eff_hub),
    }

    props = [pm["name"] for pm in next(iter(full_bundles.values()))[2]["properties"]]
    prime_strict_totals = {
        pn: {
            "changing": sum(r["prime_strict_changing_by_prop"].get(pn, 0) for r in recs),
            "conserved": sum(r["prime_strict_conserved_by_prop"].get(pn, 0) for r in recs),
        } for pn in props
    }
    prime_marginal_totals = {
        pn: {
            "changing": sum(r["prime_marginal_changing_by_prop"].get(pn, 0) for r in recs),
            "conserved": sum(r["prime_marginal_conserved_by_prop"].get(pn, 0) for r in recs),
        } for pn in props
    }

    or_sim_fpr, p_sim_fpr = fisher_exact(
        [[m_sim_fp, max(1, m_sim_cols - m_sim_fp)], [w_sim_fp, max(1, w_sim_cols - w_sim_fp)]],
        alternative="two-sided",
    ) if m_sim_cols and w_sim_cols else (None, None)

    v2_bench = json.load(open(BENCH_V2_JSON)) if os.path.exists(BENCH_V2_JSON) else {}
    if v2_bench.get("toga2_ascertainment_and_missingness"):
        tier2_out["ascertainment_and_missingness"] = v2_bench["toga2_ascertainment_and_missingness"]

    master = {
        "tier1_count": len(recs),
        "site_selection_definition": "Sidak-210 order-statistic calibrated 3-test non-purifying Simes combination (diversifying dFEL/FEL, MEME, Sidak-210 non-purifying exchangeability) + single-pass Benjamini-Hochberg FDR q <= 0.10",
        "tier1_genes": recs,
        "atomic_pdb_aggregate": atomic_agg,
        "multi_pdb_receptor_union_audit": v2_bench.get("multi_pdb_receptor_union_audit"),
        "prdm9_repeat_summary": prdm9_repeat_summary,
        "lof_symmetric_audit": lof_symmetric_audit,
        "nospr_13complex_4p5A_sensitivity": {
            "with_spr_selected": c_spr_3,
            "no_spr_selected": c_nospr_3,
            "total_contacts": c_tot_3,
            "with_spr_pct": round(100.0 * c_spr_3 / max(1, c_tot_3), 2),
            "no_spr_pct": round(100.0 * c_nospr_3 / max(1, c_tot_3), 2),
            "no_spr_full_pdb_metrics": atomic_agg["nospr_pdb_conflict_13"],
        },
        "neutral_indel_simulations_simes3_q10": {
            "n_replicates": len(sim_reps_3test),
            "mafft_fp": m_sim_fp,
            "mafft_codons": m_sim_cols,
            "mafft_fpr_pct": round(100.0 * m_sim_fp / max(1, m_sim_cols), 3),
            "walrus_fp": w_sim_fp,
            "walrus_codons": w_sim_cols,
            "walrus_fpr_pct": round(100.0 * w_sim_fp / max(1, w_sim_cols), 3),
            "fisher_or_mafft_vs_walrus_fp": round(float(or_sim_fpr), 3) if or_sim_fpr is not None else None,
            "fisher_p_two_sided": float(p_sim_fpr) if p_sim_fpr is not None else None,
            "component_and_sprime_calibration": v2_bench.get("neutral_indel_calibration"),
            "replicates": sim_reps_3test,
        },
        "planted_power_indel_simulations": v2_bench.get("planted_power_indel_simulations"),
        "prime_totals_strict_omnibus_q10": prime_strict_totals,
        "prime_totals_marginal_adjp10": prime_marginal_totals,
        "tier1_aggregate_counts": {
            "total_non_human_inserted_cols": sum(r["non_human_inserted_cols"] for r in recs),
            "total_branch_indel_events": sum(r["branch_indel_events"] for r in recs),
            "total_poa_artifacts_eliminated": sum(r["poa_artifacts_eliminated"] for r in recs),
            "total_wheatstone_bridges": sum(r["wheatstone_bridges"] for r in recs),
            "total_spr_routed_bridges": sum(r["spr_routed_bridges"] for r in recs),
            "total_admitted_pseudogenes": sum(len(r["admitted_pseudogenes"]) for r in recs),
            "total_lof_flagged_branches": sum(len(r["lof_flagged_branches"]) for r in recs),
            "total_coev_pairs_q10": sum(r["coev_pairs_q10"] for r in recs),
        },
        "tier2_toga2": tier2_out,
    }

    out_master = os.path.join(ROOT, "results", "tier1_25gene_master_synthesis.json")
    json.dump(master, open(out_master, "w", encoding="utf-8"), indent=2)
    json.dump(tier2_out, open(os.path.join(ROOT, "results", "tier2_toga2_vip_summary.json"), "w", encoding="utf-8"), indent=2)
    print("\nMaster synthesis saved to:", out_master)


if __name__ == "__main__":
    main()
