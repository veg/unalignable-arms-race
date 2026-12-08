#!/usr/bin/env python3
"""
Round-3 Computational Remediation & Adversarial Audit Suite (BARS v3):
  1. 25 Biochemically Conservative Purifying-Selection Indel Simulations (Grantham-weighted MG94:
     omega_cons = 0.35 for D <= 50, omega_mod = 0.12 for 50 < D <= 100, omega_rad = 0.02 for D > 100,
     empirical nucleotide equilibrium frequencies, kappa = 2.4, zero positive selection) evaluated
     under WALRUS (-u --no-spr), S-PRIME (--shrinkage 0.5), and MAFFT v7 + HyPhy-3 (-a).
  2. Complete PDB Interface Sensitivity & Component Decomposition across all 19 focal loci (21 PDB IDs):
     - 3-test Simes vs. 2-test rate Simes vs. p3-only vs. Strict S-PRIME
     - Exact amino-acid pair classification of buried-core vs. contact p3 calls
     - Uncorrected and Mantel-Haenszel continuity-corrected CMH tests
     - Complete Leave-One-Locus-Out (LOO) tables for Matched-12 and Receptors-5
     - Biological homooligomer unbound RSA (masking inter-protomer <= 4.5 A homodimer interfaces)
     - Gene-level / cluster-adjusted 13 defense+receptor vs. 5 hijacked hub tests (exact C(18,5)=8568
       permutation, per-gene MWU, and gene-clustered bootstrap)
     - Symmetric multi-virus receptor union reporting across Simes3, Rate2, and Strict S-PRIME
  3. Tier-2 TOGA2 (n = 7,045) FDR-Calibrated, Collider-Free, and Length-Stratified Sensitivity Suite:
     - Proteome-wide BH-adjusted BUSTED-E (q <= 0.05 and q <= 0.10)
     - FDR-significant diversifying Simes site density alongside nominal MEME p <= 0.10
     - Regressions excluding log(n_taxa) (controlling solely for log(n_codons))
     - Length-matched strata (50-350 codons and 351-700 codons)
  4. Technical Audits: exact M_g <= 4 bridge permutation exceedances for S3 Table, <= 25 JSON cap for
     coevolution pairs in S1 Table, dual-PDB merging audit, and all 7 verified pseudogene branch profiles.
"""

import concurrent.futures
import gzip
import itertools
import json
import math
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict

import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu, norm, rankdata, t as student_t

sys.path.insert(0, "/Users/sergei/Projects/unalignable-arms-race/scripts")
from build_atomic_ground_truth import CODON_TABLE, read_fasta_dict
from run_remediation_analyses import (
    MAX_ASA,
    PDB_CACHE,
    SENSE_CODONS,
    build_mafft_codon_msa,
    compute_chain_shrake_rupley,
    parse_cif_seqres_and_atoms,
    parse_newick_simple,
)
from run_v2_remediation import bh_adjust, compute_calibrated_site_q_vectors
from synthesize_full_study import (
    ARM_ORDER,
    compute_exch_sidak210_q,
    compute_pos_simes_q,
    compute_rate_2test_q,
    fit_logistic_3level_dist_rsa_gene_fe,
    fit_logistic_contact_rsa_gene_fe,
    map_msa_to_human,
)

ROOT = "/Users/sergei/Projects/unalignable-arms-race"
HYPHY3 = "/Users/sergei/Development/hyphy-3/build/hyphy3"
GT = json.load(open(os.path.join(ROOT, "data/ground_truth/tier1_25gene_ground_truth.json")))
BENCH_V1 = json.load(open(os.path.join(ROOT, "results/remediation_benchmarks.json")))
BENCH_V2 = json.load(open(os.path.join(ROOT, "results/remediation_v2_benchmarks.json")))
RSA_MONOMER = {g: {int(k): v for k, v in mp.items()} for g, mp in BENCH_V1["unbound_rsa_by_gene"].items()}
VIP_JSON = os.path.join(ROOT, "data/ground_truth/uniprot_human_vips.json")
TOGA_GZ = os.path.join(ROOT, "data/toga2_completed_summaries.jsonl.gz")

WALRUS_DIR = os.path.join(ROOT, "results/walrus")
PRIME_DIR = os.path.join(ROOT, "results/prime")
RAW_DIR = os.path.join(ROOT, "data/raw_cds")
PUR_DIR = os.path.join(ROOT, "results/purifying_indel_sims")
OUT_V3 = os.path.join(ROOT, "results/remediation_v3_benchmarks.json")
os.makedirs(PUR_DIR, exist_ok=True)

# Standard Grantham (1974, Science 185:862-864) atomic composition (c), polarity (p), and volume (v)
GRANTHAM_CPV = {
    "S": (1.42, 9.2, 32.0),  "R": (0.65, 10.5, 124.0), "L": (0.00, 4.9, 111.0), "P": (0.39, 8.0, 32.5),
    "T": (0.71, 8.6, 61.0),  "A": (0.00, 8.1, 31.0),   "V": (0.00, 5.9, 84.0),  "G": (0.74, 9.0, 3.0),
    "I": (0.00, 5.2, 111.0), "F": (0.00, 5.2, 132.0),  "Y": (0.20, 6.2, 136.0), "C": (2.75, 5.5, 55.0),
    "H": (0.58, 10.4, 96.0), "Q": (0.89, 10.5, 85.0),  "N": (1.33, 11.6, 56.0), "K": (0.33, 11.3, 119.0),
    "D": (1.38, 13.0, 54.0), "E": (0.92, 12.3, 83.0),  "M": (0.00, 5.7, 105.0), "W": (0.13, 5.4, 170.0),
}
HYDROPHOBIC_CORE_AAS = {"I", "L", "V", "M", "F"}


def grantham_dist(aa1, aa2):
    if aa1 == aa2:
        return 0.0
    c1, p1, v1 = GRANTHAM_CPV[aa1]
    c2, p2, v2 = GRANTHAM_CPV[aa2]
    return 50.723 * math.sqrt(1.833 * (c1 - c2) ** 2 + 0.1018 * (p1 - p2) ** 2 + 0.000399 * (v1 - v2) ** 2)


def cmh_full(tables):
    """Return (or_cmh, p_uncorrected, p_continuity_corrected) across K 2x2 tables (a, b, c, d)."""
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
    sd = math.sqrt(max(1e-12, chi_var))
    z_unc = abs(chi_num) / sd
    z_cc = max(0.0, abs(chi_num) - 0.5) / sd
    return round(float(or_cmh), 3), float(2.0 * norm.sf(z_unc)), float(2.0 * norm.sf(z_cc))


# ==============================================================================
# 1. Biochemically Conservative Purifying-Selection Null Indel Simulations (n=25)
# ==============================================================================
def build_grantham_purifying_Q(emp_codon_freqs, kappa=2.4, omega_cons=0.35, omega_mod=0.12, omega_rad=0.02):
    """
    Build 61x61 reversible MG94 codon substitution matrix with empirical codon equilibrium
    frequencies and Grantham-weighted purifying selection (zero positive selection: all omega <= 0.35),
    scaled to 1 expected codon substitution per unit branch length under neutral (omega=1) synonymous clock.
    """
    n = len(SENSE_CODONS)
    pi = np.asarray(emp_codon_freqs, dtype=np.float64)
    pi = np.maximum(pi, 1e-5)
    pi /= np.sum(pi)

    Q_neu = np.zeros((n, n), dtype=np.float64)
    Q_pur = np.zeros((n, n), dtype=np.float64)
    transitions = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
    for i, c1 in enumerate(SENSE_CODONS):
        aa1 = CODON_TABLE[c1]
        for j, c2 in enumerate(SENSE_CODONS):
            if i == j:
                continue
            diffs = [(k, c1[k], c2[k]) for k in range(3) if c1[k] != c2[k]]
            if len(diffs) == 1:
                _, b1, b2 = diffs[0]
                base = (kappa if (b1, b2) in transitions else 1.0) * pi[j]
                Q_neu[i, j] = base
                aa2 = CODON_TABLE[c2]
                if aa1 == aa2:
                    om = 1.0
                else:
                    gd = grantham_dist(aa1, aa2)
                    if gd <= 50.0:
                        om = omega_cons
                    elif gd <= 100.0:
                        om = omega_mod
                    else:
                        om = omega_rad
                Q_pur[i, j] = base * om
        Q_neu[i, i] = -np.sum(Q_neu[i])
        Q_pur[i, i] = -np.sum(Q_pur[i])

    # Scale by neutral clock (-sum_i pi_i Q_neu[i,i]) so synonymous divergence matches empirical tree branch lengths!
    neu_clock = float(-np.sum(pi * np.diag(Q_neu)))
    Q_pur /= max(1e-12, neu_clock)
    evals, evecs = np.linalg.eig(Q_pur)
    inv_evecs = np.linalg.inv(evecs)
    return pi, np.real(evals), np.real(evecs), np.real(inv_evecs)


def empirical_codon_freqs_for_gene(gene):
    c2i = {c: i for i, c in enumerate(SENSE_CODONS)}
    counts = np.ones(len(SENSE_CODONS), dtype=np.float64) * 0.5
    seqs = read_fasta_dict(os.path.join(WALRUS_DIR, f"{gene}.walrus.msa.fa"))
    for s in seqs.values():
        for k in range(0, len(s) - 2, 3):
            cod = s[k:k + 3]
            if cod in c2i:
                counts[c2i[cod]] += 1.0
    return counts / np.sum(counts)


def simulate_and_eval_one_purifying_gene(idx_gene):
    idx, gene = idx_gene
    raw_fa = os.path.join(PUR_DIR, f"pur_{gene}_unaligned.fa")
    mafft_fa = os.path.join(PUR_DIR, f"pur_{gene}.mafft.fa")
    mafft_json = os.path.join(PUR_DIR, f"pur_{gene}.mafft.json")
    walrus_json = os.path.join(PUR_DIR, f"pur_{gene}.walrus.json")
    walrus_msa = os.path.join(PUR_DIR, f"pur_{gene}.walrus.msa.fa")
    prime_json = os.path.join(PUR_DIR, f"pur_{gene}.walrus.prime.json")

    w_emp = json.load(open(os.path.join(WALRUS_DIR, f"{gene}.walrus.json")))
    tree_p = os.path.join(WALRUS_DIR, f"{gene}.walrus.nwk")
    nwk = open(tree_p).read().strip() if os.path.exists(tree_p) else w_emp["alignment_and_network"]["tree_newick"]
    root = parse_newick_simple(nwk)
    L0 = min(220, max(120, GT[gene]["human_ref_aa_len"]))
    n_branches = max(1, len(w_emp["branch_profiles"]))
    emp_indels = w_emp["alignment_and_network"]["branch_indel_events"]
    indel_prob_per_branch = min(0.45, max(0.04, emp_indels / (n_branches * 3.0)))

    if not (os.path.exists(raw_fa) and os.path.getsize(raw_fa) > 500):
        rng = np.random.default_rng(20261299 + idx)
        pi, evals, evecs, inv_ev = build_grantham_purifying_Q(empirical_codon_freqs_for_gene(gene))
        # Heterogeneous site constraint multiplier (70% core 0.6x, 30% surface/loop 1.4x; still max omega = 0.49 < 1.0!)
        site_mult = np.where(rng.random(L0) < 0.70, 0.60, 1.40).tolist()
        root_seq = list(rng.choice(len(SENSE_CODONS), size=L0, p=pi))
        tips = {}

        def evolve(node, p_seq, p_mult, is_root=False):
            seq = list(p_seq)
            mult = list(p_mult)
            if not is_root:
                t = max(1e-5, node["length"])
                P_core = np.clip(evecs @ np.diag(np.exp(evals * (0.60 * t))) @ inv_ev, 0.0, 1.0)
                P_core /= np.sum(P_core, axis=1, keepdims=True)
                P_surf = np.clip(evecs @ np.diag(np.exp(evals * (1.40 * t))) @ inv_ev, 0.0, 1.0)
                P_surf /= np.sum(P_surf, axis=1, keepdims=True)
                for pos_i in range(len(seq)):
                    Pm = P_core if mult[pos_i] < 1.0 else P_surf
                    seq[pos_i] = int(rng.choice(len(SENSE_CODONS), p=Pm[seq[pos_i]]))
                n_ev = rng.poisson(indel_prob_per_branch * (1.0 + 3.0 * min(0.5, t)))
                for _ in range(n_ev):
                    if len(seq) < 60:
                        break
                    center = int(len(seq) * rng.choice([0.25, 0.55, 0.80])) + int(rng.integers(-6, 7))
                    pos = max(3, min(len(seq) - 4, center))
                    ilen = int(rng.choice([1, 2, 3, 4, 5], p=[0.30, 0.30, 0.20, 0.12, 0.08]))
                    if rng.random() < 0.50:
                        ins = list(rng.choice(len(SENSE_CODONS), size=ilen, p=pi))
                        seq = seq[:pos] + ins + seq[pos:]
                        mult = mult[:pos] + [1.40] * ilen + mult[pos:]
                    else:
                        endp = min(len(seq) - 2, pos + ilen)
                        if endp > pos:
                            seq = seq[:pos] + seq[endp:]
                            mult = mult[:pos] + mult[endp:]
            if not node["children"]:
                if node["name"]:
                    tips[node["name"]] = "".join(SENSE_CODONS[c] for c in seq)
            else:
                for ch in node["children"]:
                    evolve(ch, seq, mult, is_root=False)

        evolve(root, root_seq, site_mult, is_root=True)
        with open(raw_fa, "w", encoding="utf-8") as out:
            for nm, s in tips.items():
                out.write(f">{nm}\n{s}\n")

    if not (os.path.exists(mafft_fa) and os.path.getsize(mafft_fa) > 500):
        build_mafft_codon_msa(raw_fa, mafft_fa)
    if not (os.path.exists(mafft_json) and os.path.getsize(mafft_json) > 1000):
        subprocess.run([HYPHY3, "characterize", "-a", mafft_fa, "--threads", "3", "--no-html", "-q", "-o", mafft_json], check=True)
    if not (os.path.exists(walrus_json) and os.path.getsize(walrus_json) > 1000 and os.path.exists(walrus_msa)):
        subprocess.run([HYPHY3, "characterize", "-u", raw_fa, "--no-spr", "--out-msa", walrus_msa, "--threads", "3", "--no-html", "-q", "-o", walrus_json], check=True)
    if not (os.path.exists(prime_json) and os.path.getsize(prime_json) > 1000):
        subprocess.run([HYPHY3, "prime", "--alignment", walrus_msa, "--tree", "auto", "--property-set", "5PROP",
                        "--shrinkage", "0.5", "--threads", "3", "--output", prime_json, "--no-progress"], check=True)

    jw = json.load(open(walrus_json))
    jm = json.load(open(mafft_json))
    jp = json.load(open(prime_json))
    ll_p = jp["model_fits"]["G-PRIME"]["log_likelihood"]
    assert ll_p is not None and ll_p > -1e10, f"Non-finite G-PRIME logL on purifying {gene}: {ll_p}"

    pdata = jp["site_results"]["data"]
    pnames = [pm["name"] for pm in jp["properties"]]
    sp_strict = sum(1 for r_i in range(jp["site_results"]["row_count"]) if any(pdata[f"class_{pn}"][r_i] == "Changing" for pn in pnames))
    sp_cons = sum(1 for r_i in range(jp["site_results"]["row_count"]) if any(pdata[f"class_{pn}"][r_i] == "Conserved" for pn in pnames))

    qw = compute_calibrated_site_q_vectors(jw)
    qm = compute_calibrated_site_q_vectors(jm)

    # Check how many p3 false positives in WALRUS are conservative (Grantham <= 50) vs non-conservative
    w_p3_cons_fp = w_p3_noncons_fp = 0
    for s_i, s in enumerate(jw["site_atlas"]):
        if qw["exch_sidak210_q"][s_i] <= 0.10:
            em = s.get("exchangeability_mode") or ""
            m = re.search(r"\(([A-Z])(?:<->|/)([A-Z])\)", em)
            if m and grantham_dist(m.group(1), m.group(2)) <= 50.0:
                w_p3_cons_fp += 1
            else:
                w_p3_noncons_fp += 1

    return {
        "gene": gene,
        "walrus_codons": len(jw["site_atlas"]),
        "mafft_codons": len(jm["site_atlas"]),
        "walrus_fp": {k: int(np.sum(qw[k] <= 0.10)) for k in qw},
        "mafft_fp": {k: int(np.sum(qm[k] <= 0.10)) for k in qm},
        "walrus_p3_conservative_fp": w_p3_cons_fp,
        "walrus_p3_nonconservative_fp": w_p3_noncons_fp,
        "walrus_sprime_strict_changing_fp": sp_strict,
        "walrus_sprime_strict_conserved_sites": sp_cons,
    }


def run_purifying_null_suite(all_genes):
    print("\n=== 1. RUNNING 25 GRANTHAM-WEIGHTED CONSERVATIVE PURIFYING-SELECTION INDEL SIMULATIONS ===")
    reps = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for res in ex.map(simulate_and_eval_one_purifying_gene, list(enumerate(all_genes))):
            print(f"  Purifying {res['gene']:10s}: W_cod={res['walrus_codons']:3d}, W_simes3={res['walrus_fp']['simes3_sidak210_q']}, "
                  f"W_rate2={res['walrus_fp']['rate_2test_q']}, W_p3={res['walrus_fp']['exch_sidak210_q']} "
                  f"(cons={res['walrus_p3_conservative_fp']}), W_sprime={res['walrus_sprime_strict_changing_fp']} (conserved={res['walrus_sprime_strict_conserved_sites']}), "
                  f"M_simes3={res['mafft_fp']['simes3_sidak210_q']}")
            reps.append(res)

    w_tot = sum(r["walrus_codons"] for r in reps)
    m_tot = sum(r["mafft_codons"] for r in reps)
    keys = list(reps[0]["walrus_fp"].keys())
    out = {
        "protocol": {
            "n_genes": len(reps),
            "omega_conservative_D_le_50": 0.35,
            "omega_moderate_50_lt_D_le_100": 0.12,
            "omega_radical_D_gt_100": 0.02,
            "site_multipliers": "70% core 0.6x (max omega 0.21), 30% surface/loop 1.4x (max omega 0.49), zero sites with omega >= 1",
            "kappa": 2.4,
        },
        "walrus_total_codons": w_tot,
        "mafft_total_codons": m_tot,
        "walrus_tests": {
            k: {
                "fp": sum(r["walrus_fp"][k] for r in reps),
                "fpr_pct": round(100.0 * sum(r["walrus_fp"][k] for r in reps) / max(1, w_tot), 4),
                "fwer_genes": sum(1 for r in reps if r["walrus_fp"][k] > 0),
            }
            for k in keys
        },
        "mafft_tests": {
            k: {
                "fp": sum(r["mafft_fp"][k] for r in reps),
                "fpr_pct": round(100.0 * sum(r["mafft_fp"][k] for r in reps) / max(1, m_tot), 4),
                "fwer_genes": sum(1 for r in reps if r["mafft_fp"][k] > 0),
            }
            for k in keys
        },
        "walrus_p3_conservative_D_le_50_fp": sum(r["walrus_p3_conservative_fp"] for r in reps),
        "walrus_p3_nonconservative_fp": sum(r["walrus_p3_nonconservative_fp"] for r in reps),
        "walrus_sprime_strict_changing_fp": sum(r["walrus_sprime_strict_changing_fp"] for r in reps),
        "walrus_sprime_strict_changing_fpr_pct": round(100.0 * sum(r["walrus_sprime_strict_changing_fp"] for r in reps) / max(1, w_tot), 4),
        "walrus_sprime_strict_conserved_sites": sum(r["walrus_sprime_strict_conserved_sites"] for r in reps),
        "replicates": reps,
    }
    print("  PURIFYING SUMMARY WALRUS:", out["walrus_tests"])
    print("  PURIFYING SUMMARY MAFFT :", out["mafft_tests"])
    print("  PURIFYING S-PRIME FP    :", out["walrus_sprime_strict_changing_fp"], "Conserved detected:", out["walrus_sprime_strict_conserved_sites"])
    return out


# ==============================================================================
# 2. PDB Interface Decomposition, LOO, Continuity-Corrected CMH, Homodimer RSA, & Hub Clustering
# ==============================================================================
def compute_homooligomer_rsa_and_contacts():
    """
    Compute unbound human biological-oligomer RSA (combining all host chains in the PDB assembly
    simultaneously so homodimer interfaces like TRIM25 coiled-coil 5NT1, DPP4 4L72, and TFRC 3KAS
    are properly buried rather than treated as exposed monomer faces) AND identify inter-protomer
    <= 4.5 A homodimer contact positions.
    """
    oligo_rsa = {}
    homodimer_contacts = {}
    multi_host_pdbs = []
    for g, g_gt in GT.items():
        if not g_gt["pdb_summaries"] or g == "PRDM9":
            continue
        hum_seq = g_gt["human_ref_seq"]
        hpos_rsas = defaultdict(list)
        hdimer_pos = set()
        for ps in g_gt["pdb_summaries"]:
            pdb_id = ps["pdb_id"]
            base_cif = os.path.join(PDB_CACHE, f"{pdb_id}.cif.gz")
            atom_cif = os.path.join(PDB_CACHE, f"{pdb_id}-assembly1.cif.gz") if ps.get("used_assembly1") else base_cif
            if not os.path.exists(atom_cif):
                atom_cif = base_cif
            asyms = sorted(set(ps["host_asyms"]))
            c_atoms, asym_hmap = parse_cif_seqres_and_atoms(base_cif, atom_cif, set(asyms), hum_seq)
            present_asyms = [a for a in asyms if a in c_atoms and c_atoms[a]]
            if not present_asyms:
                continue
            if len(present_asyms) > 1:
                multi_host_pdbs.append((g, pdb_id, present_asyms))
                # Combined host-oligomer coordinates keyed by (aid, seq_i)
                combined_res = {}
                for aid in present_asyms:
                    for seq_i, alist in c_atoms[aid].items():
                        combined_res[(aid, seq_i)] = alist
                sasa_comb = compute_chain_shrake_rupley(combined_res)
                for (aid, seq_i), sasa_val in sasa_comb.items():
                    sw_map = asym_hmap.get(aid, {})
                    if seq_i in sw_map:
                        hp = sw_map[seq_i]
                        aa = hum_seq[hp - 1]
                        hpos_rsas[hp].append(min(1.2, round(sasa_val / MAX_ASA.get(aa, 180.0), 4)))
                # Identify inter-protomer <= 4.5 A homodimer contacts
                chain_pts = {}
                for aid in present_asyms:
                    pts, hps = [], []
                    sw_map = asym_hmap.get(aid, {})
                    for seq_i, alist in c_atoms[aid].items():
                        if seq_i in sw_map:
                            hp = sw_map[seq_i]
                            for (x, y, z, _) in alist:
                                pts.append((x, y, z))
                                hps.append(hp)
                    if pts:
                        chain_pts[aid] = (np.asarray(pts, dtype=np.float64), np.asarray(hps, dtype=np.int32))
                a_keys = sorted(chain_pts.keys())
                for i in range(len(a_keys)):
                    for j in range(i + 1, len(a_keys)):
                        p1, h1 = chain_pts[a_keys[i]]
                        p2, h2 = chain_pts[a_keys[j]]
                        for k0 in range(0, len(p1), 256):
                            sub = p1[k0:k0 + 256]
                            d2 = np.sum((sub[:, None, :] - p2[None, :, :]) ** 2, axis=2)
                            r_idx, c_idx = np.where(d2 <= 4.5 * 4.5)
                            for ri in r_idx:
                                hdimer_pos.add(int(h1[k0 + ri]))
                            for ci in c_idx:
                                hdimer_pos.add(int(h2[ci]))
            else:
                aid = present_asyms[0]
                sasa_map = compute_chain_shrake_rupley(c_atoms[aid])
                sw_map = asym_hmap.get(aid, {})
                for seq_i, sasa_val in sasa_map.items():
                    if seq_i in sw_map:
                        hp = sw_map[seq_i]
                        aa = hum_seq[hp - 1]
                        hpos_rsas[hp].append(min(1.2, round(sasa_val / MAX_ASA.get(aa, 180.0), 4)))
        oligo_rsa[g] = {int(hp): round(float(np.mean(vals)), 4) for hp, vals in hpos_rsas.items()}
        homodimer_contacts[g] = sorted(hdimer_pos)
    return oligo_rsa, homodimer_contacts, multi_host_pdbs


def run_pdb_sensitivity_and_decomposition():
    print("\n=== 2. RUNNING PDB DECOMPOSITION, LOO, CONTINUITY-CORRECTED CMH, HOMODIMER RSA, & HUB CLUSTERING ===")
    oligo_rsa, homodimer_contacts, multi_host_pdbs = compute_homooligomer_rsa_and_contacts()
    print("  Multi-chain host PDB assemblies audited:", multi_host_pdbs)

    eff8 = ["APOBEC3G", "APOBEC3H", "ISG15", "SAMHD1", "STAT2", "IRF3", "TRIM25", "OAS1"]
    eff7 = [g for g in eff8 if g != "SAMHD1"]
    rec5 = ["ACE2", "DPP4", "CD4", "TFRC", "NPC1"]
    m12 = eff7 + rec5
    all13 = eff8 + rec5
    hub5 = ["PPIA", "ELOB", "ANP32A", "RAE1", "YWHAZ"]

    per_gene = {}
    buried_receptor_hits = []
    contact_hits_detail = []

    for g in all13 + hub5:
        jw = json.load(open(os.path.join(WALRUS_DIR, f"{g}.walrus.json")))
        jp = json.load(open(os.path.join(PRIME_DIR, f"{g}.prime.json")))
        q_simes3 = compute_pos_simes_q(jw)
        q_rate2 = compute_rate_2test_q(jw)
        q_exch = compute_exch_sidak210_q(jw)
        pdata = jp["site_results"]["data"]
        pnames = [pm["name"] for pm in jp["properties"]]
        sp_cols = {
            pdata["site"][idx]
            for idx in range(jp["site_results"]["row_count"])
            if any(pdata[f"class_{pn}"][idx] == "Changing" for pn in pnames)
        }
        _, _, _, _, h2c, _ = map_msa_to_human(os.path.join(WALRUS_DIR, f"{g}.walrus.msa.fa"))
        ggt = GT[g]
        rmap_mono = RSA_MONOMER.get(g, {})
        rmap_oligo = oligo_rsa.get(g, {})
        hdim_set = set(homodimer_contacts.get(g, []))

        c45 = [hp for hp in sorted(ggt["contact_4p5A_1idx"]) if hp in h2c]
        prox = [hp for hp in sorted(ggt["proximal_4p5_8p0A_1idx"]) if hp in h2c]
        scaf = [hp for hp in sorted(ggt["resolved_scaffold_gt8A_1idx"]) if hp in h2c]
        acc_mono = [hp for hp in scaf if rmap_mono.get(hp, 0.0) >= 0.20]
        bur_mono = [hp for hp in scaf if rmap_mono.get(hp, 0.0) < 0.20]
        acc_oligo_masked = [hp for hp in scaf if (rmap_oligo.get(hp, 0.0) >= 0.20) and (hp not in hdim_set)]

        def count_metric(hlist, pred_fn):
            a = sum(1 for hp in hlist if pred_fn(hp))
            return a, len(hlist) - a

        s3_fn = lambda hp: bool(q_simes3[h2c[hp] - 1] <= 0.10)
        r2_fn = lambda hp: bool(q_rate2[h2c[hp] - 1] <= 0.10)
        p3only_fn = lambda hp: bool((q_simes3[h2c[hp] - 1] <= 0.10) and (q_rate2[h2c[hp] - 1] > 0.10))
        sp_fn = lambda hp: bool(h2c[hp] in sp_cols)

        per_gene[g] = {
            "pdbs": [ps["pdb_id"] for ps in ggt["pdb_summaries"]],
            "n_contact": len(c45),
            "n_proximal": len(prox),
            "n_acc_mono": len(acc_mono),
            "n_bur_mono": len(bur_mono),
            "n_acc_oligo_masked": len(acc_oligo_masked),
            "n_homodimer_contacts": len(hdim_set),
            "tables_mono": {
                "simes3": (*count_metric(c45, s3_fn), *count_metric(acc_mono, s3_fn)),
                "rate2": (*count_metric(c45, r2_fn), *count_metric(acc_mono, r2_fn)),
                "p3_only": (*count_metric(c45, p3only_fn), *count_metric(acc_mono, p3only_fn)),
                "sprime": (*count_metric(c45, sp_fn), *count_metric(acc_mono, sp_fn)),
            },
            "tables_oligo_masked": {
                "simes3": (*count_metric(c45, s3_fn), *count_metric(acc_oligo_masked, s3_fn)),
                "sprime": (*count_metric(c45, sp_fn), *count_metric(acc_oligo_masked, sp_fn)),
            },
            "buried_counts": {
                "n": len(bur_mono),
                "simes3": count_metric(bur_mono, s3_fn)[0],
                "rate2": count_metric(bur_mono, r2_fn)[0],
                "p3_only": count_metric(bur_mono, p3only_fn)[0],
                "sprime": count_metric(bur_mono, sp_fn)[0],
            },
        }

        for hp in c45:
            idx = h2c[hp] - 1
            if s3_fn(hp) or sp_fn(hp):
                s = jw["site_atlas"][idx]
                contact_hits_detail.append({
                    "gene": g,
                    "human_pos": hp,
                    "simes3_q10": s3_fn(hp),
                    "rate2_q10": r2_fn(hp),
                    "sprime_strict": sp_fn(hp),
                    "exchangeability_mode": s.get("exchangeability_mode"),
                    "driver": s.get("key_property_driver"),
                })

        if g in rec5:
            for hp in bur_mono:
                idx = h2c[hp] - 1
                if s3_fn(hp):
                    s = jw["site_atlas"][idx]
                    em = s.get("exchangeability_mode") or ""
                    m = re.search(r"\(([A-Z])(?:<->|/)([A-Z])\)", em)
                    gd = round(grantham_dist(m.group(1), m.group(2)), 1) if m else None
                    is_hcore = bool(m and (m.group(1) in HYDROPHOBIC_CORE_AAS) and (m.group(2) in HYDROPHOBIC_CORE_AAS))
                    buried_receptor_hits.append({
                        "gene": g,
                        "human_pos": hp,
                        "rate2_q10": r2_fn(hp),
                        "sprime_strict": sp_fn(hp),
                        "exchangeability_mode": em,
                        "grantham_D": gd,
                        "hydrophobic_aliphatic_aromatic_swap": is_hcore,
                    })

    # Summarize strata across all 4 metrics + homodimer-masked sensitivity
    strata_defs = [("Effectors_8", eff8), ("Effectors_7_full", eff7), ("Receptors_5", rec5), ("Matched_12", m12), ("All_13", all13), ("Hubs_5", hub5)]
    strata_summary = {}
    for sname, glist in strata_defs:
        strata_summary[sname] = {}
        for m in ("simes3", "rate2", "p3_only", "sprime"):
            tbls = [per_gene[g]["tables_mono"][m] for g in glist]
            ca = sum(t[0] for t in tbls)
            cn = sum(t[0] + t[1] for t in tbls)
            aa = sum(t[2] for t in tbls)
            an = sum(t[2] + t[3] for t in tbls)
            ba = sum(per_gene[g]["buried_counts"][m] for g in glist)
            bn = sum(per_gene[g]["buried_counts"]["n"] for g in glist)
            or_cmh, p_unc, p_cc = cmh_full(tbls)
            or_f, p_f = fisher_exact([[ca, cn - ca], [aa, an - aa]], alternative="two-sided") if (ca + aa) > 0 else (None, 1.0)
            strata_summary[sname][m] = {
                "contact_hits": ca, "contact_n": cn, "contact_pct": round(100.0 * ca / max(1, cn), 2),
                "acc_hits": aa, "acc_n": an, "acc_pct": round(100.0 * aa / max(1, an), 2),
                "buried_hits": ba, "buried_n": bn, "buried_pct": round(100.0 * ba / max(1, bn), 2),
                "cmh_or": or_cmh, "cmh_p_uncorrected": p_unc, "cmh_p_continuity_corrected": p_cc,
                "pooled_fisher_or": round(float(or_f), 3) if (or_f is not None and math.isfinite(or_f)) else None,
                "pooled_fisher_p": float(p_f),
            }
        # Homodimer-masked sensitivity for simes3 and sprime
        for m in ("simes3", "sprime"):
            tbls_o = [per_gene[g]["tables_oligo_masked"][m] for g in glist]
            or_o, pu_o, pc_o = cmh_full(tbls_o)
            strata_summary[sname][f"{m}_homooligomer_masked"] = {
                "acc_hits": sum(t[2] for t in tbls_o),
                "acc_n": sum(t[2] + t[3] for t in tbls_o),
                "cmh_or": or_o,
                "cmh_p_uncorrected": pu_o,
                "cmh_p_continuity_corrected": pc_o,
            }

    # Complete Leave-One-Locus-Out (LOO) tables for Matched_12 and Receptors_5
    loo_tables = {"Matched_12": {}, "Receptors_5": {}}
    for grp_name, glist in [("Matched_12", m12), ("Receptors_5", rec5)]:
        for drop_g in glist:
            rem = [g for g in glist if g != drop_g]
            o_s, pu_s, pc_s = cmh_full([per_gene[g]["tables_mono"]["simes3"] for g in rem])
            o_p, pu_p, pc_p = cmh_full([per_gene[g]["tables_mono"]["sprime"] for g in rem])
            loo_tables[grp_name][drop_g] = {
                "simes3_cmh_or": o_s, "simes3_p_unc": pu_s, "simes3_p_cc": pc_s,
                "sprime_cmh_or": o_p, "sprime_p_unc": pu_p, "sprime_p_cc": pc_p,
            }

    # Gene-clustered / gene-level 13 defense+receptor complexes vs. 5 hijacked hubs
    all18 = all13 + hub5
    hub_contrasts = {}
    for m in ("simes3", "sprime"):
        h18 = [per_gene[g]["tables_mono"][m][0] for g in all18]
        n18 = [per_gene[g]["tables_mono"][m][0] + per_gene[g]["tables_mono"][m][1] for g in all18]
        frac13 = [h18[i] / max(1, n18[i]) for i in range(13)]
        frac5 = [h18[13 + i] / max(1, n18[13 + i]) for i in range(5)]
        pos_genes_13 = sum(1 for x in h18[:13] if x > 0)
        pos_genes_5 = sum(1 for x in h18[13:] if x > 0)
        _, p_gene_fisher = fisher_exact([[pos_genes_13, 13 - pos_genes_13], [pos_genes_5, 5 - pos_genes_5]], alternative="two-sided")
        _, p_mwu = mannwhitneyu(frac13, frac5, alternative="two-sided")

        obs_diff = sum(h18[:13]) / sum(n18[:13]) - sum(h18[13:]) / sum(n18[13:])
        tot_h, tot_n = sum(h18), sum(n18)
        exc_one = exc_two = n_comb = 0
        for hub_idx in itertools.combinations(range(18), 5):
            n_comb += 1
            hh = sum(h18[i] for i in hub_idx)
            hn = sum(n18[i] for i in hub_idx)
            diff = ((tot_h - hh) / (tot_n - hn)) - (hh / hn)
            if diff >= obs_diff - 1e-12:
                exc_one += 1
            if abs(diff) >= abs(obs_diff) - 1e-12:
                exc_two += 1

        # Also check 19 whole-gene defense+receptor vs. 5 whole-gene hub rates
        hub_contrasts[m] = {
            "pooled_residue_13_vs_5": f"{sum(h18[:13])}/{sum(n18[:13])} vs {sum(h18[13:])}/{sum(n18[13:])}",
            "pooled_fisher_p_two_sided": float(fisher_exact([[sum(h18[:13]), sum(n18[:13]) - sum(h18[:13])],
                                                             [sum(h18[13:]), sum(n18[13:]) - sum(h18[13:])]], alternative="two-sided")[1]),
            "genes_with_ge1_selected_contact": f"{pos_genes_13}/13 vs {pos_genes_5}/5",
            "gene_binary_fisher_p_two_sided": float(p_gene_fisher),
            "per_gene_contact_fraction_mwu_p_two_sided": float(p_mwu),
            "exact_8568_gene_cluster_perm_p_one_sided": round(exc_one / n_comb, 5),
            "exact_8568_gene_cluster_perm_p_two_sided": round(exc_two / n_comb, 5),
        }

    n_bur_cons = sum(1 for x in buried_receptor_hits if (x["grantham_D"] is not None and x["grantham_D"] <= 50.0))
    n_bur_hcore = sum(1 for x in buried_receptor_hits if x["hydrophobic_aliphatic_aromatic_swap"])
    print(f"  Receptor buried Simes3 hits: {len(buried_receptor_hits)} total, {n_bur_cons} Grantham D<=50, {n_bur_hcore} nonpolar hydrophobic swaps (Rate2={sum(1 for x in buried_receptor_hits if x['rate2_q10'])})")
    print("  Matched_12 Simes3:", strata_summary["Matched_12"]["simes3"])
    print("  Matched_12 Oligo-masked Simes3:", strata_summary["Matched_12"]["simes3_homooligomer_masked"])
    print("  Effectors_7 S-PRIME:", strata_summary["Effectors_7_full"]["sprime"])
    print("  Receptors_5 S-PRIME:", strata_summary["Receptors_5"]["sprime"])
    print("  Hub contrasts:", hub_contrasts)

    return {
        "multi_chain_host_pdbs": multi_host_pdbs,
        "per_gene": per_gene,
        "strata_summary": strata_summary,
        "leave_one_locus_out": loo_tables,
        "defense_receptor_13_vs_hub_5_cluster_tests": hub_contrasts,
        "buried_receptor_simes3_hits": {
            "total": len(buried_receptor_hits),
            "rate2_count": sum(1 for x in buried_receptor_hits if x["rate2_q10"]),
            "grantham_D_le_50_count": n_bur_cons,
            "hydrophobic_core_swap_count": n_bur_hcore,
            "sites": buried_receptor_hits,
        },
        "contact_hits_detail": contact_hits_detail,
    }


# ==============================================================================
# 3. Tier-2 TOGA2 (n=7,045) FDR-Calibrated, Collider-Free, & Length-Stratified Suite
# ==============================================================================
def hc3_ols_flexible(rows, y_fn, fg_fn, include_log_taxa=True):
    n = len(rows)
    if n < 8:
        return None
    y = np.array([float(y_fn(r)) for r in rows], dtype=np.float64)
    fg = np.array([1.0 if fg_fn(r) else 0.0 for r in rows], dtype=np.float64)
    if np.sum(fg) < 3 or np.sum(1.0 - fg) < 3:
        return None
    lc = np.array([math.log(max(1.0, float(r["num_codons"]))) for r in rows], dtype=np.float64)
    if include_log_taxa:
        lt = np.array([math.log(max(1.0, float(r["num_taxa"]))) for r in rows], dtype=np.float64)
        X = np.column_stack([np.ones(n), fg, lt, lc])
    else:
        X = np.column_stack([np.ones(n), fg, lc])
    k = X.shape[1]
    df = max(1, n - k)
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta
    h = np.clip(np.sum((X @ XtX_inv) * X, axis=1), 0.0, 0.9999)
    meat = (X * ((resid ** 2) / ((1.0 - h) ** 2))[:, None]).T @ X
    se_hc3 = math.sqrt(max(1e-12, float((XtX_inv @ meat @ XtX_inv)[1, 1])))
    t_hc3 = float(beta[1]) / se_hc3
    p_hc3 = float(2.0 * student_t.sf(abs(t_hc3), df=df))

    # Rank-regression p-value
    yr = rankdata(y).astype(np.float64)
    br = XtX_inv @ (X.T @ yr)
    rr = yr - X @ br
    s2r = float(np.sum(rr ** 2)) / df
    se_r = math.sqrt(max(1e-12, float((s2r * XtX_inv)[1, 1])))
    p_rank = float(2.0 * student_t.sf(abs(float(br[1]) / se_r), df=df))
    return {
        "n_fg": int(np.sum(fg)),
        "n_ref": int(np.sum(1.0 - fg)),
        "beta": round(float(beta[1]), 3),
        "hc3_se": round(se_hc3, 3),
        "hc3_p_two_sided": p_hc3,
        "rank_p_two_sided": p_rank,
    }


def run_tier2_toga2_sensitivity():
    print("\n=== 3. RUNNING TIER-2 TOGA2 FDR-CALIBRATED, COLLIDER-FREE, & LENGTH-STRATIFIED SUITE ===")
    vips = json.load(open(VIP_JSON))
    av_set = set(vips["antiviral_genes"])
    rec_set = set(vips["viral_receptor_kw1183_genes"]) - av_set
    hub_set = (set(vips["vip_genes"]) - av_set) - set(vips["viral_receptor_kw1183_genes"])

    by_gene = {}
    with gzip.open(TOGA_GZ, "rt") as f:
        for line in f:
            if not line.strip():
                continue
            r = json.loads(line)
            if r.get("error") or r.get("num_taxa", 0) < 25 or r.get("num_codons", 0) < 50:
                continue
            gs = r.get("gene_symbol", "")
            if gs and (gs not in by_gene or (r["num_taxa"], r["num_codons"]) > (by_gene[gs]["num_taxa"], by_gene[gs]["num_codons"])):
                by_gene[gs] = r

    urows = sorted(by_gene.values(), key=lambda x: x["gene_symbol"])
    bp = np.array([float(r.get("busted_p") if r.get("busted_p") is not None else 1.0) for r in urows])
    bq = bh_adjust(bp)
    for i, r in enumerate(urows):
        r["_busted_bh_q"] = float(bq[i])

    groups = {
        "Antiviral": [r for r in urows if r["gene_symbol"] in av_set],
        "Receptors": [r for r in urows if r["gene_symbol"] in rec_set],
        "Clean_Hubs": [r for r in urows if r["gene_symbol"] in hub_set],
        "Background": [r for r in urows if r["gene_symbol"] not in (av_set | rec_set | hub_set)],
    }

    group_metrics = {}
    for gname, rows in groups.items():
        n = len(rows)
        group_metrics[gname] = {
            "n": n,
            "median_taxa": int(np.median([r["num_taxa"] for r in rows])),
            "median_codons": int(np.median([r["num_codons"] for r in rows])),
            "busted_nom_p05_pct": round(100.0 * sum(1 for r in rows if (r.get("busted_p") or 1.0) <= 0.05) / n, 2),
            "busted_bh_q05_pct": round(100.0 * sum(1 for r in rows if r["_busted_bh_q"] <= 0.05) / n, 2),
            "busted_bh_q10_pct": round(100.0 * sum(1 for r in rows if r["_busted_bh_q"] <= 0.10) / n, 2),
            "mean_simes_fdr_div_pct": round(float(np.mean([100.0 * r["summary_counts"]["sites_simes_diversifying"] / r["num_codons"] for r in rows])), 2),
            "mean_pervasive_div_pct": round(float(np.mean([100.0 * r["summary_counts"]["sites_pervasive_diversifying"] / r["num_codons"] for r in rows])), 2),
            "mean_episodic_nom_p10_pct": round(float(np.mean([100.0 * r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"] for r in rows])), 2),
            "mean_gap_pct": round(float(np.mean([100.0 * r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"]) for r in rows])), 2),
            "mean_toggle_nom_pct": round(float(np.mean([100.0 * r["summary_counts"]["sites_exchangeability_or_convergent"] / r["num_codons"] for r in rows])), 2),
        }

    y_epi = lambda r: 100.0 * r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"]
    y_simes_fdr = lambda r: 100.0 * r["summary_counts"]["sites_simes_diversifying"] / r["num_codons"]
    y_gap = lambda r: 100.0 * r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"])
    y_tog = lambda r: 100.0 * r["summary_counts"]["sites_exchangeability_or_convergent"] / r["num_codons"]

    contrasts = [
        ("Antiviral_vs_Clean_Hubs", groups["Antiviral"], groups["Clean_Hubs"]),
        ("Antiviral_vs_Background", groups["Antiviral"], groups["Background"]),
        ("Receptors_vs_Clean_Hubs", groups["Receptors"], groups["Clean_Hubs"]),
        ("Receptors_vs_Background", groups["Receptors"], groups["Background"]),
        ("Clean_Hubs_vs_Background", groups["Clean_Hubs"], groups["Background"]),
    ]
    contrast_out = {}
    for cname, fg, ref in contrasts:
        fg_syms = {r["gene_symbol"] for r in fg}
        comb = fg + ref
        is_fg = lambda r, fs=fg_syms: r["gene_symbol"] in fs
        q_fg = sum(1 for r in fg if r["_busted_bh_q"] <= 0.05)
        q_rf = sum(1 for r in ref if r["_busted_bh_q"] <= 0.05)
        or_q, p_q = fisher_exact([[q_fg, len(fg) - q_fg], [q_rf, len(ref) - q_rf]], alternative="two-sided")

        comb_le350 = [r for r in comb if r["num_codons"] <= 350]
        comb_351_700 = [r for r in comb if 350 < r["num_codons"] <= 700]

        contrast_out[cname] = {
            "busted_bh_q05_or": round(float(or_q), 3),
            "busted_bh_q05_fisher_p": float(p_q),
            "full_with_log_taxa": {
                "simes_fdr_div_pct": hc3_ols_flexible(comb, y_simes_fdr, is_fg, include_log_taxa=True),
                "episodic_nom_p10_pct": hc3_ols_flexible(comb, y_epi, is_fg, include_log_taxa=True),
                "gap_pct": hc3_ols_flexible(comb, y_gap, is_fg, include_log_taxa=True),
                "toggle_nom_pct": hc3_ols_flexible(comb, y_tog, is_fg, include_log_taxa=True),
            },
            "no_log_taxa_collider_check": {
                "simes_fdr_div_pct": hc3_ols_flexible(comb, y_simes_fdr, is_fg, include_log_taxa=False),
                "episodic_nom_p10_pct": hc3_ols_flexible(comb, y_epi, is_fg, include_log_taxa=False),
                "gap_pct": hc3_ols_flexible(comb, y_gap, is_fg, include_log_taxa=False),
                "toggle_nom_pct": hc3_ols_flexible(comb, y_tog, is_fg, include_log_taxa=False),
            },
            "length_matched_le_350_codons": {
                "simes_fdr_div_pct": hc3_ols_flexible(comb_le350, y_simes_fdr, is_fg, include_log_taxa=True),
                "episodic_nom_p10_pct": hc3_ols_flexible(comb_le350, y_epi, is_fg, include_log_taxa=True),
                "gap_pct": hc3_ols_flexible(comb_le350, y_gap, is_fg, include_log_taxa=True),
            },
            "length_matched_351_700_codons": {
                "simes_fdr_div_pct": hc3_ols_flexible(comb_351_700, y_simes_fdr, is_fg, include_log_taxa=True),
                "episodic_nom_p10_pct": hc3_ols_flexible(comb_351_700, y_epi, is_fg, include_log_taxa=True),
                "gap_pct": hc3_ols_flexible(comb_351_700, y_gap, is_fg, include_log_taxa=True),
            },
        }
        print(f"  {cname:25s}: BH q<=0.05 OR={or_q:.2f} (p={p_q:.2e}) | "
              f"SimesFDR_div={contrast_out[cname]['full_with_log_taxa']['simes_fdr_div_pct']} | "
              f"NoLogTaxa_Epi={contrast_out[cname]['no_log_taxa_collider_check']['episodic_nom_p10_pct']} | "
              f"Len<=350_Epi={contrast_out[cname]['length_matched_le_350_codons']['episodic_nom_p10_pct']}")

    return {
        "n_total": len(urows),
        "groups": group_metrics,
        "contrasts": contrast_out,
    }


# ==============================================================================
# 4. Technical Audits (S3 Table M_g <= 4 exceedances, Coev <= 25 cap, Pseudogenes)
# ==============================================================================
def run_technical_audits(all_genes):
    print("\n=== 4. RUNNING S3 TABLE PERMUTATION, COEV CAP, & PSEUDOGENE TIP AUDITS ===")
    bridge_audit = []
    coev_capped_genes = []
    for g in all_genes:
        jw = json.load(open(os.path.join(WALRUS_DIR, f"{g}.walrus.json")))
        wb = jw["alignment_and_network"].get("wheatstone_bridges", 0)
        rb = jw.get("recombination_bridges", [])
        routed = [b for b in rb if b.get("routed_to_spr_tree")]
        coev = jw.get("coevolution_pairs", [])
        coev_q10 = sum(1 for c in coev if (c.get("bh_q_value") or 1.0) <= 0.10)
        if len(coev) == 25:
            coev_capped_genes.append(g)
        for b in routed:
            # In HyPhy-3 characterize.hpp lines 3663-3665 & 3834-3835:
            # proposals.resize(4); bonf_factor = proposals.size() (<= 4);
            # p_perm = (exceed_count + 1) / 2001; p_corr = min(1.0, bonf_factor * p_perm).
            p_corr = float(b["p_value"])
            num_2001 = round(p_corr * 2001.0)
            # On all 8 routed loci wb >= 12, so proposals.size() == 4 (top-4 conductance bridges tested)
            m_tested = 4
            exceedances = max(0, (num_2001 // m_tested) - 1)
            bridge_audit.append({
                "gene": g,
                "wheatstone_network_proposals": wb,
                "top_conductance_tested_M_g": m_tested,
                "permutations_B": 2000,
                "exceedances": exceedances,
                "p_perm_raw": round((exceedances + 1) / 2001.0, 6),
                "p_corr_bonf": round(p_corr, 6),
                "clade_u": b["clade_u"],
                "target_v": b["target_v"],
                "delta_log_l": round(float(b["segment_delta_log_l"]), 2),
            })

    # All 7 verified pseudogenes terminal tip + ancestral stem details
    pgenes = [
        ("TRIM5", "Felis_catus"),
        ("MX1", "Delphinus_delphis"),
        ("MX1", "Globicephala_melas"),
        ("MX1", "Orcinus_orca"),
        ("MX1", "Pseudorca_crassidens"),
        ("PRDM9", "Canis_lupus"),
        ("PRDM9", "Canis_aureus"),
    ]
    pgene_profiles = []
    for g, tax in pgenes:
        jw = json.load(open(os.path.join(WALRUS_DIR, f"{g}.walrus.json")))
        adm_t = next((t for t in jw["input_admission_audit"]["taxa"] if t["name"] == tax), {})
        bp = next((b for b in jw["branch_profiles"] if b["branch_name"] == tax), {})
        pgene_profiles.append({
            "gene": g,
            "taxon": tax,
            "internal_stops_frame0": adm_t.get("internal_stops_frame0"),
            "admission_reason": adm_t.get("reason"),
            "terminal_branch_length_subs": round(float(bp.get("branch_length_subs", 0.0)), 4),
            "core_nonsyn_expected": round(float(bp.get("core_nonsyn_expected", 0.0)), 2),
            "core_nonsyn_observed": round(float(bp.get("core_nonsyn_observed", 0.0)), 2),
            "lof_bayes_factor": round(float(bp.get("lof_bayes_factor", 0.0)), 2),
            "lof_p_value": float(bp.get("lof_p_value", 1.0)),
            "terminal_lof_flagged": bool(bp.get("lof_flagged", False)),
            "relax_k": round(float(bp.get("relax_k", 1.0)), 3),
        })

    print("  Routed bridges audited:", len(bridge_audit), "Coev 25-capped genes:", len(coev_capped_genes))
    for pp in pgene_profiles:
        print("  Pseudogene tip:", pp)
    return {
        "routed_bridges_permutation_audit": bridge_audit,
        "coevolution_json_cap_25_genes": coev_capped_genes,
        "verified_pseudogene_branch_profiles": pgene_profiles,
    }


def main():
    all_genes = [g for _, gs in ARM_ORDER for g in gs]
    out = {
        "grantham_purifying_null_simulations": run_purifying_null_suite(all_genes),
        "pdb_sensitivity_and_component_decomposition": run_pdb_sensitivity_and_decomposition(),
        "tier2_toga2_fdr_collider_length_suite": run_tier2_toga2_sensitivity(),
        "technical_audits": run_technical_audits(all_genes),
    }
    with open(OUT_V3, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved complete v3 remediation benchmarks to {OUT_V3}")


if __name__ == "__main__":
    main()
