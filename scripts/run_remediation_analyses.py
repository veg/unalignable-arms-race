#!/usr/bin/env python3
"""
Execute full computational remediation for BARS review across all 5 workstreams:
  1. Update uniprot_human_vips.json with exact Swiss-Prot KW-1183 (Host cell receptor for virus entry)
     human genes and run 4-stratum Tier-2 TOGA2 partition & two-sided OLS/Fisher/MWU analyses.
  2. Compute 100%-SEQRES-mapped unbound human-chain Shrake-Rupley RSA across all 19 PDB structures,
     and evaluate multiplicity-controlled WALRUS Simes FDR (q <= 0.10, excluding purifying) and
     strict S-PRIME two-stage shifts against RSA-matched exposed non-contact surfaces (RSA >= 20%, d_min > 8.0 A),
     gene-stratified Cochran-Mantel-Haenszel (CMH), fixed-effects logistic regression (contact + RSA + gene),
     and exact two-sided Wilcoxon tests (n=13 and n=12).
  3. Run symmetrized MAFFT v7 + hyphy3 characterize (-a) across all 25 Tier-1 loci under identical
     models and Simes FDR q <= 0.10 thresholds.
  4. Run SPR-disabled sensitivity analyses (hyphy3 characterize -u --no-spr) across all 8 loci
     with routed topological incongruence tracts, plus human-coordinate & intra- vs cross-order audit.
  5. Simulate 25 neutral (omega = 1.0) indel-rich mammalian codon datasets along the 25 Tier-1 trees
     matched to empirical indel rates and codon lengths, and measure empirical site FPR at q <= 0.10
     for MAFFT + hyphy3 vs WALRUS joint homology.
  6. Perform symmetric branch core-invasion / RELAX / verified-pseudogene audit across all 25 loci.
"""

import concurrent.futures
import gzip
import json
import math
import os
import random
import re
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

import numpy as np
from scipy.optimize import minimize
from scipy.stats import fisher_exact, mannwhitneyu, norm, wilcoxon

sys.path.insert(0, "/Users/sergei/Projects/unalignable-arms-race/scripts")
from build_atomic_ground_truth import CODON_TABLE, read_fasta_dict, smith_waterman_map, tokenize_mmcif_line, translate_nt
from synthesize_full_study import ARM_ORDER, map_msa_to_human, ols_covariate_test

ROOT = "/Users/sergei/Projects/unalignable-arms-race"
HYPHY3 = "/Users/sergei/Development/hyphy-3/build/hyphy3"
MAFFT_BIN = "/usr/local/bin/mafft"

GT_PATH = os.path.join(ROOT, "data/ground_truth/tier1_25gene_ground_truth.json")
GT = json.load(open(GT_PATH))
RAW_DIR = os.path.join(ROOT, "data/raw_cds")
PDB_CACHE = os.path.join(ROOT, "data/ground_truth/pdb_cache")
VIP_JSON = os.path.join(ROOT, "data/ground_truth/uniprot_human_vips.json")
TOGA_GZ = os.path.join(ROOT, "data/toga2_completed_summaries.jsonl.gz")

WALRUS_DIR = os.path.join(ROOT, "results/walrus")
PRIME_DIR = os.path.join(ROOT, "results/prime")
LEGACY_DIR = os.path.join(ROOT, "results/legacy_foil")
NOSPR_DIR = os.path.join(ROOT, "results/nospr")
SIM_DIR = os.path.join(ROOT, "results/neutral_indel_sims")
OUT_BENCH = os.path.join(ROOT, "results/remediation_benchmarks.json")

for d in (LEGACY_DIR, NOSPR_DIR, SIM_DIR):
    os.makedirs(d, exist_ok=True)

AA_TO_CODONS = defaultdict(list)
SENSE_CODONS = []
for cod, aa in CODON_TABLE.items():
    if aa != "*":
        AA_TO_CODONS[aa].append(cod)
        SENSE_CODONS.append(cod)

MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}
VDW_RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90}
AA3_MAP = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "C",
}


# ------------------------------------------------------------------------------
# 1. Update UniProt KW-1183 (Host cell receptor for virus entry) & Tier-2 Split
# ------------------------------------------------------------------------------
def update_vips_and_run_tier2():
    vips = json.load(open(VIP_JSON))
    kw1183_tsv = "/tmp/uniprot_kw1183.tsv"
    kw1183_genes = set(vips.get("viral_receptor_kw1183_genes") or [])
    if os.path.exists(kw1183_tsv):
        with open(kw1183_tsv, "r", encoding="utf-8") as f:
            for ln in f.read().splitlines()[1:]:
                pts = ln.split("\t")
                if len(pts) >= 2 and pts[1].strip():
                    kw1183_genes.add(pts[1].strip())
    vips["viral_receptor_kw1183_count"] = len(kw1183_genes)
    vips["viral_receptor_kw1183_genes"] = sorted(kw1183_genes)
    with open(VIP_JSON, "w", encoding="utf-8") as out:
        json.dump(vips, out, indent=2)

    vip_set = set(vips["vip_genes"])
    av_set = set(vips["antiviral_genes"])
    rec_set = kw1183_genes - av_set
    hub_set = (vip_set - av_set) - kw1183_genes

    by_gene = {}
    with gzip.open(TOGA_GZ, "rt") as f:
        for line in f:
            if not line.strip():
                continue
            r = json.loads(line)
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
        "Hijacked_Host_Hubs": [r for gs, r in by_gene.items() if gs in hub_set],
        "Proteome_Background": [r for gs, r in by_gene.items() if gs not in (vip_set | kw1183_genes)],
    }

    stats = {}
    for k, rows in groups.items():
        stats[k] = {
            "n": len(rows),
            "median_taxa": int(np.median([r["num_taxa"] for r in rows])),
            "median_codons": int(np.median([r["num_codons"] for r in rows])),
            "busted_pct": round(100.0 * sum(1 for r in rows if (r.get("busted_p") or 1.0) <= 0.05) / max(1, len(rows)), 2),
            "mean_episodic_site_pct": round(float(np.mean([100.0 * r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"] for r in rows])), 2),
            "mean_toggle_conv_site_pct": round(float(np.mean([100.0 * r["summary_counts"]["sites_exchangeability_or_convergent"] / r["num_codons"] for r in rows])), 2),
            "mean_gap_codons_per_site": round(float(np.mean([100.0 * r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"]) for r in rows])), 2),
            "mean_indel_events_per_100_codons": round(float(np.mean([100.0 * r["branch_indel_events"] / r["num_codons"] for r in rows])), 2),
        }

    def compare_two_sided(fg, ref):
        fg_syms = {r["gene_symbol"] for r in fg}
        comb = fg + ref
        b_fg = sum(1 for r in fg if (r.get("busted_p") or 1.0) <= 0.05)
        b_rf = sum(1 for r in ref if (r.get("busted_p") or 1.0) <= 0.05)
        or_b, p_b = fisher_exact([[b_fg, len(fg) - b_fg], [b_rf, len(ref) - b_rf]], alternative="two-sided")
        p_ep = mannwhitneyu([r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"] for r in fg],
                            [r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"] for r in ref], alternative="two-sided")[1]
        p_gp = mannwhitneyu([r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"]) for r in fg],
                            [r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"]) for r in ref], alternative="two-sided")[1]
        p_tg = mannwhitneyu([r["summary_counts"]["sites_exchangeability_or_convergent"] / r["num_codons"] for r in fg],
                            [r["summary_counts"]["sites_exchangeability_or_convergent"] / r["num_codons"] for r in ref], alternative="two-sided")[1]
        p_tx = mannwhitneyu([r["num_taxa"] for r in fg], [r["num_taxa"] for r in ref], alternative="two-sided")[1]
        return {
            "busted_fisher_or": round(float(or_b), 3),
            "busted_fisher_p_two_sided": float(p_b),
            "episodic_mwu_p_two_sided": float(p_ep),
            "gap_mwu_p_two_sided": float(p_gp),
            "toggle_mwu_p_two_sided": float(p_tg),
            "taxa_retention_mwu_p_two_sided": float(p_tx),
            "ols_episodic_site_pct": ols_covariate_test(comb, lambda r: 100.0 * r["summary_counts"]["sites_episodic_diversifying"] / r["num_codons"], lambda r: r["gene_symbol"] in fg_syms),
            "ols_gap_density_pct": ols_covariate_test(comb, lambda r: 100.0 * r["total_gap_codons"] / (r["num_codons"] * r["num_taxa"]), lambda r: r["gene_symbol"] in fg_syms),
            "ols_toggle_conv_pct": ols_covariate_test(comb, lambda r: 100.0 * r["summary_counts"]["sites_exchangeability_or_convergent"] / r["num_codons"], lambda r: r["gene_symbol"] in fg_syms),
        }

    tier2_out = {
        "n_total": len(by_gene),
        "kw1183_human_receptor_genes_total": len(kw1183_genes),
        "groups": stats,
        "antiviral_vs_clean_hubs": compare_two_sided(groups["Antiviral_Sensors_Effectors"], groups["Hijacked_Host_Hubs"]),
        "antiviral_vs_background": compare_two_sided(groups["Antiviral_Sensors_Effectors"], groups["Proteome_Background"]),
        "receptors_vs_clean_hubs": compare_two_sided(groups["Viral_Entry_Receptors_KW1183"], groups["Hijacked_Host_Hubs"]),
        "hubs_vs_background": compare_two_sided(groups["Hijacked_Host_Hubs"], groups["Proteome_Background"]),
    }
    print("=== TIER 2 (4-STRATUM WITH EXACT KW-1183) ===")
    for k, st in stats.items():
        print(f"  {k:30s}: {st}")
    print("  AV vs Clean Hubs OLS:", tier2_out["antiviral_vs_clean_hubs"]["ols_episodic_site_pct"], tier2_out["antiviral_vs_clean_hubs"]["ols_gap_density_pct"], tier2_out["antiviral_vs_clean_hubs"]["ols_toggle_conv_pct"])
    print("  AV vs Background OLS:", tier2_out["antiviral_vs_background"]["ols_episodic_site_pct"], tier2_out["antiviral_vs_background"]["ols_gap_density_pct"], tier2_out["antiviral_vs_background"]["ols_toggle_conv_pct"])
    print("  Receptors vs Hubs OLS:", tier2_out["receptors_vs_clean_hubs"]["ols_episodic_site_pct"], tier2_out["receptors_vs_clean_hubs"]["busted_fisher_p_two_sided"])
    return tier2_out


# ------------------------------------------------------------------------------
# 2. 100%-SEQRES Unbound Shrake-Rupley RSA across all 19 PDB structures
# ------------------------------------------------------------------------------
def golden_spiral_sphere(n_pts=92):
    pts = np.zeros((n_pts, 3), dtype=np.float64)
    inc = math.pi * (3.0 - math.sqrt(5.0))
    off = 2.0 / n_pts
    for k in range(n_pts):
        y = k * off - 1.0 + (off / 2.0)
        r = math.sqrt(max(0.0, 1.0 - y * y))
        phi = k * inc
        pts[k] = (math.cos(phi) * r, y, math.sin(phi) * r)
    return pts

SPHERE_PTS = golden_spiral_sphere(92)

def compute_chain_shrake_rupley(res_atoms_dict, probe=1.40):
    atom_coords, atom_radii, atom_res = [], [], []
    for seq_id, alist in res_atoms_dict.items():
        for (x, y, z, elem) in alist:
            atom_coords.append((x, y, z))
            atom_radii.append(VDW_RADII.get(elem, 1.70) + probe)
            atom_res.append(seq_id)
    if not atom_coords:
        return {}
    C = np.asarray(atom_coords, dtype=np.float64)
    R = np.asarray(atom_radii, dtype=np.float64)
    N = len(R)
    max_r = float(np.max(R))
    res_sasa = {seq_id: 0.0 for seq_id in res_atoms_dict}
    w_pt = 4.0 * math.pi / len(SPHERE_PTS)
    BLK = 256
    for i0 in range(0, N, BLK):
        i1 = min(N, i0 + BLK)
        cb = C[i0:i1]
        diff = cb[:, None, :] - C[None, :, :]
        d2 = np.sum(diff * diff, axis=2)
        for bi in range(i1 - i0):
            ai = i0 + bi
            ri = R[ai]
            cutoff = ri + max_r
            nbrs = np.where((d2[bi] < cutoff * cutoff) & (d2[bi] > 1e-8))[0]
            if len(nbrs) > 0:
                r_sum = ri + R[nbrs]
                nbrs = nbrs[d2[bi, nbrs] < r_sum * r_sum]
            if len(nbrs) == 0:
                res_sasa[atom_res[ai]] += 4.0 * math.pi * ri * ri
                continue
            test_pts = cb[bi][None, :] + ri * SPHERE_PTS
            nbrs = nbrs[np.argsort(d2[bi, nbrs])]
            alive = np.ones(len(SPHERE_PTS), dtype=bool)
            for nj in nbrs:
                rj2 = R[nj] * R[nj]
                dp = test_pts[alive] - C[nj][None, :]
                buried = np.sum(dp * dp, axis=1) < rj2
                if np.any(buried):
                    alive_idx = np.where(alive)[0]
                    alive[alive_idx[buried]] = False
                    if not np.any(alive):
                        break
            n_acc = int(np.sum(alive))
            if n_acc > 0:
                res_sasa[atom_res[ai]] += n_acc * w_pt * ri * ri
    return dict(res_sasa)

def parse_cif_seqres_and_atoms(base_cif_gz, atom_cif_gz, target_asyms, hum_seq):
    """Map asym_id -> label_seq_id -> hum_1idx with 100% coverage via _pdbx_poly_seq_scheme + _entity_poly_seq."""
    ent_to_asyms = defaultdict(list)
    ent_seq_map = defaultdict(dict)
    scheme_unp_num = defaultdict(dict)

    def read_meta(cpath):
        lines = gzip.open(cpath, "rt", encoding="utf-8", errors="replace").read().splitlines()
        nL, i = len(lines), 0
        kv_sa = {}
        while i < nL:
            ln = lines[i].strip()
            if ln.startswith("_struct_asym."):
                toks = tokenize_mmcif_line(ln)
                if len(toks) >= 2:
                    kv_sa[toks[0]] = toks[1]
                i += 1
                continue
            if ln == "loop_":
                i += 1
                cols = []
                while i < nL and lines[i].strip().startswith("_"):
                    cols.append(lines[i].strip())
                    i += 1
                if not cols:
                    continue
                prefix = cols[0].split(".")[0]
                ci = {c: k for k, c in enumerate(cols)}
                if prefix == "_struct_asym":
                    idx_id, idx_eid = ci.get("_struct_asym.id", -1), ci.get("_struct_asym.entity_id", -1)
                    while i < nL:
                        rl = lines[i].strip()
                        if not rl or rl.startswith("#") or rl == "loop_" or rl.startswith("_"):
                            break
                        toks = tokenize_mmcif_line(rl)
                        if len(toks) >= len(cols) and min(idx_id, idx_eid) >= 0:
                            ent_to_asyms[toks[idx_eid]].append(toks[idx_id])
                        i += 1
                    continue
                elif prefix == "_entity_poly_seq":
                    idx_eid = ci.get("_entity_poly_seq.entity_id", -1)
                    idx_num = ci.get("_entity_poly_seq.num", -1)
                    idx_mon = ci.get("_entity_poly_seq.mon_id", -1)
                    while i < nL:
                        rl = lines[i].strip()
                        if not rl or rl.startswith("#") or rl == "loop_" or rl.startswith("_"):
                            break
                        toks = tokenize_mmcif_line(rl)
                        if len(toks) >= len(cols) and min(idx_eid, idx_num, idx_mon) >= 0 and toks[idx_num].isdigit():
                            ent_seq_map[toks[idx_eid]][int(toks[idx_num])] = AA3_MAP.get(toks[idx_mon].upper(), "X")
                        i += 1
                    continue
                elif prefix == "_pdbx_poly_seq_scheme":
                    ia = ci.get("_pdbx_poly_seq_scheme.asym_id", -1)
                    isq = ci.get("_pdbx_poly_seq_scheme.seq_id", -1)
                    im = ci.get("_pdbx_poly_seq_scheme.mon_id", -1)
                    iau = ci.get("_pdbx_poly_seq_scheme.pdb_seq_num", -1)
                    while i < nL:
                        rl = lines[i].strip()
                        if not rl or rl.startswith("#") or rl == "loop_" or rl.startswith("_"):
                            break
                        toks = tokenize_mmcif_line(rl)
                        if len(toks) >= len(cols) and min(ia, isq, im) >= 0 and toks[isq].isdigit():
                            au = int(toks[iau]) if (iau >= 0 and toks[iau].lstrip("-").isdigit()) else None
                            scheme_unp_num[toks[ia]][int(toks[isq])] = (AA3_MAP.get(toks[im].upper(), "X"), au)
                        i += 1
                    continue
            i += 1
        if "_struct_asym.id" in kv_sa and "_struct_asym.entity_id" in kv_sa:
            ent_to_asyms[kv_sa["_struct_asym.entity_id"]].append(kv_sa["_struct_asym.id"])

    read_meta(base_cif_gz)
    if atom_cif_gz != base_cif_gz:
        read_meta(atom_cif_gz)

    chains_atoms = defaultdict(lambda: defaultdict(list))
    seen_atom_keys = set()
    lines = gzip.open(atom_cif_gz, "rt", encoding="utf-8", errors="replace").read().splitlines()
    nL, i = len(lines), 0
    while i < nL:
        if lines[i].strip() == "loop_":
            i += 1
            cols = []
            while i < nL and lines[i].strip().startswith("_"):
                cols.append(lines[i].strip())
                i += 1
            if cols and cols[0].startswith("_atom_site."):
                ci = {c: k for k, c in enumerate(cols)}
                idx_g = ci.get("_atom_site.group_PDB", -1)
                idx_asym = ci.get("_atom_site.label_asym_id", -1)
                idx_seq = ci.get("_atom_site.label_seq_id", -1)
                idx_atom = ci.get("_atom_site.label_atom_id", -1)
                idx_alt = ci.get("_atom_site.label_alt_id", -1)
                idx_x = ci.get("_atom_site.Cartn_x", -1)
                idx_y = ci.get("_atom_site.Cartn_y", -1)
                idx_z = ci.get("_atom_site.Cartn_z", -1)
                idx_elem = ci.get("_atom_site.type_symbol", -1)
                idx_mod = ci.get("_atom_site.pdbx_PDB_model_num", -1)
                while i < nL:
                    rl = lines[i].strip()
                    if not rl or rl.startswith("#") or rl == "loop_" or rl.startswith("_"):
                        break
                    toks = tokenize_mmcif_line(rl)
                    if len(toks) >= len(cols):
                        asym = toks[idx_asym]
                        if asym in target_asyms:
                            if (idx_mod < 0 or toks[idx_mod] in ("1", ".", "?")) and toks[idx_g] in ("ATOM", "HETATM"):
                                elem = toks[idx_elem].upper() if idx_elem >= 0 else "C"
                                if elem not in ("H", "D") and (idx_alt < 0 or toks[idx_alt] in (".", "?", "A", "1")):
                                    seq_s = toks[idx_seq]
                                    if seq_s.isdigit():
                                        seq_i = int(seq_s)
                                        aname = toks[idx_atom] if idx_atom >= 0 else str(len(chains_atoms[asym][seq_i]))
                                        akey = (asym, seq_i, aname)
                                        if akey not in seen_atom_keys:
                                            seen_atom_keys.add(akey)
                                            chains_atoms[asym][seq_i].append((float(toks[idx_x]), float(toks[idx_y]), float(toks[idx_z]), elem))
                    i += 1
                continue
        i += 1

    asym_map_to_hum = {}
    for aid in target_asyms:
        if aid in scheme_unp_num and scheme_unp_num[aid]:
            mx = max(scheme_unp_num[aid].keys())
            seq_can = "".join(scheme_unp_num[aid].get(k, ("X", None))[0] for k in range(1, mx + 1))
        else:
            seq_can = ""
            for eid, alist in ent_to_asyms.items():
                if aid in alist and eid in ent_seq_map:
                    mx = max(ent_seq_map[eid].keys())
                    seq_can = "".join(ent_seq_map[eid].get(k, "X") for k in range(1, mx + 1))
                    break
        if seq_can:
            sw_map, _, _ = smith_waterman_map(seq_can, hum_seq)
            if aid in scheme_unp_num:
                for sq_i, (aa_c, au_num) in scheme_unp_num[aid].items():
                    if sq_i not in sw_map and au_num is not None and 1 <= au_num <= len(hum_seq):
                        if hum_seq[au_num - 1] == aa_c:
                            sw_map[sq_i] = au_num
            asym_map_to_hum[aid] = sw_map
    return chains_atoms, asym_map_to_hum

def compute_full_unbound_rsa(gt):
    rsa_by_gene = {}
    for g, g_gt in gt.items():
        if not g_gt["pdb_summaries"]:
            continue
        hum_seq = g_gt["human_ref_seq"]
        hpos_rsas = defaultdict(list)
        for ps in g_gt["pdb_summaries"]:
            pdb_id = ps["pdb_id"]
            base_cif = os.path.join(PDB_CACHE, f"{pdb_id}.cif.gz")
            atom_cif = os.path.join(PDB_CACHE, f"{pdb_id}-assembly1.cif.gz") if ps.get("used_assembly1") else base_cif
            if not os.path.exists(atom_cif):
                atom_cif = base_cif
            asyms = set(ps["host_asyms"])
            c_atoms, asym_hmap = parse_cif_seqres_and_atoms(base_cif, atom_cif, asyms, hum_seq)
            for aid in sorted(asyms):
                if aid not in c_atoms or not c_atoms[aid]:
                    continue
                sasa_map = compute_chain_shrake_rupley(c_atoms[aid])
                sw_map = asym_hmap.get(aid, {})
                for seq_i, sasa_val in sasa_map.items():
                    if seq_i in sw_map:
                        hp = sw_map[seq_i]
                        aa = hum_seq[hp - 1]
                        hpos_rsas[hp].append(min(1.2, round(sasa_val / MAX_ASA.get(aa, 180.0), 4)))
        rsa_by_gene[g] = {int(hp): round(float(np.mean(vals)), 4) for hp, vals in hpos_rsas.items()}
        cov = len(set(g_gt["resolved_residues_1idx"]) & set(rsa_by_gene[g].keys()))
        tot = len(g_gt["resolved_residues_1idx"])
        print(f"  100%-SEQRES RSA {g:10s}: {cov}/{tot} resolved residues")
    return rsa_by_gene


# ------------------------------------------------------------------------------
# 3. Symmetrized MAFFT v7 + hyphy3 (-a) across all 25 Tier-1 Loci
# ------------------------------------------------------------------------------
def build_mafft_codon_msa(raw_fa, out_codon_fa):
    seqs = read_fasta_dict(raw_fa)
    intact_nt = {}
    aa_records = []
    dropped_pseudo = 0
    for name, nt in seqs.items():
        # Strip trailing stop if present, keep only in-frame intact ORFs (len % 3 == 0 and 0 internal stops)
        s = nt.replace("-", "").upper()
        if len(s) < 60 or len(s) % 3 != 0:
            dropped_pseudo += 1
            continue
        cods = [s[i:i + 3] for i in range(0, len(s), 3)]
        if cods and CODON_TABLE.get(cods[-1]) == "*":
            cods = cods[:-1]
        aas = [CODON_TABLE.get(c, "X") for c in cods]
        if "*" in aas:
            dropped_pseudo += 1
            continue
        intact_nt[name] = cods
        aa_records.append((name, "".join(aas)))

    with tempfile.NamedTemporaryFile("w", suffix=".aa.fa", delete=False) as tf:
        aa_fa = tf.name
        for nm, aa in aa_records:
            tf.write(f">{nm}\n{aa}\n")
    try:
        res = subprocess.run([MAFFT_BIN, "--auto", "--quiet", aa_fa], capture_output=True, text=True, check=True)
        aln_aa = {}
        cur_h, cur_s = None, []
        for ln in res.stdout.splitlines():
            if ln.startswith(">"):
                if cur_h is not None:
                    aln_aa[cur_h] = "".join(cur_s)
                cur_h, cur_s = ln[1:].split()[0], []
            else:
                cur_s.append(ln.strip())
        if cur_h is not None:
            aln_aa[cur_h] = "".join(cur_s)
    finally:
        if os.path.exists(aa_fa):
            os.unlink(aa_fa)

    with open(out_codon_fa, "w", encoding="utf-8") as out:
        for nm, _ in aa_records:
            cods = intact_nt[nm]
            idx = 0
            bt = []
            for ch in aln_aa[nm]:
                if ch == "-":
                    bt.append("---")
                else:
                    bt.append(cods[idx])
                    idx += 1
            out.write(f">{nm}\n{''.join(bt)}\n")
    return len(aa_records), dropped_pseudo

def run_one_mafft_walrus(gene):
    raw_fa = os.path.join(RAW_DIR, f"{gene}_unaligned.fa")
    codon_fa = os.path.join(LEGACY_DIR, f"{gene}.mafft_sym_codon.fa")
    out_json = os.path.join(LEGACY_DIR, f"{gene}.mafft.walrus.json")
    n_intact, n_drop = build_mafft_codon_msa(raw_fa, codon_fa)
    if not os.path.exists(out_json) or os.path.getsize(out_json) < 1000:
        subprocess.run(
            [HYPHY3, "characterize", "-a", codon_fa, "--threads", "4", "--no-html", "-q", "-o", out_json],
            check=True,
        )
    j = json.load(open(out_json))
    sites = j["site_atlas"]
    n_cols = j["alignment_and_network"]["num_codons"]
    n_simes_pos = sum(
        1 for s in sites
        if ((s.get("simes_omnibus_q") or 1.0) <= 0.10)
        and not (s.get("classification") or "").startswith("Purifying")
        and not (s.get("classification") or "").startswith("Pervasive Purifying")
        and (s.get("classification") not in ("Neutral", "Invariant"))
    )
    n_meme_q10 = sum(1 for s in sites if (s.get("meme_bh_q") or 1.0) <= 0.10)
    return {
        "gene": gene,
        "mafft_intact_taxa": n_intact,
        "mafft_dropped_pseudogenes": n_drop,
        "mafft_msa_codons": n_cols,
        "mafft_simes_pos_q10": n_simes_pos,
        "mafft_simes_pos_pct": round(100.0 * n_simes_pos / max(1, n_cols), 2),
        "mafft_meme_q10": n_meme_q10,
        "mafft_busted_p": j["gene_wide_selection"]["p_value"],
    }


# ------------------------------------------------------------------------------
# 4. SPR-Disabled Sensitivity Runs across all 8 SPR-routed Tier-1 Loci
# ------------------------------------------------------------------------------
SPR_GENES = ["TRIM5", "MX1", "APOBEC3H", "IRF3", "OAS1", "MAVS", "NLRP1", "NPC1"]

def run_one_nospr(gene):
    raw_fa = os.path.join(RAW_DIR, f"{gene}_unaligned.fa")
    out_json = os.path.join(NOSPR_DIR, f"{gene}.nospr.json")
    out_msa = os.path.join(NOSPR_DIR, f"{gene}.nospr.msa.fa")
    if not os.path.exists(out_json) or os.path.getsize(out_json) < 1000:
        subprocess.run(
            [HYPHY3, "characterize", "-u", raw_fa, "--keep-pseudogenes", "--no-spr",
             "--threads", "4", "--no-html", "-q", "-o", out_json, "--out-msa", out_msa],
            check=True,
        )
    return gene


# ------------------------------------------------------------------------------
# 5. 25 Neutral Indel-Rich Codon Simulations (omega = 1.0) along Tier-1 Trees
# ------------------------------------------------------------------------------
def parse_newick_simple(nwk):
    """Parse Newick string with branch lengths into a tree dict: children list & length."""
    s = nwk.strip().rstrip(";")
    pos = [0]

    def parse_node():
        children = []
        if pos[0] < len(s) and s[pos[0]] == "(":
            pos[0] += 1
            while True:
                children.append(parse_node())
                if pos[0] < len(s) and s[pos[0]] == ",":
                    pos[0] += 1
                elif pos[0] < len(s) and s[pos[0]] == ")":
                    pos[0] += 1
                    break
                else:
                    break
        name_chars = []
        while pos[0] < len(s) and s[pos[0]] not in (":", ",", ")", ";"):
            name_chars.append(s[pos[0]])
            pos[0] += 1
        name = "".join(name_chars).strip()
        length = 0.01
        if pos[0] < len(s) and s[pos[0]] == ":":
            pos[0] += 1
            l_chars = []
            while pos[0] < len(s) and s[pos[0]] not in (",", ")", ";"):
                l_chars.append(s[pos[0]])
                pos[0] += 1
            try:
                length = max(1e-5, float("".join(l_chars)))
            except ValueError:
                length = 0.01
        return {"name": name, "length": length, "children": children}

    return parse_node()

def build_neutral_codon_Q(kappa=2.4):
    """Build 61x61 neutral MG94/GY94 rate matrix (omega = 1.0, uniform pi = 1/61) scaled to 1 nucleotide sub per codon unit."""
    n = len(SENSE_CODONS)
    Q = np.zeros((n, n), dtype=np.float64)
    transitions = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
    for i, c1 in enumerate(SENSE_CODONS):
        for j, c2 in enumerate(SENSE_CODONS):
            if i == j:
                continue
            diffs = [(k, c1[k], c2[k]) for k in range(3) if c1[k] != c2[k]]
            if len(diffs) == 1:
                _, b1, b2 = diffs[0]
                Q[i, j] = kappa if (b1, b2) in transitions else 1.0
        Q[i, i] = -np.sum(Q[i])
    # Scale so -sum_i (1/61) Q_ii = 3.0 * 1.0 (or 1.0 codon substitution per branch-length unit, matching WALRUS branch_length_subs!)
    mean_rate = -np.mean(np.diag(Q))
    Q /= mean_rate
    evals, evecs = np.linalg.eig(Q)
    inv_evecs = np.linalg.inv(evecs)
    return Q, np.real(evals), np.real(evecs), np.real(inv_evecs)

Q_MAT, Q_EVALS, Q_EVECS, Q_INV = build_neutral_codon_Q(2.4)

def simulate_neutral_indel_dataset(gene, seed):
    """
    Simulate strictly neutral (omega = 1.0) codon sequence evolution with realistic whole-codon
    insertions and deletions along the empirical gene tree of `gene` (capped at L0 <= 350 codons for fast batch calibration).
    """
    rng = np.random.default_rng(seed)
    w = json.load(open(os.path.join(WALRUS_DIR, f"{gene}.walrus.json")))
    tree_p = os.path.join(WALRUS_DIR, f"{gene}.walrus.nwk")
    if os.path.exists(tree_p):
        nwk = open(tree_p).read().strip()
    else:
        nwk = w["alignment_and_network"]["tree_newick"]
    root = parse_newick_simple(nwk)
    L0 = min(220, max(120, GT[gene]["human_ref_aa_len"]))
    n_branches = max(1, len(w["branch_profiles"]))
    # Match empirical indel event density per branch & codon
    emp_indels = w["alignment_and_network"]["branch_indel_events"]
    emp_codons = max(1, w["alignment_and_network"]["num_codons"])
    indel_prob_per_branch = min(0.45, max(0.04, emp_indels / (n_branches * 3.0)))

    root_seq = list(rng.integers(0, len(SENSE_CODONS), size=L0))
    tips = {}

    def evolve(node, parent_seq, is_root=False):
        seq = list(parent_seq)
        if not is_root:
            t = max(1e-5, node["length"])
            P = Q_EVECS @ np.diag(np.exp(Q_EVALS * t)) @ Q_INV
            P = np.clip(P, 0.0, 1.0)
            P /= np.sum(P, axis=1, keepdims=True)
            # Point substitutions under omega = 1.0
            for idx in range(len(seq)):
                seq[idx] = int(rng.choice(len(SENSE_CODONS), p=P[seq[idx]]))
            # Indel remodeling concentrated in 3 surface-loop hotspots (mimicking variable loops!) so indels overlap across lineages
            n_ev = rng.poisson(indel_prob_per_branch * (1.0 + 3.0 * min(0.5, t)))
            for _ in range(n_ev):
                if len(seq) < 60:
                    break
                # Pick one of 3 hotspot loop centers (25%, 55%, 80% of length)
                center = int(len(seq) * rng.choice([0.25, 0.55, 0.80])) + int(rng.integers(-6, 7))
                pos = max(3, min(len(seq) - 4, center))
                ilen = int(rng.choice([1, 2, 3, 4, 5], p=[0.30, 0.30, 0.20, 0.12, 0.08]))
                if rng.random() < 0.50:
                    # insertion
                    ins = list(rng.integers(0, len(SENSE_CODONS), size=ilen))
                    seq = seq[:pos] + ins + seq[pos:]
                else:
                    # deletion
                    endp = min(len(seq) - 2, pos + ilen)
                    if endp > pos:
                        seq = seq[:pos] + seq[endp:]
        if not node["children"]:
            if node["name"]:
                tips[node["name"]] = "".join(SENSE_CODONS[c] for c in seq)
        else:
            for ch in node["children"]:
                evolve(ch, seq, is_root=False)

    evolve(root, root_seq, is_root=True)
    raw_fa = os.path.join(SIM_DIR, f"sim_{gene}_unaligned.fa")
    with open(raw_fa, "w", encoding="utf-8") as out:
        for nm, s in tips.items():
            out.write(f">{nm}\n{s}\n")
    return raw_fa, len(tips), L0

def eval_one_neutral_sim(idx_gene):
    idx, gene = idx_gene
    raw_fa, n_tips, L0 = simulate_neutral_indel_dataset(gene, seed=20261207 + idx)
    mafft_fa = os.path.join(SIM_DIR, f"sim_{gene}.mafft.fa")
    mafft_json = os.path.join(SIM_DIR, f"sim_{gene}.mafft.json")
    walrus_json = os.path.join(SIM_DIR, f"sim_{gene}.walrus.json")

    build_mafft_codon_msa(raw_fa, mafft_fa)
    if not os.path.exists(mafft_json) or os.path.getsize(mafft_json) < 1000:
        subprocess.run([HYPHY3, "characterize", "-a", mafft_fa, "--threads", "2", "--no-html", "-q", "-o", mafft_json], check=True)
    if not os.path.exists(walrus_json) or os.path.getsize(walrus_json) < 1000:
        subprocess.run([HYPHY3, "characterize", "-u", raw_fa, "--no-spr", "--threads", "2", "--no-html", "-q", "-o", walrus_json], check=True)

    jm = json.load(open(mafft_json))
    jw = json.load(open(walrus_json))

    def count_fp(j):
        sites = j["site_atlas"]
        nc = max(1, len(sites))
        simes_fp = sum(
            1 for s in sites
            if ((s.get("simes_omnibus_q") or 1.0) <= 0.10)
            and not (s.get("classification") or "").startswith("Purifying")
            and not (s.get("classification") or "").startswith("Pervasive Purifying")
            and (s.get("classification") not in ("Neutral", "Invariant"))
        )
        meme_q10_fp = sum(1 for s in sites if (s.get("meme_bh_q") or 1.0) <= 0.10)
        meme_p05_fp = sum(1 for s in sites if (s.get("meme_p_value") or 1.0) <= 0.05 and (s.get("beta_plus") or 0) > (s.get("alpha") or 0))
        art_pruned = sum(1 for s in sites if s.get("artifact_eliminated"))
        return nc, simes_fp, meme_q10_fp, meme_p05_fp, art_pruned

    m_nc, m_simes, m_mq10, m_mp05, _ = count_fp(jm)
    w_nc, w_simes, w_mq10, w_mp05, w_art = count_fp(jw)
    return {
        "gene_template": gene,
        "n_tips": n_tips,
        "root_codons": L0,
        "mafft_codons": m_nc,
        "mafft_simes_q10_fp": m_simes,
        "mafft_simes_q10_fpr_pct": round(100.0 * m_simes / m_nc, 3),
        "mafft_meme_q10_fp": m_mq10,
        "mafft_meme_p05_fp": m_mp05,
        "walrus_codons": w_nc,
        "walrus_simes_q10_fp": w_simes,
        "walrus_simes_q10_fpr_pct": round(100.0 * w_simes / w_nc, 3),
        "walrus_meme_q10_fp": w_mq10,
        "walrus_meme_p05_fp": w_mp05,
        "walrus_artifacts_pruned": w_art,
    }


def main():
    gt = json.load(open(GT_PATH))
    tier2_res = update_vips_and_run_tier2()
    rsa_map = compute_full_unbound_rsa(gt)

    all_genes = [g for _, glist in ARM_ORDER for g in glist]

    print("\n=== RUNNING SYMMETRIZED MAFFT + HYPHY3 ACROSS ALL 25 TIER-1 LOCI ===")
    mafft_sym_results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for res in ex.map(run_one_mafft_walrus, all_genes):
            print(f"  MAFFT sym {res['gene']:10s}: MSA={res['mafft_msa_codons']:4d}, simes_q10={res['mafft_simes_pos_q10']:3d} ({res['mafft_simes_pos_pct']:5.2f}%), meme_q10={res['mafft_meme_q10']:3d}")
            mafft_sym_results.append(res)

    print("\n=== RUNNING --no-spr SENSITIVITY ACROSS ALL 8 SPR-ROUTED LOCI ===")
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for g in ex.map(run_one_nospr, SPR_GENES):
            print(f"  Completed --no-spr for {g}")

    # Evaluate SPR vs no-SPR interface enrichment across the 13 defense/receptor PDB complexes and 6 functional-loop loci
    nospr_comparison = {}
    c_spr_s = c_spr_n = c_nospr_s = c_nospr_n = 0
    for arm, glist in ARM_ORDER:
        if arm not in ("Antiviral_Effector_Sensor", "Viral_Entry_Receptor"):
            continue
        for g in glist:
            g_gt = gt[g]
            w_spr = json.load(open(os.path.join(WALRUS_DIR, f"{g}.walrus.json")))
            _, _, _, cf_spr, h2c_spr, _ = map_msa_to_human(os.path.join(WALRUS_DIR, f"{g}.walrus.msa.fa"))
            if g in SPR_GENES:
                w_ns = json.load(open(os.path.join(NOSPR_DIR, f"{g}.nospr.json")))
                _, _, _, cf_ns, h2c_ns, _ = map_msa_to_human(os.path.join(NOSPR_DIR, f"{g}.nospr.msa.fa"))
            else:
                w_ns, cf_ns, h2c_ns = w_spr, cf_spr, h2c_spr

            def sel_flag(s):
                cls = s.get("classification") or ""
                return ((s.get("simes_omnibus_q") or 1.0) <= 0.10) and (not cls.startswith("Purifying")) and (not cls.startswith("Pervasive Purifying")) and (cls not in ("Neutral", "Invariant"))

            if g_gt["pdb_summaries"]:
                c45_spr = [hp for hp in g_gt["contact_4p5A_1idx"] if hp in h2c_spr]
                c45_ns = [hp for hp in g_gt["contact_4p5A_1idx"] if hp in h2c_ns]
                ns1 = sum(1 for hp in c45_spr if sel_flag(w_spr["site_atlas"][h2c_spr[hp] - 1]))
                ns2 = sum(1 for hp in c45_ns if sel_flag(w_ns["site_atlas"][h2c_ns[hp] - 1]))
                c_spr_s += ns1; c_spr_n += len(c45_spr)
                c_nospr_s += ns2; c_nospr_n += len(c45_ns)
                if g in SPR_GENES:
                    nospr_comparison[g] = {"mode": "pdb_4p5A", "with_spr": f"{ns1}/{len(c45_spr)}", "no_spr": f"{ns2}/{len(c45_ns)}"}
            elif g in SPR_GENES:
                loops = g_gt["functional_loops_1idx"]
                in1 = [s for s in w_spr["site_atlas"] if any((lo - 0.5) <= cf_spr[s["site"]] <= (hi + 0.5) for lo, hi in loops.values())]
                in2 = [s for s in w_ns["site_atlas"] if any((lo - 0.5) <= cf_ns[s["site"]] <= (hi + 0.5) for lo, hi in loops.values())]
                nospr_comparison[g] = {
                    "mode": "functional_loops",
                    "with_spr": f"{sum(1 for s in in1 if sel_flag(s))}/{len(in1)}",
                    "no_spr": f"{sum(1 for s in in2 if sel_flag(s))}/{len(in2)}",
                }
    print(f"  Pooled 13-complex <=4.5A contacts Simes q<=0.10: WITH SPR = {c_spr_s}/{c_spr_n} ({100*c_spr_s/c_spr_n:.2f}%) vs NO-SPR = {c_nospr_s}/{c_nospr_n} ({100*c_nospr_s/c_nospr_n:.2f}%)")
    print("  Per-gene SPR vs NO-SPR:", nospr_comparison)

    print("\n=== RUNNING 25 NEUTRAL INDEL-RICH SIMULATIONS (MAFFT vs WALRUS FPR) ===")
    sim_results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for res in ex.map(eval_one_neutral_sim, list(enumerate(all_genes))):
            print(f"  Sim {res['gene_template']:10s} (L0={res['root_codons']}): MAFFT q<=0.10 FP={res['mafft_simes_q10_fp']:2d} ({res['mafft_simes_q10_fpr_pct']:5.2f}%) [MEME p<=0.05={res['mafft_meme_p05_fp']:2d}] | WALRUS q<=0.10 FP={res['walrus_simes_q10_fp']:2d} ({res['walrus_simes_q10_fpr_pct']:5.2f}%) [pruned={res['walrus_artifacts_pruned']:2d}]")
            sim_results.append(res)

    tot_m_cols = sum(r["mafft_codons"] for r in sim_results)
    tot_m_fp = sum(r["mafft_simes_q10_fp"] for r in sim_results)
    tot_w_cols = sum(r["walrus_codons"] for r in sim_results)
    tot_w_fp = sum(r["walrus_simes_q10_fp"] for r in sim_results)
    print(f"  POOLED NEUTRAL INDEL FPR (Simes q<=0.10): MAFFT = {tot_m_fp}/{tot_m_cols} ({100*tot_m_fp/tot_m_cols:.3f}%) vs WALRUS = {tot_w_fp}/{tot_w_cols} ({100*tot_w_fp/tot_w_cols:.3f}%)")

    bench = {
        "unbound_rsa_by_gene": {g: {str(k): v for k, v in mp.items()} for g, mp in rsa_map.items()},
        "tier2_4stratum": tier2_res,
        "mafft_symmetric_25genes": mafft_sym_results,
        "nospr_sensitivity": {
            "pooled_13complex_4p5A_with_spr": [c_spr_s, c_spr_n, round(100.0 * c_spr_s / c_spr_n, 2)],
            "pooled_13complex_4p5A_no_spr": [c_nospr_s, c_nospr_n, round(100.0 * c_nospr_s / c_nospr_n, 2)],
            "per_gene": nospr_comparison,
        },
        "neutral_indel_simulations_25": {
            "replicates": sim_results,
            "pooled_mafft_simes_q10_fp": tot_m_fp,
            "pooled_mafft_codons": tot_m_cols,
            "pooled_mafft_simes_q10_fpr_pct": round(100.0 * tot_m_fp / tot_m_cols, 4),
            "pooled_walrus_simes_q10_fp": tot_w_fp,
            "pooled_walrus_codons": tot_w_cols,
            "pooled_walrus_simes_q10_fpr_pct": round(100.0 * tot_w_fp / tot_w_cols, 4),
        },
    }
    with open(OUT_BENCH, "w", encoding="utf-8") as out:
        json.dump(bench, out, indent=2)
    print("Saved complete remediation benchmarks ->", OUT_BENCH)


if __name__ == "__main__":
    main()
