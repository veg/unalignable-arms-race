#!/usr/bin/env python3
"""
Comprehensive Quantitative Synthesis for Option A ("Pure Mammalian Host-Virus Arms Races
and Viral Mimicry Across 80 Host-Virus Gene Families and 74 3D Atomic Co-Structures").

Zero Synthetic Mockery: 100% of counts, rates, odds ratios, p-values, confidence intervals,
leave-one-locus-out checks, and residue tables are computed directly from authentic
WALRUS (.walrus.json / .walrus.msa.fa), S-PRIME (.prime.json), and RCSB mmCIF coordinate
ground-truth files on disk.
"""

import json
import math
import os
import sys
from collections import Counter, defaultdict

import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu, norm, wilcoxon

sys.path.insert(0, "/Users/sergei/Projects/unalignable-arms-race/scripts")
from run_v2_remediation import bh_adjust
from run_v3_remediation import cmh_full, grantham_dist
from synthesize_full_study import (
    _site_component_pvals,
    compute_exch_sidak210_q,
    compute_pos_simes_q,
    compute_rate_2test_q,
    fit_logistic_3level_dist_rsa_gene_fe,
    fit_logistic_contact_rsa_gene_fe,
    is_nominal_pos_p05,
    map_msa_to_human,
    read_fasta_dict,
    safe_or_with_flag,
)

ROOT = "/Users/sergei/Projects/unalignable-arms-race"
GT_PATH = os.path.join(ROOT, "data", "ground_truth", "option_a_ground_truth.json")
RSA_PATH = os.path.join(ROOT, "data", "ground_truth", "option_a_rsa.json")
MAN_PATH = os.path.join(ROOT, "data", "ground_truth", "option_a_cohort_manifest.json")
RAW_DIR = os.path.join(ROOT, "data", "raw_cds")
WALRUS_DIR = os.path.join(ROOT, "results", "walrus")
PRIME_DIR = os.path.join(ROOT, "results", "prime")
LEGACY_DIR = os.path.join(ROOT, "results", "legacy_foil")
OUT_MASTER = os.path.join(ROOT, "results", "option_a_80gene_master_synthesis.json")

ARM_KEYS = ["Antiviral_Effector_Sensor", "Viral_Entry_Receptor", "Hijacked_Cellular_Hub"]

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

VIRAL_FAMILY_MIRRORS = [
    ("Coronaviruses", ["ACE2", "DPP4", "ANPEP", "ISG15"], ["RAE1", "YWHAZ", "TOMM70", "PAIP1", "G3BP1", "ZYG11B"]),
    ("Retroviruses (HIV/SIV)", ["CD4", "APOBEC3G", "APOBEC3H", "SAMHD1"], ["PPIA", "ELOB", "ELOC", "CUL5", "CCNT1", "CDK9", "PSIP1", "UNG", "HCK", "PDCD6IP"]),
    ("Influenza A/B", ["TRIM25", "ISG15"], ["ANP32A", "ANP32B", "IPO5", "KPNA1", "KPNA6", "CPSF4"]),
    ("Herpesviruses", ["NECTIN1", "EPHA2", "PDGFRA", "NRP2", "CR2"], ["GTF2B"]),
    ("Filo- & Paramyxoviruses", ["NPC1", "EFNB2", "NECTIN4"], ["KPNA5", "KPNA4"]),
    ("Entero- & Rhinoviruses", ["TRIM7", "CD55", "CDHR3", "ICAM1", "SCARB2"], ["ACBD3"]),
    ("DNA Tumor/Pox/Hepadna", ["SLC10A1", "CXADR", "CD46", "KIAA0319L", "STAT1", "IFNG"], ["DDB1", "UBE3A", "TP53", "PPP2R1A", "PPP1CA", "XRCC5"]),
]


def normalize_gt_entry(g_gt):
    L = len(g_gt["human_ref_seq"])
    g_gt["human_ref_aa_len"] = L
    g_gt["human_aa_len"] = L
    if "contact_4p5A_1idx" not in g_gt:
        c45 = sorted(int(x) for x in g_gt.get("contact_4p5A_positions", []))
        prox = sorted(int(x) for x in g_gt.get("proximal_4p5_8p0A_positions", []))
        dmap = {int(k): float(v) for k, v in (g_gt.get("min_distance_by_pos") or {}).items()}
        scaf = sorted(hp for hp, dv in dmap.items() if dv > 8.0)
        resolved = set(dmap.keys())
        unmod = sorted(hp for hp in range(1, L + 1) if hp not in resolved)
        g_gt["contact_4p5A_1idx"] = c45
        g_gt["proximal_4p5_8p0A_1idx"] = prox
        g_gt["resolved_scaffold_gt8A_1idx"] = scaf
        g_gt["unmodeled_disordered_1idx"] = unmod
    return g_gt


def top2_aas_at_col(seqs_list, col_1idx):
    cnt = Counter()
    s0 = (col_1idx - 1) * 3
    for s in seqs_list:
        cod = s[s0:s0 + 3]
        aa = CODON_TABLE.get(cod, "")
        if aa and aa != "*":
            cnt[aa] += 1
    top = cnt.most_common(3)
    return [a for a, _ in top]


def analyze_one_gene(gene, g_gt, mono_rsa, oligo_rsa):
    w = json.load(open(os.path.join(WALRUS_DIR, f"{gene}.walrus.json")))
    p = json.load(open(os.path.join(PRIME_DIR, f"{gene}.prime.json")))
    msa_path = os.path.join(WALRUS_DIR, f"{gene}.walrus.msa.fa")
    seqs_dict = read_fasta_dict(msa_path)
    seqs_list = list(seqs_dict.values())
    n_cols, n_taxa, col_to_human, col_float, human_to_col, occ = map_msa_to_human(msa_path)

    adm = w["input_admission_audit"]
    aln_net = w["alignment_and_network"]
    comp = w["compositional_audit"]
    gw = w["gene_wide_selection"]
    bridges = w.get("recombination_bridges", [])
    coev = w.get("coevolution_pairs", [])
    branches = w.get("branch_profiles", [])
    sites = w["site_atlas"]

    inserted_cols = [c for c in range(1, n_cols + 1) if col_to_human[c] is None and occ[c] >= (2.0 / max(1, n_taxa))]
    mean_gap_frac = float(np.mean([s.get("gap_fraction") or 0.0 for s in sites]))

    # S-PRIME extraction
    pdata = p["site_results"]["data"]
    prop_names = [pm["name"] for pm in p["properties"]]
    n_p_rows = p["site_results"]["row_count"]
    strict_chg = {pn: 0 for pn in prop_names}
    strict_con = {pn: 0 for pn in prop_names}
    site_strict_props = defaultdict(list)  # col_1idx -> list of (prop_name, lambda, adj_p)

    for idx in range(n_p_rows):
        c = int(pdata["site"][idx])
        for pn in prop_names:
            cls = pdata[f"class_{pn}"][idx]
            lam = pdata[f"lambda_{pn}"][idx]
            adjp = pdata[f"adj_p_{pn}"][idx]
            if cls == "Changing":
                strict_chg[pn] += 1
                site_strict_props[c].append((pn, float(lam or 0.0), float(adjp if adjp is not None else 1.0)))
            elif cls == "Conserved":
                strict_con[pn] += 1

    site_has_strict_chg = set(site_strict_props.keys())

    pos_simes_q = compute_pos_simes_q(w)
    rate_2test_q = compute_rate_2test_q(w)
    exch_sidak_q = compute_exch_sidak210_q(w)

    sel_flags = [bool(qv <= 0.10) for qv in pos_simes_q]
    rate_flags = [bool(qv <= 0.10) for qv in rate_2test_q]
    exch_flags = [bool(qv <= 0.10) for qv in exch_sidak_q]

    # Classify non-conservative (Grantham D > 50) vs conservative p3-only calls
    noncons_sel_flags = []
    for i in range(n_cols):
        if rate_flags[i]:
            noncons_sel_flags.append(True)
        elif sel_flags[i]:
            aas = top2_aas_at_col(seqs_list, i + 1)
            d_max = max((grantham_dist(aas[a], aas[b]) for a in range(len(aas)) for b in range(a + 1, len(aas))), default=0.0)
            noncons_sel_flags.append(d_max > 50.0)
        else:
            noncons_sel_flags.append(False)

    n_innov = int(sum(sel_flags))
    n_rate2 = int(sum(rate_flags))
    n_toggle_only = sum(1 for i in range(n_cols) if sel_flags[i] and not rate_flags[i])
    n_noncons_innov = int(sum(noncons_sel_flags))
    n_art_elim = sum(1 for s in sites if s.get("artifact_eliminated"))
    n_coev_q10 = sum(1 for cp in coev if (cp.get("bh_q_value") if cp.get("bh_q_value") is not None else 1.0) <= 0.10)
    spr_bridges = [b for b in bridges if b.get("routed_to_spr_tree")]

    admitted_pseudo = [
        {"name": t["name"], "status": t["status"], "reason": t["reason"], "stops_f0": t["internal_stops_frame0"]}
        for t in adm["taxa"]
        if t["status"] != "quarantined" and (t["internal_stops_frame0"] > 0 or "pseudo" in t["reason"].lower() or t["frame_offset"] != 0)
    ]
    pseudo_names = {x["name"] for x in admitted_pseudo}
    lof_branches = [b for b in branches if b.get("lof_flagged")]
    pseudo_tip_lof = [b["branch_name"] for b in lof_branches if b["branch_name"] in pseudo_names]
    stop_free_lof = [b["branch_name"] for b in lof_branches if b["branch_name"] not in pseudo_names]

    busted_p = gw.get("p_value")
    if busted_p is None:
        busted_p = gw.get("busted_p_value", gw.get("busted_e_p_value", 1.0))
    busted_p = float(busted_p) if busted_p is not None else 1.0

    # MAFFT progressive foil check if present
    mafft_info = None
    m_path = os.path.join(LEGACY_DIR, f"{gene}.mafft.walrus.json")
    if os.path.exists(m_path):
        jm = json.load(open(m_path))
        qm = compute_pos_simes_q(jm)
        mafft_info = {
            "msa_codons": jm["alignment_and_network"]["num_codons"],
            "simes3_q10_sites": int(np.sum(qm <= 0.10)),
        }

    # PDB structural zone summary
    pdb_audit = None
    contact_highlights = []
    if g_gt["pdb_summaries"]:
        c45_set = set(g_gt["contact_4p5A_1idx"])
        prox_set = set(g_gt["proximal_4p5_8p0A_1idx"])
        scaf_set = set(g_gt["resolved_scaffold_gt8A_1idx"])
        surf8_mono = {hp for hp in scaf_set if mono_rsa.get(hp, 0.0) >= 0.20}
        core8_mono = {hp for hp in scaf_set if mono_rsa.get(hp, 0.0) < 0.20}
        surf8_oligo = {hp for hp in scaf_set if oligo_rsa.get(hp, 0.0) >= 0.20}
        core8_oligo = {hp for hp in scaf_set if oligo_rsa.get(hp, 0.0) < 0.20}
        dmap = {int(k): float(v) for k, v in (g_gt.get("min_distance_by_pos") or {}).items()}

        def zone_stats(hset, rmap_use):
            hp_pres = [hp for hp in sorted(hset) if hp in human_to_col]
            cols = [human_to_col[hp] for hp in hp_pres]
            if not cols:
                return {"n": 0, "n_simes3": 0, "simes3_pct": 0.0, "n_rate2": 0, "rate2_pct": 0.0,
                        "n_noncons": 0, "noncons_pct": 0.0, "n_sprime": 0, "sprime_pct": 0.0,
                        "mean_gap_pct": 0.0, "mean_rsa": 0.0}
            ns3 = sum(1 for c in cols if sel_flags[c - 1])
            nr2 = sum(1 for c in cols if rate_flags[c - 1])
            nnc = sum(1 for c in cols if noncons_sel_flags[c - 1])
            nsp = sum(1 for c in cols if c in site_has_strict_chg)
            mg = 100.0 * float(np.mean([sites[c - 1].get("gap_fraction") or 0.0 for c in cols]))
            mr = float(np.mean([rmap_use.get(hp, 0.0) for hp in hp_pres]))
            return {
                "n": len(cols),
                "n_simes3": ns3, "simes3_pct": round(100.0 * ns3 / len(cols), 2),
                "n_rate2": nr2, "rate2_pct": round(100.0 * nr2 / len(cols), 2),
                "n_noncons": nnc, "noncons_pct": round(100.0 * nnc / len(cols), 2),
                "n_sprime": nsp, "sprime_pct": round(100.0 * nsp / len(cols), 2),
                "mean_gap_pct": round(mg, 2),
                "mean_rsa": round(mr, 4),
            }

        zc = zone_stats(c45_set, mono_rsa)
        zp = zone_stats(prox_set, mono_rsa)
        zs_m = zone_stats(surf8_mono, mono_rsa)
        zb_m = zone_stats(core8_mono, mono_rsa)
        zs_o = zone_stats(surf8_oligo, oligo_rsa)
        zb_o = zone_stats(core8_oligo, oligo_rsa)

        or_s3, hald_s3 = safe_or_with_flag(zc["n_simes3"], zc["n"] - zc["n_simes3"], zs_m["n_simes3"], zs_m["n"] - zs_m["n_simes3"])
        p_s3 = float(fisher_exact([[zc["n_simes3"], zc["n"] - zc["n_simes3"]], [zs_m["n_simes3"], zs_m["n"] - zs_m["n_simes3"]]])[1]) if zc["n"] > 0 and zs_m["n"] > 0 else None

        or_sp, hald_sp = safe_or_with_flag(zc["n_sprime"], zc["n"] - zc["n_sprime"], zs_m["n_sprime"], zs_m["n"] - zs_m["n_sprime"])
        p_sp = float(fisher_exact([[zc["n_sprime"], zc["n"] - zc["n_sprime"]], [zs_m["n_sprime"], zs_m["n"] - zs_m["n_sprime"]]])[1]) if zc["n"] > 0 and zs_m["n"] > 0 else None

        pdb_audit = {
            "pdbs": [x["pdb_id"] for x in g_gt["pdb_summaries"]],
            "partner_organisms": sorted({o for ps in g_gt["pdb_summaries"] for o in ps.get("partner_organisms", [])}),
            "contact_4p5A": zc,
            "proximal_4p5_8p0A": zp,
            "exposed_surface_gt8A_mono": zs_m,
            "buried_core_gt8A_mono": zb_m,
            "exposed_surface_gt8A_oligo": zs_o,
            "buried_core_gt8A_oligo": zb_o,
            "or_simes3_vs_surface": or_s3,
            "or_simes3_is_haldane": hald_s3,
            "p_simes3_vs_surface": p_s3,
            "or_sprime_vs_surface": or_sp,
            "or_sprime_is_haldane": hald_sp,
            "p_sprime_vs_surface": p_sp,
        }

        # Collect individual <= 4.5 A contact residue highlights (either WALRUS selected or strict S-PRIME shift)
        hum_seq = g_gt["human_ref_seq"]
        for hp in sorted(c45_set):
            if hp not in human_to_col:
                continue
            col = human_to_col[hp]
            is_s3 = sel_flags[col - 1]
            is_r2 = rate_flags[col - 1]
            sp_list = site_strict_props.get(col, [])
            if is_s3 or sp_list:
                aas = top2_aas_at_col(seqs_list, col)
                contact_highlights.append({
                    "gene": gene,
                    "arm": g_gt["arm"],
                    "pdb": pdb_audit["pdbs"][0],
                    "human_pos": hp,
                    "human_aa": hum_seq[hp - 1],
                    "msa_col": col,
                    "top_aas": aas,
                    "d_min_A": round(dmap.get(hp, 4.0), 2),
                    "simes3_q": round(float(pos_simes_q[col - 1]), 5),
                    "rate2_q": round(float(rate_2test_q[col - 1]), 5),
                    "is_simes3_q10": is_s3,
                    "is_rate2_q10": is_r2,
                    "sprime_shifts": [{"prop": pn, "lambda": round(lm, 3), "adj_p": ap} for pn, lm, ap in sp_list],
                })

    # Per-residue vectors for GLM / CMH / Bootstrap
    residue_rows = []
    if g_gt["pdb_summaries"]:
        c45_set = set(g_gt["contact_4p5A_1idx"])
        prox_set = set(g_gt["proximal_4p5_8p0A_1idx"])
        scaf_set = set(g_gt["resolved_scaffold_gt8A_1idx"])
        for hp in sorted(c45_set | prox_set | scaf_set):
            if hp not in human_to_col:
                continue
            col = human_to_col[hp]
            zone = "contact" if hp in c45_set else ("proximal" if hp in prox_set else "gt8A")
            residue_rows.append({
                "gene": gene,
                "arm": g_gt["arm"],
                "hpos": hp,
                "zone": zone,
                "rsa_mono": mono_rsa.get(hp, 0.0),
                "rsa_oligo": oligo_rsa.get(hp, 0.0),
                "simes3": int(sel_flags[col - 1]),
                "rate2": int(rate_flags[col - 1]),
                "noncons": int(noncons_sel_flags[col - 1]),
                "sprime": int(col in site_has_strict_chg),
                "gap_frac": float(sites[col - 1].get("gap_fraction") or 0.0),
            })

    rec = {
        "gene": gene,
        "arm": g_gt["arm"],
        "uniprot": g_gt.get("uniprot", ""),
        "protein_name": g_gt.get("protein_name", ""),
        "cohort_origin": g_gt.get("cohort_origin", ""),
        "has_pdb": bool(g_gt["pdb_summaries"]),
        "admitted_taxa": adm["admitted_sequences"],
        "human_aa": g_gt["human_ref_aa_len"],
        "msa_codons": n_cols,
        "non_human_inserted_cols": len(inserted_cols),
        "mean_gap_pct": round(100.0 * mean_gap_frac, 2),
        "branch_indel_events": int(aln_net.get("total_branch_indel_events", aln_net.get("branch_indel_events", 0))),
        "poa_artifacts_eliminated": n_art_elim,
        "gc3_drift_active": bool(comp.get("directional_drift_active", False)),
        "gc3_p": comp.get("gc3_kruskal_p_value"),
        "busted_e_p": busted_p,
        "innov_sites": n_innov,
        "innov_site_pct": round(100.0 * n_innov / max(1, n_cols), 2),
        "rate_2test_sites": n_rate2,
        "rate_2test_pct": round(100.0 * n_rate2 / max(1, n_cols), 2),
        "toggle_only_sites": n_toggle_only,
        "toggle_only_pct": round(100.0 * n_toggle_only / max(1, n_cols), 2),
        "noncons_innov_sites": n_noncons_innov,
        "noncons_innov_pct": round(100.0 * n_noncons_innov / max(1, n_cols), 2),
        "prime_strict_changing_sites": len(site_has_strict_chg),
        "prime_strict_changing_pct": round(100.0 * len(site_has_strict_chg) / max(1, n_cols), 2),
        "prime_strict_changing_by_prop": strict_chg,
        "prime_strict_conserved_by_prop": strict_con,
        "spr_routed_tracts": len(spr_bridges),
        "coev_pairs_q10": n_coev_q10,
        "admitted_pseudogenes": admitted_pseudo,
        "n_verified_pseudogenes": len(admitted_pseudo),
        "n_pseudo_tip_lof_flags": len(pseudo_tip_lof),
        "n_stop_free_lof_flags": len(stop_free_lof),
        "mafft_foil": mafft_info,
        "pdb_audit": pdb_audit,
    }
    return rec, residue_rows, contact_highlights


def evaluate_pdb_stratum(genes_sub, res_by_gene, metric="simes3", rsa_key="rsa_mono", run_boot=False, run_loo=False):
    tables_cmh = []
    rows_2lvl = []
    rows_3lvl = []
    c_sel = c_tot = p_sel = p_tot = s_sel = s_tot = b_sel = b_tot = 0
    per_gene_c_rates = []
    per_gene_s_rates = []

    for g in genes_sub:
        rlist = res_by_gene.get(g, [])
        if not rlist:
            continue
        c_rows = [r for r in rlist if r["zone"] == "contact"]
        p_rows = [r for r in rlist if r["zone"] == "proximal"]
        s_rows = [r for r in rlist if r["zone"] == "gt8A" and r[rsa_key] >= 0.20]
        b_rows = [r for r in rlist if r["zone"] == "gt8A" and r[rsa_key] < 0.20]

        ac = sum(r[metric] for r in c_rows)
        nc = len(c_rows)
        ap = sum(r[metric] for r in p_rows)
        np_ = len(p_rows)
        as_ = sum(r[metric] for r in s_rows)
        ns = len(s_rows)
        ab = sum(r[metric] for r in b_rows)
        nb = len(b_rows)

        c_sel += ac; c_tot += nc
        p_sel += ap; p_tot += np_
        s_sel += as_; s_tot += ns
        b_sel += ab; b_tot += nb

        if nc > 0 and ns > 0:
            tables_cmh.append((ac, nc - ac, as_, ns - as_))
            per_gene_c_rates.append(100.0 * ac / nc)
            per_gene_s_rates.append(100.0 * as_ / ns)

        # GLM rows: 2-level compares contact (<=4.5A) vs >8.0A scaffold adjusting continuously for RSA + gene FE
        for r in c_rows:
            rows_2lvl.append((1.0, r[rsa_key], g, float(r[metric]), r["hpos"]))
            rows_3lvl.append((1.0, 0.0, r[rsa_key], g, float(r[metric])))
        for r in p_rows:
            rows_3lvl.append((0.0, 1.0, r[rsa_key], g, float(r[metric])))
        for r in (s_rows + b_rows):
            rows_2lvl.append((0.0, r[rsa_key], g, float(r[metric]), r["hpos"]))
            rows_3lvl.append((0.0, 0.0, r[rsa_key], g, float(r[metric])))

    cmh_or, cmh_p_unc, cmh_p_cc = cmh_full(tables_cmh) if tables_cmh else (None, None, None)
    glm2 = fit_logistic_contact_rsa_gene_fe(rows_2lvl, run_boot=run_boot, n_boot=300) if c_sel > 0 else None
    glm3 = fit_logistic_3level_dist_rsa_gene_fe(rows_3lvl) if (c_sel > 0 or p_sel > 0) else None

    wilc_p = None
    if len(per_gene_c_rates) >= 5:
        diffs = [a - b for a, b in zip(per_gene_c_rates, per_gene_s_rates) if abs(a - b) > 1e-9]
        if diffs:
            wilc_p = float(wilcoxon(diffs, alternative="two-sided").pvalue)

    loo = None
    if run_loo and len(genes_sub) >= 4:
        loo_rows = {}
        for drop_g in genes_sub:
            sub_t = []
            for g in genes_sub:
                if g == drop_g:
                    continue
                rlist = res_by_gene.get(g, [])
                c_r = [r for r in rlist if r["zone"] == "contact"]
                s_r = [r for r in rlist if r["zone"] == "gt8A" and r[rsa_key] >= 0.20]
                if c_r and s_r:
                    ac = sum(r[metric] for r in c_r)
                    as_ = sum(r[metric] for r in s_r)
                    sub_t.append((ac, len(c_r) - ac, as_, len(s_r) - as_))
            o_l, pu_l, pc_l = cmh_full(sub_t)
            loo_rows[drop_g] = {"cmh_or": o_l, "p_unc": pu_l, "p_cc": pc_l}
        ors = [v["cmh_or"] for v in loo_rows.values()]
        ps = [v["p_unc"] for v in loo_rows.values()]
        loo = {
            "min_or": min(ors),
            "max_or": max(ors),
            "max_p_unc": max(ps),
            "drop_ACE2": loo_rows.get("ACE2"),
            "by_dropped_gene": loo_rows,
        }

    return {
        "n_genes": len(genes_sub),
        "n_paired_genes_with_surface": len(tables_cmh),
        "contact_4p5A": {"sel": c_sel, "tot": c_tot, "pct": round(100.0 * c_sel / max(1, c_tot), 2)},
        "proximal_4p5_8p0A": {"sel": p_sel, "tot": p_tot, "pct": round(100.0 * p_sel / max(1, p_tot), 2)},
        "surface_gt8A_rsa20": {"sel": s_sel, "tot": s_tot, "pct": round(100.0 * s_sel / max(1, s_tot), 2)},
        "buried_gt8A_rsa20": {"sel": b_sel, "tot": b_tot, "pct": round(100.0 * b_sel / max(1, b_tot), 2)},
        "cmh_or": cmh_or,
        "cmh_p_unc": cmh_p_unc,
        "cmh_p_cc": cmh_p_cc,
        "paired_wilcoxon_p": wilc_p,
        "glm_2level_rsa_fe": glm2,
        "glm_3level_dist_rsa_fe": glm3,
        "loo": loo,
    }


def main():
    gt_raw = json.load(open(GT_PATH))
    rsa_all = json.load(open(RSA_PATH))
    manifest = json.load(open(MAN_PATH))

    gt = {g: normalize_gt_entry(e) for g, e in gt_raw.items()}
    with open(GT_PATH, "w", encoding="utf-8") as f:
        json.dump(gt, f, indent=2)

    mono_all = {g: {int(k): float(v) for k, v in mp.items()} for g, mp in rsa_all["monomer"].items()}
    oligo_all = {g: {int(k): float(v) for k, v in mp.items()} for g, mp in rsa_all["oligomer"].items()}

    gene_records = []
    res_by_gene = {}
    all_highlights = []

    for g in sorted(gt.keys(), key=lambda x: (ARM_KEYS.index(gt[x]["arm"]), x)):
        rec, rrows, hlights = analyze_one_gene(g, gt[g], mono_all.get(g, {}), oligo_all.get(g, {}))
        gene_records.append(rec)
        res_by_gene[g] = rrows
        all_highlights.extend(hlights)

    # Compute 80-gene BH-adjusted BUSTED-E q-values across the entire panel!
    busted_pvec = np.array([r["busted_e_p"] for r in gene_records], dtype=np.float64)
    busted_qvec = bh_adjust(busted_pvec)
    for r, qv in zip(gene_records, busted_qvec):
        r["busted_bh_q80"] = round(float(qv), 6)

    by_arm = {ak: [r for r in gene_records if r["arm"] == ak] for ak in ARM_KEYS}
    rec_by_gene = {r["gene"]: r for r in gene_records}

    # 1. Whole-gene cohort summaries & Mann-Whitney / Fisher comparisons across 80 genes
    cohort_summary = {}
    for ak, sub in by_arm.items():
        n = len(sub)
        cohort_summary[ak] = {
            "n_genes": n,
            "n_pdb_genes": sum(1 for r in sub if r["has_pdb"]),
            "median_taxa": int(np.median([r["admitted_taxa"] for r in sub])),
            "total_codons": sum(r["msa_codons"] for r in sub),
            "total_inserted_cols": sum(r["non_human_inserted_cols"] for r in sub),
            "total_indel_events": sum(r["branch_indel_events"] for r in sub),
            "total_artifacts_pruned": sum(r["poa_artifacts_eliminated"] for r in sub),
            "mean_gap_pct": round(float(np.mean([r["mean_gap_pct"] for r in sub])), 2),
            "median_gap_pct": round(float(np.median([r["mean_gap_pct"] for r in sub])), 2),
            "mean_simes3_pct": round(float(np.mean([r["innov_site_pct"] for r in sub])), 2),
            "median_simes3_pct": round(float(np.median([r["innov_site_pct"] for r in sub])), 2),
            "mean_rate2_pct": round(float(np.mean([r["rate_2test_pct"] for r in sub])), 2),
            "mean_toggle_only_pct": round(float(np.mean([r["toggle_only_pct"] for r in sub])), 2),
            "busted_nom_p05_count": sum(1 for r in sub if r["busted_e_p"] <= 0.05),
            "busted_nom_p05_pct": round(100.0 * sum(1 for r in sub if r["busted_e_p"] <= 0.05) / n, 1),
            "busted_bh_q05_count": sum(1 for r in sub if r["busted_bh_q80"] <= 0.05),
            "busted_bh_q05_pct": round(100.0 * sum(1 for r in sub if r["busted_bh_q80"] <= 0.05) / n, 1),
            "total_sprime_strict_sites": sum(r["prime_strict_changing_sites"] for r in sub),
            "mean_sprime_strict_pct": round(float(np.mean([r["prime_strict_changing_pct"] for r in sub])), 2),
            "genes_with_sprime_shift": sum(1 for r in sub if r["prime_strict_changing_sites"] > 0),
            "sprime_changing_by_prop": {
                pn: sum(r["prime_strict_changing_by_prop"].get(pn, 0) for r in sub)
                for pn in gene_records[0]["prime_strict_changing_by_prop"]
            },
            "sprime_conserved_by_prop": {
                pn: sum(r["prime_strict_conserved_by_prop"].get(pn, 0) for r in sub)
                for pn in gene_records[0]["prime_strict_conserved_by_prop"]
            },
            "total_verified_pseudogenes": sum(r["n_verified_pseudogenes"] for r in sub),
            "genes_with_pseudogenes": [r["gene"] for r in sub if r["n_verified_pseudogenes"] > 0],
            "mean_stop_free_lof_branches": round(float(np.mean([r["n_stop_free_lof_flags"] for r in sub])), 2),
            "total_spr_tracts": sum(r["spr_routed_tracts"] for r in sub),
        }

    def compare_cohorts(fg_list, bg_list):
        a_b = sum(1 for r in fg_list if r["busted_bh_q80"] <= 0.05)
        c_b = sum(1 for r in bg_list if r["busted_bh_q80"] <= 0.05)
        or_b, hald_b = safe_or_with_flag(a_b, len(fg_list) - a_b, c_b, len(bg_list) - c_b)
        p_b = float(fisher_exact([[a_b, len(fg_list) - a_b], [c_b, len(bg_list) - c_b]])[1])
        return {
            "busted_q05_or": or_b,
            "busted_q05_is_haldane": hald_b,
            "busted_q05_fisher_p": p_b,
            "simes3_pct_mwu_p": float(mannwhitneyu([r["innov_site_pct"] for r in fg_list], [r["innov_site_pct"] for r in bg_list], alternative="two-sided").pvalue),
            "rate2_pct_mwu_p": float(mannwhitneyu([r["rate_2test_pct"] for r in fg_list], [r["rate_2test_pct"] for r in bg_list], alternative="two-sided").pvalue),
            "sprime_pct_mwu_p": float(mannwhitneyu([r["prime_strict_changing_pct"] for r in fg_list], [r["prime_strict_changing_pct"] for r in bg_list], alternative="two-sided").pvalue),
            "gap_pct_mwu_p": float(mannwhitneyu([r["mean_gap_pct"] for r in fg_list], [r["mean_gap_pct"] for r in bg_list], alternative="two-sided").pvalue),
            "stop_free_lof_mwu_p": float(mannwhitneyu([r["n_stop_free_lof_flags"] for r in fg_list], [r["n_stop_free_lof_flags"] for r in bg_list], alternative="two-sided").pvalue),
        }

    eff_list = by_arm["Antiviral_Effector_Sensor"]
    rec_list = by_arm["Viral_Entry_Receptor"]
    hub_list = by_arm["Hijacked_Cellular_Hub"]
    def_rec_list = eff_list + rec_list

    cohort_contrasts = {
        "effectors_vs_hubs": compare_cohorts(eff_list, hub_list),
        "receptors_vs_hubs": compare_cohorts(rec_list, hub_list),
        "defense_plus_receptors_vs_hubs": compare_cohorts(def_rec_list, hub_list),
        "effectors_vs_receptors": compare_cohorts(eff_list, rec_list),
    }

    # 2. 74-PDB Atomic Spatial Enrichment Suite (including Viral-Protein Antagonist vs Nucleic-Acid Sensor Groove split!)
    eff_pdb_genes = [r["gene"] for r in eff_list if r["has_pdb"]]
    eff_pdb_full = [g for g in eff_pdb_genes if g != "SAMHD1"]
    eff_vprot_all = [g for g in eff_pdb_genes if gt[g]["partner_mode"] == "viral"]
    eff_vprot_full = [g for g in eff_vprot_all if g != "SAMHD1"]
    eff_na_sensors = [g for g in eff_pdb_genes if gt[g]["partner_mode"] == "nucleic_acid"]
    rec_pdb_genes = [r["gene"] for r in rec_list if r["has_pdb"]]
    hub_pdb_genes = [r["gene"] for r in hub_list if r["has_pdb"]]
    comb_pdb_all = eff_pdb_genes + rec_pdb_genes
    comb_pdb_full = eff_pdb_full + rec_pdb_genes
    vprot_defrec_full = eff_vprot_full + rec_pdb_genes
    vprot_defrec_all = eff_vprot_all + rec_pdb_genes

    pdb_strata = {}
    for sname, glist, do_boot, do_loo in [
        ("Effectors_18_all", eff_pdb_genes, False, False),
        ("Effectors_17_full", eff_pdb_full, False, False),
        ("Effectors_ViralProt_10_all", eff_vprot_all, False, False),
        ("Effectors_ViralProt_9_full", eff_vprot_full, True, False),
        ("Sensors_NucleicAcid_8", eff_na_sensors, False, False),
        ("Receptors_24", rec_pdb_genes, True, True),
        ("ViralProt_DefRec_33_full", vprot_defrec_full, True, True),
        ("ViralProt_DefRec_34_all", vprot_defrec_all, False, True),
        ("Combined_Defense_Receptor_42_all", comb_pdb_all, False, True),
        ("Combined_Defense_Receptor_41_full", comb_pdb_full, True, True),
        ("Hijacked_Hubs_32", hub_pdb_genes, False, False),
    ]:
        pdb_strata[sname] = {
            "simes3_mono": evaluate_pdb_stratum(glist, res_by_gene, "simes3", "rsa_mono", run_boot=do_boot, run_loo=do_loo),
            "simes3_oligo": evaluate_pdb_stratum(glist, res_by_gene, "simes3", "rsa_oligo", run_boot=False, run_loo=False),
            "rate2_mono": evaluate_pdb_stratum(glist, res_by_gene, "rate2", "rsa_mono", run_boot=False, run_loo=False),
            "noncons_mono": evaluate_pdb_stratum(glist, res_by_gene, "noncons", "rsa_mono", run_boot=False, run_loo=False),
            "sprime_mono": evaluate_pdb_stratum(glist, res_by_gene, "sprime", "rsa_mono", run_boot=do_boot, run_loo=do_loo),
            "sprime_oligo": evaluate_pdb_stratum(glist, res_by_gene, "sprime", "rsa_oligo", run_boot=False, run_loo=False),
        }

    # 3. Cross-cohort Contact Contrasts (42 Defense+Receptor PDBs vs 32 Hijacked Hub PDBs, gene-level & permutation!)
    def contact_contrast(fg_genes, bg_genes, metric="simes3"):
        fg_c = [(sum(r[metric] for r in res_by_gene[g] if r["zone"] == "contact"),
                 sum(1 for r in res_by_gene[g] if r["zone"] == "contact")) for g in fg_genes]
        bg_c = [(sum(r[metric] for r in res_by_gene[g] if r["zone"] == "contact"),
                 sum(1 for r in res_by_gene[g] if r["zone"] == "contact")) for g in bg_genes]
        a = sum(x[0] for x in fg_c); n1 = sum(x[1] for x in fg_c)
        c = sum(x[0] for x in bg_c); n2 = sum(x[1] for x in bg_c)
        or_pool, is_hald = safe_or_with_flag(a, n1 - a, c, n2 - c)
        p_fish = float(fisher_exact([[a, n1 - a], [c, n2 - c]])[1])

        fg_rates = [100.0 * x[0] / max(1, x[1]) for x in fg_c]
        bg_rates = [100.0 * x[0] / max(1, x[1]) for x in bg_c]
        p_mwu = float(mannwhitneyu(fg_rates, bg_rates, alternative="two-sided").pvalue)

        fg_has = sum(1 for x in fg_c if x[0] > 0)
        bg_has = sum(1 for x in bg_c if x[0] > 0)
        or_gene, hald_gene = safe_or_with_flag(fg_has, len(fg_c) - fg_has, bg_has, len(bg_c) - bg_has)
        p_gene_fish = float(fisher_exact([[fg_has, len(fg_c) - fg_has], [bg_has, len(bg_c) - bg_has]])[1])

        # 50,000-draw Monte Carlo gene-label permutation test preserving intra-gene contact clustering!
        rng = np.random.default_rng(20261208)
        all_pairs = np.array(fg_c + bg_c, dtype=np.int64)
        k_fg = len(fg_c)
        obs_diff = (a / max(1, n1)) - (c / max(1, n2))
        n_perm = 50000
        exceed = 0
        for _ in range(n_perm):
            perm = rng.permutation(len(all_pairs))
            f_sub = all_pairs[perm[:k_fg]]
            b_sub = all_pairs[perm[k_fg:]]
            df = (np.sum(f_sub[:, 0]) / max(1, np.sum(f_sub[:, 1]))) - (np.sum(b_sub[:, 0]) / max(1, np.sum(b_sub[:, 1])))
            if abs(df) >= abs(obs_diff) - 1e-12:
                exceed += 1
        p_perm = float((exceed + 1) / (n_perm + 1))

        return {
            "fg_genes": len(fg_c), "fg_genes_with_hit": fg_has,
            "bg_genes": len(bg_c), "bg_genes_with_hit": bg_has,
            "fg_contacts": {"sel": a, "tot": n1, "pct": round(100.0 * a / max(1, n1), 2)},
            "bg_contacts": {"sel": c, "tot": n2, "pct": round(100.0 * c / max(1, n2), 2)},
            "fg_mean_gene_pct": round(float(np.mean(fg_rates)), 2),
            "bg_mean_gene_pct": round(float(np.mean(bg_rates)), 2),
            "pooled_or": or_pool, "pooled_or_is_haldane": is_hald, "pooled_fisher_p": p_fish,
            "per_gene_mwu_p": p_mwu,
            "gene_incidence_or": or_gene, "gene_incidence_is_haldane": hald_gene, "gene_incidence_fisher_p": p_gene_fish,
            "gene_cluster_perm50k_p": p_perm,
        }

    cross_pdb_contrasts = {
        "defense_receptor_42_vs_hubs_32_simes3": contact_contrast(comb_pdb_all, hub_pdb_genes, "simes3"),
        "defense_receptor_42_vs_hubs_32_rate2": contact_contrast(comb_pdb_all, hub_pdb_genes, "rate2"),
        "defense_receptor_42_vs_hubs_32_sprime": contact_contrast(comb_pdb_all, hub_pdb_genes, "sprime"),
        "receptors_24_vs_hubs_32_simes3": contact_contrast(rec_pdb_genes, hub_pdb_genes, "simes3"),
        "receptors_24_vs_hubs_32_sprime": contact_contrast(rec_pdb_genes, hub_pdb_genes, "sprime"),
        "effectors_18_vs_hubs_32_simes3": contact_contrast(eff_pdb_genes, hub_pdb_genes, "simes3"),
        "effectors_18_vs_hubs_32_sprime": contact_contrast(eff_pdb_genes, hub_pdb_genes, "sprime"),
    }

    # 4. Matched Viral-Family Host Mirrors
    viral_mirrors_out = []
    for fam_label, fg_g, bg_g in VIRAL_FAMILY_MIRRORS:
        fg_valid = [g for g in fg_g if g in res_by_gene]
        bg_valid = [g for g in bg_g if g in res_by_gene]
        fc_s3 = sum(sum(r["simes3"] for r in res_by_gene[g] if r["zone"] == "contact") for g in fg_valid)
        fc_sp = sum(sum(r["sprime"] for r in res_by_gene[g] if r["zone"] == "contact") for g in fg_valid)
        fc_n = sum(sum(1 for r in res_by_gene[g] if r["zone"] == "contact") for g in fg_valid)

        bc_s3 = sum(sum(r["simes3"] for r in res_by_gene[g] if r["zone"] == "contact") for g in bg_valid)
        bc_sp = sum(sum(r["sprime"] for r in res_by_gene[g] if r["zone"] == "contact") for g in bg_valid)
        bc_n = sum(sum(1 for r in res_by_gene[g] if r["zone"] == "contact") for g in bg_valid)

        viral_mirrors_out.append({
            "viral_family": fam_label,
            "defense_receptor_genes": fg_valid,
            "hijacked_hub_genes": bg_valid,
            "fg_contact_n": fc_n,
            "fg_simes3": fc_s3,
            "fg_simes3_pct": round(100.0 * fc_s3 / max(1, fc_n), 2),
            "fg_sprime": fc_sp,
            "fg_sprime_pct": round(100.0 * fc_sp / max(1, fc_n), 2),
            "bg_contact_n": bc_n,
            "bg_simes3": bc_s3,
            "bg_simes3_pct": round(100.0 * bc_s3 / max(1, bc_n), 2),
            "bg_sprime": bc_sp,
            "bg_sprime_pct": round(100.0 * bc_sp / max(1, bc_n), 2),
        })

    all_highlights.sort(key=lambda x: (0 if (x["is_simes3_q10"] and x["sprime_shifts"]) else (1 if x["is_simes3_q10"] else 2), x["simes3_q"]))

    master = {
        "total_genes": len(gene_records),
        "total_pdb_genes": sum(1 for r in gene_records if r["has_pdb"]),
        "total_resolved_pdb_residues": sum(len(v) for v in res_by_gene.values()),
        "cohort_summary": cohort_summary,
        "cohort_contrasts": cohort_contrasts,
        "pdb_strata": pdb_strata,
        "cross_pdb_contrasts": cross_pdb_contrasts,
        "viral_family_mirrors": viral_mirrors_out,
        "contact_highlights": all_highlights,
        "genes": gene_records,
    }
    with open(OUT_MASTER, "w", encoding="utf-8") as f:
        json.dump(master, f, indent=2)

    print("=== OPTION A 80-GENE MASTER SYNTHESIS COMPLETE ===")
    for ak, cs in cohort_summary.items():
        print(f"  {ak:26s}: n={cs['n_genes']:2d} (PDB={cs['n_pdb_genes']:2d}) | BUSTED q<=0.05: {cs['busted_bh_q05_count']:2d}/{cs['n_genes']:2d} ({cs['busted_bh_q05_pct']:4.1f}%) "
              f"| Simes3={cs['mean_simes3_pct']:.2f}% | S-PRIME={cs['total_sprime_strict_sites']:3d} sites ({cs['mean_sprime_strict_pct']:.2f}%) | Gap={cs['mean_gap_pct']:.2f}% | Pseudo={cs['total_verified_pseudogenes']}")
    print("\n--- 80-Gene Cohort Contrasts ---")
    for k, v in cohort_contrasts.items():
        print(f"  {k:34s}: BUSTED OR={v['busted_q05_or']} (p={v['busted_q05_fisher_p']:.3e}) | Simes3 MWU p={v['simes3_pct_mwu_p']:.3e} | S-PRIME MWU p={v['sprime_pct_mwu_p']:.3e}")
    print("\n--- 74-PDB Spatial Enrichment (<=4.5A Contact vs >8A Accessible Surface RSA>=20%) ---")
    for sn in ("Effectors_ViralProt_9_full", "Sensors_NucleicAcid_8", "Receptors_24", "ViralProt_DefRec_33_full", "Combined_Defense_Receptor_41_full", "Hijacked_Hubs_32"):
        s3 = pdb_strata[sn]["simes3_mono"]
        sp = pdb_strata[sn]["sprime_mono"]
        print(f"  {sn:35s} Simes3 : c={s3['contact_4p5A']['sel']:2d}/{s3['contact_4p5A']['tot']:3d} ({s3['contact_4p5A']['pct']:5.2f}%) vs surf={s3['surface_gt8A_rsa20']['sel']:3d}/{s3['surface_gt8A_rsa20']['tot']:4d} ({s3['surface_gt8A_rsa20']['pct']:5.2f}%) | CMH OR={s3['cmh_or']} (p={s3['cmh_p_unc']}) | GLM OR={s3['glm_2level_rsa_fe']['or_contact'] if s3['glm_2level_rsa_fe'] else None} (p={s3['glm_2level_rsa_fe']['p_contact_two_sided'] if s3['glm_2level_rsa_fe'] else None})")
        print(f"  {sn:35s} S-PRIME: c={sp['contact_4p5A']['sel']:2d}/{sp['contact_4p5A']['tot']:3d} ({sp['contact_4p5A']['pct']:5.2f}%) vs surf={sp['surface_gt8A_rsa20']['sel']:3d}/{sp['surface_gt8A_rsa20']['tot']:4d} ({sp['surface_gt8A_rsa20']['pct']:5.2f}%) | CMH OR={sp['cmh_or']} (p={sp['cmh_p_unc']}) | GLM OR={sp['glm_2level_rsa_fe']['or_contact'] if sp['glm_2level_rsa_fe'] else None} (p={sp['glm_2level_rsa_fe']['p_contact_two_sided'] if sp['glm_2level_rsa_fe'] else None})")
        if s3["loo"]:
            print(f"     -> Simes3 LOO min/max OR=({s3['loo']['min_or']}, {s3['loo']['max_or']}), max p={s3['loo']['max_p_unc']:.4g}, drop_ACE2={s3['loo']['drop_ACE2']}")
        if sp["loo"]:
            print(f"     -> S-PRIME LOO min/max OR=({sp['loo']['min_or']}, {sp['loo']['max_or']}), max p={sp['loo']['max_p_unc']:.4g}, drop_ACE2={sp['loo']['drop_ACE2']}")
    print("\n--- Cross-PDB Defense/Receptor vs Hijacked Hub Contacts ---")
    for k, v in cross_pdb_contrasts.items():
        print(f"  {k:42s}: fg={v['fg_contacts']['sel']}/{v['fg_contacts']['tot']} ({v['fg_contacts']['pct']}%) vs bg={v['bg_contacts']['sel']}/{v['bg_contacts']['tot']} ({v['bg_contacts']['pct']}%) | MWU p={v['per_gene_mwu_p']:.3e} | Gene-perm p={v['gene_cluster_perm50k_p']:.3e}")


if __name__ == "__main__":
    main()
