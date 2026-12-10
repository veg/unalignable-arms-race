#!/usr/bin/env python3
"""
Formal biophysical and 3D structural validation of S-PRIME property shifts
across the 80 mammalian host-virus gene families and 41 full-domain
defense/receptor human-viral PDB complexes (12,901 resolved residues).

100% empirical output read directly from disk (no hardcoded estimates).
"""

import json
import os
import sys
import numpy as np
from scipy import stats

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from synthesize_full_study import map_msa_to_human

MASTER_JSON = os.path.join(ROOT, "results", "option_a_80gene_master_synthesis.json")
GT_JSON = os.path.join(ROOT, "data", "ground_truth", "option_a_ground_truth.json")
RSA_JSON = os.path.join(ROOT, "data", "ground_truth", "option_a_rsa.json")
OUT_JSON = os.path.join(ROOT, "results", "sprime_biophysical_validation.json")

PROPS = [
    "Isoelectric_Point_pI",
    "AlphaHelix_Propensity_ChouFasman",
    "BetaSheet_Propensity_ChouFasman",
    "Volume_Angstrom3",
    "Hydrophobicity_KyteDoolittle",
]


def main():
    master = json.load(open(MASTER_JSON))
    gt = json.load(open(GT_JSON))
    rsa_mono = json.load(open(RSA_JSON))["monomer"]

    # 1. 80-gene axis symmetry breaking (changing vs. conserved across all properties)
    chg_tot = {p: 0 for p in PROPS}
    con_tot = {p: 0 for p in PROPS}
    for v in master["cohort_summary"].values():
        for p in PROPS:
            chg_tot[p] += int(v["sprime_changing_by_prop"][p])
            con_tot[p] += int(v["sprime_conserved_by_prop"][p])

    by_prop = {}
    for p in PROPS:
        c, k = chg_tot[p], con_tot[p]
        p_bin = float(stats.binomtest(c, c + k, 0.5).pvalue) if (c + k) > 0 else 1.0
        by_prop[p] = {
            "changing": c,
            "conserved": k,
            "changing_pct": round(100.0 * c / (c + k), 2) if (c + k) > 0 else 0.0,
            "conserved_pct": round(100.0 * k / (c + k), 2) if (c + k) > 0 else 0.0,
            "two_sided_binomial_p": p_bin,
        }

    surf_chg = sum(chg_tot[p] for p in PROPS[:3])
    surf_con = sum(con_tot[p] for p in PROPS[:3])
    core_chg = sum(chg_tot[p] for p in PROPS[3:])
    core_con = sum(con_tot[p] for p in PROPS[3:])
    or_sc, p_sc = stats.fisher_exact([[surf_chg, surf_con], [core_chg, core_con]])

    # 2. 3D structural localization across all 41 full-domain defense/receptor complexes
    rows = []
    for g in master["genes"]:
        if not g["has_pdb"] or g["arm"] == "Hijacked_Cellular_Hub" or g["gene"] == "SAMHD1":
            continue
        gn = g["gene"]
        gtg = gt[gn]
        cset = set(gtg.get("contact_4p5A_1idx", []))
        pset = set(gtg.get("proximal_4p5_8p0A_1idx", []))
        sset = set(gtg.get("resolved_scaffold_gt8A_1idx", []))
        rmap = {int(k): float(v) for k, v in rsa_mono.get(gn, {}).items()}
        pj = json.load(open(os.path.join(ROOT, "results", "prime", f"{gn}.prime.json")))
        pd_data = pj["site_results"]["data"]
        site_to_row = {int(pd_data["site"][k]): k for k in range(pj["site_results"]["row_count"])}
        h2c = map_msa_to_human(os.path.join(ROOT, "results", "walrus", f"{gn}.walrus.msa.fa"))[4]
        for hp in sorted(cset | pset | sset):
            if hp not in h2c or hp not in rmap:
                continue
            col = h2c[hp]
            if col not in site_to_row:
                continue
            rk = site_to_row[col]
            zone = "contact" if hp in cset else ("prox" if hp in pset else ("surface" if rmap[hp] >= 0.20 else "core"))
            chg = [p for p in PROPS if pd_data[f"class_{p}"][rk] == "Changing"]
            con = [p for p in PROPS if pd_data[f"class_{p}"][rk] == "Conserved"]
            rows.append({
                "gene": gn, "arm": g["arm"], "hp": hp, "zone": zone, "rsa": rmap[hp],
                "any_chg": len(chg) > 0, "any_con": len(con) > 0,
            })

    chg_rsa = [r["rsa"] for r in rows if r["any_chg"]]
    con_rsa = [r["rsa"] for r in rows if r["any_con"] and not r["any_chg"]]
    bg_rsa = [r["rsa"] for r in rows if not r["any_chg"] and not r["any_con"]]

    c45 = [r for r in rows if r["zone"] == "contact"]
    core = [r for r in rows if r["zone"] == "core"]
    cc = sum(r["any_chg"] for r in c45)
    ck = sum(r["any_con"] and not r["any_chg"] for r in c45)
    bc = sum(r["any_chg"] for r in core)
    bk = sum(r["any_con"] and not r["any_chg"] for r in core)
    or_cc, p_cc = stats.fisher_exact([[cc, ck], [bc, bk]])

    # 3. 3-way classification across all 24 solved viral entry receptors
    receptors = [g for g in master["genes"] if g["arm"] == "Viral_Entry_Receptor"]
    contact_remodeling = sorted([r["gene"] for r in receptors if r["pdb_audit"]["contact_4p5A"]["n_simes3"] > 0])
    elsewhere_evolving = sorted([
        r["gene"] for r in receptors
        if r["pdb_audit"]["contact_4p5A"]["n_simes3"] == 0 and r["busted_bh_q80"] <= 0.05 and r["innov_site_pct"] >= 1.0
    ])
    frozen_developmental = sorted([
        r["gene"] for r in receptors
        if r["gene"] not in set(contact_remodeling) and r["gene"] not in set(elsewhere_evolving)
    ])

    out = {
        "axis_symmetry_80genes": {
            "by_property": by_prop,
            "surface_axes_changing": surf_chg,
            "surface_axes_conserved": surf_con,
            "core_axes_changing": core_chg,
            "core_axes_conserved": core_con,
            "fisher_or": round(float(or_sc), 4),
            "fisher_p": float(p_sc),
        },
        "structural_validation_41_complexes": {
            "n_resolved_residues": len(rows),
            "changing_n": len(chg_rsa),
            "changing_median_rsa": round(float(np.median(chg_rsa)), 4),
            "conserved_only_n": len(con_rsa),
            "conserved_only_median_rsa": round(float(np.median(con_rsa)), 4),
            "background_n": len(bg_rsa),
            "background_median_rsa": round(float(np.median(bg_rsa)), 4),
            "mwu_p_changing_vs_conserved_rsa": float(stats.mannwhitneyu(chg_rsa, con_rsa)[1]),
            "mwu_p_changing_vs_background_rsa": float(stats.mannwhitneyu(chg_rsa, bg_rsa)[1]),
            "contacts_4p5A_changing": cc,
            "contacts_4p5A_conserved_only": ck,
            "buried_core_changing": bc,
            "buried_core_conserved_only": bk,
            "fisher_or_contact_vs_core_inversion": round(float(or_cc), 4),
            "fisher_p_contact_vs_core_inversion": float(p_cc),
        },
        "viral_entry_receptors_3way_partition": {
            "contact_remodeling_10": contact_remodeling,
            "elsewhere_evolving_6": elsewhere_evolving,
            "elsewhere_evolving_site_pct_range": [
                min(r["innov_site_pct"] for r in receptors if r["gene"] in elsewhere_evolving),
                max(r["innov_site_pct"] for r in receptors if r["gene"] in elsewhere_evolving),
            ],
            "elsewhere_evolving_max_busted_q": max(r["busted_bh_q80"] for r in receptors if r["gene"] in elsewhere_evolving),
            "frozen_developmental_8": frozen_developmental,
            "frozen_developmental_site_pct_range": [
                min(r["innov_site_pct"] for r in receptors if r["gene"] in frozen_developmental),
                max(r["innov_site_pct"] for r in receptors if r["gene"] in frozen_developmental),
            ],
        },
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
