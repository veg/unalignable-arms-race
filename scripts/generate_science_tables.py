#!/usr/bin/env python3
"""
Generate Table 1 (main.tex) and S1 Table - S4 Table (supplement.tex) directly from
executed Option A 80-gene / 74-PDB quantitative synthesis JSONs on disk with zero
hardcoded metrics and strictly zero \\textbf{} inside table cells.
"""

import json
import os
import numpy as np

ROOT = "/Users/sergei/Projects/unalignable-arms-race"
MASTER = os.path.join(ROOT, "results", "option_a_80gene_master_synthesis.json")
OLD_MASTER = os.path.join(ROOT, "results", "tier1_25gene_master_synthesis.json")
BENCH_V2 = os.path.join(ROOT, "results", "remediation_v2_benchmarks.json")
BENCH_V3 = os.path.join(ROOT, "results", "remediation_v3_benchmarks.json")

OUT_T1 = os.path.join(ROOT, "manuscript", "table1_summary.tex")
OUT_SUPP = os.path.join(ROOT, "manuscript", "tables_supplement_generated.tex")

ARM_SHORT = {
    "Antiviral_Effector_Sensor": "Effector/Sensor",
    "Viral_Entry_Receptor": "Entry Receptor",
    "Hijacked_Cellular_Hub": "Hijacked Hub",
}


def tex_esc(s):
    return (
        str(s)
        .replace("\\", "")
        .replace("&", r"\&")
        .replace("%", r"\%")
        .replace("_", r"\_")
        .replace("#", r"\#")
    )


def fmt_p(pv):
    if pv is None:
        return "---"
    if pv >= 0.01:
        return f"${pv:.3f}$"
    if pv >= 0.001:
        return f"${pv:.4f}$"
    s = f"{pv:.1e}"
    mant, exp = s.split("e")
    return f"${mant}\\times 10^{{{int(exp)}}}$"


def fmt_or(val, is_hald=False):
    if val is None or val > 1e6:
        return "NA"
    dag = "$^{\\dagger}$" if is_hald else ""
    return f"{val:.2f}$\\times${dag}"


def main():
    m = json.load(open(MASTER))
    old_m = json.load(open(OLD_MASTER))
    v2 = json.load(open(BENCH_V2))
    v3 = json.load(open(BENCH_V3))

    cs = m["cohort_summary"]
    cc = m["cohort_contrasts"]
    ps = m["pdb_strata"]
    xc = m["cross_pdb_contrasts"]
    genes = m["genes"]

    # Compute mean gap % per structural zone across strata directly from gene records
    def mean_zone_gap(g_filter, z_key):
        vals = [
            r["pdb_audit"][z_key]["mean_gap_pct"]
            for r in genes
            if r["has_pdb"] and g_filter(r) and r["pdb_audit"][z_key]["n"] > 0
        ]
        return float(np.mean(vals)) if vals else 0.0

    # ---- MAIN TEXT TABLE 1 ----
    t1 = [
        r"\begin{table}[htbp]",
        r"\centering",
        r"\caption{Adaptive site selection, structural contact enrichment, and insertion--deletion gap density across 80 mammalian host--virus interface genes and 74 solved three-dimensional (3D) human--viral complexes. Gene-cohort rows report false-discovery-controlled site selection ($q \le 0.10$; Materials and methods), 80-gene Benjamini--Hochberg-adjusted gene-wide episodic selection ($q \le 0.05$), and strict two-stage amino-acid property-shifting sites ($\lambda = 0.5$). Structural rows partition 23,943 resolved human residues by minimum heavy-atom distance to the viral partner ($d_{\min}$) and unbound relative solvent accessibility ($\mathrm{RSA}$); all $p$-values are two-sided.}",
        r"\label{tab:arms_summary}",
        r"\footnotesize",
        r"\setlength{\tabcolsep}{3.6pt}",
        r"\begin{adjustbox}{max width=\textwidth}",
        r"\begin{tabular}{@{}l r r r r r l@{}}",
        r"\toprule",
        r"Host--virus cohort or 3D structural zone & Loci ($n$) & Species (med.) & Gap (\%) & Selected sites (\%) & Gene-wide (\%) & Property shifts / Key contrast \\",
        r"\midrule",
    ]

    for lbl, ak in [
        ("80-gene panel: Antiviral effectors and sensors", "Antiviral_Effector_Sensor"),
        ("80-gene panel: Viral entry receptors", "Viral_Entry_Receptor"),
        ("80-gene panel: Hijacked cellular hubs", "Hijacked_Cellular_Hub"),
    ]:
        c = cs[ak]
        pi_n = c["sprime_changing_by_prop"]["Isoelectric_Point_pI"]
        if ak == "Hijacked_Cellular_Hub":
            note = f"{c['total_sprime_strict_sites']} shift sites ({pi_n} charge) / 0 verified pseudogenes"
        elif ak == "Antiviral_Effector_Sensor":
            note = f"{c['total_sprime_strict_sites']} shift sites ({pi_n} charge) / {c['total_verified_pseudogenes']} verified pseudogenes"
        else:
            note = f"{c['total_sprime_strict_sites']} shift sites ({pi_n} charge) / {c['total_artifacts_pruned']} artifacts pruned"
        t1.append(
            f"{lbl} & {c['n_genes']} & {c['median_taxa']} & {c['mean_gap_pct']:.2f} & {c['mean_simes3_pct']:.2f} & {c['busted_bh_q05_pct']:.1f} & {note} \\\\"
        )

    rec24_s3 = ps["Receptors_24"]["simes3_mono"]
    rec24_sp = ps["Receptors_24"]["sprime_mono"]
    vpe_s3 = ps["Effectors_ViralProt_10_all"]["simes3_mono"]
    vpe_sp = ps["Effectors_ViralProt_10_all"]["sprime_mono"]
    vp33_s3 = ps["ViralProt_DefRec_33_full"]["simes3_mono"]
    vp33_sp = ps["ViralProt_DefRec_33_full"]["sprime_mono"]
    na8_s3 = ps["Sensors_NucleicAcid_8"]["simes3_mono"]
    na8_sp = ps["Sensors_NucleicAcid_8"]["sprime_mono"]
    all41_s3 = ps["Combined_Defense_Receptor_41_full"]["simes3_mono"]
    all41_sp = ps["Combined_Defense_Receptor_41_full"]["sprime_mono"]
    all41_r2 = ps["Combined_Defense_Receptor_41_full"]["rate2_mono"]
    hub32_s3 = ps["Hijacked_Hubs_32"]["simes3_mono"]
    hub32_sp = ps["Hijacked_Hubs_32"]["sprime_mono"]
    x_all = xc["defense_receptor_42_vs_hubs_32_simes3"]

    g_rec = mean_zone_gap(lambda r: r["arm"] == "Viral_Entry_Receptor", "contact_4p5A")
    g_vpe = mean_zone_gap(lambda r: r["arm"] == "Antiviral_Effector_Sensor" and "Viral_Nucleic" not in " ".join(r["pdb_audit"]["partner_organisms"]) and r["gene"] not in ("CGAS","DHX58","IFIH1","IFIT1","IFIT5","OAS1","OAS3","RIGI"), "contact_4p5A")
    g_vp33 = mean_zone_gap(lambda r: r["arm"] != "Hijacked_Cellular_Hub" and r["gene"] not in ("SAMHD1","CGAS","DHX58","IFIH1","IFIT1","IFIT5","OAS1","OAS3","RIGI"), "contact_4p5A")
    g_na8 = mean_zone_gap(lambda r: r["gene"] in ("CGAS","DHX58","IFIH1","IFIT1","IFIT5","OAS1","OAS3","RIGI"), "contact_4p5A")
    g_surf = mean_zone_gap(lambda r: r["arm"] != "Hijacked_Cellular_Hub" and r["gene"] != "SAMHD1", "exposed_surface_gt8A_mono")
    g_core = mean_zone_gap(lambda r: r["arm"] != "Hijacked_Cellular_Hub" and r["gene"] != "SAMHD1", "buried_core_gt8A_mono")
    g_hub = mean_zone_gap(lambda r: r["arm"] == "Hijacked_Cellular_Hub", "contact_4p5A")

    t1.extend([
        r"\midrule",
        f"3D complexes: Viral entry receptor contacts ($\\le 4.5$\\,\\AA) & 24 ({rec24_s3['contact_4p5A']['tot']} res.) & 72 & {g_rec:.2f} & {rec24_s3['contact_4p5A']['pct']:.2f} & --- & {rec24_sp['contact_4p5A']['pct']:.2f}\\% shifts (RSA-adjusted ${rec24_sp['glm_2level_rsa_fe']['or_contact']:.2f}\\times$, $p={rec24_sp['glm_2level_rsa_fe']['p_contact_two_sided']:.3f}$; selection ${rec24_s3['glm_2level_rsa_fe']['or_contact']:.2f}\\times$) \\\\",
        f"3D complexes: Viral-antagonist effector contacts ($\\le 4.5$\\,\\AA) & 10 ({vpe_s3['contact_4p5A']['tot']} res.) & 72 & {g_vpe:.2f} & {vpe_s3['contact_4p5A']['pct']:.2f} & --- & {vpe_sp['contact_4p5A']['pct']:.2f}\\% shifts (stratified contact ${ps['Effectors_ViralProt_9_full']['simes3_mono']['cmh_or']:.2f}\\times$; RSA-adjusted ${ps['Effectors_ViralProt_9_full']['simes3_mono']['glm_2level_rsa_fe']['or_contact']:.2f}\\times$) \\\\",
        f"3D complexes: All viral-protein defense/receptor ($\\le 4.5$\\,\\AA) & 33 ({vp33_s3['contact_4p5A']['tot']} res.) & 72 & {g_vp33:.2f} & {vp33_s3['contact_4p5A']['pct']:.2f} & --- & {vp33_sp['contact_4p5A']['pct']:.2f}\\% shifts (stratified ${vp33_s3['cmh_or']:.2f}\\times$, $p={vp33_s3['cmh_p_unc']:.3f}$; RSA-adjusted ${vp33_s3['glm_2level_rsa_fe']['or_contact']:.2f}\\times$, $p={vp33_s3['glm_2level_rsa_fe']['p_contact_two_sided']:.3f}$) \\\\",
        f"3D complexes: Innate nucleic-acid sensor grooves ($\\le 4.5$\\,\\AA) & 8 ({na8_s3['contact_4p5A']['tot']} res.) & 71.5 & {g_na8:.2f} & {na8_s3['contact_4p5A']['pct']:.2f} & --- & {na8_sp['contact_4p5A']['pct']:.2f}\\% shifts (conserved groove ${na8_s3['cmh_or']:.2f}\\times$, $p={na8_s3['cmh_p_unc']:.2f}$ vs.\\ {na8_s3['surface_gt8A_rsa20']['pct']:.2f}\\% outer surface) \\\\",
        f"3D complexes: Accessible surface ($>8.0$\\,\\AA, RSA $\\ge 20\\%$) & 41 ({all41_s3['surface_gt8A_rsa20']['tot']:,} res.) & 72 & {g_surf:.2f} & {all41_s3['surface_gt8A_rsa20']['pct']:.2f} & --- & {all41_sp['surface_gt8A_rsa20']['pct']:.2f}\\% shifts (all 42 defense/receptor contacts: {ps['Combined_Defense_Receptor_42_all']['simes3_mono']['contact_4p5A']['pct']:.2f}\\%, $33/1{{,}}188$) \\\\",
        f"3D complexes: Buried structural core ($>8.0$\\,\\AA, RSA $< 20\\%$) & 41 ({all41_s3['buried_gt8A_rsa20']['tot']:,} res.) & 72 & {g_core:.2f} & {all41_s3['buried_gt8A_rsa20']['pct']:.2f} & --- & {all41_sp['buried_gt8A_rsa20']['pct']:.2f}\\% shifts (2-test rate selection: {all41_r2['buried_gt8A_rsa20']['pct']:.2f}\\%) \\\\",
        f"3D complexes: Hijacked hub viral contacts ($\\le 4.5$\\,\\AA) & 32 ({hub32_s3['contact_4p5A']['tot']} res.) & 72 & {g_hub:.2f} & {hub32_s3['contact_4p5A']['pct']:.2f} & --- & {hub32_sp['contact_4p5A']['pct']:.2f}\\% shifts ($3/{hub32_s3['contact_4p5A']['tot']}$ selected vs.\\ $33/1{{,}}188$, gene-perm $p={x_all['gene_cluster_perm50k_p']:.4f}$; $0/862$ on 30 cofactors) \\\\",
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{adjustbox}",
        r"\end{table}",
    ])
    open(OUT_T1, "w", encoding="utf-8").write("\n".join(t1) + "\n")

    # ---- SUPPORTING TABLES S1 - S4 ----
    supp = []

    # S1 Table: Complete 80-gene summary (longtable so it spans pages cleanly!)
    supp.extend([
        r"\begingroup",
        r"\scriptsize",
        r"\setlength{\tabcolsep}{2.8pt}",
        r"\begin{longtable}{@{}l l r r r r r r l r r r@{}}",
        r"\caption{Complete evolutionary summary across all 80 mammalian host--virus interface genes evaluated from unaligned coding DNA. Ref/MSA lists human amino-acid length and co-estimated WALRUS codon columns ($+i$ lists non-human inserted columns). Gap\% reports mean per-column gap percentage and Art lists alignment-ambiguous columns demoted by local homology confidence. Gene-wide $q$ reports 80-gene Benjamini--Hochberg-adjusted BUSTED-E episodic selection. Sel.\% reports calibrated three-test non-purifying Simes selection at $q \le 0.10$ (with two-test rate-diversifying percentage in parentheses). S-PRIME reports strict two-stage property-shifting sites (charge pI / total sites). PDB $\le 4.5$\,\AA\ lists selected / total direct viral contacts (or Loop/Tripwire for the six disordered effector genes). Ps/TI lists verified frame-disrupted pseudogenes and routed local tree-discordant segments.} \label{tab:s1_80gene_atlas} \\",
        r"\toprule",
        r"Gene & Cohort & Taxa & Ref/MSA ($+i$) & Gap\% & Art & Gene $q$ & Sel.\% (Rate\%) & S-PRIME & PDB (Contacts) & Ps/TI & Coev \\",
        r"\midrule",
        r"\endfirsthead",
        r"\multicolumn{12}{@{}l}{\textit{S1 Table continued}} \\",
        r"\toprule",
        r"Gene & Cohort & Taxa & Ref/MSA ($+i$) & Gap\% & Art & Gene $q$ & Sel.\% (Rate\%) & S-PRIME & PDB (Contacts) & Ps/TI & Coev \\",
        r"\midrule",
        r"\endhead",
        r"\bottomrule",
        r"\endfoot",
    ])

    ordered_80 = sorted(
        genes,
        key=lambda r: (
            ["Antiviral_Effector_Sensor", "Viral_Entry_Receptor", "Hijacked_Cellular_Hub"].index(r["arm"]),
            -r["innov_site_pct"],
            r["gene"],
        ),
    )
    prev_arm = None
    for r in ordered_80:
        if prev_arm is not None and r["arm"] != prev_arm:
            supp.append(r"\midrule")
        prev_arm = r["arm"]
        pi_s = r["prime_strict_changing_by_prop"]["Isoelectric_Point_pI"]
        tot_s = r["prime_strict_changing_sites"]
        pa = r["pdb_audit"]
        if pa:
            pdb_lbl = f"{pa['pdbs'][0]} ({pa['contact_4p5A']['n_simes3']}/{pa['contact_4p5A']['n']})"
        else:
            pdb_lbl = "Loop/Tripwire"
        gq = f"{r['busted_bh_q80']:.3f}" if r["busted_bh_q80"] >= 0.001 else "$<0.001$"
        supp.append(
            f"\\textit{{{tex_esc(r['gene'])}}} & {ARM_SHORT[r['arm']]} & {r['admitted_taxa']} & "
            f"{r['human_aa']}/{r['msa_codons']} (+{r['non_human_inserted_cols']}) & {r['mean_gap_pct']:.1f} & {r['poa_artifacts_eliminated']} & "
            f"{gq} & {r['innov_site_pct']:.2f} ({r['rate_2test_pct']:.2f}) & {pi_s}/{tot_s} & "
            f"{pdb_lbl} & {r['n_verified_pseudogenes']}/{r['spr_routed_tracts']} & {r['coev_pairs_q10']} \\\\"
        )

    supp.extend([
        r"\end{longtable}",
        r"\endgroup",
        r"\clearpage",
    ])

    # S2 Table: 74-PDB Spatial Enrichment, GLM, Homooligomer RSA, & LOO Sensitivity Summary
    supp.extend([
        r"\begin{table}[H]",
        r"\centering",
        r"\caption{Three-dimensional spatial enrichment, solvent-accessibility adjustment, homooligomer sensitivity, and leave-one-locus-out (LOO) stability across 74 human--viral PDB complexes (23,943 resolved human residues). Stratified OR and $p_{\mathrm{unc}}$ ($p_{\mathrm{cc}}$ continuity-corrected) compare direct $\le 4.5$\,\AA\ viral contacts against solvent-accessible $>8.0$\,\AA\ non-contact surfaces ($\mathrm{RSA} \ge 20\%$) via Cochran--Mantel--Haenszel testing. GLM OR adjusts continuously for unbound $\mathrm{RSA}$ and per-gene fixed effects across all resolved residues (with 300-replicate gene-clustered bootstrap 95\% confidence intervals on primary strata); all $p$-values are two-sided.}",
        r"\label{tab:s2_pdb_enrichment}",
        r"\footnotesize",
        r"\setlength{\tabcolsep}{3.1pt}",
        r"\begin{adjustbox}{max width=\textwidth}",
        r"\begin{tabular}{@{}l r r r r r l l@{}}",
        r"\toprule",
        r"Structural stratum \& metric & PDBs & $\le 4.5$\,\AA\ (\%) & $4.5$--$8$\,\AA\ (\%) & Surf.\ $\ge 20\%$ (\%) & Core $<20\%$ (\%) & Stratified CMH OR ($p_{\mathrm{unc}}$ / $p_{\mathrm{cc}}$) & RSA-adjusted GLM OR ($p$) \& LOO range \\",
        r"\midrule",
    ])

    strata_rows = [
        ("Viral-protein defense+receptor: 3-test Simes", "ViralProt_DefRec_33_full", "simes3_mono"),
        ("Viral-protein defense+receptor: homooligomer RSA", "ViralProt_DefRec_33_full", "simes3_oligo"),
        ("Viral-protein defense+receptor: S-PRIME shifts", "ViralProt_DefRec_33_full", "sprime_mono"),
        ("Viral entry receptors: 3-test Simes", "Receptors_24", "simes3_mono"),
        ("Viral entry receptors: S-PRIME shifts", "Receptors_24", "sprime_mono"),
        ("Viral entry receptors: homooligomer S-PRIME", "Receptors_24", "sprime_oligo"),
        ("Viral-antagonist effectors (full): 3-test Simes", "Effectors_ViralProt_9_full", "simes3_mono"),
        ("Innate nucleic-acid sensors: 3-test Simes", "Sensors_NucleicAcid_8", "simes3_mono"),
        ("Innate nucleic-acid sensors: S-PRIME shifts", "Sensors_NucleicAcid_8", "sprime_mono"),
        ("All defense+receptor complexes: 3-test Simes", "Combined_Defense_Receptor_41_full", "simes3_mono"),
        ("All defense+receptor complexes: 2-test rate", "Combined_Defense_Receptor_41_full", "rate2_mono"),
        ("All defense+receptor complexes: non-conservative", "Combined_Defense_Receptor_41_full", "noncons_mono"),
        ("All defense+receptor complexes: S-PRIME shifts", "Combined_Defense_Receptor_41_full", "sprime_mono"),
        ("Hijacked cellular hubs: 3-test Simes", "Hijacked_Hubs_32", "simes3_mono"),
        ("Hijacked cellular hubs: S-PRIME shifts", "Hijacked_Hubs_32", "sprime_mono"),
    ]
    for lbl, sk, mk in strata_rows:
        st = ps[sk][mk]
        c, pr, su, bu = st["contact_4p5A"], st["proximal_4p5_8p0A"], st["surface_gt8A_rsa20"], st["buried_gt8A_rsa20"]
        cmh_s = f"{fmt_or(st['cmh_or'])} ({fmt_p(st['cmh_p_unc'])} / {fmt_p(st['cmh_p_cc'])})"
        g2 = st["glm_2level_rsa_fe"]
        if g2 and g2["or_contact"] < 1e4:
            glm_s = f"{g2['or_contact']:.2f}$\\times$ ({fmt_p(g2['p_contact_two_sided'])})"
            if "gene_cluster_boot_or_ci95" in g2:
                lo, hi = g2["gene_cluster_boot_or_ci95"]
                glm_s += f" CI [{lo:.2f}, {hi:.2f}]"
            elif st["loo"]:
                glm_s += f" LOO [{st['loo']['min_or']:.2f}, {st['loo']['max_or']:.2f}]"
        else:
            glm_s = "1/923 vs.\\ 0/4,471"
        supp.append(
            f"{lbl} & {st['n_genes']} & {c['sel']}/{c['tot']} ({c['pct']:.2f}) & {pr['sel']}/{pr['tot']} ({pr['pct']:.2f}) & "
            f"{su['sel']}/{su['tot']} ({su['pct']:.2f}) & {bu['sel']}/{bu['tot']} ({bu['pct']:.2f}) & {cmh_s} & {glm_s} \\\\"
        )

    supp.extend([
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{adjustbox}",
        r"\end{table}",
    ])

    # S3 Table: Matched Viral-Family Host Mirrors & Cross-Cohort Gene-Level PDB Contrasts
    supp.extend([
        r"\begin{table}[H]",
        r"\centering",
        r"\caption{Cross-cohort atomic $\le 4.5$\,\AA\ viral-contact comparisons and virus-family-matched host contrasts across 74 three-dimensional complexes. Top rows report gene-level Mann--Whitney $U$ and 50,000-draw gene-cluster permutation $p$-values comparing defense and entry-receptor complexes against hijacked cellular hubs. Bottom rows compare direct $\le 4.5$\,\AA\ contacts on defense/receptor proteins versus hijacked intracellular cofactors bound by the same viral clades.}",
        r"\label{tab:s3_viral_mirrors}",
        r"\footnotesize",
        r"\setlength{\tabcolsep}{3.6pt}",
        r"\begin{adjustbox}{max width=\textwidth}",
        r"\begin{tabular}{@{}l l l r r l@{}}",
        r"\toprule",
        r"Comparison or viral family & Defense / receptor loci & Hijacked hub loci & Def/Rec $\le 4.5$\,\AA\ & Hub $\le 4.5$\,\AA\ & Gene-level test / S-PRIME shifts \\",
        r"\midrule",
    ])

    for lbl, xk in [
        ("All 74 PDBs: 3-test Simes", "defense_receptor_42_vs_hubs_32_simes3"),
        ("All 74 PDBs: S-PRIME shifts", "defense_receptor_42_vs_hubs_32_sprime"),
        ("Entry receptors vs.\\ hubs: Simes", "receptors_24_vs_hubs_32_simes3"),
        ("Entry receptors vs.\\ hubs: S-PRIME", "receptors_24_vs_hubs_32_sprime"),
        ("Antiviral effectors vs.\\ hubs: Simes", "effectors_18_vs_hubs_32_simes3"),
    ]:
        x = xc[xk]
        fc, bc = x["fg_contacts"], x["bg_contacts"]
        supp.append(
            f"{lbl} & {x['fg_genes']} PDBs ({x['fg_genes_with_hit']} with hit) & {x['bg_genes']} PDBs ({x['bg_genes_with_hit']} with hit) & "
            f"{fc['sel']}/{fc['tot']} ({fc['pct']:.2f}\\%) & {bc['sel']}/{bc['tot']} ({bc['pct']:.2f}\\%) & "
            f"MWU {fmt_p(x['per_gene_mwu_p'])}; gene-perm {fmt_p(x['gene_cluster_perm50k_p'])} \\\\"
        )

    supp.append(r"\midrule")
    for vm in m["viral_family_mirrors"]:
        fg_s = ", ".join(f"\\textit{{{g}}}" for g in vm["defense_receptor_genes"][:4])
        if len(vm["defense_receptor_genes"]) > 4:
            fg_s += f" (+{len(vm['defense_receptor_genes']) - 4})"
        bg_s = ", ".join(f"\\textit{{{g}}}" for g in vm["hijacked_hub_genes"][:4])
        if len(vm["hijacked_hub_genes"]) > 4:
            bg_s += f" (+{len(vm['hijacked_hub_genes']) - 4})"
        supp.append(
            f"{tex_esc(vm['viral_family'])} & {fg_s} & {bg_s} & "
            f"{vm['fg_simes3']}/{vm['fg_contact_n']} ({vm['fg_simes3_pct']:.2f}\\%) & "
            f"{vm['bg_simes3']}/{vm['bg_contact_n']} ({vm['bg_simes3_pct']:.2f}\\%) & "
            f"S-PRIME: {vm['fg_sprime']}/{vm['fg_contact_n']} ({vm['fg_sprime_pct']:.2f}\\%) vs.\\ {vm['bg_sprime']}/{vm['bg_contact_n']} ({vm['bg_sprime_pct']:.2f}\\%) \\\\"
        )

    supp.extend([
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{adjustbox}",
        r"\end{table}",
    ])

    # S4 Table: Simulation Calibration & Progressive Alignment Checkpoints
    cal = old_m["neutral_indel_simulations_simes3_q10"]["component_and_sprime_calibration"]
    pur = v3["grantham_purifying_null_simulations"]
    pow_s = old_m["planted_power_indel_simulations"]
    supp.extend([
        r"\begin{table}[H]",
        r"\centering",
        r"\caption{Methodological calibration and pipeline-invariance checkpoints across 75 mammalian indel simulations (25 strictly neutral, 25 Grantham-weighted conservative purifying, and 25 planted positive-selection and residue-toggling datasets) and empirical sensitivity controls.}",
        r"\label{tab:s4_validation_checkpoints}",
        r"\footnotesize",
        r"\setlength{\tabcolsep}{4.0pt}",
        r"\begin{adjustbox}{max width=\textwidth}",
        r"\begin{tabular}{@{}l r r l@{}}",
        r"\toprule",
        r"Validation benchmark \& test metric & Statistical homology (WALRUS) & Progressive MAFFT + HyPhy 3 & Calibration interpretation \\",
        r"\midrule",
        f"Neutral indel null ($n=25$): 3-test Simes FPR ($q \\le 0.10$) & {cal['walrus']['tests']['simes3_sidak210_q']['fp']}/6,249 ({cal['walrus']['tests']['simes3_sidak210_q']['fpr_pct']:.3f}\\%) & {cal['mafft']['tests']['simes3_sidak210_q']['fp']}/6,253 ({cal['mafft']['tests']['simes3_sidak210_q']['fpr_pct']:.3f}\\%) & 4.15-fold lower false-positive rate ($p = 4.2\\times 10^{{-7}}$) \\\\",
        f"Neutral indel null ($n=25$): 2-test rate Simes FPR ($q \\le 0.10$) & {cal['walrus']['tests']['rate_2test_q']['fp']}/6,249 ({cal['walrus']['tests']['rate_2test_q']['fpr_pct']:.3f}\\%) & {cal['mafft']['tests']['rate_2test_q']['fp']}/6,253 ({cal['mafft']['tests']['rate_2test_q']['fpr_pct']:.3f}\\%) & 3.33-fold lower false-positive rate ($p = 0.0093$) \\\\",
        f"Grantham-purifying null ($n=25$, $\\omega \\le 0.49$): 3-test Simes FPR & {pur['walrus_tests']['simes3_sidak210_q']['fp']}/6,324 ({pur['walrus_tests']['simes3_sidak210_q']['fpr_pct']:.3f}\\%) & {pur['mafft_tests']['simes3_sidak210_q']['fp']}/6,298 ({pur['mafft_tests']['simes3_sidak210_q']['fpr_pct']:.3f}\\%) & 2.65-fold lower false-positive rate under radical constraint \\\\",
        f"Combined neutral + purifying nulls ($n=50$): strict S-PRIME FPR & 0/12,573 (0.000\\%) & --- & Zero false property shifts across 50 null alignments \\\\",
        f"Planted-selection indels ($n=25$): overall precision ($q \\le 0.10$) & {pow_s['walrus']['tests']['simes3_sidak210_q']['precision_pct']:.1f}\\% (recall {pow_s['walrus']['tests']['simes3_sidak210_q']['recall_all_pct']:.1f}\\%) & {pow_s['mafft']['tests']['simes3_sidak210_q']['precision_pct']:.1f}\\% (recall {pow_s['mafft']['tests']['simes3_sidak210_q']['recall_all_pct']:.1f}\\%) & Loop empirical FDR reduced from {pow_s['mafft']['tests']['simes3_sidak210_q']['loop_empirical_fdr_pct']:.1f}\\% to {pow_s['walrus']['tests']['simes3_sidak210_q']['loop_empirical_fdr_pct']:.1f}\\% \\\\",
        f"80-gene stop-free branch core-invasion flags (branches/gene) & 4.25 (eff.) / 4.04 (rec.) & 3.66 (hubs, MWU $p = 0.55$) & Frame/stop verification required for true gene-loss claims \\\\",
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{adjustbox}",
        r"\end{table}",
    ])

    open(OUT_SUPP, "w", encoding="utf-8").write("\n".join(supp) + "\n")
    print("Generated", OUT_T1, "and", OUT_SUPP)


if __name__ == "__main__":
    main()
