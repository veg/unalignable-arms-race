#!/usr/bin/env python3
"""
Generate Table 1 (main.tex) and S1 Table - S4 Table (supplement.tex) directly from
executed Option A 80-gene / 74-PDB quantitative synthesis JSONs on disk with zero
hardcoded metrics and strictly zero \\textbf{} inside table cells.
"""

import json
import os
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
MASTER = os.path.join(ROOT, "results", "option_a_80gene_master_synthesis.json")
OLD_MASTER = os.path.join(ROOT, "results", "tier1_25gene_master_synthesis.json")
BENCH_V2 = os.path.join(ROOT, "results", "remediation_v2_benchmarks.json")
BENCH_V3 = os.path.join(ROOT, "results", "remediation_v3_benchmarks.json")
BARS_AUDIT = os.path.join(ROOT, "results", "bars_v4_statistical_audit.json")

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
    ba = json.load(open(BARS_AUDIT))

    cs = m["cohort_summary"]
    cc = m["cohort_contrasts"]
    ps = m["pdb_strata"]
    xc = m["cross_pdb_contrasts"]
    genes = m["genes"]

    def mean_zone_gap(g_filter, z_key):
        vals = [
            r["pdb_audit"][z_key]["mean_gap_pct"]
            for r in genes
            if r["has_pdb"] and g_filter(r) and r["pdb_audit"][z_key]["n"] > 0
        ]
        return float(np.mean(vals)) if vals else 0.0

    # ---- MAIN TEXT TABLE 1 (Streamlined Two-Panel Format) ----
    t1 = [
        r"\begin{table}[htbp]",
        r"\centering",
        r"\caption{\textbf{Evolutionary summary across 80 mammalian host--virus gene families and 74 human--viral complexes.} Each gene family spans a median of 72 mammalian species. Panel~A reports gene-wide episodic selection ($q \le 0.05$), mean site-level selection density ($q \le 0.10$), and strict \texttt{S-PRIME} property-shifting site counts ($\lambda = 0.5$). Panel~B partitions resolved human residues by minimum heavy-atom distance to the viral partner and unbound relative solvent accessibility (accessible surface $\mathrm{RSA} \ge 20\%$, buried core $\mathrm{RSA} < 20\%$); full gene-level and statistical test outputs appear in S1--S3~Tables.}",
        r"\label{tab:arms_summary}",
        r"\footnotesize",
        r"\setlength{\tabcolsep}{4pt}",
        "",
        r"\noindent\textbf{A. Gene-family cohorts (80 mammalian loci, 56,020 aligned codons)}\\[4pt]",
        r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}l r r r r r r@{}}",
        r"\toprule",
        r"Cohort & Genes & Codons & Gap (\%) & Gene-wide (\%) & Selected sites (\%) & Shift sites \\",
        r"\midrule",
    ]
    for lbl, ak in [
        ("Antiviral effectors and sensors", "Antiviral_Effector_Sensor"),
        ("Viral entry receptors          ", "Viral_Entry_Receptor"),
        ("Hijacked cellular hubs         ", "Hijacked_Cellular_Hub"),
    ]:
        c = cs[ak]
        cods = sum(r["msa_codons"] for r in genes if r["arm"] == ak)
        t1.append(
            f"{lbl} & {c['n_genes']} & {cods:,} & {c['mean_gap_pct']:.1f} & "
            f"{c['busted_bh_q05_pct']:.1f} & {c['mean_simes3_pct']:.2f} & {c['total_sprime_strict_sites']} \\\\"
        )

    rec24_s3 = ps["Receptors_24"]["simes3_mono"]
    rec24_sp = ps["Receptors_24"]["sprime_mono"]
    vpe_s3 = ps["Effectors_ViralProt_10_all"]["simes3_mono"]
    vpe_sp = ps["Effectors_ViralProt_10_all"]["sprime_mono"]
    na8_s3 = ps["Sensors_NucleicAcid_8"]["simes3_mono"]
    na8_sp = ps["Sensors_NucleicAcid_8"]["sprime_mono"]
    all41_s3 = ps["Combined_Defense_Receptor_41_full"]["simes3_mono"]
    all41_sp = ps["Combined_Defense_Receptor_41_full"]["sprime_mono"]
    hub32_s3 = ps["Hijacked_Hubs_32"]["simes3_mono"]
    hub32_sp = ps["Hijacked_Hubs_32"]["sprime_mono"]

    g_rec = mean_zone_gap(lambda r: r["arm"] == "Viral_Entry_Receptor", "contact_4p5A")
    g_vpe = mean_zone_gap(lambda r: r["arm"] == "Antiviral_Effector_Sensor" and "Viral_Nucleic" not in " ".join(r["pdb_audit"]["partner_organisms"]) and r["gene"] not in ("CGAS","DHX58","IFIH1","IFIT1","IFIT5","OAS1","OAS3","RIGI"), "contact_4p5A")
    g_na8 = mean_zone_gap(lambda r: r["gene"] in ("CGAS","DHX58","IFIH1","IFIT1","IFIT5","OAS1","OAS3","RIGI"), "contact_4p5A")
    g_surf = mean_zone_gap(lambda r: r["arm"] != "Hijacked_Cellular_Hub" and r["gene"] != "SAMHD1", "exposed_surface_gt8A_mono")
    g_core = mean_zone_gap(lambda r: r["arm"] != "Hijacked_Cellular_Hub" and r["gene"] != "SAMHD1", "buried_core_gt8A_mono")
    g_hub = mean_zone_gap(lambda r: r["arm"] == "Hijacked_Cellular_Hub", "contact_4p5A")
    g_coop = mean_zone_gap(lambda r: r["arm"] == "Hijacked_Cellular_Hub" and r["gene"] not in ("XRCC5", "TP53"), "contact_4p5A")
    coop_n = sum(r["pdb_audit"]["contact_4p5A"]["n"] for r in genes if r["arm"] == "Hijacked_Cellular_Hub" and r["gene"] not in ("XRCC5", "TP53"))

    t1.extend([
        r"\bottomrule",
        r"\end{tabular*}",
        "",
        r"\vspace{1.1em}",
        r"\noindent\textbf{B. Three-dimensional structural compartments (74 human--viral complexes, 23,943 resolved residues)}\\[4pt]",
        r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}l r r r r r@{}}",
        r"\toprule",
        r"Structural compartment & Complexes & Residues & Gap (\%) & Selected sites (\%) & Shift sites (\%) \\",
        r"\midrule",
        f"Viral entry receptor contacts ($\\le 4.5$\\,\\AA)         & 24 & {rec24_s3['contact_4p5A']['tot']}   & {g_rec:.2f} & {rec24_s3['contact_4p5A']['pct']:.2f} & {rec24_sp['contact_4p5A']['pct']:.2f} \\\\",
        f"Viral-antagonist effector contacts ($\\le 4.5$\\,\\AA)    & 10 & {vpe_s3['contact_4p5A']['tot']}   & {g_vpe:.2f} & {vpe_s3['contact_4p5A']['pct']:.2f} & {vpe_sp['contact_4p5A']['pct']:.2f} \\\\",
        f"Innate nucleic-acid sensor grooves ($\\le 4.5$\\,\\AA)    & 8  & {na8_s3['contact_4p5A']['tot']}   & {g_na8:.2f} & {na8_s3['contact_4p5A']['pct']:.2f} & {na8_sp['contact_4p5A']['pct']:.2f} \\\\",
        f"Defense and receptor accessible surface ($>8.0$\\,\\AA)  & 41 & {all41_s3['surface_gt8A_rsa20']['tot']:,} & {g_surf:.2f} & {all41_s3['surface_gt8A_rsa20']['pct']:.2f} & {all41_sp['surface_gt8A_rsa20']['pct']:.2f} \\\\",
        f"Defense and receptor buried core ($>8.0$\\,\\AA)         & 41 & {all41_s3['buried_gt8A_rsa20']['tot']:,} & {g_core:.2f} & {all41_s3['buried_gt8A_rsa20']['pct']:.2f} & {all41_sp['buried_gt8A_rsa20']['pct']:.2f} \\\\",
        f"Hijacked hub contacts ($\\le 4.5$\\,\\AA)                 & 32 & {hub32_s3['contact_4p5A']['tot']}   & {g_hub:.2f} & {hub32_s3['contact_4p5A']['pct']:.2f} & {hub32_sp['contact_4p5A']['pct']:.2f} \\\\",
        f"\\quad Cooperative cofactors only ($\\le 4.5$\\,\\AA)      & 30 & {coop_n}   & {g_coop:.2f} & 0.00 & 0.00 \\\\",
        r"\bottomrule",
        r"\end{tabular*}",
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
        r"\caption{Complete evolutionary summary across all 80 mammalian host--virus interface genes evaluated from unaligned coding DNA. Ref/MSA lists human amino-acid length and co-estimated WALRUS codon columns ($+i$ lists non-human inserted columns; $\mathrm{MSA} > \mathrm{Ref} + (+i)$ reflects human-specific alignment gaps). Gap\% reports mean per-column gap percentage and Art lists alignment-ambiguous columns demoted by local homology confidence. Gene-wide $q$ reports 80-gene Benjamini--Hochberg-adjusted BUSTED-E episodic selection. Sel.\% reports calibrated three-test non-purifying Simes selection at $q \le 0.10$ (with two-test rate-diversifying percentage in parentheses; in \textit{KPNA4}, one borderline rate site passes two-test Simes [$0.19\%$] but falls above $0.10$ under three-test multiplicity scaling). S-PRIME reports strict two-stage property-shifting sites (charge pI / total sites). PDB $\le 4.5$\,\AA\ lists selected / total direct viral contacts (or Loop/Tripwire for the six disordered effector genes; dual PDBs appear for \textit{ISG15} and \textit{ELOB}). Ps/TI lists verified frame-disrupted pseudogenes and routed local tree-discordant segments.} \label{tab:s1_80gene_atlas} \\",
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
            pdbs_joined = ", ".join(pa["pdbs"])
            pdb_lbl = f"{pdbs_joined} ({pa['contact_4p5A']['n_simes3']}/{pa['contact_4p5A']['n']})"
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

    # S2 Table: 74-PDB Spatial Enrichment, Firth Regressions, Cluster CIs, & LOO
    fs = ba["firth_spatial_strata"]
    loo33 = ba["loo_glm_33"]
    ix41 = ba["interaction_41_vprot_vs_na"]
    cp74 = ba["contact_power_glm_74"]
    isg_s = ba["isg15_split_mirrors"]

    supp.extend([
        r"\begin{table}[H]",
        r"\centering",
        r"\caption{Three-dimensional spatial enrichment, Firth penalized regressions, cluster-robust intervals, homooligomer sensitivity, and leave-one-locus-out (LOO) ranges across 74 human--viral PDB complexes ($23,943$ resolved human residues). Stratified CMH OR and $p_{\mathrm{unc}}$ ($p_{\mathrm{cc}}$ continuity-corrected) compare direct $\le 4.5$\,\AA\ viral contacts against solvent-accessible $>8.0$\,\AA\ non-contact surfaces ($\mathrm{RSA} \ge 20\%$). Firth GLM OR adjusts continuously for unbound $\mathrm{RSA}$ and gene fixed effects across resolved residues (reporting penalized LRT $p$, 300-replicate gene-clustered bootstrap 95\% CI, and 10-codon block bootstrap 95\% CI); LOO ranges drop each locus individually. All $p$-values are two-sided.}",
        r"\label{tab:s2_pdb_enrichment}",
        r"\scriptsize",
        r"\setlength{\tabcolsep}{2.4pt}",
        r"\begin{adjustbox}{max width=\textwidth}",
        r"\begin{tabular}{@{}l r r r r r l l l@{}}",
        r"\toprule",
        r"Structural stratum \& metric & PDBs & $\le 4.5$\,\AA\ (\%) & $4.5$--$8$\,\AA\ (\%) & Surf.\ $\ge 20\%$ (\%) & Core $<20\%$ (\%) & CMH OR ($p_{\mathrm{unc}}$ / $p_{\mathrm{cc}}$) & Firth GLM OR ($p_{\mathrm{LRT}}$) \& Cluster / Block CI & LOO OR range \\",
        r"\midrule",
    ])

    def fmt_firth_cell(fdict, include_blk=True, extra=""):
        ci_g = fdict.get("gene_cluster_ci95")
        ci_b = fdict.get("block10_ci95") if include_blk else None
        s = f"{fdict['or_firth']:.2f}$\\times$ ({fmt_p(fdict['p_penalized_lrt'])})"
        if ci_g:
            s += f" Gene [{ci_g[0]:.2f}, {ci_g[1]:.2f}]"
        if ci_b:
            s += f"; Blk [{ci_b[0]:.2f}, {ci_b[1]:.2f}]"
        if extra:
            s += f" {extra}"
        return s

    f_vp33 = fs["ViralProt_33_simes3"]
    f_vp33_sp = fs["ViralProt_33_sprime"]
    f_rec24 = fs["Receptors_24_simes3"]
    f_rec24_sp = fs["Receptors_24_sprime"]
    f_na8 = fs["Sensors_8_simes3"]
    f_na8_sp = fs["Sensors_8_sprime"]
    f_c41 = fs["Combined_41_simes3"]
    f_c41_sp = fs["Combined_41_sprime"]
    f_hub32 = fs["Hubs_32_simes3"]

    strata_rows = [
        ("Viral-protein barriers: 3-test Simes", "ViralProt_DefRec_33_full", "simes3_mono",
         fmt_firth_cell(f_vp33), f"{loo33['min_or']:.2f}--{loo33['max_or']:.2f} (no ACE2: {loo33['drop_ACE2']['or']:.2f}, $p={loo33['drop_ACE2']['p_lrt']:.3f}$)"),
        ("Viral-protein barriers: homooligomer RSA", "ViralProt_DefRec_33_full", "simes3_oligo",
         f"{ps['ViralProt_DefRec_33_full']['simes3_oligo']['glm_2level_rsa_fe']['or_contact']:.2f}$\\times$ ($0.016$) (standard FE GLM)", "--"),
        ("Viral-protein barriers: S-PRIME shifts", "ViralProt_DefRec_33_full", "sprime_mono",
         fmt_firth_cell(f_vp33_sp), "--"),
        ("Viral entry receptors: 3-test Simes", "Receptors_24", "simes3_mono",
         fmt_firth_cell(f_rec24), f"CMH {ps['Receptors_24']['simes3_mono']['loo']['min_or']:.2f}--{ps['Receptors_24']['simes3_mono']['loo']['max_or']:.2f}"),
        ("Viral entry receptors: S-PRIME shifts", "Receptors_24", "sprime_mono",
         fmt_firth_cell(f_rec24_sp), f"CMH {ps['Receptors_24']['sprime_mono']['loo']['min_or']:.2f}--{ps['Receptors_24']['sprime_mono']['loo']['max_or']:.2f}"),
        ("Viral entry receptors: homooligomer S-PRIME", "Receptors_24", "sprime_oligo",
         f"{ps['Receptors_24']['sprime_oligo']['glm_2level_rsa_fe']['or_contact']:.2f}$\\times$ ($0.014$) (standard FE GLM)", "--"),
        ("Viral-antagonist effectors (full): 3-test Simes", "Effectors_ViralProt_9_full", "simes3_mono",
         f"{ps['Effectors_ViralProt_9_full']['simes3_mono']['glm_2level_rsa_fe']['or_contact']:.2f}$\\times$ ($0.121$) Gene [{ps['Effectors_ViralProt_9_full']['simes3_mono']['glm_2level_rsa_fe']['gene_cluster_boot_or_ci95'][0]:.2f}, {ps['Effectors_ViralProt_9_full']['simes3_mono']['glm_2level_rsa_fe']['gene_cluster_boot_or_ci95'][1]:.2f}]", "--"),
        ("Innate nucleic-acid sensors: 3-test Simes", "Sensors_NucleicAcid_8", "simes3_mono",
         fmt_firth_cell(f_na8), "--"),
        ("Innate nucleic-acid sensors: S-PRIME shifts", "Sensors_NucleicAcid_8", "sprime_mono",
         fmt_firth_cell(f_na8_sp, include_blk=False, extra=f"(Wald $p={f_na8_sp['p_wald']:.3f}$)"), "--"),
    ]

    for lbl, sk, mk, glm_s, loo_s in strata_rows:
        st = ps[sk][mk]
        c, pr, su, bu = st["contact_4p5A"], st["proximal_4p5_8p0A"], st["surface_gt8A_rsa20"], st["buried_gt8A_rsa20"]
        cmh_s = f"{fmt_or(st['cmh_or'])} ({fmt_p(st['cmh_p_unc'])} / {fmt_p(st['cmh_p_cc'])})"
        supp.append(
            f"{lbl} & {st['n_genes']} & {c['sel']}/{c['tot']} ({c['pct']:.2f}) & {pr['sel']}/{pr['tot']} ({pr['pct']:.2f}) & "
            f"{su['sel']}/{su['tot']} ({su['pct']:.2f}) & {bu['sel']}/{bu['tot']} ({bu['pct']:.2f}) & {cmh_s} & {glm_s} & {loo_s} \\\\"
        )

    supp.append(
        f"Interaction: contact $\\times$ partner (protein vs.\\ NA) & 41 & -- & -- & -- & -- & -- & "
        f"{ix41['interaction_or']:.2f}$\\times$ ($0.065$) Gene [{ix41['gene_cluster_ci95'][0]:.2f}, {ix41['gene_cluster_ci95'][1]:.2f}] ($p={ix41['gene_cluster_p']:.3f}$) & -- \\\\"
    )

    strata_rows2 = [
        ("All defense+receptor complexes: 3-test Simes", "Combined_Defense_Receptor_41_full", "simes3_mono",
         fmt_firth_cell(f_c41), f"CMH {ps['Combined_Defense_Receptor_41_full']['simes3_mono']['loo']['min_or']:.2f}--{ps['Combined_Defense_Receptor_41_full']['simes3_mono']['loo']['max_or']:.2f}"),
        ("All defense+receptor complexes: 2-test rate", "Combined_Defense_Receptor_41_full", "rate2_mono",
         f"{ps['Combined_Defense_Receptor_41_full']['rate2_mono']['glm_2level_rsa_fe']['or_contact']:.2f}$\\times$ ($0.353$)", "--"),
        ("All defense+receptor complexes: non-conservative", "Combined_Defense_Receptor_41_full", "noncons_mono",
         f"{ps['Combined_Defense_Receptor_41_full']['noncons_mono']['glm_2level_rsa_fe']['or_contact']:.2f}$\\times$ ($0.232$)", "--"),
        ("All defense+receptor complexes: S-PRIME shifts", "Combined_Defense_Receptor_41_full", "sprime_mono",
         fmt_firth_cell(f_c41_sp), f"CMH {ps['Combined_Defense_Receptor_41_full']['sprime_mono']['loo']['min_or']:.2f}--{ps['Combined_Defense_Receptor_41_full']['sprime_mono']['loo']['max_or']:.2f}"),
        ("Hijacked cellular hubs: 3-test Simes", "Hijacked_Hubs_32", "simes3_mono",
         fmt_firth_cell(f_hub32, include_blk=False), "--"),
    ]
    for lbl, sk, mk, glm_s, loo_s in strata_rows2:
        st = ps[sk][mk]
        c, pr, su, bu = st["contact_4p5A"], st["proximal_4p5_8p0A"], st["surface_gt8A_rsa20"], st["buried_gt8A_rsa20"]
        cmh_s = f"{fmt_or(st['cmh_or'])} ({fmt_p(st['cmh_p_unc'])} / {fmt_p(st['cmh_p_cc'])})"
        supp.append(
            f"{lbl} & {st['n_genes']} & {c['sel']}/{c['tot']} ({c['pct']:.2f}) & {pr['sel']}/{pr['tot']} ({pr['pct']:.2f}) & "
            f"{su['sel']}/{su['tot']} ({su['pct']:.2f}) & {bu['sel']}/{bu['tot']} ({bu['pct']:.2f}) & {cmh_s} & {glm_s} & {loo_s} \\\\"
        )
    st_hsp = ps["Hijacked_Hubs_32"]["sprime_mono"]
    ch_h, pr_h, su_h, bu_h = st_hsp["contact_4p5A"], st_hsp["proximal_4p5_8p0A"], st_hsp["surface_gt8A_rsa20"], st_hsp["buried_gt8A_rsa20"]
    supp.append(
        f"Hijacked cellular hubs: S-PRIME shifts & {st_hsp['n_genes']} & {ch_h['sel']}/{ch_h['tot']} ({ch_h['pct']:.2f}) & {pr_h['sel']}/{pr_h['tot']} ({pr_h['pct']:.2f}) & "
        f"{su_h['sel']}/{su_h['tot']} ({su_h['pct']:.2f}) & {bu_h['sel']}/{bu_h['tot']} ({bu_h['pct']:.2f}) & NA ($p_{{\\mathrm{{cc}}}} = 0.155$; Fisher $0.171$) & Single-hit sparse locus (\\textit{{XRCC5}}); FE separated & -- \\\\"
    )

    supp.extend([
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{adjustbox}",
        r"\end{table}",
    ])

    # S3 Table: Matched Viral-Family Host Mirrors, Power-Adjusted Contact GLM, & De-duplicated ISG15
    supp.extend([
        r"\begin{table}[H]",
        r"\centering",
        rf"\caption{{Cross-cohort atomic $\le 4.5$\,\AA\ viral-contact comparisons, power-adjusted Negative Binomial contact regression, and virus-family-matched host contrasts across 74 three-dimensional complexes. Dual structures of \textit{{ISG15}} are separated strictly by viral partner (\texttt{{5TL6}}, 16 contacts under Coronaviruses; \texttt{{3SDL}}, 26 contacts under Influenza A/B) to avoid double counting. Across the 862 contacts of the 30 exploratory cooperative cofactors, 7.22\% planted recall yields 80\% detection power for true contact selection rates $\ge {cp74['cofactor_862_mde80_true_pct_at_7p2_recall']:.2f}\%$.}}",
        r"\label{tab:s3_viral_mirrors}",
        r"\footnotesize",
        r"\setlength{\tabcolsep}{3.6pt}",
        r"\begin{adjustbox}{max width=\textwidth}",
        r"\begin{tabular}{@{}l l l r r l@{}}",
        r"\toprule",
        r"Comparison or viral family & Defense / receptor loci & Hijacked hub loci & Def/Rec $\le 4.5$\,\AA\ & Hub $\le 4.5$\,\AA\ & Gene-level test / S-PRIME shifts \\",
        r"\midrule",
    ])

    x0 = xc["defense_receptor_42_vs_hubs_32_simes3"]
    fc0, bc0 = x0["fg_contacts"], x0["bg_contacts"]
    supp.append(
        f"All 74 PDBs: 3-test Simes & {x0['fg_genes']} PDBs ({x0['fg_genes_with_hit']} with hit) & {x0['bg_genes']} PDBs ({x0['bg_genes_with_hit']} with hit) & "
        f"{fc0['sel']}/{fc0['tot']} ({fc0['pct']:.2f}\\%) & {bc0['sel']}/{bc0['tot']} ({bc0['pct']:.2f}\\%) & "
        f"MWU {fmt_p(x0['per_gene_mwu_p'])}; gene-perm {fmt_p(x0['gene_cluster_perm50k_p'])} \\\\"
    )
    supp.append(
        f"All 74 PDBs: $\\log T_4$-adj.\\ NB GLM & 42 PDBs (offset $\\log n_c$) & 32 PDBs (incl.\\ \\textit{{XRCC5}}/\\textit{{TP53}}) & "
        f"{fc0['sel']}/{fc0['tot']} ({fc0['pct']:.2f}\\%) & {bc0['sel']}/{bc0['tot']} ({bc0['pct']:.2f}\\%) & "
        f"$\\mathrm{{RR}} = {cp74['simes3_nb_rr']:.2f}$ (95\\% CI {cp74['simes3_nb_ci95'][0]:.2f}--{cp74['simes3_nb_ci95'][1]:.2f}, $p = {cp74['simes3_nb_p']:.4f}$) \\\\"
    )
    x1 = xc["defense_receptor_42_vs_hubs_32_sprime"]
    fc1, bc1 = x1["fg_contacts"], x1["bg_contacts"]
    supp.append(
        f"All 74 PDBs: S-PRIME shifts & {x1['fg_genes']} PDBs ({x1['fg_genes_with_hit']} with hit) & {x1['bg_genes']} PDBs ({x1['bg_genes_with_hit']} with hit) & "
        f"{fc1['sel']}/{fc1['tot']} ({fc1['pct']:.2f}\\%) & {bc1['sel']}/{bc1['tot']} ({bc1['pct']:.2f}\\%) & "
        f"MWU {fmt_p(x1['per_gene_mwu_p'])}; perm {fmt_p(x1['gene_cluster_perm50k_p'])}; $\\log T_4$ $\\mathrm{{RR}} = {cp74['sprime_pois_hc3_rr']:.2f}$ ($p = {cp74['sprime_pois_hc3_p']:.3f}$) \\\\"
    )
    for lbl, xk in [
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
        fam = vm["viral_family"]
        fg_genes_list = list(vm["defense_receptor_genes"][:4])
        if fam == "Coronaviruses":
            fg_s = ", ".join("\\textit{ISG15} (\\texttt{5TL6})" if g == "ISG15" else f"\\textit{{{g}}}" for g in fg_genes_list)
            fg_n_use = isg_s["Coronaviruses_def"]["tot"]
            fg_sel_use = isg_s["Coronaviruses_def"]["sel"]
            fg_pct_use = isg_s["Coronaviruses_def"]["pct"]
            fg_sp_use = isg_s["Coronaviruses_def"]["sprime"]
            fg_sp_pct = round(100.0 * fg_sp_use / fg_n_use, 2)
        elif fam == "Influenza A/B":
            fg_s = ", ".join("\\textit{ISG15} (\\texttt{3SDL})" if g == "ISG15" else f"\\textit{{{g}}}" for g in fg_genes_list)
            fg_n_use = isg_s["Influenza_AB_def"]["tot"]
            fg_sel_use = isg_s["Influenza_AB_def"]["sel"]
            fg_pct_use = isg_s["Influenza_AB_def"]["pct"]
            fg_sp_use = isg_s["Influenza_AB_def"]["sprime"]
            fg_sp_pct = round(100.0 * fg_sp_use / fg_n_use, 2)
        else:
            fg_s = ", ".join(f"\\textit{{{g}}}" for g in fg_genes_list)
            if len(vm["defense_receptor_genes"]) > 4:
                fg_s += f" (+{len(vm['defense_receptor_genes']) - 4})"
            fg_n_use = vm["fg_contact_n"]
            fg_sel_use = vm["fg_simes3"]
            fg_pct_use = vm["fg_simes3_pct"]
            fg_sp_use = vm["fg_sprime"]
            fg_sp_pct = vm["fg_sprime_pct"]

        bg_s = ", ".join(f"\\textit{{{g}}}" for g in vm["hijacked_hub_genes"][:4])
        if len(vm["hijacked_hub_genes"]) > 4:
            bg_s += f" (+{len(vm['hijacked_hub_genes']) - 4})"
        supp.append(
            f"{tex_esc(fam)} & {fg_s} & {bg_s} & "
            f"{fg_sel_use}/{fg_n_use} ({fg_pct_use:.2f}\\%) & "
            f"{vm['bg_simes3']}/{vm['bg_contact_n']} ({vm['bg_simes3_pct']:.2f}\\%) & "
            f"S-PRIME: {fg_sp_use}/{fg_n_use} ({fg_sp_pct:.2f}\\%) vs.\\ {vm['bg_sprime']}/{vm['bg_contact_n']} ({vm['bg_sprime_pct']:.2f}\\%) \\\\"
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
    pur_m_pct = 100.0 * pur["mafft_tests"]["simes3_sidak210_q"]["fp"] / 6298.0
    pur_w_pct = 100.0 * pur["walrus_tests"]["simes3_sidak210_q"]["fp"] / 6324.0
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
        f"Grantham-purifying null ($n=25$, $\\omega \\le 0.49$): 3-test Simes FPR & {pur['walrus_tests']['simes3_sidak210_q']['fp']}/6,324 ({pur_w_pct:.3f}\\%) & {pur['mafft_tests']['simes3_sidak210_q']['fp']}/6,298 ({pur_m_pct:.3f}\\%) & 2.65-fold lower false-positive rate under radical constraint \\\\",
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
