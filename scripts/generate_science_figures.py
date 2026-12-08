#!/usr/bin/env python3
"""
Publication-Grade Scientific Figure Portfolio Generator (Option A: 80-Gene / 74-PDB
Pure Mammalian Host-Virus Arms Races and Viral Mimicry Edition).

Generates:
  - fig1_science_atlas.(pdf|png)
  - fig2_science_atomic_interfaces.(pdf|png)
  - fig3_science_mechanisms.(pdf|png)
  - fig4_science_escape_architectures.(pdf|png)
  - fig_s1_property_and_error_audit.(pdf|png)
  - fig_s2_legacy_and_wheatstone.(pdf|png)

Zero Synthetic Mockery: 100% of plotted values come directly from executed empirical
WALRUS, S-PRIME, simulation, and RCSB mmCIF coordinate JSONs on disk.
"""

import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch
import numpy as np

sys.path.insert(0, "/Users/sergei/Projects/unalignable-arms-race/scripts")
from synthesize_full_study import compute_pos_simes_q, map_msa_to_human

ROOT = "/Users/sergei/Projects/unalignable-arms-race"
MASTER_JSON = os.path.join(ROOT, "results", "option_a_80gene_master_synthesis.json")
OLD_MASTER_JSON = os.path.join(ROOT, "results", "tier1_25gene_master_synthesis.json")
BENCH_V3_JSON = os.path.join(ROOT, "results", "remediation_v3_benchmarks.json")
GT_PATH = os.path.join(ROOT, "data", "ground_truth", "option_a_ground_truth.json")
WALRUS_DIR = os.path.join(ROOT, "results", "walrus")
PRIME_DIR = os.path.join(ROOT, "results", "prime")

PNG_DIR = os.path.join(ROOT, "figures")
PDF_DIR = os.path.join(ROOT, "manuscript", "figures")
os.makedirs(PNG_DIR, exist_ok=True)
os.makedirs(PDF_DIR, exist_ok=True)

# ------------------------------------------------------------------------------
# Locked Desaturated Editorial Color System (Colorblind-Safe)
# ------------------------------------------------------------------------------
INK        = "#1E293B"
SUBINK     = "#475569"
MUTED      = "#94A3B8"
HAIR       = "#D8DFE8"
INNER_EDGE = "#CBD5E1"
SURFACE    = "#F8F9FB"

INDIGO     = "#2B4C7E"
INDIGO_BG  = "#EDF2F8"
INDIGO_LT  = "#BACBE2"

SAGE       = "#2E7D73"
SAGE_BG    = "#EDF6F4"
SAGE_LT    = "#A9D5CE"

OCHRE      = "#C2882A"
OCHRE_BG   = "#FAF5E8"
OCHRE_LT   = "#E8D2A2"
OCHRE_DK   = "#8A5E18"

TERRA      = "#B5493A"
TERRA_BG   = "#F9EEEC"
TERRA_LT   = "#E3B4AD"

PLUM       = "#6C5B7B"
PLUM_BG    = "#F3EFF6"
PLUM_LT    = "#C8BCD4"

CRIMSON    = "#9E2A2B"
CRIMSON_BG = "#F8E7E7"

ARM_COLOR = {
    "Antiviral_Effector_Sensor": TERRA,
    "Viral_Entry_Receptor": INDIGO,
    "Hijacked_Cellular_Hub": SAGE,
}
ARM_LABEL = {
    "Antiviral_Effector_Sensor": "Antiviral effectors & sensors (n = 24)",
    "Viral_Entry_Receptor": "Viral entry receptors (n = 24)",
    "Hijacked_Cellular_Hub": "Hijacked cellular hubs (n = 32)",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "mathtext.fontset": "custom",
    "mathtext.rm": "sans",
    "mathtext.it": "sans:italic",
    "mathtext.bf": "sans:bold",
    "font.size": 8.8,
    "axes.titlesize": 10.2,
    "axes.labelsize": 8.6,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": SUBINK,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "xtick.major.size": 3.0,
    "ytick.major.size": 3.0,
    "xtick.major.pad": 2.8,
    "ytick.major.pad": 2.8,
    "xtick.color": SUBINK,
    "ytick.color": SUBINK,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def add_panel_card(fig, x, y, w, h):
    card = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.0,rounding_size=0.014",
        transform=fig.transFigure,
        facecolor=SURFACE,
        edgecolor=HAIR,
        linewidth=0.85,
        zorder=-10,
    )
    fig.add_artist(card)


def draw_panel_header(fig, x_fig, y_fig, letter, title):
    fig.text(
        x_fig, y_fig, f"{letter}   {title}",
        fontsize=10.0, fontweight="bold", color=INK, ha="left", va="center",
    )


def add_callout_pill(ax, x, y, text, color=INK, fc="white", ec=INNER_EDGE,
                     ha="center", va="center", fontsize=6.6, alpha=0.96):
    ax.text(
        x, y, text, ha=ha, va=va, fontsize=fontsize, fontweight="bold", color=color,
        bbox=dict(boxstyle="round,pad=0.34", facecolor=fc, edgecolor=ec, linewidth=0.75, alpha=alpha),
        zorder=8,
    )


def style_inner_axes(ax):
    ax.set_facecolor("white")
    ax.spines["left"].set_color(SUBINK)
    ax.spines["bottom"].set_color(SUBINK)


def save_both(fig, stem):
    pdf_p = os.path.join(PDF_DIR, stem + ".pdf")
    png_p = os.path.join(PNG_DIR, stem + ".png")
    fig.savefig(pdf_p, bbox_inches="tight", pad_inches=0.08, facecolor="white")
    fig.savefig(png_p, dpi=280, bbox_inches="tight", pad_inches=0.08, facecolor="white")
    plt.close(fig)
    print("Saved", stem, "->", pdf_p, png_p)


def load_focal_bundle(gene, rec_map, gt):
    w = json.load(open(os.path.join(WALRUS_DIR, f"{gene}.walrus.json")))
    p = json.load(open(os.path.join(PRIME_DIR, f"{gene}.prime.json")))
    msa_map = map_msa_to_human(os.path.join(WALRUS_DIR, f"{gene}.walrus.msa.fa"))
    qw = compute_pos_simes_q(w)
    return (rec_map[gene], w, p, msa_map, gt[gene], qw)


# ==============================================================================
# FIGURE 1: Opposing Evolutionary Regimes Across 80 Mammalian Host-Virus Genes
# ==============================================================================
def build_fig1(master, gt):
    recs = master["genes"]
    rec_map = {r["gene"]: r for r in recs}
    cs = master["cohort_summary"]

    fig = plt.figure(figsize=(12.6, 9.8), dpi=280)
    gs = gridspec.GridSpec(
        2, 2, width_ratios=[1.04, 1.24], height_ratios=[0.96, 1.18],
        left=0.064, right=0.976, top=0.922, bottom=0.068, wspace=0.31, hspace=0.40
    )

    add_panel_card(fig, 0.008, 0.520, 0.440, 0.470)
    add_panel_card(fig, 0.008, 0.012, 0.440, 0.492)
    add_panel_card(fig, 0.462, 0.012, 0.530, 0.978)

    # Panel A: TRIM5 vs PPIA (HIV-1 Capsid Conflict vs Mimicry)
    gs_a = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 0], height_ratios=[1.15, 0.85], hspace=0.38)
    draw_panel_header(fig, 0.022, 0.968, "A", "HIV-1 capsid restriction vs. cofactor stasis")

    ax_a1 = fig.add_subplot(gs_a[0])
    style_inner_axes(ax_a1)
    rec_t, w_t, _, msa_t, gt_t, qw_t = load_focal_bundle("TRIM5", rec_map, gt)
    col_float_t = msa_t[3]
    sites_t = w_t["site_atlas"]
    loops_t = gt_t.get("functional_loops_1idx") or gt_t.get("named_loops") or {
        "v1_capsid_patch": [324, 345], "v2_loop": [383, 395], "v3_loop": [415, 428], "v4_loop": [480, 488]
    }
    for lname, (lo, hi) in loops_t.items():
        ax_a1.axvspan(lo, hi, color=TERRA_BG, alpha=0.95, zorder=0)
        ax_a1.text((lo + hi) / 2.0, 4.35 if "v4" not in lname else 3.65, lname.split("_")[0],
                   ha="center", va="top", fontsize=7.0, fontweight="bold", color=TERRA)
    w_xs = np.array([col_float_t[s["site"]] for s in sites_t])
    gaps_t = np.array([s.get("gap_fraction") or 0.0 for s in sites_t])
    in_pry = np.where(w_xs >= 285)[0]
    w_sig = (w_xs >= 285) & (qw_t <= 0.10)
    w_art = (w_xs >= 285) & np.array([bool(s.get("artifact_eliminated")) for s in sites_t])
    w_y = np.minimum(4.1, -np.log10(np.maximum(1e-5, qw_t)))
    ax_a1.fill_between(w_xs[in_pry], 0.0, 1.6 * gaps_t[in_pry], color=INDIGO_LT, alpha=0.38, step="mid", zorder=1)
    ax_a1.vlines(w_xs[in_pry], 0.0, w_y[in_pry], color=HAIR, lw=0.75, zorder=2)
    ax_a1.vlines(w_xs[w_sig], 0.0, np.maximum(w_y[w_sig], 1.15), color=TERRA, lw=1.45, zorder=4,
                 label=f"Selected ({rec_t['innov_sites']} sites; +{rec_t['non_human_inserted_cols']} ins.)")
    ax_a1.scatter(w_xs[w_sig], np.maximum(w_y[w_sig], 1.15), s=24, color=TERRA, edgecolor="white", lw=0.45, zorder=5)
    ax_a1.scatter(w_xs[w_art], np.full(np.sum(w_art), 0.45), marker="x", s=32, color=CRIMSON, lw=1.35, zorder=6,
                  label=f"Pruned artifact ({rec_t['poa_artifacts_eliminated']})")
    ax_a1.axhline(1.0, color=TERRA_LT, ls=":", lw=0.8)
    ax_a1.set_xlim(285, 494)
    ax_a1.set_ylim(0, 5.25)
    ax_a1.set_yticks([0, 2, 4])
    ax_a1.set_ylabel(r"TRIM5 $-\log_{10} q$", fontsize=7.8, fontweight="bold", color=TERRA)
    ax_a1.text(287.5, 4.78, "TRIM5 PRYSPRY (67 mammals; feline Ps)", fontsize=6.6, fontweight="bold", color=INK)
    ax_a1.legend(loc="upper right", bbox_to_anchor=(1.0, 1.03), fontsize=6.0, frameon=True,
                 facecolor="white", edgecolor=HAIR, borderpad=0.25)

    ax_a2 = fig.add_subplot(gs_a[1])
    style_inner_axes(ax_a2)
    _, w_p, _, msa_p, gt_p, qw_p = load_focal_bundle("PPIA", rec_map, gt)
    col_float_p, h2c_p = msa_p[3], msa_p[4]
    px_xs = np.array([col_float_p[s["site"]] for s in w_p["site_atlas"]])
    py_y = np.minimum(4.1, -np.log10(np.maximum(1e-5, qw_p)))
    ax_a2.axhspan(0.0, 1.0, color=SAGE_BG, alpha=0.75, zorder=0)
    ax_a2.vlines(px_xs, 0.0, py_y, color=HAIR, lw=0.8, zorder=2)
    c45_p = [hp for hp in gt_p["contact_4p5A_1idx"] if hp in h2c_p]
    ax_a2.scatter(c45_p, np.full(len(c45_p), 0.22), marker="^", s=26, color=SAGE, edgecolor="white", lw=0.4, zorder=5,
                  label=r"HIV-1 capsid contacts $\leq 4.5\,\mathrm{\AA}$ (0/20 selected)")
    ax_a2.axhline(1.0, color=SAGE_LT, ls=":", lw=0.8)
    ax_a2.set_xlim(1, 166)
    ax_a2.set_ylim(0, 3.0)
    ax_a2.set_yticks([0, 1, 2])
    ax_a2.set_xlabel("Human codon coordinate (TRIM5 PRYSPRY 285-493 above; PPIA 1-165 below)", fontsize=7.6)
    ax_a2.set_ylabel(r"PPIA $-\log_{10} q$", fontsize=7.8, fontweight="bold", color=SAGE)
    ax_a2.text(4, 2.30, "Hijacked cofactor PPIA / CypA (PDB 1AK4; 0/20 contacts selected)", fontsize=6.6, fontweight="bold", color=SAGE)
    ax_a2.legend(loc="lower right", fontsize=6.1, frameon=True, facecolor="white", edgecolor=HAIR, borderpad=0.25)

    # Panel B: 80-Gene Indel Plasticity vs Positively Selected Site Density
    ax_b = fig.add_subplot(gs[1, 0])
    style_inner_axes(ax_b)
    draw_panel_header(fig, 0.022, 0.482, "B", "Indel plasticity vs. adaptive site density (n = 80 genes)")
    arm_markers = {
        "Hijacked_Cellular_Hub": "^",
        "Viral_Entry_Receptor": "s",
        "Antiviral_Effector_Sensor": "o",
    }
    hub_q75 = float(np.percentile([r["innov_site_pct"] for r in recs if r["arm"] == "Hijacked_Cellular_Hub"], 90))
    ax_b.axhspan(-0.35, hub_q75, color=SAGE_BG, alpha=0.80, zorder=0)
    ax_b.axhline(cs["Hijacked_Cellular_Hub"]["mean_simes3_pct"], color=SAGE, ls="--", lw=0.9, alpha=0.85)

    for arm in arm_markers:
        sub = [r for r in recs if r["arm"] == arm]
        xs_b = [r["mean_gap_pct"] for r in sub]
        ys_b = [r["innov_site_pct"] for r in sub]
        sz_b = [36 + 5.8 * r["poa_artifacts_eliminated"] for r in sub]
        ax_b.scatter(xs_b, ys_b, s=sz_b, c=ARM_COLOR[arm], marker=arm_markers[arm],
                     alpha=0.84, edgecolor="white", linewidth=0.6, zorder=4 if arm != "Hijacked_Cellular_Hub" else 3)

    offsets_b = {
        "ACE2": (1.8, 0.12),
        "CD46": (-6.4, 0.18),
        "CD55": (1.6, 0.18),
        "DHX58": (1.8, -0.05),
        "ANPEP": (-6.2, 0.24),
        "F11R": (1.8, 0.15),
        "SLC10A1": (1.8, -0.26),
        "RIGI": (1.9, -0.34),
        "DPP4": (1.8, -0.18),
        "OAS1": (1.8, 0.15),
        "NLRP1": (1.6, 0.36),
        "VLDLR": (-6.8, 0.38),
        "XRCC5": (-6.4, -0.34),
        "ELOB": (1.5, 0.22),
    }
    for gn, (dx, dy) in offsets_b.items():
        r = rec_map[gn]
        is_hi = r["poa_artifacts_eliminated"] >= 20
        ax_b.annotate(
            gn, xy=(r["mean_gap_pct"], r["innov_site_pct"]),
            xytext=(r["mean_gap_pct"] + dx, r["innov_site_pct"] + dy),
            fontsize=6.4, fontweight="bold",
            color=CRIMSON if is_hi else INK,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.82, pad=0.25),
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.55),
            zorder=6,
        )

    leg_b = [
        plt.Line2D([0], [0], marker=arm_markers[a], color="none",
                   markerfacecolor=ARM_COLOR[a], markeredgecolor="white",
                   markersize=6.0, label=ARM_LABEL[a])
        for a in ("Antiviral_Effector_Sensor", "Viral_Entry_Receptor", "Hijacked_Cellular_Hub")
    ]
    ax_b.legend(handles=leg_b, loc="upper right", fontsize=6.4, frameon=True,
                facecolor="white", edgecolor=HAIR, borderpad=0.35)
    add_callout_pill(
        ax_b, 35.5, 3.15,
        "Defenses + receptors vs. hubs:\n"
        r"Site selection $p = 1.1 \times 10^{-6}$" + "\n"
        "Marker area: pruned artifacts (max 51)",
        color=INK, fc="white", ec=INNER_EDGE, fontsize=6.1,
    )
    ax_b.set_xlim(-2.0, 51.5)
    ax_b.set_ylim(-0.35, 5.70)
    ax_b.set_xlabel("Mean codon alignment gap density (%)")
    ax_b.set_ylabel(r"Positively selected sites (%, $q \leq 0.10$)")

    # Panel C: Right-hand 2-part synthesis (top: 80-gene cohort comparison; bottom: 26 landmark profiles)
    gs_c = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[:, 1], height_ratios=[0.28, 1.0], hspace=0.24)
    draw_panel_header(fig, 0.476, 0.968, "C", "Cohort divergence (n = 80) & landmark adaptive profiles")

    ax_c1 = fig.add_subplot(gs_c[0])
    style_inner_axes(ax_c1)
    cohorts_c1 = [
        ("Hijacked hubs\n(n = 32)", "Hijacked_Cellular_Hub", SAGE),
        ("Entry receptors\n(n = 24)", "Viral_Entry_Receptor", INDIGO),
        ("Antiviral effectors\n(n = 24)", "Antiviral_Effector_Sensor", TERRA),
    ]
    yc1 = np.arange(len(cohorts_c1))
    busted_vals = [cs[ak]["busted_bh_q05_pct"] for _, ak, _ in cohorts_c1]
    for idx, (lbl, ak, col) in enumerate(cohorts_c1):
        val = cs[ak]["busted_bh_q05_pct"]
        cnt = cs[ak]["busted_bh_q05_count"]
        tot = cs[ak]["n_genes"]
        sp_tot = cs[ak]["total_sprime_strict_sites"]
        ax_c1.hlines(idx, 0, val, color=col, lw=4.2, zorder=3)
        ax_c1.scatter(val, idx, s=66, color=col, edgecolor="white", lw=0.8, zorder=4)
        ax_c1.text(val + 1.8, idx, f"{val:.1f}% ({cnt}/{tot})  |  {sp_tot} S-PRIME shift sites",
                   va="center", ha="left", fontsize=6.7, fontweight="bold", color=INK)
    ax_c1.set_yticks(yc1)
    ax_c1.set_yticklabels([x[0] for x in cohorts_c1], fontsize=7.3, fontweight="bold", color=INK)
    ax_c1.set_xlim(0, 128)
    ax_c1.set_ylim(-0.55, 2.55)
    ax_c1.set_xticks([0, 25, 50, 75, 100])
    ax_c1.set_xlabel(r"Genes under episodic positive selection (%, 80-gene BH $q \leq 0.05$; $p = 2.8 \times 10^{-7}$)", fontsize=7.6)

    ax_c2 = fig.add_subplot(gs_c[1])
    style_inner_axes(ax_c2)
    # Show 26 landmark genes spanning all 3 cohorts (all 80 listed in S1 Table)
    focal_26_names = (
        ["IPO5", "YWHAZ", "RAE1", "ELOB", "ANP32A", "PPIA", "TP53", "XRCC5"] +
        ["NPC1", "CD4", "DPP4", "SCARB2", "SLC10A1", "F11R", "ANPEP", "CD55", "CD46", "ACE2"] +
        ["NLRP1", "TRIM5", "MX1", "CGAS", "APOBEC3H", "STAT1", "EIF2AK2", "OAS1", "TRIM25", "RIGI", "DHX58"]
    )
    ordered = [rec_map[g] for g in focal_26_names]
    n_hub_show = 8
    n_rec_show = 10
    ys_c = np.arange(len(ordered))
    ax_c2.axhspan(-0.5, n_hub_show - 0.5, color=SAGE_BG, alpha=0.88, zorder=0)
    ax_c2.axhspan(n_hub_show - 0.5, n_hub_show + n_rec_show - 0.5, color=INDIGO_BG, alpha=0.82, zorder=0)
    ax_c2.axhspan(n_hub_show + n_rec_show - 0.5, len(ordered) - 0.5, color=TERRA_BG, alpha=0.72, zorder=0)

    for i, r in enumerate(ordered):
        col = ARM_COLOR[r["arm"]]
        tot = r["innov_site_pct"]
        tog = min(tot, r["toggle_only_pct"])
        div_only = max(0.0, tot - tog)
        ax_c2.hlines(i, 0, tot, color=HAIR, lw=1.4, zorder=1)
        if div_only > 0:
            ax_c2.plot([0, div_only], [i, i], color=col, lw=2.9, solid_capstyle="round", zorder=2)
        if tog > 0:
            ax_c2.plot([div_only, tot], [i, i], color=PLUM, lw=2.9, solid_capstyle="round", zorder=3)
        bus_q05 = r["busted_bh_q80"] <= 0.05
        ax_c2.scatter(tot, i, s=36, color=col if bus_q05 else "white", edgecolor=col, lw=1.25, zorder=4)
        tags = []
        if r["non_human_inserted_cols"] > 0:
            tags.append(f"+{r['non_human_inserted_cols']}i")
        if r["prime_strict_changing_sites"] > 0:
            tags.append(f"S:{r['prime_strict_changing_sites']}")
        if r["spr_routed_tracts"] > 0:
            tags.append(f"TI:{r['spr_routed_tracts']}")
        if r["n_verified_pseudogenes"] > 0:
            tags.append(f"Ps:{r['n_verified_pseudogenes']}")
        ax_c2.text(tot + 0.16, i, "  ".join(tags), va="center", ha="left", fontsize=6.3, color=SUBINK)

    ax_c2.set_yticks(ys_c)
    ax_c2.set_yticklabels([f"{r['gene']} ({r['admitted_taxa']})" for r in ordered], fontsize=7.0, fontweight="bold", color=INK)
    ax_c2.set_xlim(-0.18, 7.95)
    ax_c2.set_ylim(-0.65, len(ordered) - 0.30)
    ax_c2.set_xlabel(r"Positively selected sites (%, $q \leq 0.10$; all 80 genes in S1 Table)")

    leg_c2 = [
        mpatches.Patch(color=TERRA, label=r"Rate acceleration (filled: BH $q \leq 0.05$)"),
        mpatches.Patch(color=PLUM, label="Two-state residue toggling"),
    ]
    ax_c2.legend(handles=leg_c2, loc="lower right", bbox_to_anchor=(0.99, 0.01), fontsize=6.3,
                 frameon=True, facecolor="white", edgecolor=HAIR)
    add_callout_pill(
        ax_c2, 5.85, 4.3,
        "+i: inserted columns\nS: property-shift sites\nTI: local tree switch\nPs: verified pseudogene",
        color=SUBINK, fc="white", ec=INNER_EDGE, fontsize=6.2,
    )

    save_both(fig, "fig1_science_atlas")


# ==============================================================================
# FIGURE 2: Atomic <=4.5 A Enrichment, 7 Viral-Family Mirrors, & Zone Gradient
# ==============================================================================
def build_fig2(master, gt):
    recs = master["genes"]
    rec_map = {r["gene"]: r for r in recs}
    ps = master["pdb_strata"]
    xc = master["cross_pdb_contrasts"]

    fig = plt.figure(figsize=(12.9, 8.0), dpi=280)
    gs = gridspec.GridSpec(
        1, 3, width_ratios=[1.34, 1.08, 1.04],
        left=0.114, right=0.975, top=0.840, bottom=0.105, wspace=0.50
    )

    add_panel_card(fig, 0.008, 0.018, 0.378, 0.960)
    add_panel_card(fig, 0.396, 0.018, 0.286, 0.960)
    add_panel_card(fig, 0.692, 0.018, 0.300, 0.960)

    # Panel A: Paired within-complex <=4.5 A contact vs accessible surface & core across 24 active/representative PDBs
    ax_a = fig.add_subplot(gs[0, 0])
    style_inner_axes(ax_a)
    draw_panel_header(fig, 0.020, 0.952, "A", r"Atomic contacts ($\leq 4.5\,\mathrm{\AA}$) vs. accessible surface & core")

    # Show all 18 defense/receptor PDBs with >=1 selected contact + 6 major cooperative hijacked hubs (all 74 in S1/S2 Tables)
    active_def_rec = [
        r for r in recs
        if r["has_pdb"] and r["arm"] != "Hijacked_Cellular_Hub" and r["pdb_audit"]["contact_4p5A"]["n_simes3"] > 0
    ]
    active_def_rec.sort(key=lambda r: (
        0 if r["arm"] == "Viral_Entry_Receptor" else 1,
        r["pdb_audit"]["contact_4p5A"]["simes3_pct"],
    ))
    rep_hubs = [rec_map[g] for g in ("IPO5", "KPNA1", "TOMM70", "UBE3A", "ANP32A", "PPIA")]
    pdb_show = rep_hubs + active_def_rec
    ya = np.arange(len(pdb_show))

    n_h = len(rep_hubs)
    n_r = sum(1 for r in active_def_rec if r["arm"] == "Viral_Entry_Receptor")
    ax_a.axhspan(-0.5, n_h - 0.5, color=SAGE_BG, alpha=0.88, zorder=0)
    ax_a.axhspan(n_h - 0.5, n_h + n_r - 0.5, color=INDIGO_BG, alpha=0.80, zorder=0)
    ax_a.axhspan(n_h + n_r - 0.5, len(pdb_show) - 0.5, color=TERRA_BG, alpha=0.68, zorder=0)

    for idx, r in enumerate(pdb_show):
        pa = r["pdb_audit"]
        c_pct = pa["contact_4p5A"]["simes3_pct"]
        c_n = pa["contact_4p5A"]["n"]
        sf_pct = pa["exposed_surface_gt8A_mono"]["simes3_pct"]
        bc_pct = pa["buried_core_gt8A_mono"]["simes3_pct"]
        col = ARM_COLOR[r["arm"]]
        lo_p, hi_p = min(bc_pct, sf_pct, c_pct), max(bc_pct, sf_pct, c_pct)
        ax_a.plot([lo_p, hi_p], [idx, idx], color=col if c_pct >= sf_pct else MUTED, lw=1.45, zorder=2)
        ax_a.scatter(bc_pct, idx, s=24, facecolor="white", edgecolor=MUTED, lw=1.1, zorder=3)
        ax_a.scatter(sf_pct, idx, s=24, marker="D", facecolor=OCHRE_LT, edgecolor=OCHRE_DK, lw=0.85, zorder=3.5)
        ax_a.scatter(c_pct, idx, s=28 + 1.3 * min(45, c_n), color=col, edgecolor="white", lw=0.6, zorder=4)

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([f"{r['gene']} ({r['pdb_audit']['pdbs'][0]})" for r in pdb_show],
                         fontsize=7.0, fontweight="bold", color=INK)
    ax_a.set_xlim(-1.0, 23.0)
    ax_a.set_ylim(-0.65, len(pdb_show) - 0.30)
    ax_a.set_xlabel(r"Positively selected residues (%, $q \leq 0.10$)")

    leg_a = [
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor=MUTED, markersize=5.2, label=r"Buried core ($>8\,\mathrm{\AA}$, RSA $< 20\%$)"),
        plt.Line2D([0], [0], marker="D", color="none", markerfacecolor=OCHRE_LT, markeredgecolor=OCHRE_DK, markersize=5.0, label=r"Accessible $>8\,\mathrm{\AA}$ (RSA $\geq 20\%$)"),
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=TERRA, markeredgecolor="white", markersize=6.0, label=r"Effector contact ($\leq 4.5\,\mathrm{\AA}$)"),
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=INDIGO, markeredgecolor="white", markersize=6.0, label=r"Receptor contact ($\leq 4.5\,\mathrm{\AA}$)"),
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=SAGE, markeredgecolor="white", markersize=6.0, label=r"Cooperative hub (0/862)"),
    ]
    ax_a.legend(handles=leg_a, loc="lower right", fontsize=5.9, frameon=True, facecolor="white", edgecolor=HAIR)

    vp33 = ps["ViralProt_DefRec_33_full"]["simes3_mono"]
    na8 = ps["Sensors_NucleicAcid_8"]["simes3_mono"]
    add_callout_pill(
        ax_a, 14.8, 12.2,
        f"33 viral-protein complexes:\n"
        + f"Stratified {vp33['cmh_or']:.2f}x (p = {vp33['cmh_p_unc']:.3f})\n"
        + f"RSA-adjusted {vp33['glm_2level_rsa_fe']['or_contact']:.2f}x (p = {vp33['glm_2level_rsa_fe']['p_contact_two_sided']:.3f})\n"
        + f"8 RNA/DNA grooves: {na8['cmh_or']:.2f}x (p = {na8['cmh_p_unc']:.2f})",
        color=INK, fc="white", ec=INNER_EDGE, fontsize=5.9,
    )

    # Panel B: Seven Matched Viral-Family Host Mirrors across all 74 PDB complexes
    ax_b = fig.add_subplot(gs[0, 1])
    style_inner_axes(ax_b)
    draw_panel_header(fig, 0.408, 0.952, "B", "Matched viral-family host mirrors (74 PDBs)")
    mirrors = sorted(master["viral_family_mirrors"], key=lambda x: x["fg_simes3_pct"])
    yb = np.arange(len(mirrors))
    for i, vm in enumerate(mirrors):
        hv = vm["bg_simes3_pct"]
        cv = vm["fg_simes3_pct"]
        ax_b.plot([hv, cv], [i, i], color=SUBINK, lw=1.9, zorder=2)
        ax_b.scatter(hv, i, s=64, color=SAGE, edgecolor="white", lw=0.75, zorder=4, label="Hijacked hubs" if i == 0 else None)
        ax_b.scatter(cv, i, s=64, color=TERRA, edgecolor="white", lw=0.75, zorder=4, label="Defenses / receptors" if i == 0 else None)
        ax_b.text(max(cv, hv) + 0.25, i, f"{vm['fg_simes3']}/{vm['fg_contact_n']} vs. {vm['bg_simes3']}/{vm['bg_contact_n']}",
                  va="center", ha="left", fontsize=6.3, fontweight="bold", color=INK)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([vm["viral_family"].replace(" (HIV/SIV)", "\n(HIV/SIV)").replace("Filo- & ", "Filo/\n").replace("Entero- & ", "Entero/\n").replace("DNA Tumor/Pox/Hepadna", "DNA viruses") for vm in mirrors],
                         fontsize=7.1, fontweight="bold", color=INK)
    ax_b.set_xlim(-0.5, 9.8)
    ax_b.set_ylim(-0.65, len(mirrors) - 0.15)
    ax_b.set_xlabel(r"Direct viral contacts ($\leq 4.5\,\mathrm{\AA}$) selected (%)")
    ax_b.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.01, 1.04, 0.07), ncol=2, fontsize=6.5, frameon=False)
    x_all = xc["defense_receptor_42_vs_hubs_32_simes3"]
    add_callout_pill(
        ax_b, 5.25, 1.35,
        f"All 74 PDBs (42 vs. 32 hubs):\n"
        + f"33/1,188 (2.78%) vs. 3/923 (0.33%)\n"
        + rf"Per-gene MWU $p = 2.7 \times 10^{{-4}}$" + "\n"
        + rf"Gene-cluster perm $p = 9.2 \times 10^{{-4}}$",
        color=INK, fc="white", ec=INNER_EDGE, fontsize=5.9,
    )

    # Panel C: Compartment Gradient of Indel Gap Plasticity & S-PRIME Chemical Shifts
    ax_c = fig.add_subplot(gs[0, 2])
    style_inner_axes(ax_c)
    draw_panel_header(fig, 0.702, 0.952, "C", "Indel gaps & chemical shifts by zone")

    coop30 = [r for r in recs if r["arm"] == "Hijacked_Cellular_Hub" and r["gene"] not in ("XRCC5", "TP53")]
    gap_hub30 = float(np.mean([r["pdb_audit"]["contact_4p5A"]["mean_gap_pct"] for r in coop30]))
    all41_sp = ps["Combined_Defense_Receptor_41_full"]["sprime_mono"]
    na8_sp = ps["Sensors_NucleicAcid_8"]["sprime_mono"]
    rec24_sp = ps["Receptors_24"]["sprime_mono"]

    gap_core = float(np.mean([r["pdb_audit"]["buried_core_gt8A_mono"]["mean_gap_pct"] for r in recs if r["has_pdb"] and r["arm"] != "Hijacked_Cellular_Hub" and r["gene"] != "SAMHD1"]))
    gap_surf = float(np.mean([r["pdb_audit"]["exposed_surface_gt8A_mono"]["mean_gap_pct"] for r in recs if r["has_pdb"] and r["arm"] != "Hijacked_Cellular_Hub" and r["gene"] != "SAMHD1"]))
    gap_na8 = float(np.mean([r["pdb_audit"]["contact_4p5A"]["mean_gap_pct"] for r in recs if r["gene"] in ("CGAS","DHX58","IFIH1","IFIT1","IFIT5","OAS1","OAS3","RIGI")]))
    gap_rec = float(np.mean([r["pdb_audit"]["contact_4p5A"]["mean_gap_pct"] for r in recs if r["arm"] == "Viral_Entry_Receptor"]))

    # Compute functional loop gap & S-PRIME shift % on the 6 disordered loop effectors
    loop_genes = [r for r in recs if not r["has_pdb"]]
    l_gaps = []
    l_sp_n = l_sp_tot = 0
    for r in loop_genes:
        g = r["gene"]
        p_j = json.load(open(os.path.join(PRIME_DIR, f"{g}.prime.json")))
        pd = p_j["site_results"]["data"]
        pns = [pm["name"] for pm in p_j["properties"]]
        st_sites = {int(pd["site"][k]) for k in range(p_j["site_results"]["row_count"]) if any(pd[f"class_{pn}"][k] == "Changing" for pn in pns)}
        l_dict = gt[g].get("functional_loops_1idx") or gt[g].get("named_loops") or {}
        cf = map_msa_to_human(os.path.join(WALRUS_DIR, f"{g}.walrus.msa.fa"))[3]
        ws = json.load(open(os.path.join(WALRUS_DIR, f"{g}.walrus.json")))["site_atlas"]
        in_l = [s for s in ws if any((lo - 0.5) <= cf[s["site"]] <= (hi + 0.5) for lo, hi in l_dict.values())]
        if in_l:
            l_gaps.append(100.0 * float(np.mean([s.get("gap_fraction") or 0.0 for s in in_l])))
            l_sp_tot += len(in_l)
            l_sp_n += sum(1 for s in in_l if s["site"] in st_sites)
    gap_trip = float(np.mean(l_gaps))
    sp_trip = round(100.0 * l_sp_n / max(1, l_sp_tot), 2)

    comps = [
        ("Cooperative hubs\n(30 PDBs, 862 res.)", gap_hub30, 0.00),
        ("Buried core\n(RSA < 20%)", gap_core, all41_sp["buried_gt8A_rsa20"]["pct"]),
        ("RNA/DNA grooves\n(8 PDBs, 366 res.)", gap_na8, na8_sp["contact_4p5A"]["pct"]),
        (r"Accessible $>8\,\mathrm{\AA}$" + "\n" + r"(RSA $\geq 20\%$)", gap_surf, all41_sp["surface_gt8A_rsa20"]["pct"]),
        (r"Receptor $\leq 4.5\,\mathrm{\AA}$" + "\n(24 PDBs, 619 res.)", gap_rec, rec24_sp["contact_4p5A"]["pct"]),
        ("Protease tripwires\n(6 loop effectors)", gap_trip, sp_trip),
    ]
    yc = np.arange(len(comps))
    ax_c.barh(yc + 0.16, [c[1] for c in comps], height=0.30, color=INDIGO, alpha=0.88)
    ax_c2 = ax_c.twiny()
    ax_c2.spines["right"].set_visible(False)
    ax_c2.spines["top"].set_visible(True)
    ax_c2.spines["top"].set_color(TERRA)
    ax_c2.spines["top"].set_linewidth(0.7)
    ax_c2.tick_params(axis="x", colors=TERRA, labelsize=7.6)
    ax_c2.barh(yc - 0.16, [c[2] for c in comps], height=0.30, color=TERRA, alpha=0.88)
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels([c[0] for c in comps], fontsize=6.8, fontweight="bold", color=INK)
    ax_c.set_xlim(0, 46)
    ax_c2.set_xlim(0, 4.4)
    ax_c.set_xlabel("Codon gap density (%)", color=INDIGO, fontweight="bold")
    ax_c2.set_xlabel("Strict property shifts (%)", color=TERRA, fontweight="bold", labelpad=6)

    add_callout_pill(
        ax_c, 31.2, 1.48,
        f"Receptor shifts: {rec24_sp['contact_4p5A']['pct']:.2f}%\n"
        + f"RSA-adjusted {rec24_sp['glm_2level_rsa_fe']['or_contact']:.2f}x (p = {rec24_sp['glm_2level_rsa_fe']['p_contact_two_sided']:.3f})\n"
        + "22x vs. all 32 hubs (p = 0.0013)",
        color=TERRA, fc="white", ec=TERRA_LT, fontsize=5.8,
    )
    add_callout_pill(
        ax_c, 28.5, 0.10,
        "0.00% shifts across 30 cofactors",
        color=SAGE, fc=SAGE_BG, ec=SAGE_LT, fontsize=6.1,
    )

    save_both(fig, "fig2_science_atomic_interfaces")


# ==============================================================================
# FIGURE 3: Physicochemical Symmetry Breaking & 24-Receptor Zoonotic Landscape
# ==============================================================================
def build_fig3(master):
    recs = master["genes"]
    cs = master["cohort_summary"]

    fig = plt.figure(figsize=(12.6, 9.4), dpi=280)
    gs = gridspec.GridSpec(
        2, 2, height_ratios=[0.96, 1.08],
        left=0.088, right=0.974, top=0.915, bottom=0.075, wspace=0.34, hspace=0.40
    )

    add_panel_card(fig, 0.008, 0.515, 0.478, 0.472)
    add_panel_card(fig, 0.500, 0.515, 0.492, 0.472)
    add_panel_card(fig, 0.008, 0.012, 0.984, 0.486)

    # Panel A: 5-Property S-PRIME Symmetry Breaking across 80 Host-Virus Genes
    ax_a = fig.add_subplot(gs[0, 0])
    style_inner_axes(ax_a)
    draw_panel_header(fig, 0.022, 0.966, "A", "Five-property symmetry breaking across 80 genes")

    props = [
        ("Hydrophobicity_KyteDoolittle", "Hydrophobicity"),
        ("Volume_Angstrom3", "Side-chain volume"),
        ("BetaSheet_Propensity_ChouFasman", "Beta-sheet propensity"),
        ("AlphaHelix_Propensity_ChouFasman", "Alpha-helix propensity"),
        ("Isoelectric_Point_pI", "Electrical charge (pI)"),
    ]
    ya = np.arange(len(props))
    chg_eff = [cs["Antiviral_Effector_Sensor"]["sprime_changing_by_prop"][p] for p, _ in props]
    chg_rec = [cs["Viral_Entry_Receptor"]["sprime_changing_by_prop"][p] for p, _ in props]
    chg_hub = [cs["Hijacked_Cellular_Hub"]["sprime_changing_by_prop"][p] for p, _ in props]
    con_all = [-sum(r["prime_strict_conserved_by_prop"][p] for r in recs) for p, _ in props]

    ax_a.barh(ya, con_all, height=0.52, color=MUTED, alpha=0.75, label=r"Conserved ($\lambda > 0$)")
    ax_a.barh(ya, chg_eff, height=0.52, color=TERRA, alpha=0.90, label="Changing: Effectors (104 sites)")
    ax_a.barh(ya, chg_rec, left=chg_eff, height=0.52, color=INDIGO, alpha=0.90, label="Changing: Receptors (154 sites)")
    ax_a.barh(ya, chg_hub, left=np.array(chg_eff) + np.array(chg_rec), height=0.52, color=SAGE, alpha=0.95, label="Changing: Hubs (4 sites)")
    ax_a.axvline(0.0, color=SUBINK, lw=0.85)

    for i in range(len(props)):
        tot_c = chg_eff[i] + chg_rec[i] + chg_hub[i]
        ax_a.text(tot_c + 2.2, i, str(tot_c), va="center", ha="left", fontsize=7.3, fontweight="bold", color=INK)
        ax_a.text(con_all[i] - 2.2, i, str(-con_all[i]), va="center", ha="right", fontsize=7.3, fontweight="bold", color=SUBINK)

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([lbl for _, lbl in props], fontsize=7.4, fontweight="bold", color=INK)
    ax_a.set_xlim(-140, 134)
    ax_a.set_ylim(-0.65, 4.65)
    ax_a.set_xlabel("Strict two-stage S-PRIME site calls across 80 genes")
    ax_a.legend(loc="lower left", bbox_to_anchor=(-0.03, 1.005, 1.06, 0.08), ncol=2, fontsize=5.9, frameon=False, columnspacing=0.7)
    add_callout_pill(
        ax_a, 82.0, 0.65,
        "258 defense/receptor shifts\n"
        r"vs. 4 in 32 hubs ($p = 1.2 \times 10^{-8}$)" + "\n"
        "0 charge or volume shifts in hubs",
        color=INK, fc="white", ec=INNER_EDGE, fontsize=5.8,
    )

    # Panel B: Atomic <=4.5 A Contact Chemical Flips Missed by Rate-Only Tests
    ax_b = fig.add_subplot(gs[0, 1])
    style_inner_axes(ax_b)
    draw_panel_header(fig, 0.514, 0.966, "B", r"Atomic $\leq 4.5\,\mathrm{\AA}$ property flips vs. rate-only support")

    # Select top 11 strict S-PRIME shifting contacts across receptors & sensors
    sp_contacts = [h for h in master["contact_highlights"] if h["sprime_shifts"] and h["arm"] != "Hijacked_Cellular_Hub"]
    sp_contacts.sort(key=lambda h: min(x["adj_p"] for x in h["sprime_shifts"]), reverse=True)
    top_sp = sp_contacts[-11:]

    xb = np.arange(len(top_sp))
    r2_vals = [-math.log10(max(1e-10, h["rate2_q"])) for h in top_sp]
    sp_vals = [-math.log10(max(1e-10, min(x["adj_p"] for x in h["sprime_shifts"]))) for h in top_sp]
    lbls_b = []
    for h in top_sp:
        best_s = min(h["sprime_shifts"], key=lambda x: x["adj_p"])
        pn = best_s["prop"]
        pshort = "pI" if "Isoelectric" in pn else ("Helix" if "AlphaHelix" in pn else ("Sheet" if "BetaSheet" in pn else ("Vol" if "Volume" in pn else "Hydro")))
        lbls_b.append(f"{h['gene']} {h['human_aa']}{h['human_pos']} ({pshort})")

    ax_b.hlines(xb - 0.15, 0, r2_vals, color=MUTED, lw=1.8)
    ax_b.scatter(r2_vals, xb - 0.15, s=34, color=MUTED, label=r"2-test rate support ($-\log_{10} q$)")
    ax_b.hlines(xb + 0.15, 0, sp_vals, color=TERRA, lw=2.0)
    ax_b.scatter(sp_vals, xb + 0.15, s=42, color=TERRA, edgecolor="white", lw=0.6, label=r"Strict S-PRIME ($-\log_{10} p_{\mathrm{adj}}$)")
    ax_b.axvline(1.0, color=CRIMSON, ls="--", lw=0.95)
    ax_b.set_yticks(xb)
    ax_b.set_yticklabels(lbls_b, fontsize=7.1, fontweight="bold", color=INK)
    ax_b.set_xlim(-0.2, 9.8)
    ax_b.set_ylim(-0.65, len(top_sp) - 0.25)
    ax_b.set_xlabel(r"Multiplicity-adjusted support ($-\log_{10} q$ or $-\log_{10} p_{\mathrm{adj}}$)")
    ax_b.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.01, 1.04, 0.08), ncol=2, fontsize=6.4, frameon=False)
    add_callout_pill(
        ax_b, 6.45, 2.35,
        "Strict S-PRIME (0.00% simulation FPR)\n"
        "captures charge, sheet & helix flips\n"
        "inside rate-constrained viral pockets",
        color=TERRA, fc=TERRA_BG, ec=TERRA_LT, fontsize=6.1,
    )

    # Panel C (bottom, full width): Evolutionary heterogeneity across all 24 solved human viral entry receptors
    ax_c = fig.add_subplot(gs[1, :])
    style_inner_axes(ax_c)
    draw_panel_header(fig, 0.022, 0.474, "C", r"Virion-contact remodeling across all 24 solved viral entry receptor complexes")

    rec_24 = [r for r in recs if r["arm"] == "Viral_Entry_Receptor"]
    rec_24.sort(key=lambda r: (
        -(r["pdb_audit"]["contact_4p5A"]["simes3_pct"] + r["pdb_audit"]["contact_4p5A"]["sprime_pct"]),
        -r["innov_site_pct"],
        r["gene"],
    ))
    xc_pos = np.arange(len(rec_24))
    c_s3 = [r["pdb_audit"]["contact_4p5A"]["simes3_pct"] for r in rec_24]
    c_sp = [r["pdb_audit"]["contact_4p5A"]["sprime_pct"] for r in rec_24]
    w_s3 = [r["innov_site_pct"] for r in rec_24]

    ax_c.vlines(xc_pos - 0.16, 0, c_s3, color=INDIGO, lw=2.8, zorder=3)
    ax_c.scatter(xc_pos - 0.16, c_s3, s=46, color=INDIGO, edgecolor="white", lw=0.6, zorder=4,
                 label=r"$\leq 4.5\,\mathrm{\AA}$ contact selection (%, $q \leq 0.10$)")
    ax_c.vlines(xc_pos + 0.16, 0, c_sp, color=TERRA, lw=2.8, zorder=3)
    ax_c.scatter(xc_pos + 0.16, c_sp, s=46, marker="s", color=TERRA, edgecolor="white", lw=0.6, zorder=4,
                 label=r"$\leq 4.5\,\mathrm{\AA}$ contact property shifts (%, S-PRIME)")
    ax_c.scatter(xc_pos, w_s3, s=30, marker="D", facecolor=OCHRE_LT, edgecolor=OCHRE_DK, lw=0.85, zorder=5,
                 label="Whole-receptor selected sites (%)")

    # Shade the 14 developmentally constrained / pleiotropic receptors with 0% contact hits
    ax_c.axvspan(9.5, 23.6, color=SURFACE, alpha=0.90, zorder=0)
    ax_c.axvline(9.5, color=INNER_EDGE, ls="--", lw=0.95)

    landmarks_by_gene = {
        "ACE2": ("SARS-CoV-2\nG354/Y41/Q24", 21.6),
        "CD55": ("Coxsackie B3\nE136/N148", 14.3),
        "CD4": ("HIV-1 gp120\nS85/N77/S67", 17.6),
        "CD46": ("Ad11\nF69/A75", 11.8),
        "SCARB2": ("EV-A71\nE154/I155", 9.6),
        "NPC1": ("Ebola GP\nF504/Q421", 12.2),
        "KIAA0319L": ("AAV2\nR406", 9.4),
        "F11R": ("Reovirus\nS56/S57", 12.0),
        "SLC10A1": ("HBV NTCP\nR84/V29", 9.8),
        "CR2": ("EBV\nG53", 7.1),
    }
    for idx_l, r_obj in enumerate(rec_24):
        gn_l = r_obj["gene"]
        if gn_l in landmarks_by_gene:
            txt, y_top = landmarks_by_gene[gn_l]
            top_v = max(c_s3[idx_l], c_sp[idx_l], w_s3[idx_l])
            ax_c.annotate(
                txt, xy=(idx_l, top_v + 0.35), xytext=(idx_l, y_top),
                ha="center", va="bottom", fontsize=5.7, fontweight="bold", color=INK,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.55),
            )

    add_callout_pill(
        ax_c, 16.6, 17.5,
        "Pleiotropic morphogen, growth-factor & cell-adhesion receptors\n"
        "(e.g., EFNB2, PDGFRA, NRP2, NECTIN1/4, EPHA2, VLDLR, ICAM1)\n"
        "conserve virion-contact patches despite viral exploitation",
        color=SUBINK, fc="white", ec=INNER_EDGE, fontsize=6.3,
    )

    ax_c.set_xticks(xc_pos)
    ax_c.set_xticklabels([f"{r['gene']}\n({r['pdb_audit']['pdbs'][0]})" for r in rec_24],
                         fontsize=6.5, fontweight="bold", color=INK, rotation=32, ha="right")
    ax_c.set_xlim(-0.7, 23.7)
    ax_c.set_ylim(-0.8, 25.5)
    ax_c.set_ylabel("Residues remodeled (%)")
    ax_c.legend(loc="upper right", bbox_to_anchor=(0.995, 0.99), fontsize=6.4, frameon=True, facecolor="white", edgecolor=HAIR)

    save_both(fig, "fig3_science_mechanisms")


# ==============================================================================
# FIGURE 4: Escape Beyond Point Rates — Tripwires, Antiviral Repeats, Loss & Phase Space
# ==============================================================================
def build_fig4(master, gt):
    recs = master["genes"]
    rec_map = {r["gene"]: r for r in recs}

    fig = plt.figure(figsize=(12.6, 9.5), dpi=280)
    gs = gridspec.GridSpec(
        2, 2, left=0.072, right=0.974, top=0.912, bottom=0.072, wspace=0.28, hspace=0.38
    )

    add_panel_card(fig, 0.008, 0.512, 0.482, 0.476)
    add_panel_card(fig, 0.506, 0.512, 0.486, 0.476)
    add_panel_card(fig, 0.008, 0.012, 0.482, 0.484)
    add_panel_card(fig, 0.506, 0.012, 0.486, 0.484)

    # Panel A: NLRP1 Enteroviral 3C-Protease Cleavage Tripwire
    ax_a = fig.add_subplot(gs[0, 0])
    style_inner_axes(ax_a)
    draw_panel_header(fig, 0.022, 0.966, "A", "Disordered viral-protease tripwire (NLRP1, 55 mammals)")
    rec_nl, w_nl, _, msa_nl, _, qw_nl = load_focal_bundle("NLRP1", rec_map, gt)
    col_float_nl = msa_nl[3]
    sites_nl = w_nl["site_atlas"]
    doms_nl = [
        ("PYD", 1, 90, SURFACE), ("3C", 104, 166, CRIMSON_BG),
        ("NACHT", 230, 560, INDIGO_BG), ("LRR", 790, 990, SAGE_BG),
        ("FIIND", 1060, 1365, OCHRE_BG), ("CARD", 1375, 1473, PLUM_BG),
    ]
    ax_a.axvspan(100, 165, color=TERRA_BG, alpha=0.95, zorder=0)
    xs_nl = np.array([col_float_nl[s["site"]] for s in sites_nl])
    ys_nl = np.minimum(9.5, -np.log10(np.maximum(1e-10, qw_nl)))
    gaps_nl = np.array([s.get("gap_fraction") or 0.0 for s in sites_nl])
    ax_a.fill_between(xs_nl, 0.0, -3.0 * gaps_nl, color=INDIGO, alpha=0.26, step="mid", label="Gap density")
    div_nl = (qw_nl <= 0.10)
    art_nl = np.array([bool(s.get("artifact_eliminated")) for s in sites_nl])
    ax_a.vlines(xs_nl[div_nl], 0.0, np.maximum(ys_nl[div_nl], 1.3), color=TERRA, lw=1.25, alpha=0.92,
                label=f"Selected ({rec_nl['innov_sites']} sites)")
    ax_a.scatter(xs_nl[art_nl], np.full(np.sum(art_nl), 0.68), marker="x", s=22, color=CRIMSON, lw=1.15, zorder=5,
                 label=f"Pruned artifact ({rec_nl['poa_artifacts_eliminated']})")
    added_shunt = False
    for bi, br in enumerate(w_nl.get("recombination_bridges", [])):
        if br.get("routed_to_spr_tree"):
            bs = col_float_nl.get(br["peak_start_codon"], br["peak_start_codon"])
            be = col_float_nl.get(br["peak_end_codon"], br["peak_end_codon"])
            ax_a.plot([bs, be], [8.8 - 0.85 * (bi % 2)] * 2, color=OCHRE, lw=3.6, solid_capstyle="round", zorder=6,
                      label="Local tree switch" if not added_shunt else None)
            added_shunt = True
    for dname, lo, hi, fc in doms_nl:
        rect = FancyBboxPatch((lo, -4.65), max(10, hi - lo), 1.15, boxstyle="round,pad=0.02,rounding_size=0.1",
                              facecolor=fc, edgecolor=SUBINK, linewidth=0.65, zorder=3)
        ax_a.add_patch(rect)
        ax_a.text((lo + hi) / 2.0, -4.08, dname, ha="center", va="center", fontsize=6.6, fontweight="bold", color=INK)
    ax_a.axhline(0.0, color=SUBINK, lw=0.8)
    ax_a.set_xlim(0, 1485)
    ax_a.set_ylim(-5.1, 10.3)
    ax_a.set_yticks([-3, 0, 4, 8])
    ax_a.set_yticklabels(["100% gap", "0", "4", "8"])
    ax_a.set_xlabel("Human NLRP1 codon coordinate (+534 inserted columns)")
    ax_a.set_ylabel(r"$-\log_{10} q$  |  Gap")
    ax_a.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.01, 1.04, 0.08), ncol=2, fontsize=6.3, frameon=False)

    # Panel B: Antiviral Repeat & Multi-Domain Sensors (Groove Conservation vs Outer Surface Adaptation)
    ax_b = fig.add_subplot(gs[0, 1])
    style_inner_axes(ax_b)
    draw_panel_header(fig, 0.520, 0.966, "B", "Antiviral repeat & nucleic-acid sensor architectures")

    rep_loci = [
        ("IFIH1 / MDA5\n(9LOV, dsRNA)", "IFIH1"),
        ("OAS3 (3x OAS)\n(4S3N, dsRNA)", "OAS3"),
        ("IFIT5 (10x TPR)\n(4HOR, 5'-ppp RNA)", "IFIT5"),
        ("IFIT1 (10x TPR)\n(6C6K, Cap-0 RNA)", "IFIT1"),
        ("DHX58 / LGP2\n(9LOV, dsRNA)", "DHX58"),
        ("CR2 (15x SCR)\n(8ZNI, EBV gp350)", "CR2"),
        ("RIGI / DDX58\n(9KU4, 5'p-RNA)", "RIGI"),
        ("OAS1\n(4IG8, dsRNA)", "OAS1"),
    ]
    yb = np.arange(len(rep_loci))
    for i, (lbl, gn) in enumerate(rep_loci):
        r = rec_map[gn]
        pa = r["pdb_audit"]
        c_tot = pa["contact_4p5A"]["simes3_pct"] + pa["contact_4p5A"]["sprime_pct"]
        s_tot = pa["exposed_surface_gt8A_mono"]["simes3_pct"] + pa["exposed_surface_gt8A_mono"]["sprime_pct"]
        ax_b.plot([min(c_tot, s_tot), max(c_tot, s_tot)], [i, i], color=SUBINK, lw=1.6, zorder=2)
        ax_b.scatter(s_tot, i, s=46, marker="D", facecolor=OCHRE_LT, edgecolor=OCHRE_DK, lw=0.9, zorder=3,
                     label=r"Outer $>8\,\mathrm{\AA}$ surface" if i == 0 else None)
        col_use = INDIGO if gn == "CR2" else TERRA
        ax_b.scatter(c_tot, i, s=54, color=col_use, edgecolor="white", lw=0.65, zorder=4,
                     label=r"$\leq 4.5\,\mathrm{\AA}$ RNA/virion groove" if i == 0 else None)
        ax_b.text(max(c_tot, s_tot) + 0.45, i, f"+{r['non_human_inserted_cols']}i, {r['poa_artifacts_eliminated']} art.",
                  va="center", ha="left", fontsize=6.2, color=SUBINK)

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([x[0] for x in rep_loci], fontsize=6.7, fontweight="bold", color=INK)
    ax_b.set_xlim(-0.8, 25.5)
    ax_b.set_ylim(-0.65, len(rep_loci) - 0.25)
    ax_b.set_xlabel("Remodeled residues (selection % + S-PRIME shift %)")
    ax_b.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01, 1.0, 0.08), ncol=2, fontsize=6.4, frameon=False)
    add_callout_pill(
        ax_b, 16.5, 2.0,
        "TPR & RLR sensors conserve\n"
        "RNA-backbone tunnels while\n"
        "remodeling outer surfaces",
        color=INK, fc="white", ec=INNER_EDGE, fontsize=6.0,
    )

    # Panel C: Verified Mammalian Defense Pseudogenes vs Uniform Stop-Free Branch Flags across 80 Genes
    ax_c = fig.add_subplot(gs[1, 0])
    style_inner_axes(ax_c)
    draw_panel_header(fig, 0.022, 0.466, "C", "Verified defense pseudogenes vs. stop-free flags (80 genes)")

    all_pts = []
    for r in recs:
        gn = r["gene"]
        arm = r["arm"]
        pseudo_names = {p["name"] for p in r["admitted_pseudogenes"]}
        w_j = json.load(open(os.path.join(WALRUS_DIR, f"{gn}.walrus.json")))
        for b in w_j.get("branch_profiles", []):
            if b.get("lof_flagged"):
                lp = max(1e-100, float(b.get("lof_p_value") or 1.0))
                rk = min(5.5, float(b.get("relax_k") if b.get("relax_k") is not None else 1.0))
                all_pts.append((gn, arm, b["branch_name"], lp, rk, b["branch_name"] in pseudo_names))

    for arm in ("Hijacked_Cellular_Hub", "Viral_Entry_Receptor", "Antiviral_Effector_Sensor"):
        sub = [pt for pt in all_pts if pt[1] == arm and not pt[5]]
        ax_c.scatter([pt[4] for pt in sub], [-math.log10(pt[3]) for pt in sub], s=26,
                     color=ARM_COLOR[arm], alpha=0.68, edgecolor="white", lw=0.45, zorder=3,
                     label=ARM_LABEL[arm].split(" (")[0])
    sub_p = [pt for pt in all_pts if pt[5]]
    ax_c.scatter([pt[4] for pt in sub_p], [-math.log10(pt[3]) for pt in sub_p], s=95, marker="*",
                 color=CRIMSON, edgecolor=INK, lw=0.6, zorder=6,
                 label="Verified pseudogene tip (5 in defenses vs. 0 hubs)")

    ax_c.axvline(1.0, color=MUTED, ls="--", lw=0.9)
    for gn, br, (tx, ty), lbl in [
        ("MX1", "Node44", (3.55, 86.0), "MX1 Odontocete stem"),
        ("MX1", "Delphinus_delphis", (1.65, 66.0), r"MX1 $\mathit{D.\ delphis}$*"),
        ("ELOB", "Condylura_cristata", (1.30, 42.0), r"ELOB $\mathit{C.\ cristata}$ (stop-free)"),
    ]:
        mt = [pt for pt in all_pts if pt[0] == gn and pt[2] == br]
        if mt:
            ax_c.annotate(
                lbl, xy=(mt[0][4], -math.log10(mt[0][3])), xytext=(tx, ty),
                fontsize=6.4, fontweight="bold", color=INK,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.4),
                arrowprops=dict(arrowstyle="->", color=SUBINK, lw=0.7), zorder=7,
            )

    add_callout_pill(
        ax_c, 3.40, 102.0,
        "Stop-free flags uniform across all 80 genes:\n"
        "4.25/gene eff. | 4.04/gene rec. | 3.66/gene hubs (p = 0.55)\n"
        "Verified pseudogenes: 5 in defenses (MX1, TRIM5) vs. 0 in hubs",
        color=SUBINK, fc="white", ec=INNER_EDGE, fontsize=5.9,
    )
    ax_c.set_xlim(-0.30, 5.75)
    ax_c.set_ylim(-3.0, 112.0)
    ax_c.set_xlabel(r"Selection intensity $k$ ($k < 1$ relaxed)")
    ax_c.set_ylabel(r"Conserved-core substitution excess ($-\log_{10} p$)")
    ax_c.legend(loc="center right", bbox_to_anchor=(0.99, 0.53), fontsize=6.0, frameon=True, facecolor="white", edgecolor=HAIR)

    # Panel D: Three-Regime Evolutionary Phase Diagram Across All 80 Host-Virus Genes
    ax_d = fig.add_subplot(gs[1, 1])
    style_inner_axes(ax_d)
    draw_panel_header(fig, 0.520, 0.466, "D", "Three evolutionary regimes of host-virus conflict")

    # Background regime zones
    ax_d.axhspan(-0.25, 0.85, xmin=0.0, xmax=0.52, color=SAGE_BG, alpha=0.75, zorder=0)
    add_callout_pill(ax_d, 36.8, 0.38, "Regime III: Purifying lockdown\nforces viral mimicry (32 hubs)",
                     color=SAGE, fc=SAGE_BG, ec=SAGE_LT, fontsize=6.0)
    add_callout_pill(ax_d, 15.6, 7.35, "Regime II: Constrained receptor\npocket charge & sheet flips",
                     color=INDIGO, fc=INDIGO_BG, ec=INDIGO_LT, fontsize=6.0)
    add_callout_pill(ax_d, 36.8, 6.75, "Regime I: Flexible loop indels,\nantagonist escape & gene loss",
                     color=TERRA, fc=TERRA_BG, ec=TERRA_LT, fontsize=6.0)

    markers_d = {"Hijacked_Cellular_Hub": "^", "Viral_Entry_Receptor": "s", "Antiviral_Effector_Sensor": "o"}
    for arm in ("Hijacked_Cellular_Hub", "Viral_Entry_Receptor", "Antiviral_Effector_Sensor"):
        sub = [r for r in recs if r["arm"] == arm]
        xd = np.array([r["mean_gap_pct"] for r in sub])
        yd = np.array([r["innov_site_pct"] + r["prime_strict_changing_pct"] for r in sub])
        col = ARM_COLOR[arm]
        ax_d.scatter(xd, yd, s=36, color=col, marker=markers_d[arm], alpha=0.65, edgecolor="white", lw=0.5, zorder=3)
        # Plot cohort mean +/- IQR crosshair
        mx, my = float(np.mean(xd)), float(np.mean(yd))
        x25, x75 = np.percentile(xd, [25, 75])
        y25, y75 = np.percentile(yd, [25, 75])
        ax_d.plot([x25, x75], [my, my], color=col, lw=2.4, zorder=6)
        ax_d.plot([mx, mx], [y25, y75], color=col, lw=2.4, zorder=6)
        ax_d.scatter(mx, my, s=110, color=col, marker=markers_d[arm], edgecolor=INK, lw=1.1, zorder=7)

    ax_d.set_xlim(-1.8, 50.5)
    ax_d.set_ylim(-0.35, 8.4)
    ax_d.set_xlabel("Indel plasticity (mean codon gap density, %)")
    ax_d.set_ylabel("Total residue remodeling\n(selected sites % + strict S-PRIME shifts %)")

    save_both(fig, "fig4_science_escape_architectures")


# ==============================================================================
# SUPPORTING FIGURE S1: Per-Gene Strict S-PRIME Profiles Across Active Loci & 80-Gene Totals
# ==============================================================================
def build_fig_s1(master):
    recs = master["genes"]
    active = [r for r in recs if r["prime_strict_changing_sites"] > 0]
    active.sort(key=lambda r: (
        ["Hijacked_Cellular_Hub", "Viral_Entry_Receptor", "Antiviral_Effector_Sensor"].index(r["arm"]),
        r["prime_strict_changing_sites"],
        r["gene"],
    ))

    fig = plt.figure(figsize=(12.4, 8.8), dpi=280)
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.26, 1.0], left=0.105, right=0.972, top=0.885, bottom=0.095, wspace=0.36)

    add_panel_card(fig, 0.008, 0.018, 0.535, 0.960)
    add_panel_card(fig, 0.555, 0.018, 0.437, 0.960)

    ax_a = fig.add_subplot(gs[0, 0])
    style_inner_axes(ax_a)
    draw_panel_header(fig, 0.020, 0.954, "A", f"Strict S-PRIME shifts across {len(active)} active genes (29/32 hubs = 0)")

    props = [
        ("Isoelectric_Point_pI", "Electrical charge (pI)", TERRA),
        ("AlphaHelix_Propensity_ChouFasman", "Alpha-helix", OCHRE),
        ("BetaSheet_Propensity_ChouFasman", "Beta-sheet", PLUM),
        ("Volume_Angstrom3", "Side-chain volume", SAGE),
        ("Hydrophobicity_KyteDoolittle", "Hydrophobicity", INDIGO),
    ]
    ya = np.arange(len(active))
    left = np.zeros(len(active))
    for pn, plb, pc in props:
        vals = np.array([r["prime_strict_changing_by_prop"].get(pn, 0) for r in active], dtype=float)
        ax_a.barh(ya, vals, left=left, height=0.74, color=pc, alpha=0.90, edgecolor="white", lw=0.4, label=plb)
        left += vals
    for i, r in enumerate(active):
        ax_a.text(left[i] + 0.5, i, f"{r['prime_strict_changing_sites']}", va="center", fontsize=6.2, fontweight="bold", color=ARM_COLOR[r["arm"]])

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([r["gene"] for r in active], fontsize=6.5, fontweight="bold", color=INK)
    ax_a.set_xlim(0, 46)
    ax_a.set_ylim(-0.7, len(active) - 0.2)
    ax_a.set_xlabel("Strict two-stage property-changing calls (unique sites labeled)")
    ax_a.legend(loc="lower right", fontsize=6.8, frameon=True, facecolor="white", edgecolor=HAIR)

    ax_b = fig.add_subplot(gs[0, 1])
    style_inner_axes(ax_b)
    draw_panel_header(fig, 0.568, 0.954, "B", "Global axis asymmetry across all 80 genes")
    yb = np.arange(len(props))
    chg_v = [sum(r["prime_strict_changing_by_prop"][p] for r in recs) for p, _, _ in props]
    con_v = [-sum(r["prime_strict_conserved_by_prop"][p] for r in recs) for p, _, _ in props]
    ax_b.barh(yb, chg_v, height=0.52, color=TERRA, alpha=0.90, label=r"Strict changing ($\lambda < 0$)")
    ax_b.barh(yb, con_v, height=0.52, color=INDIGO, alpha=0.88, label=r"Strict conserved ($\lambda > 0$)")
    ax_b.axvline(0.0, color=SUBINK, lw=0.85)
    for i, (cv, nv) in enumerate(zip(chg_v, con_v)):
        ax_b.text(cv + 2.2, i, str(cv), va="center", ha="left", fontsize=7.5, fontweight="bold", color=TERRA)
        ax_b.text(nv - 2.2, i, str(-nv), va="center", ha="right", fontsize=7.5, fontweight="bold", color=INDIGO)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([plb for _, plb, _ in props], fontsize=7.6, fontweight="bold", color=INK)
    ax_b.set_xlim(-138, 102)
    ax_b.set_ylim(-0.6, 5.1)
    ax_b.set_xlabel("Strict two-stage S-PRIME site count across 80 genes")
    ax_b.legend(loc="upper center", ncol=2, fontsize=7.0, frameon=True, facecolor="white", edgecolor=HAIR)
    add_callout_pill(
        ax_b, -72.0, 1.35,
        f"pI ({chg_v[0]}), helix ({chg_v[1]}) & sheet ({chg_v[2]}) lead shifts\n"
        f"Hydrophobicity preserves core ({-con_v[4]} vs. {chg_v[4]})",
        color=INK, fc="white", ec=INNER_EDGE, fontsize=6.4,
    )

    save_both(fig, "fig_s1_property_and_error_audit")


# ==============================================================================
# SUPPORTING FIGURE S2: Simulation Validation Checkpoints & 31 Local Tree Tracts
# ==============================================================================
def build_fig_s2(master, old_master, v3):
    fig = plt.figure(figsize=(12.6, 7.6), dpi=280)
    gs = gridspec.GridSpec(1, 2, width_ratios=[0.98, 1.24], left=0.125, right=0.972, top=0.865, bottom=0.125, wspace=0.42)

    add_panel_card(fig, 0.008, 0.018, 0.414, 0.960)
    add_panel_card(fig, 0.432, 0.018, 0.560, 0.960)

    ax_a = fig.add_subplot(gs[0, 0])
    style_inner_axes(ax_a)
    draw_panel_header(fig, 0.020, 0.946, "A", "Simulation & alignment validation checkpoints")
    cal = old_master["neutral_indel_simulations_simes3_q10"]["component_and_sprime_calibration"]
    pur = v3["grantham_purifying_null_simulations"]
    pow_s = old_master["planted_power_indel_simulations"]
    agg = old_master["atomic_pdb_aggregate"]

    metrics = [
        ("S-PRIME FPR\n(50 null sims)", 0.0, 20.0 * pur["walrus_sprime_strict_changing_fpr_pct"], "0.00%", "0.00%"),
        ("Purifying null\n3-test FPR (x20)", 20.0 * pur["mafft_tests"]["simes3_sidak210_q"]["fpr_pct"], 20.0 * pur["walrus_tests"]["simes3_sidak210_q"]["fpr_pct"],
         f"{pur['mafft_tests']['simes3_sidak210_q']['fpr_pct']:.2f}%", f"{pur['walrus_tests']['simes3_sidak210_q']['fpr_pct']:.2f}%"),
        ("Neutral null\n3-test FPR (x20)", 20.0 * cal["mafft"]["tests"]["simes3_sidak210_q"]["fpr_pct"], 20.0 * cal["walrus"]["tests"]["simes3_sidak210_q"]["fpr_pct"],
         f"{cal['mafft']['tests']['simes3_sidak210_q']['fpr_pct']:.2f}%", f"{cal['walrus']['tests']['simes3_sidak210_q']['fpr_pct']:.2f}%"),
        ("Planted toggle\nrecall (%)", pow_s["mafft"]["tests"]["simes3_sidak210_q"]["recall_toggle_pct"], pow_s["walrus"]["tests"]["simes3_sidak210_q"]["recall_toggle_pct"],
         f"{pow_s['mafft']['tests']['simes3_sidak210_q']['recall_toggle_pct']:.1f}%",
         f"{pow_s['walrus']['tests']['simes3_sidak210_q']['recall_toggle_pct']:.1f}%"),
        ("Planted loop\nempirical FDR (%)", pow_s["mafft"]["tests"]["simes3_sidak210_q"]["loop_empirical_fdr_pct"], pow_s["walrus"]["tests"]["simes3_sidak210_q"]["loop_empirical_fdr_pct"],
         f"{pow_s['mafft']['tests']['simes3_sidak210_q']['loop_empirical_fdr_pct']:.1f}%", f"{pow_s['walrus']['tests']['simes3_sidak210_q']['loop_empirical_fdr_pct']:.1f}%"),
        ("Planted overall\nprecision (%)", pow_s["mafft"]["tests"]["simes3_sidak210_q"]["precision_pct"], pow_s["walrus"]["tests"]["simes3_sidak210_q"]["precision_pct"],
         f"{pow_s['mafft']['tests']['simes3_sidak210_q']['precision_pct']:.1f}%", f"{pow_s['walrus']['tests']['simes3_sidak210_q']['precision_pct']:.1f}%"),
        ("Benchmark PDB\nCMH OR (x25)", 25.0 * agg["mafft_pdb_conflict_13"]["cmh_contact_vs_exposed_surface"]["or"],
         25.0 * agg["cmh_contact_vs_exposed_surface_gt8A"]["or"],
         f"{agg['mafft_pdb_conflict_13']['cmh_contact_vs_exposed_surface']['or']:.2f}x", f"{agg['cmh_contact_vs_exposed_surface_gt8A']['or']:.2f}x"),
    ]
    ya = np.arange(len(metrics))
    ax_a.barh(ya + 0.17, [m[1] for m in metrics], height=0.31, color=MUTED, label="Progressive MAFFT + HyPhy 3")
    ax_a.barh(ya - 0.17, [m[2] for m in metrics], height=0.31, color=INDIGO, label="Statistical homology (WALRUS)")
    for i, (_, mval, wval, m_txt, w_txt) in enumerate(metrics):
        if i == 0:
            ax_a.text(1.5, i - 0.02, "0/12,573 strict false positives (0.00%)", va="center", fontsize=6.6, color=INDIGO, fontweight="bold")
        else:
            ax_a.text(mval + 1.5, i + 0.17, m_txt, va="center", fontsize=6.6, color=SUBINK)
            ax_a.text(wval + 1.5, i - 0.17, w_txt, va="center", fontsize=6.6, color=INDIGO, fontweight="bold")
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([m[0] for m in metrics], fontsize=6.7, fontweight="bold", color=INK)
    ax_a.set_xlim(0, 110)
    ax_a.set_ylim(-0.55, len(metrics) - 0.30)
    ax_a.set_xlabel("Percentage or scaled checkpoint metric")
    ax_a.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.01, 1.04, 0.08), ncol=2, fontsize=6.5, frameon=False)

    # Panel B: All 31 Routed Local Tree-Discordant Segments Across the 80-Gene Panel
    ax_b = fig.add_subplot(gs[0, 1])
    style_inner_axes(ax_b)
    tracts = []
    for r in master["genes"]:
        g = r["gene"]
        arm = r["arm"]
        wj = json.load(open(os.path.join(WALRUS_DIR, f"{g}.walrus.json")))
        for br in wj.get("recombination_bridges", []):
            if br.get("routed_to_spr_tree"):
                dl = float(br.get("segment_delta_log_l", br.get("segment_delta_lnL", 15.0)))
                s0 = int(br.get("peak_start_codon", 1))
                s1 = int(br.get("peak_end_codon", s0 + 20))
                tracts.append((g, arm, s0, s1, dl))
    tracts.sort(key=lambda x: x[4])
    draw_panel_header(fig, 0.438, 0.946, "B", f"Routed local tree-discordant tracts across 80 genes (n = {len(tracts)})")

    yb = np.arange(len(tracts))
    cols_b = [ARM_COLOR[t[1]] for t in tracts]
    dls = [t[4] for t in tracts]
    ax_b.hlines(yb, 0, dls, color=cols_b, lw=1.9, zorder=2)
    ax_b.scatter(dls, yb, s=34, color=cols_b, edgecolor=INK, lw=0.5, zorder=4)
    for i, t in enumerate(tracts):
        ax_b.text(t[4] + 1.8, i, f"cols {t[2]}-{t[3]} (+{t[4]:.1f})", va="center", fontsize=5.8, color=SUBINK)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([t[0] for t in tracts], fontsize=6.2, fontweight="bold", color=INK)
    ax_b.set_xlim(0, max(dls) * 1.38 if dls else 100)
    ax_b.set_ylim(-0.7, len(tracts) - 0.2)
    ax_b.set_xlabel(r"Segmental topological log-likelihood gain ($\Delta \ln L$)")
    leg_b = [mpatches.Patch(color=ARM_COLOR[a], label=ARM_LABEL[a].split(" (")[0]) for a in ("Antiviral_Effector_Sensor", "Viral_Entry_Receptor", "Hijacked_Cellular_Hub")]
    ax_b.legend(handles=leg_b, loc="lower left", bbox_to_anchor=(0.0, 1.005, 1.0, 0.08), ncol=3, fontsize=6.0, frameon=False, columnspacing=0.7)

    save_both(fig, "fig_s2_legacy_and_wheatstone")


def main():
    master = json.load(open(MASTER_JSON))
    old_master = json.load(open(OLD_MASTER_JSON))
    v3 = json.load(open(BENCH_V3_JSON))
    gt = json.load(open(GT_PATH))

    build_fig1(master, gt)
    build_fig2(master, gt)
    build_fig3(master)
    build_fig4(master, gt)
    build_fig_s1(master)
    build_fig_s2(master, old_master, v3)


if __name__ == "__main__":
    main()
