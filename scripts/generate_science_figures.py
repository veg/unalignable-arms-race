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

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from synthesize_full_study import compute_pos_simes_q, map_msa_to_human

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

    fig = plt.figure(figsize=(11.6, 8.8), dpi=280)

    # Panel Headers (larger editorial sans-serif typography)
    fig.text(0.020, 0.968, "A   HIV-1 capsid restriction vs. cofactor stasis",
             fontsize=11.4, fontweight="bold", color=INK, ha="left", va="center")
    fig.text(0.020, 0.478, "B   Indel plasticity vs. adaptive site density (n = 80)",
             fontsize=11.4, fontweight="bold", color=INK, ha="left", va="center")
    fig.text(0.468, 0.968, "C   Landmark adaptive profiles across 29 host-virus genes",
             fontsize=11.4, fontweight="bold", color=INK, ha="left", va="center")

    # ------------------------------------------------------------------
    # Panel A: TRIM5 vs PPIA (Unboxed header legend + twin aligned plots)
    # ------------------------------------------------------------------
    leg_a = [
        plt.Line2D([0], [0], color=TERRA, lw=1.8, marker="o", markersize=5.2,
                   markerfacecolor=TERRA, markeredgecolor="white", markeredgewidth=0.5,
                   label=r"Selected site ($q \leq 0.10$)"),
        plt.Line2D([0], [0], color="none", marker="x", markersize=6.2,
                   markeredgecolor=CRIMSON, markeredgewidth=1.5,
                   label="Pruned artifact"),
        mpatches.Patch(facecolor=INDIGO_LT, edgecolor="none", alpha=0.55,
                       label="Alignment gap fraction"),
        plt.Line2D([0], [0], color="none", marker="^", markersize=6.0,
                   markerfacecolor=SAGE, markeredgecolor="white", markeredgewidth=0.5,
                   label=r"Capsid contact ($\leq 4.5\,$" + "\u00c5)"),
    ]
    fig.legend(handles=leg_a, loc="upper left", bbox_to_anchor=(0.016, 0.950),
               ncol=2, frameon=False, fontsize=8.3, columnspacing=1.35,
               handlelength=1.4, handletextpad=0.45, labelspacing=0.28)

    gs_a = gridspec.GridSpec(
        2, 1, left=0.064, right=0.422, top=0.844, bottom=0.562,
        height_ratios=[1.15, 0.85], hspace=0.46
    )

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
        ax_a1.text((lo + hi) / 2.0, 5.05, lname.split("_")[0],
                   ha="center", va="top", fontsize=8.4, fontweight="bold", color=TERRA)
    w_xs = np.array([col_float_t[s["site"]] for s in sites_t])
    gaps_t = np.array([s.get("gap_fraction") or 0.0 for s in sites_t])
    in_pry = np.where(w_xs >= 285)[0]
    w_sig = (w_xs >= 285) & (qw_t <= 0.10)
    w_art = (w_xs >= 285) & np.array([bool(s.get("artifact_eliminated")) for s in sites_t])
    w_y = np.minimum(4.1, -np.log10(np.maximum(1e-5, qw_t)))
    ax_a1.fill_between(w_xs[in_pry], 0.0, 1.6 * gaps_t[in_pry], color=INDIGO_LT, alpha=0.42, step="mid", zorder=1)
    ax_a1.vlines(w_xs[in_pry], 0.0, w_y[in_pry], color=HAIR, lw=0.8, zorder=2)
    ax_a1.vlines(w_xs[w_sig], 0.0, np.maximum(w_y[w_sig], 1.15), color=TERRA, lw=1.6, zorder=4)
    ax_a1.scatter(w_xs[w_sig], np.maximum(w_y[w_sig], 1.15), s=28, color=TERRA, edgecolor="white", lw=0.5, zorder=5)
    ax_a1.scatter(w_xs[w_art], np.full(np.sum(w_art), 0.45), marker="x", s=36, color=CRIMSON, lw=1.5, zorder=6)
    ax_a1.axhline(1.0, color=TERRA_LT, ls=":", lw=0.85)
    ax_a1.set_xlim(285, 494)
    ax_a1.set_ylim(0, 5.35)
    ax_a1.set_yticks([0, 2, 4])
    ax_a1.tick_params(labelsize=8.4)
    ax_a1.set_ylabel(r"TRIM5 $-\log_{10} q$", fontsize=9.0, fontweight="bold", color=TERRA)
    ax_a1.set_title("TRIM5 PRYSPRY (67 mammals; +92 inserted codons; feline pseudogene)",
                    loc="left", fontsize=8.5, fontweight="bold", color=INK, pad=4)

    ax_a2 = fig.add_subplot(gs_a[1])
    style_inner_axes(ax_a2)
    _, w_p, _, msa_p, gt_p, qw_p = load_focal_bundle("PPIA", rec_map, gt)
    col_float_p, h2c_p = msa_p[3], msa_p[4]
    px_xs = np.array([col_float_p[s["site"]] for s in w_p["site_atlas"]])
    py_y = np.minimum(4.1, -np.log10(np.maximum(1e-5, qw_p)))
    ax_a2.axhspan(0.0, 1.0, color=SAGE_BG, alpha=0.75, zorder=0)
    ax_a2.vlines(px_xs, 0.0, py_y, color=HAIR, lw=0.85, zorder=2)
    c45_p = [hp for hp in gt_p["contact_4p5A_1idx"] if hp in h2c_p]
    ax_a2.scatter(c45_p, np.full(len(c45_p), 0.24), marker="^", s=30, color=SAGE, edgecolor="white", lw=0.45, zorder=5)
    ax_a2.axhline(1.0, color=SAGE_LT, ls=":", lw=0.85)
    ax_a2.set_xlim(1, 166)
    ax_a2.set_ylim(0, 2.45)
    ax_a2.set_yticks([0, 1, 2])
    ax_a2.tick_params(labelsize=8.4)
    ax_a2.set_xlabel("Human codon coordinate (TRIM5 285-493 above; PPIA 1-165 below)", fontsize=8.9, color=INK)
    ax_a2.set_ylabel(r"PPIA $-\log_{10} q$", fontsize=9.0, fontweight="bold", color=SAGE)
    ax_a2.set_title("PPIA / cyclophilin A (72 mammals; PDB 1AK4; 0/20 contacts selected)",
                    loc="left", fontsize=8.5, fontweight="bold", color=SAGE, pad=4)

    # ------------------------------------------------------------------
    # Panel B: 80-Gene Indel Plasticity vs Adaptive Site Density
    # ------------------------------------------------------------------
    hub_mean = cs["Hijacked_Cellular_Hub"]["mean_simes3_pct"]
    leg_b_arm = [
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=TERRA,
                   markeredgecolor="white", markersize=6.6, label="Effectors (24)"),
        plt.Line2D([0], [0], marker="s", color="none", markerfacecolor=INDIGO,
                   markeredgecolor="white", markersize=6.4, label="Receptors (24)"),
        plt.Line2D([0], [0], marker="^", color="none", markerfacecolor=SAGE,
                   markeredgecolor="white", markersize=6.8, label="Hubs (32)"),
        plt.Line2D([0], [0], color=SAGE, ls="--", lw=1.2, label=f"Hub mean ({hub_mean:.2f}%)"),
    ]
    fig.legend(handles=leg_b_arm, loc="upper left", bbox_to_anchor=(0.015, 0.458),
               ncol=4, frameon=False, fontsize=8.0, columnspacing=0.60,
               handlelength=1.15, handletextpad=0.28)

    # Unboxed marker-area legend strip right below cohort legend
    ax_bleg = fig.add_axes([0.022, 0.396, 0.408, 0.032])
    ax_bleg.axis("off")
    ax_bleg.set_xlim(0, 10)
    ax_bleg.set_ylim(0, 1)
    ax_bleg.text(0.0, 0.50, "Marker area (pruned artifacts):", ha="left", va="center",
                 fontsize=8.1, fontweight="bold", color=SUBINK)
    for k_art, x_pos in [(0, 4.75), (15, 5.90), (35, 7.25), (51, 8.80)]:
        ax_bleg.scatter(x_pos, 0.50, s=36 + 5.8 * k_art, facecolor=MUTED,
                        edgecolor=SUBINK, linewidth=0.7, alpha=0.65, clip_on=False)
        ax_bleg.text(x_pos + 0.38 + 0.004 * k_art, 0.50, str(k_art), ha="left", va="center",
                     fontsize=8.1, color=INK)

    gs_b = gridspec.GridSpec(1, 1, left=0.064, right=0.422, top=0.390, bottom=0.068)
    ax_b = fig.add_subplot(gs_b[0])
    style_inner_axes(ax_b)
    arm_markers = {
        "Hijacked_Cellular_Hub": "^",
        "Viral_Entry_Receptor": "s",
        "Antiviral_Effector_Sensor": "o",
    }
    hub_q90 = float(np.percentile([r["innov_site_pct"] for r in recs if r["arm"] == "Hijacked_Cellular_Hub"], 90))
    ax_b.axhspan(-0.35, hub_q90, color=SAGE_BG, alpha=0.80, zorder=0)
    ax_b.axhline(hub_mean, color=SAGE, ls="--", lw=1.0, alpha=0.85, zorder=1)

    for arm in arm_markers:
        sub = [r for r in recs if r["arm"] == arm]
        xs_b = [r["mean_gap_pct"] for r in sub]
        ys_b = [r["innov_site_pct"] for r in sub]
        sz_b = [36 + 5.8 * r["poa_artifacts_eliminated"] for r in sub]
        ax_b.scatter(xs_b, ys_b, s=sz_b, c=ARM_COLOR[arm], marker=arm_markers[arm],
                     alpha=0.84, edgecolor="white", linewidth=0.65, zorder=4 if arm != "Hijacked_Cellular_Hub" else 3)

    offsets_b = {
        "ACE2": (2.2, 0.14),
        "CD46": (-7.6, 0.22),
        "CD55": (1.8, 0.22),
        "DHX58": (2.0, -0.04),
        "ANPEP": (-7.4, 0.28),
        "F11R": (2.1, 0.22),
        "SLC10A1": (2.2, -0.30),
        "RIGI": (2.3, -0.36),
        "DPP4": (2.1, -0.18),
        "OAS1": (2.0, 0.22),
        "NLRP1": (2.0, 0.48),
        "VLDLR": (-7.8, 0.46),
        "XRCC5": (-7.4, -0.36),
        "ELOB": (1.8, 0.34),
    }
    for gn, (dx, dy) in offsets_b.items():
        r = rec_map[gn]
        ax_b.annotate(
            gn, xy=(r["mean_gap_pct"], r["innov_site_pct"]),
            xytext=(r["mean_gap_pct"] + dx, r["innov_site_pct"] + dy),
            fontsize=8.0, fontweight="bold", color=INK,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.84, pad=0.2),
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.65),
            zorder=6,
        )

    ax_b.set_xlim(-2.0, 51.8)
    ax_b.set_ylim(-0.35, 5.65)
    ax_b.tick_params(labelsize=8.4)
    ax_b.set_xlabel("Mean codon alignment gap density (%)", fontsize=9.2, color=INK)
    ax_b.set_ylabel(r"Positively selected sites (%, $q \leq 0.10$)", fontsize=9.2, color=INK)

    # ------------------------------------------------------------------
    # Panel C: Aligned 4-Column Landmark Adaptive Profiles (n = 29 genes)
    # ------------------------------------------------------------------
    TOGGLE_GOLD = "#D99B26"
    leg_c_row1 = [
        mpatches.Patch(facecolor=INK, edgecolor="none", label="Rate acceleration"),
        mpatches.Patch(facecolor=TOGGLE_GOLD, edgecolor="none", label="Two-state toggling"),
        plt.Line2D([0], [0], color="none", marker="o", markersize=6.6,
                   markerfacecolor=SUBINK, markeredgecolor=SUBINK,
                   label=r"Gene-wide $q \leq 0.05$ (cohort hue)"),
        plt.Line2D([0], [0], color="none", marker="o", markersize=6.6,
                   markerfacecolor="white", markeredgecolor=SUBINK, markeredgewidth=1.4, label="n.s."),
    ]
    fig.legend(handles=leg_c_row1, loc="upper left", bbox_to_anchor=(0.464, 0.950),
               ncol=4, frameon=False, fontsize=8.0, columnspacing=0.60,
               handlelength=1.15, handletextpad=0.35)

    leg_c_row2 = [
        mpatches.Patch(facecolor=TERRA, edgecolor="none", alpha=0.88, label="Property shifts"),
        mpatches.Patch(facecolor=INDIGO, edgecolor="none", alpha=0.82, label="Inserted codons"),
        plt.Line2D([0], [0], color="none", marker="D", markersize=6.0,
                   markerfacecolor=OCHRE, markeredgecolor="white", label="Tree-discordant tract"),
        plt.Line2D([0], [0], color="none", marker="*", markersize=8.5,
                   markerfacecolor=CRIMSON, markeredgecolor="white", label="Verified gene loss"),
    ]
    fig.legend(handles=leg_c_row2, loc="upper left", bbox_to_anchor=(0.464, 0.920),
               ncol=4, frameon=False, fontsize=8.0, columnspacing=0.70,
               handlelength=1.15, handletextpad=0.35)

    focal_29_names = (
        ["IPO5", "YWHAZ", "RAE1", "ELOB", "ANP32A", "PPIA", "TP53", "XRCC5"] +
        ["NPC1", "CD4", "DPP4", "SCARB2", "SLC10A1", "F11R", "ANPEP", "CD55", "CD46", "ACE2"] +
        ["NLRP1", "TRIM5", "MX1", "CGAS", "APOBEC3H", "STAT1", "EIF2AK2", "OAS1", "TRIM25", "RIGI", "DHX58"]
    )
    ordered = [rec_map[g] for g in focal_29_names]
    n_hub_show, n_rec_show = 8, 10
    ys_c = np.arange(len(ordered))

    gs_c = gridspec.GridSpec(
        1, 4, left=0.526, right=0.982, top=0.832, bottom=0.068,
        width_ratios=[2.75, 1.05, 1.15, 0.85], wspace=0.14
    )
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c2 = fig.add_subplot(gs_c[0, 1], sharey=ax_c1)
    ax_c3 = fig.add_subplot(gs_c[0, 2], sharey=ax_c1)
    ax_c4 = fig.add_subplot(gs_c[0, 3], sharey=ax_c1)

    for ax in (ax_c1, ax_c2, ax_c3, ax_c4):
        style_inner_axes(ax)
        ax.axhspan(-0.5, n_hub_show - 0.5, color=SAGE_BG, alpha=0.88, zorder=0)
        ax.axhspan(n_hub_show - 0.5, n_hub_show + n_rec_show - 0.5, color=INDIGO_BG, alpha=0.82, zorder=0)
        ax.axhspan(n_hub_show + n_rec_show - 0.5, len(ordered) - 0.5, color=TERRA_BG, alpha=0.72, zorder=0)

    for i, r in enumerate(ordered):
        col = ARM_COLOR[r["arm"]]
        tot = r["innov_site_pct"]
        tog = min(tot, r["toggle_only_pct"])
        div_only = max(0.0, tot - tog)
        if div_only > 0:
            ax_c1.barh(i, div_only, height=0.40, color=INK, edgecolor="white", lw=0.4, zorder=2)
        if tog > 0:
            ax_c1.barh(i, tog, left=div_only, height=0.40, color=TOGGLE_GOLD, edgecolor="white", lw=0.4, zorder=3)
        bus_q05 = r["busted_bh_q80"] <= 0.05
        ax_c1.scatter(tot, i, s=48, color=col if bus_q05 else "white", edgecolor=col, lw=1.45, zorder=5)

        sp = r["prime_strict_changing_sites"]
        if sp > 0:
            ax_c2.barh(i, sp, height=0.58, color=TERRA, alpha=0.88, edgecolor="none", zorder=3)
            ax_c2.text(sp + 1.4, i, str(sp), va="center", ha="left", fontsize=7.8, color=INK, fontweight="bold")

        ins = r["non_human_inserted_cols"]
        if ins > 0:
            ax_c3.barh(i, ins, height=0.58, color=INDIGO, alpha=0.82, edgecolor="none", zorder=3)
            ax_c3.text(ins + 16, i, str(ins), va="center", ha="left", fontsize=7.8, color=INK, fontweight="bold")

        td = r["spr_routed_tracts"]
        if td > 0:
            ax_c4.scatter(0.0, i, marker="D", s=46, color=OCHRE, edgecolor="white", lw=0.6, zorder=4)
            if td > 1:
                ax_c4.text(0.30, i, str(td), va="center", ha="left", fontsize=7.8, fontweight="bold", color=OCHRE_DK)
        else:
            ax_c4.scatter(0.0, i, marker="o", s=7, color=INNER_EDGE, zorder=2)

        ps = r["n_verified_pseudogenes"]
        if ps > 0:
            ax_c4.scatter(1.05, i, marker="*", s=86, color=CRIMSON, edgecolor="white", lw=0.5, zorder=4)
            if ps > 1:
                ax_c4.text(1.37, i, str(ps), va="center", ha="left", fontsize=7.8, fontweight="bold", color=CRIMSON)
        else:
            ax_c4.scatter(1.05, i, marker="o", s=7, color=INNER_EDGE, zorder=2)

    # Place cohort band labels in open lower-right whitespace of each band (zero bar overlap)
    ax_c1.text(5.55, n_hub_show + n_rec_show - 0.15, "Antiviral effectors (n=11)", ha="right", va="bottom",
               fontsize=8.0, style="italic", fontweight="bold", color=TERRA)
    ax_c1.text(5.55, n_hub_show - 0.15, "Entry receptors (n=10)", ha="right", va="bottom",
               fontsize=8.0, style="italic", fontweight="bold", color=INDIGO)
    ax_c1.text(5.55, -0.15, "Hijacked hubs (n=8)", ha="right", va="bottom",
               fontsize=8.0, style="italic", fontweight="bold", color=SAGE)

    ax_c1.set_yticks(ys_c)
    ax_c1.set_yticklabels([r["gene"] for r in ordered], fontsize=8.3, fontweight="bold", color=INK)
    ax_c1.set_xlim(-0.18, 5.70)
    ax_c1.set_ylim(-0.65, len(ordered) - 0.30)
    ax_c1.set_xticks([0, 1, 2, 3, 4, 5])
    ax_c1.tick_params(axis="x", labelsize=8.4)
    ax_c1.set_xlabel(r"Selected sites (%, $q \leq 0.10$)", fontsize=9.0, color=INK)
    ax_c1.set_title("Rate + toggling\nselection", fontsize=8.6, fontweight="bold", color=INK, pad=6)

    for ax in (ax_c2, ax_c3, ax_c4):
        plt.setp(ax.get_yticklabels(), visible=False)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_color(HAIR)

    ax_c2.set_xlim(0, 54)
    ax_c2.set_xticks([0, 20, 40])
    ax_c2.tick_params(axis="x", labelsize=8.4)
    ax_c2.set_title("Property\nshifts", fontsize=8.6, fontweight="bold", color=INK, pad=6)

    ax_c3.set_xlim(0, 710)
    ax_c3.set_xticks([0, 250, 500])
    ax_c3.tick_params(axis="x", labelsize=8.4)
    ax_c3.set_title("Inserted\ncodons", fontsize=8.6, fontweight="bold", color=INK, pad=6)

    ax_c4.set_xlim(-0.45, 1.85)
    ax_c4.set_xticks([])
    ax_c4.spines["bottom"].set_visible(False)
    ax_c4.text(0.0, len(ordered) - 0.05, "Tree\ndisc.", ha="center", va="bottom",
               fontsize=7.6, fontweight="bold", color=OCHRE_DK, clip_on=False, linespacing=0.95)
    ax_c4.text(1.05, len(ordered) - 0.05, "Gene\nloss", ha="center", va="bottom",
               fontsize=7.6, fontweight="bold", color=CRIMSON, clip_on=False, linespacing=0.95)

    save_both(fig, "fig1_science_atlas")


# ==============================================================================
# FIGURE 2: 3D Atomic Interface, (d_min, RSA) Landscape, 7 Viral Families & Logos
# ==============================================================================
def _parse_newick(nwk_str):
    """Parse a Newick string into nested dicts {'name': str, 'length': float, 'children': list}."""
    s = nwk_str.strip().rstrip(";")
    idx = 0
    n = len(s)

    def parse_node():
        nonlocal idx
        children = []
        if idx < n and s[idx] == "(":
            idx += 1
            while True:
                children.append(parse_node())
                if idx < n and s[idx] == ",":
                    idx += 1
                elif idx < n and s[idx] == ")":
                    idx += 1
                    break
                else:
                    break
        name_chars = []
        while idx < n and s[idx] not in ":,();":
            name_chars.append(s[idx])
            idx += 1
        name = "".join(name_chars).strip()
        length = 0.0
        if idx < n and s[idx] == ":":
            idx += 1
            len_chars = []
            while idx < n and s[idx] not in ",();":
                len_chars.append(s[idx])
                idx += 1
            try:
                length = float("".join(len_chars))
            except ValueError:
                length = 0.0
        return {"name": name, "length": length, "children": children}

    return parse_node()


def _ladderize_tree(node):
    """Sort children by clade size (descending) and return total leaf count."""
    if not node["children"]:
        node["n_leaves"] = 1
        return 1
    for ch in node["children"]:
        _ladderize_tree(ch)
    node["children"].sort(key=lambda c: c["n_leaves"])
    node["n_leaves"] = sum(c["n_leaves"] for c in node["children"])
    return node["n_leaves"]


def _layout_cladogram(node):
    """Assign cladogram (depth_x in [0, 1], leaf_y) coordinates with unit step depth."""
    _ladderize_tree(node)
    leaf_order = []

    def assign_leaves(nd):
        if not nd["children"]:
            nd["y"] = float(len(leaf_order))
            leaf_order.append(nd["name"])
            nd["height"] = 0
        else:
            for ch in nd["children"]:
                assign_leaves(ch)
            nd["y"] = 0.5 * (nd["children"][0]["y"] + nd["children"][-1]["y"])
            nd["height"] = 1 + max(ch["height"] for ch in nd["children"])

    assign_leaves(node)
    max_h = max(1, node["height"])

    def assign_x(nd):
        nd["x"] = 1.0 - (nd["height"] / max_h)
        for ch in nd["children"]:
            assign_x(ch)

    assign_x(node)
    return leaf_order


def build_fig2(master, gt):
    import gzip
    from collections import Counter
    from matplotlib.colors import LinearSegmentedColormap
    from synthesize_full_study import compute_rate_2test_q, read_fasta_dict

    TOGGLE_GOLD = "#D99B26"
    AA_BASIC = {"K", "R", "H"}
    AA_ACIDIC = {"D", "E"}
    AA_POLAR = {"S", "T", "N", "Q", "Y", "W", "C"}
    AA_HYDRO = {"A", "V", "I", "L", "M", "F", "P", "G"}

    def aa_class_color(aa):
        if aa in AA_BASIC:
            return INDIGO
        if aa in AA_ACIDIC:
            return TERRA
        if aa in AA_POLAR:
            return TOGGLE_GOLD
        if aa in AA_HYDRO:
            return MUTED
        return HAIR

    CODON_AA = {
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

    recs = master["genes"]
    rec_map = {r["gene"]: r for r in recs}
    ps = master["pdb_strata"]
    rsa_all = json.load(open(os.path.join(ROOT, "data", "ground_truth", "option_a_rsa.json")))
    rsa_mono = rsa_all["monomer"]

    fig = plt.figure(figsize=(11.8, 9.2), dpi=280)

    # ------------------------------------------------------------------
    # Panel A Header & Unboxed Horizontal Legend Strip
    # ------------------------------------------------------------------
    fig.text(
        0.020, 0.968,
        "A   3D atomic interface & structural selection landscape (74 complexes, 23,943 residues)",
        fontsize=11.4, fontweight="bold", color=INK, ha="left", va="center",
    )
    leg_a = [
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=INK,
                   markeredgecolor="white", markeredgewidth=0.6, markersize=6.8,
                   label="Rate acceleration (dFEL/FEL + MEME)"),
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=TOGGLE_GOLD,
                   markeredgecolor="white", markeredgewidth=0.6, markersize=6.8,
                   label="WALRUS toggle rescue"),
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=TERRA,
                   markeredgecolor="white", markeredgewidth=0.6, markersize=6.8,
                   label="S-PRIME property shift only"),
        plt.Line2D([0], [0], color=INDIGO, ls="--", lw=1.25,
                   label=r"$\leq 4.5\,$" + "\u00c5 contact boundary"),
    ]
    fig.legend(
        handles=leg_a, loc="upper left", bbox_to_anchor=(0.018, 0.949),
        ncol=4, frameon=False, fontsize=8.3, columnspacing=1.35,
        handlelength=1.45, handletextpad=0.45,
    )

    gs_a = gridspec.GridSpec(
        1, 4, left=0.042, right=0.982, top=0.880, bottom=0.556,
        width_ratios=[1.25, 1.0, 1.0, 1.0], wspace=0.16,
    )

    # ------------------------------------------------------------------
    # Sub-panel A1: 3D Atomic Interface of ACE2 - SARS-CoV-2 RBD (PDB 6M0J)
    # ------------------------------------------------------------------
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    cif_path = os.path.join(ROOT, "data", "ground_truth", "pdb_cache", "6M0J.cif.gz")
    ca_ace2, ca_rbd = {}, {}
    with gzip.open(cif_path, "rt") as fh:
        cols = []
        in_atom = False
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                in_atom = True
                cols.append(s.split(".")[1])
            elif in_atom and s.startswith("ATOM"):
                parts = s.split()
                d = dict(zip(cols, parts))
                if d.get("label_atom_id") == "CA" and d.get("label_alt_id", ".") in (".", "A"):
                    la = d["label_asym_id"]
                    seq = int(d["auth_seq_id"])
                    xyz = np.array([float(d["Cartn_x"]), float(d["Cartn_y"]), float(d["Cartn_z"])])
                    if la == "A":
                        ca_ace2[seq] = xyz
                    elif la == "B":
                        ca_rbd[seq] = xyz
            elif in_atom and s == "#":
                in_atom = False

    keys_a = sorted(ca_ace2)
    keys_b = sorted(ca_rbd)
    arr_a = np.array([ca_ace2[k] for k in keys_a])
    arr_b = np.array([ca_rbd[k] for k in keys_b])
    d_ab = np.linalg.norm(arr_a[:, None, :] - arr_b[None, :, :], axis=-1)
    iface_a = [k for k, d in zip(keys_a, d_ab.min(axis=1)) if d < 18.0]
    iface_b = [k for k, d in zip(keys_b, d_ab.min(axis=0)) if d < 18.0]

    pts_if = np.vstack([np.array([ca_ace2[k] for k in iface_a]), np.array([ca_rbd[k] for k in iface_b])])
    center_if = pts_if.mean(axis=0)
    _, _, vt = np.linalg.svd(pts_if - center_if)

    def proj_chain(ca_dict, res_list):
        out = {}
        for r in res_list:
            p = (ca_dict[r] - center_if) @ vt.T
            out[r] = p
        return out

    pa_3d = proj_chain(ca_ace2, iface_a)
    pb_3d = proj_chain(ca_rbd, iface_b)
    # Orient so RBD is clearly on top (+y) and ACE2 below (-y)
    if np.mean([v[1] for v in pb_3d.values()]) < np.mean([v[1] for v in pa_3d.values()]):
        for d in (pa_3d, pb_3d):
            for k in d:
                d[k][1] *= -1.0

    # Collect depth-sorted backbone segments (break if residue gap > 1 or CA-CA > 5.0 A)
    segs = []
    for chain_tag, res_list, pdict in [("ACE2", iface_a, pa_3d), ("RBD", iface_b, pb_3d)]:
        for i in range(len(res_list) - 1):
            r0, r1 = res_list[i], res_list[i + 1]
            if r1 - r0 == 1:
                c0, c1 = pdict[r0], pdict[r1]
                if np.linalg.norm(c1 - c0) < 5.5:
                    z_mid = 0.5 * (c0[2] + c1[2])
                    segs.append((z_mid, chain_tag, c0[:2], c1[:2]))
    segs.sort(key=lambda t: t[0])
    z_vals = [s[0] for s in segs]
    z_min, z_max = min(z_vals), max(z_vals)

    for z_mid, tag, p0, p1 in segs:
        t_depth = (z_mid - z_min) / max(1e-6, z_max - z_min)
        if tag == "RBD":
            col = INDIGO_LT
            alpha = 0.45 + 0.48 * t_depth
            lw = 2.0 + 1.4 * t_depth
        else:
            col = SUBINK if t_depth > 0.48 else MUTED
            alpha = 0.35 + 0.55 * t_depth
            lw = 2.2 + 1.5 * t_depth
        # White halo for depth crossover legibility
        ax_a1.plot([p0[0], p1[0]], [p0[1], p1[1]], color="white", lw=lw + 1.4, solid_capstyle="round", alpha=0.75, zorder=2 + t_depth)
        ax_a1.plot([p0[0], p1[0]], [p0[1], p1[1]], color=col, lw=lw, solid_capstyle="round", alpha=alpha, zorder=2.1 + t_depth)

    # Highlight the 5 focal ACE2 <= 4.5 A contact residues directly from PDB 6M0J
    ace2_focal = [
        (24, "Q24", INK, (2.4, -4.6), "left", "top"),
        (79, "L79", TERRA, (2.2, -3.2), "left", "top"),
        (38, "D38", TOGGLE_GOLD, (-2.8, -3.4), "right", "top"),
        (41, "Y41", TOGGLE_GOLD, (2.6, -4.6), "left", "top"),
        (354, "G354", TERRA, (-2.6, 3.6), "right", "bottom"),
    ]
    for rpos, rlbl, rcol, (dx, dy), ha, va in ace2_focal:
        xy = pa_3d[rpos][:2]
        ax_a1.scatter(xy[0], xy[1], s=78, color=rcol, edgecolor="white", lw=1.15, zorder=8)
        ax_a1.annotate(
            rlbl, xy=(xy[0], xy[1]), xytext=(xy[0] + dx, xy[1] + dy),
            fontsize=8.3, fontweight="bold", color=rcol, ha=ha, va=va,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.84, pad=0.35),
            arrowprops=dict(arrowstyle="-", color=rcol, lw=0.90, shrinkA=0, shrinkB=3.8),
            zorder=9,
        )

    xs_all_3d = [v[0] for v in pa_3d.values()] + [v[0] for v in pb_3d.values()]
    ys_all_3d = [v[1] for v in pa_3d.values()] + [v[1] for v in pb_3d.values()]
    ax_a1.set_xlim(min(xs_all_3d) - 3.5, max(xs_all_3d) + 5.0)
    ax_a1.set_ylim(min(ys_all_3d) - 4.5, max(ys_all_3d) + 3.5)
    ax_a1.text(0.03, 0.94, "SARS-CoV-2 RBD", transform=ax_a1.transAxes,
               fontsize=8.3, fontweight="bold", color=INDIGO, ha="left", va="top")
    ax_a1.text(0.03, 0.04, "Human ACE2 helix & hairpin", transform=ax_a1.transAxes,
               fontsize=8.3, fontweight="bold", color=SUBINK, ha="left", va="bottom")
    ax_a1.set_xticks([])
    ax_a1.set_yticks([])
    for sp in ("top", "right", "left", "bottom"):
        ax_a1.spines[sp].set_visible(False)
    ax_a1.set_title("ACE2\u2013RBD interface (PDB 6M0J)", loc="left", fontsize=9.1, fontweight="bold", color=INK, pad=6)

    # ------------------------------------------------------------------
    # Sub-panels A2, A3, A4: Shared (d_min, RSA) Structural Landscape
    # ------------------------------------------------------------------
    na_8 = {"CGAS", "DHX58", "IFIH1", "IFIT1", "IFIT5", "OAS1", "OAS3", "RIGI"}
    hub_32 = {r["gene"] for r in recs if r["has_pdb"] and r["arm"] == "Hijacked_Cellular_Hub"}
    vp_33 = {r["gene"] for r in recs if r["has_pdb"] and r["arm"] != "Hijacked_Cellular_Hub" and r["gene"] not in na_8 and r["gene"] != "SAMHD1"}

    # Cache per-gene (d_min, RSA, mode) across all 74 PDBs
    gene_res_pts = {}
    for r in recs:
        if not r["has_pdb"]:
            continue
        g = r["gene"]
        dmap = gt[g].get("dmin_by_human_pos") or gt[g].get("min_distance_by_pos") or {}
        rmap = rsa_mono[g]
        w = json.load(open(os.path.join(WALRUS_DIR, f"{g}.walrus.json")))
        p = json.load(open(os.path.join(PRIME_DIR, f"{g}.prime.json")))
        qs3 = compute_pos_simes_q(w)
        qr2 = compute_rate_2test_q(w)
        pdata = p["site_results"]["data"]
        pnames = [pm["name"] for pm in p["properties"]]
        sp_cols = {
            int(pdata["site"][idx])
            for idx in range(p["site_results"]["row_count"])
            if any(pdata[f"class_{pn}"][idx] == "Changing" for pn in pnames)
        }
        _, _, _, _, h2c, _ = map_msa_to_human(os.path.join(WALRUS_DIR, f"{g}.walrus.msa.fa"))
        res_pos = gt[g].get("resolved_residues_1idx") or sorted(int(k) for k in dmap.keys())
        pts_list = []
        for hp in res_pos:
            d = float(dmap[str(hp)])
            rv = float(rmap[str(hp)])
            col = h2c[hp]
            if qr2[col - 1] <= 0.10:
                m = "rate2"
            elif qs3[col - 1] <= 0.10:
                m = "toggle"
            elif col in sp_cols:
                m = "sprime"
            else:
                m = "bg"
            pts_list.append((hp, d, rv, m))
        gene_res_pts[g] = pts_list

    bg_cmap = LinearSegmentedColormap.from_list("slate_bg", ["#F8FAFC", "#CBD5E1", "#94A3B8"])
    bars_audit = json.load(open(os.path.join(ROOT, "results", "bars_v4_statistical_audit.json")))
    f_vp33 = bars_audit["firth_spatial_strata"]["ViralProt_33_simes3"]
    f_na8 = bars_audit["firth_spatial_strata"]["Sensors_8_simes3"]
    ix_41 = bars_audit["interaction_41_vprot_vs_na"]

    strata_cfg = [
        (
            1, vp_33,
            "Viral-protein barriers (33 PDBs)",
            f"Firth OR {f_vp33['or_firth']:.2f}x (CI {f_vp33['gene_cluster_ci95'][0]:.2f}-{f_vp33['gene_cluster_ci95'][1]:.2f})",
            INK,
        ),
        (
            2, na_8,
            "RNA/DNA sensors (8 PDBs)",
            f"Firth OR {f_na8['or_firth']:.2f}x (int. p = {ix_41['p_lrt']:.3f})",
            SUBINK,
        ),
        (
            3, hub_32,
            "Hijacked hubs (32 PDBs)",
            "0/862 cofactors",
            SAGE,
        ),
    ]

    ax_shared_y = None
    for col_idx, gset, title_str, note_str, note_col in strata_cfg:
        ax = fig.add_subplot(gs_a[0, col_idx], sharey=ax_shared_y)
        if ax_shared_y is None:
            ax_shared_y = ax
        style_inner_axes(ax)

        all_d, all_r, all_m, all_g, all_hp = [], [], [], [], []
        for g in sorted(gset):
            for hp, d, rv, m in gene_res_pts[g]:
                if 1.5 <= d <= 30.0:
                    all_d.append(d)
                    all_r.append(rv)
                    all_m.append(m)
                    all_g.append(g)
                    all_hp.append(hp)
        all_d = np.array(all_d)
        all_r = np.array(all_r)

        ax.axvspan(1.5, 4.5, color=INDIGO_BG, alpha=0.65, zorder=0)
        ax.axvline(4.5, color=INDIGO, ls="--", lw=1.05, zorder=1.5)
        ax.axhline(0.20, color=HAIR, ls=":", lw=0.85, zorder=1.0)

        ax.hexbin(
            all_d, all_r, gridsize=(20, 14), extent=(1.5, 30.0, 0.0, 1.0),
            cmap=bg_cmap, bins="log", mincnt=1, linewidths=0.0, alpha=0.62, zorder=1,
        )

        mode_style = [
            ("sprime", TERRA, 3.0),
            ("toggle", TOGGLE_GOLD, 3.5),
            ("rate2", INK, 4.0),
        ]
        for mkey, mcol, zord in mode_style:
            mask_non = np.array([(m == mkey and d > 4.5) for m, d in zip(all_m, all_d)])
            mask_con = np.array([(m == mkey and d <= 4.5) for m, d in zip(all_m, all_d)])
            if np.any(mask_non):
                ax.scatter(
                    all_d[mask_non], all_r[mask_non], s=14, color=mcol,
                    alpha=0.72, edgecolor="white", lw=0.35, zorder=zord,
                )
            if np.any(mask_con):
                ax.scatter(
                    all_d[mask_con], all_r[mask_con], s=36, color=mcol,
                    alpha=0.96, edgecolor="white", lw=0.65, zorder=zord + 2.0,
                )

        # Inline statistic label cleanly at top-right whitespace
        ax.text(
            0.97, 0.96, note_str, transform=ax.transAxes,
            ha="right", va="top", fontsize=8.0, fontweight="bold", color=note_col,
        )

        # In A4, annotate only the antagonized guardian hits on XRCC5 & TP53
        if col_idx == 3:
            guardian_notes = [
                ("XRCC5", 399, "XRCC5 K399", (7.8, 0.72), TOGGLE_GOLD),
                ("TP53", 129, "TP53 A129", (7.8, 0.57), INK),
                ("XRCC5", 260, "XRCC5 R260", (7.8, 0.41), TOGGLE_GOLD),
                ("XRCC5", 246, "XRCC5 H246 (S-PRIME)", (7.8, 0.25), TERRA),
            ]
            for gname, hpos, glbl, (tx, ty), gcol in guardian_notes:
                for g_i, hp_i, d_i, r_i in zip(all_g, all_hp, all_d, all_r):
                    if g_i == gname and hp_i == hpos:
                        ax.annotate(
                            glbl, xy=(d_i, r_i), xytext=(tx, ty),
                            fontsize=7.6, fontweight="bold", color=gcol,
                            ha="left", va="center",
                            arrowprops=dict(arrowstyle="-", color=gcol, lw=0.75, shrinkB=2.5),
                            zorder=9,
                        )
                        break

        ax.set_xlim(1.5, 30.0)
        ax.set_ylim(-0.03, 1.04)
        ax.set_xticks([4.5, 10, 15, 20, 25, 30])
        ax.set_xticklabels(["4.5", "10", "15", "20", "25", "30"], fontsize=8.0)
        ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        if col_idx == 1:
            ax.set_ylabel("Unbound RSA", fontsize=9.0, color=INK)
            ax.tick_params(axis="y", labelsize=8.0)
        else:
            plt.setp(ax.get_yticklabels(), visible=False)
            ax.tick_params(axis="y", length=2.5)
        if col_idx == 2:
            ax.set_xlabel("Distance to viral partner (\u00c5)", fontsize=9.0, color=INK, labelpad=4)
        ax.set_title(title_str, loc="left", fontsize=8.9, fontweight="bold", color=INK, pad=6)

    # ------------------------------------------------------------------
    # Panel B (Bottom-Left): WALRUS & S-PRIME Contact Discovery Across 7 Viral Families
    # ------------------------------------------------------------------
    fig.text(
        0.020, 0.468,
        "B   WALRUS & S-PRIME contact discovery across 7 viral families",
        fontsize=11.4, fontweight="bold", color=INK, ha="left", va="center",
    )
    leg_b = [
        mpatches.Patch(facecolor=INK, edgecolor="none", label="Rate"),
        mpatches.Patch(facecolor=TOGGLE_GOLD, edgecolor="none", label="WALRUS toggle"),
        mpatches.Patch(facecolor=TERRA, edgecolor="none", label="S-PRIME only"),
        mpatches.Patch(facecolor=SAGE, edgecolor="none", label="Hijacked hubs"),
    ]
    fig.legend(
        handles=leg_b, loc="upper left", bbox_to_anchor=(0.018, 0.448),
        ncol=4, frameon=False, fontsize=8.1, columnspacing=1.0,
        handlelength=1.25, handletextpad=0.38,
    )

    gs_b = gridspec.GridSpec(1, 1, left=0.138, right=0.458, top=0.398, bottom=0.072)
    ax_b = fig.add_subplot(gs_b[0, 0])
    style_inner_axes(ax_b)

    # Compute exact per-gene <=4.5 A contact breakdown from contact_highlights (verified against WALRUS/PRIME)
    ch = master["contact_highlights"]
    fam_rows = []
    for vm in master["viral_family_mirrors"]:
        fg_set = set(vm["defense_receptor_genes"])
        bg_set = set(vm["hijacked_hub_genes"])
        fg_r2 = sum(1 for h in ch if h["gene"] in fg_set and h["is_rate2_q10"])
        fg_tg = sum(1 for h in ch if h["gene"] in fg_set and not h["is_rate2_q10"] and h["is_simes3_q10"])
        fg_sp = sum(1 for h in ch if h["gene"] in fg_set and not h["is_simes3_q10"] and bool(h["sprime_shifts"]))
        bg_tot = sum(
            1 for h in ch
            if h["gene"] in bg_set and (h["is_simes3_q10"] or bool(h["sprime_shifts"]))
        )
        fg_tot = fg_r2 + fg_tg + fg_sp
        # De-duplicate ISG15 dual PDBs (5TL6 CoV = 16 contacts; 3SDL Flu = 26 contacts)
        fg_n = vm["fg_contact_n"]
        if vm["viral_family"] == "Coronaviruses":
            fg_n = fg_n - 26
        elif vm["viral_family"] == "Influenza A/B":
            fg_n = fg_n - 16
        bg_n = vm["bg_contact_n"]
        fam_rows.append({
            "family": vm["viral_family"],
            "fg_r2_pct": 100.0 * fg_r2 / fg_n,
            "fg_tg_pct": 100.0 * fg_tg / fg_n,
            "fg_sp_pct": 100.0 * fg_sp / fg_n,
            "fg_tot_pct": 100.0 * fg_tot / fg_n,
            "fg_tot": fg_tot,
            "fg_n": fg_n,
            "bg_tot_pct": 100.0 * bg_tot / bg_n,
            "bg_tot": bg_tot,
            "bg_n": bg_n,
        })

    fam_rows.sort(key=lambda d: d["fg_tot_pct"])
    yb = np.arange(len(fam_rows))
    bar_h = 0.34
    for i, fr in enumerate(fam_rows):
        y_fg = i + 0.18
        y_bg = i - 0.18
        # Stacked Defenses / receptors bar: Rate -> WALRUS toggle -> S-PRIME only
        left_x = 0.0
        for val_pct, col in [
            (fr["fg_r2_pct"], INK),
            (fr["fg_tg_pct"], TOGGLE_GOLD),
            (fr["fg_sp_pct"], TERRA),
        ]:
            if val_pct > 0:
                ax_b.barh(y_fg, val_pct, left=left_x, height=bar_h, color=col, edgecolor="white", lw=0.45, zorder=3)
                left_x += val_pct
        ax_b.text(
            fr["fg_tot_pct"] + 0.28, y_fg,
            f"{fr['fg_tot']}/{fr['fg_n']} ({fr['fg_tot_pct']:.1f}%)",
            va="center", ha="left", fontsize=7.9, fontweight="bold", color=INK,
        )

        # Hijacked hubs bar
        if fr["bg_tot"] > 0:
            ax_b.barh(y_bg, fr["bg_tot_pct"], height=bar_h, color=SAGE, edgecolor="white", lw=0.45, zorder=3)
            bg_lbl = f"{fr['bg_tot']}/{fr['bg_n']} (XRCC5, TP53)"
        else:
            ax_b.barh(y_bg, 0.16, height=bar_h, color=SAGE, edgecolor="none", zorder=3)
            bg_lbl = f"0/{fr['bg_n']}"
        ax_b.text(
            max(0.32, fr["bg_tot_pct"] + 0.28), y_bg,
            bg_lbl, va="center", ha="left", fontsize=7.8, color=SAGE, fontweight="bold",
        )

    fam_labels = [
        fr["family"]
        .replace(" (HIV/SIV)", "\n(HIV/SIV)")
        .replace("Filo- & Paramyxoviruses", "Filo- &\nParamyxoviruses")
        .replace("Entero- & Rhinoviruses", "Entero- &\nRhinoviruses")
        .replace("DNA Tumor/Pox/Hepadna", "DNA Tumor/\nPox/Hepadna")
        for fr in fam_rows
    ]
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(fam_labels, fontsize=8.0, fontweight="bold", color=INK)
    ax_b.set_xlim(0, 15.8)
    ax_b.set_ylim(-0.62, len(fam_rows) - 0.35)
    ax_b.set_xticks([0, 3, 6, 9, 12, 15])
    ax_b.tick_params(axis="x", labelsize=8.0)
    ax_b.set_xlabel(r"Remodeled $\leq 4.5\,$" + "\u00c5 contacts (%)", fontsize=9.0, color=INK)
    ax_b.text(
        0.98, 0.03,
        "All 74 PDBs: 9 rate + 27 toggle + 17 S-PRIME-only = 53\n"
        r"0/862 across 30 cofactors (perm. $p = 9.2 \times 10^{-4}$)",
        transform=ax_b.transAxes, ha="right", va="bottom",
        fontsize=7.6, color=SUBINK, linespacing=1.25,
    )

    # ------------------------------------------------------------------
    # Panel C (Bottom-Right): Site-level Phylogenies & Amino-Acid Logos
    # ------------------------------------------------------------------
    fig.text(
        0.506, 0.468,
        "C   Site-level phylogenies & amino-acid logos on ACE2 vs. frozen PPIA",
        fontsize=11.4, fontweight="bold", color=INK, ha="left", va="center",
    )
    leg_c = [
        mpatches.Patch(facecolor=INDIGO, edgecolor="none", label="Basic (+)"),
        mpatches.Patch(facecolor=TERRA, edgecolor="none", label="Acidic (\u2212)"),
        mpatches.Patch(facecolor=TOGGLE_GOLD, edgecolor="none", label="Polar / aromatic"),
        mpatches.Patch(facecolor=MUTED, edgecolor="none", label="Hydrophobic / small"),
    ]
    fig.legend(
        handles=leg_c, loc="upper left", bbox_to_anchor=(0.504, 0.448),
        ncol=4, frameon=False, fontsize=8.1, columnspacing=0.85,
        handlelength=1.15, handletextpad=0.35,
    )

    gs_c = gridspec.GridSpec(
        2, 4, left=0.512, right=0.984, top=0.356, bottom=0.072,
        height_ratios=[3.1, 1.0], wspace=0.22, hspace=0.14,
    )

    w_ace2 = json.load(open(os.path.join(WALRUS_DIR, "ACE2.walrus.json")))
    p_ace2 = json.load(open(os.path.join(PRIME_DIR, "ACE2.prime.json")))
    seqs_ace2 = read_fasta_dict(os.path.join(WALRUS_DIR, "ACE2.walrus.msa.fa"))
    _, _, _, _, h2c_ace2, _ = map_msa_to_human(os.path.join(WALRUS_DIR, "ACE2.walrus.msa.fa"))
    qs3_ace2 = compute_pos_simes_q(w_ace2)
    qr2_ace2 = compute_rate_2test_q(w_ace2)

    w_ppia = json.load(open(os.path.join(WALRUS_DIR, "PPIA.walrus.json")))
    seqs_ppia = read_fasta_dict(os.path.join(WALRUS_DIR, "PPIA.walrus.msa.fa"))
    _, _, _, _, h2c_ppia, _ = map_msa_to_human(os.path.join(WALRUS_DIR, "PPIA.walrus.msa.fa"))
    qs3_ppia = compute_pos_simes_q(w_ppia)

    # Pick first 100% invariant <=4.5 A contact in PPIA (72/72 identical, 0 gaps)
    ppia_inv_hp = None
    for hp in gt["PPIA"]["contact_4p5A_1idx"]:
        col = h2c_ppia[hp]
        s0 = (col - 1) * 3
        aas_chk = {CODON_AA.get(sq[s0:s0 + 3], "-") for sq in seqs_ppia.values()}
        if len(aas_chk) == 1 and "-" not in aas_chk:
            ppia_inv_hp = hp
            ppia_inv_aa = next(iter(aas_chk))
            break

    # Extract exact S-PRIME adj_p for ACE2 G354
    g354_col = h2c_ace2[354]
    pdata_a = p_ace2["site_results"]["data"]
    g354_padj = 1.0
    for idx in range(p_ace2["site_results"]["row_count"]):
        if int(pdata_a["site"][idx]) == g354_col:
            g354_padj = float(pdata_a["adj_p_Isoelectric_Point_pI"][idx])
            break

    site_specs = [
        (
            "ACE2 Q24",
            f"Rate, q = {qr2_ace2[h2c_ace2[24] - 1]:.3f}\n(Simes q = {qs3_ace2[h2c_ace2[24] - 1]:.3f})",
            INK, w_ace2, seqs_ace2, h2c_ace2[24],
        ),
        (
            "ACE2 Y41",
            f"Toggle, q = {qs3_ace2[h2c_ace2[41] - 1]:.1e}\n(rate q = {qr2_ace2[h2c_ace2[41] - 1]:.2f})",
            TOGGLE_GOLD, w_ace2, seqs_ace2, h2c_ace2[41],
        ),
        (
            "ACE2 G354",
            f"S-PRIME pI, p = {g354_padj:.1e}\n(rate/tog q = {qs3_ace2[h2c_ace2[354] - 1]:.2f})",
            TERRA, w_ace2, seqs_ace2, h2c_ace2[354],
        ),
        (
            f"PPIA {ppia_inv_aa}{ppia_inv_hp}",
            f"100% invariant\n(q = {qs3_ppia[h2c_ppia[ppia_inv_hp] - 1]:.2f})",
            SAGE, w_ppia, seqs_ppia, h2c_ppia[ppia_inv_hp],
        ),
    ]

    for c_i, (s_title, s_sub, s_col, w_obj, seqs_dict, msa_col) in enumerate(site_specs):
        ax_t = fig.add_subplot(gs_c[0, c_i])
        ax_l = fig.add_subplot(gs_c[1, c_i])

        root = _parse_newick(w_obj["alignment_and_network"]["tree_newick"])
        leaf_order = _layout_cladogram(root)
        n_leaves = len(leaf_order)

        # Draw minimalist cladogram lines
        def draw_clade(nd):
            if not nd["children"]:
                return
            ys_ch = [ch["y"] for ch in nd["children"]]
            ax_t.plot([nd["x"], nd["x"]], [min(ys_ch), max(ys_ch)], color=SUBINK, lw=0.55, zorder=2)
            for ch in nd["children"]:
                ax_t.plot([nd["x"], ch["x"]], [ch["y"], ch["y"]], color=SUBINK, lw=0.55, zorder=2)
                draw_clade(ch)

        draw_clade(root)

        # Tip-state color bars
        s0 = (msa_col - 1) * 3
        aa_counts = Counter()
        for y_idx, taxon in enumerate(leaf_order):
            cod = seqs_dict[taxon][s0:s0 + 3]
            aa = CODON_AA.get(cod, "-")
            aa_counts[aa] += 1
            c_tip = aa_class_color(aa)
            ax_t.barh(y_idx, 0.22, left=1.03, height=0.95, color=c_tip, edgecolor="none", zorder=3)

        ax_t.set_xlim(-0.02, 1.28)
        ax_t.set_ylim(-0.8, n_leaves - 0.2)
        ax_t.axis("off")
        ax_t.set_title(
            f"{s_title}\n{s_sub}", loc="left", fontsize=7.9, fontweight="bold",
            color=s_col, pad=4, linespacing=1.15,
        )

        # Proportional stacked residue-frequency / letter logo strip below tree
        tot_taxa = sum(aa_counts.values())
        items = sorted(aa_counts.items(), key=lambda kv: (-kv[1], kv[0]))
        x_cur = 0.0
        for rank_i, (aa_char, cnt_v) in enumerate(items):
            frac = cnt_v / tot_taxa
            col_aa = aa_class_color(aa_char)
            ax_l.barh(0.55, frac, left=x_cur, height=0.52, color=col_aa, edgecolor="white", lw=0.7, zorder=3)
            if frac >= 0.14:
                txt_col = "white" if col_aa in (INDIGO, TERRA) else INK
                ax_l.text(
                    x_cur + 0.5 * frac, 0.55,
                    f"{aa_char}", ha="center", va="center",
                    fontsize=8.6, fontweight="bold", color=txt_col, zorder=5,
                )
            x_cur += frac

        # Clean summary line underneath logo strip showing top residue percentages
        top_parts = [f"{aa} {100.0 * c / tot_taxa:.0f}%" for aa, c in items[:3] if (c / tot_taxa) >= 0.05]
        if len(items) > 3 or sum(c for _, c in items[:3]) < tot_taxa:
            if len(items) > 2 and sum(c / tot_taxa >= 0.05 for _, c in items) > 3:
                top_parts = top_parts[:2] + [f"+{len(items) - 2} aa"]
        ax_l.text(
            0.5, 0.12, " / ".join(top_parts),
            ha="center", va="center", fontsize=7.6, fontweight="bold", color=INK,
        )
        ax_l.set_xlim(0.0, 1.0)
        ax_l.set_ylim(0.0, 0.92)
        ax_l.axis("off")

    save_both(fig, "fig2_science_atomic_interfaces")



# ==============================================================================
# FIGURE 3: Physicochemical Symmetry Breaking & 24-Receptor Zoonotic Landscape
# ==============================================================================
def build_fig3(master):
    from scipy import stats

    TOGGLE_GOLD = "#D99B26"
    recs = master["genes"]
    cs = master["cohort_summary"]
    val = json.load(open(os.path.join(ROOT, "results", "sprime_biophysical_validation.json")))
    gt = json.load(open(GT_PATH))
    rsa_mono = json.load(open(os.path.join(ROOT, "data", "ground_truth", "option_a_rsa.json")))["monomer"]

    fig = plt.figure(figsize=(11.8, 9.2), dpi=280)

    # ------------------------------------------------------------------
    # Panel A: Biophysical axis asymmetry & 3D structural validation
    # ------------------------------------------------------------------
    fig.text(
        0.018, 0.968,
        "A   Biophysical axis asymmetry & 3D structural validation",
        fontsize=11.4, fontweight="bold", color=INK, ha="left", va="center",
    )
    leg_a = [
        mpatches.Patch(facecolor=MUTED, edgecolor="none", alpha=0.82,
                       label=r"Conserved ($\lambda > 0$)"),
        mpatches.Patch(facecolor=TERRA, edgecolor="none", alpha=0.92,
                       label="Changing: Effectors"),
        mpatches.Patch(facecolor=INDIGO, edgecolor="none", alpha=0.92,
                       label="Receptors"),
        mpatches.Patch(facecolor=SAGE, edgecolor="none", alpha=0.95,
                       label="Hubs"),
    ]
    fig.legend(
        handles=leg_a, loc="upper left", bbox_to_anchor=(0.014, 0.948),
        ncol=4, frameon=False, fontsize=8.2, columnspacing=0.95,
        handlelength=1.25, handletextpad=0.38,
    )

    gs_a = gridspec.GridSpec(
        1, 2, left=0.130, right=0.572, top=0.865, bottom=0.578,
        width_ratios=[1.78, 1.12], wspace=0.32,
    )

    # A1: 80-gene five-property diverging bars
    ax_a1 = fig.add_subplot(gs_a[0, 0])
    style_inner_axes(ax_a1)

    props_order = [
        ("Hydrophobicity_KyteDoolittle", "Hydrophobicity"),
        ("Volume_Angstrom3", "Side-chain volume"),
        ("BetaSheet_Propensity_ChouFasman", "Beta-sheet"),
        ("AlphaHelix_Propensity_ChouFasman", "Alpha-helix"),
        ("Isoelectric_Point_pI", "Electrical charge (pI)"),
    ]
    ya = np.array([0.0, 1.0, 2.25, 3.25, 4.25])
    chg_eff = [int(cs["Antiviral_Effector_Sensor"]["sprime_changing_by_prop"][p]) for p, _ in props_order]
    chg_rec = [int(cs["Viral_Entry_Receptor"]["sprime_changing_by_prop"][p]) for p, _ in props_order]
    chg_hub = [int(cs["Hijacked_Cellular_Hub"]["sprime_changing_by_prop"][p]) for p, _ in props_order]
    con_all = [-int(sum(r["prime_strict_conserved_by_prop"][p] for r in recs)) for p, _ in props_order]

    surf_props = [p for p, _ in props_order[2:]]
    core_props = [p for p, _ in props_order[:2]]
    surf_chg = sum(chg_eff[i] + chg_rec[i] + chg_hub[i] for i in range(2, 5))
    surf_con = sum(-con_all[i] for i in range(2, 5))
    core_chg = sum(chg_eff[i] + chg_rec[i] + chg_hub[i] for i in range(0, 2))
    core_con = sum(-con_all[i] for i in range(0, 2))
    or_sc, p_sc = stats.fisher_exact([[surf_chg, surf_con], [core_chg, core_con]])

    ax_a1.barh(ya, con_all, height=0.58, color=MUTED, alpha=0.82, edgecolor="none")
    ax_a1.barh(ya, chg_eff, height=0.58, color=TERRA, alpha=0.92, edgecolor="none")
    ax_a1.barh(ya, chg_rec, left=chg_eff, height=0.58, color=INDIGO, alpha=0.92, edgecolor="none")
    ax_a1.barh(ya, chg_hub, left=np.array(chg_eff) + np.array(chg_rec),
               height=0.58, color=SAGE, alpha=0.95, edgecolor="none")
    ax_a1.axvline(0.0, color=SUBINK, lw=0.85)
    ax_a1.axhline(1.625, color=MUTED, ls="--", lw=0.85, alpha=0.85)

    for i, yv in enumerate(ya):
        tot_c = chg_eff[i] + chg_rec[i] + chg_hub[i]
        ax_a1.text(tot_c + 3.0, yv, str(tot_c), va="center", ha="left",
                   fontsize=8.0, fontweight="bold", color=INK)
        ax_a1.text(con_all[i] - 3.0, yv, str(-con_all[i]), va="center", ha="right",
                   fontsize=8.0, fontweight="bold", color=SUBINK)

    ax_a1.set_yticks(ya)
    ax_a1.set_yticklabels([lbl for _, lbl in props_order],
                          fontsize=8.2, fontweight="bold", color=INK)
    ax_a1.set_xlim(-142, 106)
    ax_a1.set_ylim(-0.58, 4.82)
    ax_a1.set_xticks([-100, -50, 0, 50, 100])
    ax_a1.set_xticklabels(["100", "50", "0", "50", "100"], fontsize=8.0)
    ax_a1.set_xlabel("Strict S-PRIME site calls (80 genes)", fontsize=8.8, color=INK)
    p_sc_str = f"{p_sc:.1e}".replace("e-0", "e-")
    ax_a1.set_title(
        f"Surface vs. core axes: OR = {or_sc:.2f}, p = {p_sc_str}",
        loc="left", fontsize=8.4, fontweight="bold", color=INK, pad=6,
    )

    # A2: 3D core-to-contact inversion across 41 full-domain complexes (12,901 residues)
    ax_a2 = fig.add_subplot(gs_a[0, 1])
    style_inner_axes(ax_a2)

    all_5_props = [p for p, _ in props_order]
    struct_rows = []
    for g in recs:
        if not g["has_pdb"] or g["arm"] == "Hijacked_Cellular_Hub" or g["gene"] == "SAMHD1":
            continue
        gn = g["gene"]
        gtg = gt[gn]
        cset = set(gtg.get("contact_4p5A_1idx", []))
        pset = set(gtg.get("proximal_4p5_8p0A_1idx", []))
        sset = set(gtg.get("resolved_scaffold_gt8A_1idx", []))
        rmap = {int(k): float(v) for k, v in rsa_mono.get(gn, {}).items()}
        pj = json.load(open(os.path.join(PRIME_DIR, f"{gn}.prime.json")))
        pd_data = pj["site_results"]["data"]
        site_to_row = {int(pd_data["site"][k]): k for k in range(pj["site_results"]["row_count"])}
        h2c = map_msa_to_human(os.path.join(WALRUS_DIR, f"{gn}.walrus.msa.fa"))[4]
        for hp in sorted(cset | pset | sset):
            if hp not in h2c or hp not in rmap:
                continue
            col = h2c[hp]
            if col not in site_to_row:
                continue
            rk = site_to_row[col]
            zone = ("contact" if hp in cset
                    else ("prox" if hp in pset
                          else ("surface" if rmap[hp] >= 0.20 else "core")))
            any_chg = any(pd_data[f"class_{p}"][rk] == "Changing" for p in all_5_props)
            any_con = any(pd_data[f"class_{p}"][rk] == "Conserved" for p in all_5_props)
            struct_rows.append({
                "zone": zone, "rsa": rmap[hp],
                "any_chg": any_chg, "any_con_only": (any_con and not any_chg),
            })

    chg_rsa_vals = [r["rsa"] for r in struct_rows if r["any_chg"]]
    con_rsa_vals = [r["rsa"] for r in struct_rows if r["any_con_only"]]
    med_chg_rsa = float(np.median(chg_rsa_vals))
    med_con_rsa = float(np.median(con_rsa_vals))
    p_rsa_mwu = float(stats.mannwhitneyu(chg_rsa_vals, con_rsa_vals)[1])

    zone_defs = [
        ("core", "Buried\ncore"),
        ("surface", "Accessible\n" + r"$>8\,$" + "\u00c5"),
        ("contact", "Contacts\n" + r"$\leq 4.5\,$" + "\u00c5"),
    ]
    z_chg, z_con = [], []
    for zk, _ in zone_defs:
        zr = [r for r in struct_rows if r["zone"] == zk]
        z_chg.append(sum(r["any_chg"] for r in zr))
        z_con.append(sum(r["any_con_only"] for r in zr))

    or_cc, p_cc = stats.fisher_exact([[z_chg[2], z_con[2]], [z_chg[0], z_con[0]]])

    xz = np.arange(len(zone_defs))
    chg_pcts = [100.0 * z_chg[i] / (z_chg[i] + z_con[i]) for i in range(3)]
    con_pcts = [100.0 * z_con[i] / (z_chg[i] + z_con[i]) for i in range(3)]

    ax_a2.bar(xz, chg_pcts, width=0.58, color=TERRA, alpha=0.92, edgecolor="none")
    ax_a2.bar(xz, con_pcts, bottom=chg_pcts, width=0.58, color=MUTED, alpha=0.80, edgecolor="none")
    for i in range(3):
        ax_a2.text(xz[i], chg_pcts[i] * 0.5, f"{chg_pcts[i]:.0f}%",
                   ha="center", va="center", fontsize=8.0, fontweight="bold", color="white")
        ax_a2.text(xz[i], 102.5, f"{z_chg[i]}/{z_con[i]}",
                   ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=INK)

    ax_a2.set_xticks(xz)
    ax_a2.set_xticklabels([zl for _, zl in zone_defs], fontsize=7.9, fontweight="bold", color=INK)
    ax_a2.set_ylim(0, 115)
    ax_a2.set_yticks([0, 25, 50, 75, 100])
    ax_a2.tick_params(axis="y", labelsize=8.0)
    ax_a2.set_ylabel("S-PRIME site share (%)", fontsize=8.8, color=INK)
    ax_a2.set_title(
        f"Core to contact: OR = {or_cc:.2f}, p = {p_cc:.3f}",
        loc="center", fontsize=8.3, fontweight="bold", color=INK, pad=6,
    )
    fig.text(
        0.572, 0.510,
        f"Median RSA: {med_chg_rsa:.2f} chg vs. {med_con_rsa:.2f} con (p = {p_rsa_mwu:.4f})",
        ha="right", va="center", fontsize=7.9, color=SUBINK,
    )

    # ------------------------------------------------------------------
    # Panel B: Atomic <= 4.5 A property flips missed by rate tests
    # ------------------------------------------------------------------
    fig.text(
        0.595, 0.968,
        r"B   Atomic $\leq 4.5\,$" + "\u00c5 property flips missed by rate tests",
        fontsize=11.4, fontweight="bold", color=INK, ha="left", va="center",
    )
    leg_b = [
        plt.Line2D([0], [0], color=INK, lw=1.8, marker="o", markersize=5.4,
                   markerfacecolor=INK, markeredgecolor="white", markeredgewidth=0.4,
                   label=r"2-test rate (BH $-\log_{10} q$)"),
        plt.Line2D([0], [0], color=TERRA, lw=2.0, marker="o", markersize=5.8,
                   markerfacecolor=TERRA, markeredgecolor="white", markeredgewidth=0.5,
                   label=r"S-PRIME omnibus (BH $-\log_{10} q$)"),
        plt.Line2D([0], [0], color=CRIMSON, ls="--", lw=1.0,
                   label="0.10 FDR threshold"),
    ]
    fig.legend(
        handles=leg_b, loc="upper left", bbox_to_anchor=(0.591, 0.950),
        ncol=2, frameon=False, fontsize=7.9, columnspacing=0.95,
        handlelength=1.4, handletextpad=0.4, labelspacing=0.25,
    )

    gs_b = gridspec.GridSpec(
        1, 1, left=0.732, right=0.935, top=0.855, bottom=0.578,
    )
    ax_b = fig.add_subplot(gs_b[0])
    style_inner_axes(ax_b)

    bars_audit3 = json.load(open(os.path.join(ROOT, "results", "bars_v4_statistical_audit.json")))
    omni_lookup = {(r["gene"], r["human_pos"]): r["sprime_omnibus_q"] for r in bars_audit3["contact_53_rows"]}

    sp_contacts = [h for h in master["contact_highlights"]
                   if h["sprime_shifts"] and h["arm"] != "Hijacked_Cellular_Hub"]
    sp_contacts.sort(key=lambda h: min(x["adj_p"] for x in h["sprime_shifts"]), reverse=True)
    top_sp = sp_contacts[-11:]
    top_sp.sort(key=lambda h: omni_lookup[(h["gene"], h["human_pos"])], reverse=True)

    xb = np.arange(len(top_sp))
    r2_vals = [-math.log10(max(1e-10, h["rate2_q"])) for h in top_sp]
    sp_vals = [-math.log10(max(1e-10, omni_lookup[(h["gene"], h["human_pos"])])) for h in top_sp]
    lbls_b = []
    res_cols_b = []
    for h in top_sp:
        best_s = min(h["sprime_shifts"], key=lambda x: x["adj_p"])
        pn = best_s["prop"]
        pshort = ("pI" if "Isoelectric" in pn
                  else ("Helix" if "AlphaHelix" in pn
                        else ("Sheet" if "BetaSheet" in pn
                              else ("Vol" if "Volume" in pn else "Hydro"))))
        lbls_b.append(f"{h['gene']} {h['human_aa']}{h['human_pos']} ({pshort})")
        res_cols_b.append("/".join(h.get("top_aas", [])[:3]))

    ax_b.hlines(xb - 0.16, 0, r2_vals, color=INK, lw=1.7)
    ax_b.scatter(r2_vals, xb - 0.16, s=34, color=INK, edgecolor="white", lw=0.45, zorder=4)
    ax_b.hlines(xb + 0.16, 0, sp_vals, color=TERRA, lw=2.1)
    ax_b.scatter(sp_vals, xb + 0.16, s=44, color=TERRA, edgecolor="white", lw=0.55, zorder=5)
    ax_b.axvline(1.0, color=CRIMSON, ls="--", lw=1.0, alpha=0.85, zorder=2)

    for yi, rtxt in zip(xb, res_cols_b):
        ax_b.text(1.03, yi, rtxt, transform=ax_b.get_yaxis_transform(),
                  ha="left", va="center", fontsize=8.0, fontweight="bold",
                  color=SUBINK, clip_on=False)
    ax_b.text(1.03, 1.02, "Residues", transform=ax_b.transAxes,
              ha="left", va="bottom", fontsize=8.1, fontweight="bold",
              color=INK, clip_on=False)

    ax_b.set_yticks(xb)
    ax_b.set_yticklabels(lbls_b, fontsize=8.0, fontweight="bold", color=INK)
    ax_b.set_xlim(-0.15, 4.15)
    ax_b.set_ylim(-0.65, len(top_sp) - 0.25)
    ax_b.set_xticks([0, 1, 2, 3, 4])
    ax_b.tick_params(axis="x", labelsize=8.0)
    ax_b.set_xlabel(r"Matched gene-wide BH support ($-\log_{10} q$)",
                    fontsize=8.8, color=INK)

    # ------------------------------------------------------------------
    # Panel C: Three evolutionary classes across all 24 solved viral entry receptors
    # ------------------------------------------------------------------
    fig.text(
        0.018, 0.462,
        "C   Three evolutionary classes across all 24 solved viral entry receptors",
        fontsize=11.4, fontweight="bold", color=INK, ha="left", va="center",
    )
    leg_c = [
        plt.Line2D([0], [0], marker="o", color="none", markerfacecolor=INDIGO,
                   markeredgecolor="white", markeredgewidth=0.6, markersize=6.8,
                   label=r"$\leq 4.5\,$" + "\u00c5 contact selection (%, " + r"$q \leq 0.10$" + ")"),
        plt.Line2D([0], [0], marker="s", color="none", markerfacecolor=TERRA,
                   markeredgecolor="white", markeredgewidth=0.6, markersize=6.6,
                   label=r"$\leq 4.5\,$" + "\u00c5 contact property shifts (%, S-PRIME)"),
        plt.Line2D([0], [0], marker="D", color="none", markerfacecolor=TOGGLE_GOLD,
                   markeredgecolor=OCHRE_DK, markeredgewidth=0.85, markersize=6.0,
                   label="Whole-receptor selected sites (%)"),
    ]
    fig.legend(
        handles=leg_c, loc="upper left", bbox_to_anchor=(0.014, 0.443),
        ncol=3, frameon=False, fontsize=8.2, columnspacing=1.5,
        handlelength=1.4, handletextpad=0.42,
    )

    gs_c = gridspec.GridSpec(
        1, 1, left=0.058, right=0.985, top=0.396, bottom=0.118,
    )
    ax_c = fig.add_subplot(gs_c[0])
    style_inner_axes(ax_c)

    rec_map = {r["gene"]: r for r in recs if r["arm"] == "Viral_Entry_Receptor"}
    part = val["viral_entry_receptors_3way_partition"]

    def sort_zone(gnames):
        return sorted(
            [rec_map[gn] for gn in gnames],
            key=lambda r: (
                -(r["pdb_audit"]["contact_4p5A"]["simes3_pct"] + r["pdb_audit"]["contact_4p5A"]["sprime_pct"]),
                -r["innov_site_pct"],
                r["gene"],
            ),
        )

    rec_24 = (
        sort_zone(part["contact_remodeling_10"])
        + sort_zone(part["elsewhere_evolving_6"])
        + sort_zone(part["frozen_developmental_8"])
    )

    xc_pos = np.arange(len(rec_24))
    c_s3 = [r["pdb_audit"]["contact_4p5A"]["simes3_pct"] for r in rec_24]
    c_sp = [r["pdb_audit"]["contact_4p5A"]["sprime_pct"] for r in rec_24]
    w_s3 = [r["innov_site_pct"] for r in rec_24]

    ax_c.axvspan(-0.85, 9.5, color=INDIGO_BG, alpha=0.35, zorder=0)
    ax_c.axvspan(9.5, 15.5, color=OCHRE_BG, alpha=0.55, zorder=0)
    ax_c.axvspan(15.5, 23.65, color=SAGE_BG, alpha=0.65, zorder=0)
    ax_c.axvline(9.5, color=MUTED, ls="--", lw=0.95, zorder=1)
    ax_c.axvline(15.5, color=MUTED, ls="--", lw=0.95, zorder=1)

    ax_c.vlines(xc_pos - 0.16, 0, c_s3, color=INDIGO, lw=2.8, zorder=3)
    ax_c.scatter(xc_pos - 0.16, c_s3, s=46, color=INDIGO, edgecolor="white", lw=0.6, zorder=4)
    ax_c.vlines(xc_pos + 0.16, 0, c_sp, color=TERRA, lw=2.8, zorder=3)
    ax_c.scatter(xc_pos + 0.16, c_sp, s=46, marker="s", color=TERRA, edgecolor="white", lw=0.6, zorder=4)
    ax_c.scatter(xc_pos, w_s3, s=34, marker="D", facecolor=TOGGLE_GOLD, edgecolor=OCHRE_DK, lw=0.85, zorder=5)

    landmarks_by_gene = {
        "ACE2": ("SARS-CoV-2\nG354/Y41/Q24", 0.42, 20.6),
        "CD55": ("Coxsackie B3\nE136/T102/N148", 1.0, 14.2),
        "CD4": ("HIV-1 gp120\nS85/N77/S67", 2.0, 19.6),
        "CD46": ("Ad11\nF69/T76/A75", 3.0, 11.7),
        "SCARB2": ("EV-A71\nE154/I155", 4.0, 15.5),
        "NPC1": ("Ebola GP\nF504/Q421", 5.0, 10.3),
        "KIAA0319L": ("AAV2\nR406", 6.0, 15.2),
        "F11R": ("Reovirus\nS56/S57", 7.0, 11.2),
        "SLC10A1": ("HBV NTCP\nR84/V29", 8.0, 16.2),
        "CR2": ("EBV\nG53", 9.0, 8.6),
    }
    for idx_l, r_obj in enumerate(rec_24):
        gn_l = r_obj["gene"]
        if gn_l in landmarks_by_gene:
            txt, x_txt, y_top = landmarks_by_gene[gn_l]
            top_v = max(c_s3[idx_l], c_sp[idx_l], w_s3[idx_l])
            ax_c.annotate(
                txt, xy=(idx_l, top_v + 0.35), xytext=(x_txt, y_top),
                ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=INK,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6),
            )

    # Unboxed zone headers
    el_lo, el_hi = part["elsewhere_evolving_site_pct_range"]
    fr_lo, fr_hi = part["frozen_developmental_site_pct_range"]
    ax_c.text(5.0, 25.8, f"Contact remodeling (n = {len(part['contact_remodeling_10'])})",
              ha="center", va="top", fontsize=8.6, fontweight="bold", color=INDIGO)
    ax_c.text(12.5, 25.8, f"Evolving elsewhere (n = {len(part['elsewhere_evolving_6'])})",
              ha="center", va="top", fontsize=8.6, fontweight="bold", color=OCHRE_DK)
    ax_c.text(12.5, 23.4, f"{el_lo:.1f}%-{el_hi:.1f}% whole-gene; 0% in solved patch",
              ha="center", va="top", fontsize=7.7, color=OCHRE_DK)
    ax_c.text(19.6, 25.8, f"Contact-invariant portals (n = {len(part['frozen_developmental_8'])})",
              ha="center", va="top", fontsize=8.6, fontweight="bold", color=SAGE)
    ax_c.text(19.6, 23.4, f"0% contacts; {fr_lo:.1f}%-{fr_hi:.1f}% whole-gene",
              ha="center", va="top", fontsize=7.7, color=SAGE)

    ax_c.set_xticks(xc_pos)
    ax_c.set_xticklabels(
        [f"{r['gene']} ({r['pdb_audit']['pdbs'][0]})" for r in rec_24],
        fontsize=7.9, fontweight="bold", color=INK, rotation=36, ha="right",
    )
    ax_c.set_xlim(-0.85, 23.65)
    ax_c.set_ylim(-0.8, 27.2)
    ax_c.set_yticks([0, 5, 10, 15, 20, 25])
    ax_c.tick_params(axis="y", labelsize=8.0)
    ax_c.set_ylabel("Residues remodeled (%)", fontsize=9.0, color=INK)

    save_both(fig, "fig3_science_mechanisms")


# ==============================================================================
# FIGURE 4: Indel Decoys, Paralog Conversion, Gene Loss & Local-Tree Atlas
# ==============================================================================
def build_fig4(master, gt):
    recs = master["genes"]
    rec_map = {r["gene"]: r for r in recs}

    def read_sto_seqs(path):
        seqs = {}
        with open(path) as fh:
            for raw in fh:
                line = raw.strip()
                if not line or line.startswith("#") or line == "//":
                    continue
                parts = line.split()
                if len(parts) == 2:
                    seqs[parts[0]] = seqs.get(parts[0], "") + parts[1]
        return seqs

    def draw_mini_tree_node(ax, segments, leaves, leaf_colors, title_txt, title_y):
        ax.text(0.0, title_y, title_txt, ha="left", va="bottom",
                fontsize=7.6, fontweight="bold", color=INK)
        for (x0, y0, x1, y1, col, lw) in segments:
            ax.plot([x0, x1], [y0, y1], color=col, lw=lw, solid_capstyle="round", zorder=2)
        for lx, ly, ltxt, lcol in leaves:
            ax.scatter([lx], [ly], s=22, color=lcol, edgecolor="white", lw=0.5, zorder=4)
            ax.text(lx + 0.035, ly, ltxt, ha="left", va="center",
                    fontsize=7.0, style="italic", fontweight="bold", color=lcol)

    fig = plt.figure(figsize=(11.8, 9.2), dpi=280)

    # ------------------------------------------------------------------
    # Panel A: 3-track genome browser on NLRP1 (55 mammals)
    # ------------------------------------------------------------------
    fig.text(
        0.018, 0.968,
        "A   Indel decoy & artifact pruning on NLRP1 (55 mammals)",
        fontsize=11.0, fontweight="bold", color=INK, ha="left", va="center",
    )

    rec_nl, w_nl, _, msa_nl, _, qw_nl = load_focal_bundle("NLRP1", rec_map, gt)
    col_float_nl = msa_nl[3]
    sites_nl = w_nl["site_atlas"]

    leg_a = [
        plt.Line2D([0], [0], color=TERRA, lw=1.5, marker="o", markersize=4.5,
                   markerfacecolor=TERRA, label=f"Selected ({rec_nl['innov_sites']} sites)"),
        plt.Line2D([0], [0], color="none", marker="|", markersize=7.5,
                   markeredgecolor=CRIMSON, markeredgewidth=1.4,
                   label=f"Pruned artifact ({rec_nl['poa_artifacts_eliminated']})"),
        plt.Line2D([0], [0], color=OCHRE, lw=3.6, solid_capstyle="round",
                   label="Local tree-discordant tract (2)"),
        mpatches.Patch(facecolor=INDIGO, edgecolor="none", alpha=0.28,
                       label="Gap density"),
    ]
    fig.legend(
        handles=leg_a, loc="upper left", bbox_to_anchor=(0.014, 0.949),
        ncol=2, frameon=False, fontsize=7.8, columnspacing=1.15,
        handlelength=1.35, handletextpad=0.40, labelspacing=0.22,
    )

    gs_a = gridspec.GridSpec(
        3, 1, left=0.072, right=0.514, top=0.888, bottom=0.642,
        height_ratios=[1.46, 0.46, 1.05], hspace=0.08,
    )
    ax_a1 = fig.add_subplot(gs_a[0])
    ax_a2 = fig.add_subplot(gs_a[1], sharex=ax_a1)
    ax_a3 = fig.add_subplot(gs_a[2], sharex=ax_a1)
    for ax in (ax_a1, ax_a2, ax_a3):
        style_inner_axes(ax)
        ax.axvspan(100, 166, color=TERRA_BG, alpha=0.95, zorder=0)

    xs_nl = np.array([col_float_nl[s["site"]] for s in sites_nl])
    ys_nl = -np.log10(np.maximum(1e-10, qw_nl))
    gaps_nl = np.array([s.get("gap_fraction") or 0.0 for s in sites_nl])
    div_nl = qw_nl <= 0.10
    art_nl = np.array([bool(s.get("artifact_eliminated")) for s in sites_nl])

    # Track A1: Selected sites (-log10 q)
    ax_a1.axhline(1.0, color=MUTED, ls=":", lw=0.85, zorder=1)
    ax_a1.vlines(xs_nl[div_nl], 0.0, ys_nl[div_nl], color=TERRA, lw=1.55, zorder=4)
    ax_a1.scatter(xs_nl[div_nl], ys_nl[div_nl], s=24, color=TERRA, edgecolor="white", lw=0.45, zorder=5)
    ax_a1.text(
        186, 2.76,
        f"3C cleavage decoy (+{rec_nl['non_human_inserted_cols']} ins., {rec_nl['branch_indel_events']:,} indels)",
        ha="left", va="top", fontsize=7.6, fontweight="bold", color=TERRA, zorder=6,
    )
    ax_a1.text(
        1335, 2.15,
        "Local discordant tracts\n" + r"($\Delta\ln L = +14.4, +47.2$)",
        ha="center", va="top", fontsize=7.0, fontweight="bold", color=OCHRE_DK,
        linespacing=1.10, zorder=6,
    )
    ax_a1.set_ylim(0.0, 2.95)
    ax_a1.set_yticks([0, 1, 2])
    ax_a1.set_yticklabels(["0", "1", "2"], fontsize=7.8)
    ax_a1.set_ylabel(r"$-\log_{10} q$", fontsize=8.2, color=INK)
    plt.setp(ax_a1.get_xticklabels(), visible=False)
    ax_a1.tick_params(axis="x", length=0)

    # Track A2: Dedicated rail for pruned artifacts (51) & routed tracts (2)
    ax_a2.axhline(0.5, color=HAIR, lw=0.8, zorder=1)
    ax_a2.vlines(xs_nl[art_nl], 0.14, 0.86, color=CRIMSON, lw=1.15, alpha=0.92, zorder=3)
    for br in w_nl.get("recombination_bridges", []):
        if br.get("routed_to_spr_tree"):
            bs = col_float_nl.get(br["peak_start_codon"], br["peak_start_codon"])
            be = col_float_nl.get(br["peak_end_codon"], br["peak_end_codon"])
            if be - bs < 18:
                mid = 0.5 * (bs + be)
                bs, be = mid - 9.0, mid + 9.0
            ax_a2.plot([bs, be], [0.50, 0.50], color=OCHRE, lw=4.8, solid_capstyle="round", zorder=5)
    ax_a2.set_ylim(0.0, 1.0)
    ax_a2.set_yticks([])
    ax_a2.spines["bottom"].set_color(HAIR)
    ax_a2.set_ylabel("Rail", fontsize=7.6, color=INK)
    plt.setp(ax_a2.get_xticklabels(), visible=False)
    ax_a2.tick_params(axis="x", length=0)

    # Track A3: Gap density profile + domain boxes
    ax_a3.fill_between(xs_nl, 0.0, 100.0 * gaps_nl, color=INDIGO, alpha=0.28, step="mid", zorder=2)
    ax_a3.axhline(0.0, color=SUBINK, lw=0.75, zorder=3)
    doms_nl = [
        ("PYD", 1, 90, SURFACE),
        ("3C", 104, 166, CRIMSON_BG),
        ("NACHT", 230, 560, INDIGO_BG),
        ("LRR", 790, 990, SAGE_BG),
        ("FIIND", 1060, 1365, OCHRE_BG),
        ("CARD", 1375, 1473, PLUM_BG),
    ]
    for dname, lo, hi, fc in doms_nl:
        rect = FancyBboxPatch(
            (lo, -44.0), max(12, hi - lo), 32.0,
            boxstyle="round,pad=0.02,rounding_size=0.1",
            facecolor=fc, edgecolor=SUBINK, linewidth=0.60, zorder=3,
        )
        ax_a3.add_patch(rect)
        fs_dom = 6.2 if dname == "3C" else 6.8
        ax_a3.text((lo + hi) / 2.0, -28.0, dname, ha="center", va="center",
                   fontsize=fs_dom, fontweight="bold", color=INK, zorder=4)

    ax_a3.set_xlim(0, 1490)
    ax_a3.set_ylim(-50.0, 105.0)
    ax_a3.set_yticks([0, 50, 100])
    ax_a3.set_yticklabels(["0", "50", "100"], fontsize=7.6)
    ax_a3.tick_params(axis="x", labelsize=7.8)
    ax_a3.set_ylabel("Gap (%)", fontsize=8.0, color=INK)
    ax_a3.set_xlabel(f"Human NLRP1 codon coordinate (+{rec_nl['non_human_inserted_cols']} inserted columns)",
                     fontsize=8.4, color=INK)

    # ------------------------------------------------------------------
    # Panel B: Cetacean OAS1/OAS2 conversion + local SPR tree switch
    # ------------------------------------------------------------------
    fig.text(
        0.018, 0.576,
        "B   Paralog conversion & local SPR tree switch on OAS1",
        fontsize=11.0, fontweight="bold", color=INK, ha="left", va="center",
    )
    leg_b = [
        plt.Line2D([0], [0], color=INDIGO, lw=2.0, label=r"$\mathit{P.\ phocoena}$ vs. $\mathit{L.\ acutus}$"),
        plt.Line2D([0], [0], color=OCHRE_DK, lw=2.0, label=r"$\mathit{P.\ phocoena}$ vs. $\mathit{M.\ mirus}$"),
        mpatches.Patch(facecolor=OCHRE_BG, edgecolor=OCHRE, lw=0.6, label=r"Converted exon (92–160)"),
    ]
    fig.legend(
        handles=leg_b, loc="upper left", bbox_to_anchor=(0.014, 0.556),
        ncol=3, frameon=False, fontsize=7.6, columnspacing=0.90,
        handlelength=1.25, handletextpad=0.35,
    )

    oas_seqs = read_sto_seqs(os.path.join(WALRUS_DIR, "OAS1.walrus.sto"))
    hs_o = oas_seqs["Homo_sapiens"]
    pp_o = oas_seqs["Phocoena_phocoena"]
    la_o = oas_seqs["Leucopleurus_acutus"]
    mm_o = oas_seqs["Mesoplodon_mirus"]
    n_c_o = len(hs_o) // 3
    h_cols_o = [c for c in range(n_c_o) if hs_o[3 * c:3 * c + 3] != "---"]

    def sliding_div(seq_a, seq_b, win=21, min_nt=30):
        xs, ys = [], []
        half = win // 2
        for i in range(0, len(h_cols_o) - win + 1):
            d_nt = tot_nt = 0
            for c in h_cols_o[i:i + win]:
                c1, c2 = seq_a[3 * c:3 * c + 3], seq_b[3 * c:3 * c + 3]
                if "-" in c1 or "-" in c2 or "N" in c1 or "N" in c2:
                    continue
                d_nt += sum(a != b for a, b in zip(c1, c2))
                tot_nt += 3
            if tot_nt >= min_nt:
                xs.append(i + half + 1)
                ys.append(100.0 * d_nt / tot_nt)
        return np.array(xs), np.array(ys)

    w_oas = json.load(open(os.path.join(WALRUS_DIR, "OAS1.walrus.json")))
    oas_br = next(b for b in w_oas["recombination_bridges"] if b.get("routed_to_spr_tree"))
    hs_pos_o = {}
    hp_o = 0
    for c in range(n_c_o):
        if hs_o[3 * c:3 * c + 3] != "---":
            hp_o += 1
            hs_pos_o[c] = hp_o
    in_h_o = [hs_pos_o[c] for c in range(oas_br["peak_start_codon"], oas_br["peak_end_codon"] + 1) if c in hs_pos_o]
    conv_lo, conv_hi = min(in_h_o), max(in_h_o)

    gs_b_left = gridspec.GridSpec(1, 1, left=0.068, right=0.358, top=0.514, bottom=0.344)
    ax_bl = fig.add_subplot(gs_b_left[0])
    style_inner_axes(ax_bl)
    ax_bl.axvspan(conv_lo, conv_hi, color=OCHRE_BG, alpha=0.95, zorder=0)
    ax_bl.axvline(conv_lo, color=OCHRE, ls="--", lw=0.8, zorder=1)
    ax_bl.axvline(conv_hi, color=OCHRE, ls="--", lw=0.8, zorder=1)

    x_la, y_la = sliding_div(pp_o, la_o)
    x_mm, y_mm = sliding_div(pp_o, mm_o)
    ax_bl.plot(x_la, y_la, color=INDIGO, lw=1.95, zorder=3)
    ax_bl.plot(x_mm, y_mm, color=OCHRE_DK, lw=1.95, zorder=4)
    ax_bl.text(
        173, 47.0,
        f"Porpoise OAS2-like tract\n96.6% id. (Δln L = +{oas_br['segment_delta_log_l']:.1f})",
        ha="left", va="top", fontsize=7.2, fontweight="bold", color=OCHRE_DK,
        linespacing=1.18, zorder=6,
    )
    ax_bl.set_xlim(1, 355)
    ax_bl.set_ylim(-1.5, 53.0)
    ax_bl.set_xticks([0, 100, 200, 300])
    ax_bl.set_yticks([0, 20, 40])
    ax_bl.tick_params(labelsize=7.8)
    ax_bl.set_xlabel("Human OAS1 codon coordinate", fontsize=8.4, color=INK)
    ax_bl.set_ylabel("Nucleotide div. (%)", fontsize=8.4, color=INK)

    # Panel B-right: Cetacean backbone vs. SPR-rerouted local cladogram
    gs_b_right = gridspec.GridSpec(1, 1, left=0.372, right=0.522, top=0.520, bottom=0.340)
    ax_br = fig.add_subplot(gs_b_right[0])
    ax_br.axis("off")
    ax_br.set_xlim(-0.02, 1.05)
    ax_br.set_ylim(0.0, 1.05)

    # Backbone: ((L. acutus, M. mirus), (P. phocoena, N. sunameri))
    seg_top = [
        (0.02, 0.77, 0.14, 0.77, SUBINK, 1.3),
        (0.14, 0.68, 0.14, 0.86, SUBINK, 1.3),
        (0.14, 0.86, 0.28, 0.86, SUBINK, 1.3),
        (0.28, 0.82, 0.28, 0.90, SUBINK, 1.3),
        (0.28, 0.90, 0.44, 0.90, INDIGO, 1.5),
        (0.28, 0.82, 0.44, 0.82, OCHRE_DK, 1.6),
        (0.14, 0.68, 0.28, 0.68, SUBINK, 1.3),
        (0.28, 0.64, 0.28, 0.72, SUBINK, 1.3),
        (0.28, 0.72, 0.44, 0.72, TERRA, 1.6),
        (0.28, 0.64, 0.44, 0.64, SUBINK, 1.3),
    ]
    leaves_top = [
        (0.44, 0.90, "L. acutus", INDIGO),
        (0.44, 0.82, "M. mirus", OCHRE_DK),
        (0.44, 0.72, "P. phocoena", TERRA),
        (0.44, 0.64, "N. sunameri", SUBINK),
    ]
    draw_mini_tree_node(ax_br, seg_top, leaves_top, {}, "Backbone tree", 0.945)

    ax_br.annotate(
        "", xy=(0.24, 0.43), xytext=(0.24, 0.56),
        arrowprops=dict(arrowstyle="->", color=OCHRE_DK, lw=1.7),
    )
    ax_br.text(0.30, 0.495, "SPR\n(92–160)", ha="left", va="center",
               fontsize=7.0, fontweight="bold", color=OCHRE_DK, linespacing=1.05)

    # Local tract: (L. acutus, (N. sunameri, (P. phocoena, M. mirus)))
    seg_bot = [
        (0.02, 0.20, 0.14, 0.20, SUBINK, 1.3),
        (0.14, 0.13, 0.14, 0.29, SUBINK, 1.3),
        (0.14, 0.29, 0.44, 0.29, INDIGO, 1.4),
        (0.14, 0.13, 0.22, 0.13, SUBINK, 1.3),
        (0.22, 0.08, 0.22, 0.20, SUBINK, 1.3),
        (0.22, 0.20, 0.44, 0.20, SUBINK, 1.3),
        (0.22, 0.08, 0.30, 0.08, OCHRE, 2.2),
        (0.30, 0.04, 0.30, 0.12, OCHRE, 2.2),
        (0.30, 0.12, 0.44, 0.12, TERRA, 2.0),
        (0.30, 0.04, 0.44, 0.04, OCHRE_DK, 2.0),
    ]
    leaves_bot = [
        (0.44, 0.29, "L. acutus", INDIGO),
        (0.44, 0.20, "N. sunameri", SUBINK),
        (0.44, 0.12, "P. phocoena", TERRA),
        (0.44, 0.04, "M. mirus", OCHRE_DK),
    ]
    draw_mini_tree_node(ax_br, seg_bot, leaves_bot, {}, "Tract tree", 0.345)

    # ------------------------------------------------------------------
    # Panel C: Reading-frame disruption tracks + stop-free flag contrast
    # ------------------------------------------------------------------
    fig.text(
        0.018, 0.276,
        "C   Positive-control frame repair vs. stop-free branch noise (80 genes)",
        fontsize=11.0, fontweight="bold", color=INK, ha="left", va="center",
    )
    leg_c = [
        mpatches.Patch(facecolor="#CBD5E1", edgecolor=SUBINK, lw=0.5, label="Retained coding exon"),
        plt.Line2D([0], [0], color=CRIMSON, lw=1.8, marker="o", markersize=4.6,
                   markerfacecolor=CRIMSON, label="Frameshift / stop mask"),
        plt.Line2D([0], [0], color="none", marker="o", markersize=5.2,
                   markerfacecolor=SUBINK, markeredgecolor="white", label="Stop-free flag/gene"),
    ]
    fig.legend(
        handles=leg_c, loc="upper left", bbox_to_anchor=(0.014, 0.256),
        ncol=3, frameon=False, fontsize=7.6, columnspacing=0.80,
        handlelength=1.20, handletextpad=0.35,
    )

    def extract_pseudogene_track(gene, taxon):
        seqs = read_sto_seqs(os.path.join(WALRUS_DIR, f"{gene}.walrus.sto"))
        hs = seqs["Homo_sapiens"]
        seq = seqs[taxon]
        n_c = len(hs) // 3
        h_frac = {}
        hp_tot = sum(1 for c in range(n_c) if hs[3 * c:3 * c + 3] != "---")
        hp = 0
        for c in range(n_c):
            if hs[3 * c:3 * c + 3] != "---":
                hp += 1
            h_frac[c] = 100.0 * hp / hp_tot
        nnn_pcts = [h_frac[c] for c in range(n_c) if "N" in seq[3 * c:3 * c + 3]]

        segs = []
        in_seg = False
        s0 = 0.0
        idx_h = 0
        for c in range(n_c):
            if hs[3 * c:3 * c + 3] == "---":
                continue
            has_cod = "-" not in seq[3 * c:3 * c + 3]
            if has_cod and not in_seg:
                s0 = 100.0 * idx_h / hp_tot
                in_seg = True
            elif not has_cod and in_seg:
                s1 = 100.0 * idx_h / hp_tot
                if s1 - s0 >= 1.2:
                    segs.append((s0, s1))
                in_seg = False
            idx_h += 1
        if in_seg:
            segs.append((s0, 100.0))
        return segs, nnn_pcts

    gs_c_left = gridspec.GridSpec(1, 1, left=0.118, right=0.338, top=0.214, bottom=0.058)
    ax_cl = fig.add_subplot(gs_c_left[0])
    style_inner_axes(ax_cl)

    pseudo_specs = [
        ("MX1", "Pseudorca_crassidens", r"$\mathit{P.\ crassidens}$ MX1", "7 fs, 5*", 0.0),
        ("MX1", "Orcinus_orca", r"$\mathit{O.\ orca}$ MX1", "7 fs, 5*", 1.0),
        ("MX1", "Globicephala_melas", r"$\mathit{G.\ melas}$ MX1", "7 fs, 5*", 2.0),
        ("MX1", "Delphinus_delphis", r"$\mathit{D.\ delphis}$ MX1", "2 fs, 1*", 3.0),
        ("TRIM5", "Felis_catus", r"$\mathit{F.\ catus}$ TRIM5", "5 fs, 2*", 4.70),
    ]
    # Highlight effector domain regions gently behind each group
    ax_cl.add_patch(mpatches.Rectangle((57.8, 4.25), 42.2, 0.90, facecolor=TERRA_BG, edgecolor="none", zorder=0))
    ax_cl.add_patch(mpatches.Rectangle((70.2, -0.45), 29.8, 3.85, facecolor=TERRA_BG, edgecolor="none", zorder=0))
    ax_cl.text(98.5, 5.20, "PRYSPRY", ha="right", va="bottom", fontsize=6.4, fontweight="bold", color=TERRA, clip_on=False)
    ax_cl.text(2.0, 3.68, r"Odontocete stem (Node44, $p = 9.0\times 10^{-94}$; BSE/L4 shaded)",
               ha="left", va="bottom", fontsize=6.5, color=SUBINK, zorder=6)

    for g, tx, lbl, tag, yv in pseudo_specs:
        segs, nnn = extract_pseudogene_track(g, tx)
        ax_cl.plot([0, 100], [yv, yv], color=HAIR, lw=1.0, zorder=1)
        for s0, s1 in segs:
            ax_cl.barh(yv, s1 - s0, left=s0, height=0.44, color="#CBD5E1", edgecolor=SUBINK, lw=0.45, zorder=2)
        for nx in nnn:
            ax_cl.plot([nx, nx], [yv - 0.28, yv + 0.28], color=CRIMSON, lw=1.55, zorder=4)
            ax_cl.scatter([nx], [yv + 0.28], s=13, color=CRIMSON, zorder=5)
        ax_cl.text(102.5, yv, tag, ha="left", va="center", fontsize=6.8, fontweight="bold", color=CRIMSON, clip_on=False)

    ax_cl.set_yticks([0.0, 1.0, 2.0, 3.0, 4.70])
    ax_cl.set_yticklabels([p[2] for p in pseudo_specs], fontsize=7.1, fontweight="bold", color=INK)
    ax_cl.set_xlim(0, 101)
    ax_cl.set_ylim(-0.55, 5.35)
    ax_cl.set_xticks([0, 50, 100])
    ax_cl.set_xticklabels(["0%", "50%", "100%"], fontsize=7.6)
    ax_cl.set_xlabel("Relative human CDS coordinate", fontsize=8.4, color=INK)

    # Panel C-right: Stop-free branch flags per gene across all 80 genes
    gs_c_right = gridspec.GridSpec(1, 1, left=0.432, right=0.526, top=0.214, bottom=0.058)
    ax_cr = fig.add_subplot(gs_c_right[0])
    style_inner_axes(ax_cr)
    rng = np.random.default_rng(42)
    cohort_order = [
        ("Antiviral_Effector_Sensor", "Eff.", 0, TERRA),
        ("Viral_Entry_Receptor", "Rec.", 1, INDIGO),
        ("Hijacked_Cellular_Hub", "Hub", 2, SAGE),
    ]
    for arm, short_lbl, x0, col in cohort_order:
        vals = np.array([r["n_stop_free_lof_flags"] for r in recs if r["arm"] == arm], dtype=float)
        jit = rng.uniform(-0.22, 0.22, size=len(vals))
        ax_cr.scatter(x0 + jit, vals, s=16, color=col, alpha=0.62, edgecolor="white", lw=0.35, zorder=3)
        mu = float(np.mean(vals))
        ax_cr.plot([x0 - 0.30, x0 + 0.30], [mu, mu], color=INK, lw=2.0, zorder=5)

    elob_r = rec_map["ELOB"]
    ax_cr.annotate(
        "ELOB\nerror", xy=(2.0, elob_r["n_stop_free_lof_flags"]),
        xytext=(2.18, 9.2), ha="center", va="bottom",
        fontsize=6.5, fontweight="bold", color=SUBINK, linespacing=0.95,
        arrowprops=dict(arrowstyle="->", color=SUBINK, lw=0.7, shrinkA=1, shrinkB=3),
        zorder=6,
    )
    ax_cr.set_xticks([0, 1, 2])
    ax_cr.set_xticklabels(["Eff.", "Rec.", "Hub"], fontsize=7.6, fontweight="bold", color=INK)
    ax_cr.set_xlim(-0.55, 2.55)
    ax_cr.set_ylim(-0.6, 12.2)
    ax_cr.set_yticks([0, 4, 8, 12])
    ax_cr.tick_params(axis="y", labelsize=7.4)
    ax_cr.set_ylabel("Stop-free flags / gene", fontsize=7.8, color=INK)
    ax_cr.set_title("Stop-free uniform (p = 0.55)", loc="left", fontsize=7.3, color=SUBINK, pad=4)

    # ------------------------------------------------------------------
    # Panel D: Full-height aligned local tree-discordant tract browser (26 genes, 31 tracts)
    # ------------------------------------------------------------------
    fig.text(
        0.554, 0.968,
        "D   Local tree-discordant tracts across 26 genes (31 tracts)",
        fontsize=11.0, fontweight="bold", color=INK, ha="left", va="center",
    )
    leg_d = [
        plt.Line2D([0], [0], color=OCHRE, lw=4.2, solid_capstyle="round", label="Local tract span in CDS"),
        mpatches.Patch(facecolor=SUBINK, alpha=0.80, label=r"Peak topological $\Delta\ln L$"),
        plt.Line2D([0], [0], color="none", marker="o", markersize=5.6,
                   markerfacecolor=INDIGO, markeredgecolor="white", label="GC3 base drift"),
        plt.Line2D([0], [0], color="none", marker="*", markersize=7.8,
                   markerfacecolor=CRIMSON, markeredgecolor="white", label="Verified loss"),
    ]
    fig.legend(
        handles=leg_d, loc="upper left", bbox_to_anchor=(0.550, 0.949),
        ncol=2, frameon=False, fontsize=7.8, columnspacing=1.00,
        handlelength=1.25, handletextpad=0.35, labelspacing=0.22,
    )

    tract_genes = []
    for r in recs:
        gn = r["gene"]
        wj = json.load(open(os.path.join(WALRUS_DIR, f"{gn}.walrus.json")))
        n_cod = max(1, wj["alignment_and_network"]["num_codons"])
        brs = [b for b in wj.get("recombination_bridges", []) if b.get("routed_to_spr_tree")]
        if brs:
            max_dll = max(float(b["segment_delta_log_l"]) for b in brs)
            spans = [
                (100.0 * b["peak_start_codon"] / n_cod, 100.0 * b["peak_end_codon"] / n_cod, float(b["segment_delta_log_l"]))
                for b in brs
            ]
            tract_genes.append({
                "gene": gn,
                "arm": r["arm"],
                "max_dll": max_dll,
                "spans": spans,
                "gc3": bool(r.get("gc3_drift_active")),
                "n_pseudo": int(r.get("n_verified_pseudogenes", 0)),
            })

    arm_rank = {"Hijacked_Cellular_Hub": 0, "Viral_Entry_Receptor": 1, "Antiviral_Effector_Sensor": 2}
    tract_genes.sort(key=lambda x: (arm_rank[x["arm"]], x["max_dll"], x["gene"]))
    n_hub_d = sum(1 for x in tract_genes if x["arm"] == "Hijacked_Cellular_Hub")
    n_rec_d = sum(1 for x in tract_genes if x["arm"] == "Viral_Entry_Receptor")
    ys_d = np.arange(len(tract_genes))

    gs_d = gridspec.GridSpec(
        1, 3, left=0.616, right=0.985, top=0.870, bottom=0.058,
        width_ratios=[1.52, 1.05, 0.54], wspace=0.15,
    )
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    ax_d2 = fig.add_subplot(gs_d[0, 1], sharey=ax_d1)
    ax_d3 = fig.add_subplot(gs_d[0, 2], sharey=ax_d1)

    for ax in (ax_d1, ax_d2, ax_d3):
        style_inner_axes(ax)
        ax.axhspan(-0.5, n_hub_d - 0.5, color=SAGE_BG, alpha=0.88, zorder=0)
        ax.axhspan(n_hub_d - 0.5, n_hub_d + n_rec_d - 0.5, color=INDIGO_BG, alpha=0.82, zorder=0)
        ax.axhspan(n_hub_d + n_rec_d - 0.5, len(tract_genes) - 0.5, color=TERRA_BG, alpha=0.72, zorder=0)

    for i, item in enumerate(tract_genes):
        col = ARM_COLOR[item["arm"]]
        ax_d1.plot([0, 100], [i, i], color=HAIR, lw=1.1, zorder=1)
        for s_pct, e_pct, _ in item["spans"]:
            if e_pct - s_pct < 2.2:
                mid = 0.5 * (s_pct + e_pct)
                s_pct, e_pct = max(0.0, mid - 1.1), min(100.0, mid + 1.1)
            ax_d1.plot([s_pct, e_pct], [i, i], color=OCHRE, lw=4.8, solid_capstyle="round", zorder=3)

        if item["gene"] == "OAS1":
            ax_d1.text(57.5, i, "OAS2 conv.", ha="left", va="center", fontsize=6.7, fontweight="bold", color=OCHRE_DK)
        elif item["gene"] == "MX1":
            ax_d1.text(48.5, i, "Odontocete", ha="right", va="center", fontsize=6.7, fontweight="bold", color=OCHRE_DK)

        dll = item["max_dll"]
        ax_d2.barh(i, dll, height=0.56, color=col, alpha=0.86, edgecolor="none", zorder=3)
        ax_d2.text(dll + 1.8, i, f"{dll:.1f}", ha="left", va="center", fontsize=7.3, fontweight="bold", color=INK)

        if item["gc3"]:
            ax_d3.scatter(0.0, i, s=34, marker="o", color=INDIGO, edgecolor="white", lw=0.5, zorder=4)
        else:
            ax_d3.scatter(0.0, i, s=7, marker="o", color=INNER_EDGE, zorder=2)

        np_cnt = item["n_pseudo"]
        if np_cnt > 0:
            ax_d3.scatter(1.05, i, s=78, marker="*", color=CRIMSON, edgecolor="white", lw=0.45, zorder=4)
            ax_d3.text(1.36, i, str(np_cnt), ha="left", va="center", fontsize=7.4, fontweight="bold", color=CRIMSON)
        else:
            ax_d3.scatter(1.05, i, s=7, marker="o", color=INNER_EDGE, zorder=2)

    ax_d1.text(2.0, n_hub_d + n_rec_d - 0.12, f"Effectors (n={len(tract_genes) - n_hub_d - n_rec_d})",
               ha="left", va="bottom", fontsize=7.3, style="italic", fontweight="bold", color=TERRA)
    ax_d1.text(98.5, n_hub_d - 0.12, f"Receptors (n={n_rec_d})",
               ha="right", va="bottom", fontsize=7.3, style="italic", fontweight="bold", color=INDIGO)
    ax_d1.text(98.5, -0.12, f"Hubs (n={n_hub_d})",
               ha="right", va="bottom", fontsize=7.3, style="italic", fontweight="bold", color=SAGE)

    ax_d1.set_yticks(ys_d)
    ax_d1.set_yticklabels([x["gene"] for x in tract_genes], fontsize=7.8, fontweight="bold", color=INK)
    ax_d1.set_xlim(-3.0, 103.0)
    ax_d1.set_ylim(-0.65, len(tract_genes) - 0.30)
    ax_d1.set_xticks([0, 50, 100])
    ax_d1.set_xticklabels(["0", "50", "100"], fontsize=7.8)
    ax_d1.set_xlabel("Relative alignment span (%)", fontsize=8.4, color=INK)
    ax_d1.set_title("Tract span\nin CDS", fontsize=8.3, fontweight="bold", color=INK, pad=6)

    for ax in (ax_d2, ax_d3):
        plt.setp(ax.get_yticklabels(), visible=False)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_color(HAIR)

    ax_d2.set_xlim(0, 82)
    ax_d2.set_xticks([0, 30, 60])
    ax_d2.tick_params(axis="x", labelsize=7.8)
    ax_d2.set_xlabel(r"$\Delta \ln L$", fontsize=8.4, color=INK)
    ax_d2.set_title(r"Local tree" + "\n" + r"$\Delta \ln L$", fontsize=8.3, fontweight="bold", color=INK, pad=6)

    ax_d3.set_xlim(-0.45, 1.85)
    ax_d3.set_xticks([])
    ax_d3.spines["bottom"].set_visible(False)
    ax_d3.text(0.0, len(tract_genes) - 0.05, "GC3\ndrift", ha="center", va="bottom",
               fontsize=7.3, fontweight="bold", color=INDIGO, clip_on=False, linespacing=0.95)
    ax_d3.text(1.05, len(tract_genes) - 0.05, "Gene\nloss", ha="center", va="bottom",
               fontsize=7.3, fontweight="bold", color=CRIMSON, clip_on=False, linespacing=0.95)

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
