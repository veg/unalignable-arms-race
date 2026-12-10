#!/usr/bin/env python3
"""
Generate reproducible main-text Table 2 (manuscript/table2_candidates.tex),
full unfiltered S5 Table (manuscript/table_s5_all_contacts.tex), and the
auditable machine-readable catalog (results/remodeled_viral_contacts_53.json)
for all 53 remodeled direct (<= 4.5 A) human-viral contacts across 74 PDBs.
"""

import json
import os
import sys
from collections import Counter

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from synthesize_full_study import (
    compute_pos_simes_q,
    compute_rate_2test_q,
    map_msa_to_human,
    read_fasta_dict,
)

MASTER_JSON = os.path.join(ROOT, "results", "option_a_80gene_master_synthesis.json")
GT_JSON = os.path.join(ROOT, "data", "ground_truth", "option_a_ground_truth.json")
WALRUS_DIR = os.path.join(ROOT, "results", "walrus")
PRIME_DIR = os.path.join(ROOT, "results", "prime")

OUT_JSON = os.path.join(ROOT, "results", "remodeled_viral_contacts_53.json")
OUT_TAB2 = os.path.join(ROOT, "manuscript", "table2_candidates.tex")
OUT_TABS5 = os.path.join(ROOT, "manuscript", "table_s5_all_contacts.tex")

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

PROPS = [
    ("Isoelectric_Point_pI", "pI"),
    ("AlphaHelix_Propensity_ChouFasman", "Helix"),
    ("BetaSheet_Propensity_ChouFasman", "Sheet"),
    ("Volume_Angstrom3", "Vol"),
    ("Hydrophobicity_KyteDoolittle", "Hydro"),
]

PARTNER_SHORT = {
    "ACE2": "SARS-CoV-2 RBD",
    "APOBEC3H": "HIV-1 Vif",
    "CD4": "HIV-1 gp120",
    "CD46": "Adenovirus 11",
    "CD55": "Coxsackievirus B3",
    "CGAS": "Foreign dsDNA",
    "CR2": "EBV gp350",
    "DHX58": "Viral dsRNA",
    "F11R": "Orthoreovirus 1",
    "IFIT1": "Cap-0 viral RNA",
    "IRF3": "Rotavirus A NSP1",
    "KIAA0319L": "AAV2 capsid",
    "NPC1": "Ebola GP",
    "OAS1": "Viral dsRNA",
    "RIGI": "5'-ppp dsRNA",
    "SCARB2": "Enterovirus A71",
    "SLC10A1": "HBV preS1",
    "STAT1": "Vaccinia virus",
    "STAT2": "Dengue virus 2",
    "TP53": "HPV-16 E6",
    "TRIM25": "Influenza A NS1",
    "XRCC5": "Vaccinia virus",
}

# Pre-established biochemical/zoonotic literature controls at <= 4.5 A
LITERATURE_CONTROLS = {
    ("ACE2", 24), ("ACE2", 38), ("ACE2", 41), ("ACE2", 79), ("ACE2", 83), ("ACE2", 354),
    ("APOBEC3H", 90), ("APOBEC3H", 117),
    ("SLC10A1", 84),
    ("NPC1", 421), ("NPC1", 504),
    ("SCARB2", 154), ("SCARB2", 155),
    ("TP53", 129),
}

# Curated 18 novel candidates for main-text Table 2 across 3 functional classes
TABLE2_ORDER = [
    # Entry receptors (9)
    ("KIAA0319L", 406),
    ("CD55", 136),
    ("CD55", 102),
    ("CD55", 148),
    ("CD46", 69),
    ("CD46", 76),
    ("CD4", 85),
    ("CD4", 77),
    ("CR2", 53),
    # Innate antiviral sensors & effectors (6)
    ("OAS1", 47),
    ("OAS1", 35),
    ("OAS1", 203),
    ("IRF3", 267),
    ("TRIM25", 211),
    ("CGAS", 217),
    # Hijacked nuclear-repair machinery (3)
    ("XRCC5", 246),
    ("XRCC5", 260),
    ("XRCC5", 399),
]


def fmt_p(val):
    if val is None:
        return "--"
    if val >= 0.01:
        return f"{val:.3f}"
    if val >= 0.001:
        return f"{val:.4f}"
    s = f"{val:.1e}"
    mant, exp = s.split("e")
    return f"${mant}\\times 10^{{{int(exp)}}}$"


def fmt_p_plain(val):
    if val is None or val > 0.10:
        return "--"
    if val >= 0.001:
        return f"{val:.4f}"
    s = f"{val:.1e}"
    mant, exp = s.split("e")
    return f"${mant}\\times 10^{{{int(exp)}}}$"


def main():
    master = json.load(open(MASTER_JSON))
    gt = json.load(open(GT_JSON))

    hits = []
    for r in master["genes"]:
        if not r["has_pdb"]:
            continue
        gn = r["gene"]
        wj = json.load(open(os.path.join(WALRUS_DIR, f"{gn}.walrus.json")))
        pj = json.load(open(os.path.join(PRIME_DIR, f"{gn}.prime.json")))
        fa_path = os.path.join(WALRUS_DIR, f"{gn}.walrus.msa.fa")
        msa = map_msa_to_human(fa_path)
        col_to_h = msa[2]
        seqs = read_fasta_dict(fa_path)
        hs_seq = next(v for k, v in seqs.items() if "Homo_sapiens" in k)

        qw = compute_pos_simes_q(wj)
        qr = compute_rate_2test_q(wj)
        contacts = set(gt[gn].get("contact_4p5A_1idx", []))
        psums = gt[gn].get("pdb_summaries", [])
        pdb_id = psums[0]["pdb_id"] if psums else "?"

        sp_map = {}
        sd = pj["site_results"]["data"]
        for idx in range(pj["site_results"]["row_count"]):
            si = sd["site"][idx]
            if (sd["omnibus_q_value"][idx] or 1.0) <= 0.10:
                chg = []
                for pf, ps in PROPS:
                    ap = sd[f"adj_p_{pf}"][idx]
                    cl = sd[f"class_{pf}"][idx]
                    if ap is not None and ap <= 0.10 and cl == "Changing":
                        chg.append((ps, float(ap)))
                if chg:
                    sp_map[si] = sorted(chg, key=lambda x: x[1])

        for i, s in enumerate(wj["site_atlas"]):
            si = s["site"]
            hpos = col_to_h.get(si)
            if hpos not in contacts:
                continue
            is_rate = bool(qr[i] <= 0.10)
            is_wal = bool(qw[i] <= 0.10)
            is_sp = si in sp_map
            if not (is_rate or is_wal or is_sp):
                continue

            if is_rate:
                mode = "Rate acceleration"
                mode_short = "Rate"
            elif is_wal:
                mode = "WALRUS toggle"
                mode_short = "Toggle"
            else:
                mode = "S-PRIME shift"
                mode_short = "S-PRIME"

            c0 = si - 1
            haa = CODON_AA.get(hs_seq[3 * c0:3 * c0 + 3].upper(), "?")
            cnt = Counter()
            for seq in seqs.values():
                cod = seq[3 * c0:3 * c0 + 3].upper()
                if cod in CODON_AA and CODON_AA[cod] != "*":
                    cnt[CODON_AA[cod]] += 1
            states = "/".join(f"{aa}({n})" for aa, n in cnt.most_common(3))

            sp_list = sp_map.get(si, [])
            sp_top_prop = sp_list[0][0] if sp_list else None
            sp_top_p = sp_list[0][1] if sp_list else None

            status = "Control" if (gn, hpos) in LITERATURE_CONTROLS else "Candidate"
            hits.append({
                "arm": r["arm"],
                "gene": gn,
                "pdb_id": pdb_id,
                "partner": PARTNER_SHORT[gn],
                "human_pos": int(hpos),
                "site_label": f"{haa}{hpos}",
                "status": status,
                "mode": mode,
                "mode_short": mode_short,
                "rate_q": float(qr[i]),
                "walrus_q": float(qw[i]),
                "sprime_prop": sp_top_prop,
                "sprime_adj_p": sp_top_p,
                "sprime_all": [{"property": p, "adj_p": v} for p, v in sp_list],
                "mammalian_states": states,
            })

    assert len(hits) == 53, f"Expected 53 hits, got {len(hits)}"
    mode_counts = Counter(h["mode_short"] for h in hits)
    assert mode_counts["Rate"] == 9 and mode_counts["Toggle"] == 27 and mode_counts["S-PRIME"] == 17, mode_counts

    with open(OUT_JSON, "w") as fh:
        json.dump(
            {
                "total_contacts": len(hits),
                "n_genes": len({h["gene"] for h in hits}),
                "by_mode": dict(mode_counts),
                "by_status": dict(Counter(h["status"] for h in hits)),
                "contacts": sorted(hits, key=lambda x: (x["arm"], x["gene"], x["human_pos"])),
            },
            fh,
            indent=2,
        )

    hit_by_key = {(h["gene"], h["human_pos"]): h for h in hits}

    # ------------------------------------------------------------------
    # Write main-text Table 2 (manuscript/table2_candidates.tex)
    # ------------------------------------------------------------------
    groups = [
        ("Viral entry receptors", [k for k in TABLE2_ORDER if hit_by_key[k]["arm"] == "Viral_Entry_Receptor"]),
        ("Innate antiviral sensors and effectors", [k for k in TABLE2_ORDER if hit_by_key[k]["arm"] == "Antiviral_Effector_Sensor"]),
        ("Hijacked nuclear-repair machinery", [k for k in TABLE2_ORDER if hit_by_key[k]["arm"] == "Hijacked_Cellular_Hub"]),
    ]

    lines_t2 = [
        r"\begin{table}[htbp]",
        r"\centering",
        r"\caption{\textbf{Selected newly nominated direct viral-contact candidates across mammalian host--virus interfaces ($\le 4.5$\,\AA).} Residues shown are direct viral heavy-atom contacts detected by WALRUS two-state toggling, strict \texttt{S-PRIME} physicochemical shifts, or repeat-resolved homology (\textit{CR2} \texttt{G53}). Columns report two-test rate acceleration $q$, three-test WALRUS $q$, strict \texttt{S-PRIME} property shift with Holm-adjusted $p_{\mathrm{adj}}$, and top mammalian residues; the full unfiltered catalog of all $53$ remodeled contacts appears in S5~Table.}",
        r"\label{tab:candidates}",
        r"\scriptsize",
        r"\setlength{\tabcolsep}{2.2pt}",
        r"\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}l l l l r r l l@{}}",
        r"\toprule",
        r"Gene & Partner (PDB) & Site & Mode & Rate $q$ & WALRUS $q$ & S-PRIME ($p_{\mathrm{adj}}$) & Top states \\",
    ]
    for gname, keys in groups:
        lines_t2.append(r"\midrule")
        lines_t2.append(rf"\multicolumn{{8}}{{@{{}}l}}{{\textbf{{{gname}}}}} \\")
        for key in keys:
            h = hit_by_key[key]
            sp_str = f"{h['sprime_prop']} ({fmt_p(h['sprime_adj_p'])})" if h["sprime_prop"] else "--"
            rq_str = fmt_p(h["rate_q"]) if h["rate_q"] < 1.0 else "1.000"
            wq_str = fmt_p(h["walrus_q"]) if h["walrus_q"] < 1.0 else "1.000"
            lines_t2.append(
                rf"\textit{{{h['gene']}}} & {h['partner']} ({h['pdb_id']}) & \texttt{{{h['site_label']}}} & "
                rf"{h['mode']} & {rq_str} & {wq_str} & {sp_str} & \texttt{{{h['mammalian_states']}}} \\"
            )
    lines_t2.extend([
        r"\bottomrule",
        r"\end{tabular*}",
        r"\end{table}",
    ])
    with open(OUT_TAB2, "w") as fh:
        fh.write("\n".join(lines_t2) + "\n")

    # ------------------------------------------------------------------
    # Write S5 Table (manuscript/table_s5_all_contacts.tex)
    # ------------------------------------------------------------------
    audit_path = os.path.join(ROOT, "results", "bars_v4_statistical_audit.json")
    audit_rows = {}
    if os.path.exists(audit_path):
        for ar in json.load(open(audit_path))["contact_53_rows"]:
            audit_rows[(ar["gene"], ar["human_pos"])] = ar

    arm_order = {"Antiviral_Effector_Sensor": 0, "Viral_Entry_Receptor": 1, "Hijacked_Cellular_Hub": 2}
    arm_short = {
        "Antiviral_Effector_Sensor": "Eff.",
        "Viral_Entry_Receptor": "Rec.",
        "Hijacked_Cellular_Hub": "Hub",
    }
    sorted_all = sorted(hits, key=lambda x: (arm_order[x["arm"]], x["gene"], x["human_pos"]))

    lines_s5 = [
        r"\begingroup",
        r"\tiny",
        r"\setlength{\tabcolsep}{1.7pt}",
        r"\begin{longtable}{@{}l l l l l l r r r r l l@{}}",
        r"\caption{Complete unfiltered catalog of all $53$ remodeled direct viral-contact residues ($\le 4.5$\,\AA) across $22$ host--virus complexes ($9$ rate-accelerated, $27$ WALRUS toggling, and $17$ strict \texttt{S-PRIME} shifts). Columns report Status (literature Control or newly nominated Candidate), primary Call mode, raw unshrunk positive-selection rate $p_{\mathrm{rate}}$ ($\min[p_{\mathrm{FEL}}, p_{\mathrm{MEME}}]$), two-test rate $q$, three-test WALRUS $q$, Grantham distance $D$ between top-2 mammalian residues, strict \texttt{S-PRIME} property shift with Holm $p_{\mathrm{adj}}$ (and omnibus $q$), and top mammalian states.} \label{tab:s5_all_contacts} \\",
        r"\toprule",
        r"Arm & Gene & Partner (PDB) & Site & Status & Call & Raw $p$ & Rate $q$ & WALRUS $q$ & $D$ & S-PRIME ($p_{\mathrm{adj}}$; o-$q$) & Top states \\",
        r"\midrule",
        r"\endfirsthead",
        r"\multicolumn{12}{@{}l}{\textit{S5 Table continued}} \\",
        r"\toprule",
        r"Arm & Gene & Partner (PDB) & Site & Status & Call & Raw $p$ & Rate $q$ & WALRUS $q$ & $D$ & S-PRIME ($p_{\mathrm{adj}}$; o-$q$) & Top states \\",
        r"\midrule",
        r"\endhead",
        r"\bottomrule",
        r"\endfoot",
    ]
    prev_arm = None
    for h in sorted_all:
        if prev_arm is not None and h["arm"] != prev_arm:
            lines_s5.append(r"\midrule")
        prev_arm = h["arm"]
        ar = audit_rows.get((h["gene"], h["human_pos"]), {})
        raw_p = ar.get("raw_p_rate")
        gd = ar.get("grantham_d")
        oq = ar.get("sprime_omnibus_q")
        raw_str = fmt_p(raw_p) if (raw_p is not None and raw_p < 1.0) else "1.000"
        d_str = f"{int(round(gd))}" if gd is not None else "--"
        if h["sprime_prop"]:
            oq_str = fmt_p(oq) if (oq is not None and oq < 1.0) else "1.0"
            sp_str = f"{h['sprime_prop']} ({fmt_p(h['sprime_adj_p'])}; {oq_str})"
        else:
            sp_str = "--"
        rq_str = fmt_p(h["rate_q"]) if h["rate_q"] < 1.0 else "1.000"
        wq_str = fmt_p(h["walrus_q"]) if h["walrus_q"] < 1.0 else "1.000"
        lines_s5.append(
            rf"{arm_short[h['arm']]} & \textit{{{h['gene']}}} & {h['partner']} ({h['pdb_id']}) & "
            rf"\texttt{{{h['site_label']}}} & {h['status']} & {h['mode_short']} & "
            rf"{raw_str} & {rq_str} & {wq_str} & {d_str} & {sp_str} & \texttt{{{h['mammalian_states']}}} \\"
        )
    lines_s5.extend([
        r"\end{longtable}",
        r"\endgroup",
    ])
    with open(OUT_TABS5, "w") as fh:
        fh.write("\n".join(lines_s5) + "\n")

    print(f"Generated {OUT_TAB2} ({len(TABLE2_ORDER)} candidates), {OUT_TABS5} ({len(hits)} contacts), and {OUT_JSON}")


if __name__ == "__main__":
    main()
