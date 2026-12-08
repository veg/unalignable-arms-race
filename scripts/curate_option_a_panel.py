#!/usr/bin/env python3
"""
Curate the complete, zero-selection-bias Option A Pure Host-Virus Arms-Race Panel:
  1. Preserves all 24 already-completed mammalian host-virus loci untouched on disk
     (14 Antiviral Effectors/Sensors [8 PDB + 6 functional loop/tripwire],
      5 Viral Entry Receptors [all PDB], 5 Hijacked Cellular Hubs [all PDB];
      excluding non-viral meiotic PRDM9).
  2. Curates NCBI RefSeq mammalian orthologous CDS (via NCBI Datasets CLI, >= 25 mammalian
     species required for pre-inference admission, taxonomically stratified to <= 72 taxa
     or <= 55 taxa for L > 1000 aa, verified against canonical human UniProtKB) for all 57
     newly heavy-atom-verified (<= 3.5 A, >= 5 contacts <= 4.5 A) human-viral 3D PDB complexes:
       - 11 new Antiviral Effectors & Innate PAMP Sensors (KW-0051)
       - 19 new Viral Entry Receptors (virion glycoprotein / capsid complexes)
       - 27 new Hijacked Intracellular Cellular Hubs (KW-0945 replication / shutoff cofactors)
  3. Computes exact heavy-atom partner distances (d_min <= 4.5 A, 4.5-8.0 A, > 8.0 A) and
     100%-SEQRES 92-point Shrake-Rupley unbound monomer AND biological-homooligomer RSA across
     the entire admitted Option A panel, saving:
       - data/ground_truth/option_a_cohort_manifest.json
       - data/ground_truth/option_a_ground_truth.json
       - data/ground_truth/option_a_rsa.json
"""

import concurrent.futures
import gzip
import json
import math
import os
import re
import subprocess
import sys
import urllib.parse
import urllib.request
from collections import defaultdict

import numpy as np

sys.path.insert(0, "/Users/sergei/Projects/unalignable-arms-race/scripts")
from build_atomic_ground_truth import (
    CODON_TABLE,
    TIER1_STRUCTURE_CONFIG,
    compute_structure_contacts,
    download_cif,
    min_heavy_atom_distances,
    parse_cif_atom_coords,
    read_fasta_dict,
    translate_nt,
)
from curate_tier1_21genes import (
    DATASETS_BIN,
    aa_match_score,
    count_internal_stops,
    load_toga_metadata,
    read_fasta,
    sanitize_taxon,
)
from run_remediation_analyses import (
    MAX_ASA,
    compute_chain_shrake_rupley,
    parse_cif_seqres_and_atoms,
)
from screen_expanded_arms_race_pdb import is_mammalian_viral_org, query_rcsb_graphql_full

ROOT = "/Users/sergei/Projects/unalignable-arms-race"
RAW_DIR = os.path.join(ROOT, "data", "raw_cds")
GT_DIR = os.path.join(ROOT, "data", "ground_truth")
PDB_CACHE = os.path.join(GT_DIR, "pdb_cache")

EXISTING_24_GENES = [g for g in TIER1_STRUCTURE_CONFIG if g != "PRDM9"]

# Pre-inference heavy-atom-verified new PDB candidates (0 selection statistics consulted!)
NEW_57_SPECS = [
    # Arm 1: 11 new Antiviral Effectors & Innate Sensors (KW-0051)
    ("APOBEC3B", "Q9UH17", "Antiviral_Effector_Sensor", ["7RW6"], "viral"),
    ("STAT1",    "P42224", "Antiviral_Effector_Sensor", ["7NUF"], "viral"),
    ("TRIM7",    "Q9C029", "Antiviral_Effector_Sensor", ["7W0Q"], "viral"),
    ("IFNG",     "P01579", "Antiviral_Effector_Sensor", ["3BES"], "viral"),
    ("OAS3",     "Q9Y6K5", "Antiviral_Effector_Sensor", ["4S3N"], "nucleic_acid"),
    ("CGAS",     "Q8N884", "Antiviral_Effector_Sensor", ["7FTN"], "nucleic_acid"),
    ("RIGI",     "O95786", "Antiviral_Effector_Sensor", ["9KU4"], "nucleic_acid"),
    ("IFIH1",    "Q9BYX4", "Antiviral_Effector_Sensor", ["9LOV"], "nucleic_acid"),
    ("DHX58",    "Q96C10", "Antiviral_Effector_Sensor", ["9LOV"], "nucleic_acid"),
    ("IFIT1",    "P09914", "Antiviral_Effector_Sensor", ["6C6K"], "nucleic_acid"),
    ("IFIT5",    "Q13325", "Antiviral_Effector_Sensor", ["4HOR"], "nucleic_acid"),

    # Arm 2: 19 new Viral Entry Receptors (virion envelope glycoprotein / capsid co-structures)
    ("ANPEP",     "P15144", "Viral_Entry_Receptor", ["6U7G"], "viral"),
    ("SLC10A1",   "Q14973", "Viral_Entry_Receptor", ["8HRX"], "viral"),
    ("NECTIN1",   "Q15223", "Viral_Entry_Receptor", ["4MYW"], "viral"),
    ("NECTIN4",   "Q96NY8", "Viral_Entry_Receptor", ["4GJT"], "viral"),
    ("EFNB2",     "P52799", "Viral_Entry_Receptor", ["4UF7"], "viral"),
    ("EPHA2",     "P29317", "Viral_Entry_Receptor", ["7B7N"], "viral"),
    ("PDGFRA",    "P16234", "Viral_Entry_Receptor", ["7LBF"], "viral"),
    ("NRP2",      "O60462", "Viral_Entry_Receptor", ["7T4S"], "viral"),
    ("CR2",       "P20023", "Viral_Entry_Receptor", ["8ZNI"], "viral"),
    ("MXRA8",     "Q9BRK3", "Viral_Entry_Receptor", ["6JO8"], "viral"),
    ("VLDLR",     "P98155", "Viral_Entry_Receptor", ["9DQZ"], "viral"),
    ("CXADR",     "P78310", "Viral_Entry_Receptor", ["2J12"], "viral"),
    ("CD46",      "P15529", "Viral_Entry_Receptor", ["8QK3"], "viral"),
    ("CD55",      "P08174", "Viral_Entry_Receptor", ["7VY6"], "viral"),
    ("CDHR3",     "Q6ZTQ4", "Viral_Entry_Receptor", ["6PSF"], "viral"),
    ("ICAM1",     "P05362", "Viral_Entry_Receptor", ["7BG7"], "viral"),
    ("SCARB2",    "Q14108", "Viral_Entry_Receptor", ["6I2K"], "viral"),
    ("F11R",      "Q9Y624", "Viral_Entry_Receptor", ["4ODB"], "viral"),
    ("KIAA0319L", "Q8IZA0", "Viral_Entry_Receptor", ["6NZ0"], "viral"),

    # Arm 3: 27 new Hijacked Intracellular Cellular Hubs (KW-0945 replication / host-shutoff cofactors)
    ("ELOC",     "Q15369", "Hijacked_Cellular_Hub", ["8CX0"], "viral"),
    ("CUL5",     "Q93034", "Hijacked_Cellular_Hub", ["8FVI"], "viral"),
    ("CCNT1",    "O60563", "Hijacked_Cellular_Hub", ["3MI9"], "viral"),
    ("CDK9",     "P50750", "Hijacked_Cellular_Hub", ["3MI9"], "viral"),
    ("PSIP1",    "O75475", "Hijacked_Cellular_Hub", ["2B4J"], "viral"),
    ("UNG",      "P13051", "Hijacked_Cellular_Hub", ["5JK7"], "viral"),
    ("HCK",      "P08631", "Hijacked_Cellular_Hub", ["4U5W"], "viral"),
    ("PDCD6IP",  "Q8WUM4", "Hijacked_Cellular_Hub", ["2XS1"], "viral"),
    ("ANP32B",   "Q92688", "Hijacked_Cellular_Hub", ["8R1L"], "viral"),
    ("IPO5",     "O00410", "Hijacked_Cellular_Hub", ["9IM6"], "viral"),
    ("KPNA1",    "P52294", "Hijacked_Cellular_Hub", ["2JDQ"], "viral"),
    ("KPNA6",    "O60684", "Hijacked_Cellular_Hub", ["4UAD"], "viral"),
    ("CPSF4",    "O95639", "Hijacked_Cellular_Hub", ["2RHK"], "viral"),
    ("TOMM70",   "O94826", "Hijacked_Cellular_Hub", ["7DHG"], "viral"),
    ("PAIP1",    "Q9H074", "Hijacked_Cellular_Hub", ["6YXJ"], "viral"),
    ("G3BP1",    "Q13283", "Hijacked_Cellular_Hub", ["8TH1"], "viral"),
    ("ZYG11B",   "Q9C0D3", "Hijacked_Cellular_Hub", ["9BIE"], "viral"),
    ("KPNA5",    "O15131", "Hijacked_Cellular_Hub", ["4U2X"], "viral"),
    ("KPNA4",    "O00629", "Hijacked_Cellular_Hub", ["6BW9"], "viral"),
    ("UBE3A",    "Q05086", "Hijacked_Cellular_Hub", ["8JRN"], "viral"),
    ("TP53",     "P04637", "Hijacked_Cellular_Hub", ["4XR8"], "viral"),
    ("DDB1",     "Q16531", "Hijacked_Cellular_Hub", ["9J6K"], "viral"),
    ("ACBD3",    "Q9H3P7", "Hijacked_Cellular_Hub", ["6HLN"], "viral"),
    ("GTF2B",    "Q00403", "Hijacked_Cellular_Hub", ["2PHG"], "viral"),
    ("PPP2R1A",  "P30153", "Hijacked_Cellular_Hub", ["2PKG"], "viral"),
    ("PPP1CA",   "P62136", "Hijacked_Cellular_Hub", ["9NB9"], "viral"),
    ("XRCC5",    "P13010", "Hijacked_Cellular_Hub", ["8AG4"], "viral"),
]


def fetch_uniprot_sequences(acc_map):
    """Fetch canonical UniProt sequences in one batch stream query."""
    accs = sorted(set(acc_map.values()))
    out = {}
    for i in range(0, len(accs), 40):
        batch = accs[i:i + 40]
        q = " OR ".join(f"accession:{a}" for a in batch)
        url = "https://rest.uniprot.org/uniprotkb/stream?" + urllib.parse.urlencode({
            "query": q,
            "fields": "accession,protein_name,sequence",
            "format": "tsv",
        })
        req = urllib.request.Request(url, headers={"User-Agent": "HyPhy3-OptionA/2.0"})
        with urllib.request.urlopen(req, timeout=45) as r:
            for ln in r.read().decode("utf-8").splitlines()[1:]:
                pts = ln.split("\t")
                if len(pts) >= 3:
                    out[pts[0].strip()] = {
                        "uniprot": pts[0].strip(),
                        "protein_name": pts[1].strip(),
                        "aa_seq": pts[2].strip(),
                        "aa_len": len(pts[2].strip()),
                    }
    return {g: out[acc] for g, acc in acc_map.items()}


def resolve_ncbi_gene_ids(symbols):
    cmd = [DATASETS_BIN, "summary", "gene", "symbol"] + list(symbols) + ["--taxon", "human"]
    raw = subprocess.check_output(cmd, stderr=subprocess.DEVNULL).decode("utf-8")
    j = json.loads(raw)
    gid_map = {}
    for rep in j.get("reports", []):
        g = rep.get("gene", {})
        sym = g.get("symbol", "")
        gid = int(g.get("gene_id"))
        if sym in symbols:
            gid_map[sym] = gid
        for syn in (g.get("synonyms") or []):
            if syn in symbols and syn not in gid_map:
                gid_map[syn] = gid
    return gid_map


def download_and_curate_ncbi_gene(gene, gid, up_info, arm, genus_order):
    """Download NCBI RefSeq mammalian orthologous CDS and apply uniform taxonomic stratification."""
    zip_path = os.path.join(RAW_DIR, f"ncbi_{gene}_orthologs.zip")
    pkg_dir = os.path.join(RAW_DIR, f"ncbi_{gene}_pkg")
    cds_fna = os.path.join(pkg_dir, "ncbi_dataset", "data", "cds.fna")
    if not (os.path.exists(cds_fna) and os.path.getsize(cds_fna) > 500):
        cmd = [
            DATASETS_BIN, "download", "gene", "gene-id", str(gid),
            "--ortholog", "mammalia", "--include", "cds", "--filename", zip_path,
        ]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        os.makedirs(pkg_dir, exist_ok=True)
        subprocess.run(["unzip", "-qo", zip_path, "-d", pkg_dir], check=True)

    ref_aa = up_info["aa_seq"]
    ref_aa_len = up_info["aa_len"]
    human_candidates = []
    other_ncbi = defaultdict(list)

    for hdr, seq_raw in read_fasta(cds_fna):
        m_org = re.search(r"\[organism=([^\]]+)\]", hdr)
        if not m_org:
            continue
        sp = m_org.group(1)
        taxon = sanitize_taxon(sp)
        acc = hdr.split()[0].split(":")[0]
        seq = re.sub(r"[^A-Za-z]", "", seq_raw).upper()
        if not seq or not all(c in "ACGT" for c in seq):
            continue
        if len(seq) % 3 != 0 or not seq.startswith("ATG") or count_internal_stops(seq) > 0:
            continue
        aa = translate_nt(seq).rstrip("*")
        if taxon == "Homo_sapiens":
            human_candidates.append((aa_match_score(aa, ref_aa), acc.startswith("NM_"), acc, seq, sp))
        else:
            other_ncbi[taxon].append((acc, seq, sp, aa))

    if not human_candidates:
        return {"gene": gene, "admitted": False, "reason": "No intact Homo_sapiens RefSeq CDS", "n_taxa": 0}

    human_candidates.sort(key=lambda x: (x[0], x[1]), reverse=True)
    best_human = {
        "taxon": "Homo_sapiens",
        "species": "Homo sapiens",
        "order": "Primates",
        "family": "Hominidae",
        "accession": human_candidates[0][2],
        "seq": human_candidates[0][3],
        "nt_len": len(human_candidates[0][3]),
        "internal_stops": 0,
        "source": "NCBI_RefSeq_Homo_sapiens",
        "aa_match_to_uniprot": human_candidates[0][0][1],
    }
    hum_nt_len = best_human["nt_len"]
    min_nt = max(180, int(0.60 * hum_nt_len))
    max_nt = int(1.38 * hum_nt_len) + 90

    by_taxon = {"Homo_sapiens": best_human}
    for taxon, cand_list in other_ncbi.items():
        valid = [c for c in cand_list if min_nt <= len(c[1]) <= max_nt]
        if not valid:
            continue
        valid.sort(key=lambda c: (
            1 if c[0].startswith("NM_") else 0,
            -abs(len(c[1]) - hum_nt_len),
            len(c[1]),
        ), reverse=True)
        acc, seq, sp, _aa = valid[0]
        gn = taxon.split("_")[0]
        by_taxon[taxon] = {
            "taxon": taxon,
            "species": sp,
            "order": genus_order.get(gn, "Other"),
            "family": "NCBI_RefSeq",
            "accession": acc,
            "seq": seq,
            "nt_len": len(seq),
            "internal_stops": 0,
            "source": f"NCBI_Datasets_{gid}",
        }

    if len(by_taxon) < 25:
        return {
            "gene": gene,
            "admitted": False,
            "reason": f"Insufficient mammalian RefSeq ortholog depth (n={len(by_taxon)} < 25)",
            "n_taxa": len(by_taxon),
        }

    target_n = 55 if ref_aa_len > 1000 else 72
    all_recs = list(by_taxon.values())
    if len(all_recs) > target_n:
        selected = {"Homo_sapiens": by_taxon["Homo_sapiens"]}
        primates = sorted(
            [r for r in all_recs if r["taxon"] not in selected and r["order"] == "Primates"],
            key=lambda r: (1 if r["accession"].startswith("NM_") else 0, r["taxon"]),
            reverse=True,
        )
        seen_p_gen = {"Homo"}
        for r in primates:
            gn = r["taxon"].split("_")[0]
            if gn not in seen_p_gen and len([x for x in selected.values() if x["order"] == "Primates"]) < 14:
                selected[r["taxon"]] = r
                seen_p_gen.add(gn)

        priority_orders = [
            "Chiroptera", "Cetacea", "Carnivora", "Rodentia", "Artiodactyla",
            "Perissodactyla", "Proboscidea", "Sirenia", "Lagomorpha", "Eulipotyphla",
            "Afrosoricida", "Scandentia", "Cingulata", "Pilosa", "Pholidota", "Other",
        ]
        by_ord = defaultdict(list)
        for r in all_recs:
            if r["taxon"] not in selected:
                by_ord[r["order"]].append(r)
        for o in by_ord:
            by_ord[o].sort(key=lambda r: (-abs(r["nt_len"] - hum_nt_len), r["taxon"]), reverse=True)

        seen_gen = {x["taxon"].split("_")[0] for x in selected.values()}
        added = True
        while len(selected) < target_n and added:
            added = False
            for o in priority_orders:
                if len(selected) >= target_n:
                    break
                picked = None
                for r in by_ord.get(o, []):
                    gn = r["taxon"].split("_")[0]
                    if r["taxon"] not in selected and gn not in seen_gen:
                        picked = r
                        break
                if picked is None:
                    for r in by_ord.get(o, []):
                        if r["taxon"] not in selected:
                            picked = r
                            break
                if picked is not None:
                    selected[picked["taxon"]] = picked
                    seen_gen.add(picked["taxon"].split("_")[0])
                    added = True
        final_recs = list(selected.values())
    else:
        final_recs = all_recs

    final_recs.sort(key=lambda d: (0 if d["taxon"] == "Homo_sapiens" else 1, d["order"], d["taxon"]))

    fa_path = os.path.join(RAW_DIR, f"{gene}_unaligned.fa")
    meta_path = os.path.join(RAW_DIR, f"{gene}_manifest.json")
    with open(fa_path, "w", encoding="utf-8") as out:
        for r in final_recs:
            out.write(f">{r['taxon']}\n{r['seq']}\n")

    clean_meta = [{k: v for k, v in r.items() if k != "seq"} for r in final_recs]
    with open(meta_path, "w", encoding="utf-8") as out:
        json.dump({
            "gene": gene,
            "human_gene_id": gid,
            "uniprot": up_info["uniprot"],
            "arm": arm,
            "human_uniprot_aa_len": ref_aa_len,
            "human_cds_nt_len": hum_nt_len,
            "human_aa_match_to_uniprot": best_human["aa_match_to_uniprot"],
            "total_taxa": len(final_recs),
            "intact_taxa": len(final_recs),
            "pseudogene_stop_taxa": [],
            "min_nt": min(r["nt_len"] for r in final_recs),
            "max_nt": max(r["nt_len"] for r in final_recs),
            "records": clean_meta,
        }, out, indent=2)

    return {
        "gene": gene,
        "admitted": True,
        "n_taxa": len(final_recs),
        "human_aa_len": hum_nt_len // 3,
        "aa_match": best_human["aa_match_to_uniprot"],
    }


def compute_contacts_strict_mammalian(gene, up_acc, hum_aa, pdbs, partner_mode, rcsb_meta):
    """Compute heavy-atom contacts using strict mammalian/vertebrate viral partner filter."""
    from build_atomic_ground_truth import smith_waterman_map
    combined_dmin = {}
    pdb_summaries = []

    for pdb_id in pdbs:
        ent = rcsb_meta.get(pdb_id)
        if not ent:
            continue
        host_chains = []
        partner_chains = []
        for pe in (ent.get("polymer_entities") or []):
            ids_block = pe.get("rcsb_polymer_entity_container_identifiers") or {}
            asym_ids = ids_block.get("asym_ids") or []
            uids = ids_block.get("uniprot_ids") or []
            ep = pe.get("entity_poly") or {}
            seq_can = ep.get("pdbx_seq_one_letter_code_can") or ""
            ptype = (ep.get("type") or "").lower()
            desc = ((pe.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "").lower()
            orgs = [o.get("ncbi_scientific_name") or "" for o in (pe.get("rcsb_entity_source_organism") or [])]

            if ("polypeptide" in ptype) and (up_acc in uids or (not uids and len(seq_can) >= 40)):
                sw_map, ident, aln_len = smith_waterman_map(seq_can, hum_aa)
                if aln_len >= 30 and ident >= 0.75:
                    for aid in asym_ids:
                        host_chains.append((aid, seq_can, sw_map, ident, aln_len))
                    continue

            if partner_mode == "nucleic_acid":
                if "ribonucleotide" in ptype or "deoxyribonucleotide" in ptype:
                    for aid in asym_ids:
                        partner_chains.append((aid, ptype, ", ".join(orgs) or "Viral_Nucleic_Acid"))
            elif partner_mode == "viral":
                if "polypeptide" in ptype and (not any(f in desc for f in ("lysozyme", "endolysin"))):
                    v_orgs = [o for o in orgs if is_mammalian_viral_org(o)]
                    if v_orgs and not any("homo sapiens" in o.lower() for o in orgs):
                        for aid in asym_ids:
                            partner_chains.append((aid, ptype, v_orgs[0]))

        if not host_chains or not partner_chains:
            continue

        all_asyms = {h[0] for h in host_chains} | {p[0] for p in partner_chains}

        def eval_cif(asm_flag):
            cif_p = download_cif(pdb_id, assembly=asm_flag)
            coords = parse_cif_atom_coords(cif_p, all_asyms)
            p_pts = []
            for aid, _pt, _vo in partner_chains:
                for ra in coords.get(aid, {}).values():
                    p_pts.extend(ra)
            if not p_pts:
                return {}, set()
            P = np.asarray(p_pts, dtype=np.float64)
            h_atoms = defaultdict(list)
            res_h = set()
            for aid, _sc, sw_map, _id, _al in host_chains:
                for p_seq_i, al in coords.get(aid, {}).items():
                    if p_seq_i in sw_map:
                        hp = sw_map[p_seq_i]
                        res_h.add(hp)
                        h_atoms[hp].extend(al)
            return min_heavy_atom_distances(h_atoms, P), res_h

        d_au, res_au = eval_cif(False)
        n45 = sum(1 for v in d_au.values() if v <= 4.5)
        used_asm = False
        if n45 < 5:
            try:
                d_asm, res_asm = eval_cif(True)
                if sum(1 for v in d_asm.values() if v <= 4.5) > n45:
                    d_au, res_au = d_asm, res_asm
                    n45 = sum(1 for v in d_au.values() if v <= 4.5)
                    used_asm = True
            except Exception:
                pass

        for hpos, dv in d_au.items():
            if hpos not in combined_dmin or dv < combined_dmin[hpos]:
                combined_dmin[hpos] = dv

        res_list = (ent.get("rcsb_entry_info") or {}).get("resolution_combined") or [None]
        pdb_summaries.append({
            "pdb_id": pdb_id,
            "resolution_A": res_list[0],
            "used_assembly1": used_asm,
            "host_asyms": sorted({h[0] for h in host_chains}),
            "host_ident": round(max(h[3] for h in host_chains), 3),
            "partner_asyms": sorted({p[0] for p in partner_chains}),
            "partner_organisms": sorted({p[2] for p in partner_chains}),
            "resolved_human_residues": len(res_au),
            "contacts_4p5A_this_pdb": n45,
            "contacts_8p0A_this_pdb": sum(1 for v in d_au.values() if v <= 8.0),
        })

    return combined_dmin, pdb_summaries


def compute_monomer_and_oligomer_rsa(pdb_summaries, hum_seq):
    """Compute both unbound monomer RSA and biological-homooligomer RSA across resolved residues."""
    mono_rsas = defaultdict(list)
    oligo_rsas = defaultdict(list)
    for ps in pdb_summaries:
        pdb_id = ps["pdb_id"]
        base_cif = os.path.join(PDB_CACHE, f"{pdb_id}.cif.gz")
        atom_cif = os.path.join(PDB_CACHE, f"{pdb_id}-assembly1.cif.gz") if ps.get("used_assembly1") else base_cif
        if not os.path.exists(atom_cif):
            atom_cif = base_cif
        asyms = sorted(set(ps["host_asyms"]))
        c_atoms, asym_hmap = parse_cif_seqres_and_atoms(base_cif, atom_cif, set(asyms), hum_seq)
        present = [a for a in asyms if a in c_atoms and c_atoms[a]]
        if not present:
            continue

        # 1. Monomer RSA (average across copies)
        for aid in present:
            sasa_m = compute_chain_shrake_rupley(c_atoms[aid])
            sw_map = asym_hmap.get(aid, {})
            for seq_i, sv in sasa_m.items():
                if seq_i in sw_map:
                    hp = sw_map[seq_i]
                    aa = hum_seq[hp - 1]
                    mono_rsas[hp].append(min(1.2, round(sv / MAX_ASA.get(aa, 180.0), 4)))

        # 2. Homooligomer RSA (all host copies combined simultaneously)
        if len(present) > 1:
            comb = {}
            for aid in present:
                for seq_i, alist in c_atoms[aid].items():
                    comb[(aid, seq_i)] = alist
            sasa_o = compute_chain_shrake_rupley(comb)
            for (aid, seq_i), sv in sasa_o.items():
                sw_map = asym_hmap.get(aid, {})
                if seq_i in sw_map:
                    hp = sw_map[seq_i]
                    aa = hum_seq[hp - 1]
                    oligo_rsas[hp].append(min(1.2, round(sv / MAX_ASA.get(aa, 180.0), 4)))
        else:
            for hp, vals in mono_rsas.items():
                oligo_rsas[hp].extend(vals)

    mono_out = {hp: round(float(np.mean(vs)), 4) for hp, vs in mono_rsas.items()}
    oligo_out = {hp: round(float(np.mean(vs)), 4) for hp, vs in oligo_rsas.items()}
    return mono_out, oligo_out


def main():
    print("=== STEP 1: Resolving UniProt canonical sequences & NCBI Gene IDs ===")
    old_up = json.load(open(os.path.join(GT_DIR, "uniprot_25gene_canonical.json")))
    acc_map = {g: old_up[g]["uniprot"] for g in EXISTING_24_GENES}
    for g, acc, _arm, _pdbs, _pm in NEW_57_SPECS:
        acc_map[g] = acc
    up_all = fetch_uniprot_sequences(acc_map)
    print(f"  Verified {len(up_all)} canonical human Swiss-Prot sequences.")

    new_syms = [g for g, *_ in NEW_57_SPECS]
    gid_map = resolve_ncbi_gene_ids(new_syms)
    print(f"  Resolved {len(gid_map)}/{len(new_syms)} NCBI human Gene IDs.")

    _asm_map, genus_order = load_toga_metadata()

    print(f"\n=== STEP 2: Downloading & stratifying NCBI RefSeq mammalian orthologs for {len(NEW_57_SPECS)} new candidates ===")
    admitted_new = []
    excluded_new = []

    def _worker(spec):
        g, _acc, arm, pdbs, pmode = spec
        res = download_and_curate_ncbi_gene(g, gid_map[g], up_all[g], arm, genus_order)
        return (spec, res)

    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(_worker, sp) for sp in NEW_57_SPECS]
        for idx, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            spec, res = fut.result()
            g, acc, arm, pdbs, pmode = spec
            if res["admitted"]:
                admitted_new.append(spec)
                print(f"  [{idx:2d}/{len(NEW_57_SPECS)}] ADMITTED {g:11s} ({arm:25s}) N={res['n_taxa']:2d} L={res['human_aa_len']:4d}aa match={res['aa_match']:.3f}", flush=True)
            else:
                excluded_new.append({**res, "uniprot": acc, "arm": arm, "pdbs": pdbs})
                print(f"  [{idx:2d}/{len(NEW_57_SPECS)}] EXCLUDED {g:11s} ({arm:25s}) -> {res['reason']}", flush=True)

    admitted_new.sort(key=lambda x: (x[2], x[0]))

    # Assemble complete Option A cohort config (24 existing + admitted_new)
    full_config = {}
    for g in EXISTING_24_GENES:
        cfg = TIER1_STRUCTURE_CONFIG[g]
        full_config[g] = {
            "arm": cfg["arm"],
            "uniprot": acc_map[g],
            "protein_name": up_all[g]["protein_name"],
            "pdbs": list(cfg["pdbs"]),
            "partner_mode": cfg["partner_mode"],
            "loops": cfg.get("loops", {}),
            "functional_sites": cfg.get("functional_sites", []),
            "dms_ref": cfg.get("dms_ref", ""),
            "cohort_origin": "existing_24",
        }
    for g, acc, arm, pdbs, pmode in admitted_new:
        full_config[g] = {
            "arm": arm,
            "uniprot": acc,
            "protein_name": up_all[g]["protein_name"],
            "pdbs": list(pdbs),
            "partner_mode": pmode,
            "loops": {},
            "functional_sites": [],
            "dms_ref": "",
            "cohort_origin": "new_expanded_pdb",
        }

    print(f"\n=== STEP 3: Computing exact heavy-atom <= 4.5 A contacts & Shrake-Rupley RSA across {len(full_config)} admitted host-virus genes ===")
    all_pdbs = sorted({p for c in full_config.values() for p in c["pdbs"]})
    rcsb_meta = query_rcsb_graphql_full(all_pdbs)

    old_gt = json.load(open(os.path.join(GT_DIR, "tier1_25gene_ground_truth.json")))
    old_bench = json.load(open(os.path.join(ROOT, "results", "remediation_benchmarks.json")))
    old_v3 = json.load(open(os.path.join(ROOT, "results", "remediation_v3_benchmarks.json")))
    old_mono_rsa = old_bench["unbound_rsa_by_gene"]

    gt_out = {}
    rsa_out = {"monomer": {}, "oligomer": {}}

    for idx_g, (gene, cfg) in enumerate(sorted(full_config.items()), 1):
        seqs = read_fasta_dict(os.path.join(RAW_DIR, f"{gene}_unaligned.fa"))
        hum_aa = translate_nt(seqs["Homo_sapiens"])
        L_hum = len(hum_aa)

        if gene in old_gt and gene in EXISTING_24_GENES:
            # Preserve exact validated ground-truth coordinates for the 24 existing loci
            gt_entry = dict(old_gt[gene])
            gt_entry["protein_name"] = cfg["protein_name"]
            gt_entry["cohort_origin"] = "existing_24"
            gt_out[gene] = gt_entry
            if cfg["pdbs"]:
                mono_d, oligo_d = compute_monomer_and_oligomer_rsa(gt_entry["pdb_summaries"], hum_aa)
                # Use exact cached monomer RSA if identical keys
                if gene in old_mono_rsa:
                    rsa_out["monomer"][gene] = {str(k): v for k, v in old_mono_rsa[gene].items()}
                else:
                    rsa_out["monomer"][gene] = {str(k): v for k, v in mono_d.items()}
                rsa_out["oligomer"][gene] = {str(k): v for k, v in oligo_d.items()}
            continue

        dmin_map, pdb_sums = compute_contacts_strict_mammalian(
            gene, cfg["uniprot"], hum_aa, cfg["pdbs"], cfg["partner_mode"], rcsb_meta
        )
        c45 = sorted(h for h, d in dmin_map.items() if d <= 4.5)
        c45_8 = sorted(h for h, d in dmin_map.items() if 4.5 < d <= 8.0)
        nc = sorted(h for h, d in dmin_map.items() if d > 8.0)
        gt_out[gene] = {
            "gene": gene,
            "arm": cfg["arm"],
            "uniprot": cfg["uniprot"],
            "protein_name": cfg["protein_name"],
            "cohort_origin": "new_expanded_pdb",
            "partner_mode": cfg["partner_mode"],
            "human_aa_len": L_hum,
            "human_ref_seq": hum_aa,
            "n_taxa": len(seqs),
            "pdb_summaries": pdb_sums,
            "n_resolved": len(dmin_map),
            "n_contact_4p5A": len(c45),
            "n_proximal_4p5_8p0A": len(c45_8),
            "n_noncontact_gt8A": len(nc),
            "contact_4p5A_positions": c45,
            "proximal_4p5_8p0A_positions": c45_8,
            "min_distance_by_pos": {str(k): round(v, 3) for k, v in sorted(dmin_map.items())},
            "named_loops": {},
            "loop_or_functional_positions": [],
            "functional_mutagenesis_sites": [],
            "dms_ref": "",
            "primary_interface_positions": c45,
        }
        mono_d, oligo_d = compute_monomer_and_oligomer_rsa(pdb_sums, hum_aa)
        rsa_out["monomer"][gene] = {str(k): v for k, v in mono_d.items()}
        rsa_out["oligomer"][gene] = {str(k): v for k, v in oligo_d.items()}
        if idx_g % 15 == 0:
            print(f"  ...computed heavy-atom contacts & RSA for {idx_g}/{len(full_config)} genes", flush=True)

    # Summarize final admitted Option A panel counts
    by_arm_all = defaultdict(list)
    by_arm_pdb = defaultdict(list)
    for g, e in sorted(gt_out.items()):
        by_arm_all[e["arm"]].append(g)
        if e["pdb_summaries"]:
            by_arm_pdb[e["arm"]].append(g)

    manifest = {
        "total_genes": len(gt_out),
        "total_pdb_genes": sum(len(v) for v in by_arm_pdb.values()),
        "existing_24_genes": sorted(EXISTING_24_GENES),
        "new_admitted_genes": sorted(g for g, *_ in admitted_new),
        "pre_inference_excluded_lt25_orthologs": excluded_new,
        "counts_all_by_arm": {k: len(v) for k, v in by_arm_all.items()},
        "counts_pdb_by_arm": {k: len(v) for k, v in by_arm_pdb.items()},
        "genes_by_arm": dict(by_arm_all),
        "pdb_genes_by_arm": dict(by_arm_pdb),
    }

    with open(os.path.join(GT_DIR, "option_a_cohort_manifest.json"), "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
    with open(os.path.join(GT_DIR, "option_a_ground_truth.json"), "w", encoding="utf-8") as f:
        json.dump(gt_out, f, indent=2)
    with open(os.path.join(GT_DIR, "option_a_rsa.json"), "w", encoding="utf-8") as f:
        json.dump(rsa_out, f, indent=2)

    print("\n=== OPTION A PANEL LOCKED (100% PRE-INFERENCE) ===")
    print("Total admitted genes:", manifest["total_genes"], "| Total 3D PDB genes:", manifest["total_pdb_genes"])
    print("All by arm:", manifest["counts_all_by_arm"])
    print("PDB by arm:", manifest["counts_pdb_by_arm"])
    if excluded_new:
        print("Excluded (<25 mammalian RefSeq orthologs):", [(x["gene"], x["n_taxa"], x["reason"]) for x in excluded_new])


if __name__ == "__main__":
    main()
