#!/usr/bin/env python3
"""
Objective, Zero-Selection-Bias Pre-Inference Structural Screen for Option A
("Pure Host-Virus Arms Races Across Atomic 3D Interfaces"):

1. Queries reviewed human Swiss-Prot proteins (80 <= L <= 1400 aa) annotated with:
   - KW-0051: Antiviral defense (Antiviral effectors & innate sensors)
   - KW-1183: Host cell receptor for virus entry (Viral entry receptors)
   - KW-0945: Host-virus interaction (excluding KW-0051 and KW-1183 -> Hijacked cellular hubs)
   Excludes adaptive-immunity MHC/HLA/TCR/Immunoglobulin antigen-presentation complexes.
2. Queries RCSB PDB GraphQL across all cross-referenced PDB structures (resolution <= 3.5 A)
   to find authentic human + mammalian/vertebrate-virus co-structures (strictly excluding
   bacteriophages / T4 lysozyme / BRIL crystallographic fusion chimeras, nanobodies/antibodies,
   and fish/plant/insect viruses; allowing viral dsRNA/dsDNA for KW-0051 nucleic-acid sensors).
3. Downloads candidate mmCIF coordinate files and computes EXACT heavy-atom minimum Euclidean
   distances (d_min <= 4.5 A) to verify >= 5 direct atomic contacts and >= 40 resolved human
   residues BEFORE any phylogenetic or selection inference is run.
"""

import gzip
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict

sys.path.insert(0, "/Users/sergei/Projects/unalignable-arms-race/scripts")
from build_atomic_ground_truth import (
    download_cif,
    min_heavy_atom_distances,
    parse_cif_atom_coords,
    smith_waterman_map,
)

ROOT = "/Users/sergei/Projects/unalignable-arms-race"
GT_DIR = os.path.join(ROOT, "data", "ground_truth")
PDB_CACHE = os.path.join(GT_DIR, "pdb_cache")
os.makedirs(PDB_CACHE, exist_ok=True)
OUT_SCREEN = os.path.join(GT_DIR, "option_a_pdb_screen.json")

# Exclude adaptive-immunity somatic TCR/Ig/MHC presentation chains (distinct adaptive balancing regime)
EXCLUDE_PREFIXES = ("HLA-", "IGH", "IGK", "IGL", "TRAV", "TRBV", "TRAC", "TRBC", "TRDC", "TRGC")
EXCLUDE_GENES = {
    "B2M", "CD247", "CD3D", "CD3E", "CD3G", "CD8A", "CD8B", "TAP1", "TAP2", "TAPBP",
    "FCGR1A", "FCGR2A", "FCGR2B", "FCGR3A", "CR1",
}

BAD_ORG_TOKENS = (
    "phage", "tequatrovirus", "escherichia", "enterobacteria", "bacteriophage",
    "salmonella", "pseudomonas", "bacillus", "staphylococcus", "streptococcus",
    "mycobacterium", "lactococcus", "sulfolobus", "thermophilus", "ranavirus",
    "mandarin fish", "insect", "drosophila", "plant", "tobacco", "mosaic",
    "synthetic", "homo sapiens", "mus musculus", "bos taurus", "gallus",
    "camelus", "vicugna", "lama ", "saccharomyces",
)

MAMMAL_VIRAL_TOKENS = (
    "virus", "viral", "viridae", "hiv-", "hiv ", "siv", "sars", "mers", "coronavirus",
    "influenza", "ebola", "sudan", "marburg", "lassa", "machupo", "junin", "guanarito",
    "mammarenavirus", "vaccinia", "variola", "monkeypox", "cowpox", "ectromelia", "orf virus",
    "orthopoxvirus", "herpes", "cytomegalovirus", "epstein-barr", "gammaherpesvirus",
    "alphaherpesvirus", "betaherpesvirus", "adenovir", "mastadenovirus", "adeno-associated",
    "dependoparvovirus", "parvovir", "minute virus", "papillomavir", "polyomavir",
    "rotavir", "orthoreovirus", "reovir", "flavivir", "dengue", "zika", "west nile",
    "hepatitis", "henipavir", "nipah", "hendra", "ghana virus", "rabies", "lyssavirus",
    "vesicular stomatitis", "vesiculovirus", "enterovir", "rhinovir", "coxsackie",
    "poliovir", "echovir", "kobuvirus", "hepatovirus", "parechovirus", "alphavirus",
    "chikungunya", "venezuelan equine", "eastern equine", "western equine", "semliki",
    "sindbis", "measles", "morbillivirus", "respiratory syncytial", "orthopneumovirus",
    "metapneumovirus", "paramyxovir", "mumps", "parainfluenza", "sendai", "bunyavir",
    "rift valley", "hantavir", "crimean-congo", "phenuivir", "retrovir", "lentivir",
    "t-lymphotropic", "deltaretrovirus", "foamy virus", "norovir", "calicivir",
)


def is_mammalian_viral_org(sci_name):
    if not sci_name:
        return False
    s = sci_name.lower()
    if any(b in s for b in BAD_ORG_TOKENS):
        return False
    return any(t in s for t in MAMMAL_VIRAL_TOKENS)


def fetch_uniprot_three_arms():
    url = "https://rest.uniprot.org/uniprotkb/stream?" + urllib.parse.urlencode({
        "query": "(organism_id:9606) AND (reviewed:true) AND (keyword:KW-0051 OR keyword:KW-1183 OR keyword:KW-0945)",
        "fields": "accession,gene_primary,protein_name,length,keywordid,xref_pdb,sequence",
        "format": "tsv",
    })
    req = urllib.request.Request(url, headers={"User-Agent": "HyPhy3-ArmsRaceScreen/2.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        lines = r.read().decode("utf-8").splitlines()

    rows = []
    for ln in lines[1:]:
        if not ln.strip():
            continue
        pts = ln.split("\t")
        if len(pts) < 7:
            continue
        acc, gene, pname, length_s, kw_ids, pdbs, seq = pts[:7]
        gene = gene.strip().split()[0] if gene.strip() else ""
        if not gene or gene in EXCLUDE_GENES or any(gene.startswith(px) for px in EXCLUDE_PREFIXES):
            continue
        L = int(length_s) if length_s.isdigit() else 0
        if not (80 <= L <= 1400):
            continue
        kws = {k.strip() for k in kw_ids.split(";") if k.strip()}
        if "KW-1183" in kws and "KW-0051" not in kws:
            arm = "Viral_Entry_Receptor"
        elif "KW-0051" in kws:
            arm = "Antiviral_Effector_Sensor"
        elif "KW-0945" in kws:
            arm = "Hijacked_Cellular_Hub"
        else:
            continue
        pdb_list = [p.strip().upper() for p in pdbs.split(";") if len(p.strip()) == 4]
        if not pdb_list:
            continue
        rows.append({
            "gene": gene,
            "uniprot": acc.strip(),
            "protein_name": pname.strip(),
            "aa_length": L,
            "arm": arm,
            "keywords": sorted(kws & {"KW-0051", "KW-1183", "KW-0945"}),
            "pdb_ids": pdb_list,
            "human_seq": seq.strip(),
        })
    return rows


def query_rcsb_graphql_full(pdb_ids):
    gql_url = "https://data.rcsb.org/graphql"
    query_tpl = """
    query($ids: [String!]!) {
      entries(entry_ids: $ids) {
        rcsb_id
        struct { title }
        exptl { method }
        rcsb_entry_info { resolution_combined }
        polymer_entities {
          rcsb_polymer_entity { pdbx_description }
          rcsb_polymer_entity_container_identifiers {
            uniprot_ids
            asym_ids
            auth_asym_ids
          }
          entity_poly {
            pdbx_seq_one_letter_code_can
            type
          }
          rcsb_entity_source_organism {
            ncbi_taxonomy_id
            ncbi_scientific_name
            rcsb_gene_name { value }
          }
        }
      }
    }
    """
    out = {}
    all_ids = sorted(set(pdb_ids))
    for i in range(0, len(all_ids), 80):
        batch = all_ids[i:i + 80]
        payload = json.dumps({"query": query_tpl, "variables": {"ids": batch}}).encode("utf-8")
        req = urllib.request.Request(
            gql_url, data=payload,
            headers={"Content-Type": "application/json", "User-Agent": "HyPhy3-ArmsRaceScreen/2.0"}
        )
        time.sleep(0.12)
        with urllib.request.urlopen(req, timeout=60) as r:
            resp = json.loads(r.read().decode("utf-8"))
        for ent in (resp.get("data", {}).get("entries") or []):
            if ent and "rcsb_id" in ent:
                out[ent["rcsb_id"]] = ent
    return out


def main():
    print("1. Querying UniProt Swiss-Prot human KW-0051 / KW-1183 / KW-0945 proteins with PDB xrefs...")
    u_rows = fetch_uniprot_three_arms()
    print(f"   Found {len(u_rows)} candidate human proteins across the 3 arms.")

    all_pdbs = [p for r in u_rows for p in r["pdb_ids"]]
    print(f"2. Querying RCSB GraphQL across {len(set(all_pdbs))} unique PDB IDs...")
    pdb_meta = query_rcsb_graphql_full(all_pdbs)
    print(f"   Retrieved {len(pdb_meta)} RCSB entries.")

    # Pre-filter candidate PDBs per gene before downloading mmCIFs for heavy-atom verification
    cand_by_gene = {}
    for r in u_rows:
        u_acc = r["uniprot"]
        arm = r["arm"]
        allow_na = (arm == "Antiviral_Effector_Sensor") and any(
            tok in r["protein_name"].lower() for tok in (
                "2'-5'-oligoadenylate", "zinc finger ccch-type antiviral", "cyclic gmp-amp",
                "interferon-induced protein with tetratricopeptide", "antiviral innate immune",
                "rig-i", "mda5", "helicase", "toll-like receptor 3", "toll-like receptor 7",
                "toll-like receptor 8", "protein kinase r", "ribonuclease l", "adar"
            )
        )
        hits = []
        for pid in r["pdb_ids"]:
            ent = pdb_meta.get(pid)
            if not ent:
                continue
            title = ((ent.get("struct") or {}).get("title") or "").lower()
            if any(bad in title for bad in ("t4 lysozyme", "bacteriophage", "nanobody", "fab ", "antibody")):
                pass  # check entity level carefully below
            methods = [x.get("method", "") for x in (ent.get("exptl") or [])]
            if not any(("X-RAY" in m or "ELECTRON MICROSCOPY" in m or "NMR" in m) for m in methods):
                continue
            res_list = (ent.get("rcsb_entry_info") or {}).get("resolution_combined") or []
            res = float(res_list[0]) if (res_list and res_list[0] is not None) else (2.5 if any("NMR" in m for m in methods) else 99.0)
            if res > 3.5:
                continue

            has_self = False
            self_len = 0
            has_chimera = False
            viral_ents = []
            na_ents = []

            for pe in (ent.get("polymer_entities") or []):
                ptype = ((pe.get("entity_poly") or {}).get("type") or "").lower()
                seq_can = (pe.get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can") or ""
                uids = (pe.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or []
                desc = ((pe.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "").lower()
                orgs = pe.get("rcsb_entity_source_organism") or []

                if u_acc in uids:
                    # Reject chimeric fusion entities where two different UniProt IDs or T4L/BRIL are fused on one chain
                    if len(set(uids)) > 1 or any(f in desc for f in ("lysozyme", "bril", "cytochrome b562", "fusion", "chimera")):
                        has_chimera = True
                    elif len(seq_can) >= 40:
                        has_self = True
                        self_len = max(self_len, len(seq_can))
                    continue

                if "polypeptide" in ptype:
                    for org in orgs:
                        sn = org.get("ncbi_scientific_name") or ""
                        if is_mammalian_viral_org(sn) and not any(f in desc for f in ("lysozyme", "endolysin")):
                            viral_ents.append((sn, desc[:50], len(seq_can)))
                            break
                elif allow_na and ("ribonucleotide" in ptype or "deoxyribonucleotide" in ptype) and len(seq_can) >= 5:
                    na_ents.append(("Viral_Nucleic_Acid_Mimic", desc[:50], len(seq_can)))

            if has_self and (not has_chimera) and (viral_ents or na_ents):
                pmode = "viral" if viral_ents else "nucleic_acid"
                pdesc = viral_ents[0] if viral_ents else na_ents[0]
                # Score by: viral polypeptide preferred over NA, coverage fraction, resolution
                cov = min(1.0, self_len / float(r["aa_length"]))
                score = (10.0 if viral_ents else 4.0) + 2.5 * cov + max(0.0, 3.5 - res)
                hits.append({
                    "pdb_id": pid,
                    "resolution_A": round(res, 2),
                    "method": methods[0] if methods else "",
                    "self_chain_len": self_len,
                    "coverage_frac": round(cov, 3),
                    "partner_mode": pmode,
                    "partner_organism": pdesc[0],
                    "partner_desc": pdesc[1],
                    "score": round(score, 3),
                })
        if hits:
            hits.sort(key=lambda x: x["score"], reverse=True)
            cand_by_gene[r["gene"]] = {**r, "candidate_pdbs": hits[:4]}

    print(f"3. Verifying exact heavy-atom <= 4.5 A direct contacts across {len(cand_by_gene)} candidate genes...")
    import numpy as np

    def verify_single_pdb_contacts(pid, ent, hum_aa, up_acc, partner_mode):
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

            if ("polypeptide" in ptype) and (up_acc in uids):
                if len(set(uids)) > 1 or any(f in desc for f in ("lysozyme", "bril", "cytochrome b562", "fusion", "chimera")):
                    return None
                sw_map, ident, aln_len = smith_waterman_map(seq_can, hum_aa)
                if aln_len >= 40 and ident >= 0.80:
                    for aid in asym_ids:
                        host_chains.append((aid, sw_map))
                continue

            if partner_mode == "nucleic_acid":
                if ("ribonucleotide" in ptype or "deoxyribonucleotide" in ptype) and len(seq_can) >= 5:
                    for aid in asym_ids:
                        partner_chains.append((aid, "Viral_Nucleic_Acid", desc[:50]))
            elif partner_mode == "viral":
                if "polypeptide" in ptype and (not any(f in desc for f in ("lysozyme", "endolysin"))):
                    v_orgs = [o for o in orgs if is_mammalian_viral_org(o)]
                    if v_orgs:
                        for aid in asym_ids:
                            partner_chains.append((aid, v_orgs[0], desc[:50]))

        if not host_chains or not partner_chains:
            return None

        all_asyms = {h[0] for h in host_chains} | {p[0] for p in partner_chains}

        def eval_cif(assembly_flag):
            cif_p = download_cif(pid, assembly=assembly_flag)
            coords = parse_cif_atom_coords(cif_p, all_asyms)
            p_pts = []
            for aid, _vo, _vd in partner_chains:
                for r_atoms in coords.get(aid, {}).values():
                    p_pts.extend(r_atoms)
            if not p_pts:
                return {}
            P = np.asarray(p_pts, dtype=np.float64)
            h_atoms = defaultdict(list)
            for aid, sw_map in host_chains:
                for p_seq_i, a_list in coords.get(aid, {}).items():
                    if p_seq_i in sw_map:
                        h_atoms[sw_map[p_seq_i]].extend(a_list)
            return min_heavy_atom_distances(h_atoms, P)

        d_map = eval_cif(False)
        n45 = sum(1 for d in d_map.values() if d <= 4.5)
        used_asm = False
        if n45 < 5:
            try:
                d_asm = eval_cif(True)
                if sum(1 for d in d_asm.values() if d <= 4.5) > n45:
                    d_map = d_asm
                    n45 = sum(1 for d in d_map.values() if d <= 4.5)
                    used_asm = True
            except Exception:
                pass

        n_res = len(d_map)
        n_prox = sum(1 for d in d_map.values() if 4.5 < d <= 8.0)
        return {
            "n_resolved": n_res,
            "n_contact_4p5A": n45,
            "n_proximal_4p5_8p0A": n_prox,
            "n_gt8A": n_res - n45 - n_prox,
            "used_assembly1": used_asm,
        }

    verified = defaultdict(list)
    for idx_g, (gene, info) in enumerate(sorted(cand_by_gene.items()), 1):
        best_verified = None
        for h in info["candidate_pdbs"][:4]:
            pid = h["pdb_id"]
            ent = pdb_meta.get(pid)
            if not ent:
                continue
            try:
                st = verify_single_pdb_contacts(pid, ent, info["human_seq"], info["uniprot"], h["partner_mode"])
            except Exception:
                continue
            if st and st["n_resolved"] >= 40 and st["n_contact_4p5A"] >= 5 and st["n_gt8A"] >= 20:
                best_verified = {
                    "pdb_id": pid,
                    "resolution_A": h["resolution_A"],
                    "partner_mode": h["partner_mode"],
                    "partner_organism": h["partner_organism"],
                    "partner_desc": h["partner_desc"],
                    "n_resolved": st["n_resolved"],
                    "n_contact_4p5A": st["n_contact_4p5A"],
                    "n_proximal_4p5_8p0A": st["n_proximal_4p5_8p0A"],
                    "n_gt8A": st["n_gt8A"],
                    "used_assembly1": st["used_assembly1"],
                }
                break
        if idx_g % 25 == 0:
            print(f"   ...checked {idx_g}/{len(cand_by_gene)} candidate genes", flush=True)
        if best_verified:
            rec = {k: v for k, v in info.items() if k not in ("human_seq", "pdb_ids", "candidate_pdbs")}
            rec["verified_pdb"] = best_verified
            verified[info["arm"]].append(rec)

    out = {
        "counts": {k: len(v) for k, v in verified.items()},
        "arms": dict(verified),
    }
    with open(OUT_SCREEN, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print("\n=== HEAVY-ATOM VERIFIED (>=5 contacts <=4.5A, >=40 resolved, >=20 scaffold >8A) ===")
    for arm in ("Antiviral_Effector_Sensor", "Viral_Entry_Receptor", "Hijacked_Cellular_Hub"):
        lst = sorted(verified.get(arm, []), key=lambda x: (-x["verified_pdb"]["n_contact_4p5A"], x["gene"]))
        print(f"\n--- {arm} ({len(lst)}) ---")
        for x in lst:
            vp = x["verified_pdb"]
            print(f"  {x['gene']:12s} {x['uniprot']:8s} L={x['aa_length']:4d} | {vp['pdb_id']} ({vp['resolution_A']:.2f}A) "
                  f"res={vp['n_resolved']:4d} c45={vp['n_contact_4p5A']:3d} prox={vp['n_proximal_4p5_8p0A']:3d} gt8={vp['n_gt8A']:4d} | {vp['partner_organism'][:32]} - {vp['partner_desc'][:28]}")


if __name__ == "__main__":
    main()
