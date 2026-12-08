#!/usr/bin/env python3
"""
Parallel multi-core executor for Option A Pure Host-Virus Arms-Race Panel:
  1. Reuses all 24 already-completed mammalian host-virus WALRUS & S-PRIME outputs untouched.
  2. Runs HyPhy-3 WALRUS (-u --coevolution --keep-pseudogenes) and S-PRIME (--tree auto
     --property-set 5PROP --shrinkage 0.5, verifying finite G-PRIME log-likelihood > -1e10)
     across all newly curated host-virus orthologous CDS datasets using 6 workers x 3 threads
     (18 cores).
  3. Optionally (--with-mafft) runs progressive MAFFT v7 + HyPhy-3 (-a) alignment-invariance
     control across any missing loci in results/legacy_foil/.
"""

import argparse
import concurrent.futures
import json
import os
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, "/Users/sergei/Projects/unalignable-arms-race/scripts")
from run_remediation_analyses import build_mafft_codon_msa
from run_tier1_gene import sanitize_sense_msa

ROOT = "/Users/sergei/Projects/unalignable-arms-race"
HYPHY3 = "/Users/sergei/Development/hyphy-3/build/hyphy3"
RAW_DIR = os.path.join(ROOT, "data", "raw_cds")
GT_PATH = os.path.join(ROOT, "data", "ground_truth", "option_a_ground_truth.json")
WALRUS_DIR = os.path.join(ROOT, "results", "walrus")
PRIME_DIR = os.path.join(ROOT, "results", "prime")
LEGACY_DIR = os.path.join(ROOT, "results", "legacy_foil")

for d in (WALRUS_DIR, PRIME_DIR, LEGACY_DIR):
    os.makedirs(d, exist_ok=True)


def valid_prime_json(p_path):
    if not (os.path.exists(p_path) and os.path.getsize(p_path) > 1000):
        return False
    try:
        j = json.load(open(p_path))
        ll = float(j["model_fits"]["G-PRIME"]["log_likelihood"])
        return ll > -1e10
    except Exception:
        return False


def valid_walrus_json(w_path, msa_path):
    if not (os.path.exists(w_path) and os.path.getsize(w_path) > 1000):
        return False
    if msa_path and not (os.path.exists(msa_path) and os.path.getsize(msa_path) > 200):
        return False
    try:
        j = json.load(open(w_path))
        return "site_atlas" in j and len(j["site_atlas"]) > 10
    except Exception:
        return False


def process_one_gene(gene, threads, with_mafft):
    t0 = time.time()
    raw_fa = os.path.join(RAW_DIR, f"{gene}_unaligned.fa")
    w_json = os.path.join(WALRUS_DIR, f"{gene}.walrus.json")
    w_msa = os.path.join(WALRUS_DIR, f"{gene}.walrus.msa.fa")
    w_sto = os.path.join(WALRUS_DIR, f"{gene}.walrus.sto")
    w_poa = os.path.join(WALRUS_DIR, f"{gene}.walrus.gfa")
    w_nwk = os.path.join(WALRUS_DIR, f"{gene}.walrus.nwk")
    p_json = os.path.join(PRIME_DIR, f"{gene}.prime.json")
    m_json = os.path.join(LEGACY_DIR, f"{gene}.mafft.walrus.json")

    did_w = did_p = did_m = False

    if not valid_walrus_json(w_json, w_msa):
        cmd_w = [
            HYPHY3, "walrus",
            "-u", raw_fa,
            "--coevolution",
            "--keep-pseudogenes",
            "-o", w_json,
            "--no-html",
            "--out-msa", w_msa,
            "--out-stockholm", w_sto,
            "--out-poa", w_poa,
            "--out-tree", w_nwk,
            "--threads", str(threads),
        ]
        subprocess.run(cmd_w, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        did_w = True

    if not valid_prime_json(p_json):
        sense_msa = os.path.join(PRIME_DIR, f"{gene}.walrus.sense.fa")
        sanitize_sense_msa(w_msa, sense_msa)
        cmd_p = [
            HYPHY3, "prime",
            "--alignment", sense_msa,
            "--tree", "auto",
            "--property-set", "5PROP",
            "--shrinkage", "0.5",
            "--threads", str(threads),
            "--output", p_json,
            "--no-progress",
        ]
        subprocess.run(cmd_p, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        assert valid_prime_json(p_json), f"Invalid G-PRIME logL on {gene}!"
        did_p = True

    if with_mafft and not valid_walrus_json(m_json, None):
        mafft_msa = os.path.join(LEGACY_DIR, f"{gene}.mafft.msa.fa")
        build_mafft_codon_msa(raw_fa, mafft_msa)
        cmd_m = [
            HYPHY3, "walrus",
            "-a", mafft_msa,
            "--keep-pseudogenes",
            "-o", m_json,
            "--no-html",
            "--threads", str(threads),
        ]
        subprocess.run(cmd_m, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        did_m = True

    dt = time.time() - t0
    return gene, did_w, did_p, did_m, round(dt, 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--threads", type=int, default=3)
    ap.add_argument("--with-mafft", action="store_true")
    args = ap.parse_args()

    gt = json.load(open(GT_PATH))
    for _g, _e in gt.items():
        if "human_aa_len" not in _e:
            _e["human_aa_len"] = len(_e.get("human_ref_seq", ""))
        if "n_taxa" not in _e:
            _e["n_taxa"] = _e.get("num_taxa", 0)
    with open(GT_PATH, "w", encoding="utf-8") as _f:
        json.dump(gt, _f, indent=2)
    # Sort shortest -> longest so fast loci finish immediately and load balances cleanly
    genes_sorted = sorted(gt.keys(), key=lambda g: gt[g]["human_aa_len"])

    print(f"Dispatching Option A inference across {len(genes_sorted)} host-virus loci "
          f"(workers={args.workers}, threads={args.threads}, with_mafft={args.with_mafft})...", flush=True)

    t_start = time.time()
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(process_one_gene, g, args.threads, args.with_mafft): g for g in genes_sorted}
        for fut in concurrent.futures.as_completed(futs):
            g = futs[fut]
            done += 1
            gene, dw, dp, dm, dt = fut.result()
            status = "REUSED" if not (dw or dp or dm) else f"RAN(W={int(dw)},P={int(dp)},M={int(dm)})"
            print(f"  [{done:2d}/{len(genes_sorted)}] {gene:11s} (L={gt[gene]['human_aa_len']:4d}aa, N={gt[gene]['n_taxa']:2d}) "
                  f"-> {status:16s} in {dt:6.1f}s (elapsed {time.time() - t_start:6.1f}s)", flush=True)

    print(f"\nAll {len(genes_sorted)} Option A host-virus loci completed and verified in {time.time() - t_start:.1f}s.")


if __name__ == "__main__":
    main()
