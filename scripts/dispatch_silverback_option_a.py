#!/usr/bin/env python3
"""
Cleanly validate locally completed Option A genes, purge any partial files from interrupted
workers, dispatch all remaining pending genes across silverback's 1,792 idle datamonkey cores
(32 cores per task, identical /home/sergei/walrus-service/hyphy-3/build/hyphy3 v3.0.0 binary),
wait for Slurm job completion, sync outputs back, and assert 80/80 valid WALRUS + S-PRIME files.
"""

import json
import os
import subprocess
import sys
import time

sys.path.insert(0, "/Users/sergei/Projects/unalignable-arms-race/scripts")
from run_option_a_batch import valid_prime_json, valid_walrus_json

ROOT = "/Users/sergei/Projects/unalignable-arms-race"
GT_PATH = os.path.join(ROOT, "data", "ground_truth", "option_a_ground_truth.json")
RAW_DIR = os.path.join(ROOT, "data", "raw_cds")
WALRUS_DIR = os.path.join(ROOT, "results", "walrus")
PRIME_DIR = os.path.join(ROOT, "results", "prime")

REMOTE_HOST = "silverback"
REMOTE_DIR = "/home/sergei/unalignable_arms_race"
REMOTE_HYPHY = "/home/sergei/walrus-service/hyphy-3/build/hyphy3"

REMOTE_WORKER_PY = """#!/usr/bin/env python3
import json, os, subprocess, sys, time

CODON_STOPS = {"TAA", "TAG", "TGA"}

def sanitize_sense_msa(in_msa, out_msa):
    recs, h, s = [], None, []
    with open(in_msa, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                if h is not None: recs.append((h, "".join(s)))
                h, s = line[1:], []
            else:
                s.append(line)
    if h is not None: recs.append((h, "".join(s)))
    with open(out_msa, "w", encoding="utf-8") as out:
        for hdr, seq in recs:
            seq = seq.upper()
            cods = [("NNN" if seq[k:k+3] in CODON_STOPS else seq[k:k+3]) for k in range(0, len(seq)-2, 3)]
            out.write(f">{hdr}\\n{''.join(cods)}\\n")

def main():
    gene, work_dir, hyphy3, threads = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
    raw_fa = os.path.join(work_dir, "raw_cds", f"{gene}_unaligned.fa")
    w_dir = os.path.join(work_dir, "results", "walrus")
    p_dir = os.path.join(work_dir, "results", "prime")
    os.makedirs(w_dir, exist_ok=True)
    os.makedirs(p_dir, exist_ok=True)

    w_json = os.path.join(w_dir, f"{gene}.walrus.json")
    w_msa  = os.path.join(w_dir, f"{gene}.walrus.msa.fa")
    w_sto  = os.path.join(w_dir, f"{gene}.walrus.sto")
    w_poa  = os.path.join(w_dir, f"{gene}.walrus.gfa")
    w_nwk  = os.path.join(w_dir, f"{gene}.walrus.nwk")
    p_json = os.path.join(p_dir, f"{gene}.prime.json")

    t0 = time.time()
    subprocess.run([
        hyphy3, "walrus", "-u", raw_fa, "--coevolution", "--keep-pseudogenes",
        "-o", w_json, "--no-html", "--out-msa", w_msa, "--out-stockholm", w_sto,
        "--out-poa", w_poa, "--threads", threads
    ], check=True)
    print(f"[{gene}] WALRUS done in {time.time()-t0:.1f}s", flush=True)

    t1 = time.time()
    sense_msa = os.path.join(p_dir, f"{gene}.walrus.sense.fa")
    sanitize_sense_msa(w_msa, sense_msa)
    subprocess.run([
        hyphy3, "prime", "--alignment", sense_msa, "--tree", "auto",
        "--property-set", "5PROP", "--shrinkage", "0.5",
        "--threads", threads, "--output", p_json, "--no-progress"
    ], check=True)
    j = json.load(open(p_json))
    assert float(j["model_fits"]["G-PRIME"]["log_likelihood"]) > -1e10, f"Invalid G-PRIME logL on {gene}"
    print(f"[{gene}] S-PRIME done in {time.time()-t1:.1f}s", flush=True)

if __name__ == "__main__":
    main()
"""


def main():
    # Ensure no lingering local hyphy3 from cancelled worker
    subprocess.run(["pkill", "-f", "hyphy3.*--keep-pseudogenes"], check=False)
    subprocess.run(["pkill", "-f", "hyphy3 prime"], check=False)

    gt = json.load(open(GT_PATH))
    pending = []
    completed = []

    for g in sorted(gt.keys()):
        wj = os.path.join(WALRUS_DIR, f"{g}.walrus.json")
        wm = os.path.join(WALRUS_DIR, f"{g}.walrus.msa.fa")
        pj = os.path.join(PRIME_DIR, f"{g}.prime.json")
        ok_w = valid_walrus_json(wj, wm)
        ok_p = valid_prime_json(pj)
        if ok_w and ok_p:
            completed.append(g)
        else:
            # Clean any partial local files for g
            if not ok_w:
                for ext in (".walrus.json", ".walrus.msa.fa", ".walrus.sto", ".walrus.gfa", ".walrus.nwk"):
                    p = os.path.join(WALRUS_DIR, g + ext)
                    if os.path.exists(p):
                        os.remove(p)
            if not ok_p and os.path.exists(pj):
                os.remove(pj)
            pending.append(g)

    print(f"Local check: {len(completed)}/80 already completed, {len(pending)}/80 pending for silverback.")
    if not pending:
        print("All 80 complete!")
        return

    # Sync pending raw FASTAs + worker + slurm script to silverback
    tmp_worker = "/tmp/run_option_a_gene_silverback.py"
    tmp_slurm = "/tmp/submit_option_a.slurm"
    open(tmp_worker, "w").write(REMOTE_WORKER_PY)

    genes_str = " ".join(pending)
    max_idx = len(pending) - 1
    slurm_txt = f"""#!/bin/bash
#SBATCH --job-name=arms_optA
#SBATCH --partition=datamonkey
#SBATCH --exclude=node15
#SBATCH --array=0-{max_idx}%56
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output={REMOTE_DIR}/logs/optA_%a.out
#SBATCH --error={REMOTE_DIR}/logs/optA_%a.err

GENES=({genes_str})
GENE=${{GENES[$SLURM_ARRAY_TASK_ID]}}
export OMP_NUM_THREADS=32
/usr/bin/python3 {REMOTE_DIR}/run_option_a_gene_silverback.py "$GENE" {REMOTE_DIR} {REMOTE_HYPHY} 32
"""
    open(tmp_slurm, "w").write(slurm_txt)

    fa_files = [os.path.join(RAW_DIR, f"{g}_unaligned.fa") for g in pending]
    subprocess.run(["rsync", "-az"] + fa_files + [f"{REMOTE_HOST}:{REMOTE_DIR}/raw_cds/"], check=True)
    subprocess.run(["rsync", "-az", tmp_worker, tmp_slurm, f"{REMOTE_HOST}:{REMOTE_DIR}/"], check=True)

    sub_out = subprocess.check_output(["ssh", "-o", "BatchMode=yes", REMOTE_HOST, f"sbatch {REMOTE_DIR}/submit_option_a.slurm"]).decode().strip()
    print("Submitted:", sub_out, flush=True)
    job_id = sub_out.split()[-1]

    t0 = time.time()
    while True:
        time.sleep(15)
        sq = subprocess.check_output(["ssh", "-o", "BatchMode=yes", REMOTE_HOST, f"squeue -j {job_id} -h -o '%T'"]).decode().splitlines()
        if not sq:
            print(f"Slurm job {job_id} finished in {time.time() - t0:.1f}s!", flush=True)
            break
        from collections import Counter
        c = dict(Counter(sq))
        print(f"  [{time.time() - t0:5.1f}s] Job {job_id} tasks remaining: {len(sq)} {c}", flush=True)

    print("Syncing WALRUS and S-PRIME outputs back from silverback...", flush=True)
    for g in pending:
        subprocess.run([
            "rsync", "-az",
            f"{REMOTE_HOST}:{REMOTE_DIR}/results/walrus/{g}.walrus.*",
            f"{WALRUS_DIR}/"
        ], check=True)
        subprocess.run([
            "rsync", "-az",
            f"{REMOTE_HOST}:{REMOTE_DIR}/results/prime/{g}.prime.json",
            f"{PRIME_DIR}/"
        ], check=True)

    # Final verification across all 80 loci
    bad = []
    for g in sorted(gt.keys()):
        wj = os.path.join(WALRUS_DIR, f"{g}.walrus.json")
        wm = os.path.join(WALRUS_DIR, f"{g}.walrus.msa.fa")
        pj = os.path.join(PRIME_DIR, f"{g}.prime.json")
        if not (valid_walrus_json(wj, wm) and valid_prime_json(pj)):
            bad.append(g)
    assert not bad, f"Missing/invalid outputs on: {bad}"
    print(f"SUCCESS: Verified 80/80 complete WALRUS + finite-logL S-PRIME outputs locally!")


if __name__ == "__main__":
    main()
