#!/usr/bin/env python3
"""
Assemble, verify, and checksum the complete Zenodo Replication Package for:
  "Evolutionary arms races across unalignable mammalian host-virus interfaces"
  Sergei L. Kosakovsky Pond, Steven Weaver, Anton Nekrutenko, and Darren P. Martin

Actions performed:
  1. Copies and sanitizes the prompt specifications, deterministic manuscript style linter,
     and Round-1 / Round-2 adversarial review logs into `zenodo/prompts/`.
  2. Enumerates all archival files across `zenodo/`, `data/`, `results/`, `scripts/`,
     `figures/`, `manuscript/`, `README.md`, and `CITATION.cff` (excluding `.git`, `.DS_Store`,
     `__pycache__`, LaTeX intermediate scratch files, and legacy v1 scratch).
  3. Computes cryptographic SHA-256 checksums for every included file (`zenodo/MANIFEST.sha256`)
     and writes package inventory telemetry (`zenodo/PACKAGE_SUMMARY.json`).
  4. Optionally builds the self-contained distributable tarball
     `dist/unalignable-arms-race-zenodo-v1.0.tar.gz` when `--tar` is passed.
"""

import argparse
import hashlib
import json
import os
import shutil
import tarfile
from datetime import datetime, timezone

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
ZENODO_DIR = os.path.join(ROOT, "zenodo")
PROMPTS_OUT = os.path.join(ZENODO_DIR, "prompts")
DIST_DIR = os.path.join(ROOT, "dist")

EXTERNAL_PROMPTS = [
    ("/Users/sergei/Dropbox/PROMPTS/nature_figure_aesthetic_prompt.md", "01_figure_aesthetic_specification.md", True),
    ("/Users/sergei/Dropbox/PROMPTS/nature_biology_first_revision_prompt.md", "02_prose_revision_specification.md", True),
    ("/Users/sergei/Dropbox/PROMPTS/lint_manuscript_style.py", "03_lint_manuscript_style.py", True),
    (os.path.join(ROOT, "manuscript", "BARS_review.md"), "04_BARS_adversarial_review_round1.md", True),
    (os.path.join(ROOT, "manuscript", "BARS_review_v2.md"), "05_BARS_adversarial_review_round2.md", True),
    (os.path.join(ROOT, "manuscript", "BARS_review_v3.md"), "06_BARS_adversarial_review_round3.md", True),
    ("/Users/sergei/Dropbox/PROMPTS/narrative_revision_guide.md", "07_narrative_revision_guide.md", True),
    ("/Users/sergei/Dropbox/PROMPTS/clear_compelling_paper_writing_prompt.md", "08_clear_compelling_paper_writing_prompt.md", True),
    ("/Users/sergei/Dropbox/PROMPTS/science_manuscript_and_figures.md", "09_science_manuscript_and_figures.md", True),
    (os.path.join(ROOT, "manuscript", "BARS_review_v4.md"), "10_BARS_adversarial_review_round4.md", True),
]

EXCLUDE_DIRS = {".git", "__pycache__", "dist", ".pytest_cache", "toga2_raw"}
EXCLUDE_EXTS = {".aux", ".fls", ".fdb_latexmk", ".log", ".out", ".blg", ".synctex.gz", ".pyc", ".zip", ".codonified.fa", ".bbl"}
EXCLUDE_NAMES = {
    ".DS_Store",
    "toga2_completed_summaries.jsonl.gz",
    "tier2_toga2_vip_summary.json",
    "fig4_science_proteome_sieve.png",
    "fig4_science_proteome_sieve.pdf",
    "main_biorxiv_v1.pdf",
    "main_biorxiv_v1.tex",
    "tables_generated.tex",
}


def _load_admitted_genes_and_pdbs():
    gt_path = os.path.join(ROOT, "data", "ground_truth", "option_a_ground_truth.json")
    admitted_genes = set()
    admitted_pdbs = set()
    if os.path.exists(gt_path):
        gt = json.load(open(gt_path, "r", encoding="utf-8"))
        for g, rec in gt.items():
            admitted_genes.add(g)
            for p in rec.get("pdb_summaries", []):
                if p.get("pdb_id"):
                    admitted_pdbs.add(p["pdb_id"].upper())
    # Also include multi-virus receptor union PDBs referenced in S2A/methods if present
    for extra in ("2AJF", "3KBH", "4QZV", "2NXY", "4JZW", "6OAS", "6UR0"):
        admitted_pdbs.add(extra)
    return admitted_genes, admitted_pdbs


def stage_prompts():
    os.makedirs(PROMPTS_OUT, exist_ok=True)
    for src, dst_name, sanitize in EXTERNAL_PROMPTS:
        if not os.path.exists(src):
            continue
        dst = os.path.join(PROMPTS_OUT, dst_name)
        txt = open(src, "r", encoding="utf-8").read()
        if sanitize:
            txt = txt.replace("/Users/sergei/Dropbox/PROMPTS/", "zenodo/prompts/")
            txt = txt.replace("/Users/sergei/Projects/unalignable-arms-race/", "")
        with open(dst, "w", encoding="utf-8") as out:
            out.write(txt)
        if dst_name.endswith(".py"):
            os.chmod(dst, 0o755)
    os.chmod(os.path.join(ZENODO_DIR, "REPRODUCE.sh"), 0o755)


def collect_archival_files():
    admitted_genes, admitted_pdbs = _load_admitted_genes_and_pdbs()
    rel_paths = []
    top_targets = [
        "README.md",
        "CITATION.cff",
        "zenodo",
        "scripts",
        "data",
        "results",
        "figures",
        "manuscript",
    ]
    for tgt in top_targets:
        full = os.path.join(ROOT, tgt)
        if not os.path.exists(full):
            continue
        if os.path.isfile(full):
            rel_paths.append(tgt)
            continue
        for dirpath, dirnames, filenames in os.walk(full):
            dirnames[:] = sorted(
                d for d in dirnames
                if d not in EXCLUDE_DIRS
                and not d.startswith(".")
                and not (d.startswith("ncbi_") and d.endswith("_pkg"))
            )
            for fn in sorted(filenames):
                if fn in EXCLUDE_NAMES:
                    continue
                if any(fn.endswith(ext) for ext in EXCLUDE_EXTS):
                    continue
                rp = os.path.relpath(os.path.join(dirpath, fn), ROOT)
                if rp in ("zenodo/MANIFEST.sha256", "zenodo/PACKAGE_SUMMARY.json"):
                    continue
                # Exclude retired PRDM9 / APOBEC3B raw/result files from the 80-gene host-virus package
                if rp.startswith(("data/raw_cds/", "results/walrus/", "results/prime/")):
                    base_gene = fn.split(".")[0].replace("_unaligned", "").replace("_manifest", "")
                    if admitted_genes and base_gene not in admitted_genes:
                        continue
                # Restrict pdb_cache to admitted structures so transient rejected ribosome mmCIFs are excluded
                if rp.startswith("data/ground_truth/pdb_cache/") and admitted_pdbs:
                    pdb_code = fn.split(".")[0].split("-")[0].upper()
                    if pdb_code not in admitted_pdbs:
                        continue
                rel_paths.append(rp)
    return sorted(set(rel_paths))


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            blk = f.read(1024 * 1024)
            if not blk:
                break
            h.update(blk)
    return h.hexdigest()


def build_package(build_tar=False):
    stage_prompts()
    files = collect_archival_files()

    manifest_lines = []
    by_category = {}
    total_bytes = 0
    for rp in files:
        fp = os.path.join(ROOT, rp)
        sz = os.path.getsize(fp)
        total_bytes += sz
        cat = rp.split("/")[0]
        by_category.setdefault(cat, {"files": 0, "bytes": 0})
        by_category[cat]["files"] += 1
        by_category[cat]["bytes"] += sz
        digest = sha256_file(fp)
        manifest_lines.append(f"{digest}  {rp}")

    manifest_path = os.path.join(ZENODO_DIR, "MANIFEST.sha256")
    with open(manifest_path, "w", encoding="utf-8") as f:
        f.write("\n".join(manifest_lines) + "\n")

    summary = {
        "package_title": "Replication Package for: Evolutionary arms races across unalignable mammalian host-virus interfaces",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "total_files": len(files),
        "total_bytes": total_bytes,
        "total_megabytes": round(total_bytes / (1024.0 * 1024.0), 2),
        "categories": {
            k: {"files": v["files"], "megabytes": round(v["bytes"] / (1024.0 * 1024.0), 2)}
            for k, v in sorted(by_category.items())
        },
        "prompts_bundled": sorted(os.listdir(PROMPTS_OUT)),
    }
    summary_path = os.path.join(ZENODO_DIR, "PACKAGE_SUMMARY.json")
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"Staged Zenodo manifest: {len(files)} files ({summary['total_megabytes']} MB) -> {manifest_path}")

    if build_tar:
        os.makedirs(DIST_DIR, exist_ok=True)
        tar_path = os.path.join(DIST_DIR, "unalignable-arms-race-zenodo-v2.0.tar.gz")
        prefix = "unalignable-arms-race-zenodo-v2.0"
        all_to_pack = files + ["zenodo/MANIFEST.sha256", "zenodo/PACKAGE_SUMMARY.json"]
        with tarfile.open(tar_path, "w:gz") as tf:
            # Place .zenodo.json at archive root as expected by Zenodo
            tf.add(os.path.join(ZENODO_DIR, ".zenodo.json"), arcname=f"{prefix}/.zenodo.json")
            for rp in all_to_pack:
                tf.add(os.path.join(ROOT, rp), arcname=f"{prefix}/{rp}")
        tar_mb = round(os.path.getsize(tar_path) / (1024.0 * 1024.0), 2)
        tar_sha = sha256_file(tar_path)
        print(f"Built Zenodo archive: {tar_path} ({tar_mb} MB, SHA-256: {tar_sha})")
        summary["tarball_path"] = "dist/unalignable-arms-race-zenodo-v2.0.tar.gz"
        summary["tarball_megabytes"] = tar_mb
        summary["tarball_sha256"] = tar_sha
        with open(summary_path, "w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tar", action="store_true", help="Build compressed dist/unalignable-arms-race-zenodo-v2.0.tar.gz")
    args = ap.parse_args()
    build_package(build_tar=args.tar)


if __name__ == "__main__":
    main()
