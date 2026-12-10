#!/usr/bin/env python3
"""
Manage Zenodo deposition via the official Zenodo REST API (https://zenodo.org/api/deposit/depositions).

Security & Archival Guarantees:
  - Reads the API access token EXCLUSIVELY from the `ZENODO_TOKEN` environment variable (never stored on disk).
  - Creates or updates an unpublished DRAFT deposition with `prereserve_doi: true` so the reserved DOI
    (10.5281/zenodo.<id>) can be embedded directly in `manuscript/main.tex`, `CITATION.cff`, and `README.md`
    before final publication.
  - Uploads `dist/unalignable-arms-race-zenodo-v1.0.tar.gz` via Zenodo's streaming bucket PUT API.
  - NEVER calls `/actions/publish` unless `--publish` is explicitly passed on the command line.
"""

import argparse
import json
import os
import subprocess
import sys
import urllib.error
import urllib.request

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
ZENODO_META = os.path.join(ROOT, "zenodo", ".zenodo.json")
DOI_RECORD = os.path.join(ROOT, "zenodo", "ZENODO_DOI.json")
DEFAULT_TAR = os.path.join(ROOT, "dist", "unalignable-arms-race-zenodo-v2.0.tar.gz")
API_BASE = "https://zenodo.org/api/deposit/depositions"


def api_json(method, url, token, payload=None):
    data = json.dumps(payload).encode("utf-8") if payload is not None else None
    headers = {
        "Authorization": f"Bearer {token}",
        "Accept": "application/json",
    }
    if data is not None:
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=60) as resp:
            raw = resp.read().decode("utf-8")
            return json.loads(raw) if raw.strip() else {}
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"Zenodo HTTP {e.code} on {method} {url}: {body}") from e


def load_metadata_payload():
    meta = json.load(open(ZENODO_META, "r", encoding="utf-8"))
    meta_clean = dict(meta)
    meta_clean["prereserve_doi"] = True
    return {"metadata": meta_clean}


def _write_doi_record(dep, concept_doi_fallback="10.5281/zenodo.24950758"):
    dep_id = dep["id"]
    pre = dep.get("metadata", {}).get("prereserve_doi", {})
    doi = pre.get("doi") or dep.get("doi") or f"10.5281/zenodo.{dep_id}"
    concept_doi = dep.get("conceptdoi") or concept_doi_fallback
    html_draft = dep.get("links", {}).get("latest_draft_html") or f"https://zenodo.org/uploads/{dep_id}"
    public_record = {
        "deposition_id": dep_id,
        "doi": doi,
        "doi_url": f"https://doi.org/{doi}",
        "concept_doi": concept_doi,
        "concept_doi_url": f"https://doi.org/{concept_doi}",
        "version": dep.get("metadata", {}).get("version", "2.0.0"),
        "state": dep.get("state"),
        "submitted": dep.get("submitted"),
        "draft_edit_url": html_draft,
    }
    with open(DOI_RECORD, "w", encoding="utf-8") as f:
        json.dump(public_record, f, indent=2)
    return public_record


def create_new_version_draft(token):
    if not os.path.exists(DOI_RECORD):
        raise FileNotFoundError(f"DOI record not found: {DOI_RECORD}")
    rec = json.load(open(DOI_RECORD, "r", encoding="utf-8"))
    dep_id = rec["deposition_id"]
    cur = api_json("GET", f"{API_BASE}/{dep_id}", token)
    concept_doi = cur.get("conceptdoi") or rec.get("concept_doi") or "10.5281/zenodo.24950758"

    latest_draft_url = cur.get("links", {}).get("latest_draft")
    draft = None
    if latest_draft_url and str(dep_id) not in latest_draft_url.rstrip("/").split("/")[-1:]:
        cand = api_json("GET", latest_draft_url, token)
        if cand.get("state") in ("unsubmitted", "inprogress") and not cand.get("submitted"):
            draft = cand
            print(f"Reusing existing unpublished draft ID={draft['id']}...")

    if draft is None:
        if cur.get("submitted") is False and cur.get("state") in ("unsubmitted", "inprogress"):
            draft = cur
            print(f"Using current unpublished draft ID={draft['id']}...")
        else:
            nv = api_json("POST", f"{API_BASE}/{dep_id}/actions/newversion", token)
            latest_draft_url = nv.get("links", {}).get("latest_draft")
            if latest_draft_url:
                draft = api_json("GET", latest_draft_url, token)
            else:
                draft = nv

    new_id = draft["id"]
    payload = load_metadata_payload()
    dep = api_json("PUT", f"{API_BASE}/{new_id}", token, payload)
    bucket_url = dep.get("links", {}).get("bucket")
    public_record = _write_doi_record(dep, concept_doi_fallback=concept_doi)
    print(f"Zenodo v{public_record['version']} draft ready: ID={new_id}, reserved DOI={public_record['doi']} ({public_record['doi_url']})")
    print(f"Concept DOI       : {public_record['concept_doi']} ({public_record['concept_doi_url']})")
    print(f"Draft review URL  : {public_record['draft_edit_url']}")
    return dep, bucket_url


def reserve_or_update_draft(token):
    payload = load_metadata_payload()
    if os.path.exists(DOI_RECORD):
        rec = json.load(open(DOI_RECORD, "r", encoding="utf-8"))
        dep_id = rec["deposition_id"]
        dep = api_json("PUT", f"{API_BASE}/{dep_id}", token, payload)
    else:
        dep = api_json("POST", API_BASE, token, payload)

    dep_id = dep["id"]
    bucket_url = dep.get("links", {}).get("bucket")
    public_record = _write_doi_record(dep)
    print(f"Zenodo draft ready: ID={dep_id}, reserved DOI={public_record['doi']} ({public_record['doi_url']})")
    print(f"Draft review URL  : {public_record['draft_edit_url']}")
    return dep, bucket_url


def upload_tarball(token, tar_path):
    if not os.path.exists(tar_path):
        raise FileNotFoundError(f"Archive not found: {tar_path}")
    dep, bucket_url = reserve_or_update_draft(token)
    dep_id = dep["id"]
    fname = os.path.basename(tar_path)

    # Remove all stale files in the draft (e.g. previous version tarballs) before uploading fresh copy
    for existing in dep.get("files", []):
        fid = existing["id"]
        efname = existing.get("filename", fid)
        print(f"Removing previous draft file {efname} ({fid})...")
        api_json("DELETE", f"{API_BASE}/{dep_id}/files/{fid}", token)

    if not bucket_url:
        dep = api_json("GET", f"{API_BASE}/{dep_id}", token)
        bucket_url = dep["links"]["bucket"]

    print(f"Streaming {fname} ({os.path.getsize(tar_path) / (1024*1024):.2f} MB) to Zenodo bucket...")
    # Pass Authorization header via curl -K stdin so the bearer token never appears on any command line
    curl_cfg = f'header = "Authorization: Bearer {token}"\n'
    res = subprocess.run(
        [
            "curl", "-sS", "--fail", "-X", "PUT",
            "-K", "-",
            "-H", "Content-Type: application/octet-stream",
            "--upload-file", tar_path,
            f"{bucket_url}/{fname}",
        ],
        input=curl_cfg,
        capture_output=True,
        text=True,
        check=True,
    )
    info = json.loads(res.stdout)
    print(f"Uploaded {info.get('key', fname)} (size={info.get('size')} bytes, md5={info.get('checksum')})")
    return info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--new-version", action="store_true", help="Create a new version draft from existing published deposition and reserve its DOI")
    ap.add_argument("--reserve-draft", action="store_true", help="Create or update draft metadata & pre-reserve DOI")
    ap.add_argument("--upload-tar", action="store_true", help="Upload dist/unalignable-arms-race-zenodo-v2.0.tar.gz to draft")
    ap.add_argument("--tar-path", default=DEFAULT_TAR)
    ap.add_argument("--publish", action="store_true", help="IRREVERSIBLE: publish the Zenodo deposition")
    args = ap.parse_args()

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        sys.exit("ERROR: Set ZENODO_TOKEN environment variable before running upload_to_zenodo.py.")

    if args.new_version:
        create_new_version_draft(token)
    if args.reserve_draft:
        reserve_or_update_draft(token)
    if args.upload_tar:
        upload_tarball(token, args.tar_path)
    if args.publish:
        rec = json.load(open(DOI_RECORD, "r", encoding="utf-8"))
        dep_id = rec["deposition_id"]
        pub = api_json("POST", f"{API_BASE}/{dep_id}/actions/publish", token)
        rec["doi"] = pub.get("doi") or rec.get("doi")
        rec["doi_url"] = f"https://doi.org/{rec['doi']}"
        if pub.get("conceptdoi"):
            rec["concept_doi"] = pub["conceptdoi"]
            rec["concept_doi_url"] = f"https://doi.org/{pub['conceptdoi']}"
        rec["version"] = pub.get("metadata", {}).get("version", rec.get("version", "2.0.0"))
        rec["state"] = pub.get("state")
        rec["submitted"] = pub.get("submitted")
        rec["published_url"] = pub.get("links", {}).get("record_html")
        with open(DOI_RECORD, "w", encoding="utf-8") as f:
            json.dump(rec, f, indent=2)
        print("PUBLISHED Zenodo record:", rec)


if __name__ == "__main__":
    main()
