#!/usr/bin/env bash
# ==============================================================================
# One-Command Reproduction Runner for the Zenodo Replication Package
# "Evolutionary arms races across unalignable mammalian host-virus interfaces"
#
# Usage:
#   bash zenodo/REPRODUCE.sh --from-results   # Fast (<30s): synthesis, tables, figures, lint, PDFs
#   bash zenodo/REPRODUCE.sh --from-scratch   # Full: re-runs HyPhy 3 WALRUS, S-PRIME, MAFFT, sims, then synthesis & PDFs
# ==============================================================================
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT_DIR}"

MODE="${1:---from-results}"
PYTHON_BIN="${PYTHON_BIN:-python3}"
HYPHY3_BIN="${HYPHY3_BIN:-hyphy3}"
MAFFT_BIN="${MAFFT_BIN:-mafft}"
THREADS="${THREADS:-8}"

echo "======================================================================"
echo "Unalignable Arms Race — Reproduction Pipeline (${MODE})"
echo "Workspace: ${ROOT_DIR}"
echo "======================================================================"

if [[ "${MODE}" == "--from-scratch" ]]; then
  echo "[1/5] Running primary HyPhy 3 WALRUS + S-PRIME across all 80 mammalian host-virus loci..."
  "${PYTHON_BIN}" scripts/run_option_a_batch.py --hyphy3 "${HYPHY3_BIN}" --threads "${THREADS}"

  echo "[2/5] Running neutral, Grantham-purifying, and planted-selection indel simulation suites & progressive MAFFT / --no-spr audits..."
  "${PYTHON_BIN}" scripts/run_remediation_analyses.py
  "${PYTHON_BIN}" scripts/run_v2_remediation.py
  "${PYTHON_BIN}" scripts/run_v3_purifying_sims.py
else
  echo "[1-2/5] Using pre-computed WALRUS, S-PRIME, MAFFT, and 75 indel simulation outputs in results/ (--from-results)."
fi

echo "[3/5] Running master quantitative synthesis across all 80 host-virus genes, 74 PDB complexes, and 75 simulations..."
"${PYTHON_BIN}" scripts/synthesize_option_a.py

echo "[4/5] Regenerating LaTeX tables (Table 1, S1-S4 Tables) and all 6 Type-42 vector PDF / 280-dpi PNG figures..."
"${PYTHON_BIN}" scripts/generate_science_tables.py
"${PYTHON_BIN}" scripts/generate_science_figures.py

if [[ -f "zenodo/prompts/03_lint_manuscript_style.py" ]]; then
  echo "[4b/5] Verifying deterministic scientific prose style rules (0 errors, 0 warnings)..."
  "${PYTHON_BIN}" zenodo/prompts/03_lint_manuscript_style.py --abstract-only manuscript/main.tex
  "${PYTHON_BIN}" zenodo/prompts/03_lint_manuscript_style.py manuscript/main.tex
  "${PYTHON_BIN}" zenodo/prompts/03_lint_manuscript_style.py manuscript/supplement.tex
fi

if command -v latexmk >/dev/null 2>&1; then
  echo "[5/5] Compiling manuscript/main.pdf and manuscript/supplement.pdf..."
  (
    cd manuscript
    latexmk -pdf -interaction=nonstopmode main.tex
    latexmk -pdf -interaction=nonstopmode supplement.tex
    if command -v gs >/dev/null 2>&1; then
      gs -dBATCH -dNOPAUSE -q -sDEVICE=pdfwrite -sOutputFile=science_combined.pdf main.pdf supplement.pdf
    fi
  )
else
  echo "[5/5] Skipping LaTeX PDF compilation (latexmk not found on PATH)."
fi

echo "======================================================================"
echo "Reproduction complete."
echo "  Master 80-Gene JSON: results/option_a_80gene_master_synthesis.json"
echo "  Tables             : manuscript/table1_summary.tex, manuscript/tables_supplement_generated.tex"
echo "  Figures            : manuscript/figures/*.pdf, figures/*.png"
echo "  Compiled PDFs      : manuscript/main.pdf, manuscript/supplement.pdf"
echo "======================================================================"
