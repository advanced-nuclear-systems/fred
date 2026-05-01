#!/usr/bin/env bash
# run.sh — run FRED then generate post-processing plots with pyfred
# Usage: bash run.sh
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FRED_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
FRED_EXE="${FRED_ROOT}/FRED1.5.1.x"
PLOT_DIR="${SCRIPT_DIR}"

# ---------------------------------------------------------------------------
# 1. Run FRED
# ---------------------------------------------------------------------------
echo "=== Running FRED ==="
echo "  Executable : ${FRED_EXE}"
echo "  Working dir: ${SCRIPT_DIR}"

cd "${SCRIPT_DIR}"

# remove all previous rstfrd and outfrd files 
rm -f rstfrd* outfrd*

# Use clean reference restart file
cp orig.rstfrd000000000000 rstfrd000000000000

t_start=$(date +%s)
"${FRED_EXE}"
t_end=$(date +%s)

elapsed=$(( t_end - t_start ))
elapsed_min=$(( elapsed / 60 ))
elapsed_sec=$(( elapsed % 60 ))
echo "=== FRED finished in ${elapsed_min}m ${elapsed_sec}s (${elapsed}s total) ==="

# ---------------------------------------------------------------------------
# 2. Post-processing with pyfred. Compare with ref_results folder plots 
# ---------------------------------------------------------------------------
# python3 "${SCRIPT_DIR}/plot_results.py"