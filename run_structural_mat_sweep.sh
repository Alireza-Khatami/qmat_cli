#!/usr/bin/env bash
# run_structural_mat_sweep.sh - Batch sweep for Structural MAT on smooth dataset
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_EXE="C:/ProgramData/anaconda3/python.exe"
DATA_DIR="C:/Users/alirz/Projects/Graphics/Neural QMAT/Data/smooth"
OUT_DIR="experiments/structural_mat_experiments/results"
PYTHON_SCRIPT="$SCRIPT_DIR/structural_mat_search.py"

echo "=========================================================================="
echo "Starting Structural MAT Sweep"
echo "Data Directory  : $DATA_DIR"
echo "Target Vertices : 40000:5000:1000 (descending: 40000:-5000:1000)"
echo "Samples Count   : 40000"
echo "Output Directory: $OUT_DIR"
echo "=========================================================================="

"$PYTHON_EXE" "$PYTHON_SCRIPT" \
    "$DATA_DIR" \
    --target-vertices "40000:5000:1000" \
    --samples 40000 \
    --out "$OUT_DIR" \
    --skip-existing

echo ""
echo "Structural MAT sweep completed successfully!"
