#!/usr/bin/env bash
# =============================================================================
#  run_pipeline.sh  —  MicroSTRESSdb full pipeline
# =============================================================================
#
#  Runs the complete three-stage workflow:
#    1. blast2STRESS.py   — BLAST all genomes in input/ against the DB
#    2. compute_spi_v2.py — compute the four-component Stress Potential Index
#    3. ecological_comparison.py — produce the interactive ecological report
#
#  Usage:
#    bash run_pipeline.sh
#
#  To run in the background and keep a log (recommended for large datasets):
#    tmux new-session -d -s microstress \
#         "bash run_pipeline.sh 2>&1 | tee pipeline.log"
#
# =============================================================================
#  CONFIGURE THESE VARIABLES
# =============================================================================

# Conda environment name
CONDA_ENV="MicroStressDB"

# Number of CPU threads for BLAST (default: half of available cores)
THREADS=$(( $(nproc) / 2 ))

# Minimum BLAST identity threshold for SPI computation (%)
# 70% is recommended — lower values cause a ceiling effect in the function score
THRESHOLD=70

# Stress categories to exclude from BLAST DB and SPI computation
# "Plant Hormone" is excluded because it modulates plant signalling indirectly
# rather than directly counteracting an abiotic stress
EXCLUDE_STRESS="Plant Hormone"

# Genera to include in the ecological comparison report (comma-separated)
# Leave empty ("") to include all genera in sample_metadata.csv
GENERA="Burkholderia,Pseudomonas"

# Output paths
SPI_CSV="output/tables/spi_scores.csv"
REPORT_HTML="output/reports/ecological_comparison.html"

# =============================================================================
#  DO NOT EDIT BELOW THIS LINE
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# Activate conda environment
eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV"

echo "============================================================"
echo "  MicroSTRESSdb Pipeline"
echo "  Started : $(date '+%Y-%m-%d %H:%M:%S')"
echo "  Threads : $THREADS"
echo "  Threshold: ${THRESHOLD}%  |  Excluding: ${EXCLUDE_STRESS}"
echo "  Genera  : ${GENERA:-all}"
echo "============================================================"

# ── Step 1: BLAST search ──────────────────────────────────────────────────────
echo ""
echo "[1/3] Running BLAST (blast2STRESS.py) ..."
echo "      Input: input/  |  Threads: $THREADS"
python3 blast2STRESS.py \
    --input   input \
    --threads "$THREADS" \
    --exclude-stress "$EXCLUDE_STRESS"
echo "      BLAST complete."

# ── Step 2: Compute SPI ───────────────────────────────────────────────────────
echo ""
echo "[2/3] Computing Stress Potential Index (compute_spi_v2.py) ..."
echo "      Threshold: ${THRESHOLD}%  |  Output: $SPI_CSV"
python3 compute_spi_v2.py \
    --threshold "$THRESHOLD" \
    --exclude-stress "$EXCLUDE_STRESS" \
    --out      "$SPI_CSV"
echo "      SPI computation complete."

# ── Step 3: Ecological comparison report ─────────────────────────────────────
echo ""
echo "[3/3] Generating ecological comparison report (ecological_comparison.py) ..."
GENERA_ARG=""
if [ -n "$GENERA" ]; then
    GENERA_ARG="--genera $GENERA"
fi
python3 ecological_comparison.py \
    --spi        "$SPI_CSV" \
    --min-pident "$THRESHOLD" \
    --out-html   "$REPORT_HTML" \
    $GENERA_ARG
echo "      Report complete."

# ── Summary ───────────────────────────────────────────────────────────────────
echo ""
echo "============================================================"
echo "  Pipeline complete: $(date '+%Y-%m-%d %H:%M:%S')"
echo ""
echo "  Ecological report : $REPORT_HTML"
echo "  SPI scores        : $SPI_CSV"
echo "  Per-sample reports: output/reports/samples/"
echo "  Summary report    : output/reports/summary.html"
echo "============================================================"
