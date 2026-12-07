#!/bin/bash --login
#SBATCH -p multicore
#SBATCH -n 2
#SBATCH -a 18
#SBATCH -t 0-2
#SBATCH -J CARD
#SBATCH -o logs/submit_card_%A_%a.out
#SBATCH -e logs/submit_card_%A_%a.err

set -euo pipefail

module purge
module load apps/gcc/R/4.5.0

PROJECT_DIR="${SLURM_SUBMIT_DIR}"
MANIFEST="$PROJECT_DIR/config/infercnv_manifest.tsv"
REF_RDS="$PROJECT_DIR/refs/prostate_portal_300921.RDS"

# Get sample info from manifest
LINE=$(tail -n +2 "$MANIFEST" | sed -n "${SLURM_ARRAY_TASK_ID}p")

if [ -z "${LINE:-}" ]; then
  echo "ERROR: no manifest entry for task ID $SLURM_ARRAY_TASK_ID"
  exit 1
fi

SAMPLE_ID=$(echo "$LINE" | cut -f1 | tr -d '\r')
SPATIAL_RDS=$(echo "$LINE" | cut -f2 | tr -d '\r')

OUTDIR="$PROJECT_DIR/results/${SAMPLE_ID}/CARD"

echo "Task ID: $SLURM_ARRAY_TASK_ID"
echo "Sample ID: $SAMPLE_ID"
echo "Spatial RDS: $SPATIAL_RDS"
echo "Reference RDS: $REF_RDS"
echo "Output dir: $OUTDIR"

# sanity checks
if [ -z "${SAMPLE_ID:-}" ]; then
  echo "ERROR: failed to parse SAMPLE_ID from manifest"
  exit 1
fi

if [ -z "${SPATIAL_RDS:-}" ]; then
  echo "ERROR: failed to parse SPATIAL_RDS from manifest"
  exit 1
fi

if [ ! -f "$SPATIAL_RDS" ]; then
  echo "ERROR: spatial RDS not found: $SPATIAL_RDS"
  exit 1
fi

if [ ! -f "$REF_RDS" ]; then
  echo "ERROR: reference RDS not found: $REF_RDS"
  exit 1
fi

mkdir -p "$OUTDIR"

Rscript "$PROJECT_DIR/04_spatial_deconvolution/run_card_deconvolution.R" \
  "$SPATIAL_RDS" \
  "$REF_RDS" \
  "$SAMPLE_ID" \
  "$OUTDIR"

echo "CARD complete for $SAMPLE_ID"




