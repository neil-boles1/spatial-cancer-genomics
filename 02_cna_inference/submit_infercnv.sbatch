#!/bin/bash --login
#SBATCH -p multicore
#SBATCH -n 3
#SBATCH -t 4-0
#SBATCH -a 6
#SBATCH -J infercnv
#SBATCH -o logs/submit_infercnv_%A_%a.out
#SBATCH -e logs/submit_infercnv_%A_%a.err

module purge
module load apps/gcc/R/4.5.0

PROJECT_DIR="${SLURM_SUBMIT_DIR}"
MANIFEST="$PROJECT_DIR/config/infercnv_manifest.tsv"

LINE=$(tail -n +2 "$MANIFEST" | sed -n "${SLURM_ARRAY_TASK_ID}p")
SAMPLE_ID=$(echo "$LINE" | cut -f1 | tr -d '\r')

echo "Task ID: $SLURM_ARRAY_TASK_ID"
echo "Sample ID: $SAMPLE_ID"

Rscript "$PROJECT_DIR/02_cna_inference/run_infercnv.R" \
  --sample-id "$SAMPLE_ID" \
  --outdir-root "$PROJECT_DIR/results"




