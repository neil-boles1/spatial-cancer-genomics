#!/bin/bash --login
#SBATCH -p multicore
#SBATCH -n 3
#SBATCH -t 4-0
#SBATCH -a 6
#SBATCH -J infercnv
#SBATCH -o "output_directory (.out)"
#SBATCH -e "log_directory (.err)"

module purge
module load apps/gcc/R/4.5.0

PROJECT_DIR="$HOME/infercnv_analyses"
MANIFEST="$PROJECT_DIR/manifests/infercnv_manifest.tsv"

LINE=$(tail -n +2 "$MANIFEST" | sed -n "${SLURM_ARRAY_TASK_ID}p")
SAMPLE_ID=$(echo "$LINE" | cut -f1 | tr -d '\r')

echo "Task ID: $SLURM_ARRAY_TASK_ID"
echo "Sample ID: $SAMPLE_ID"

Rscript "$PROJECT_DIR/scripts/run_infercnv_various_thresholds.R" \
  --sample-id "$SAMPLE_ID" \
  --outdir-root "$PROJECT_DIR/results"
