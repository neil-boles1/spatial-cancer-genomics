#!/bin/bash --login
#SBATCH -p multicore
#SBATCH -n 3
#SBATCH -t 2-0
#SBATCH -a 5,8,9,10,14
#SBATCH -J infercnv_prepare
#SBATCH -o "output_directory (.out)"
#SBATCH -e "log_directory (.err)"

module purge
module load apps/gcc/R/4.5.0

PROJECT_DIR="$HOME/infercnv_analyses"
MANIFEST="$PROJECT_DIR/manifests/infercnv_manifest.tsv"
SCRIPT="$PROJECT_DIR/01_data_preparation/prepare_infercnv_object.R"

LINE=$(tail -n +2 "$MANIFEST" | sed -n "${SLURM_ARRAY_TASK_ID}p")

SAMPLE_ID=$(echo "$LINE" | cut -f1)
SEURAT_RDS=$(echo "$LINE" | cut -f2)

echo "Running sample: $SAMPLE_ID"
echo "RDS: $SEURAT_RDS"

if [ ! -f "$SEURAT_RDS" ]; then
    echo "Missing file: $SEURAT_RDS"
    exit 1
fi

which Rscript
Rscript -e 'cat("R ok\n"); library(Seurat); library(infercnv); cat("Packages ok\n")'

Rscript "$SCRIPT" \
  --seurat-rds "$SEURAT_RDS" \
  --sample-id "$SAMPLE_ID" \
  --normal-h5 "$PROJECT_DIR/refs/Visium_FFPE_Human_Normal_Prostate_filtered_feature_bc_matrix.h5" \
  --normal-markup "$PROJECT_DIR/refs/Normal_Markup.csv" \
  --gene-order "$PROJECT_DIR/refs/gene_order_file.txt" \
  --outdir-root "$PROJECT_DIR/results"

