#!/bin/bash --login
#SBATCH -p serial
#SBATCH -t 0-3
#SBATCH -a 4,7,9,17
#SBATCH -J medicc2
#SBATCH -o /mnt/iusers01/fatpou01/bmh01/msc-bioinf-2025-2026/t24935nb/infercnv_analyses/logs/medicc2_run_%A_%a.out
#SBATCH -e /mnt/iusers01/fatpou01/bmh01/msc-bioinf-2025-2026/t24935nb/infercnv_analyses/logs/medicc2_run_%A_%a.err

set -euxo pipefail

module purge
module load apps/binapps/anaconda3/2022.10
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate MEDICC2

PROJECT_DIR="$HOME/infercnv_analyses"
MANIFEST="$PROJECT_DIR/manifests/infercnv_manifest.tsv"

# Get sample from manifest
LINE=$(tail -n +2 "$MANIFEST" | sed -n "${SLURM_ARRAY_TASK_ID}p")
SAMPLE_ID=$(echo "$LINE" | cut -f1 | tr -d '\r')

INPUT_DIR="$PROJECT_DIR/results/$SAMPLE_ID"
OUTPUT_DIR="$INPUT_DIR/MEDICC2_Results"
INPUT_FILE="$INPUT_DIR/${SAMPLE_ID}_full_manual_gene_regions_for_medicc2.tsv"

echo "Task ID: $SLURM_ARRAY_TASK_ID"
echo "Sample ID: $SAMPLE_ID"
echo "INPUT_FILE=$INPUT_FILE"
echo "OUTPUT_DIR=$OUTPUT_DIR"

mkdir -p "$OUTPUT_DIR"

# sanity checks
if [ -z "$SAMPLE_ID" ]; then
  echo "ERROR: failed to read SAMPLE_ID from manifest"
  exit 1
fi

if [ ! -f "$INPUT_FILE" ]; then
  echo "ERROR: input file not found: $INPUT_FILE"
  exit 1
fi

which medicc2
python --version
medicc2 --help | head

ls -l "$INPUT_FILE"
head -n 5 "$INPUT_FILE"

medicc2 "$INPUT_FILE" "$OUTPUT_DIR" \
  -a cn \
  --input-type t \
  --total-copy-numbers \
  --events \
  -v \
  --regions-bed default \
  --plot both

echo "MEDICC2 run complete for $SAMPLE_ID"
