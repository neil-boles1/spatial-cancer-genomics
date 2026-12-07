#!/bin/bash --login
#SBATCH -p serial
#SBATCH -t 0-2
#SBATCH -a 8
#SBATCH -J medicc2_prepare
#SBATCH -o logs/submit_medicc2_preparation_%A_%a.out
#SBATCH -e logs/submit_medicc2_preparation_%A_%a.err

module purge
module load apps/gcc/R/4.5.0

PROJECT_DIR="${SLURM_SUBMIT_DIR}"
MANIFEST="$PROJECT_DIR/config/infercnv_manifest.tsv"

# Get sample from manifest
LINE=$(tail -n +2 "$MANIFEST" | sed -n "${SLURM_ARRAY_TASK_ID}p")
SAMPLE_ID=$(echo "$LINE" | cut -f1 | tr -d '\r')

THRESH="0.003"
OUTDIR="$PROJECT_DIR/results/$SAMPLE_ID"

GENEDAT="$OUTDIR/17_HMM_predHMMi6.leiden.hmm_mode-subclusters.pred_cnv_genes.dat"

echo "Task ID: $SLURM_ARRAY_TASK_ID"
echo "Sample ID: $SAMPLE_ID"
echo "Gene file: $GENEDAT"

# sanity checks
if [ ! -f "$GENEDAT" ]; then
  echo "ERROR: gene data file not found"
  exit 1
fi

if [ ! -f "$OUTDIR/infercnv_subclusters.observation_groupings_${THRESH}.txt" ]; then
  echo "ERROR: observation grouping file not found"
  exit 1
fi

Rscript "$PROJECT_DIR/03_clonal_phylogeny/prepare_medicc2_input.R" \
  --name "$SAMPLE_ID" \
  --genedat "$GENEDAT" \
  --threshold "$THRESH" \
  --outdir "$OUTDIR"

echo "MEDICC2 prep complete for $SAMPLE_ID"




