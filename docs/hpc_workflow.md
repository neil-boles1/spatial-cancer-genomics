# HPC Workflow

The original workflows were developed for a Linux HPC environment using SLURM. The submission scripts retain cluster-specific module names and resource requests as examples of the original computing environment.

## Software

- R 4.5.0 (original HPC module)
- R packages: Seurat, SeuratObject, SingleCellExperiment, infercnv, argparse, CARD, ggplot2, reshape2
- Bash and SLURM
- Conda environment containing MEDICC2

## Workflow organisation

| Stage | Submission script |
| --- | --- |
| inferCNV preparation | `01_data_preparation/submit_infercnv_preparation.sbatch` |
| CNA inference | `02_cna_inference/submit_infercnv.sbatch` |
| MEDICC2 input preparation | `03_clonal_phylogeny/submit_medicc2_preparation.sbatch` |
| MEDICC2 execution | `03_clonal_phylogeny/submit_medicc2.sbatch` |
| CARD deconvolution | `04_spatial_deconvolution/submit_card.sbatch` |

The first four stages are sequential for each sample. CARD is a separate analytical branch using spatial and single-cell reference data.

## Configuration notes

- Submit from the project root and create the logs directory before submission.
- Supply the sample manifest and reference files described in the input documentation.
- Adjust SLURM array indices to match the desired manifest rows. The original indices reflect selected sample runs, not a complete cohort-wide execution plan.
- Match the inferCNV Leiden resolution to the threshold-specific grouping file used for MEDICC2 preparation. The original scripts contain different values (0.000375 and 0.003), reflecting different analysis settings.
- Confirm that the HMM gene prediction file corresponds to the selected clustering run.
- Adapt software module names and Conda environments to the target cluster.

These scripts are retained as examples of research computing workflows, not a tested end-to-end deployment.
