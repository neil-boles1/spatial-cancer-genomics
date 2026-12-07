# Input Data Requirements

## Sample configuration

`config/samples.txt` lists 17 GEO sample identifiers. The SLURM scripts separately expect `config/infercnv_manifest.tsv`, a tab-delimited file with a header, sample identifiers in column 1 and spatial Seurat RDS paths in column 2. The original manifest is not included.

## inferCNV preparation

| Input | Expected format |
| --- | --- |
| Tumour spatial data | Seurat RDS object; Spatial assay and counts layer by default |
| Normal prostate reference | `refs/Visium_FFPE_Human_Normal_Prostate_filtered_feature_bc_matrix.h5` |
| Normal spot annotations | `refs/Normal_Markup.csv`, with Barcode and Path columns; Path must identify Normal spots |
| Gene ordering | `refs/gene_order_file.txt`, gene identifiers and genomic coordinates compatible with inferCNV |

The preparation script saves a preliminary inferCNV object, spot annotations and shared gene identifiers in the sample results directory.

## MEDICC2 preparation

Inputs are the inferCNV HMM gene prediction table and the threshold-specific subcluster observation grouping file. The gene table must contain `state`, `cell_group_name`, `gene`, `chr`, `start` and `end` columns. The grouping file must provide spot identifiers and `Annotation.Group`.

The preparation script maps HMM states 1–6 to estimated total copy numbers 0–5, fills missing copy number entries with 2 and excludes clones with fewer than five spots from the MEDICC2 input. These are original analytical assumptions, not independently validated DNA copy number measurements.

The MEDICC2 table contains `sample_id`, `chrom`, `start`, `end` and `cn` columns.

## CARD deconvolution

- Spatial Seurat RDS with raw counts in the Spatial assay and tissue coordinates.
- SingleCellExperiment reference (`refs/prostate_portal_300921.RDS`) with a counts assay and celltype metadata; sample metadata is used when available.

Outputs include estimated cell-type proportions, a CARD object and spatial visualisations.

## Data availability

Research data and intermediate outputs are excluded from the repository. Genome assembly compatibility and reference provenance should be checked before any new analysis.
