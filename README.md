# Spatial Transcriptomics and Cancer Clonal Evolution

Computational workflows for copy number alteration inference, clonal phylogenetic reconstruction and spatial cell-type deconvolution in primary prostate cancer.

## Project Overview

Developed during an MSc Bioinformatics and Systems Biology research project at the University of Manchester, this repository contains R and Bash workflows for analysing 10x Visium FFPE spatial transcriptomics data from 17 primary prostate cancer samples (GEO: [GSE278936](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278936)).

The project investigated tumour heterogeneity, clonal evolution and the composition of the tumour microenvironment using complementary computational approaches.

## Computational Workflow

| Stage | Methods and tools |
| --- | --- |
| Data preparation | Seurat, SingleCellExperiment, count matrix harmonisation, normal reference selection |
| CNA inference | inferCNV, denoising, hidden Markov model, Leiden subclustering |
| Clonal phylogeny | MEDICC2, copy number state conversion, clone filtering |
| Spatial deconvolution | CARD, single-cell reference integration, spatial cell-type proportions |
| High-performance computing | Bash, SLURM job arrays, Rscript, Conda |

### 1. Data Preparation

- Inspect spatial and single-cell reference objects, assays, metadata and coordinates.
- Harmonise tumour and normal prostate reference gene identifiers and count matrices.
- Construct inferCNV objects using spot annotations and genomic gene ordering.

### 2. Copy Number Alteration Inference

- Infer expression-derived copy number alterations using inferCNV.
- Apply denoising and hidden Markov model-based inference.
- Identify tumour subclusters using Leiden clustering and configurable resolution settings.

### 3. Clonal Phylogenetic Reconstruction

- Convert inferCNV HMM states into estimated total copy number profiles.
- Prepare clone assignments and filter small subclusters.
- Reconstruct copy number-based phylogenies using MEDICC2.

### 4. Spatial Cell-Type Deconvolution

- Integrate spatial expression matrices with an annotated single-cell prostate reference.
- Harmonise genes and filter reference cells and expression features.
- Estimate spatial cell-type proportions using CARD.
- Generate spatial pie charts and cell-type proportion visualisations, including custom ggplot2 functions.

## Technical Skills and Tools

| Category | Tools and methods |
| --- | --- |
| Programming | R, Bash |
| Spatial transcriptomics | Seurat, 10x Visium, SingleCellExperiment |
| Cancer genomics | inferCNV, CNA inference, HMM, Leiden clustering |
| Phylogenetics | MEDICC2, copy number-based clonal reconstruction |
| Tumour microenvironment | CARD, spatial deconvolution |
| Visualisation | ggplot2, reshape2, spatial proportion plots |
| Computing | Linux, HPC, SLURM, Conda, command-line interfaces |
| Version control | Git, GitHub |

## Repository Structure

| Directory | Description |
| --- | --- |
| [01_data_preparation](01_data_preparation/) | Object inspection and inferCNV input preparation |
| [02_cna_inference](02_cna_inference/) | Copy number inference and subclustering |
| [03_clonal_phylogeny](03_clonal_phylogeny/) | MEDICC2 input preparation and execution |
| [04_spatial_deconvolution](04_spatial_deconvolution/) | CARD analysis and spatial visualisation |
| [config](config/) | GEO sample identifiers |
| [docs](docs/) | Input requirements and HPC workflow documentation |

## High-Performance Computing

The workflows were developed for sample-level processing on a Linux HPC cluster using SLURM job arrays. R scripts accept command-line arguments, and submission scripts specify resource requirements, software environments and sample selection.

See the [HPC workflow documentation](docs/hpc_workflow.md) and [input data requirements](docs/input_data.md) for further details.

## Data Availability and Workflow Status

The repository is a portfolio of research methods. Original research objects, reference files and generated results are not distributed here. The scripts have been reorganised for readability and have not been revalidated following reorganisation. Cluster-specific software modules, sample manifests and analysis parameters require configuration before execution.

The MEDICC2 input preparation script retains attribution to its original author and includes project-specific adaptations.
