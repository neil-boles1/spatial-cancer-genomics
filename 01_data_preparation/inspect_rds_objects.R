suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(SingleCellExperiment)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Usage: Rscript 01_data_preparation/inspect_rds_objects.R <spatial_rds> <reference_rds>")
}

spatial_path <- trimws(args[1])
ref_path <- trimws(args[2])

cat("Spatial path:   ", spatial_path, "\n")
cat("Reference path: ", ref_path, "\n\n")

if (!file.exists(spatial_path)) {
  stop(paste("Spatial RDS not found:", spatial_path))
}
if (!file.exists(ref_path)) {
  stop(paste("Reference RDS not found:", ref_path))
}

cat("Reading files...\n")
spatial_obj <- readRDS(spatial_path)
ref_obj <- readRDS(ref_path)

cat("\n===== SPATIAL OBJECT =====\n")
print(class(spatial_obj))

cat("\n===== REFERENCE OBJECT =====\n")
print(class(ref_obj))

# -----------------------------
# SPATIAL OBJECT: SEURAT
# -----------------------------
if ("Seurat" %in% class(spatial_obj)) {
  cat("\n===== SPATIAL SEURAT INFO =====\n")
  cat("Assays:\n")
  print(names(spatial_obj@assays))
  
  cat("\nDefault assay:\n")
  print(DefaultAssay(spatial_obj))
  
  cat("\nMetadata columns:\n")
  print(colnames(spatial_obj@meta.data))
  
  cat("\nReductions:\n")
  print(names(spatial_obj@reductions))
  
  cat("\nImages:\n")
  print(names(spatial_obj@images))
  
  if (length(spatial_obj@images) > 0) {
    img_name <- names(spatial_obj@images)[1]
    cat("\nTrying GetTissueCoordinates() on image:", img_name, "\n")
    coords <- GetTissueCoordinates(spatial_obj, image = img_name)
    cat("\nCoordinates preview:\n")
    print(head(coords))
    cat("\nCoordinate column names:\n")
    print(colnames(coords))
    cat("\nCoordinate dimensions:\n")
    print(dim(coords))
  }
}

# -----------------------------
# REFERENCE OBJECT: SEURAT
# -----------------------------
if ("Seurat" %in% class(ref_obj)) {
  cat("\n===== REFERENCE SEURAT INFO =====\n")
  cat("Assays:\n")
  print(names(ref_obj@assays))
  
  cat("\nDefault assay:\n")
  print(DefaultAssay(ref_obj))
  
  cat("\nMetadata columns:\n")
  print(colnames(ref_obj@meta.data))
  
  md_cols <- colnames(ref_obj@meta.data)
  for (nm in head(md_cols, 20)) {
    x <- ref_obj@meta.data[[nm]]
    if (is.character(x) || is.factor(x)) {
      cat("\nTop values for", nm, ":\n")
      print(head(sort(table(x), decreasing = TRUE), 20))
    }
  }
}

# -----------------------------
# REFERENCE OBJECT: SingleCellExperiment
# -----------------------------
if ("SingleCellExperiment" %in% class(ref_obj)) {
  cat("\n===== REFERENCE SCE INFO =====\n")
  
  cat("Assay names:\n")
  print(assayNames(ref_obj))
  
  cat("\ncolData columns:\n")
  print(colnames(colData(ref_obj)))
  
  cat("\nrowData columns:\n")
  print(colnames(rowData(ref_obj)))
  
  cat("\nDimensions of assays:\n")
  for (nm in assayNames(ref_obj)) {
    cat(nm, ": ")
    print(dim(assay(ref_obj, nm)))
  }
  
  cd <- as.data.frame(colData(ref_obj))
  md_cols <- colnames(cd)
  
  for (nm in head(md_cols, 30)) {
    x <- cd[[nm]]
    if (is.character(x) || is.factor(x)) {
      cat("\nTop values for", nm, ":\n")
      print(head(sort(table(x), decreasing = TRUE), 20))
    }
  }
}
