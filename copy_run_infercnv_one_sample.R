#!/usr/bin/env Rscript

pkgs <- c("Seurat", "infercnv")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing required packages: ",
    paste(missing_pkgs, collapse = ", "),
    ". Load the correct R module and install these packages before submitting the job."
  )
}

suppressPackageStartupMessages({
  library(Seurat)
  library(infercnv)
})

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, required = TRUE, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) {
    if (required) stop(paste("Missing required argument:", flag))
    return(default)
  }
  if (idx == length(args)) stop(paste("No value provided for", flag))
  args[idx + 1]
}

# -----------------------------
# CLI args
# -----------------------------
seurat_rds <- get_arg("--seurat-rds")
sample_id <- get_arg("--sample-id")
normal_h5 <- get_arg("--normal-h5")
normal_markup <- get_arg("--normal-markup")
gene_order <- get_arg("--gene-order")
outdir_root <- get_arg("--outdir-root", required = FALSE, default = "infercnv_runs")
assay_name <- get_arg("--assay", required = FALSE, default = "Spatial")
layer_name <- get_arg("--layer", required = FALSE, default = "counts")

sample_outdir <- file.path(outdir_root, sample_id)
dir.create(sample_outdir, recursive = TRUE, showWarnings = FALSE)

message("Loading Seurat object: ", seurat_rds)
obj <- readRDS(seurat_rds)

# -----------------------------
# 1) Get raw counts
# -----------------------------
tumour_counts <- GetAssayData(
  obj, 
  assay = assay_name,
  layer = layer_name
)

normal_counts <- Read10X_h5(normal_h5)

# If Read10X_h5 returns a list, prefer Gene Expression if present
if (is.list(normal_counts)) {
  if ("Gene Expression" %in% names(normal_counts)) {
    normal_counts <- normal_counts[["Gene Expression"]]
  } else {
    normal_counts <- normal_counts[[1]]
  }
}

# -----------------------------
# 2) Read markup CSV and keep only normal spots
# -----------------------------
normal_markup_df <- read.csv(normal_markup, stringsAsFactors = FALSE)

if(!all(c("Barcode", "Path") %in% colnames(normal_markup_df))) {
  stop("normal_markup_csv must contain columns named 'Barcode' and 'Path'")
}
normal_barcodes <- normal_markup_df$Barcode[
  normal_markup_df$Path == "Normal"
]

message("Normal barcodes retained: ", length(normal_barcodes))
message("First few normal barcodes: ", paste(head(normal_barcodes), collapse = ", "))

normal_counts <- normal_counts[, colnames(normal_counts) %in% normal_barcodes, drop = FALSE]

message("Normal count matrix dims after filtering: ", paste(dim(normal_counts), collapse = " x "))
message("First few filtered normal cols: ", paste(head(colnames(normal_counts)), collapse = ", "))

# -----------------------------
# 3) Keep shared genes only
# -----------------------------
message("First few tumour genes before harmonisation:")
print(head(rownames(tumour_counts)))

message("First few normal genes before harmonisation:")
print(head(rownames(normal_counts)))

# Optional: strip Ensembl version suffixes if present
rownames(tumour_counts) <- sub("\\..*$", "", rownames(tumour_counts))
rownames(normal_counts) <- sub("\\..*$", "", rownames(normal_counts))

common_genes <- intersect(rownames(tumour_counts), rownames(normal_counts))

message("Shared genes found: ", length(common_genes))

if (length(common_genes) == 0) {
  message("First few tumour genes after harmonisation:")
  print(head(rownames(tumour_counts)))
  message("First few normal genes after harmonisation:")
  print(head(rownames(normal_counts)))
  stop("No shared genes between tumour and normal matrices")
}

tumour_counts <- tumour_counts[common_genes, , drop = FALSE]
normal_counts <- normal_counts[common_genes, , drop = FALSE]

# -----------------------------
# 4) Prefix barcodes so tumour and normal do not collide
# -----------------------------
colnames(tumour_counts) <- paste0("tumour_", colnames(tumour_counts))
colnames(normal_counts) <- paste0("normal_", colnames(normal_counts))

# -----------------------------
# 5) Combine count matrices
# -----------------------------
combined_counts <- cbind(tumour_counts, normal_counts)

# -----------------------------
# 6) Define tumour groups from Seurat clusters
# -----------------------------
obj$infercnv_group <- paste0("tumor_cluster_", Idents(obj))

# -----------------------------
# 7) Build annotation table
# -----------------------------
tumour_annots <- data.frame(
  spot = paste0("tumour_", colnames(obj)),
  group = as.character(obj$infercnv_group),
  stringsAsFactors = FALSE
)

normal_annots <- data.frame(
  spot = colnames(normal_counts),
  group = "normal_prostate",
  stringsAsFactors = FALSE
)

annots <- rbind(tumour_annots, normal_annots)
annots <- annots[match(colnames(combined_counts), annots$spot), ]

stopifnot(identical(annots$spot, colnames(combined_counts)))
stopifnot(!any(is.na(annots$group)))

message("Annotation group counts:")
print(table(annots$group, useNA = "ifany"))
message("Combined matrix dims: ", paste(dim(combined_counts), collapse = " x "))
print(head(annots))
print(tail(annots))

# -----------------------------
# 8) Write annotation file
# -----------------------------
annots_file <- file.path(sample_outdir, "infercnv_annotations.txt")

write.table(
  annots,
  file = annots_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

# -----------------------------
# 9) Create inferCNV object
# -----------------------------
infercnv_obj <- CreateInfercnvObject(
  raw_counts_matrix = combined_counts,
  annotations_file = annots_file,
  delim = "\t",
  gene_order_file = gene_order,
  ref_group_names = "normal_prostate"
)

writeLines(common_genes, file.path(sample_outdir, "common_genes.txt"))
saveRDS(infercnv_obj, file.path(sample_outdir, "preliminary.infercnv_obj"))
message("Saved preliminary infercnv object for: ", sample_id)