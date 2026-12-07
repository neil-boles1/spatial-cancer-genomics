suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(SingleCellExperiment)
  library(CARD)
  library(ggplot2)
  library(reshape2)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript 04_spatial_deconvolution/run_card_deconvolution.R <spatial_rds> <reference_rds> <sample_id> <outdir>")
}

spatial_rds <- args[1]
reference_rds <- args[2]
sample_id <- args[3]
outdir <- args[4]

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("Reading objects...\n")
spatial_obj <- readRDS(spatial_rds)
ref_obj <- readRDS(reference_rds)

cat("Spatial class: ", paste(class(spatial_obj), collapse = ", "), "\n")
cat("Reference class: ", paste(class(ref_obj), collapse = ", "), "\n")

# -----------------------------
# SETTINGS
# -----------------------------
spatial_assay <- "Spatial"
ref_assay <- "counts"
ct_varname <- "celltype"
sample_varname <- "sample"

pie_colors <- c(
  "#FFD92F","#4DAF4A","#FCCDE5","#D9D9D9","#377EB8","#7FC97F","#BEAED4",
  "#FDC086","#FFFF99","#386CB0","#F0027F","#BF5B17","#666666","#1B9E77",
  "#D95F02","#7570B3","#E7298A","#66A61E","#E6AB02","#A6761D","#BABABA",
  "#80CDC1","#A6611A","#450A69FE","#d2433c"
)

# -----------------------------
# HELPER FUNCTIONS
# -----------------------------
CARD.visualize.prop_modified <- function(
  proportion,
  spatial_location,
  ct.visualize,
  colors = c("lightblue", "lightyellow", "red"),
  NumCols = 1,
  pointSize = 3.0
) {
  res_CARD <- as.data.frame(proportion)
  res_CARD <- res_CARD[, order(colnames(res_CARD)), drop = FALSE]
  location <- as.data.frame(spatial_location)

  if (!all(rownames(res_CARD) == rownames(location))) {
    stop("The rownames of proportion data do not match the rownames of spatial location data.")
  }

  res_CARD <- res_CARD[, ct.visualize, drop = FALSE]
  res_CARD$x <- as.numeric(location$x)
  res_CARD$y <- as.numeric(location$y)

  mData <- reshape2::melt(res_CARD, id.vars = c("x", "y"))
  colnames(mData)[3] <- "Cell_Type"

  p <- suppressMessages(
    ggplot(mData, aes(x = x, y = y)) +
      geom_point(aes(colour = value), size = pointSize) +
      scale_color_gradientn(colours = colors) +
      facet_wrap(~Cell_Type, ncol = NumCols) +
      coord_fixed() +
      theme(
        plot.margin = margin(0.1, 0.1, 0.1, 0.1, "cm"),
        panel.background = element_blank(),
        plot.background = element_blank(),
        panel.border = element_rect(colour = "grey89", fill = NA, linewidth = 0.5),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 11),
        strip.text = element_text(size = 12, face = "bold"),
        legend.key = element_rect(colour = "transparent", fill = "white"),
        legend.key.size = unit(0.45, "cm")
      )
  )

  return(p)
}

estimate_pie_radius <- function(spatial_location, frac = 0.45) {
  loc <- as.data.frame(spatial_location)
  xy <- as.matrix(loc[, c("x", "y")])

  d <- as.matrix(dist(xy))
  diag(d) <- NA_real_
  nn_dist <- apply(d, 1, min, na.rm = TRUE)

  nn_med <- median(nn_dist, na.rm = TRUE)
  radius <- nn_med * frac

  list(radius = radius, nn_median = nn_med, nn_summary = summary(nn_dist))
}

# -----------------------------
# SPATIAL: Seurat
# -----------------------------
if (!("Seurat" %in% class(spatial_obj))) {
  stop("Spatial object must be Seurat.")
}

if (!(spatial_assay %in% names(spatial_obj@assays))) {
  stop(paste("Spatial assay not found:", spatial_assay))
}

spatial_count <- LayerData(spatial_obj, assay = spatial_assay, layer = "counts")

if (length(spatial_obj@images) == 0) {
  stop("No image slot found in spatial Seurat object.")
}

img_name <- names(spatial_obj@images)[1]
coords <- GetTissueCoordinates(spatial_obj, image = img_name)

coord_cols <- colnames(coords)
xcol <- intersect(c("imagecol", "col", "x"), coord_cols)[1]
ycol <- intersect(c("imagerow", "row", "y"), coord_cols)[1]

if (is.na(xcol) || is.na(ycol)) {
  stop("Could not identify x/y coordinate columns from GetTissueCoordinates().")
}

spatial_location <- data.frame(
  x = coords[[xcol]],
  y = coords[[ycol]],
  row.names = rownames(coords)
)

common_spots <- intersect(colnames(spatial_count), rownames(spatial_location))
if (length(common_spots) == 0) {
  stop("No overlapping spot names between spatial counts and coordinates.")
}

spatial_count <- spatial_count[, common_spots, drop = FALSE]
spatial_location <- spatial_location[common_spots, , drop = FALSE]

cat("\nSpatial count dim:\n")
print(dim(spatial_count))
cat("Spatial location dim:\n")
print(dim(spatial_location))
cat("Coordinate ranges:\n")
print(range(spatial_location$x, na.rm = TRUE))
print(range(spatial_location$y, na.rm = TRUE))

# -----------------------------
# REFERENCE: SingleCellExperiment
# -----------------------------
if (!("SingleCellExperiment" %in% class(ref_obj))) {
  stop("Reference object must be SingleCellExperiment.")
}

if (!(ref_assay %in% assayNames(ref_obj))) {
  stop(paste("Reference assay not found:", ref_assay))
}

sc_count <- assay(ref_obj, ref_assay)
sc_meta <- as.data.frame(colData(ref_obj))
rownames(sc_meta) <- colnames(ref_obj)

if (!(ct_varname %in% colnames(sc_meta))) {
  stop(paste("Cell type column not found in reference colData:", ct_varname))
}

if (!(sample_varname %in% colnames(sc_meta))) {
  cat("sample_varname not found; creating constant sample column.\n")
  sc_meta[[sample_varname]] <- "sample1"
}

cat("\nReference count dim:\n")
print(dim(sc_count))

cat("\nReference cell type counts:\n")
print(sort(table(sc_meta[[ct_varname]]), decreasing = TRUE))

keep_cells <- !is.na(sc_meta[[ct_varname]]) & sc_meta[[ct_varname]] != ""
sc_meta <- sc_meta[keep_cells, , drop = FALSE]
sc_count <- sc_count[, rownames(sc_meta), drop = FALSE]

ct_tab <- table(sc_meta[[ct_varname]])
keep_ct <- names(ct_tab)[ct_tab >= 2]
sc_meta <- sc_meta[sc_meta[[ct_varname]] %in% keep_ct, , drop = FALSE]
sc_count <- sc_count[, rownames(sc_meta), drop = FALSE]

cat("\nReference cell type counts after filtering:\n")
print(sort(table(sc_meta[[ct_varname]]), decreasing = TRUE))

# -----------------------------
# GENE OVERLAP
# -----------------------------
common_genes <- intersect(rownames(sc_count), rownames(spatial_count))
cat("\nNumber of overlapping genes:", length(common_genes), "\n")

if (length(common_genes) < 120) {
  stop("Too few overlapping genes between reference and spatial matrices.")
}

sc_count <- sc_count[common_genes, , drop = FALSE]
spatial_count <- spatial_count[common_genes, , drop = FALSE]

keep_genes <- rowSums(sc_count > 0) >= 10 & rowSums(spatial_count > 0) >= 3
sc_count <- sc_count[keep_genes, , drop = FALSE]
spatial_count <- spatial_count[keep_genes, , drop = FALSE]

cat("Genes retained after expression filtering:", nrow(sc_count), "\n")

# -----------------------------
# CREATE CARD OBJECT
# -----------------------------
CARD_obj <- createCARDObject(
  sc_count = sc_count,
  sc_meta = sc_meta,
  spatial_count = spatial_count,
  spatial_location = spatial_location,
  ct.varname = ct_varname,
  ct.select = unique(sc_meta[[ct_varname]]),
  sample.varname = sample_varname,
  minCountGene = 100,
  minCountSpot = 5
)

CARD_obj <- CARD_deconvolution(CARD_object = CARD_obj)

# -----------------------------
# SAVE OUTPUTS
# -----------------------------
write.csv(
  CARD_obj@Proportion_CARD,
  file = file.path(outdir, paste0(sample_id, "_CARD_proportions.csv")),
  quote = FALSE
)

saveRDS(
  CARD_obj,
  file = file.path(outdir, paste0(sample_id, "_CARD_object.rds"))
)

# -----------------------------
# DIAGNOSTICS
# -----------------------------
cat("\nMean cell type proportions:\n")
print(sort(colMeans(CARD_obj@Proportion_CARD), decreasing = TRUE))

radius_info <- estimate_pie_radius(CARD_obj@spatial_location, frac = 0.45)
pie_radius <- radius_info$radius

cat("\nNearest-neighbour distance summary:\n")
print(radius_info$nn_summary)
cat("Median nearest-neighbour distance:", radius_info$nn_median, "\n")
cat("Using pie radius:", pie_radius, "\n")

# -----------------------------
# SAVE PLOTS
# -----------------------------
p1 <- CARD.visualize.pie(
  proportion = CARD_obj@Proportion_CARD,
  spatial_location = CARD_obj@spatial_location,
  colors = pie_colors,
  radius = pie_radius
)

ggsave(
  filename = file.path(outdir, paste0(sample_id, "_CARD_pie.pdf")),
  plot = p1,
  width = 10,
  height = 8
)

ggsave(
  filename = file.path(outdir, paste0(sample_id, "_CARD_pie.png")),
  plot = p1,
  width = 10,
  height = 8,
  dpi = 300
)

ct_visualize <- head(names(sort(colMeans(CARD_obj@Proportion_CARD), decreasing = TRUE)), 8)

p2 <- CARD.visualize.prop(
  proportion = CARD_obj@Proportion_CARD,
  spatial_location = CARD_obj@spatial_location,
  ct.visualize = ct_visualize,
  colors = c("lightblue", "lightyellow", "red"),
  NumCols = 4,
  pointSize = 3.0
)

ggsave(
  filename = file.path(outdir, paste0(sample_id, "_CARD_prop.pdf")),
  plot = p2,
  width = 12,
  height = 8
)

p2_mod <- CARD.visualize.prop_modified(
  proportion = CARD_obj@Proportion_CARD,
  spatial_location = CARD_obj@spatial_location,
  ct.visualize = ct_visualize,
  colors = c("lightblue", "lightyellow", "red"),
  NumCols = 4,
  pointSize = 3.0
)

ggsave(
  filename = file.path(outdir, paste0(sample_id, "_CARD_prop_modified.pdf")),
  plot = p2_mod,
  width = 12,
  height = 8
)

pdf(file.path(outdir, paste0(sample_id, "_CARD_prop_each_ct.pdf")), width = 7, height = 7)
for (cn in colnames(CARD_obj@Proportion_CARD)) {
  print(cn)
  print(
    CARD.visualize.prop(
      proportion = CARD_obj@Proportion_CARD,
      spatial_location = CARD_obj@spatial_location,
      ct.visualize = cn,
      colors = c("lightblue", "lightyellow", "red"),
      NumCols = 1,
      pointSize = 2.5
    )
  )
}
dev.off()

pdf(file.path(outdir, paste0(sample_id, "_CARD_prop_modified_each_ct.pdf")), width = 7, height = 7)
for (cn in colnames(CARD_obj@Proportion_CARD)) {
  print(cn)
  print(
    CARD.visualize.prop_modified(
      proportion = CARD_obj@Proportion_CARD,
      spatial_location = CARD_obj@spatial_location,
      ct.visualize = cn,
      colors = c("lightblue", "lightyellow", "red"),
      NumCols = 1,
      pointSize = 2.5
    )
  )
}
dev.off()

p3 <- CARD.visualize.Cor(CARD_obj@Proportion_CARD, colors = NULL)

ggsave(
  filename = file.path(outdir, paste0(sample_id, "_CARD_cor.pdf")),
  plot = p3,
  width = 9,
  height = 8
)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(outdir, paste0(sample_id, "_sessionInfo.txt"))
)

cat("\nFinished successfully.\n")
cat("Output directory:", outdir, "\n")
