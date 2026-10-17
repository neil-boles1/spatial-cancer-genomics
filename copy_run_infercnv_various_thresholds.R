#!/usr/bin/env Rscript

pkgs <- c("infercnv")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing required packages: ",
    paste(missing_pkgs, collapse = ", "),
    ". Load the correct R module and install these packages before submitting the job."
  )
}

options(bitmapType = "cairo")
Sys.setenv("DISPLAY" = "")

suppressPackageStartupMessages({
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
sample_id <- get_arg("--sample-id")
outdir_root <- get_arg("--outdir-root", required = FALSE, default = "infercnv_runs")
cluster_by_groups <- toupper(get_arg("--cluster-by-groups", required = FALSE, default = "FALSE")) == "TRUE"
hmm_mode <- toupper(get_arg("--hmm", required = FALSE, default = "TRUE")) == "TRUE"

sample_outdir <- file.path(outdir_root, sample_id)
infercnv_obj_path <- file.path(sample_outdir, "preliminary.infercnv_obj")

if (!file.exists(infercnv_obj_path)) {
  stop("preliminary.infercnv_obj not found: ", infercnv_obj_path)
}

message("Loading preliminary infercnv object: ", infercnv_obj_path)
infercnv_obj <- readRDS(infercnv_obj_path)

thresholds <- c(0.000375)

message("Thresholds: ", paste(thresholds, collapse = ", "))

for (thresh in thresholds) {
  thresh_label <- format(thresh, scientific = FALSE, trim = TRUE)
  
  message("Running threshold: ", thresh_label)
  
  # remove leftover generic files from a previous failed run
  generic_files <- c(
    "infercnv_subclusters.png",
    "infercnv.preliminary.png",
    "infercnv.preliminary.observation_groupings.txt",
    "infercnv_subclusters.observation_groupings.txt"
  )
  
  for (f in generic_files) {
    fpath <- file.path(sample_outdir, f)
    if (file.exists(fpath)) file.remove(fpath)
  }
  
  infercnv::run(
    infercnv_obj,
    cutoff = 0.1,
    out_dir = sample_outdir,
    cluster_by_groups = cluster_by_groups,
    denoise = TRUE,
    HMM = hmm_mode,
    leiden_resolution = thresh,
    up_to_step = 17,
    write_phylo = FALSE
  )
  
  message("Files present after run: ", paste(list.files(sample_outdir), collapse = ", "))
  
  subclusters_png <- file.path(sample_outdir, "infercnv_subclusters.png")
  preliminary_png <- file.path(sample_outdir, "infercnv.preliminary.png")
  prelim_txt <- file.path(sample_outdir, "infercnv.preliminary.observation_groupings.txt")
  subclusters_txt <- file.path(sample_outdir, "infercnv_subclusters.observation_groupings.txt")
  
  if (file.exists(subclusters_png)) {
    message("Renaming subclusters PNG to threshold ", thresh_label)
    ok <- file.rename(
      subclusters_png,
      file.path(sample_outdir, paste0("infercnv_subclusters_", thresh_label, ".png"))
    )
    if (!ok) warning("Could not rename subclusters PNG for threshold ", thresh_label)
  } else {
    warning("No subclusters PNG produced for threshold ", thresh_label)
  }
  
  if (file.exists(preliminary_png)) {
    message("Renaming preliminary PNG to threshold ", thresh_label)
    ok <- file.rename(
      preliminary_png,
      file.path(sample_outdir, paste0("infercnv.preliminary_", thresh_label, ".png"))
    )
    if (!ok) warning("Could not rename preliminary PNG for threshold ", thresh_label)
  } else {
    warning("No preliminary PNG produced for threshold ", thresh_label)
  }
  
  if (file.exists(prelim_txt)) {
    ok <- file.rename(
      prelim_txt,
      file.path(sample_outdir, paste0("infercnv.preliminary.observation_groupings_", thresh_label, ".txt"))
    )
    if (!ok) warning("Could not rename preliminary grouping TXT for threshold ", thresh_label)
  }
  
  if (file.exists(subclusters_txt)) {
    ok <- file.rename(
      subclusters_txt,
      file.path(sample_outdir, paste0("infercnv_subclusters.observation_groupings_", thresh_label, ".txt"))
    )
    if (!ok) warning("Could not rename subclusters grouping TXT for threshold ", thresh_label)
  }
}

message("Finished sample: ", sample_id)
