#!/usr/bin/env Rscript

# Script to prepare output from manual clustering of InferCNV output for MEDICC2 analysis
# 30.08.23
# Maria Jakobsdottir <maria.jakobsdottir@manchester.ac.uk>

################################################################################
# Argument parsing
suppressPackageStartupMessages(library("argparse"))
parser <- ArgumentParser(description = "A script to prepare for MEDICC2 analysis")

# Specify desired options
parser$add_argument("-n","--name", type = "character",
                    help = "A sample name without spaces")

parser$add_argument("-g","--genedat", type = "character",
                    help = "Full path to your gene data file")

parser$add_argument("-t","--threshold", type = "character",
                    help = "Threshold used for observation grouping file")

parser$add_argument("-o","--outdir", type = "character",
                    help = "Path to output directory")

args <- parser$parse_args()

for(i in 1:4){
  if(is.null(args[[i]])){
    print("One or more arguments are missing with no default. Type 'prepare_medicc2_input.R --help' for help and try again.")
    stop()
  }
}

################################################################################
# Actual script

# Get arguments
sample_name <- args$name
output_directory <- args$outdir
gene_dat <- args$genedat
thresh <- args$threshold

cat("==== ARGUMENTS ====\n")
cat("sample_name:", sample_name, "\n")
cat("output_directory:", output_directory, "\n")
cat("gene_dat:", gene_dat, "\n")
cat("threshold:", thresh, "\n\n")

# Prepare MEDICC2 input
# Manually assigned clusters
manual_genes <- read.delim(gene_dat, sep = "\t", header = TRUE, stringsAsFactors = FALSE)

cat("==== manual_genes dimensions ====\n")
print(dim(manual_genes))
cat("\n==== manual_genes column names ====\n")
print(colnames(manual_genes))
cat("\n")

manual_genes$CN <- NA
manual_genes$Type <- NA
manual_genes$Type2 <- NA

for(i in 1:nrow(manual_genes)){
  if(manual_genes$state[i] == 1){
    manual_genes$CN[i] <- 0
    manual_genes$Type[i] <- "Loss"
    manual_genes$Type2[i] <- "Biallelic Loss"
  }else if(manual_genes$state[i] == 2){
    manual_genes$CN[i] <- 1
    manual_genes$Type[i] <- "Loss"
    manual_genes$Type2[i] <- "Single Loss"
  }else if(manual_genes$state[i] == 3){
    manual_genes$CN[i] <- 2
    manual_genes$Type[i] <- "Neutral"
    manual_genes$Type2[i] <- "Neutral"
  }else if(manual_genes$state[i] == 4){
    manual_genes$CN[i] <- 3
    manual_genes$Type[i] <- "Gain"
    manual_genes$Type2[i] <- "Single Gain"
  }else if(manual_genes$state[i] == 5){
    manual_genes$CN[i] <- 4
    manual_genes$Type[i] <- "Gain"
    manual_genes$Type2[i] <- "Double Gain"
  }else if(manual_genes$state[i] == 6){
    manual_genes$CN[i] <- 5
    manual_genes$Type[i] <- "Gain"
    manual_genes$Type2[i] <- "High Level Gain (3+)"
  }
}

manual_genes$length <- (manual_genes$end - manual_genes$start) + 1

# Remove normal reference if present
manual_genes$cell_group_name2 <- gsub("\\..*", "", manual_genes$cell_group_name)
manual_genes <- manual_genes[!(manual_genes$cell_group_name2 %in% "Visium_10X_Normal_Human_Prostate"), ]

cat("==== manual_genes raw cell_group_name (first unique values) ====\n")
print(head(unique(manual_genes$cell_group_name), 20))
cat("\n")

# Derive clone labels from cell_group_name
tmp_gene_ids <- gsub(".*_s", "", manual_genes$cell_group_name)

cat("==== extracted IDs from manual_genes ====\n")
print(head(unique(tmp_gene_ids), 20))
cat("\n==== numeric IDs from manual_genes ====\n")
print(head(unique(as.numeric(tmp_gene_ids)), 20))
cat("\n")

manual_genes$cell_group_name2 <- paste0("Clone ", LETTERS[as.numeric(tmp_gene_ids)])
manual_genes$sample_id <- manual_genes$cell_group_name2

cat("==== sample_id table in manual_genes BEFORE filtering ====\n")
print(table(manual_genes$sample_id, useNA = "ifany"))
cat("\n")

####################################
## read observation grouping file
obs_file <- paste0(output_directory, "/infercnv_subclusters.observation_groupings_", thresh, ".txt")
observations <- read.table(obs_file, sep = " ", header = TRUE, stringsAsFactors = FALSE)

cat("==== observations dimensions ====\n")
print(dim(observations))
cat("\n==== observations column names ====\n")
print(colnames(observations))
cat("\n")

cat("==== observations raw Annotation.Group (first unique values) ====\n")
print(head(unique(observations$Annotation.Group), 20))
cat("\n")

tmp_obs_ids <- as.numeric(observations$Annotation.Group)

cat("==== numeric Annotation.Group IDs from observations ====\n")
print(head(unique(tmp_obs_ids), 20))
cat("\n")

manual_clusters <- data.frame(
  Barcode = row.names(observations),
  Node = paste0("Clone ", LETTERS[tmp_obs_ids]),
  stringsAsFactors = FALSE
)

write.table(
  manual_clusters,
  file = paste0(output_directory, "/", sample_name, "_medicc2_clone_assignments.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("==== Node table in manual_clusters BEFORE filtering ====\n")
print(table(manual_clusters$Node, useNA = "ifany"))
cat("\n")

####################################
## code to remove clones having fewer than threshold spots
## you set this to < 0 for testing, so this should keep all clones
manual_clusters <- manual_clusters[
  !(manual_clusters$Node %in% names(table(manual_clusters$Node)[table(manual_clusters$Node) < 5])),
]

cat("==== Node table in manual_clusters AFTER filtering ====\n")
print(table(manual_clusters$Node, useNA = "ifany"))
cat("\n")

# keep only clones present in manual_clusters
manual_genes <- manual_genes[manual_genes$sample_id %in% names(table(manual_clusters$Node)), ]

cat("==== sample_id table in manual_genes AFTER filtering ====\n")
print(table(manual_genes$sample_id, useNA = "ifany"))
cat("\n")

##############################
# sanity checks
if(nrow(manual_genes) == 0){
  stop("No rows remain in manual_genes after filtering.")
}

if(length(unique(manual_genes$sample_id)) == 0){
  stop("No sample_id values remain after filtering.")
}

cat("==== unique sample_ids retained ====\n")
print(unique(manual_genes$sample_id))
cat("\n")

# Build full MEDICC2 input table using sample_id consistently
n_genes <- length(unique(manual_genes$gene))
n_samples <- length(unique(manual_genes$sample_id))

cat("==== counts for output table ====\n")
cat("n_genes:", n_genes, "\n")
cat("n_samples:", n_samples, "\n\n")

hypoxia_manual_gene_full_medicc2_full <- as.data.frame(
  matrix(
    nrow = n_genes * n_samples,
    ncol = 5
  ),
  stringsAsFactors = FALSE
)

colnames(hypoxia_manual_gene_full_medicc2_full) <- c("sample_id", "gene", "chrom", "start", "end")
hypoxia_manual_gene_full_medicc2_full$sample_id <- rep(sort(unique(manual_genes$sample_id)), n_genes)

gene_list <- unique(manual_genes$gene)

for(i in seq_along(gene_list)){
  tmp_gene <- gene_list[i]
  tmp_cn <- subset(manual_genes, gene == tmp_gene)
  tmp_cn <- tmp_cn[1, ]

  row_start <- 1 + ((i - 1) * n_samples)
  row_end <- i * n_samples

  hypoxia_manual_gene_full_medicc2_full[row_start:row_end, c("gene", "chrom", "start", "end")] <-
    tmp_cn[, c("gene", "chr", "start", "end")]
}

cat("==== dimensions before merge ====\n")
print(dim(hypoxia_manual_gene_full_medicc2_full))
cat("\n")

hypoxia_manual_gene_full_medicc2_full <- merge(
  hypoxia_manual_gene_full_medicc2_full,
  manual_genes[, c("sample_id", "gene", "chr", "start", "end", "CN")],
  by.x = c("sample_id", "gene", "chrom", "start", "end"),
  by.y = c("sample_id", "gene", "chr", "start", "end"),
  all = TRUE
)

cat("==== dimensions after merge ====\n")
print(dim(hypoxia_manual_gene_full_medicc2_full))
cat("\n")

for(i in 1:nrow(hypoxia_manual_gene_full_medicc2_full)){
  if(is.na(hypoxia_manual_gene_full_medicc2_full$CN[i])){
    hypoxia_manual_gene_full_medicc2_full$CN[i] <- 2
  }
}

colnames(hypoxia_manual_gene_full_medicc2_full) <- c("sample_id", "gene", "chrom", "start", "end", "cn")
hypoxia_manual_gene_full_medicc2_full <- hypoxia_manual_gene_full_medicc2_full[, c("sample_id", "chrom", "start", "end", "cn")]

cat("==== final output sample_id table ====\n")
print(table(hypoxia_manual_gene_full_medicc2_full$sample_id, useNA = "ifany"))
cat("\n")

cat("==== final output first rows ====\n")
print(head(hypoxia_manual_gene_full_medicc2_full))
cat("\n")

write.table(
  hypoxia_manual_gene_full_medicc2_full,
  paste0(output_directory, "/", sample_name, "_full_manual_gene_regions_for_medicc2.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("==== MEDICC2 prep complete ====\n")
cat("Output written to:",
    paste0(output_directory, "/", sample_name, "_full_manual_gene_regions_for_medicc2.tsv"),
    "\n")
