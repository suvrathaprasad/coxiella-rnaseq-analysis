#!/usr/bin/env Rscript
# -------------------------------------------------------------------------------
# run_deseq2.R : DESeq2 (~ model) for the Coxiella culture-model experiment
#
# Takes the counts from nf-core/rnaseq's deseq2.dds.RData, rebuilds a fresh
# DESeqDataSet with the real design, runs the contrasts, and writes
#   1. SECTION_7/<comparison>/...  in the layout run_enrichment.R / run_tables.R
#      read (same file names and columns as run_pca_deseq2.R wrote)
#   2. deseq2_results/             DE tables per contrast, normalized counts, dds.rds
#
# Naming note: the mycoPCLS scripts expect "control" and "infected" columns and a
# "dpi" token in the file names. Here "control" = the reference group of the
# contrast, "infected" = the first-named group, and the dpi token is a
# placeholder (DPI_LABEL) because there are no timepoints.
#
# Usage: run_deseq2.R <dds_rdata> <metadata_csv> <gene_counts_tsv> <species> <outdir>
# -------------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("Usage: run_deseq2.R <dds_rdata> <metadata_csv> <gene_counts_tsv> <species> <outdir>")

dds_file         <- args[1]
meta_file        <- args[2]
gene_counts_file <- args[3]
species          <- tolower(args[4])
outdir           <- args[5]

if (!species %in% c("cattle", "sheep")) stop("species must be 'cattle' or 'sheep', got: ", species)

# ---- EDITABLE SETTINGS ------------------------------------------------------
MODEL_LEVELS  <- c("2D", "3D_HD", "3D_VitC")   # first level = reference
CONTRASTS <- list(                              # name = c(treatment, reference)
  HD_vs_2D   = c("3D_HD",   "2D"),
  VitC_vs_2D = c("3D_VitC", "2D"),
  HD_vs_VitC = c("3D_HD",   "3D_VitC")
)
MIN_COUNT     <- 10     # prefilter: at least this many reads ...
MIN_SAMPLES   <- 4      # ... in at least this many samples (= replicates per model)
PADJ_CUTOFF   <- 0.05   # candidate: padj <  this
LFC_CUTOFF    <- 1      # candidate: |log2FC| > this
MIN_MEAN_NORM <- 10     # candidate: mean normalized count >= this in either group
DPI_LABEL     <- "0"    # placeholder for the "_dpi<N>" token in file names
# -----------------------------------------------------------------------------

suppressPackageStartupMessages(library(DESeq2))

section7_dir <- file.path(outdir, "SECTION_7")
results_dir  <- file.path(outdir, "deseq2_results")
dir.create(section7_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir,  recursive = TRUE, showWarnings = FALSE)

# ---- 1. Counts from nf-core's object ----------------------------------------
loaded     <- load(dds_file)
dds_nf     <- get(loaded[1])
counts_mat <- counts(dds_nf)

# ---- 2. Metadata ------------------------------------------------------------
coldata <- read.csv(meta_file, row.names = 1)
coldata <- coldata[colnames(counts_mat), , drop = FALSE]
coldata$model <- factor(coldata$model, levels = MODEL_LEVELS)
stopifnot(!anyNA(coldata$model))
stopifnot(all(rownames(coldata) == colnames(counts_mat)))
print(table(coldata$model))

# ---- 3. Gene names from nf-core's merged table -------------------------------
gene_map <- read.delim(gene_counts_file, check.names = FALSE)[, c("gene_id", "gene_name")]
stopifnot(all(rownames(counts_mat) %in% gene_map$gene_id))

# ---- 4. DESeq2 ---------------------------------------------------------------
dds <- DESeqDataSetFromMatrix(countData = counts_mat, colData = coldata, design = ~ model)
dds <- dds[rowSums(counts(dds) >= MIN_COUNT) >= MIN_SAMPLES, ]
cat("Genes after filtering:", nrow(dds), "\n")
dds <- DESeq(dds)
print(resultsNames(dds))

norm_counts <- counts(dds, normalized = TRUE)

# ---- 5. Contrasts -> SECTION_7 + DE tables -----------------------------------
for (nm in names(CONTRASTS)) {
  trt  <- CONTRASTS[[nm]][1]
  ctrl <- CONTRASTS[[nm]][2]
  res  <- results(dds, contrast = c("model", trt, ctrl))

  z <- data.frame(
    gene_id                  = rownames(res),
    gene_name                = gene_map$gene_name[match(rownames(res), gene_map$gene_id)],
    mean_normalized_control  = rowMeans(norm_counts[, dds$model == ctrl, drop = FALSE]),
    mean_normalized_infected = rowMeans(norm_counts[, dds$model == trt,  drop = FALSE]),
    as.data.frame(res),
    stringsAsFactors = FALSE, check.names = FALSE
  )

  expressed <- z$mean_normalized_control >= MIN_MEAN_NORM | z$mean_normalized_infected >= MIN_MEAN_NORM
  significant <- !is.na(z$padj) & z$padj < PADJ_CUTOFF &
                 !is.na(z$log2FoldChange) & abs(z$log2FoldChange) > LFC_CUTOFF
  z$candidate <- expressed & significant

  z_up   <- z[z$candidate & z$log2FoldChange > 0, ]
  z_down <- z[z$candidate & z$log2FoldChange < 0, ]

  tag         <- paste0(species, "_", nm, "_dpi", DPI_LABEL)
  section_dir <- file.path(section7_dir, nm)
  dir.create(section_dir, recursive = TRUE, showWarnings = FALSE)

  write.table(z,      file.path(section_dir, paste0(tag, "_DESeq2_exploratory.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(z_up,   file.path(section_dir, paste0(tag, "_candidate_up.tsv")),       sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(z_down, file.path(section_dir, paste0(tag, "_candidate_down.tsv")),     sep = "\t", quote = FALSE, row.names = FALSE)

  df <- as.data.frame(res[order(res$padj), ])
  df$gene_name <- gene_map$gene_name[match(rownames(df), gene_map$gene_id)]
  df <- df[, c("gene_name", setdiff(names(df), "gene_name"))]
  write.csv(df, file.path(results_dir, paste0("DE_", nm, ".csv")))

  cat("Done:", tag, "- candidates:", nrow(z_up), "up,", nrow(z_down), "down\n")
}

# ---- 6. Save for later steps -------------------------------------------------
write.csv(norm_counts, file.path(results_dir, "normalized_counts.csv"))
saveRDS(dds, file.path(results_dir, "dds.rds"))
sessionInfo()

