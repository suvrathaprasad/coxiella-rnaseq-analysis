#!/usr/bin/env Rscript
# -------------------------------------------------------------------------------
# run_plots.R : plots for the Coxiella culture-model experiment
#
# Written for this experiment (3 culture models, no timepoints), so the dpi
# placeholder used in file names by run_deseq2.R / run_enrichment.R never
# appears in a plot title, label or file name.
#
#   1. PCA of all samples (VST), coloured by culture model
#   2. Heatmap of the top candidate genes per contrast (VST, row z-scores, only the
#      samples of the two models in that contrast)
#   3. Volcano plot per contrast
#   4. Candidate-gene overlap across the contrasts (table + Venn), up and down
#   5. ORA dotplots (top GO / KEGG terms per contrast and direction)   <- needs tables
#   6. GSEA NES heatmap across the contrasts (KEGG, GO BP)             <- needs tables
#   7. Most recurring enriched terms: terms x (contrast, direction) grid  <- needs tables
#   8. Hub genes: candidate genes in the most enriched terms, by contrast <- needs tables
#   9. Gene patterns (HD-, VitC-, 2D-specific, shared 3D, graded) and recurring genes 
#      (also writes a TSV of all candidate genes with their pattern)
#  10. Response heatmap: log2FC across the three contrasts, top genes per pattern
#  11. Enrichment map (emapplot) of related GO terms, per contrast and direction
#                                                                      <- needs enrichment output
#  12. Genome-wide heatmap of all expressed genes (VST z-scores, all samples)
#  13. Venn diagrams of enriched GO and KEGG terms shared between the contrasts
#                                                                      <- needs tables
#  14. GO treemaps (semantically reduced GO terms, REVIGO-style), per contrast and direction
#                                                                      <- needs tables, rrvgo, treemap
#  15. Genome-wide heatmap of absolute expression (unscaled VST) <- Same genes and column order as section 12,
#      but coloured by the VST values themselves. Rows are ordered by clustering the z-scored values,
#      so model-specific blocks stay together.
#
# Every section runs on its own: if one fails, it is logged and the rest still run.
#
#
# Usage: run_plots.R <section7_dir> <deseq2_results_dir> <tables_dir> <enrichment_dir> <species> <outdir>
#   section7_dir        SECTION_7 folder written by run_deseq2.R
#   deseq2_results_dir  deseq2_results folder (needs dds.rds)
#   tables_dir          folder holding run_tables.R's TSVs (sections 5 to 8)
#   enrichment_dir      enrichment folder written by run_enrichment.R (section 11)
#   outdir              plots are written to <outdir>/plots
# -------------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) stop("Usage: run_plots.R <section7_dir> <deseq2_results_dir> <tables_dir> <enrichment_dir> <species> <outdir>")

section7_dir  <- args[1]
results_dir   <- args[2]
tables_dir    <- args[3]
enrichment_dir <- args[4]
species       <- tolower(args[5])
outdir        <- args[6]

# ---- EDITABLE SETTINGS : labels, colours, counts ------------------------------
MODEL_DISPLAY <- c("2D" = "2D", "3D_HD" = "3D hanging drop", "3D_VitC" = "3D VitC")
MODEL_COLORS  <- c("2D" = "#0072B2", "3D_HD" = "#E69F00", "3D_VitC" = "#009E73")

COMPARISON_DISPLAY <- c(
  HD_vs_2D   = "3D hanging drop vs 2D",
  VitC_vs_2D = "3D VitC vs 2D",
  HD_vs_VitC = "3D hanging drop vs 3D VitC"
)

# Which culture models enter each contrast. Used for the heatmap columns (section 2);
# a contrast not listed here shows all samples.
COMPARISON_MODELS <- list(
  HD_vs_2D   = c("2D", "3D_HD"),
  VitC_vs_2D = c("2D", "3D_VitC"),
  HD_vs_VitC = c("3D_HD", "3D_VitC")
)

PADJ_CUTOFF <- 0.05   # must match run_deseq2.R (used for the volcano threshold lines)
LFC_CUTOFF  <- 1      # must match run_deseq2.R

TOP_N_HEATMAP    <- 30   # genes per contrast in the expression heatmap
VOLCANO_LABEL_N  <- 10   # top candidate genes labelled on each volcano plot
TOP_N_TERMS      <- 15   # terms per ORA dotplot
TOP_N_NES        <- 40   # terms in each GSEA NES heatmap
TERM_PADJ        <- 0.05 # significance cutoff for ORA terms and the NES "*" marks
NES_TERM_TYPES   <- c("KEGG", "BP")   # term_type values shown as NES heatmaps
TOP_N_RECURRING_TERMS <- 30   # terms in the recurring-terms grid (section 7)
TOP_N_HUB_GENES       <- 25   # genes in the hub-gene plot (section 8)
TOP_N_RECURRING_GENES <- 30   # genes in the recurring-gene plot (section 9)
TOP_N_PATTERN_HEATMAP <- 8    # genes per pattern in the response heatmap (section 10)
GENOME_HEATMAP_MAX_GENES <- Inf   # section 12: Inf = every gene in the DESeq2 object; or e.g. 5000 = most variable genes
TERM_VENN_GROUPS <- list(GO = c("BP", "CC", "MF"), KEGG = "KEGG")   # section 13: term_type values per Venn
TREEMAP_ONTOLOGIES  <- c("BP")   # section 14: any of BP, MF, CC
TREEMAP_SIM_THRESHOLD <- 0.7     # section 14: rrvgo similarity cutoff (higher = fewer, broader groups)
TREEMAP_ORGDB       <- "org.Hs.eg.db"   # GO terms come from human orthologs
TREEMAP_MIN_TERMS   <- 5         # section 14: skip result sets with fewer significant GO terms
PLOT_WIDTH       <- 8
PLOT_HEIGHT      <- 6

# Gene patterns (sections 9 and 10). A gene is "called" in a contrast if it is a
# candidate there (padj and fold-change cutoffs from run_deseq2.R); the sign is its direction.
#   HD-specific   : same direction in HD_vs_2D and HD_vs_VitC
#   VitC-specific : up in VitC_vs_2D and down in HD_vs_VitC, or the reverse
#   2D-specific   : down in both HD_vs_2D and VitC_vs_2D (higher in 2D)
#   Shared 3D     : up in both HD_vs_2D and VitC_vs_2D
#   Graded/other  : fits more than one rule above (e.g. 2D < VitC < HD) or none
PATTERN_HD_VS_2D   <- "HD_vs_2D"
PATTERN_VITC_VS_2D <- "VitC_vs_2D"
PATTERN_HD_VS_VITC <- "HD_vs_VitC"
PATTERN_LEVELS <- c("HD-specific up", "HD-specific down",
                    "VitC-specific up", "VitC-specific down",
                    "2D-specific (higher in 2D)", "Shared 3D (up in both)",
                    "Graded / other")
PATTERN_COLORS <- setNames(c("#E69F00", "#D55E00", "#009E73", "#56B4E9",
                             "#0072B2", "#CC79A7", "#999999"), PATTERN_LEVELS)
PATTERN_NONE <- "Not a candidate"   # section 12 only: genes not called in any contrast
# -------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(dplyr)
  library(pheatmap)
  library(ggrepel)
})

THEME <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5))

plots_dir <- file.path(outdir, "plots")
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

# The data behind each plot is saved as .rds in plots/plots_data/ so plots can be redrawn later.
plots_data_dir <- file.path(plots_dir, "plots_data")
dir.create(plots_data_dir, recursive = TRUE, showWarnings = FALSE)
save_plot_data <- function(obj, name) {
  saveRDS(obj, file.path(plots_data_dir, paste0(name, "_", species, ".rds")))
}

failed <- character(0)
run_section <- function(name, f) {
  tryCatch(f(), error = function(e) {
    message("SECTION FAILED: ", name, " - ", conditionMessage(e))
    failed <<- c(failed, paste0(name, ": ", conditionMessage(e)))
  })
  invisible(NULL)
}

label_comparison <- function(x) {
  out <- ifelse(x %in% names(COMPARISON_DISPLAY), COMPARISON_DISPLAY[x], x)
  unname(out)
}

gene_label <- function(df) {
  if (!"gene_name" %in% names(df)) df$gene_name <- NA_character_
  ifelse(is.na(df$gene_name) | df$gene_name == "", df$gene_id, df$gene_name)
}

# ---- Inputs ---------------------------------------------------------------------
expl_files <- list.files(section7_dir, pattern = "_DESeq2_exploratory\\.tsv$",
                         recursive = TRUE, full.names = TRUE)
if (length(expl_files) == 0) stop("No _DESeq2_exploratory.tsv files found under ", section7_dir)
expl <- lapply(expl_files, read.delim, stringsAsFactors = FALSE)
names(expl) <- basename(dirname(expl_files))
comparisons <- c(intersect(names(COMPARISON_DISPLAY), names(expl)),
                 setdiff(names(expl), names(COMPARISON_DISPLAY)))
cat("Found", length(comparisons), "comparison(s):", paste(comparisons, collapse = ", "), "\n")

dds <- readRDS(file.path(results_dir, "dds.rds"))
vsd <- tryCatch(vst(dds, blind = TRUE), error = function(e) {
  message("vst failed: ", conditionMessage(e)); NULL
})

model_labels <- unname(MODEL_DISPLAY[as.character(colData(dds)$model)])
model_label_colors <- setNames(MODEL_COLORS, unname(MODEL_DISPLAY[names(MODEL_COLORS)]))

# ---- 1. PCA ---------------------------------------------------------------------
run_section("1 PCA", function() {
  if (is.null(vsd)) stop("no VST object")
  pca <- plotPCA(vsd, intgroup = "model", returnData = TRUE)
  pct <- round(100 * attr(pca, "percentVar"))
  pca$Model <- factor(unname(MODEL_DISPLAY[as.character(pca$model)]), levels = unname(MODEL_DISPLAY))
  p <- ggplot(pca, aes(PC1, PC2, color = Model, label = name)) +
    geom_point(size = 3) +
    geom_text_repel(show.legend = FALSE, size = 3) +
    scale_color_manual(values = model_label_colors) +
    labs(title = "PCA of all samples (VST)",
         x = paste0("PC1: ", pct[1], "% variance"),
         y = paste0("PC2: ", pct[2], "% variance")) +
    THEME
  ggsave(file.path(plots_dir, "1_pca.pdf"), p, width = PLOT_WIDTH, height = PLOT_HEIGHT)
  save_plot_data(list(pca_df = pca, pct_var = pct), "1_pca_plot_data")
  cat("Wrote PCA.\n")
})

# ---- 2. Heatmaps ----------------------------------------------------------------
run_section("2 Heatmaps", function() {
  if (is.null(vsd)) stop("no VST object")
  vmat <- assay(vsd)
  ord <- order(factor(as.character(colData(vsd)$model), levels = names(MODEL_DISPLAY)))
  ann <- data.frame(Model = factor(model_labels, levels = unname(MODEL_DISPLAY)),
                    row.names = colnames(vsd))
  ann_colors <- list(Model = model_label_colors)

  for (cd in comparisons) {
    df <- expl[[cd]]
    cand <- df[df$candidate %in% TRUE & df$gene_id %in% rownames(vmat), ]
    if (nrow(cand) < 2) { message("Skipping heatmap for ", cd, ": fewer than 2 candidates."); next }
    cand <- head(cand[order(cand$padj, -abs(cand$log2FoldChange)), ], TOP_N_HEATMAP)

    # only the samples of the two models in this contrast
    models_cd <- COMPARISON_MODELS[[cd]]
    cols_cd <- if (is.null(models_cd)) ord else ord[as.character(colData(vsd)$model)[ord] %in% models_cd]

    mat <- vmat[cand$gene_id, cols_cd, drop = FALSE]
    mat <- t(scale(t(mat)))
    keep <- apply(mat, 1, function(x) all(is.finite(x)))
    mat <- mat[keep, , drop = FALSE]
    cand <- cand[keep, ]
    rownames(mat) <- make.unique(gene_label(cand))

    pheatmap(mat,
             annotation_col = ann[cols_cd, , drop = FALSE],
             annotation_colors = ann_colors,
             cluster_cols = FALSE,
             color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
             fontsize_row = 8,
             main = paste0(label_comparison(cd), ": top ", nrow(mat), " candidate genes"),
             filename = file.path(plots_dir, paste0("2_heatmap_", cd, ".pdf")),
             width = 8, height = 8)
    save_plot_data(list(matrix = mat, annotation_col = ann[cols_cd, , drop = FALSE],
                        genes = cand, comparison = cd), paste0("2_heatmap_data_", cd))
    cat("Wrote heatmap:", cd, "\n")
  }
})

# ---- 3. Volcano plots -----------------------------------------------------------
run_section("3 Volcano", function() {
  for (cd in comparisons) {
    df <- expl[[cd]]
    df <- df[!is.na(df$padj) & !is.na(df$log2FoldChange), ]
    df$neglog <- -log10(pmax(df$padj, 1e-300))
    df$status <- ifelse(df$candidate %in% TRUE & df$log2FoldChange > 0, "Up",
                 ifelse(df$candidate %in% TRUE & df$log2FoldChange < 0, "Down", "Not candidate"))
    df$status <- factor(df$status, levels = c("Up", "Down", "Not candidate"))

    lab <- df[df$status != "Not candidate", ]
    lab <- head(lab[order(lab$padj, -abs(lab$log2FoldChange)), ], VOLCANO_LABEL_N)
    lab$label <- gene_label(lab)

    p <- ggplot(df, aes(log2FoldChange, neglog, color = status)) +
      geom_point(size = 0.8, alpha = 0.6) +
      geom_vline(xintercept = c(-LFC_CUTOFF, LFC_CUTOFF), linetype = "dashed", color = "grey50") +
      geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed", color = "grey50") +
      geom_text_repel(data = lab, aes(label = label), size = 3, color = "black",
                      max.overlaps = Inf, show.legend = FALSE) +
      scale_color_manual(values = c(Up = "#D55E00", Down = "#0072B2", "Not candidate" = "grey70"), name = NULL) +
      labs(title = label_comparison(cd), x = "log2 fold change", y = "-log10(adjusted p-value)") +
      THEME
    ggsave(file.path(plots_dir, paste0("3_volcano_", cd, ".pdf")), p, width = PLOT_WIDTH, height = PLOT_HEIGHT)
    save_plot_data(list(df = df, labels = lab, comparison = cd), paste0("3_volcano_data_", cd))
    cat("Wrote volcano:", cd, "\n")
  }
})

# ---- 4. Candidate overlap -------------------------------------------------------
run_section("4 Overlap", function() {
  for (dir_label in c("up", "down")) {
    sets <- lapply(comparisons, function(cd) {
      d <- expl[[cd]]
      sign_ok <- if (dir_label == "up") d$log2FoldChange > 0 else d$log2FoldChange < 0
      d$gene_id[d$candidate %in% TRUE & sign_ok %in% TRUE]
    })
    names(sets) <- comparisons

    all_genes <- sort(unique(unlist(sets)))
    if (length(all_genes) == 0) { message("No ", dir_label, " candidates; skipping overlap."); next }

    tab <- data.frame(gene_id = all_genes, stringsAsFactors = FALSE)
    names_lookup <- unique(do.call(rbind, lapply(expl, function(d) {
      if (!"gene_name" %in% names(d)) d$gene_name <- NA_character_
      d[, c("gene_id", "gene_name")]
    })))
    tab$gene_name <- names_lookup$gene_name[match(tab$gene_id, names_lookup$gene_id)]
    for (cd in comparisons) tab[[cd]] <- tab$gene_id %in% sets[[cd]]
    tab$in_contrasts <- apply(tab[, comparisons, drop = FALSE], 1,
                              function(x) paste(comparisons[as.logical(x)], collapse = "+"))
    write.table(tab, file.path(plots_dir, paste0("4_candidate_overlap_", dir_label, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
    save_plot_data(list(sets = sets, table = tab), paste0("4_overlap_data_", dir_label))

    if (requireNamespace("ggVennDiagram", quietly = TRUE) && length(comparisons) >= 2) {
      venn_sets <- sets
      names(venn_sets) <- sub(" vs ", "\nvs ", label_comparison(comparisons))
      p <- ggVennDiagram::ggVennDiagram(venn_sets, label_alpha = 0) +
        scale_fill_gradient(low = "#F4FAFE", high = "#4981BF") +
	scale_x_continuous(expand = expansion(mult = 0.25)) +
        labs(title = paste0("Candidate genes, ", dir_label, "-regulated")) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold"))
      ggsave(file.path(plots_dir, paste0("4_candidate_overlap_", dir_label, ".pdf")), p, width = 10, height = 8)
      cat("Wrote overlap (table + Venn):", dir_label, "\n")
    } else {
      message("ggVennDiagram not available; wrote the overlap table only for ", dir_label, ".")
    }
  }
})

# ---- 5. ORA dotplots (from table 3) ---------------------------------------------
run_section("5 ORA dotplots", function() {
  f <- file.path(tables_dir, paste0("3_master_enrichment_ora_", species, ".tsv"))
  if (!file.exists(f)) { message("Skipping ORA dotplots: ", f, " not found."); return(invisible(NULL)) }
  ora <- read.delim(f, stringsAsFactors = FALSE)
  if (nrow(ora) == 0) { message("Skipping ORA dotplots: table is empty."); return(invisible(NULL)) }

  ratio <- vapply(strsplit(as.character(ora$GeneRatio), "/"),
                  function(x) as.numeric(x[1]) / as.numeric(x[2]), numeric(1))
  ora$ratio <- ratio
  ora$group <- ifelse(ora$term_type == "KEGG", "KEGG", "GO")

  combos <- unique(ora[, c("comparison", "direction", "group")])
  ora_plot_data <- list()
  for (i in seq_len(nrow(combos))) {
    cmp <- combos$comparison[i]; dr <- combos$direction[i]; gr <- combos$group[i]
    sub <- ora[ora$comparison == cmp & ora$direction == dr & ora$group == gr & ora$p.adjust < TERM_PADJ, ]
    if (nrow(sub) == 0) next
    sub <- sub[order(sub$p.adjust), ]
    sub <- sub[!duplicated(sub$Description), ]
    sub <- head(sub, TOP_N_TERMS)
    sub$Description <- factor(sub$Description, levels = unique(sub$Description[order(sub$ratio)]))
    ora_plot_data[[paste(cmp, dr, gr, sep = "_")]] <- sub

    p <- ggplot(sub, aes(ratio, Description, size = Count, color = p.adjust)) +
      geom_point() +
      scale_color_gradient(low = "#D55E00", high = "#0072B2", name = "adj. p") +
      scale_y_discrete(labels = scales::label_wrap(45)) +
      labs(title = paste0(label_comparison(cmp), ", ", dr, " (", gr, ")"),
           x = "Gene ratio", y = NULL) +
      THEME
    ggsave(file.path(plots_dir, paste0("5_ora_", cmp, "_", dr, "_", gr, ".pdf")),
           p, width = 9, height = 7)
  }
  save_plot_data(ora_plot_data, "5_ora_data")
  cat("Wrote ORA dotplots.\n")
})

# ---- 6. GSEA NES heatmap (from table 6) -----------------------------------------
run_section("6 GSEA NES", function() {
  f <- file.path(tables_dir, paste0("6_gsea_summary_", species, ".tsv"))
  if (!file.exists(f)) { message("Skipping NES heatmap: ", f, " not found."); return(invisible(NULL)) }
  gs <- read.delim(f, stringsAsFactors = FALSE)
  if (nrow(gs) == 0) { message("Skipping NES heatmap: table is empty."); return(invisible(NULL)) }

  for (tt in NES_TERM_TYPES) {
    sub <- gs[gs$term_type == tt, ]
    if (nrow(sub) == 0) next
    sub <- sub[!duplicated(sub[, c("Description", "comparison")]), ]

    sig_terms <- unique(sub$Description[sub$p.adjust < TERM_PADJ])
    if (length(sig_terms) < 2) { message("Skipping NES heatmap for ", tt, ": fewer than 2 significant terms."); next }
    sub <- sub[sub$Description %in% sig_terms, ]

    nes <- tapply(sub$NES, list(sub$Description, sub$comparison), function(x) x[1])
    sig <- tapply(sub$p.adjust < TERM_PADJ, list(sub$Description, sub$comparison), function(x) x[1])
    cols <- intersect(names(COMPARISON_DISPLAY), colnames(nes))
    cols <- c(cols, setdiff(colnames(nes), cols))
    nes <- nes[, cols, drop = FALSE]; sig <- sig[, cols, drop = FALSE]

    top <- order(apply(abs(nes), 1, max, na.rm = TRUE), decreasing = TRUE)
    top <- head(top, TOP_N_NES)
    nes <- nes[top, , drop = FALSE]; sig <- sig[top, , drop = FALSE]

    shown <- ifelse(sig %in% TRUE, "*", "")
    dim(shown) <- dim(nes)
    mat <- nes; mat[is.na(mat)] <- 0
    lim <- max(abs(mat))

    pheatmap(mat,
             labels_col = label_comparison(colnames(mat)),
             display_numbers = shown, number_color = "black", fontsize_number = 12,
             cluster_cols = FALSE, cluster_rows = nrow(mat) > 1,
             color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
             breaks = seq(-lim, lim, length.out = 102),
             fontsize_row = 8,
             main = paste0("GSEA NES (", tt, "); * = adj. p < ", TERM_PADJ),
             filename = file.path(plots_dir, paste0("6_gsea_NES_", tt, ".pdf")),
             width = 8, height = max(5, 0.22 * nrow(mat) + 2))
    save_plot_data(list(nes = nes, significant = sig), paste0("6_nes_data_", tt))
    cat("Wrote NES heatmap:", tt, "\n")
  }
})

# ---- Gene patterns (used by sections 9 and 10) ----------------------------------
patterns <- tryCatch({
  needed <- c(PATTERN_HD_VS_2D, PATTERN_VITC_VS_2D, PATTERN_HD_VS_VITC)
  if (!all(needed %in% names(expl))) stop("pattern contrasts not all present: ", paste(needed, collapse = ", "))

  genes <- Reduce(union, lapply(expl[needed], function(d) d$gene_id))
  sgn <- function(cd) {
    d <- expl[[cd]]
    s <- ifelse(d$candidate %in% TRUE & d$log2FoldChange > 0, 1L,
         ifelse(d$candidate %in% TRUE & d$log2FoldChange < 0, -1L, 0L))
    s <- s[match(genes, d$gene_id)]
    s[is.na(s)] <- 0L
    s
  }
  lfc <- function(cd) { d <- expl[[cd]]; d$log2FoldChange[match(genes, d$gene_id)] }

  a <- sgn(needed[1]); b <- sgn(needed[2]); cc <- sgn(needed[3])
  rules <- cbind(a == 1 & cc == 1,  a == -1 & cc == -1,
                 b == 1 & cc == -1, b == -1 & cc == 1,
                 a == -1 & b == -1, a == 1 & b == 1)
  one <- rowSums(rules) == 1
  pattern <- rep(PATTERN_LEVELS[7], length(genes))
  if (any(one)) pattern[one] <- PATTERN_LEVELS[1:6][apply(rules[one, , drop = FALSE], 1, which)]

  calls <- cbind(a, b, cc); colnames(calls) <- paste0("call_", needed)
  L <- cbind(lfc(needed[1]), lfc(needed[2]), lfc(needed[3])); colnames(L) <- paste0("log2FC_", needed)

  name_lookup <- unique(do.call(rbind, lapply(expl[needed], function(d) {
    if (!"gene_name" %in% names(d)) d$gene_name <- NA_character_
    d[, c("gene_id", "gene_name")]
  })))

  out <- data.frame(gene_id = genes,
                    gene_name = name_lookup$gene_name[match(genes, name_lookup$gene_id)],
                    stringsAsFactors = FALSE)
  out <- cbind(out, as.data.frame(calls), as.data.frame(L))
  out$n_comparisons <- rowSums(calls != 0)
  out$comparisons <- apply(calls != 0, 1, function(x) paste(needed[x], collapse = " + "))
  out$max_abs_log2FC <- suppressWarnings(apply(abs(L), 1, max, na.rm = TRUE))
  out$pattern <- factor(pattern, levels = PATTERN_LEVELS)
  out[out$n_comparisons >= 1, ]
}, error = function(e) {
  message("Gene patterns not available: ", conditionMessage(e)); NULL
})

# ---- 7. Recurring enriched terms (from table 3) ---------------------------------
run_section("7 Recurring terms", function() {
  f <- file.path(tables_dir, paste0("3_master_enrichment_ora_", species, ".tsv"))
  if (!file.exists(f)) { message("Skipping recurring terms: ", f, " not found."); return(invisible(NULL)) }
  ora <- read.delim(f, stringsAsFactors = FALSE)
  ora <- ora[!is.na(ora$p.adjust) & ora$p.adjust < TERM_PADJ, ]
  if (nrow(ora) == 0) { message("Skipping recurring terms: no significant terms."); return(invisible(NULL)) }

  cmp_order <- c(intersect(names(COMPARISON_DISPLAY), unique(ora$comparison)),
                 setdiff(unique(ora$comparison), names(COMPARISON_DISPLAY)))
  result_levels <- as.vector(t(outer(label_comparison(cmp_order), c("up", "down"), paste, sep = " | ")))

  ora$result   <- factor(paste(label_comparison(ora$comparison), ora$direction, sep = " | "), levels = result_levels)
  ora$term_key <- paste0(ora$Description, " [", ora$term_type, "]")

  cell <- ora %>% group_by(term_key, result) %>% summarise(min_p = min(p.adjust), .groups = "drop")
  rec  <- cell %>% group_by(term_key) %>%
    summarise(n_results = n(), best_p = min(min_p), .groups = "drop") %>%
    arrange(desc(n_results), best_p) %>%
    slice_head(n = TOP_N_RECURRING_TERMS)

  grid <- expand.grid(term_key = rec$term_key, result = factor(result_levels, levels = result_levels),
                      stringsAsFactors = FALSE)
  grid <- merge(grid, cell, by = c("term_key", "result"), all.x = TRUE)
  grid$neglogp <- -log10(pmax(grid$min_p, 1e-300))
  grid <- merge(grid, rec[, c("term_key", "n_results")], by = "term_key")
  grid$term_label <- paste0(grid$term_key, " (n=", grid$n_results, ")")
  ord <- unique(grid$term_label[order(-grid$n_results, grid$term_key)])
  grid$term_label <- factor(grid$term_label, levels = rev(ord))

  p <- ggplot(grid, aes(result, term_label, fill = neglogp)) +
    geom_tile(color = "white") +
    scale_fill_gradient(low = "#FDDBC7", high = "#B2182B", na.value = "grey95", name = "-log10(adj. p)") +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(labels = scales::label_wrap(55)) +
    labs(title = "Most recurring enriched terms",
         subtitle = "Which contrast and direction each term appears in (n = number of results)",
         x = NULL, y = NULL) +
    THEME + theme(axis.text.x = element_text(angle = 40, hjust = 1))
  ggsave(file.path(plots_dir, "7_recurring_terms.pdf"), p,
         width = 11, height = max(5, 0.28 * nrow(rec) + 3))
  save_plot_data(list(grid = grid, recurring = rec), "7_recurring_terms_data")
  cat("Wrote recurring terms grid.\n")
})

# ---- 8. Hub genes (from table 4) ------------------------------------------------
run_section("8 Hub genes", function() {
  f <- file.path(tables_dir, paste0("4_gene_pathway_crosswalk_", species, ".tsv"))
  if (!file.exists(f)) { message("Skipping hub genes: ", f, " not found."); return(invisible(NULL)) }
  cw <- read.delim(f, stringsAsFactors = FALSE)
  if (nrow(cw) == 0) { message("Skipping hub genes: table is empty."); return(invisible(NULL)) }
  if (!"gene_symbol" %in% names(cw)) cw$gene_symbol <- NA_character_
  if ("p.adjust" %in% names(cw)) cw <- cw[!is.na(cw$p.adjust) & cw$p.adjust < TERM_PADJ, ]
  if (nrow(cw) == 0) { message("Skipping hub genes: no significant terms."); return(invisible(NULL)) }

  cw$label <- ifelse(is.na(cw$gene_symbol) | cw$gene_symbol == "", cw$gene_id, cw$gene_symbol)
  per_cmp <- cw %>% distinct(gene_id, label, comparison, ID) %>%
    count(gene_id, label, comparison, name = "n_terms")
  top <- per_cmp %>% group_by(gene_id) %>% summarise(total = sum(n_terms), .groups = "drop") %>%
    arrange(desc(total)) %>% slice_head(n = TOP_N_HUB_GENES)
  dat <- per_cmp[per_cmp$gene_id %in% top$gene_id, ]
  dat$gene <- factor(dat$label, levels = rev(unique(dat$label[match(top$gene_id, dat$gene_id)])))
  dat$Contrast <- factor(label_comparison(dat$comparison),
                         levels = unique(label_comparison(c(intersect(names(COMPARISON_DISPLAY), dat$comparison),
                                                            setdiff(dat$comparison, names(COMPARISON_DISPLAY))))))

  p <- ggplot(dat, aes(gene, n_terms, fill = Contrast)) +
    geom_col() +
    coord_flip() +
    scale_fill_brewer(palette = "Set2") +
    labs(title = "Candidate genes in the most enriched terms",
         x = NULL, y = "Enriched terms (summed over contrasts)") +
    THEME
  ggsave(file.path(plots_dir, "8_hub_genes.pdf"), p, width = 9, height = max(5, 0.25 * nrow(top) + 3))
  save_plot_data(list(top = top, data = dat), "8_hub_genes_data")
  cat("Wrote hub-gene plot.\n")
})

# ---- 9. Gene patterns and recurring genes ---------------------------------------
run_section("9 Gene patterns", function() {
  if (is.null(patterns)) stop("pattern table not available")
  tab <- patterns[order(patterns$pattern, -patterns$max_abs_log2FC), ]
  write.table(tab, file.path(plots_dir, "9_candidate_gene_patterns.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)

  cnt <- as.data.frame(table(pattern = patterns$pattern), responseName = "n")
  p1 <- ggplot(cnt, aes(pattern, n, fill = pattern)) +
    geom_col() +
    geom_text(aes(label = n), vjust = -0.3, size = 3.2) +
    scale_fill_manual(values = PATTERN_COLORS, guide = "none") +
    scale_x_discrete(labels = scales::label_wrap(14)) +
    labs(title = "Candidate genes by model pattern", x = NULL, y = "Number of genes") +
    THEME
  ggsave(file.path(plots_dir, "9_pattern_counts.pdf"), p1, width = 10, height = PLOT_HEIGHT)

  rec <- patterns[patterns$n_comparisons >= 2, ]
  if (nrow(rec) > 0) {
    rec <- head(rec[order(-rec$n_comparisons, -rec$max_abs_log2FC), ], TOP_N_RECURRING_GENES)
    rec$label <- make.unique(gene_label(rec))
    rec$label <- factor(rec$label, levels = rev(rec$label))
    p2 <- ggplot(rec, aes(label, n_comparisons, fill = pattern)) +
      geom_col(width = 0.75) +
      geom_text(aes(label = n_comparisons), hjust = -0.3, size = 3.2) +
      coord_flip() +
      scale_fill_manual(values = PATTERN_COLORS, drop = TRUE, name = "Pattern") +
      scale_y_continuous(breaks = 1:3, expand = expansion(mult = c(0, 0.1))) +
      labs(title = "Recurring candidate genes",
           subtitle = "Genes called in two or more of the three contrasts",
           x = NULL, y = "Number of contrasts") +
      THEME
    ggsave(file.path(plots_dir, "9_recurring_candidate_genes.pdf"), p2,
           width = 9, height = max(6, 0.25 * nrow(rec) + 3))
    save_plot_data(list(patterns = tab, counts = cnt, recurring = rec), "9_gene_patterns_data")
  } else {
    save_plot_data(list(patterns = tab, counts = cnt, recurring = NULL), "9_gene_patterns_data")
  }
  cat("Wrote gene pattern plots and table.\n")
})

# ---- 10. Candidate-gene response heatmap ----------------------------------------
run_section("10 Response heatmap", function() {
  if (is.null(patterns)) stop("pattern table not available")
  lfc_cols <- grep("^log2FC_", names(patterns), value = TRUE)
  sel <- do.call(rbind, lapply(levels(patterns$pattern), function(pt) {
    x <- patterns[patterns$pattern == pt, ]
    head(x[order(-x$max_abs_log2FC), ], TOP_N_PATTERN_HEATMAP)
  }))
  if (is.null(sel) || nrow(sel) < 2) stop("too few genes for a heatmap")

  mat <- as.matrix(sel[, lfc_cols, drop = FALSE])
  rownames(mat) <- make.unique(gene_label(sel))
  colnames(mat) <- label_comparison(sub("^log2FC_", "", lfc_cols))
  ann_row <- data.frame(Pattern = sel$pattern, row.names = rownames(mat))
  gaps <- unique(as.integer(cumsum(table(sel$pattern))))
  gaps <- gaps[gaps > 0 & gaps < nrow(mat)]
  lim <- max(abs(mat), na.rm = TRUE)

  pheatmap(mat,
           annotation_row = ann_row,
           annotation_colors = list(Pattern = PATTERN_COLORS),
           cluster_rows = FALSE, cluster_cols = FALSE,
           gaps_row = gaps,
           color = colorRampPalette(c("#2166AC", "#67A9CF", "#D1E5F0", "white",
                                      "#FDDBC7", "#EF8A62", "#B2182B"))(100),
           breaks = seq(-lim, lim, length.out = 101),
           border_color = NA, fontsize_row = 8,
           main = paste0("Log2 fold change of candidate genes, top ", TOP_N_PATTERN_HEATMAP, " per pattern"),
           filename = file.path(plots_dir, "10_candidate_response_heatmap.pdf"),
           width = 9, height = max(6, 0.22 * nrow(mat) + 3))
  save_plot_data(list(matrix = mat, annotation_row = ann_row, genes = sel), "10_response_heatmap_data")
  cat("Wrote response heatmap.\n")
})

# ---- 11. Enrichment map (GO ORA term relationships) -----------------------------
run_section("11 emapplot", function() {
  if (!dir.exists(enrichment_dir)) { message("Skipping emapplots: ", enrichment_dir, " not found."); return(invisible(NULL)) }
  go_files <- list.files(enrichment_dir, pattern = "_GO_results\\.rds$", recursive = TRUE, full.names = TRUE)
  go_files <- go_files[!grepl("_GSEA_", go_files)]
  if (length(go_files) == 0) { message("Skipping emapplots: no *_GO_results.rds files found."); return(invisible(NULL)) }

  suppressPackageStartupMessages({ library(clusterProfiler); library(enrichplot) })

  n_written <- 0
  for (grf in go_files) {
    tag   <- sub("_GO_results\\.rds$", "", basename(grf))
    parts <- regmatches(tag, regexec("^[^_]+_(.+)_dpi([^_]+)_(up|down)$", tag))[[1]]
    if (length(parts) != 4) { message("Could not parse GO file name: ", basename(grf)); next }
    comparison <- parts[2]
    direction  <- parts[4]

    go_results <- readRDS(grf)
    for (src in names(go_results)) {
      res <- go_results[[src]]
      if (nrow(as.data.frame(res)) < 3) next
      res_sim <- tryCatch(pairwise_termsim(res), error = function(e) NULL)
      if (is.null(res_sim)) next

      save_plot_data(list(result = res_sim, comparison = comparison, direction = direction, source = src),
                     paste0("11_emap_data_", comparison, "_", direction, "_", src))

      title <- paste(strwrap(paste0(label_comparison(comparison), ", ", direction,
                                    ": GO term map (", gsub("_", " ", src), ")"), width = 70),
                     collapse = "\n")
      p <- tryCatch(
        emapplot(res_sim, showCategory = 20) + ggtitle(title) +
          theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5)),
        error = function(e) { message("emapplot failed for ", comparison, " ", direction, ": ", conditionMessage(e)); NULL })
      if (!is.null(p)) {
        ggsave(file.path(plots_dir, paste0("11_emap_", comparison, "_", direction, "_", src, ".pdf")),
               p, width = 12, height = 12)
        n_written <- n_written + 1
      }
    }
  }
  cat("Wrote", n_written, "emapplots.\n")
})

# ---- 12. Genome-wide heatmap ----------------------------------------------------
run_section("12 Genome-wide heatmap", function() {
  if (is.null(vsd)) stop("no VST object")
  vmat <- assay(vsd)
  ord <- order(factor(as.character(colData(vsd)$model), levels = names(MODEL_DISPLAY)))
  vmat <- vmat[, ord, drop = FALSE]

  # drop genes without variation (cannot be z-scored); optionally keep the most variable genes
  sds <- apply(vmat, 1, sd)
  vmat <- vmat[is.finite(sds) & sds > 0, , drop = FALSE]
  if (is.finite(GENOME_HEATMAP_MAX_GENES) && nrow(vmat) > GENOME_HEATMAP_MAX_GENES) {
    top <- order(apply(vmat, 1, var), decreasing = TRUE)[seq_len(GENOME_HEATMAP_MAX_GENES)]
    vmat <- vmat[top, , drop = FALSE]
  }
  mat <- t(scale(t(vmat)))

  ann_col <- data.frame(Model = factor(model_labels[ord], levels = unname(MODEL_DISPLAY)),
                        row.names = colnames(mat))
  ann_colors <- list(Model = model_label_colors)

  ann_row <- NULL
  if (!is.null(patterns)) {
    pat <- as.character(patterns$pattern[match(rownames(mat), patterns$gene_id)])
    pat[is.na(pat)] <- PATTERN_NONE
    lv <- c(PATTERN_LEVELS, PATTERN_NONE)
    ann_row <- data.frame(Pattern = factor(pat, levels = lv[lv %in% pat]), row.names = rownames(mat))
    ann_colors$Pattern <- c(PATTERN_COLORS, setNames("grey92", PATTERN_NONE))[levels(ann_row$Pattern)]
  }

  # cluster rows once, reuse for PDF and PNG
  hc <- hclust(dist(mat), method = "ward.D2")
  gaps_col <- cumsum(table(factor(ann_col$Model, levels = unname(MODEL_DISPLAY))))
  gaps_col <- as.integer(gaps_col[gaps_col > 0 & gaps_col < ncol(mat)])

  draw <- function(file) {
    pheatmap(mat,
             cluster_rows = hc, cluster_cols = FALSE, gaps_col = gaps_col,
             annotation_col = ann_col, annotation_row = ann_row, annotation_colors = ann_colors,
             show_rownames = FALSE, treeheight_row = 40, border_color = NA,
             color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
             breaks = seq(-3, 3, length.out = 101),
             main = paste0("All expressed genes (n = ", nrow(mat), "), VST row z-scores"),
             filename = file, width = 8, height = 11)
  }
  draw(file.path(plots_dir, "12_genome_wide_heatmap.pdf"))
  draw(file.path(plots_dir, "12_genome_wide_heatmap.png"))

  # gene order of the clustering, so the plot can be read back into a table
  ord_tab <- data.frame(gene_id = rownames(mat)[hc$order], heatmap_row = seq_len(nrow(mat)),
                        stringsAsFactors = FALSE)
  nm <- unique(do.call(rbind, lapply(expl, function(d) {
    if (!"gene_name" %in% names(d)) d$gene_name <- NA_character_
    d[, c("gene_id", "gene_name")]
  })))
  ord_tab$gene_name <- nm$gene_name[match(ord_tab$gene_id, nm$gene_id)]
  if (!is.null(ann_row)) ord_tab$pattern <- as.character(ann_row$Pattern[match(ord_tab$gene_id, rownames(ann_row))])
  write.table(ord_tab, file.path(plots_dir, "12_genome_wide_heatmap_gene_order.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  save_plot_data(list(matrix = mat, hclust = hc, annotation_col = ann_col, annotation_row = ann_row),
                 "12_genome_wide_heatmap_data")
  cat("Wrote genome-wide heatmap (", nrow(mat), "genes ).\n")
})

# ---- 13. Venn diagrams of enriched terms ----------------------------------------
# Sets are the significant terms (p.adjust < TERM_PADJ) of each contrast. All contrasts
# contain 2D or share a model, so "common" means enriched in both comparisons, not a
# per-model signature.
run_section("13 Term Venns", function() {
  f <- file.path(tables_dir, paste0("3_master_enrichment_ora_", species, ".tsv"))
  if (!file.exists(f)) { message("Skipping term Venns: ", f, " not found."); return(invisible(NULL)) }
  ora <- read.delim(f, stringsAsFactors = FALSE)
  ora <- ora[!is.na(ora$p.adjust) & ora$p.adjust < TERM_PADJ, ]
  if (nrow(ora) == 0) { message("Skipping term Venns: no significant terms."); return(invisible(NULL)) }

  cmps <- c(intersect(names(COMPARISON_DISPLAY), unique(ora$comparison)),
            setdiff(unique(ora$comparison), names(COMPARISON_DISPLAY)))
  have_venn <- requireNamespace("ggVennDiagram", quietly = TRUE)
  if (!have_venn) message("ggVennDiagram not available; writing the overlap tables only.")
  all_sets <- list()

  for (grp in names(TERM_VENN_GROUPS)) {
    for (dir_label in c("up", "down")) {
      sub <- ora[ora$term_type %in% TERM_VENN_GROUPS[[grp]] & ora$direction == dir_label, ]
      if (nrow(sub) == 0) { message("No ", grp, " terms ", dir_label, "; skipping."); next }

      sets <- lapply(cmps, function(cd) unique(sub$ID[sub$comparison == cd]))
      names(sets) <- cmps
      terms <- sub[!duplicated(sub$ID), c("ID", "Description", "term_type")]
      tab <- data.frame(terms, stringsAsFactors = FALSE)
      for (cd in cmps) tab[[cd]] <- tab$ID %in% sets[[cd]]
      tab$n_contrasts  <- rowSums(tab[, cmps, drop = FALSE])
      tab$in_contrasts <- apply(tab[, cmps, drop = FALSE], 1, function(x) paste(cmps[as.logical(x)], collapse = "+"))
      tab <- tab[order(-tab$n_contrasts, tab$in_contrasts, tab$Description), ]
      key <- paste0(grp, "_", dir_label)
      write.table(tab, file.path(plots_dir, paste0("13_term_overlap_", key, ".tsv")),
                  sep = "\t", quote = FALSE, row.names = FALSE)
      all_sets[[key]] <- list(sets = sets, table = tab)

      nonempty <- sets[vapply(sets, length, integer(1)) > 0]
      if (have_venn && length(nonempty) >= 2) {
        venn_sets <- nonempty
        names(venn_sets) <- sub(" vs ", "\nvs ", label_comparison(names(nonempty)))
        tryCatch({
          p <- ggVennDiagram::ggVennDiagram(venn_sets, label_alpha = 0) +
            scale_fill_gradient(low = "#F4FAFE", high = "#4981BF") +
            scale_x_continuous(expand = expansion(mult = 0.25)) +
            labs(title = paste0(grp, " terms enriched in ", dir_label, "-regulated genes"),
                 subtitle = paste0("Terms with adjusted p < ", TERM_PADJ)) +
            theme(plot.title = element_text(hjust = 0.5, face = "bold"),
                  plot.subtitle = element_text(hjust = 0.5))
          ggsave(file.path(plots_dir, paste0("13_term_venn_", key, ".pdf")), p, width = 10, height = 8)
        }, error = function(e) message("Venn failed for ", key, ": ", conditionMessage(e)))
      } else if (have_venn) {
        message("Fewer than two contrasts have ", key, " terms; no Venn drawn (table written).")
      }
    }
  }
  save_plot_data(all_sets, "13_term_venn_data")
  cat("Wrote term overlap tables / Venns.\n")
})

# ---- 14. GO treemaps (rrvgo) ----------------------------------------------------
run_section("14 GO treemap", function() {
  if (!requireNamespace("rrvgo", quietly = TRUE) || !requireNamespace("treemap", quietly = TRUE))
    stop("packages rrvgo and treemap are required (conda: bioconductor-rrvgo, r-treemap)")
  if (!requireNamespace(TREEMAP_ORGDB, quietly = TRUE)) stop("annotation package ", TREEMAP_ORGDB, " not available")
  f <- file.path(tables_dir, paste0("3_master_enrichment_ora_", species, ".tsv"))
  if (!file.exists(f)) { message("Skipping GO treemaps: ", f, " not found."); return(invisible(NULL)) }
  ora <- read.delim(f, stringsAsFactors = FALSE)
  ora <- ora[!is.na(ora$p.adjust) & ora$p.adjust < TERM_PADJ & ora$term_type %in% TREEMAP_ONTOLOGIES &
               grepl("^GO:", ora$ID), ]
  if (nrow(ora) == 0) { message("Skipping GO treemaps: no significant GO terms."); return(invisible(NULL)) }

  n_written <- 0
  saved <- list()
  for (ont in TREEMAP_ONTOLOGIES) {
    o <- ora[ora$term_type == ont, ]
    if (nrow(o) == 0) next
    # one similarity matrix for all terms of this ontology, subset for each result
    sim <- rrvgo::calculateSimMatrix(unique(o$ID), orgdb = TREEMAP_ORGDB, ont = ont, method = "Rel")
    if (is.null(sim) || nrow(sim) < 2) { message("Too few GO ", ont, " terms with similarity; skipping."); next }

    for (cd in unique(o$comparison)) for (dir_label in c("up", "down")) {
      r <- o[o$comparison == cd & o$direction == dir_label, ]
      r <- r[!duplicated(r$ID) & r$ID %in% rownames(sim), ]
      if (nrow(r) < TREEMAP_MIN_TERMS) next
      scores <- setNames(-log10(pmax(r$p.adjust, 1e-300)), r$ID)
      red <- tryCatch(rrvgo::reduceSimMatrix(sim[r$ID, r$ID, drop = FALSE], scores,
                                             threshold = TREEMAP_SIM_THRESHOLD, orgdb = TREEMAP_ORGDB),
                      error = function(e) { message("reduceSimMatrix failed for ", cd, " ", dir_label, ": ", conditionMessage(e)); NULL })
      if (is.null(red) || nrow(red) == 0) next

      tag <- paste0(cd, "_", dir_label, "_", ont)
      write.table(red, file.path(plots_dir, paste0("14_go_treemap_terms_", tag, ".tsv")),
                  sep = "\t", quote = FALSE, row.names = FALSE)
      saved[[tag]] <- red
      pdf(file.path(plots_dir, paste0("14_go_treemap_", tag, ".pdf")), width = 10, height = 7)
      ok <- tryCatch({
        treemap::treemap(red, index = c("parentTerm", "term"), vSize = "size", type = "index",
                         title = paste0(label_comparison(cd), ", ", dir_label, ": GO ", ont,
                                        " terms (grouped by similarity)"),
                         inflate.labels = FALSE, lowerbound.cex.labels = 0, bg.labels = 0,
                         position.legend = "none", fontsize.title = 12)
        TRUE
      }, error = function(e) { message("treemap failed for ", tag, ": ", conditionMessage(e)); FALSE })
      dev.off()
      if (ok) n_written <- n_written + 1
    }
  }
  save_plot_data(saved, "14_go_treemap_data")
  cat("Wrote", n_written, "GO treemaps.\n")
})

# ---- 15. Genome-wide heatmap, absolute expression (unscaled VST) -----------------
run_section("15 Genome-wide heatmap (absolute)", function() {
  if (is.null(vsd)) stop("no VST object")
  vmat <- assay(vsd)
  ord <- order(factor(as.character(colData(vsd)$model), levels = names(MODEL_DISPLAY)))
  vmat <- vmat[, ord, drop = FALSE]
  sds <- apply(vmat, 1, sd)
  vmat <- vmat[is.finite(sds) & sds > 0, , drop = FALSE]
  if (is.finite(GENOME_HEATMAP_MAX_GENES) && nrow(vmat) > GENOME_HEATMAP_MAX_GENES) {
    top <- order(apply(vmat, 1, var), decreasing = TRUE)[seq_len(GENOME_HEATMAP_MAX_GENES)]
    vmat <- vmat[top, , drop = FALSE]
  }

  hc <- hclust(dist(t(scale(t(vmat)))), method = "ward.D2")
  ann_col <- data.frame(Model = factor(model_labels[ord], levels = unname(MODEL_DISPLAY)),
                        row.names = colnames(vmat))
  gaps_col <- cumsum(table(ann_col$Model))
  gaps_col <- as.integer(gaps_col[gaps_col > 0 & gaps_col < ncol(vmat)])

  lo <- quantile(vmat, 0.01); hi <- quantile(vmat, 0.99); mid <- median(vmat)
  brks <- c(seq(lo, mid, length.out = 51), seq(mid, hi, length.out = 51)[-1])
  brks[1] <- min(vmat); brks[length(brks)] <- max(vmat)

  draw <- function(file) {
    pheatmap(vmat,
             cluster_rows = hc, cluster_cols = FALSE, gaps_col = gaps_col,
             annotation_col = ann_col, annotation_colors = list(Model = model_label_colors), 
             annotation_names_col = FALSE,
             show_rownames = FALSE, treeheight_row = 40, border_color = NA,
             color = colorRampPalette(c("#2166AC", "white",  "#B2182B"))(100), breaks = brks,
             main = paste0("All expressed genes (n = ", nrow(vmat), "), absolute expression (VST)"),
             filename = file, width = 8, height = 11)
  }
  draw(file.path(plots_dir, "15_genome_wide_heatmap_absolute.pdf"))
  draw(file.path(plots_dir, "15_genome_wide_heatmap_absolute.png"))
  save_plot_data(list(matrix = vmat, hclust = hc, annotation_col = ann_col),
                 "15_genome_wide_heatmap_absolute_data")
  cat("Wrote absolute-expression heatmap (", nrow(vmat), "genes ).\n")
})

# ---- Summary --------------------------------------------------------------------
if (length(failed) > 0) {
  writeLines(failed, file.path(plots_dir, "FAILED_SECTIONS.txt"))
  cat("\nSECTIONS THAT FAILED (see plots/FAILED_SECTIONS.txt):\n", paste0(" - ", failed, collapse = "\n"), "\n")
} else {
  cat("\nAll plot sections finished.\n")
}
cat("Plots written to:", plots_dir, "\n")

