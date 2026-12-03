#!/usr/bin/env Rscript
# =============================================================================
# volcano_methylation_plots.R
# Volcano Plots and DNA Methylation Filtering / Visualisation
#
# Covers:
#   1. EnhancedVolcano plot from DESeq2 or iDEP output
#   2. Differential methylation filtering (promoter, hyper/hypo, p-value)
#   3. Pie chart of methylation annotation distribution
#   4. Summary of methylation direction (hyper vs hypo counts)
#   5. Extract and save unique gene lists from DMR tables
#
# Input files (set paths in CONFIG):
#   DEG_FILE   — CSV with columns: Gene/Symbol, log2FC, padj
#   DMR_FILE   — CSV with columns: annotation, meth.diff, pvalue, SYMBOL
#
# Output:
#   results/figures/Volcano_plot.png
#   results/figures/Pie_promoter_methylation.png
#   results/tables/hypermethylated_genes.txt
#   results/tables/hypomethylated_genes.txt
#
# Dependencies: BiocManager, EnhancedVolcano, ggplot2, dplyr, tidyverse
# Author: Christian Abosede (github.com/Arakunrindare)
# =============================================================================

if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("EnhancedVolcano", ask = FALSE)

library(EnhancedVolcano)
library(ggplot2)
library(dplyr)
library(tidyverse)

# ── CONFIG ───────────────────────────────────────────────────────────────────
DEG_FILE   <- "DESeq2_results_full.csv"   # Differential expression results
DMR_FILE   <- ""                           # Differential methylation results;
                                           # leave "" to skip methylation section

GENE_COL   <- "GeneSymbol"    # Column name for gene symbols in DEG_FILE
X_COL      <- "log2FoldChange"
Y_COL      <- "padj"

VOLCANO_TITLE    <- "Differentially Expressed Genes"
FC_CUTOFF        <- 1.0
P_CUTOFF         <- 0.05
GENES_TO_LABEL   <- character(0)   # e.g. c("Wnt4", "Pax7") — empty = auto-label
X_LIM            <- c(-10, 10)

METH_DIFF_CUTOFF <- 25     # Minimum absolute methylation difference (%)
METH_P_CUTOFF    <- 0.05   # p-value threshold for DMRs

OUTPUT_DIR <- "results"
FIG_DIR    <- file.path(OUTPUT_DIR, "figures")
TAB_DIR    <- file.path(OUTPUT_DIR, "tables")
# ─────────────────────────────────────────────────────────────────────────────

dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)


# =============================================================================
# SECTION 1 — EnhancedVolcano plot
# =============================================================================

deg_data <- read.csv(DEG_FILE, header = TRUE)

EnhancedVolcano(
  deg_data,
  lab       = deg_data[[GENE_COL]],
  x         = X_COL,
  y         = Y_COL,
  title     = VOLCANO_TITLE,
  pCutoff   = P_CUTOFF,
  FCcutoff  = FC_CUTOFF,
  selectLab = GENES_TO_LABEL,
  xlim      = X_LIM
)

ggsave(file.path(FIG_DIR, "Volcano_plot.png"),
       width = 10, height = 8, dpi = 600)


# =============================================================================
# SECTION 2 — Differential methylation filtering
# Requires a DMR table with columns:
#   annotation  — genomic region (e.g. "Promoter (<=1kb)")
#   meth.diff   — methylation difference (positive = hyper, negative = hypo)
#   pvalue      — raw p-value
#   SYMBOL      — gene symbol
# =============================================================================

if (nzchar(DMR_FILE) && file.exists(DMR_FILE)) {

  dmr <- read.csv(DMR_FILE, header = TRUE)

  # Filter: promoter regions, |meth.diff| >= threshold, p <= threshold
  promoter_dmr <- dmr %>%
    filter(startsWith(annotation, "Promoter")) %>%
    filter(abs(meth.diff) >= METH_DIFF_CUTOFF) %>%
    filter(pvalue <= METH_P_CUTOFF)

  hyper <- promoter_dmr %>% filter(meth.diff >= METH_DIFF_CUTOFF)
  hypo  <- promoter_dmr %>% filter(meth.diff <= -METH_DIFF_CUTOFF)

  cat("Promoter DMRs:\n")
  cat("  Hypermethylated:", nrow(hyper), "\n")
  cat("  Hypomethylated:", nrow(hypo), "\n")

  write.table(unique(hyper$SYMBOL), file.path(TAB_DIR, "hypermethylated_genes.txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  write.table(unique(hypo$SYMBOL),  file.path(TAB_DIR, "hypomethylated_genes.txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
  write.table(hyper, file.path(TAB_DIR, "Promoter_hyper_DMRs.csv"),
              sep = ",", quote = FALSE, row.names = FALSE)


  # =============================================================================
  # SECTION 3 — Pie chart: promoter annotation distribution
  # =============================================================================

  make_meth_pie <- function(df, title, colors = c("red", "blue", "green")) {
    pie_df <- data.frame(table(df$annotation))
    colnames(pie_df) <- c("Annotation", "Count")

    ggplot(pie_df, aes(x = "", y = Count, fill = Annotation)) +
      geom_bar(stat = "identity") +
      coord_polar(theta = "y") +
      labs(title = title, fill = "Region") +
      theme_void() +
      scale_fill_manual(values = colors) +
      theme(legend.position = "right") +
      geom_text(aes(label = Count),
                position = position_stack(vjust = 0.5), size = 5)
  }

  p_hyper <- make_meth_pie(hyper, "Hypermethylated promoter region distribution")
  p_hypo  <- make_meth_pie(hypo,  "Hypomethylated promoter region distribution")

  ggsave(file.path(FIG_DIR, "Pie_promoter_hypermethylation.png"),
         p_hyper, width = 7, height = 6, dpi = 300)
  ggsave(file.path(FIG_DIR, "Pie_promoter_hypomethylation.png"),
         p_hypo, width = 7, height = 6, dpi = 300)


  # =============================================================================
  # SECTION 4 — Genome-wide hyper/hypo summary (all DMRs, not just promoters)
  # =============================================================================

  pos_count <- sum(dmr$meth.diff > 0, na.rm = TRUE)
  neg_count <- sum(dmr$meth.diff < 0, na.rm = TRUE)

  cat("\nGenome-wide methylation direction:\n")
  cat("  Hypermethylated DMRs:", pos_count, "\n")
  cat("  Hypomethylated DMRs:", neg_count, "\n")

  pie_data <- data.frame(
    Label = c("Hypermethylated", "Hypomethylated"),
    Count = c(pos_count, neg_count)
  )

  p_overall <- ggplot(pie_data, aes(x = "", y = Count, fill = Label)) +
    geom_bar(stat = "identity", width = 1) +
    coord_polar(theta = "y") +
    labs(title = "Global distribution of methylation changes", fill = "Direction") +
    theme_void() +
    scale_fill_manual(values = c("red", "blue")) +
    theme(legend.position = "right") +
    geom_text(aes(label = Count),
              position = position_stack(vjust = 0.5), size = 5)

  ggsave(file.path(FIG_DIR, "Pie_global_methylation_direction.png"),
         p_overall, width = 6, height = 6, dpi = 300)

} else {
  message("DMR_FILE not set or not found — skipping methylation sections.")
}

message("Done. Outputs in: ", OUTPUT_DIR)
