#!/usr/bin/env Rscript
# =============================================================================
# go_enrichment_analysis.R
# GO and Pathway Enrichment Analysis with clusterProfiler and Enrichr
#
# Covers:
#   1. Gene symbol → Entrez ID conversion    (bitr / org.Mm.eg.db)
#   2. GO Biological Process enrichment      (clusterProfiler::enrichGO)
#   3. Dot plot and bar plot of top GO terms (ggplot2)
#   4. Venn diagram of two gene lists        (VennDiagram)
#   5. Bar plot of enriched terms by count   (ggplot2)
#
# Input:
#   GENE_LIST_FILE  — plain-text file, one gene symbol per line
#   BACKGROUND_FILE — optional background gene list (universe); leave "" to
#                     use all genes in the annotation database
#
# Output:
#   GO_BP_enrichment.csv           — full enrichment table
#   GO_BP_dotplot.png
#   GO_BP_barplot.png
#   Venn_list1_vs_list2.png        — if two lists are provided
#
# Usage:
#   Rscript go_enrichment_analysis.R
#   (or source() it inside an Rmd/interactive session)
#
# Dependencies: BiocManager, clusterProfiler, org.Mm.eg.db (or org.Hs.eg.db),
#               DOSE, ggplot2, VennDiagram, readxl, dplyr
# Author: Christian Abosede (github.com/Arakunrindare)
# =============================================================================

if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("clusterProfiler", "org.Mm.eg.db", "DOSE"), ask = FALSE)

library(clusterProfiler)
library(org.Mm.eg.db)        # swap for org.Hs.eg.db if using human data
library(DOSE)
library(ggplot2)
library(VennDiagram)
library(dplyr)

# ── CONFIG ───────────────────────────────────────────────────────────────────
GENE_LIST_FILE  <- "gene_list.txt"       # One gene symbol per line
BACKGROUND_FILE <- ""                    # Optional background list; "" = all
OUTPUT_DIR      <- "results/enrichment"
SPECIES_DB      <- org.Mm.eg.db          # org.Hs.eg.db for human

P_CUTOFF <- 0.05
Q_CUTOFF <- 0.05
# ─────────────────────────────────────────────────────────────────────────────

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)


# =============================================================================
# SECTION 1 — Load gene list and convert symbols to Entrez IDs
# =============================================================================

gene_symbols <- readLines(GENE_LIST_FILE)
gene_symbols <- gene_symbols[gene_symbols != ""]

gene_entrez <- bitr(
  gene_symbols,
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = SPECIES_DB
)

universe <- NULL
if (nzchar(BACKGROUND_FILE) && file.exists(BACKGROUND_FILE)) {
  bg_symbols <- readLines(BACKGROUND_FILE)
  bg_entrez  <- bitr(bg_symbols, fromType = "SYMBOL",
                     toType = "ENTREZID", OrgDb = SPECIES_DB)
  universe   <- bg_entrez$ENTREZID
}


# =============================================================================
# SECTION 2 — GO Biological Process enrichment (clusterProfiler)
# =============================================================================

go_bp <- enrichGO(
  gene          = gene_entrez$ENTREZID,
  universe      = universe,
  OrgDb         = SPECIES_DB,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = P_CUTOFF,
  qvalueCutoff  = Q_CUTOFF,
  readable      = TRUE
)

write.table(go_bp, file.path(OUTPUT_DIR, "GO_BP_enrichment.csv"),
            sep = ",", row.names = TRUE, col.names = TRUE)


# =============================================================================
# SECTION 3 — Dot plot of top GO terms
# =============================================================================

if (nrow(go_bp) > 0) {
  png(file.path(OUTPUT_DIR, "GO_BP_dotplot.png"),
      width = 10, height = 8, units = "in", res = 300)
  print(dotplot(go_bp, showCategory = 20,
                title = "GO Biological Process — top 20 terms"))
  dev.off()
} else {
  message("No significant GO BP terms found at current thresholds.")
}


# =============================================================================
# SECTION 4 — Bar plot: enriched terms by gene count and p-value
#
# Input format expected in BAR_DATA_FILE (Excel or CSV):
#   Column 1: Term    — GO term or pathway name
#   Column 2: Count   — number of genes in the term
#   Column 3: PValue  — raw p-value
# =============================================================================

BAR_DATA_FILE <- "enriched_terms.xlsx"   # set "" to skip this section

if (nzchar(BAR_DATA_FILE) && file.exists(BAR_DATA_FILE)) {
  if (!require("readxl", quietly = TRUE)) install.packages("readxl")
  library(readxl)

  bar_data <- read_excel(BAR_DATA_FILE)

  color_palette <- c("blue", "red", "green")

  p_bar <- ggplot(bar_data, aes(x = reorder(Term, Count), y = Count, fill = PValue)) +
    geom_bar(stat = "identity") +
    scale_fill_gradientn(colors = color_palette) +
    labs(x = "Term", y = "Gene Count", fill = "P-value",
         title = "Enriched terms by gene count and p-value") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  ggsave(file.path(OUTPUT_DIR, "GO_term_barplot.png"),
         p_bar, width = 8, height = 6, dpi = 300)
}


# =============================================================================
# SECTION 5 — Venn diagram: overlap between two gene lists
#
# GENE_LIST_2_FILE can be a second enrichment list (e.g. hypomethylated genes)
# or any second set of gene symbols.
# =============================================================================

GENE_LIST_2_FILE <- ""   # set to a second gene list file to enable Venn

if (nzchar(GENE_LIST_2_FILE) && file.exists(GENE_LIST_2_FILE)) {
  gene_list1 <- readLines(GENE_LIST_FILE)
  gene_list2 <- readLines(GENE_LIST_2_FILE)

  LIST1_LABEL <- "Gene list 1"
  LIST2_LABEL <- "Gene list 2"

  venn_plot <- venn.diagram(
    x              = setNames(list(gene_list1, gene_list2),
                              c(LIST1_LABEL, LIST2_LABEL)),
    category.names = c(LIST1_LABEL, LIST2_LABEL),
    fill           = c("skyblue", "pink"),
    alpha          = 0.5,
    cex            = 1.5,
    fontfamily     = "sans",
    fontface       = "bold",
    filename       = file.path(OUTPUT_DIR, "Venn_list1_vs_list2.png"),
    output         = TRUE
  )

  cat("Overlap:", length(intersect(gene_list1, gene_list2)), "genes\n")
  cat("Unique to list 1:", length(setdiff(gene_list1, gene_list2)), "\n")
  cat("Unique to list 2:", length(setdiff(gene_list2, gene_list1)), "\n")
}

message("Enrichment analysis complete. Results in: ", OUTPUT_DIR)
