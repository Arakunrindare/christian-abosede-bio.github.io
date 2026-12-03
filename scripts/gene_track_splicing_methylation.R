#!/usr/bin/env Rscript
# =============================================================================
# gene_track_splicing_methylation.R
# Gene Track Visualisation: Splicing Events and DNA Methylation
#
# Generates custom gene-body track plots that overlay two independent layers
# of regulatory information onto the same genomic coordinate system:
#
#   Layer 1 — Alternative splicing events (from rMATS output)
#             Coloured rectangles on the exon track show event type and
#             direction (Inclusion = green, Skipping = orange, Neutral = grey).
#             Each event is labelled with its type and delta-PSI value.
#
#   Layer 2 — DNA methylation changes (from DMR analysis, e.g. EM-seq / WGBS)
#             Vertical segments and points above the gene body show each DMR's
#             genomic position, magnitude of methylation change, and direction
#             (Hyper = red, Hypo = blue). Segment width scales with DMR length.
#
# Three plot modes — choose one per gene:
#   plot_gene_track()             — both splicing AND methylation layers
#   plot_splicing_only_track()    — splicing only (gene has no gene-body DMR)
#   plot_methylation_only_track() — methylation only (gene has no sig. splicing)
#
# Convenience symbol wrappers also provided:
#   plot_gene_track_by_symbol()
#   plot_splicing_only_by_symbol()
#   plot_methylation_only_by_symbol()
#
# Required input objects (produced by upstream analysis):
#   exons_by_gene     — GRangesList from makeTxDbFromGFF(), exonsBy(by="gene")
#   all_splicing_sig  — data frame of significant rMATS events (all 5 types),
#                       filtered and coord-harmonised (see note below)
#   dmr_genebodies    — data frame of gene-body DMRs with columns:
#                       gene_id, GeneSymbol, chr, start, end, ctrl_exp_diff
#   gene_symbol_to_id — data frame with columns: GeneSymbol, Ensembl_ID
#                       (built from DESeq2 results)
#
# Note on all_splicing_sig columns:
#   event_type, event_start, event_end, event_id, GeneID, geneSymbol,
#   IncLevelDifference, FDR, splice_type, sig (TRUE/FALSE)
#   Build this table with harmonize_coords() applied to rMATS JC.txt files.
#
# Output:
#   PNG files saved via save_fig() — set FIG_DIR in CONFIG below.
#
# Dependencies: ggplot2, ggrepel, GenomicFeatures, GenomicRanges,
#               GenomeInfoDb, dplyr, txdbmaker
# Author: Christian Abosede (github.com/Arakunrindare)
# =============================================================================

library(ggplot2)
library(ggrepel)
library(GenomicFeatures)
library(GenomicRanges)
library(GenomeInfoDb)
library(dplyr)

# ── CONFIG ───────────────────────────────────────────────────────────────────
FIG_DIR <- "results/figures"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

save_fig <- function(plot, filename, width = 7, height = 4.5, dpi = 600) {
  ggsave(filename = file.path(FIG_DIR, filename), plot = plot,
         width = width, height = height, dpi = dpi)
}
# ─────────────────────────────────────────────────────────────────────────────


# =============================================================================
# HELPER: multi-source gene symbol lookup
# Checks (in order): DMR table → DESeq2 results → splicing table → Ensembl ID
# =============================================================================

lookup_gene_symbol <- function(gene_id_clean) {
  sym <- dmr_genebodies %>%
    filter(gene_id == gene_id_clean) %>%
    pull(GeneSymbol) %>% na.omit() %>% unique()
  if (length(sym) > 0) return(sym[1])

  sym <- gene_symbol_to_id %>%
    filter(Ensembl_ID == gene_id_clean) %>%
    pull(GeneSymbol) %>% na.omit() %>% unique()
  if (length(sym) > 0) return(sym[1])

  sym <- all_splicing_sig %>%
    mutate(GeneID_clean = sub("\\..*$", "", gsub('"', '', GeneID))) %>%
    filter(GeneID_clean == gene_id_clean) %>%
    pull(geneSymbol) %>% na.omit() %>% unique()
  if (length(sym) > 0) return(sym[1])

  gene_id_clean
}


# =============================================================================
# HELPER: chromosome naming
# Ensures chr-prefixed names (chr1, chr2, ...) — renames levels safely
# without overwriting seqlevels directly (which requires pre-registration).
# =============================================================================

add_chr_prefix_if_needed <- function(gr) {
  current_levels <- seqlevels(gr)
  if (length(current_levels) == 0 || any(grepl("^chr", current_levels))) return(gr)
  mapping <- setNames(paste0("chr", current_levels), current_levels)
  renameSeqlevels(gr, mapping)
}


# =============================================================================
# PLOT FUNCTION 1 — Both splicing AND methylation
# =============================================================================

plot_gene_track <- function(gene_id_clean, save_name = NULL) {

  if (!gene_id_clean %in% names(exons_by_gene)) {
    message("Gene not found in txdb: ", gene_id_clean); return(invisible(NULL))
  }

  gene_exons  <- exons_by_gene[[gene_id_clean]]
  gene_symbol <- lookup_gene_symbol(gene_id_clean)

  exon_df <- data.frame(start = start(gene_exons), end = end(gene_exons)) %>%
    distinct() %>% arrange(start)
  if (nrow(exon_df) == 0) {
    message("No exon coordinates for: ", gene_id_clean); return(invisible(NULL))
  }

  strand_dir <- unique(as.character(strand(gene_exons)))
  strand_dir <- strand_dir[strand_dir %in% c("+", "-")]
  strand_dir <- if (length(strand_dir) == 0) "+" else strand_dir[1]

  gene_start     <- min(exon_df$start)
  gene_end       <- max(exon_df$end)
  gene_length_kb <- round((gene_end - gene_start) / 1000, 1)
  arrow_start    <- if (strand_dir == "+") gene_start else gene_end
  arrow_end      <- if (strand_dir == "+") gene_end   else gene_start

  splice_df <- all_splicing_sig %>%
    mutate(GeneID_clean = sub("\\..*$", "", gsub('"', '', GeneID))) %>%
    filter(GeneID_clean == gene_id_clean, !is.na(event_start), !is.na(event_end)) %>%
    distinct(event_id, event_start, event_end, event_type, splice_type,
             IncLevelDifference, .keep_all = TRUE) %>%
    mutate(
      splice_outcome = case_when(
        splice_type == "Inclusion" ~ "Inclusion",
        splice_type == "Skipping"  ~ "Skipping",
        TRUE ~ "Neutral"
      ),
      label_text = paste0(event_type, "\nΔPSI = ", round(IncLevelDifference, 2))
    )

  cpg_df <- dmr_genebodies %>%
    filter(gene_id == gene_id_clean) %>%
    select(start, end, ctrl_exp_diff) %>%
    distinct() %>%
    filter(!is.na(ctrl_exp_diff)) %>%
    mutate(
      position   = start,
      meth_mag   = abs(ctrl_exp_diff),
      meth_dir   = case_when(ctrl_exp_diff > 0 ~ "Hyper",
                             ctrl_exp_diff < 0 ~ "Hypo",
                             TRUE ~ NA_character_),
      dmr_length = end - start
    )

  exon_ymin <- -0.6; exon_ymax <- -0.3; cpg_height <- 0.35
  splicing_offset_step <- 0.2

  if (nrow(splice_df) > 0) {
    splice_df <- splice_df %>%
      mutate(
        event_group = as.numeric(factor(event_type)),
        label_y     = exon_ymin - (event_group * splicing_offset_step) - 0.2
      )
  }

  p <- ggplot() +
    geom_rect(data = exon_df,
              aes(xmin = start, xmax = end, ymin = exon_ymin, ymax = exon_ymax),
              fill = "black", linewidth = 0.25) +
    geom_segment(aes(x = arrow_start, xend = arrow_end,
                     y = 0 - 0.3, yend = 0 - 0.3),
                 linewidth = 0.25, colour = "black", alpha = 0.75,
                 arrow = arrow(length = unit(0.35, "cm"), type = "closed"))

  if (nrow(splice_df) > 0) {
    p <- p +
      geom_rect(data = splice_df,
                aes(xmin = event_start, xmax = event_end,
                    ymin = exon_ymin, ymax = exon_ymax, fill = splice_outcome),
                colour = "forestgreen", linewidth = 0.75) +
      geom_text_repel(data = splice_df,
                      aes(x = (event_start + event_end) / 2, y = label_y,
                          label = label_text),
                      size = 4.25, direction = "y", nudge_y = -0.25,
                      segment.size = 0.2, max.overlaps = Inf)
  }

  if (nrow(cpg_df) > 0) {
    p <- p +
      geom_segment(data = cpg_df,
                   aes(x = position, xend = position,
                       y = 0 - 0.3, yend = 0 - 0.3 + cpg_height,
                       colour = meth_dir, linewidth = dmr_length),
                   alpha = 0.75) +
      geom_point(data = cpg_df,
                 aes(x = position, y = 0 - 0.3 + cpg_height,
                     colour = meth_dir, size = meth_mag))
  }

  p <- p +
    scale_colour_manual(values = c(Hyper = "red", Hypo = "steelblue"),
                        name = "Methylation")

  if (nrow(cpg_df) > 0) {
    p <- p +
      scale_linewidth_continuous(name = "DMR length", range = c(0.5, 2.0)) +
      scale_size_continuous(name = "|Δ methylation|", range = c(0.5, 2.0))
  }

  if (nrow(splice_df) > 0) {
    p <- p +
      scale_fill_manual(
        values = c(Inclusion = "forestgreen", Skipping = "darkorange2", Neutral = "grey50"),
        name = "Splicing outcome"
      )
  }

  p <- p +
    coord_cartesian(ylim = c(-1.5, 1.2)) +
    labs(title   = paste0(gene_id_clean, " — ", gene_symbol),
         x       = paste0("Genomic position (", gene_length_kb, " kb)"),
         y       = NULL) +
    theme_classic(base_size = 11.5) +
    theme(axis.text.y  = element_blank(), axis.ticks.y = element_blank(),
          legend.position = "right", legend.box = "vertical",
          legend.text     = element_text(size = 12),
          plot.title      = element_text(hjust = 0.5, face = "bold"),
          legend.key.height = unit(0.5, "cm"),
          legend.spacing.y  = unit(0.01, "cm")) +
    guides(size = guide_legend(order = 1), colour = guide_legend(order = 1),
           fill = guide_legend(order = 2), linewidth = guide_legend(order = 3))

  if (!is.null(save_name)) save_fig(p, save_name)
  p
}


# =============================================================================
# PLOT FUNCTION 2 — Splicing only (gene has no gene-body DMR)
# =============================================================================

plot_splicing_only_track <- function(gene_id_clean, save_name = NULL) {

  if (!gene_id_clean %in% names(exons_by_gene)) {
    message("Gene not found in txdb: ", gene_id_clean); return(invisible(NULL))
  }

  gene_exons  <- exons_by_gene[[gene_id_clean]]
  gene_symbol <- lookup_gene_symbol(gene_id_clean)

  exon_df <- data.frame(start = start(gene_exons), end = end(gene_exons)) %>%
    distinct() %>% arrange(start)
  if (nrow(exon_df) == 0) {
    message("No exon coordinates for: ", gene_id_clean); return(invisible(NULL))
  }

  strand_dir <- unique(as.character(strand(gene_exons)))
  strand_dir <- strand_dir[strand_dir %in% c("+", "-")]
  strand_dir <- if (length(strand_dir) == 0) "+" else strand_dir[1]

  gene_start     <- min(exon_df$start)
  gene_end       <- max(exon_df$end)
  gene_length_kb <- round((gene_end - gene_start) / 1000, 1)
  arrow_start    <- if (strand_dir == "+") gene_start else gene_end
  arrow_end      <- if (strand_dir == "+") gene_end   else gene_start

  splice_df <- all_splicing_sig %>%
    mutate(GeneID_clean = sub("\\..*$", "", gsub('"', '', GeneID))) %>%
    filter(GeneID_clean == gene_id_clean, !is.na(event_start), !is.na(event_end)) %>%
    distinct(event_id, event_start, event_end, event_type, splice_type,
             IncLevelDifference, .keep_all = TRUE) %>%
    mutate(
      splice_outcome = case_when(
        splice_type == "Inclusion" ~ "Inclusion",
        splice_type == "Skipping"  ~ "Skipping",
        TRUE ~ "Neutral"
      ),
      label_text = paste0(event_type, "\nΔPSI = ", round(IncLevelDifference, 2))
    )

  if (nrow(splice_df) == 0) {
    message("No significant splicing events for: ", gene_id_clean)
    return(invisible(NULL))
  }

  exon_ymin <- -0.6; exon_ymax <- -0.3
  splice_df <- splice_df %>%
    mutate(event_group = as.numeric(factor(event_type)),
           label_y     = exon_ymin - (event_group * 0.2) - 0.2)

  p <- ggplot() +
    geom_rect(data = exon_df,
              aes(xmin = start, xmax = end, ymin = exon_ymin, ymax = exon_ymax),
              fill = "black", linewidth = 0.25) +
    geom_segment(aes(x = arrow_start, xend = arrow_end,
                     y = exon_ymax, yend = exon_ymax),
                 linewidth = 0.25, colour = "black", alpha = 0.75,
                 arrow = arrow(length = unit(0.35, "cm"), type = "closed")) +
    geom_rect(data = splice_df,
              aes(xmin = event_start, xmax = event_end,
                  ymin = exon_ymin, ymax = exon_ymax, fill = splice_outcome),
              colour = "forestgreen", linewidth = 0.75) +
    geom_text_repel(data = splice_df,
                    aes(x = (event_start + event_end) / 2, y = label_y,
                        label = label_text),
                    size = 3, direction = "y", nudge_y = -0.25,
                    segment.size = 0.2, max.overlaps = Inf) +
    scale_fill_manual(
      values = c(Inclusion = "forestgreen", Skipping = "darkorange2", Neutral = "grey50"),
      name = "Splicing outcome"
    ) +
    coord_cartesian(ylim = c(-1.5, 0.3)) +
    labs(title = paste0(gene_id_clean, " — ", gene_symbol, " (no gene-body DMR)"),
         x     = paste0("Genomic position (", gene_length_kb, " kb)"),
         y     = NULL) +
    theme_classic(base_size = 10) +
    theme(axis.text.y  = element_blank(), axis.ticks.y = element_blank(),
          legend.position = "right", legend.text = element_text(size = 11),
          plot.title = element_text(hjust = 0.5, face = "bold"))

  if (!is.null(save_name)) save_fig(p, save_name)
  p
}


# =============================================================================
# PLOT FUNCTION 3 — Methylation only (gene has no significant splicing)
# =============================================================================

plot_methylation_only_track <- function(gene_id_clean, save_name = NULL) {

  if (!gene_id_clean %in% names(exons_by_gene)) {
    message("Gene not found in txdb: ", gene_id_clean); return(invisible(NULL))
  }

  gene_exons  <- exons_by_gene[[gene_id_clean]]
  gene_symbol <- dmr_genebodies %>%
    filter(gene_id == gene_id_clean) %>%
    pull(GeneSymbol) %>% na.omit() %>% unique()
  gene_symbol <- if (length(gene_symbol) == 0) gene_id_clean else gene_symbol[1]

  exon_df <- data.frame(start = start(gene_exons), end = end(gene_exons)) %>%
    distinct() %>% arrange(start)
  if (nrow(exon_df) == 0) {
    message("No exon coordinates for: ", gene_id_clean); return(invisible(NULL))
  }

  strand_dir <- unique(as.character(strand(gene_exons)))
  strand_dir <- strand_dir[strand_dir %in% c("+", "-")]
  strand_dir <- if (length(strand_dir) == 0) "+" else strand_dir[1]

  gene_start     <- min(exon_df$start)
  gene_end       <- max(exon_df$end)
  gene_length_kb <- round((gene_end - gene_start) / 1000, 1)
  arrow_start    <- if (strand_dir == "+") gene_start else gene_end
  arrow_end      <- if (strand_dir == "+") gene_end   else gene_start

  cpg_df <- dmr_genebodies %>%
    filter(gene_id == gene_id_clean) %>%
    select(start, end, ctrl_exp_diff) %>%
    distinct() %>%
    filter(!is.na(ctrl_exp_diff)) %>%
    mutate(
      position   = start,
      meth_mag   = abs(ctrl_exp_diff),
      meth_dir   = case_when(ctrl_exp_diff > 0 ~ "Hyper",
                             ctrl_exp_diff < 0 ~ "Hypo",
                             TRUE ~ NA_character_),
      dmr_length = end - start
    )

  if (nrow(cpg_df) == 0) {
    message("No gene-body DMRs for: ", gene_id_clean); return(invisible(NULL))
  }

  exon_ymin <- -0.6; exon_ymax <- -0.3; cpg_height <- 0.4

  p <- ggplot() +
    geom_rect(data = exon_df,
              aes(xmin = start, xmax = end, ymin = exon_ymin, ymax = exon_ymax),
              fill = "black", alpha = 0.85) +
    geom_segment(aes(x = arrow_start, xend = arrow_end,
                     y = exon_ymax, yend = exon_ymax),
                 arrow = arrow(length = unit(0.15, "cm"), type = "closed"),
                 linewidth = 0.3) +
    geom_segment(data = cpg_df,
                 aes(x = position, xend = position,
                     y = exon_ymax, yend = cpg_height,
                     colour = meth_dir, linewidth = dmr_length),
                 alpha = 0.5) +
    geom_point(data = cpg_df,
               aes(x = position, y = cpg_height,
                   size = meth_mag, colour = meth_dir)) +
    scale_colour_manual(values = c(Hyper = "red", Hypo = "steelblue"),
                        name = "Methylation") +
    scale_linewidth_continuous(name = "DMR length", range = c(0.5, 1.5)) +
    scale_size_continuous(name = "|Δ methylation|", range = c(0.5, 1.5)) +
    coord_cartesian(ylim = c(-1, 1)) +
    labs(title = paste0(gene_id_clean, " — ", gene_symbol, " (no significant splicing)"),
         x     = paste0("Genomic position (", gene_length_kb, " kb)"),
         y     = NULL) +
    theme_classic(base_size = 11.5) +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          plot.title  = element_text(hjust = 0.5, face = "bold"))

  if (!is.null(save_name)) save_fig(p, save_name)
  p
}


# =============================================================================
# CONVENIENCE WRAPPERS — call by gene symbol instead of Ensembl ID
# =============================================================================

.resolve_ensembl_id <- function(symbol, fn_name) {
  hits <- gene_symbol_to_id %>% filter(GeneSymbol == symbol)
  if (nrow(hits) == 0) {
    message("No Ensembl ID found for symbol: ", symbol); return(NULL)
  }
  if (nrow(hits) > 1)
    message("Multiple Ensembl IDs for '", symbol, "': ",
            paste(hits$Ensembl_ID, collapse = ", "), " — using the first.")
  hits$Ensembl_ID[1]
}

plot_gene_track_by_symbol <- function(symbol, save_name = NULL) {
  id <- .resolve_ensembl_id(symbol)
  if (is.null(id)) return(invisible(NULL))
  plot_gene_track(id, save_name)
}

plot_splicing_only_by_symbol <- function(symbol, save_name = NULL) {
  id <- .resolve_ensembl_id(symbol)
  if (is.null(id)) return(invisible(NULL))
  plot_splicing_only_track(id, save_name)
}

plot_methylation_only_by_symbol <- function(symbol, save_name = NULL) {
  id <- .resolve_ensembl_id(symbol)
  if (is.null(id)) return(invisible(NULL))
  plot_methylation_only_track(id, save_name)
}


# =============================================================================
# EXAMPLE USAGE
# (Uncomment and edit after loading your upstream analysis objects)
# =============================================================================

# --- Plot a gene with both splicing events AND a gene-body DMR ---
# plot_gene_track_by_symbol("GeneSymbol", "GeneSymbol_track.png")
# plot_gene_track("ENSMUSG00000012345", "ENSMUSG00000012345_track.png")

# --- Plot a gene with significant splicing but NO gene-body DMR ---
# Candidates: setdiff(all_splicing_genes, dmr_genebody_genes)
# plot_splicing_only_by_symbol("GeneSymbol", "GeneSymbol_splicing_track.png")

# --- Plot a gene with a gene-body DMR but NO significant splicing ---
# Candidates: unique(Only_DMR$gene_id)
# plot_methylation_only_by_symbol("GeneSymbol", "GeneSymbol_methylation_track.png")
