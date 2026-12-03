#!/usr/bin/env Rscript
# =============================================================================
# normalisation_tpm_cpm.R
# RNA-seq Read Count Normalisation: TPM and CPM
#
# Covers:
#   1. CPM (counts per million) using edgeR
#   2. TPM (transcripts per million) — manual calculation from featureCounts
#
# Input (featureCounts format):
#   COUNT_FILE — tab/comma-delimited file with columns:
#       Geneid, Length, [sample1], [sample2], ...
#   The script assumes featureCounts output where the first two data columns
#   are Geneid and Length, followed by per-sample count columns.
#   Adjust ANNOTATION_COLS and COUNT_START_COL if your format differs.
#
# Output:
#   CPM_normalised.csv
#   TPM_normalised.csv
#
# Usage:
#   Rscript normalisation_tpm_cpm.R
#
# Dependencies: edgeR (Bioconductor)
# Author: Christian Abosede (github.com/Arakunrindare)
# =============================================================================

if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("edgeR", ask = FALSE)

library(edgeR)

# ── CONFIG ───────────────────────────────────────────────────────────────────
COUNT_FILE     <- "counts.txt"       # featureCounts output
COUNT_SEP      <- "\t"               # delimiter ("\t" or ",")
COUNT_START_COL <- 3                 # first sample column (1-indexed)
                                     # featureCounts default: col 1=Geneid, 2=Length
                                     # then 5 annotation cols before counts;
                                     # adjust to 7 if using the full featureCounts header
GENE_ID_COL    <- 1                  # column index of gene identifiers
LENGTH_COL     <- 2                  # column index of gene lengths (bp)

OUTPUT_DIR <- "results/normalised"
# ─────────────────────────────────────────────────────────────────────────────

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)


# =============================================================================
# SECTION 1 — Load count data
# =============================================================================

raw <- read.delim(COUNT_FILE, sep = COUNT_SEP, header = TRUE,
                   stringsAsFactors = FALSE)

gene_ids    <- raw[, GENE_ID_COL]
gene_length <- raw[, LENGTH_COL]
count_mat   <- as.matrix(raw[, COUNT_START_COL:ncol(raw)])
rownames(count_mat) <- gene_ids

cat("Genes:", nrow(count_mat), "\n")
cat("Samples:", ncol(count_mat), "\n")
cat("Sample names:", paste(colnames(count_mat), collapse = ", "), "\n")


# =============================================================================
# SECTION 2 — CPM normalisation (edgeR)
# CPM = (count / library_size) × 10^6
# Library size is the total number of reads mapped to genes in each sample.
# =============================================================================

cpm_matrix <- cpm(count_mat)
cpm_out    <- data.frame(Geneid = gene_ids, cpm_matrix)

write.csv(cpm_out, file.path(OUTPUT_DIR, "CPM_normalised.csv"), row.names = FALSE)
cat("\nCPM column sums (should all equal 1,000,000):\n")
print(colSums(cpm_matrix))


# =============================================================================
# SECTION 3 — TPM normalisation (manual)
# Step 1: Reads per kilobase (RPK) = count / (gene_length / 1000)
# Step 2: Per-million scaling factor = sum(RPK) / 1,000,000
# Step 3: TPM = RPK / per-million scaling factor
# TPM column sums should equal 1,000,000 per sample.
# =============================================================================

length_kb <- gene_length / 1000

tpm_matrix <- apply(count_mat, 2, function(col) {
  rpk            <- col / length_kb
  per_million_sf <- sum(rpk) / 1e6
  rpk / per_million_sf
})

rownames(tpm_matrix) <- gene_ids
tpm_out <- data.frame(Geneid = gene_ids, tpm_matrix)

write.csv(tpm_out, file.path(OUTPUT_DIR, "TPM_normalised.csv"), row.names = FALSE)
cat("\nTPM column sums (should all equal 1,000,000):\n")
print(colSums(tpm_matrix))

message("\nNormalisation complete. Files written to: ", OUTPUT_DIR)
