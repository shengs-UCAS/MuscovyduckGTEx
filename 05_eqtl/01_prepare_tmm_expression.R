#!/usr/bin/env Rscript
# Filter genes, TMM-normalize counts, and inverse-normal transform expression.
# Manuscript gene filter: TPM >= 0.1. Production GTEx-style prep also used
# count and sample-fraction thresholds; keep those as optional arguments.
#
# Inputs:
#   counts.tsv   gene_id plus sample columns of raw counts
#   tpm.tsv      gene_id plus sample columns of TPM
#   genes.bed    chr, start, end, gene_id  (TSS BED, 0-based start)
# Output:
#   tissue.expression.bed
#
# Example:
#   Rscript 05_eqtl/01_prepare_tmm_expression.R \
#     data/rnaseq/adipose.counts.tsv \
#     data/rnaseq/adipose.tpm.tsv \
#     data/reference/genes.tss.bed \
#     results/eqtl/adipose.expression.bed

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1 && args[[1]] %in% c("-h", "--help")) {
  cat("Usage: Rscript 01_prepare_tmm_expression.R counts.tsv tpm.tsv genes.bed out.bed\n")
  quit(status = 0)
}
if (length(args) < 4) {
  stop("Need counts.tsv tpm.tsv genes.bed out.bed")
}

if (!requireNamespace("edgeR", quietly = TRUE)) {
  stop("edgeR is required for TMM normalization.")
}

counts <- read.table(args[[1]], header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
tpm <- read.table(args[[2]], header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
genes <- read.table(args[[3]], header = FALSE, sep = "\t", stringsAsFactors = FALSE)
colnames(genes)[1:4] <- c("chr", "start", "end", "gene_id")

samples <- intersect(colnames(counts), colnames(tpm))
counts <- as.matrix(counts[, samples, drop = FALSE])
tpm <- as.matrix(tpm[rownames(counts), samples, drop = FALSE])

keep <- rowSums(tpm >= 0.1) >= 1
counts <- counts[keep, , drop = FALSE]
tpm <- tpm[keep, , drop = FALSE]

dge <- edgeR::DGEList(counts = counts)
dge <- edgeR::calcNormFactors(dge, method = "TMM")
cpm <- edgeR::cpm(dge, log = FALSE)

inverse_normal <- function(x) {
  stats::qnorm((rank(x, ties.method = "average") - 0.5) / length(x))
}
norm <- t(apply(cpm, 1, inverse_normal))
colnames(norm) <- samples

bed <- merge(genes[, 1:4], data.frame(gene_id = rownames(norm), norm, check.names = FALSE), by = "gene_id")
bed <- bed[order(bed$chr, bed$start), c("chr", "start", "end", "gene_id", samples)]
write.table(bed, args[[4]], sep = "\t", quote = FALSE, row.names = FALSE)
cat("Wrote", args[[4]], "with", nrow(bed), "genes\n")
