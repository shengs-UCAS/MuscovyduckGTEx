#!/usr/bin/env Rscript
# Tissue clustering of TPM profiles after log2(TPM + 0.25).
# Hierarchical clustering uses hclust; the same 5,000 genes are used for t-SNE.
#
# Input:
#   data/rnaseq/tpm_matrix.tsv     gene_id plus sample columns
#   data/rnaseq/sample_tissue.tsv  sample, tissue
# Outputs:
#   results/rnaseq/tpm_hclust.pdf
#   results/rnaseq/tpm_tsne.pdf
#
# Example:
#   Rscript 02_rnaseq/03_tpm_cluster.R

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1 && args[[1]] %in% c("-h", "--help")) {
  cat("Usage: Rscript 02_rnaseq/03_tpm_cluster.R [tpm.tsv] [sample_tissue.tsv] [outdir]\n")
  quit(status = 0)
}

tpm_file <- if (length(args) >= 1) args[[1]] else "data/rnaseq/tpm_matrix.tsv"
meta_file <- if (length(args) >= 2) args[[2]] else "data/rnaseq/sample_tissue.tsv"
outdir <- if (length(args) >= 3) args[[3]] else "results/rnaseq"
n_hvg <- 5000L

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

tpm <- read.table(tpm_file, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
meta <- read.table(meta_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
samples <- intersect(colnames(tpm), meta$sample)
tpm <- as.matrix(tpm[, samples, drop = FALSE])
tpm <- tpm[rowSums(tpm) > 0, , drop = FALSE]

# Manuscript: log2(TPM + 0.25), then the 5,000 most variable genes.
logged <- log2(tpm + 0.25)
gene_sd <- apply(logged, 1, sd)
hvg <- names(sort(gene_sd, decreasing = TRUE))[seq_len(min(n_hvg, length(gene_sd)))]
mat <- logged[hvg, , drop = FALSE]

# Samples are columns; cluster samples.
sample_cor <- cor(mat, method = "pearson")
hc <- hclust(as.dist(1 - sample_cor), method = "complete")
grDevices::cairo_pdf(file.path(outdir, "tpm_hclust.pdf"), width = 10, height = 6)
plot(hc, main = "Hierarchical clustering of log2(TPM+0.25) profiles", xlab = "", sub = "")
dev.off()

if (!requireNamespace("Rtsne", quietly = TRUE)) {
  stop("Rtsne is required for the t-SNE panel.")
}
set.seed(1)
tsne <- Rtsne::Rtsne(t(mat), theta = 0, partial_pca = TRUE, check_duplicates = FALSE)
tsne_df <- data.frame(
  sample = colnames(mat),
  tSNE1 = tsne$Y[, 1],
  tSNE2 = tsne$Y[, 2],
  stringsAsFactors = FALSE
)
tsne_df <- merge(tsne_df, meta, by = "sample", all.x = TRUE)

grDevices::cairo_pdf(file.path(outdir, "tpm_tsne.pdf"), width = 6.5, height = 5.5)
plot(
  tsne_df$tSNE1, tsne_df$tSNE2,
  col = as.integer(factor(tsne_df$tissue)),
  pch = 19,
  xlab = "t-SNE 1",
  ylab = "t-SNE 2",
  main = "t-SNE of top 5,000 variable genes"
)
legend("topright", legend = levels(factor(tsne_df$tissue)), col = seq_along(levels(factor(tsne_df$tissue))), pch = 19, bty = "n")
dev.off()

cat("Wrote", file.path(outdir, "tpm_hclust.pdf"), "and", file.path(outdir, "tpm_tsne.pdf"), "\n")
