#!/usr/bin/env Rscript
# Colocalize one GWAS locus with one cis-eQTL gene using coloc.abf.
# Suggestive sharing: PP4 > 0.4. SNP-level sharing: SNP.PP.H4 > 0.4.
#
# Inputs:
#   gwas.tsv  columns: snp, beta, se, maf, n
#   eqtl.tsv  columns: snp, beta, se, maf, n
# Output:
#   coloc.summary.tsv and coloc.snp_pph4.tsv
#
# Example:
#   Rscript 06_coloc/coloc_abf.R gwas.tsv eqtl.tsv results/coloc/one_pair

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1 && args[[1]] %in% c("-h", "--help")) {
  cat("Usage: Rscript coloc_abf.R gwas.tsv eqtl.tsv outdir\n")
  quit(status = 0)
}
if (length(args) < 3) stop("Need gwas.tsv eqtl.tsv outdir")
if (!requireNamespace("coloc", quietly = TRUE)) stop("coloc is required")

gwas <- read.table(args[[1]], header = TRUE, sep = "\t", stringsAsFactors = FALSE)
eqtl <- read.table(args[[2]], header = TRUE, sep = "\t", stringsAsFactors = FALSE)
outdir <- args[[3]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

shared <- intersect(gwas$snp, eqtl$snp)
gwas <- gwas[match(shared, gwas$snp), ]
eqtl <- eqtl[match(shared, eqtl$snp), ]
if (length(shared) < 30) stop("Need at least 30 shared SNPs for coloc.abf")

d_eqtl <- list(
  beta = eqtl$beta,
  varbeta = eqtl$se^2,
  snp = eqtl$snp,
  MAF = eqtl$maf,
  N = eqtl$n[1],
  type = "quant"
)
d_gwas <- list(
  beta = gwas$beta,
  varbeta = gwas$se^2,
  snp = gwas$snp,
  MAF = gwas$maf,
  N = gwas$n[1],
  type = "quant"
)

fit <- coloc::coloc.abf(dataset1 = d_eqtl, dataset2 = d_gwas, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
summary_tab <- as.data.frame(t(fit$summary))
summary_tab$suggestive_coloc <- summary_tab$PP.H4.abf > 0.4
write.table(summary_tab, file.path(outdir, "coloc.summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

snp <- fit$results
snp_keep <- snp[snp$SNP.PP.H4 > 0.4, ]
write.table(snp_keep, file.path(outdir, "coloc.snp_pph4.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("PP4 =", summary_tab$PP.H4.abf, "\n")
cat("Wrote", file.path(outdir, "coloc.summary.tsv"), "\n")
