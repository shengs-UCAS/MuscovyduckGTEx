#!/usr/bin/env Rscript
# Cross-population fine-mapping with MESuSiE for one gene.
#
# Inputs:
#   summary_pop1.tsv / summary_pop2.tsv with columns:
#     variant_id, chrom, position, ref, alt, maf, beta, se, z
#   ld_pop1.rds / ld_pop2.rds : LD correlation matrices with variant_id dimnames
# Output:
#   mesusie.credible_sets.tsv
#
# Example:
#   Rscript 05_eqtl/07_mesusie.R \
#     summary_jiaji.tsv summary_pooled.tsv ld_jiaji.rds ld_pooled.rds \
#     results/eqtl/mesusie_one_gene

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1 && args[[1]] %in% c("-h", "--help")) {
  cat("Usage: Rscript 07_mesusie.R sum1.tsv sum2.tsv ld1.rds ld2.rds outdir\n")
  quit(status = 0)
}
if (length(args) < 5) stop("Need sum1 sum2 ld1 ld2 outdir")
if (!requireNamespace("MESuSiE", quietly = TRUE)) stop("MESuSiE is required")

read_sum <- function(path, n) {
  x <- read.table(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  x <- x[x$maf > 0.001 & x$maf < 0.999, ]
  data.frame(
    SNP = x$variant_id,
    CHR = x$chrom,
    POS = x$position,
    REF = x$ref,
    ALT = x$alt,
    MAF = x$maf,
    BETA = x$beta,
    SE = x$se,
    Z = x$z,
    N = n,
    stringsAsFactors = FALSE
  )
}

sum1 <- read_sum(args[[1]], n = 60)
sum2 <- read_sum(args[[2]], n = 180)
ld1 <- readRDS(args[[3]])
ld2 <- readRDS(args[[4]])
outdir <- args[[5]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

common <- Reduce(intersect, list(sum1$SNP, sum2$SNP, rownames(ld1), rownames(ld2)))
sum1 <- sum1[match(common, sum1$SNP), ]
sum2 <- sum2[match(common, sum2$SNP), ]
ld1 <- ld1[common, common]
ld2 <- ld2[common, common]

summ <- MESuSiE::organize_gwas(sum1, sum2, c("G1", "G2"))
ld <- MESuSiE::organize_ld(ld1, ld2, summ)
fit <- MESuSiE::meSuSie_core(ld, summ, L = 10)

rows <- list()
if (!is.null(fit$cs$cs) && length(fit$cs$cs) > 0) {
  for (k in seq_along(fit$cs$cs)) {
    rows[[k]] <- data.frame(
      cs_index = k,
      variant_id = common[fit$cs$cs[[k]]],
      category = fit$cs$cs_category[[k]],
      stringsAsFactors = FALSE
    )
  }
}
out <- if (length(rows)) do.call(rbind, rows) else data.frame()
write.table(out, file.path(outdir, "mesusie.credible_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(fit, file.path(outdir, "mesusie.fit.rds"))
cat("Wrote", file.path(outdir, "mesusie.credible_sets.tsv"), "\n")
