#!/usr/bin/env Rscript
# Tissue sharing of cis-eQTL effects with mashr.
# SNP-gene pairs with LFSR < 0.05 are considered active.
#
# Input:
#   beta.tsv and se.tsv: rows = SNP-gene pairs, columns = adipose, liver, muscle
# Output:
#   mashr.tissue_sharing.tsv
#
# Example:
#   Rscript 05_eqtl/05_mashr_tissue_sharing.R \
#     results/eqtl/mashr_beta.tsv results/eqtl/mashr_se.tsv results/eqtl

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1 && args[[1]] %in% c("-h", "--help")) {
  cat("Usage: Rscript 05_mashr_tissue_sharing.R beta.tsv se.tsv outdir\n")
  quit(status = 0)
}
if (length(args) < 3) stop("Need beta.tsv se.tsv outdir")
if (!requireNamespace("mashr", quietly = TRUE)) stop("mashr is required")

beta <- as.matrix(read.table(args[[1]], header = TRUE, sep = "\t", row.names = 1, check.names = FALSE))
se <- as.matrix(read.table(args[[2]], header = TRUE, sep = "\t", row.names = 1, check.names = FALSE))
outdir <- args[[3]]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

keep <- complete.cases(beta) & complete.cases(se) & apply(se, 1, function(x) all(x > 0))
data <- mashr::mash_set_data(beta[keep, , drop = FALSE], se[keep, , drop = FALSE])
U_c <- mashr::cov_canonical(data)
m_1by1 <- mashr::mash_1by1(data)
strong <- mashr::get_significant_results(m_1by1, thresh = 0.05)
if (length(strong) >= 10) {
  U_ed <- mashr::cov_ed(data, U_c, subset = strong)
  fit <- mashr::mash(data, U_ed)
} else {
  fit <- mashr::mash(data, U_c)
}

lfsr <- mashr::get_lfsr(fit)
pm <- mashr::get_pm(fit)
active <- lfsr < 0.05
out <- data.frame(
  pair_id = rownames(beta)[keep],
  lfsr,
  posterior_mean = pm,
  n_active_tissues = rowSums(active),
  check.names = FALSE
)
write.table(out, file.path(outdir, "mashr.tissue_sharing.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(fit, file.path(outdir, "mashr.fit.rds"))
cat("Wrote", file.path(outdir, "mashr.tissue_sharing.tsv"), "\n")
