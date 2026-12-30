#!/usr/bin/env Rscript
# Draw a symmetric heatmap of six mean pairwise FST values.
#
# Input:
#   results/fst/pairwise_mean_fst.tsv
# Output:
#   results/fst/pairwise_fst_heatmap.pdf
#
# Example:
#   Rscript 01_wgs_snp/07_fst_heatmap.R

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1 && args[[1]] %in% c("-h", "--help")) {
  cat("Usage: Rscript 01_wgs_snp/07_fst_heatmap.R [summary.tsv] [out.pdf]\n")
  quit(status = 0)
}

summary_file <- if (length(args) >= 1) args[[1]] else "results/fst/pairwise_mean_fst.tsv"
output_file <- if (length(args) >= 2) args[[2]] else "results/fst/pairwise_fst_heatmap.pdf"

summary_table <- read.table(summary_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
pops <- unique(c(summary_table$population_1, summary_table$population_2))
grid <- expand.grid(population_1 = pops, population_2 = pops, stringsAsFactors = FALSE)
grid$mean_fst <- NA_real_

for (i in seq_len(nrow(summary_table))) {
  a <- summary_table$population_1[i]
  b <- summary_table$population_2[i]
  v <- summary_table$mean_fst[i]
  grid$mean_fst[grid$population_1 == a & grid$population_2 == b] <- v
  grid$mean_fst[grid$population_1 == b & grid$population_2 == a] <- v
}

grDevices::cairo_pdf(output_file, width = 6.2, height = 5.6)
op <- par(mar = c(6, 6, 3, 5))
z <- matrix(grid$mean_fst, nrow = length(pops), byrow = TRUE)
image(
  x = seq_along(pops),
  y = seq_along(pops),
  z = t(z[nrow(z):1, , drop = FALSE]),
  col = hcl.colors(20, "YlGnBu", rev = TRUE),
  axes = FALSE,
  xlab = "",
  ylab = "",
  main = "Mean per-site FST"
)
axis(1, at = seq_along(pops), labels = pops, las = 2)
axis(2, at = seq_along(pops), labels = rev(pops), las = 2)
for (i in seq_along(pops)) {
  for (j in seq_along(pops)) {
    val <- z[i, j]
    if (!is.na(val)) {
      text(j, length(pops) - i + 1, sprintf("%.3f", val), cex = 0.9)
    }
  }
}
par(op)
dev.off()
cat("Wrote", output_file, "\n")
