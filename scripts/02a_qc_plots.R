## 02a: distributions of QC metrics (for choosing thresholds)
source("scripts/00_config.R")
md <- read.csv(file.path(OUT, "01_qc_metrics_per_cell.csv"), row.names = 1)
f <- function(v, lab, log = TRUE, vline = NULL) {
  p <- ggplot(md, aes(x = .data[[v]])) + geom_histogram(bins = 100, fill = "grey40") + labs(x = lab, y = "cells")
  if (log) p <- p + scale_x_log10()
  if (!is.null(vline)) p <- p + geom_vline(xintercept = vline, colour = "red", linetype = 2)
  p
}
mad_hi <- function(x) 10^(median(log10(x)) + 3 * mad(log10(x)))
mad_lo <- function(x) 10^(median(log10(x)) - 3 * mad(log10(x)))
cat("RNA nCount 3MAD:", mad_lo(md$nCount_RNA), mad_hi(md$nCount_RNA), "\n")
cat("RNA nFeature 3MAD:", mad_lo(md$nFeature_RNA), mad_hi(md$nFeature_RNA), "\n")
cat("ATAC nCount 3MAD:", mad_lo(md$nCount_ATAC), mad_hi(md$nCount_ATAC), "\n")
p <- f("nCount_RNA", "RNA UMIs") + f("nFeature_RNA", "RNA genes") + f("log10GenesPerUMI", "log10 genes/UMI", FALSE) +
  f("nCount_ATAC", "Tn5 insertions in Cell Ranger ARC peaks") + f("TSS.enrichment", "TSS enrichment") + f("nucleosome_signal", "Nucleosome signal", FALSE) +
  f("FRiP", "FRiP", FALSE) + f("atac_mito_frac", "ATAC mito fraction", FALSE) +
  (ggplot(md, aes(nCount_RNA, nCount_ATAC, colour = TSS.enrichment)) + geom_point(size = .3) + scale_x_log10() + scale_y_log10() + scale_colour_viridis_c(limits = c(0, 8), oob = scales::squish)) +
  plot_layout(ncol = 3)
ggsave(file.path(OUT, "02a_qc_distributions.png"), p, width = 11, height = 9, dpi = 110)
