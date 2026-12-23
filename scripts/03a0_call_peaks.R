## 03a0: MACS3 peak calling (Signac CallPeaks) on pseudo-bulk profiles of the preliminary RNA clusters
## (rna_prelim; 02b), using the 6,357 nuclei that pass all QC filters (03a). Peaks on chr1-chr24 only.
## The 75,140 peaks used in the article were first called with an earlier version of this pipeline; re-running
## this step with the final nuclei gave the same peak set (base-pair Jaccard index 1).
## If data/peaks.bed (Zenodo record) is present, the new peaks are compared with it.
source("scripts/00_config.R")
so <- readRDS(file.path(OUT, "02b_so_rnaqc.rds"))
cells <- colnames(readRDS(file.path(OUT, "03a_so_filtered_soupx.rds"))); invisible(gc())
so <- subset(so, cells = cells)
DefaultAssay(so) <- "ATAC"
td <- file.path(OUT, "macs3"); dir.create(td, showWarnings = FALSE)
pk <- CallPeaks(so, assay = "ATAC", group.by = "rna_prelim", macs2.path = MACS,
                effective.genome.size = EFF_GENOME, outdir = td, cleanup = FALSE, verbose = TRUE)
pk <- keepSeqlevels(pk, intersect(seqlevels(pk), STD_CHR), pruning.mode = "coarse")
cat("MACS3 peaks:", length(pk), "\n")
saveRDS(pk, file.path(OUT, "03_macs3_peaks_granges.rds"))

ref_bed <- file.path(DATA, "peaks.bed")
if (file.exists(ref_bed)) {
  old <- rtracklayer::import(ref_bed, format = "BED")
  seqlevelsStyle(old) <- seqlevelsStyle(pk)
  ov_old <- mean(overlapsAny(old, pk)); ov_new <- mean(overlapsAny(pk, old))
  res <- data.frame(published_peaks = length(old), new_peaks = length(pk),
                    frac_published_overlapping_new = round(ov_old, 4), frac_new_overlapping_published = round(ov_new, 4),
                    bp_jaccard = round(sum(width(GenomicRanges::intersect(old, pk))) / sum(width(GenomicRanges::union(old, pk))), 4))
  print(res)
  write.csv(res, file.path(OUT, "03a0_peak_comparison.csv"), row.names = FALSE)
}
