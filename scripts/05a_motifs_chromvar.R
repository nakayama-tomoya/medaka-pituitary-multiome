## 05a: JASPAR2024 motifs -> chromVAR -> cell-type-specific motif activity
source("scripts/00_config.R")
suppressPackageStartupMessages({library(TFBSTools); library(chromVAR); library(motifmatchr); library(Rsamtools)})
so <- readRDS(file.path(OUT, "04_so_annotated.rds"))
fa <- FaFile(FASTA)
DefaultAssay(so) <- "peaks"
so <- RegionStats(so, genome = fa)
## JASPAR2024 CORE vertebrates non-redundant (PFMs downloaded from jaspar.elixir.no)
pfm <- readJASPARMatrix(file.path(DATA, "JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt"), matrixClass = "PFM")
cat("JASPAR2024 CORE vertebrate motifs:", length(pfm), "\n")
so <- AddMotifs(so, genome = fa, pfm = pfm)
so <- RunChromVAR(so, genome = fa)
saveRDS(so, file.path(OUT, "05a_so_motif.rds"))

## Motif activity per cell type (chromVAR deviation z-score)
DefaultAssay(so) <- "chromvar"
Idents(so) <- "celltype"
mm <- FindAllMarkers(so, only.pos = TRUE, mean.fxn = rowMeans, fc.name = "avg_diff", logfc.threshold = 0, min.pct = 0, verbose = FALSE)
mm$motif_name <- ConvertMotifID(so, id = mm$gene, assay = "peaks")
write.csv(mm, file.path(OUT, "05a_celltype_motif_activity_markers.csv"), row.names = FALSE)
## Matrix of mean z-scores per cell type
z <- GetAssayData(so, assay = "chromvar", layer = "data")
avz <- sapply(split(colnames(so), so$celltype), function(cc) rowMeans(z[, cc, drop = FALSE]))
rownames(avz) <- paste(rownames(avz), ConvertMotifID(so, id = rownames(avz), assay = "peaks"), sep = "_")
write.csv(avz, file.path(OUT, "05a_celltype_mean_chromvar_z.csv"))

