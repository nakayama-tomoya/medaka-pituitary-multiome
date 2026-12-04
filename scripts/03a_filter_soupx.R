## 03: final QC filter -> SoupX (ambient RNA) -> MACS3 peaks per cluster -> SCT + LSI -> WNN (scripts 03a-03e)
source("scripts/00_config.R")
suppressPackageStartupMessages(library(SoupX))
so <- readRDS(file.path(OUT, "02b_so_rnaqc.rds"))
md <- so@meta.data
keep <- with(md, dbl_rna == "singlet" & nCount_ATAC >= 200 & TSS.enrichment >= 2 & atac_mito_frac <= 0.3 & nucleosome_signal < 2)
qc_log <- data.frame(step = c("Cell Ranger ARC cells", "RNA QC pass", "RNA doublets removed", "ATAC QC pass (final)"),
                     cells = c(8093, nrow(md), sum(md$dbl_rna == "singlet"), sum(keep)))
print(qc_log); write.csv(qc_log, file.path(OUT, "03_cell_filtering_summary.csv"), row.names = FALSE)
so <- subset(so, cells = rownames(md)[keep])

## ---- SoupX: ambient RNA ----
raw <- Read10X_h5(file.path(DATA, "raw_feature_bc_matrix.h5"))$`Gene Expression`; gc()
filt <- Read10X_h5(H5)$`Gene Expression`; gc()
sc <- SoupChannel(raw, filt)
cl <- setNames(as.character(so$rna_prelim), colnames(so))
cl_all <- setNames(rep("unassigned", ncol(filt)), colnames(filt)); cl_all[names(cl)] <- cl
sc <- setClusters(sc, cl_all)
sc <- autoEstCont(sc, doPlot = FALSE, forceAccept = TRUE)
rho <- unique(sc$metaData$rho); cat("SoupX estimated contamination rho:", rho, "\n")
soup_top <- head(sc$soupProfile[order(-sc$soupProfile$est), ], 20); print(soup_top)
write.csv(soup_top, file.path(OUT, "03_soupx_top_ambient_genes.csv"))
adj <- adjustCounts(sc, roundToInt = TRUE)
ann <- readRDS(file.path(OUT, "annotation_signac.rds"))
rrna <- unique(ann$gene_name[ann$gene_biotype %in% c("rRNA")])     # rRNAs such as 18S are the main ambient component and are excluded from the analysis
cat("rRNA genes excluded:", length(intersect(rrna, rownames(so[["RNA"]]))), "\n")
g_use <- setdiff(rownames(so[["RNA"]]), rrna)
so[["RNAsoup"]] <- CreateAssayObject(counts = adj[g_use, colnames(so)])
writeLines(as.character(rho), file.path(OUT, "03_soupx_rho.txt"))
rm(raw, filt, sc, adj); invisible(gc())

## The Cell Ranger peak assay is dropped to save memory (its QC metrics are kept in meta.data)
so[["ATAC"]] <- NULL
so <- DietSeurat(so, assays = c("RNA", "RNAsoup"), layers = "counts")
invisible(gc())
saveRDS(so, file.path(OUT, "03a_so_filtered_soupx.rds"))
