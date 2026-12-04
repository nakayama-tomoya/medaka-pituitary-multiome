## 05d: differentially accessible regions (DARs) per cell type
## LR test with nCount_peaks as a covariate. To limit computing time, at most 300 nuclei per group in each comparison (max.cells.per.ident)
source("scripts/00_config.R")
so <- readRDS(file.path(OUT, "04_so_annotated.rds"))
DefaultAssay(so) <- "peaks"; so[["SCT"]] <- NULL; so[["RNAsoup"]] <- NULL; so[["RNA"]] <- NULL; invisible(gc())
DefaultAssay(so) <- "peaks"; Idents(so) <- "celltype"
set.seed(1234)
dar <- FindAllMarkers(so, only.pos = TRUE, test.use = "LR", latent.vars = "nCount_peaks", min.pct = 0.1, logfc.threshold = 0.25,
                      max.cells.per.ident = 300, random.seed = 1234, verbose = FALSE)
cf <- ClosestFeature(so, regions = unique(dar$gene))
dar <- cbind(dar, cf[match(dar$gene, cf$query_region), c("gene_name", "distance")])
write.csv(dar, file.path(OUT, "05d_celltype_DAR.csv"), row.names = FALSE)
print(table(dar$cluster[dar$p_val_adj < 0.05]))
