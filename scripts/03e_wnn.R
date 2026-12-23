## 03e: combine (raw RNA counts + SoupX-corrected counts + SCT + peaks) -> WNN
source("scripts/00_config.R")
so <- readRDS(file.path(OUT, "03a_so_filtered_soupx.rds"))
r <- readRDS(file.path(OUT, "03c_rna_sct_pca.rds"))
so[["SCT"]] <- r$sct; so[["pca"]] <- r$pca; so[["umap.rna"]] <- r$umap; rm(r)
a <- readRDS(file.path(OUT, "03d_atac_lsi.rds"))
so[["peaks"]] <- a$peaks; so[["lsi"]] <- a$lsi; so[["umap.atac"]] <- a$umap; rm(a); invisible(gc())
so$nCount_peaks <- colSums(LayerData(so, assay = "peaks", layer = "counts"))
so$nFeature_peaks <- colSums(LayerData(so, assay = "peaks", layer = "counts") > 0)
so$FRiP_macs3 <- so$nCount_peaks / so$atac_fragments
DefaultAssay(so) <- "SCT"
so <- FindMultiModalNeighbors(so, reduction.list = list("pca", "lsi"), dims.list = list(1:30, 2:30), verbose = FALSE)
so <- RunUMAP(so, nn.name = "weighted.nn", reduction.name = "umap.wnn", reduction.key = "wnnUMAP_", verbose = FALSE)
for (r in c(0.5, 0.8, 1.0, 1.5)) so <- FindClusters(so, graph.name = "wsnn", algorithm = 3, resolution = r, verbose = FALSE)
print(sapply(grep("wsnn_res", colnames(so@meta.data), value = TRUE), function(x) length(unique(so@meta.data[[x]]))))
saveRDS(so, file.path(OUT, "03_so_wnn.rds"))
cat("WNN done\n")
