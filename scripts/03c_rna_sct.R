## 03c: RNA processing (SoupX-corrected counts -> SCTransform v2 -> PCA) in a separate process
source("scripts/00_config.R")
so <- readRDS(file.path(OUT, "03a_so_filtered_soupx.rds"))
DefaultAssay(so) <- "RNAsoup"
so[["RNA"]] <- NULL; invisible(gc())         # raw counts are added back from 03a later
so <- SCTransform(so, assay = "RNAsoup", vst.flavor = "v2", conserve.memory = TRUE, verbose = FALSE)
so <- RunPCA(so, npcs = 50, verbose = FALSE)
so <- RunUMAP(so, reduction = "pca", dims = 1:30, reduction.name = "umap.rna", reduction.key = "rnaUMAP_", verbose = FALSE)
saveRDS(list(sct = so[["SCT"]], pca = so[["pca"]], umap = so[["umap.rna"]]), file.path(OUT, "03c_rna_sct_pca.rds"))
cat("SCT done\n")
