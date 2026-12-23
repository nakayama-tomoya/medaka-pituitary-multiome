## 02b: RNA-based QC -> doublet detection (RNA, ATAC) -> preliminary RNA-only clustering -> check whether ATAC-based filtering removes some cell types preferentially
source("scripts/00_config.R")
suppressPackageStartupMessages({library(scDblFinder); library(SingleCellExperiment)})
so <- readRDS(file.path(OUT, "01_so_raw.rds"))
md <- so@meta.data
rna_ok <- with(md, nCount_RNA >= 500 & nCount_RNA <= 10000 & nFeature_RNA >= 300 & log10GenesPerUMI > 0.8)
cat("RNA QC pass:", sum(rna_ok), "/", nrow(md), "\n")
so <- subset(so, cells = rownames(md)[rna_ok])

## Preliminary clustering (RNA)
DefaultAssay(so) <- "RNA"
so <- NormalizeData(so) |> FindVariableFeatures(nfeatures = 2000) |> ScaleData() |> RunPCA(npcs = 30, verbose = FALSE)
so <- FindNeighbors(so, dims = 1:30) |> FindClusters(resolution = 1, verbose = FALSE) |> RunUMAP(dims = 1:30, verbose = FALSE)
so$rna_prelim <- so$seurat_clusters

## Doublets (RNA)
sce <- SingleCellExperiment(list(counts = LayerData(so, assay = "RNA", layer = "counts")))
sce <- scDblFinder(sce, clusters = so$rna_prelim, dbr = NULL)  # dbr: estimated automatically from the number of cells recovered by 10x
so$dbl_rna <- sce$scDblFinder.class; so$dbl_rna_score <- sce$scDblFinder.score
## Doublets (ATAC, aggregateFeatures)
sce2 <- SingleCellExperiment(list(counts = LayerData(so, assay = "ATAC", layer = "counts")))
sce2 <- scDblFinder(sce2, aggregateFeatures = TRUE, nfeatures = 25, processing = "normFeatures", dbr = NULL)
so$dbl_atac <- sce2$scDblFinder.class; so$dbl_atac_score <- sce2$scDblFinder.score
print(table(RNA = so$dbl_rna, ATAC = so$dbl_atac))

## Rough identification of the clusters with marker genes
hormones <- c("pomc","LOC101172582","LOC101171460","LOC100049402","LOC101171658","LOC105354380","fshb","lhb","cga","LOC101165601","gata2")
av <- AverageExpression(so, features = intersect(hormones, rownames(so)), group.by = "rna_prelim")$RNA
top <- apply(av, 2, function(x) paste(names(sort(x, decreasing = TRUE))[1:2], collapse = "/"))

so$atac_fail <- with(so@meta.data, nCount_ATAC < 500 | TSS.enrichment < 2 | atac_mito_frac > 0.2)
tab <- so@meta.data |> group_by(rna_prelim) |>
  summarise(n = n(), atac_fail = mean(atac_fail), dbl_rna = mean(dbl_rna == "doublet"),
            dbl_atac = mean(dbl_atac == "doublet"), med_atac = median(nCount_ATAC), med_rna = median(nCount_RNA)) |>
  mutate(top_hormone = top[as.character(rna_prelim)])
print(as.data.frame(tab), digits = 3)
write.csv(tab, file.path(OUT, "02b_prelim_clusters_atac_fail_doublets.csv"), row.names = FALSE)
p <- DimPlot(so, label = TRUE) + NoLegend() + FeaturePlot(so, "nCount_ATAC", max.cutoff = "q95") +
  DimPlot(so, group.by = "atac_fail") + DimPlot(so, group.by = "dbl_rna")
ggsave(file.path(OUT, "02b_prelim_umap_qc.png"), p, width = 11, height = 9, dpi = 100)
saveRDS(so, file.path(OUT, "02b_so_rnaqc.rds"))
