## 04c: cell-type annotation (WNN clusters, resolution 1) and basic plots
source("scripts/00_config.R")
so <- readRDS(file.path(OUT, "03_so_wnn.rds"))
lab <- c(`0`="Lactotrope_1", `9`="Lactotrope_2", `13`="Lactotrope_3", `22`="Lactotrope_IFN",
         `3`="Somatotrope_1", `14`="gh+ tshba+", `11`="Somatolactotrope_1", `23`="Somatolactotrope_2", `10`="Thyrotrope",
         `4`="Gonadotrope_LH", `8`="Gonadotrope_FSH", `5`="Gonadotrope_lhb-low",
         `12`="Corticotrope", `7`="Melanotrope", `6`="phod1+ cell",
         `1`="lhx3+ NH_gli3", `2`="lhx3+ NH_cftr-1", `15`="lhx3+ NH_cftr-2", `17`="pomc+ lhx3+", `21`="IFN-responsive NH",
         `16`="Pituicyte-like", `18`="Macrophage", `19`="Neuron-like", `20`="Mesenchymal/vascular")
lineage <- c(Lactotrope="Pit1 lineage", Somatotrope="Pit1 lineage", Somatolactotrope="Pit1 lineage", Thyrotrope="Pit1 lineage",
             Gonadotrope="SF1 lineage", Corticotrope="Tpit lineage", Melanotrope="Tpit lineage", `phod1+ cell`="phod1+ cell")
ord <- c("Lactotrope_1","Lactotrope_2","Lactotrope_3","Lactotrope_IFN","Somatotrope_1","gh+ tshba+","Somatolactotrope_1","Somatolactotrope_2",
         "Thyrotrope","Gonadotrope_LH","Gonadotrope_FSH","Gonadotrope_lhb-low","phod1+ cell","Corticotrope","Melanotrope","pomc+ lhx3+",
         "lhx3+ NH_gli3","lhx3+ NH_cftr-1","lhx3+ NH_cftr-2","IFN-responsive NH","Pituicyte-like","Macrophage","Neuron-like","Mesenchymal/vascular")
so$celltype <- factor(unname(lab[as.character(so$wsnn_res.1)]), levels = ord)
base <- sub("_.*$", "", as.character(so$celltype))
so$lineage <- ifelse(base %in% names(lineage), unname(lineage[base]), ifelse(so$celltype == "phod1+ cell", "phod1+ cell", "Non-hormonal / other"))
so$lineage[so$celltype == "phod1+ cell"] <- "phod1+ cell"
Idents(so) <- "celltype"
tab <- as.data.frame(table(celltype = so$celltype)); tab$percent <- round(100 * tab$Freq / sum(tab$Freq), 2)
write.csv(tab, file.path(OUT, "04c_celltype_counts.csv"), row.names = FALSE); print(tab)

## Agreement with RNA-only and ATAC-only clustering (adjusted Rand index)
so <- FindNeighbors(so, reduction = "pca", dims = 1:30, graph.name = c("rna_nn", "rna_snn"), verbose = FALSE)
so <- FindClusters(so, graph.name = "rna_snn", resolution = 1, algorithm = 3, cluster.name = "rna_clusters", verbose = FALSE)
so <- FindNeighbors(so, reduction = "lsi", dims = 2:30, graph.name = c("atac_nn", "atac_snn"), verbose = FALSE)
so <- FindClusters(so, graph.name = "atac_snn", resolution = 1, algorithm = 3, cluster.name = "atac_clusters", verbose = FALSE)
ari <- c(RNA_vs_celltype = mclust::adjustedRandIndex(so$rna_clusters, so$celltype),
         ATAC_vs_celltype = mclust::adjustedRandIndex(so$atac_clusters, so$celltype),
         RNA_vs_ATAC = mclust::adjustedRandIndex(so$rna_clusters, so$atac_clusters),
         ATAC_vs_lineage = mclust::adjustedRandIndex(so$atac_clusters, so$lineage))
print(round(ari, 3)); write.csv(data.frame(comparison = names(ari), ARI = ari), file.path(OUT, "04c_ARI_modalities.csv"), row.names = FALSE)

## Plots
Idents(so) <- "celltype"
cols <- setNames(c(colorRampPalette(c("#F4A6A6","#B22222"))(4), colorRampPalette(c("#F6C77E","#C77700"))(2), "#9ACD32","#4F7F1F", "#20B2AA",
                   "#6495ED","#1E3F99","#8FA8D8", "#C71585", "#9370DB","#4B0082","#B39DDB",
                   "#A9A9A9","#8C8C8C","#707070","#BDB76B","#D2B48C","#8B4513","#2F4F4F","#556B2F"), ord)
p1 <- DimPlot(so, reduction = "umap.wnn", group.by = "celltype", cols = cols, label = TRUE, repel = TRUE, label.size = 2.6) + NoLegend() + ggtitle("WNN")
p2 <- DimPlot(so, reduction = "umap.rna", group.by = "celltype", cols = cols) + NoLegend() + ggtitle("RNA only")
p3 <- DimPlot(so, reduction = "umap.atac", group.by = "celltype", cols = cols) + NoLegend() + ggtitle("ATAC only")
ggsave(file.path(OUT, "Fig_umap_wnn_rna_atac.png"), p1 | (p2 / p3) + plot_layout(widths = c(2, 1)), width = 13, height = 7.5, dpi = 150)
ggsave(file.path(OUT, "Fig_umap_wnn_rna_atac.pdf"), p1 | (p2 / p3) + plot_layout(widths = c(2, 1)), width = 13, height = 7.5)
dp_genes <- c(prl="LOC101172582", gh="LOC101171460", sl="LOC100049402", tshba="LOC101171658", cga="cga", lhb="lhb", fshb="fshb",
              pomc="pomc", pcsk2="pcsk2", pax7="pax7", phod1="LOC101165601", gata2="gata2", `opn5-like`="LOC101163490",
              pou1f1="pou1f1", nr5a1="nr5a1", esr2="esr2", lhx3="lhx3", gli3="gli3", cftr="cftr", ptprc="ptprc", tshr="LOC101170361", twist1="twist1.1")
dp_genes <- dp_genes[dp_genes %in% rownames(so[["SCT"]])]
dp <- DotPlot(so, assay = "SCT", features = rev(dp_genes), cols = c("grey90", "#3B0F70"), dot.scale = 4) + coord_flip() +
  scale_x_discrete(labels = rev(names(dp_genes))) + theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 7), axis.text.y = element_text(size = 7, face = "italic")) + labs(x = NULL, y = NULL)
ggsave(file.path(OUT, "Fig_dotplot_markers.png"), dp, width = 9, height = 6, dpi = 150)
ggsave(file.path(OUT, "Fig_dotplot_markers.pdf"), dp, width = 9, height = 6)
qv <- VlnPlot(so, c("nCount_RNA", "nFeature_RNA", "nCount_peaks", "TSS.enrichment", "FRiP_macs3", "nucleosome_signal"), pt.size = 0, ncol = 2, cols = cols) &
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 6), axis.title.x = element_blank())
ggsave(file.path(OUT, "Fig_qc_by_celltype.png"), qv, width = 11, height = 10, dpi = 120)
saveRDS(so, file.path(OUT, "04_so_annotated.rds"))
write.csv(so@meta.data, file.path(OUT, "04_cell_metadata.csv"))
