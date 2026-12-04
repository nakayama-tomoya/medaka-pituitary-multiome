## 04a: diagnostics of the WNN clusters (mean expression of markers, QC, UMAP)
source("scripts/00_config.R")
so <- readRDS(file.path(OUT, "03_so_wnn.rds"))
res <- commandArgs(TRUE)[1]; if (is.na(res)) res <- "1"
Idents(so) <- paste0("wsnn_res.", res)
mk <- c(POMC="pomc", PCSK1="pcsk1", PCSK2="pcsk2", PAX7="pax7", TBXT="tbxt", PRL="LOC101172582", GH="LOC101171460", SL="LOC100049402",
        TSHB="LOC101171658", TSHB2="LOC105354380", CGA="cga", LHB="lhb", FSHB="fshb", POU1F1="pou1f1", NR5A1="nr5a1", GATA2="gata2",
        GATA2X="LOC101161391", PHOD1="LOC101165601", LHX3="lhx3", SOX2="sox2", PROP1="LOC101168730", SOX9="sox9", RAX="rax",
        PTPRC="ptprc", MPEG1="LOC101169041", KDR="kdr", CDH5="LOC101174288", PDGFRA="pdgfra", COL1A1="LOC105355325", HBB="LOC101158529",
        MKI67="LOC101173508", ISL1="isl1", GNRHR1="gnrh-r1", ESR1="esr1")
mk <- mk[mk %in% rownames(so[["SCT"]])]
DefaultAssay(so) <- "SCT"
av <- AverageExpression(so, features = mk, assays = "SCT", layer = "data")$SCT
rownames(av) <- names(mk)[match(rownames(av), mk)]
colnames(av) <- sub("^g", "", colnames(av))
q <- so@meta.data |> mutate(cl = Idents(so)) |> group_by(cl) |>
  summarise(n = n(), rna = median(nCount_RNA), atac = median(nCount_peaks), w_rna = round(median(SCT.weight), 2), dblATAC = round(mean(dbl_atac == "doublet"), 2))
options(width = 250)
print(as.data.frame(q))
print(round(t(as.matrix(av)), 1))
p <- DimPlot(so, reduction = "umap.wnn", label = TRUE, repel = TRUE) + NoLegend() + ggtitle(paste("WNN res", res)) +
  DimPlot(so, reduction = "umap.rna", label = TRUE) + NoLegend() + ggtitle("RNA") +
  DimPlot(so, reduction = "umap.atac", label = TRUE) + NoLegend() + ggtitle("ATAC") +
  FeaturePlot(so, "SCT.weight", reduction = "umap.wnn") + plot_layout(ncol = 2)
ggsave(file.path(OUT, paste0("04a_umaps_res", res, ".png")), p, width = 12, height = 11, dpi = 90)
