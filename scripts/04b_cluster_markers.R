## 04b: marker genes of the WNN clusters (resolution 1; SCT, Wilcoxon test)
source("scripts/00_config.R")
so <- readRDS(file.path(OUT, "03_so_wnn.rds"))
Idents(so) <- "wsnn_res.1"; DefaultAssay(so) <- "SCT"
so <- PrepSCTFindMarkers(so)
mk <- FindAllMarkers(so, only.pos = TRUE, min.pct = 0.2, logfc.threshold = 0.5, max.cells.per.ident = 400, verbose = FALSE)
gt <- read.csv(file.path(OUT, "gene_annotation_table.csv"))
mk <- left_join(mk, gt[, c("gene_name", "product", "human_ortholog")], by = c("gene" = "gene_name"))
write.csv(mk, file.path(OUT, "04b_wnn_res1_markers.csv"), row.names = FALSE)
saveRDS(so, file.path(OUT, "03_so_wnn.rds"))
options(width = 200)
top <- mk |> group_by(cluster) |> slice_max(avg_log2FC * (pct.1 - pct.2), n = 10) |>
  summarise(top = paste0(ifelse(grepl("^LOC", gene), substr(product, 1, 28), gene), collapse = " | "))
for (i in seq_len(nrow(top))) cat("[", as.character(top$cluster[i]), "]", top$top[i], "\n")
