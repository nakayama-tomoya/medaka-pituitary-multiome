## 26: numbers quoted in the text and Table 1 of the article that are not in a table of the earlier scripts
## (1) nuclei that a threshold of 500 instead of 200 Tn5 insertions in Cell Ranger ARC peaks would have removed
## (2) cyp19b, thyrotropin receptor and gonadotropin-releasing hormone receptor-like genes: expression by population
## (3) medians of the QC metrics over all nuclei (Table 1) and per population
## Output: results/26_atac_threshold_500.csv, results/26_gene_expression_by_celltype.csv, results/26_qc_medians.csv
BASE <- Sys.getenv("MULTIOME_BASE", ".")
OUT <- file.path(BASE, "results")
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
so <- readRDS(file.path(OUT, "ol_pituitary_multiome_final.rds"))
ct <- as.character(so$celltype)

## ---- (1) ATAC threshold ----
low <- so$nCount_ATAC < 500   # the Cell Ranger ARC peak matrix counts Tn5 insertions
grp <- c(split(seq_along(ct), ct),
         list("All lactotropes" = grep("^Lactotrope", ct), "All gonadotropes" = grep("^Gonadotrope", ct), "All nuclei" = seq_along(ct)))
th <- data.frame(population = names(grp), n = lengths(grp),
                 percent_below_500 = round(100 * sapply(grp, function(i) mean(low[i])), 1), row.names = NULL)
write.csv(th, file.path(OUT, "26_atac_threshold_500.csv"), row.names = FALSE); print(th)

## ---- (2) expression by population (SoupX-corrected counts) ----
genes <- c(cyp19b = "cyp19b", "tshr-like" = "LOC101170361", "gnrhr-like" = "LOC101167607")
x <- GetAssayData(so, assay = "RNAsoup", layer = "counts")
cp10k <- t(t(x[genes, ]) / colSums(x)) * 1e4   # counts per 10,000
ex <- do.call(rbind, lapply(names(genes), function(g) data.frame(
  gene = g, feature = genes[[g]], population = sort(unique(ct)),
  mean_cp10k = round(as.numeric(tapply(cp10k[genes[[g]], ], ct, mean)), 1),
  percent_detected = round(100 * as.numeric(tapply(x[genes[[g]], ] > 0, ct, mean)), 1))))
write.csv(ex, file.path(OUT, "26_gene_expression_by_celltype.csv"), row.names = FALSE)
print(ex[ex$percent_detected >= 50, ], row.names = FALSE)

## ---- (3) medians of the QC metrics ----
qv <- c(RNA_UMIs = "nCount_RNA", genes = "nFeature_RNA", Tn5_insertions_in_cellranger_peaks = "nCount_ATAC",
        fragments_in_macs3_peaks = "nCount_peaks", FRiP_macs3 = "FRiP_macs3", TSS_enrichment = "TSS.enrichment",
        nucleosome_signal = "nucleosome_signal", wnn_weight_rna = "SCT.weight")
md <- so@meta.data[, qv]; names(md) <- names(qv)
g2 <- c(list("All nuclei" = seq_along(ct)), split(seq_along(ct), ct))
qm <- data.frame(population = names(g2), n = lengths(g2),
                 round(t(sapply(g2, function(i) sapply(md[i, ], median))), 3), row.names = NULL)
write.csv(qm, file.path(OUT, "26_qc_medians.csv"), row.names = FALSE); print(qm)
