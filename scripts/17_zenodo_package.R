## 17: small tables for the Zenodo record, written to zenodo_upload/
## Large files (Seurat object, Cell Ranger ARC outputs, fragments) are deposited as they are
source("scripts/00_config.R")
Z <- file.path(BASE, "zenodo_upload"); dir.create(Z, showWarnings = FALSE)
so <- readRDS(file.path(OUT, "ol_pituitary_multiome_final.rds"))
md <- so@meta.data
ann <- read.csv(file.path(OUT, "gene_annotation_table.csv"))

## 1. cell_metadata.csv
## Label transfer: rerun with the one "Lhb-gonadotropes" cell relabelled Lh-gonadotropes (06b; identical to 06 for all nuclei)
hk <- read.csv(file.path(OUT, "06b_label_transfer_per_cell.csv"), row.names = 1)
emb <- function(r) { e <- Embeddings(so, r)[rownames(md), 1:2]; colnames(e) <- paste0(r, "_", 1:2); e }
cm <- data.frame(
  barcode = rownames(md),
  celltype = md$celltype, lineage = md$lineage, wnn_cluster = md$wsnn_res.1,
  rna_only_cluster = md$rna_clusters, atac_only_cluster = md$atac_clusters,
  nCount_RNA = md$nCount_RNA, nFeature_RNA = md$nFeature_RNA,
  nCount_RNA_soupx = md$nCount_RNAsoup, nFeature_RNA_soupx = md$nFeature_RNAsoup,
  log10GenesPerUMI = round(md$log10GenesPerUMI, 4),
  atac_fragments = md$atac_fragments, atac_mito_frac = round(md$atac_mito_frac, 4),
  tn5_insertions_in_cellranger_peaks = md$nCount_ATAC,   # the Cell Ranger ARC peak matrix counts Tn5 insertions
  fragments_in_macs3_peaks = md$nCount_peaks,
  FRiP_macs3 = round(md$FRiP_macs3, 4), TSS_enrichment = round(md$TSS.enrichment, 4),
  nucleosome_signal = round(md$nucleosome_signal, 4),
  doublet_score_rna = round(md$dbl_rna_score, 4), doublet_class_atac = md$dbl_atac, doublet_score_atac = round(md$dbl_atac_score, 4),
  preliminary_rna_cluster = md$rna_prelim,
  wnn_weight_rna = round(md$SCT.weight, 4), wnn_weight_atac = round(md$peaks.weight, 4),
  henkel2021_predicted = hk[rownames(md), "henkel_pred"], henkel2021_prediction_score = round(hk[rownames(md), "score"], 4),
  round(emb("umap.wnn"), 4), round(emb("umap.rna"), 4), round(emb("umap.atac"), 4),
  check.names = FALSE)
write.csv(cm, file.path(Z, "cell_metadata.csv"), row.names = FALSE)

## 2. celltype_summary.csv (number of nuclei and top markers)
mk <- read.csv(file.path(OUT, "04b_wnn_res1_markers.csv"))
cl2ct <- unique(md[, c("wsnn_res.1", "celltype")])
mk$celltype <- cl2ct$celltype[match(as.character(mk$cluster), as.character(cl2ct$wsnn_res.1))]
top <- mk |> filter(p_val_adj < 0.05) |> group_by(celltype) |> arrange(desc(avg_log2FC), .by_group = TRUE) |>
  summarise(top10_markers = paste(head(gene, 10), collapse = ";"))
ctc <- read.csv(file.path(OUT, "04c_celltype_counts.csv"))
cs <- ctc |> transmute(celltype, lineage = md$lineage[match(celltype, md$celltype)], n_nuclei = Freq, percent = percent) |>
  left_join(top, by = "celltype")
write.csv(cs, file.path(Z, "celltype_summary.csv"), row.names = FALSE)
mk2 <- mk |> transmute(celltype, gene, avg_log2FC = round(avg_log2FC, 4), pct_in = pct.1, pct_out = pct.2, p_val, p_val_adj, product, human_ortholog)
write.csv(mk2, file.path(Z, "celltype_marker_genes.csv"), row.names = FALSE)

## 3. peaks.bed (0-based start)
pk <- granges(so[["peaks"]])
bed <- data.frame(chr = as.character(seqnames(pk)), start = start(pk) - 1, end = end(pk),
                  name = paste0(seqnames(pk), "-", start(pk), "-", end(pk)))
write.table(bed, file.path(Z, "peaks.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
cat("peaks:", nrow(bed), "\n")

## 4. DARs (adj. P < 0.05)
dar <- read.csv(file.path(OUT, "05d_celltype_DAR.csv"))
dar <- dar |> filter(p_val_adj < 0.05) |>
  transmute(celltype = cluster, peak = gene, avg_log2FC = round(avg_log2FC, 4), pct_in = pct.1, pct_out = pct.2, p_val, p_val_adj,
            nearest_gene = gene_name, distance_to_nearest_gene = distance)
write.csv(dar, file.path(Z, "celltype_DAR.csv"), row.names = FALSE); cat("DAR:", nrow(dar), "\n")

## 5. motif activity
mz <- read.csv(file.path(OUT, "05a_celltype_mean_chromvar_z.csv"), check.names = FALSE); names(mz)[1] <- "motif"
write.csv(mz, file.path(Z, "celltype_motif_activity_mean_z.csv"), row.names = FALSE)
me <- read.csv(file.path(OUT, "05a_celltype_motif_activity_markers.csv"))
me <- me |> filter(p_val_adj < 0.01) |> transmute(celltype = cluster, motif_id = gene, motif_name, mean_z_difference = round(avg_diff, 4), p_val, p_val_adj)
write.csv(me, file.path(Z, "celltype_motif_enrichment.csv"), row.names = FALSE)

## 6. peak-gene links (position relative to the TSS on the gene's strand; negative = upstream)
lk <- read.csv(file.path(OUT, "05b_peak_gene_links_allgenes.csv"))
g <- ann[match(lk$gene, ann$gene_name), ]
tss <- ifelse(g$strand == "-", g$end, g$start)
pp <- do.call(rbind, strsplit(lk$peak, "-")); pc <- (as.numeric(pp[, 2]) + as.numeric(pp[, 3])) / 2
rel <- round(ifelse(g$strand == "-", tss - pc, pc - tss))
lk2 <- data.frame(gene = lk$gene, peak = lk$peak, score = round(lk$score, 4), zscore = round(lk$zscore, 4), pvalue = lk$pvalue,
                  peak_position_rel_TSS = rel, gene_strand = g$strand)
write.csv(lk2, file.path(Z, "peak_gene_links.csv"), row.names = FALSE); cat("links:", nrow(lk2), "\n")

## 7. copied as they are
file.copy(file.path(OUT, "05c_hormone_gene_CRE_catalog.csv"), file.path(Z, "hormone_gene_CRE_catalog.csv"), overwrite = TRUE)
file.copy(file.path(OUT, "gene_annotation_table.csv"), file.path(Z, "gene_annotation_table.csv"), overwrite = TRUE)
file.copy(file.path(DATA, "chr_map.tsv"), file.path(Z, "chromosome_name_map.tsv"), overwrite = TRUE)
print(list.files(Z))
