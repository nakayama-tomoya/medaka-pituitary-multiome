## 08: final object. The fragment file is stored as an absolute path; on another computer, point it to your copy with UpdatePath() (see README)
source("scripts/00_config.R")
so <- readRDS(file.path(OUT, "05a_so_motif.rds"))
DefaultAssay(so) <- "peaks"
lkf <- file.path(OUT, "05b_peak_gene_links_allgenes.csv")   # use the all-detected-genes version if present
if (!file.exists(lkf)) lkf <- file.path(OUT, "05b_peak_gene_links_all.csv")
lk <- read.csv(lkf); lk$gene_set <- NULL
Links(so) <- makeGRangesFromDataFrame(lk, keep.extra.columns = TRUE)
## Cell-type names and order as in 04c
md4 <- read.csv(file.path(OUT, "04_cell_metadata.csv"), row.names = 1, check.names = FALSE)
lv <- read.csv(file.path(OUT, "04c_celltype_counts.csv"))$celltype
so$celltype <- factor(md4[colnames(so), "celltype"], levels = lv)
lt <- read.csv(file.path(OUT, "06_henkel2021_label_transfer_per_cell.csv"))
so$henkel2021_pred <- lt$henkel_pred[match(colnames(so), lt$cell)]
so$henkel2021_score <- lt$score[match(colnames(so), lt$cell)]
so[["SCT"]]$scale.data <- NULL
## Fragments: atac_fragments_mod.tsv.gz (chr1..chr24 names; otherwise identical to the Cell Ranger ARC file)
FRAG_ABS <- normalizePath(FRAG)
for (a in c("peaks")) { fr <- Fragments(so[[a]]); for (i in seq_along(fr)) slot(fr[[i]], "path") <- FRAG_ABS; slot(so[[a]], "fragments") <- fr }
print(Fragments(so[["peaks"]])[[1]]@path)
DefaultAssay(so) <- "SCT"; Idents(so) <- "celltype"
print(so)
saveRDS(so, file.path(OUT, "ol_pituitary_multiome_final.rds"), compress = "xz")
