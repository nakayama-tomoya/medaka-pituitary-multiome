## 06: comparison with external data: Siddique et al. 2021 Sci Data (GSE162787; medaka pituitary scRNA-seq, female and male)
## (1) Spearman correlation between cell-type pseudo-bulk profiles  (2) Seurat label transfer (Siddique et al. -> this dataset)
source("scripts/00_config.R")
G <- file.path(DATA, "GSE162787")
read_henkel <- function(s) {
  f <- list.files(G, pattern = paste0("_", s, "_"), full.names = TRUE)
  m <- Matrix::readMM(grep("matrix.mtx", f, value = TRUE))
  g <- read.delim(grep("genes.tsv", f, value = TRUE), header = FALSE)
  b <- read.delim(grep("barcodes.tsv", f, value = TRUE), header = FALSE)
  rownames(m) <- make.unique(g$V1); colnames(m) <- paste0(s, "_", b$V1)
  cd <- read.delim(grep("cell_data", f, value = TRUE)); rownames(cd) <- paste0(s, "_", cd$barcode)
  cd$cell_type <- trimws(cd$cell_type)
  m <- m[, rownames(cd)]
  list(m = as(m, "CsparseMatrix"), cd = cd)
}
h <- lapply(c("Female", "Male"), read_henkel)
## Ensembl release 94 gene IDs (used by Siddique et al.) -> gene names in this dataset (NCBI)
## Note: NCBI gene2ensembl is based on the current Ensembl release, whose IDs differ from release 94, so it is not used.
## Genes on the same assembly (ASM223467v1) are matched one-to-one as reciprocal best overlaps on the same strand.
e94 <- rtracklayer::import(file.path(DATA, "Oryzias_latipes.ASM223467v1.94.gtf.gz"))
e94 <- e94[e94$type == "gene"]
e94 <- keepSeqlevels(e94, intersect(seqlevels(e94), as.character(1:24)), pruning.mode = "coarse")
e94 <- renameSeqlevels(e94, paste0("chr", seqlevels(e94)))
ncbi <- rtracklayer::import(GTF); ncbi <- ncbi[ncbi$type == "gene"]
ncbi <- renameSeqlevels(ncbi, rename_chr(seqlevels(ncbi)))
ov <- findOverlaps(e94, ncbi, ignore.strand = FALSE)
w <- width(pintersect(e94[queryHits(ov)], ncbi[subjectHits(ov)]))
frac <- w / pmax(width(e94[queryHits(ov)]), width(ncbi[subjectHits(ov)]))
ovd <- data.frame(ens = e94$gene_id[queryHits(ov)], ens_name = e94$gene_name[queryHits(ov)], ncbi = ncbi$gene_name[subjectHits(ov)], frac = frac)
ovd <- ovd[order(-ovd$frac), ]
best_e <- ovd[!duplicated(ovd$ens), ]; best_n <- ovd[!duplicated(ovd$ncbi), ]
mp <- merge(best_e, best_n[, c("ens", "ncbi")], by = c("ens", "ncbi"))      # reciprocal best
mp <- mp[mp$frac >= 0.3, ]
write.csv(mp, file.path(OUT, "06_ensembl94_to_ncbi_gene_map.csv"), row.names = FALSE)
cat("Ensembl94 genes mapped 1:1 to NCBI genes:", nrow(mp), "\n")
print(mp[mp$ens_name %in% c("cga", "gb", "pomca", "prl", "lhb", "fshb", "tshba", "smtla"), ])
map <- setNames(mp$ncbi, mp$ens)
conv <- function(m) { k <- rownames(m) %in% names(map); m <- m[k, ]; rownames(m) <- map[rownames(m)]; m }
hm <- lapply(h, function(x) conv(x$m))
common_h <- intersect(rownames(hm[[1]]), rownames(hm[[2]]))
ref <- CreateSeuratObject(cbind(hm[[1]][common_h, ], hm[[2]][common_h, ]),
                          meta.data = rbind(h[[1]]$cd, h[[2]]$cd)[, c("sample", "cell_type", "nCount_RNA", "nFeature_RNA")])
names(ref@meta.data)[names(ref@meta.data) == "nCount_RNA"] <- "nCount_orig"
cat("Henkel cells:", ncol(ref), " genes mapped:", nrow(ref), "\n"); print(table(ref$cell_type, ref$sample))

so <- readRDS(file.path(OUT, "04_so_annotated.rds"))
DefaultAssay(so) <- "RNAsoup"; so[["peaks"]] <- NULL; so[["SCT"]] <- NULL; invisible(gc())
common <- intersect(rownames(ref), rownames(so))
cat("shared genes:", length(common), "\n")

## (1) correlation of pseudo-bulk logCPM (top 2,000 highly variable genes; union of both datasets)
pb <- function(m, grp) { s <- sapply(split(seq_len(ncol(m)), grp), function(i) Matrix::rowSums(m[, i, drop = FALSE])); log1p(t(t(s) / colSums(s)) * 1e6) }
q <- pb(LayerData(so, "counts", assay = "RNAsoup")[common, ], as.character(so$celltype))
r <- pb(LayerData(ref, "counts")[common, ], ref$cell_type)
ref <- NormalizeData(ref, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE)
so <- NormalizeData(so, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE)
hv <- intersect(union(VariableFeatures(ref), VariableFeatures(so)), common)
cm <- cor(q[hv, ], r[hv, ], method = "spearman")
write.csv(round(cm, 3), file.path(OUT, "06_henkel2021_pseudobulk_spearman.csv"))
print(round(cm, 2))
## Correlation of the whole datasets (pseudo-bulk of all cells)
tot <- cor(rowSums(expm1(q)), rowSums(expm1(r)), method = "spearman"); cat("whole-tissue pseudo-bulk Spearman:", round(tot, 3), "\n")

## (2) Label transfer
ref <- ScaleData(ref, verbose = FALSE) |> RunPCA(npcs = 30, verbose = FALSE)
anc <- FindTransferAnchors(reference = ref, query = so, features = hv, dims = 1:30, reference.reduction = "pca", verbose = FALSE)
pr <- TransferData(anc, refdata = ref$cell_type, dims = 1:30, verbose = FALSE)
so$henkel_pred <- pr$predicted.id; so$henkel_score <- pr$prediction.score.max
ct <- table(celltype = so$celltype, henkel_pred = so$henkel_pred)
write.csv(as.data.frame.matrix(ct), file.path(OUT, "06_henkel2021_label_transfer_confusion.csv"))
print(ct)
write.csv(data.frame(cell = colnames(so), henkel_pred = so$henkel_pred, score = so$henkel_score), file.path(OUT, "06_henkel2021_label_transfer_per_cell.csv"), row.names = FALSE)

## Plot: correlation heat map
d <- reshape2::melt(cm); names(d) <- c("this_study", "Henkel2021", "rho")
d$this_study <- factor(d$this_study, levels = levels(so$celltype))
p <- ggplot(d, aes(Henkel2021, this_study, fill = rho)) + geom_tile() + scale_fill_viridis_c(name = "Spearman") +
  theme(axis.text.x = element_text(angle = 50, hjust = 1)) + labs(x = "Siddique et al. 2021 (scRNA-seq)", y = "This study (scMultiome)")
ggsave(file.path(OUT, "Fig_validation_henkel2021_correlation.png"), p, width = 8, height = 7, dpi = 150)
ggsave(file.path(OUT, "Fig_validation_henkel2021_correlation.pdf"), p, width = 8, height = 7)
