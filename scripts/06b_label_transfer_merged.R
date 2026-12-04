## 06b: label transfer from Siddique et al. 2021 (GSE162787), repeated with one label merged
## One change only: in the GEO cell metadata, a single cell (male, barcode GTTTCTAAGACACGAC, cluster 9) is labelled
##     "Lhb-gonadotropes". Table 4 of Siddique et al. counts it among the Lh-gonadotropes (895 male cells), so it is
##     relabelled "Lh-gonadotropes" before the transfer. All other steps and parameters are as in 06_external_henkel2021.R.
## As a check, the transfer is also run with the original labels and compared with the earlier result (06_henkel2021_label_transfer_per_cell.csv).
## Input: GSE162787 matrices and metadata, results/06_ensembl94_to_ncbi_gene_map.csv (1:1 map of Ensembl 94 genes to NCBI gene names; made by 06),
##       results/ol_pituitary_multiome_final.rds
## Output: results/06b_label_transfer_per_cell.csv, 06b_label_transfer_confusion.csv, 06b_label_transfer_comparison.txt
suppressPackageStartupMessages({library(Seurat); library(Signac); library(Matrix)})
set.seed(1234)
args <- commandArgs(trailingOnly = TRUE)
G   <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("MULTIOME_BASE", "."), "data", "GSE162787")   # folder with the GEO files
RES <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("MULTIOME_BASE", "."), "results")   # results folder

read_ref <- function(s) {
  f <- list.files(G, pattern = paste0("_", s, "_"), full.names = TRUE)
  m <- Matrix::readMM(grep("_matrix.mtx", f, value = TRUE))
  g <- read.delim(grep("genes.tsv", f, value = TRUE), header = FALSE)
  b <- read.delim(grep("barcodes.tsv", f, value = TRUE), header = FALSE)
  rownames(m) <- make.unique(g$V1); colnames(m) <- paste0(s, "_", b$V1)
  cd <- read.delim(grep("cell_data", f, value = TRUE)); rownames(cd) <- paste0(s, "_", cd$barcode)
  cd$cell_type <- trimws(cd$cell_type)
  m <- m[, rownames(cd)]
  list(m = as(m, "CsparseMatrix"), cd = cd)
}
h <- lapply(c("Female", "Male"), read_ref)
mp <- read.csv(file.path(RES, "06_ensembl94_to_ncbi_gene_map.csv"))
map <- setNames(mp$ncbi, mp$ens)
conv <- function(m) { k <- rownames(m) %in% names(map); m <- m[k, ]; rownames(m) <- map[rownames(m)]; m }
hm <- lapply(h, function(x) conv(x$m))
common_h <- intersect(rownames(hm[[1]]), rownames(hm[[2]]))
md_ref <- rbind(h[[1]]$cd, h[[2]]$cd)[, c("sample", "cell_cluster", "cell_type")]
md_ref$cell_type_orig <- md_ref$cell_type
fix <- md_ref$cell_type == "Lhb-gonadotropes"
cat("cells labelled 'Lhb-gonadotropes':", sum(fix), "\n"); print(md_ref[fix, ])
stopifnot(sum(fix) == 1, md_ref$cell_cluster[fix] == 9)
md_ref$cell_type[fix] <- "Lh-gonadotropes"
print(table(md_ref$cell_type, md_ref$sample))   # should match Table 4 of Siddique et al. (Lh-gonadotropes 535 / 895)
ref <- CreateSeuratObject(cbind(hm[[1]][common_h, ], hm[[2]][common_h, ]), meta.data = md_ref)

so <- readRDS(file.path(RES, "ol_pituitary_multiome_final.rds"))
DefaultAssay(so) <- "RNAsoup"
for (a in setdiff(Assays(so), "RNAsoup")) so[[a]] <- NULL
invisible(gc())
common <- intersect(rownames(ref), rownames(so))
ref <- NormalizeData(ref, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE)
so <- NormalizeData(so, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE)
hv <- intersect(union(VariableFeatures(ref), VariableFeatures(so)), common)
ref <- ScaleData(ref, verbose = FALSE) |> RunPCA(npcs = 30, verbose = FALSE)
anc <- FindTransferAnchors(reference = ref, query = so, features = hv, dims = 1:30, reference.reduction = "pca", verbose = FALSE)
pr_new <- TransferData(anc, refdata = ref$cell_type, dims = 1:30, verbose = FALSE)        # merged labels
pr_old <- TransferData(anc, refdata = ref$cell_type_orig, dims = 1:30, verbose = FALSE)   # original labels (check)

res <- data.frame(cell = colnames(so), celltype = so$celltype,
                  henkel_pred = pr_new$predicted.id, score = round(pr_new$prediction.score.max, 4))
write.csv(res, file.path(RES, "06b_label_transfer_per_cell.csv"), row.names = FALSE)
ct <- table(celltype = so$celltype, henkel_pred = res$henkel_pred)
write.csv(as.data.frame.matrix(ct), file.path(RES, "06b_label_transfer_confusion.csv"))
print(ct)

## Comparisons: (1) rerun with the original labels vs the earlier result (reproducibility) (2) merged vs original labels (effect of the change)
old <- read.csv(file.path(RES, "06_henkel2021_label_transfer_per_cell.csv"))
old <- old[match(res$cell, old$cell), ]
sink(file.path(RES, "06b_label_transfer_comparison.txt"))
cat("Seurat", as.character(packageVersion("Seurat")), "\n")
cat("(1) original labels, rerun vs previous result: identical predicted labels in",
    sum(pr_old$predicted.id == old$henkel_pred), "of", nrow(res), "nuclei; max |score difference| =",
    signif(max(abs(pr_old$prediction.score.max - old$score)), 3), "\n")
cat("(2) merged vs original labels (same anchors): identical predicted labels in",
    sum(pr_new$predicted.id == pr_old$predicted.id), "of", nrow(res), "nuclei; max |score difference| =",
    signif(max(abs(pr_new$prediction.score.max - pr_old$prediction.score.max)), 3), "\n")
cat("    nuclei predicted as 'Lhb-gonadotropes' with original labels:", sum(pr_old$predicted.id == "Lhb-gonadotropes"), "\n")
cat("(3) merged labels vs previous result: identical predicted labels in",
    sum(pr_new$predicted.id == old$henkel_pred), "of", nrow(res), "nuclei\n")
sink()
cat(readLines(file.path(RES, "06b_label_transfer_comparison.txt")), sep = "\n")
