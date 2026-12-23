## 05c: catalogue of candidate cis-regulatory elements (CREs) of hormone genes, and coverage plots
source("scripts/00_config.R")
so <- readRDS(file.path(OUT, "05a_so_motif.rds"))
DefaultAssay(so) <- "peaks"; so[["chromvar"]] <- NULL; so[["RNA"]] <- NULL; invisible(gc())
## Combine the 05b chunks and store them as Links
lkf <- list.files(file.path(OUT, "linkpeaks_chunks"), pattern = "^links_chunk.*csv$", full.names = TRUE)
lk_all <- do.call(rbind, lapply(lkf, read.csv))
lk_all <- lk_all[!duplicated(paste(lk_all$gene, lk_all$peak)), ]
write.csv(lk_all, file.path(OUT, "05b_peak_gene_links_all.csv"), row.names = FALSE)
cat("total links:", nrow(lk_all), " genes:", length(unique(lk_all$gene)), "\n")
Links(so) <- makeGRangesFromDataFrame(lk_all, keep.extra.columns = TRUE)
DefaultAssay(so) <- "peaks"; Idents(so) <- "celltype"
hormones <- c(prl = "LOC101172582", gh = "LOC101171460", sl = "LOC100049402", tshba = "LOC101171658", tshbb = "LOC105354380",
              cga = "cga", lhb = "lhb", fshb = "fshb", pomc = "pomc")
lk <- as.data.frame(Links(so))
lk <- lk[lk$gene %in% hormones, ]
lk$hormone <- names(hormones)[match(lk$gene, hormones)]
## Accessibility of each linked peak per cell type (mean CPM), the cell type with the highest value and specificity (tau)
acc <- AverageExpression(so, assays = "peaks", features = unique(lk$peak), group.by = "celltype", layer = "data")$peaks
colnames(acc) <- levels(so$celltype)
tau <- function(x) { x <- x / max(x); sum(1 - x) / (length(x) - 1) }
lk$top_celltype <- colnames(acc)[apply(acc[lk$peak, , drop = FALSE], 1, which.max)]
lk$tau_specificity <- round(apply(acc[lk$peak, , drop = FALSE], 1, tau), 3)
## Motifs (JASPAR2024) in the peak, limited to motifs with significantly higher activity in that cell type
mm <- read.csv(file.path(OUT, "05a_celltype_motif_activity_markers.csv"))
mm <- mm[mm$p_val_adj < 0.01, ]
mot <- GetMotifData(so, assay = "peaks", slot = "data")
nm <- setNames(ConvertMotifID(so, id = colnames(mot), assay = "peaks"), colnames(mot))
lk$motifs_enriched_in_top_celltype <- sapply(seq_len(nrow(lk)), function(i) {
  ids <- colnames(mot)[mot[lk$peak[i], ] > 0]
  act <- mm$gene[mm$cluster == lk$top_celltype[i]]
  paste(unique(nm[intersect(ids, act)]), collapse = ";")
})
## Distance from the TSS
tss <- GetTSSPositions(Annotation(so), biotypes = NULL)
tss <- tss[tss$gene_name %in% hormones]
pk <- StringToGRanges(lk$peak)
lk$dist_to_TSS <- sapply(seq_along(pk), function(i) { t <- tss[tss$gene_name == lk$gene[i]]; d <- start(t) - (start(pk[i]) + end(pk[i])) / 2; as.integer(d[which.min(abs(d))]) })
lk <- lk[order(lk$hormone, -lk$score), c("hormone", "gene", "peak", "score", "zscore", "pvalue", "dist_to_TSS", "top_celltype", "tau_specificity", "motifs_enriched_in_top_celltype")]
write.csv(lk, file.path(OUT, "05c_hormone_gene_CRE_catalog.csv"), row.names = FALSE)
print(table(lk$hormone)); print(head(lk, 30))
## Coverage plots
dir.create(file.path(OUT, "coverage_hormone"), showWarnings = FALSE)
id_show <- c("Lactotrope_1","Somatotrope_1","Somatolactotrope_1","Thyrotrope","Gonadotrope_LH","Gonadotrope_FSH","Gonadotrope_lhb-low","phod1+ cell","Corticotrope","Melanotrope","lhx3+ NH_gli3")
for (h in names(hormones)) {
  g <- hormones[[h]]
  p <- tryCatch(CoveragePlot(so, region = g, features = g, expression.assay = "SCT", idents = id_show,
                             extend.upstream = 20000, extend.downstream = 20000, links = TRUE, peaks = TRUE),
                error = function(e) { message(h, ": ", conditionMessage(e)); NULL })
  if (!is.null(p)) { ggsave(file.path(OUT, "coverage_hormone", paste0("Coverage_", h, ".pdf")), p, width = 9, height = 7)
                     ggsave(file.path(OUT, "coverage_hormone", paste0("Coverage_", h, ".png")), p, width = 9, height = 7, dpi = 120) }
}
