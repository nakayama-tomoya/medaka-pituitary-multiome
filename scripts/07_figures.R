## 07: overview figures (dot plot, motif activity of known TFs, QC summary)
source("scripts/00_config.R")
md <- read.csv(file.path(OUT, "04_cell_metadata.csv"), row.names = 1)
ord <- read.csv(file.path(OUT, "04c_celltype_counts.csv"))$celltype
so <- readRDS(file.path(OUT, "04_so_annotated.rds"))
so[["peaks"]] <- NULL; invisible(gc())
## (a) dot plot of marker genes (redrawn with ggplot)
dp_genes <- c(prl="LOC101172582", gh="LOC101171460", sl="LOC100049402", tshba="LOC101171658", cga="cga", lhb="lhb", fshb="fshb",
              pomc="pomc", pcsk2="pcsk2", pax7="pax7", phod1="LOC101165601", gata2="gata2", `opn5-like`="LOC101163490",
              pou1f1="pou1f1", nr5a1="nr5a1", esr2="esr2", lhx3="lhx3", gli3="gli3", cftr="cftr", ptprc="ptprc", tshr="LOC101170361", `twist1`="twist1.1")
dp_genes <- dp_genes[dp_genes %in% rownames(so[["SCT"]])]
d <- DotPlot(so, assay = "SCT", features = unname(dp_genes), group.by = "celltype")$data
d$gene <- factor(names(dp_genes)[match(d$features.plot, dp_genes)], levels = names(dp_genes))
d$id <- factor(d$id, levels = rev(ord))
p <- ggplot(d, aes(gene, id, size = pct.exp, colour = avg.exp.scaled)) + geom_point() +
  scale_colour_viridis_c(option = "magma", direction = -1, name = "Scaled\nexpression") + scale_size_area(max_size = 4.5, name = "% expressing") +
  theme(axis.text.x = element_text(angle = 50, hjust = 1, face = "italic"), axis.title = element_blank())
ggsave(file.path(OUT, "Fig_dotplot_markers.png"), p, width = 9.5, height = 6.5, dpi = 150)
ggsave(file.path(OUT, "Fig_dotplot_markers.pdf"), p, width = 9.5, height = 6.5)
## (b) motif activity of known pituitary TFs (chromVAR z, mean per cell type)
z <- read.csv(file.path(OUT, "05a_celltype_mean_chromvar_z.csv"), row.names = 1, check.names = FALSE)
nm <- sub("^[^_]+_", "", rownames(z))
pick <- c("POU1F1","NR5A1","Nr5A2","ESR1","ESRRB","TBX19","NR4A1","GATA2","NEUROD1","HLF","PITX1","SOX2","TEAD1","NKX2-1","SPI1","STAT1::STAT2","RFX2","FOSL2")
pick <- pick[pick %in% nm]
zz <- as.matrix(z[match(pick, nm), ord]); rownames(zz) <- pick
zz <- t(scale(t(zz)))
dd <- reshape2::melt(zz); names(dd) <- c("motif", "celltype", "z")
dd$celltype <- factor(dd$celltype, levels = ord); dd$motif <- factor(dd$motif, levels = rev(pick))
p2 <- ggplot(dd, aes(celltype, motif, fill = z)) + geom_tile() + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "chromVAR\n(row z)") +
  theme(axis.text.x = element_text(angle = 50, hjust = 1), axis.title = element_blank())
ggsave(file.path(OUT, "Fig_motif_activity_known_TFs.png"), p2, width = 10, height = 5.5, dpi = 150)
ggsave(file.path(OUT, "Fig_motif_activity_known_TFs.pdf"), p2, width = 10, height = 5.5)
## (c) QC summary table
s <- read.csv(file.path(DATA, "summary.csv"), check.names = FALSE)
qc <- data.frame(metric = c("Cells (Cell Ranger ARC)", "Cells after QC", "Median RNA UMIs/cell", "Median genes/cell", "Median ATAC fragments in peaks/cell",
                            "Median TSS enrichment", "Median FRiP (MACS3 peaks)", "MACS3 peaks", "SoupX contamination (rho)", "Cell types/states"),
                 value = c(s[["Estimated number of cells"]], ncol(so), median(so$nCount_RNA), median(so$nFeature_RNA), median(so$nCount_peaks),
                           round(median(so$TSS.enrichment), 2), round(median(so$FRiP_macs3), 3), length(readRDS(file.path(OUT, "03_macs3_peaks_granges_chr.rds"))),
                           readLines(file.path(OUT, "03_soupx_rho.txt")), length(unique(so$celltype))))
write.csv(qc, file.path(OUT, "Table_QC_summary.csv"), row.names = FALSE); print(qc)
