## 05b: peak-gene links (SCT expression x peak accessibility, TSS +/- 500 kb; background peaks matched for GC content and accessibility)
## Usage: Rscript scripts/05b_linkpeaks.R <chunk>   chunk 0: hormone and marker genes; 1..N: the other genes, 400 per chunk
source("scripts/00_config.R")
chunk <- as.integer(commandArgs(TRUE)[1]); if (is.na(chunk)) chunk <- 0
so <- readRDS(file.path(OUT, "05a_so_motif.rds"))
DefaultAssay(so) <- "peaks"; so[["chromvar"]] <- NULL; so[["RNA"]] <- NULL; invisible(gc())
DefaultAssay(so) <- "peaks"
cnt <- LayerData(so, assay = "RNAsoup", layer = "counts")
## Genes tested: union of SCT highly variable genes and marker genes of the WNN clusters (04b, adj. P < 0.05), detected in >=2% of nuclei
## MODE=all: all remaining detected genes (>=2% of nuclei), excluding those computed above (output in linkpeaks_chunks_all/)
mk <- read.csv(file.path(OUT, "04b_wnn_res1_markers.csv"))
det <- intersect(rownames(cnt)[Matrix::rowMeans(cnt > 0) >= 0.02], rownames(so[["SCT"]]))
first_set <- intersect(det, union(VariableFeatures(so[["SCT"]]), mk$gene[mk$p_val_adj < 0.05]))
priority <- c("LOC101172582","LOC101171460","LOC100049402","LOC101171658","LOC105354380","cga","lhb","fshb","pomc","pcsk1","pcsk2",
              "LOC101165601","gata2","LOC101161391","pou1f1","nr5a1","esr1","esr2","pax7","lhx3","LOC101168730","gnrh-r1","LOC101170361")
prio <- intersect(priority, rownames(so[["SCT"]]))
MODE_ALL <- Sys.getenv("MODE") == "all"
rest <- if (MODE_ALL) setdiff(det, union(first_set, prio)) else setdiff(first_set, prio)
genes_all <- if (MODE_ALL) det else first_set
chunks <- split(rest, ceiling(seq_along(rest) / 400))
genes <- if (chunk == 0) prio else chunks[[chunk]]
cat("detected (>=2% cells):", length(det), " first set:", length(first_set), " mode_all:", MODE_ALL, " remaining chunks:", length(chunks), " this chunk:", chunk, length(genes), "\n")
t0 <- Sys.time()
so <- LinkPeaks(so, peak.assay = "peaks", expression.assay = "SCT", genes.use = genes, distance = 5e5,
                min.cells = 10, pvalue_cutoff = 0.05, score_cutoff = 0.05, verbose = FALSE)
print(Sys.time() - t0)
lk <- as.data.frame(Links(so))
odir <- file.path(OUT, if (MODE_ALL) "linkpeaks_chunks_all" else "linkpeaks_chunks")
dir.create(odir, showWarnings = FALSE)
write.csv(lk, file.path(odir, sprintf(if (MODE_ALL) "links_all_chunk%02d.csv" else "links_chunk%02d.csv", chunk)), row.names = FALSE)
cat("links:", nrow(lk), " genes with >=1 link:", length(unique(lk$gene)), "\n")
