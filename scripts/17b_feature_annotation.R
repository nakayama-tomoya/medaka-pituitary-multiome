## 17b: genes that share a name
## RefSeq contains different genes with the same name (e.g. sox2 on chr4 and chr10); Seurat adds ".1" etc. to the second and later ones.
## Make a table linking the gene name in the object, the Cell Ranger feature ID (GFF3 ID, e.g. gene-sox2-2), the NCBI GeneID and coordinates.
## Also recompute the TSS positions of the peak-gene links from this table (the coordinates of 3 links of gb.2 / gb.3 were swapped).
source("scripts/00_config.R")
Z <- file.path(BASE, "zenodo_upload")
fid <- read.csv(file.path(DATA, "feature_id_name.csv"))                  # Cell Ranger feature ID and name in the Seurat object (made by 00a_prepare_inputs.py)
gff <- fread(file.path(DATA, "gff/gff_genes.tsv"), header = FALSE, quote = "",
             col.names = c("refseq_id", "ncbi_gene_id", "refseq_chr", "start", "end", "strand", "description"))
gff$chr <- rename_chr(gff$refseq_chr)
gff$description <- vapply(gff$description, function(s) tryCatch(utils::URLdecode(s), error = function(e) s), "")
m <- merge(fid, gff, by.x = "id", by.y = "refseq_id", all.x = TRUE, sort = FALSE)
m <- m[match(fid$id, m$id), ]
## Ensembl and human orthologues (matched by GeneID)
e <- fread(file.path(DATA, "gene2ensembl_8090.tsv"), header = FALSE)[, .(ensembl_gene = paste(unique(V3), collapse = ";")), by = V2]
gt <- read.csv(file.path(OUT, "gene_annotation_table.csv"))
ho <- unique(gt[!is.na(gt$human_ortholog), c("ncbi_gene_id", "human_ortholog")])
fa <- data.frame(feature_name = m$name, cellranger_feature_id = m$id, ncbi_gene_id = m$ncbi_gene_id,
                 chr = m$chr, start = m$start, end = m$end, strand = m$strand, description = m$description,
                 ensembl_gene_current = e$ensembl_gene[match(as.integer(m$ncbi_gene_id), e$V2)],
                 human_ortholog = ho$human_ortholog[match(as.integer(m$ncbi_gene_id), ho$ncbi_gene_id)])
## Genes without a description get the product of their transcripts in the GFF3 (data/gff/geneid_product.tsv)
gp <- read.delim(file.path(DATA, "gff", "geneid_product.tsv"), header = FALSE, col.names = c("id", "product"), quote = "")
emp <- is.na(fa$description) | fa$description == ""
fa$description[emp] <- gp$product[match(fa$ncbi_gene_id[emp], gp$id)]
cat("features:", nrow(fa), " with GeneID:", sum(!is.na(fa$ncbi_gene_id)), " suffixed names:", sum(grepl("[.][0-9]+$", fa$feature_name)), "\n")
print(fa[fa$feature_name %in% c("sox2", "sox2.1", "gb", "gb.1", "gb.2", "gb.3"), 1:8])
write.csv(fa, file.path(Z, "feature_annotation.csv"), row.names = FALSE)
write.csv(fa, file.path(OUT, "17b_feature_annotation.csv"), row.names = FALSE)

## peak-gene links (TSS from feature_annotation; negative = upstream)
lk <- read.csv(file.path(OUT, "05b_peak_gene_links_allgenes.csv"))
g <- fa[match(lk$gene, fa$feature_name), ]
tss <- ifelse(g$strand == "-", g$end, g$start)
pp <- do.call(rbind, strsplit(lk$peak, "-")); pc <- (as.numeric(pp[, 2]) + as.numeric(pp[, 3])) / 2
rel <- round(ifelse(g$strand == "-", tss - pc, pc - tss))
lk2 <- data.frame(gene = lk$gene, ncbi_gene_id = g$ncbi_gene_id, peak = lk$peak, score = round(lk$score, 4),
                  zscore = round(lk$zscore, 4), pvalue = lk$pvalue, peak_position_rel_TSS = rel, gene_strand = g$strand)
cat("links:", nrow(lk2), " NA positions:", sum(is.na(rel)), "\n")
write.csv(lk2, file.path(Z, "peak_gene_links.csv"), row.names = FALSE)
if (file.exists(file.path(Z, "gene_annotation_table.csv"))) file.remove(file.path(Z, "gene_annotation_table.csv"))

## Correct the Links coordinates in the final object (gb.2 / gb.3)
so <- readRDS(file.path(OUT, "ol_pituitary_multiome_final.rds"))
L <- Links(so[["peaks"]])
g2 <- fa[match(L$gene, fa$feature_name), ]
tss2 <- ifelse(g2$strand == "-", g2$end, g2$start)
pr <- StringToGRanges(L$peak); pcen <- round((start(pr) + end(pr)) / 2)
ns <- pmin(tss2, pcen); ne <- pmax(tss2, pcen)
chg <- which(abs(start(L) - ns) > 1 | abs(end(L) - ne) > 1)
cat("links with changed coordinates:", length(chg), "\n"); print(L[chg])
ranges(L)[chg] <- IRanges(ns[chg], ne[chg])
Links(so[["peaks"]]) <- L
saveRDS(so, file.path(OUT, "ol_pituitary_multiome_final.rds"), compress = "xz")
cat(tools::md5sum(file.path(OUT, "ol_pituitary_multiome_final.rds")), "\n")
