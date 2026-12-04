## 00b: gene table (NCBI GeneID / symbol / product / Ensembl / human orthologue)
source("scripts/00_config.R")
gtf <- rtracklayer::import(GTF)
g <- as.data.frame(gtf[gtf$type == "gene"])
tx <- as.data.frame(gtf[gtf$type == "exon" & !is.na(gtf$product)])
prod <- tx |> group_by(gene_id) |> summarise(product = first(product))
gt <- g |> transmute(gene_name, ncbi_gene_id = gene_id, gene_biotype, chr = rename_chr(seqnames), start, end, strand) |>
  left_join(prod, by = c("ncbi_gene_id" = "gene_id"))
e <- fread(file.path(DATA, "gene2ensembl_8090.tsv"), header = FALSE)
e <- e[, .(ensembl_gene = paste(unique(V3), collapse = ";")), by = V2]
gt$ensembl_gene <- e$ensembl_gene[match(as.integer(gt$ncbi_gene_id), e$V2)]
o <- fread(file.path(DATA, "orth_human_medaka.tsv"), header = FALSE)
o <- rbind(o[V1 == 8090, .(medaka = V2, human = V5)], o[V1 == 9606, .(medaka = V5, human = V2)])
hi <- fread(file.path(DATA, "Homo_sapiens.gene_info.gz"), select = c(2, 3))
setnames(hi, c("human", "human_symbol"))
o <- merge(o, hi, by = "human")[, .(human_ortholog = paste(unique(human_symbol), collapse = ";")), by = medaka]
gt$human_ortholog <- o$human_ortholog[match(as.integer(gt$ncbi_gene_id), o$medaka)]
gt <- gt[!duplicated(gt$gene_name), ]
write.csv(gt, file.path(OUT, "gene_annotation_table.csv"), row.names = FALSE)
cat("genes:", nrow(gt), " with Ensembl:", sum(!is.na(gt$ensembl_gene)), " with human ortholog:", sum(!is.na(gt$human_ortholog)), "\n")
print(gt[gt$gene_name %in% c("LOC101165601","LOC101172582","LOC101171460","LOC100049402","LOC101171658","LOC105354380","LOC101168730","LOC101161391","LOC101173508","LOC101163490"), c("gene_name","product","ensembl_gene","human_ortholog")])
