## 22: table of the marker genes used for the annotation (table in the article)
## For the genes in Fig. 2 and those mentioned in the text: name in the figure, name in the object, NCBI Gene ID, RefSeq description,
## the populations it marks and the percentage of nuclei of each such population in which it is detected (RNAsoup counts > 0; as the dot size in Fig. 2)
BASE <- Sys.getenv("MULTIOME_BASE", ".")
OUT <- file.path(BASE, "results")
suppressPackageStartupMessages({library(Seurat); library(Matrix)})

tb <- read.table(header = TRUE, sep = "|", strip.white = TRUE, quote = "", text = "
gene | feature | group | marker_of
prl | LOC101172582 | Hormone | Lactotrope_1;Lactotrope_2;Lactotrope_3;Lactotrope_IFN
gh | LOC101171460 | Hormone | Somatotrope_1;gh+ tshba+
sl | LOC100049402 | Hormone | Somatolactotrope_1;Somatolactotrope_2
tshba | LOC101171658 | Hormone | Thyrotrope;gh+ tshba+
cga | cga | Hormone | Thyrotrope;Gonadotrope_LH;Gonadotrope_FSH;Gonadotrope_lhb-low
lhb | lhb | Hormone | Gonadotrope_LH
fshb | fshb | Hormone | Gonadotrope_FSH
pomc | pomc | Hormone | Corticotrope;Melanotrope;pomc+ lhx3+
pou1f1 | pou1f1 | Lineage | Lactotrope_1;Lactotrope_2;Lactotrope_3;Lactotrope_IFN;Somatotrope_1;gh+ tshba+;Somatolactotrope_1;Somatolactotrope_2;Thyrotrope
nr5a2-like | LOC101158123 | Lineage | Gonadotrope_LH;Gonadotrope_FSH;Gonadotrope_lhb-low
esr2 | esr2 | Lineage | Gonadotrope_LH;Gonadotrope_FSH;Gonadotrope_lhb-low
gnrhr-like | LOC101167607 | Lineage | Gonadotrope_LH
nr4a2 | nr4a2 | Lineage | Corticotrope
pcsk2 | pcsk2 | Lineage | Melanotrope
pax7 | pax7 | Lineage | Melanotrope
phod1 | LOC101165601 | phod1+ | phod1+ cell
gata2 | gata2 | phod1+ | phod1+ cell
opn5l1c | LOC101163490 | phod1+ | phod1+ cell
lhx3 | lhx3 | lhx3+ NH | pomc+ lhx3+;lhx3+ NH_gli3;lhx3+ NH_cftr-1;lhx3+ NH_cftr-2;IFN-responsive NH
sox2.1 | sox2.1 | lhx3+ NH | pomc+ lhx3+;lhx3+ NH_gli3;lhx3+ NH_cftr-1;lhx3+ NH_cftr-2;IFN-responsive NH
gli3 | gli3 | lhx3+ NH | lhx3+ NH_gli3
cftr | cftr | lhx3+ NH | lhx3+ NH_cftr-1;lhx3+ NH_cftr-2
rsad2 | rsad2 | lhx3+ NH | Lactotrope_IFN;IFN-responsive NH
tshr-like | LOC101170361 | Non-endocrine | Pituicyte-like
ptprc | ptprc | Non-endocrine | Macrophage
slc17a6 | slc17a6 | Non-endocrine | Neuron-like
twist1.1 | twist1.1 | Non-endocrine | Mesenchymal/vascular
")

so <- readRDS(file.path(OUT, "ol_pituitary_multiome_final.rds"))
stopifnot(all(tb$feature %in% rownames(so[["RNAsoup"]])))
x <- GetAssayData(so, assay = "RNAsoup", layer = "counts")[tb$feature, ] > 0
ct <- so$celltype
pct <- sapply(seq_len(nrow(tb)), function(i) {
  cts <- strsplit(tb$marker_of[i], ";")[[1]]; stopifnot(all(cts %in% ct))
  v <- sapply(cts, function(k) round(100 * mean(x[tb$feature[i], ct == k])))
  if (min(v) == max(v)) paste0(v[1], "%") else paste0(min(v), "–", max(v), "%")
})
other <- sapply(seq_len(nrow(tb)), function(i) {
  cts <- strsplit(tb$marker_of[i], ";")[[1]]; paste0(round(100 * mean(x[tb$feature[i], !ct %in% cts])), "%")
})

fa <- read.csv(file.path(OUT, "17b_feature_annotation.csv"))
## RefSeq description (product of the transcripts in the GFF3, matched by GeneID)
GP <- file.path(BASE, "data", "gff", "geneid_product.tsv")
gp <- read.delim(GP, header = FALSE, col.names = c("id", "product"), quote = "")
id <- fa$ncbi_gene_id[match(tb$feature, fa$feature_name)]
desc <- gp$product[match(id, gp$id)]
res <- data.frame(Group = tb$group, Gene = tb$gene, Name_in_dataset = tb$feature, NCBI_Gene_ID = id,
                  Chromosome = fa$chr[match(tb$feature, fa$feature_name)], RefSeq_description = desc,
                  Marker_of = gsub(";", "; ", tb$marker_of), Detected_in_marker_populations = pct,
                  Detected_in_other_nuclei = other)
print(res[, c(2:4, 6, 8, 9)], right = FALSE)
## Write the CSV as UTF-8 with BOM so that Excel reads it correctly
csv_f <- file.path(OUT, "22_table_annotation_markers.csv")
con <- file(csv_f, open = "wb"); writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con); close(con)
suppressWarnings(write.table(res, csv_f, sep = ",", row.names = FALSE, append = TRUE, fileEncoding = "UTF-8", qmethod = "double"))
