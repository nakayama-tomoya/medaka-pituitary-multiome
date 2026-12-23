## 23: Table 4 of the article (peaks linked to hormone genes)
## Rearranges the columns of zenodo_upload/hormone_gene_CRE_catalog.csv for the article
## Position: distance of the peak centre from the TSS (sign by gene orientation; negative = upstream)
BASE <- Sys.getenv("MULTIOME_BASE", ".")
OUT <- file.path(BASE, "results"); Z <- file.path(BASE, "zenodo_upload")

cat_ <- read.csv(file.path(Z, "hormone_gene_CRE_catalog.csv"))
fa <- read.csv(file.path(Z, "feature_annotation.csv"))
## Gene names used in the text and figures (thyroid-stimulating hormone beta is tshba)
hn <- c(prl = "prl", gh = "gh", sl = "sl", tshba = "tshba", cga = "cga", lhb = "lhb", fshb = "fshb", pomc = "pomc")
stopifnot(all(cat_$hormone %in% names(hn)))
cat_$Gene <- hn[cat_$hormone]
cat_ <- cat_[order(match(cat_$hormone, names(hn)), -cat_$score), ]

pos_lab <- function(x) {   # −188 bp / +3.7 kb / −318.7 kb
  s <- ifelse(x < 0, "−", "+"); a <- abs(x)
  ifelse(a < 1000, paste0(s, a, " bp"), paste0(s, formatC(a / 1000, format = "f", digits = 1), " kb"))
}
p <- do.call(rbind, strsplit(cat_$peak, "-"))
res <- data.frame(
  Gene = cat_$Gene,
  Name_in_dataset = cat_$gene,
  NCBI_Gene_ID = fa$ncbi_gene_id[match(cat_$gene, fa$feature_name)],
  Peak = sprintf("%s:%s-%s", p[, 1], format(as.integer(p[, 2]), big.mark = ",", trim = TRUE), format(as.integer(p[, 3]), big.mark = ",", trim = TRUE)),
  Position_rel_TSS = pos_lab(cat_$pos_rel_TSS_stranded),
  Position_rel_TSS_bp = cat_$pos_rel_TSS_stranded,
  Link_score = sprintf("%.3f", cat_$score),
  P_value = formatC(cat_$pvalue, format = "e", digits = 1),
  Most_accessible_population = cat_$top_celltype,
  Tau = sprintf("%.2f", cat_$tau_specificity))
print(res[, c(1, 5, 7, 8, 9, 10)], right = FALSE)

## UTF-8 with BOM for Excel
f <- file.path(OUT, "23_table4_hormone_CRE.csv")
con <- file(f, open = "wb"); writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con); close(con)
suppressWarnings(write.table(res, f, sep = ",", row.names = FALSE, append = TRUE, fileEncoding = "UTF-8", qmethod = "double"))
