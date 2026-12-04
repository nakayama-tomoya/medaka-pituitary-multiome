## 05f: combine peak-gene links (first set of 4,228 genes + all remaining detected genes) and summarise
source("scripts/00_config.R")
a <- do.call(rbind, lapply(list.files(file.path(OUT, "linkpeaks_chunks"), pattern = "csv$", full.names = TRUE), read.csv))
a$gene_set <- "first_set"
b <- do.call(rbind, lapply(list.files(file.path(OUT, "linkpeaks_chunks_all"), pattern = "csv$", full.names = TRUE), read.csv))
b$gene_set <- "remaining"
lk <- rbind(a, b)
lk <- lk[!duplicated(paste(lk$gene, lk$peak)), ]
write.csv(lk, file.path(OUT, "05b_peak_gene_links_allgenes.csv"), row.names = FALSE)
d <- abs(lk$end - lk$start)
s <- data.frame(metric = c("genes tested (detected in >=2% of nuclei)", "links", "positive links", "genes with >=1 link", "linked peaks",
                           "median links per linked gene", "median peak-TSS distance (bp)", "links within 10 kb (%)"),
                value = c(11180, nrow(lk), sum(lk$score > 0), length(unique(lk$gene)), length(unique(lk$peak)),
                          median(table(lk$gene)), median(d), round(100 * mean(d <= 1e4), 1)))
print(s); print(table(lk$gene_set))
write.csv(s, file.path(OUT, "05f_link_summary_allgenes.csv"), row.names = FALSE)
