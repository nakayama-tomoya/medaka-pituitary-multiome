## 19: Figure 3 (transcription factor motif activity)
## (a) mean chromVAR deviation z-score per population for motifs of known regulators (heat map)
## (b) z-scores of representative motifs on the WNN UMAP
## Output: one file per panel (without the a, b labels)
##     figures/Fig3a.pdf (heat map, 183 x 100 mm), figures/Fig3b.pdf (UMAP, 183 x 90 mm) and PNG previews
##     vector graphics (points rasterised), font Helvetica
## Run from the repository root; set MULTIOME_BASE to use another project folder

## ---- paths ----
BASE <- Sys.getenv("MULTIOME_BASE", ".")
OUT <- file.path(BASE, "results"); FIG <- file.path(BASE, "figures"); dir.create(FIG, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(ggplot2); library(patchwork); library(ggrastr); library(Matrix)
})
so <- readRDS(file.path(OUT, "ol_pituitary_multiome_final.rds"))
md <- so@meta.data

## ---- order and colours of the populations (as in Fig. 2) ----
ct <- data.frame(celltype = c(
  "Lactotrope_1", "Lactotrope_2", "Lactotrope_3", "Lactotrope_IFN", "Somatotrope_1", "gh+ tshba+",
  "Somatolactotrope_1", "Somatolactotrope_2", "Thyrotrope",
  "Gonadotrope_LH", "Gonadotrope_FSH", "Gonadotrope_lhb-low",
  "Corticotrope", "Melanotrope",
  "phod1+ cell",
  "pomc+ lhx3+", "lhx3+ NH_gli3", "lhx3+ NH_cftr-1", "lhx3+ NH_cftr-2", "IFN-responsive NH",
  "Pituicyte-like", "Macrophage", "Neuron-like", "Mesenchymal/vascular"),
  group = c(rep("Pit1", 9), rep("SF1", 3), rep("Tpit", 2), "phod1+", rep("lhx3+ NH", 5), rep("Non-endocrine", 4)),
  col = c("#B2182B", "#D6604D", "#F4A582", "#E7298A", "#E08214", "#FDB863", "#B8860B", "#E6C35C", "#8C510A",
          "#08519C", "#4292C6", "#9ECAE1", "#54278F", "#9E9AC8", "#66A61E",
          "#4D4D4D", "#6B6B6B", "#8C8C8C", "#ADADAD", "#C9C9C9", "#35978F", "#80CDC1", "#01665E", "#A6761D"))
## The R pdf device draws "-" as a minus sign, so displayed labels use a soft hyphen (U+00AD) instead
hy <- function(x) gsub("-", "\u00ad", x, fixed = TRUE)
stopifnot(setequal(ct$celltype, unique(md$celltype)))
pal <- setNames(ct$col, ct$celltype)
grp_lv <- c("Pit1", "SF1", "Tpit", "phod1+", "lhx3+ NH", "Non-endocrine")

## ---- common theme (as in Fig. 2) ----
LW <- 0.5 / .pt
th <- theme_classic(base_size = 6, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = LW, colour = "black"), axis.ticks = element_line(linewidth = LW, colour = "black"),
        axis.ticks.length = unit(0.8, "mm"), axis.text = element_text(size = 5.5, colour = "black"),
        plot.title = element_text(size = 6.5, face = "plain", hjust = 0.5), plot.tag = element_text(size = 8, face = "bold"),
        legend.key.size = unit(2.5, "mm"), legend.text = element_text(size = 5.5), legend.title = element_text(size = 6))

## ---- motifs shown (columns), ordered by the expected cell type ----
mot <- data.frame(
  motif = c("POU1F1", "RFX2",                      # Pit1 lineage
            "NR5A1", "Nr5A2", "ESR1", "ESRRB",      # gonadotropes
            "TBX19", "NR4A1",                       # Tpit lineage (NR4A1: corticotropes)
            "GATA2", "NEUROD1",                     # phod1+
            "SOX2", "Sox3", "TEAD1",                # lhx3+ NH
            "NKX2-4",                               # pituicyte-like
            "SPIB",                                 # macrophages
            "STAT1::STAT2", "IRF9"),                # IFN response
  set = c(rep("Pit1", 2), rep("SF1", 4), rep("Tpit", 2), rep("phod1+", 2), rep("lhx3+ NH", 3),
          rep("Non-endocrine / IFN", 4)))
mot$label <- hy(toupper(mot$motif))
stopifnot(all(mot$motif %in% rownames(so[["chromvar"]])))

## ---- (a) heat map ----
z <- GetAssayData(so, assay = "chromvar", layer = "data")[mot$motif, ]
cells <- split(colnames(so), factor(md$celltype, levels = ct$celltype))
mz <- sapply(cells, function(cc) rowMeans(z[, cc, drop = FALSE]))
hd <- data.frame(motif = rep(mot$motif, ncol(mz)), celltype = rep(colnames(mz), each = nrow(mz)), z = as.vector(mz))
hd$label <- factor(mot$label[match(hd$motif, mot$motif)], levels = mot$label)
hd$set <- factor(hy(mot$set[match(hd$motif, mot$motif)]), levels = hy(unique(mot$set)))
hd$ylab <- factor(hy(hd$celltype), levels = rev(hy(ct$celltype)))
hd$group <- factor(hy(ct$group[match(hd$celltype, ct$celltype)]), levels = hy(grp_lv))
## For each motif (column), the mean z-scores of the 24 populations are standardised across populations (shows where it is specifically high)
SL <- 2.5
sm <- t(scale(t(mz))); sm[sm > SL] <- SL; sm[sm < -SL] <- -SL
hd$zc <- as.vector(sm)
pa <- ggplot(hd, aes(label, ylab, fill = zc)) + geom_tile(colour = "white", linewidth = LW / 2) +
  scale_fill_gradientn(colours = c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"), limits = c(-SL, SL),
                       breaks = c(-2, 0, 2), name = "Scaled\nmean\nz-score") +
  facet_grid(group ~ set, scales = "free", space = "free") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + th +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1, size = 5.5), axis.title = element_blank(),
        axis.line = element_blank(), panel.border = element_rect(fill = NA, linewidth = LW, colour = "black"),
        strip.background = element_blank(), strip.text.x = element_text(size = 5.5), strip.text.y = element_text(angle = 0, hjust = 0, size = 5.5),
        panel.spacing = unit(0.6, "mm"), legend.position = "right", legend.box.spacing = unit(1, "mm"))
## cell-type colours to the left of the rows
cd <- data.frame(ylab = factor(hy(ct$celltype), levels = rev(hy(ct$celltype))), celltype = ct$celltype,
                 group = factor(hy(ct$group), levels = hy(grp_lv)))
pa_col <- ggplot(cd, aes(x = 1, y = ylab, fill = celltype)) + geom_tile(width = 1) +
  scale_fill_manual(values = pal, guide = "none") + facet_grid(group ~ ., scales = "free", space = "free") +
  scale_x_continuous(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + theme_void() +
  theme(strip.text = element_blank(), panel.spacing = unit(0.6, "mm"))

## ---- (b) motif activity on the WNN UMAP ----
show <- c("Nr5A2", "ESR1", "TBX19", "NR4A1", "GATA2", "SOX2", "NKX2-4", "SPIB")
e <- Embeddings(so, "umap.wnn")[, 1:2]
r <- max(diff(range(e[, 1])), diff(range(e[, 2]))) * 1.06 / 2; cx <- mean(range(e[, 1])); cy <- mean(range(e[, 2]))
ZL <- 3   # colour limits in (b) (chromVAR z-score of each nucleus)
fplot <- function(m, legend = FALSE, xt = FALSE, yt = FALSE) {
  d <- data.frame(x = e[, 1], y = e[, 2], z = pmax(pmin(z[m, ], ZL), -ZL))
  set.seed(42); d <- d[sample(nrow(d)), ]   # random drawing order (sorting by value would emphasise only the high nuclei)
  ggplot(d, aes(x, y, colour = z)) + rasterise(geom_point(size = 0.35, stroke = 0), dpi = 600) +
    scale_colour_gradientn(colours = c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"), limits = c(-ZL, ZL),
                           breaks = c(-3, 0, 3), name = "chromVAR\nz-score", guide = if (legend) "colourbar" else "none") +
    coord_equal(xlim = c(cx - r, cx + r), ylim = c(cy - r, cy + r), expand = FALSE) + th +
    theme(plot.margin = margin(4, 2, 1, 2),
          axis.title.x = if (xt) element_text(size = 6) else element_blank(),   # axis titles only on the bottom row and left column
          axis.title.y = if (yt) element_text(size = 6) else element_blank()) +
    labs(title = hy(toupper(m)), x = "UMAP 1", y = "UMAP 2")
}
np <- length(show); nc <- 4
pb <- wrap_plots(lapply(seq_len(np), function(i)
  fplot(show[i], legend = (i == np), xt = (i > np - nc), yt = ((i - 1) %% nc == 0))), nrow = 2, guides = "collect")

## ---- save (one file per panel, without labels) ----
save_panel <- function(p, name, w, h) {
  pdf_f <- file.path(FIG, paste0(name, ".pdf"))
  ggsave(pdf_f, p, width = w, height = h, units = "mm", device = grDevices::pdf, useDingbats = FALSE)
  ## PNG preview (converted from the PDF with pdftoppm if available; otherwise drawn by R)
  if (nzchar(Sys.which("pdftoppm"))) {
    system(sprintf("pdftoppm -r 300 -png -singlefile '%s' '%s'", pdf_f, file.path(FIG, name)))
  } else ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 300)
  cat("saved:", pdf_f, "\n")
}
fig_a <- pa_col + pa + plot_layout(widths = c(0.012, 1))
save_panel(fig_a, "Fig3a", 183, 100)
save_panel(pb, "Fig3b", 183, 90)
