## 18: Figure 2 (cell populations): (a) RNA-only / (b) ATAC-only UMAP, (c) WNN UMAP, (d) dot plot of marker genes, (e) nuclei per population
## Output: figures/Fig2.pdf (183 mm wide, vector; points rasterised), figures/Fig2.png (preview)
source("scripts/00_config.R")
suppressPackageStartupMessages({library(patchwork); library(ggrastr); library(ggrepel)})
FIG <- file.path(BASE, "figures"); dir.create(FIG, showWarnings = FALSE)
so <- readRDS(file.path(OUT, "ol_pituitary_multiome_final.rds"))
md <- so@meta.data

## ---- order, numbers and colours of the populations (one colour family per lineage) ----
ct <- data.frame(celltype = c(
  "Lactotrope_1", "Lactotrope_2", "Lactotrope_3", "Lactotrope_IFN", "Somatotrope_1", "gh+ tshba+",
  "Somatolactotrope_1", "Somatolactotrope_2", "Thyrotrope",
  "Gonadotrope_LH", "Gonadotrope_FSH", "Gonadotrope_lhb-low",
  "Corticotrope", "Melanotrope",
  "phod1+ cell",
  "pomc+ lhx3+", "lhx3+ NH_gli3", "lhx3+ NH_cftr-1", "lhx3+ NH_cftr-2", "IFN-responsive NH",
  "Pituicyte-like", "Macrophage", "Neuron-like", "Mesenchymal/vascular"),
  group = c(rep("Pit1", 9), rep("SF1", 3), rep("Tpit", 2), "phod1+", rep("lhx3+ NH", 5), rep("Non-endocrine", 4)),
  col = c("#B2182B", "#D6604D", "#F4A582", "#E7298A",          # lactotropes
          "#E08214", "#FDB863",                                 # somatotrope, gh+ tshba+
          "#B8860B", "#E6C35C",                                 # somatolactotropes
          "#8C510A",                                            # thyrotrope
          "#08519C", "#4292C6", "#9ECAE1",                      # gonadotropes
          "#54278F", "#9E9AC8",                                 # Tpit
          "#66A61E",                                            # phod1+
          "#4D4D4D", "#6B6B6B", "#8C8C8C", "#ADADAD", "#C9C9C9", # lhx3+ NH
          "#35978F", "#80CDC1", "#01665E", "#A6761D"))          # non-endocrine
## The R pdf device draws "-" as a minus sign, so displayed labels use a soft hyphen (U+00AD) instead
hy <- function(x) gsub("-", "\u00ad", x, fixed = TRUE)
ct$id <- seq_len(nrow(ct)); ct$label <- hy(ct$celltype); ct$group <- hy(ct$group)
stopifnot(setequal(ct$celltype, unique(md$celltype)))
pal <- setNames(ct$col, ct$celltype)
ct$n <- as.integer(table(md$celltype)[ct$celltype])
grp_lv <- hy(c("Pit1", "SF1", "Tpit", "phod1+", "lhx3+ NH", "Non-endocrine"))

## ---- common theme (Nature style: text 5-7 pt) ----
LW <- 0.5 / .pt   # all line widths 0.5 pt
th <- theme_classic(base_size = 6, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = LW, colour = "black"), axis.ticks = element_line(linewidth = LW, colour = "black"),
        axis.ticks.length = unit(0.8, "mm"), axis.text = element_text(size = 5.5, colour = "black"),
        plot.title = element_text(size = 7, face = "plain", hjust = 0.5), plot.tag = element_text(size = 8, face = "bold"),
        legend.key.size = unit(2.5, "mm"), legend.text = element_text(size = 5.5), legend.title = element_text(size = 6))

umap_df <- function(red) {
  e <- Embeddings(so, red)[, 1:2]; d <- data.frame(x = e[, 1], y = e[, 2], celltype = md$celltype)
  d$celltype <- factor(d$celltype, levels = ct$celltype)
  set.seed(42); d[sample(nrow(d)), ]   # random drawing order of points (the same every time)
}
umap_plot <- function(red, title, labels = FALSE, pt = 0.25) {
  d <- umap_df(red)
  ## square coordinate range (same width on both axes)
  r <- max(diff(range(d$x)), diff(range(d$y))) * 1.06 / 2
  cx <- mean(range(d$x)); cy <- mean(range(d$y))
  p <- ggplot(d, aes(x, y, colour = celltype)) + rasterise(geom_point(size = pt, stroke = 0), dpi = 600) +
    scale_colour_manual(values = pal, guide = "none") +
    coord_equal(xlim = c(cx - r, cx + r), ylim = c(cy - r, cy + r), expand = FALSE) + th +
    theme(axis.title = element_text(size = 6)) +
    labs(x = "UMAP 1", y = "UMAP 2", title = title)
  if (labels) {
    cen <- aggregate(cbind(x, y) ~ celltype, d, median)
    ## To keep labels off the points, (subsampled) nuclei are passed as empty labels that repel them
    set.seed(1); bg <- d[sample(nrow(d), 2500), ]; bg$lab <- ""
    cen$lab <- hy(as.character(cen$celltype))
    ld <- rbind(cen[, c("x", "y", "lab")], bg[, c("x", "y", "lab")])
    p <- p + geom_text_repel(data = ld, aes(x, y, label = lab), inherit.aes = FALSE, colour = "black", size = 2.0,
                             family = "Helvetica", min.segment.length = 0, segment.size = LW, segment.colour = "grey40",
                             box.padding = 0.3, point.padding = 0.05, point.size = 0.4, force = 3, force_pull = 0.5,
                             max.overlaps = Inf, max.time = 600, max.iter = 2e4, seed = 3,   # stop after a fixed number of iterations (same layout regardless of computer speed)
                             bg.color = "white", bg.r = 0.12)
  }
  p
}

## ---- (a) RNA only, (b) ATAC only, (c) WNN (population names written on the plot) ----
pa <- umap_plot("umap.rna", "RNA only")
pb_umap <- umap_plot("umap.atac", "ATAC only")
pc_umap <- umap_plot("umap.wnn", "WNN (RNA + ATAC)", labels = TRUE, pt = 0.4)

## ---- (d) dot plot ----
genes <- data.frame(
  feature = c("LOC101172582", "LOC101171460", "LOC100049402", "LOC101171658", "cga", "lhb", "fshb", "pomc",
              "pou1f1", "LOC101158123", "esr2", "nr4a2", "pax7",
              "LOC101165601", "gata2",
              "lhx3", "sox2.1", "gli3", "cftr", "rsad2",
              "LOC101170361", "ptprc", "slc17a6", "twist1.1"),
  label = c("prl", "gh", "sl", "tshba", "cga", "lhb", "fshb", "pomc",
            "pou1f1", "nr5a2-like", "esr2", "nr4a2", "pax7",
            "phod1", "gata2",
            "lhx3", "sox2.1", "gli3", "cftr", "rsad2",
            "tshr-like", "ptprc", "slc17a6", "twist1.1"),
  gset = c(rep("Hormones", 8), rep("Lineage", 5), rep("phod1+", 2), rep("lhx3+ NH", 5), rep("Non-endocrine", 4)))
stopifnot(all(genes$feature %in% rownames(so[["RNAsoup"]])))
genes$label <- hy(genes$label); genes$gset <- hy(genes$gset)
DefaultAssay(so) <- "RNAsoup"
so <- NormalizeData(so, verbose = FALSE)
x <- GetAssayData(so, assay = "RNAsoup", layer = "data")[genes$feature, ]
cells <- split(colnames(so), factor(md$celltype, levels = ct$celltype))
avg <- sapply(cells, function(cc) Matrix::rowMeans(expm1(x[, cc, drop = FALSE])))
pct <- sapply(cells, function(cc) Matrix::rowMeans(x[, cc, drop = FALSE] > 0) * 100)
sc <- t(scale(t(log1p(avg)))); sc[sc > 2.5] <- 2.5; sc[sc < -1.5] <- -1.5
dd <- data.frame(feature = rep(genes$feature, ncol(avg)), celltype = rep(colnames(avg), each = nrow(avg)),
                 z = as.vector(sc), pct = as.vector(pct))
dd$gene <- factor(genes$label[match(dd$feature, genes$feature)], levels = genes$label)
dd$gset <- factor(genes$gset[match(dd$feature, genes$feature)], levels = unique(genes$gset))
dd$celltype <- factor(dd$celltype, levels = rev(ct$celltype))
dd$group <- factor(ct$group[match(dd$celltype, ct$celltype)], levels = grp_lv)
dd$ylab <- factor(ct$label[match(dd$celltype, ct$celltype)], levels = rev(ct$label))
pb <- ggplot(subset(dd, pct > 0), aes(gene, ylab)) +
  geom_point(aes(size = pct, colour = z), stroke = 0) +
  scale_size_area(max_size = 2.6, breaks = c(25, 50, 75, 100), limits = c(0, 100), name = "% nuclei") +
  scale_colour_gradientn(colours = c("#F7F7F7", "#FDDBC7", "#EF8A62", "#B2182B", "#67001F"), limits = c(-1.5, 2.5),
                         name = "Scaled\nexpression") +
  facet_grid(group ~ gset, scales = "free", space = "free") + th +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1, face = "italic", size = 5.5),
        axis.text.y = element_text(size = 5.5, colour = "black"), axis.title = element_blank(),
        strip.background = element_blank(), strip.text.x = element_text(size = 5.5), strip.text.y = element_blank(),
        panel.spacing = unit(0.6, "mm"), panel.border = element_rect(fill = NA, linewidth = LW, colour = "black"),
        axis.line = element_blank(), legend.position = "right", legend.box.spacing = unit(1, "mm"))

## ---- (e) number of nuclei ----
cdf <- ct; cdf$celltype <- factor(cdf$celltype, levels = rev(ct$celltype)); cdf$group <- factor(cdf$group, levels = grp_lv)
pc <- ggplot(cdf, aes(n, celltype, fill = celltype)) + geom_col(width = 0.75) +
  geom_text(aes(label = format(n, big.mark = ",")), hjust = -0.15, size = 1.8, family = "Helvetica") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.28)), breaks = c(0, 500, 1000), position = "top") +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") + th +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.title.y = element_blank(),
        strip.background = element_blank(), strip.text.y = element_text(angle = 0, hjust = 0, size = 5.5),
        panel.spacing = unit(0.6, "mm")) + labs(x = "Nuclei")

## ---- assembly (183 mm wide; RNA / ATAC on the left, a large WNN on the right) ----
top <- (pa / pb_umap) | pc_umap
top <- top + plot_layout(widths = c(1, 2))
bottom <- pb + pc + plot_layout(widths = c(4.2, 0.9))
fig <- wrap_plots(top, bottom, ncol = 1, heights = c(1.12, 1)) +
  plot_annotation(tag_levels = list(c("a", "b", "c", "d", "e")))
ggsave(file.path(FIG, "Fig2.pdf"), fig, width = 183, height = 215, units = "mm", device = grDevices::pdf, useDingbats = FALSE)
system(sprintf("pdftoppm -r 300 -png -singlefile %s %s", file.path(FIG, "Fig2.pdf"), file.path(FIG, "Fig2")))
cat("saved\n")
