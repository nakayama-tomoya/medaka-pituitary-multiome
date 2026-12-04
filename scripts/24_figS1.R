## 24: Supplementary Fig. S1 (QC metrics per population)
## Violin plots of the QC metrics and the WNN RNA modality weight of the 6,357 nuclei in each of the 24 populations
## ATAC metrics are counted in the MACS3 peaks (75,140) used downstream
## Input: zenodo_upload/cell_metadata.csv only (the Seurat object is not read)
## Output: figures/FigS1.pdf (183 x 125 mm) and a PNG preview

BASE <- Sys.getenv("MULTIOME_BASE", ".")
FIG <- file.path(BASE, "figures"); dir.create(FIG, showWarnings = FALSE)
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})

md <- read.csv(file.path(BASE, "zenodo_upload", "cell_metadata.csv"), check.names = FALSE)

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
grp_lv <- hy(c("Pit1", "SF1", "Tpit", "phod1+", "lhx3+ NH", "Non-endocrine"))
n_ct <- table(md$celltype)
ct$ylab <- sprintf("%s (%d)", hy(ct$celltype), as.integer(n_ct[ct$celltype]))   # population name (number of nuclei)
pal <- setNames(ct$col, ct$ylab)
md$ylab <- factor(ct$ylab[match(md$celltype, ct$celltype)], levels = rev(ct$ylab))
md$group <- factor(hy(ct$group[match(md$celltype, ct$celltype)]), levels = grp_lv)

## ---- common theme (as in Fig. 1-4) ----
LW <- 0.5 / .pt
th <- theme_classic(base_size = 6, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = LW, colour = "black"), axis.ticks = element_line(linewidth = LW, colour = "black"),
        axis.ticks.length = unit(0.8, "mm"), axis.text = element_text(size = 5.5, colour = "black"),
        axis.title = element_text(size = 6), plot.title = element_text(size = 6, face = "plain", hjust = 0.5),
        strip.background = element_blank(), strip.text = element_blank(), panel.spacing = unit(0.6, "mm"),
        plot.margin = margin(2, 2, 2, 2))

## ---- metrics ----
met <- list(
  list(v = "nCount_RNA", t = "RNA UMIs", log = TRUE),
  list(v = "nFeature_RNA", t = "Genes detected", log = TRUE),
  list(v = "fragments_in_macs3_peaks", t = "ATAC fragments\nin peaks", log = TRUE),
  list(v = "FRiP_macs3", t = "Fraction of fragments\nin peaks", log = FALSE, lim = c(0, 1), br = c(0, 0.5, 1)),
  list(v = "TSS_enrichment", t = "TSS enrichment", log = FALSE, lim = c(0, 12), br = c(0, 5, 10)),
  list(v = "nucleosome_signal", t = "Nucleosome signal", log = FALSE, lim = c(0, 2), br = c(0, 1, 2)),
  list(v = "wnn_weight_rna", t = "RNA modality\nweight (WNN)", log = FALSE, lim = c(0, 1), br = c(0, 0.5, 1)))

vplot <- function(m, first = FALSE) {
  d <- md[, c("ylab", "group")]; d$x <- md[[m$v]]
  if (!is.null(m$lim)) d$x <- pmin(pmax(d$x, m$lim[1]), m$lim[2])   # values outside the range are moved to the ends (keeps the shape of the violins)
  med <- aggregate(x ~ ylab + group, d, median)
  p <- ggplot(d, aes(x, ylab, fill = ylab)) +
    geom_violin(scale = "width", width = 0.85, linewidth = LW / 2, colour = "grey30", trim = TRUE) +
    geom_point(data = med, aes(x, ylab), inherit.aes = FALSE, size = 0.5, stroke = 0, colour = "black") +
    scale_fill_manual(values = pal, guide = "none") +
    facet_grid(group ~ ., scales = "free_y", space = "free_y") + th +
    labs(x = NULL, y = NULL, title = hy(m$t))
  p <- if (m$log) p + scale_x_log10(breaks = 10^(1:5), labels = parse(text = paste0("10^", 1:5)))
  else p + scale_x_continuous(limits = m$lim, breaks = m$br, expand = expansion(mult = 0.04))
  if (!first) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  p
}
fig <- wrap_plots(lapply(seq_along(met), function(i) vplot(met[[i]], first = (i == 1))), nrow = 1,
                  widths = c(1, 1, 1, 0.8, 0.8, 0.8, 0.8))

## ---- save ----
pdf_f <- file.path(FIG, "FigS1.pdf")
ggsave(pdf_f, fig, width = 183, height = 125, units = "mm", device = grDevices::pdf, useDingbats = FALSE)
if (nzchar(Sys.which("pdftoppm"))) {
  system(sprintf("pdftoppm -r 300 -png -singlefile '%s' '%s'", pdf_f, file.path(FIG, "FigS1")))
} else ggsave(file.path(FIG, "FigS1.png"), fig, width = 183, height = 125, units = "mm", dpi = 300)

## Medians per population, for the text
vv <- sapply(met, `[[`, "v")
tab <- aggregate(md[, vv], list(celltype = md$celltype), median)
tab <- tab[match(ct$celltype, tab$celltype), ]; tab$n_nuclei <- as.integer(n_ct[tab$celltype])
write.csv(tab, file.path(BASE, "results", "24_figS1_qc_median_by_celltype.csv"), row.names = FALSE)
print(format(tab, digits = 3), row.names = FALSE)
