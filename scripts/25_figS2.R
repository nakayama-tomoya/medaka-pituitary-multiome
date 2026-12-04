## 25: Supplementary Fig. S2 (label transfer from a published scRNA-seq atlas)
## Reference: Siddique et al. 2021 Sci Data (GSE162787; medaka pituitary scRNA-seq, female and male)
## The label transfer itself is in scripts/06_external_henkel2021.R and 06b_label_transfer_merged.R (Seurat FindTransferAnchors / TransferData)
## (a) WNN UMAP coloured by the transferred labels
## (b) reference cell types (columns) assigned to each population of this dataset (rows; % of nuclei) and distribution of prediction scores
## Input: zenodo_upload/cell_metadata.csv only (the Seurat object is not read)
## Output: one file per panel (without labels), figures/FigS2a.pdf, FigS2b.pdf and PNG previews

BASE <- Sys.getenv("MULTIOME_BASE", ".")
FIG <- file.path(BASE, "figures"); dir.create(FIG, showWarnings = FALSE)
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ggrastr)})

md <- read.csv(file.path(BASE, "zenodo_upload", "cell_metadata.csv"), check.names = FALSE)

## ---- populations of this dataset (order and colours as in Fig. 2) ----
ct <- data.frame(celltype = c(
  "Lactotrope_1", "Lactotrope_2", "Lactotrope_3", "Lactotrope_IFN", "Somatotrope_1", "gh+ tshba+",
  "Somatolactotrope_1", "Somatolactotrope_2", "Thyrotrope",
  "Gonadotrope_LH", "Gonadotrope_FSH", "Gonadotrope_lhb-low",
  "Corticotrope", "Melanotrope",
  "phod1+ cell",
  "pomc+ lhx3+", "lhx3+ NH_gli3", "lhx3+ NH_cftr-1", "lhx3+ NH_cftr-2", "IFN-responsive NH",
  "Pituicyte-like", "Macrophage", "Neuron-like", "Mesenchymal/vascular"),
  group = c(rep("Pit1", 9), rep("SF1", 3), rep("Tpit", 2), "phod1+", rep("lhx3+ NH", 5), rep("Non-endocrine", 4)))
## The R pdf device draws "-" as a minus sign, so displayed labels use a soft hyphen (U+00AD) instead
hy <- function(x) gsub("-", "\u00ad", x, fixed = TRUE)
stopifnot(setequal(ct$celltype, unique(md$celltype)))
grp_lv <- hy(c("Pit1", "SF1", "Tpit", "phod1+", "lhx3+ NH", "Non-endocrine"))
n_ct <- table(md$celltype)
ct$ylab <- sprintf("%s (%d)", hy(ct$celltype), as.integer(n_ct[ct$celltype]))

## ---- reference cell types (order and colours follow the lineages of this dataset) ----
## Reference cell numbers (2,592 female + 3,804 male cells; as in Table 4 of Siddique et al.). One male cell labelled "Lhb-gonadotropes" in the GEO
## metadata was relabelled Lh-gonadotropes before the transfer (scripts/06b_label_transfer_merged.R; transferred labels identical for all nuclei)
ref <- data.frame(type = c("Lactotropes", "Somatotropes", "Somatolactotropes", "Thyrotropes",
                           "Lh-gonadotropes", "Fsh-gonadotropes", "Gonadotrope-like",
                           "Corticotropes", "Melanotropes", "cga-expressing cells",
                           "Uncharacterized", "Macrophages", "Red blood cells"),
                  n = c(589, 179, 53, 115, 1430, 270, 1041, 80, 107, 280, 1292, 30, 930),
                  col = c("#B2182B", "#E08214", "#B8860B", "#8C510A", "#08519C", "#4292C6", "#9ECAE1",
                          "#54278F", "#9E9AC8", "#66A61E", "#8C8C8C", "#80CDC1", "#F781BF"))
stopifnot(all(unique(md$henkel2021_predicted) %in% ref$type))
ref$lab <- hy(sprintf("%s (%s)", ref$type, format(ref$n, big.mark = ",", trim = TRUE)))

## ---- common theme (as in Fig. 1-4) ----
LW <- 0.5 / .pt
th <- theme_classic(base_size = 6, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = LW, colour = "black"), axis.ticks = element_line(linewidth = LW, colour = "black"),
        axis.ticks.length = unit(0.8, "mm"), axis.text = element_text(size = 5.5, colour = "black"),
        axis.title = element_text(size = 6), plot.title = element_text(size = 6.5, face = "plain", hjust = 0.5),
        legend.key.size = unit(2.5, "mm"), legend.text = element_text(size = 5.5), legend.title = element_text(size = 6))

## ---- (a) WNN UMAP (transferred labels) ----
d <- data.frame(x = md$umap.wnn_1, y = md$umap.wnn_2, pred = factor(md$henkel2021_predicted, levels = ref$type))
set.seed(42); d <- d[sample(nrow(d)), ]
r <- max(diff(range(d$x)), diff(range(d$y))) * 1.06 / 2; cx <- mean(range(d$x)); cy <- mean(range(d$y))
n_pred <- table(factor(md$henkel2021_predicted, levels = ref$type))
lab_a <- setNames(hy(sprintf("%s (%s)", ref$type, format(as.integer(n_pred), big.mark = ",", trim = TRUE))), ref$type)
pa <- ggplot(d, aes(x, y, colour = pred)) + rasterise(geom_point(size = 0.3, stroke = 0), dpi = 600) +
  scale_colour_manual(values = setNames(ref$col, ref$type), labels = lab_a, drop = TRUE,
                      name = "Transferred label\n(Siddique et al. 2021)") +
  guides(colour = guide_legend(override.aes = list(size = 1.5), ncol = 1)) +
  coord_equal(xlim = c(cx - r, cx + r), ylim = c(cy - r, cy + r), expand = FALSE) + th +
  ## legend below the UMAP (width kept to that of the UMAP so that it sits next to b)
  theme(legend.position = "bottom", legend.justification = "left", legend.direction = "vertical",
        legend.title.position = "top", legend.key.size = unit(2.2, "mm"), legend.key.spacing.y = unit(0, "mm"),
        legend.box.spacing = unit(1.5, "mm"), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(2, 2, 2, 2)) +
  labs(x = "UMAP 1", y = "UMAP 2")

## ---- (b) population x reference cell type (% of nuclei) and prediction scores ----
tab <- table(factor(md$celltype, levels = ct$celltype), factor(md$henkel2021_predicted, levels = ref$type))
pct <- sweep(tab, 1, rowSums(tab), "/") * 100
hd <- as.data.frame(as.table(pct)); names(hd) <- c("celltype", "type", "pct")
hd$ylab <- factor(ct$ylab[match(hd$celltype, ct$celltype)], levels = rev(ct$ylab))
hd$group <- factor(hy(ct$group[match(hd$celltype, ct$celltype)]), levels = grp_lv)
hd$xlab <- factor(ref$lab[match(hd$type, ref$type)], levels = ref$lab)
hd$txt <- ifelse(hd$pct >= 1, sprintf("%.0f", hd$pct), "")
pb <- ggplot(hd, aes(xlab, ylab, fill = pct)) + geom_tile(colour = "white", linewidth = LW / 2) +
  geom_text(aes(label = txt, colour = pct > 60), size = 4.5 / .pt, family = "Helvetica", show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
  scale_fill_gradientn(colours = c("white", "#FDDBC7", "#EF8A62", "#B2182B", "#67001F"), limits = c(0, 100),
                       breaks = c(0, 50, 100), name = "% of nuclei") +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + th +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1), axis.title.y = element_blank(),
        axis.line = element_blank(), panel.border = element_rect(fill = NA, linewidth = LW, colour = "black"),
        strip.background = element_blank(), strip.text = element_blank(), panel.spacing = unit(0.6, "mm"),
        legend.position = "top", legend.justification = "left", legend.key.width = unit(5, "mm"),
        legend.key.height = unit(1.6, "mm"), legend.title.position = "left", legend.title = element_text(vjust = 1)) +
  labs(x = "Reference cell type (Siddique et al. 2021; number of cells)")

## prediction score (score of the top label of each nucleus)
sd <- data.frame(score = md$henkel2021_prediction_score,
                 ylab = factor(ct$ylab[match(md$celltype, ct$celltype)], levels = rev(ct$ylab)),
                 group = factor(hy(ct$group[match(md$celltype, ct$celltype)]), levels = grp_lv))
med <- aggregate(score ~ ylab + group, sd, median)
pc <- ggplot(sd, aes(score, ylab)) +
  geom_violin(scale = "width", width = 0.85, linewidth = LW / 2, colour = "grey30", fill = "grey85", trim = TRUE) +
  geom_point(data = med, size = 0.5, stroke = 0) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = expansion(mult = 0.04)) + th +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.title.y = element_blank(),
        strip.background = element_blank(), strip.text = element_blank(), panel.spacing = unit(0.6, "mm")) +
  labs(x = "Prediction\nscore")
fig_b <- pb + pc + plot_layout(widths = c(13, 2.6))

## ---- save (one file per panel, without labels) ----
save_panel <- function(p, name, w, h) {
  pdf_f <- file.path(FIG, paste0(name, ".pdf"))
  ggsave(pdf_f, p, width = w, height = h, units = "mm", device = grDevices::pdf, useDingbats = FALSE, encoding = "WinAnsi")
  if (nzchar(Sys.which("pdftoppm"))) {
    system(sprintf("pdftoppm -r 300 -png -singlefile '%s' '%s'", pdf_f, file.path(FIG, name)))
  } else ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 300)
  cat("saved:", pdf_f, "\n")
}
## a and b side by side (183 mm wide in total, 115 mm high); one PDF per panel and a combined PDF for checking
WA <- 63; WB <- 120; H <- 115
save_panel(pa, "FigS2a", WA, H)
save_panel(fig_b, "FigS2b", WB, H)
save_panel(wrap_plots(wrap_elements(full = pa), wrap_elements(full = fig_b), widths = c(WA, WB)), "FigS2_layout", WA + WB, H)

## numbers quoted in the text, for checking
out <- as.data.frame.matrix(round(pct, 1)); out$n_nuclei <- as.integer(rowSums(tab))
out$median_prediction_score <- round(tapply(md$henkel2021_prediction_score, factor(md$celltype, levels = ct$celltype), median), 3)
write.csv(out, file.path(BASE, "results", "25_figS2_label_transfer_pct.csv"))
print(out[, c("n_nuclei", "median_prediction_score")])
