## 21: Figure 1 (data acquisition and quality control)
## (a) workflow of the experiment and analysis (simple vector draft, finished in Illustrator)
## (b) number of nuclei kept at each QC step (8,093 -> 7,813 -> 6,988 -> 6,357)
## (c) distributions of per-nucleus QC metrics and thresholds (8,093 nuclei called by Cell Ranger ARC; grey = all, colour = the 6,357 nuclei kept)
## (d) RNA UMIs vs ATAC fragments (in peaks), coloured by the reason for exclusion
## Output: one file per panel (without labels), figures/Fig1a.pdf, Fig1b.pdf, Fig1c.pdf, Fig1d.pdf and PNG previews
## Run from the repository root; set MULTIOME_BASE to use another project folder

## ---- paths ----
BASE <- Sys.getenv("MULTIOME_BASE", ".")
OUT <- file.path(BASE, "results"); FIG <- file.path(BASE, "figures"); dir.create(FIG, showWarnings = FALSE)

suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ggrastr)})

## ---- QC metrics (all 8,093 nuclei) and the decision at each step ----
qc <- read.csv(file.path(OUT, "01_qc_metrics_per_cell.csv"), row.names = 1)
st_f <- file.path(OUT, "21_fig1_qc_status.csv")
if (!file.exists(st_f)) {   # first run only: take the doublet calls from the object after RNA QC and save them
  suppressPackageStartupMessages(library(Seurat))
  m2 <- readRDS(file.path(OUT, "02b_so_rnaqc.rds"))@meta.data
  write.csv(data.frame(barcode = rownames(m2), dbl_rna = m2$dbl_rna, dbl_rna_score = m2$dbl_rna_score),
            st_f, row.names = FALSE)
}
st <- read.csv(st_f)
## Thresholds (as in scripts/02b_rna_qc_doublets.R and 03a_filter_soupx.R)
TH <- list(umi = c(500, 10000), gene = 300, cx = 0.8, frag = 200, tss = 2, nuc = 2, mito = 0.3)
qc$rna_ok <- with(qc, nCount_RNA >= TH$umi[1] & nCount_RNA <= TH$umi[2] & nFeature_RNA >= TH$gene & log10GenesPerUMI > TH$cx)
qc$dbl <- st$dbl_rna[match(rownames(qc), st$barcode)]
qc$atac_ok <- with(qc, nCount_ATAC >= TH$frag & TSS.enrichment >= TH$tss & atac_mito_frac <= TH$mito & nucleosome_signal < TH$nuc)
qc$status <- ifelse(!qc$rna_ok, "RNA QC", ifelse(qc$dbl == "doublet", "Doublet", ifelse(!qc$atac_ok, "ATAC QC", "Retained")))
n_step <- c(nrow(qc), sum(qc$rna_ok), sum(qc$rna_ok & qc$dbl == "singlet"), sum(qc$status == "Retained"))
print(n_step); stopifnot(all(n_step == c(8093, 7813, 6988, 6357)))   # check against 03_cell_filtering_summary.csv

## The R pdf device draws "-" as a minus sign, so displayed labels use a soft hyphen (U+00AD) instead
hy <- function(x) gsub("-", "\u00ad", x, fixed = TRUE)

## ---- common theme (as in Fig. 2-4) ----
LW <- 0.5 / .pt
th <- theme_classic(base_size = 6, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = LW, colour = "black"), axis.ticks = element_line(linewidth = LW, colour = "black"),
        axis.ticks.length = unit(0.8, "mm"), axis.text = element_text(size = 5.5, colour = "black"),
        axis.title = element_text(size = 6), plot.title = element_text(size = 6.5, face = "plain", hjust = 0.5),
        legend.key.size = unit(2.5, "mm"), legend.text = element_text(size = 5.5), legend.title = element_text(size = 6))
COL_KEEP <- "#2166AC"; COL_ALL <- "grey80"
COL_ST <- c("Retained" = COL_KEEP, "RNA QC" = "#E08214", "Doublet" = "#B2182B", "ATAC QC" = "#66A61E")

## ---- (a) workflow (boxes and arrows only; text kept as text so that it can be edited in Illustrator) ----
fl <- data.frame(
  y = 9:1,
  head = c("Animals", "Nuclei", "Libraries", "Sequencing", "Pre-processing", "Quality control",
           "Normalization", "Integration", "Regulatory\nanalyses"),
  body = c("30 sexually mature female medaka, long day (16L:8D), 26 °C;\npituitaries pooled at ZT3.5–4.3",
           "Nuclei isolation; 10,750 nuclei loaded (target 7,000)",
           "10x Chromium Single Cell Multiome ATAC + Gene Expression",
           "Gene expression and ATAC libraries (DDBJ DRA015355)",
           "Cell Ranger ARC 2.0.2, ASM223467v1 (NCBI RefSeq);\n8,093 nuclei",
           "RNA QC, doublet removal (scDblFinder), ATAC QC;\n6,357 nuclei",
           "SoupX (ambient RNA), SCTransform;\nMACS3 peaks (75,140), TF-IDF/LSI",
           "Weighted nearest neighbours (RNA + ATAC); 24 populations",
           "chromVAR (JASPAR2024), differential accessibility,\npeak–gene links"))
fl$body <- hy(fl$body); fl$head <- hy(fl$head)
BW <- 10; BH <- 0.78
pa <- ggplot(fl) +
  geom_rect(aes(xmin = 0, xmax = BW, ymin = y - BH / 2, ymax = y + BH / 2), fill = "white", colour = "black", linewidth = LW) +
  geom_segment(data = fl[-nrow(fl), ], aes(x = BW / 2, xend = BW / 2, y = y - BH / 2, yend = y - 1 + BH / 2 + 0.02),
               linewidth = LW, arrow = arrow(length = unit(1, "mm"), type = "closed")) +
  geom_text(aes(x = 0.25, y = y, label = head), hjust = 0, size = 6 / .pt, family = "Helvetica", fontface = "bold", lineheight = 0.9) +
  geom_text(aes(x = 2.55, y = y, label = body), hjust = 0, size = 5.5 / .pt, family = "Helvetica", lineheight = 0.9) +
  scale_x_continuous(limits = c(0, BW), expand = c(0, 0.05)) + scale_y_continuous(limits = c(0.5, 9.5), expand = c(0, 0)) +
  theme_void(base_family = "Helvetica")

## ---- (b) nuclei kept at each step ----
sd <- data.frame(step = c("Cell Ranger ARC", "RNA QC", "Doublet removal", "ATAC QC"), n = n_step)
sd$removed <- c(NA, -diff(sd$n))
sd$step <- factor(sd$step, levels = rev(sd$step))
sd$lab <- ifelse(is.na(sd$removed), format(sd$n, big.mark = ","),
                 sprintf("%s (%s removed)", format(sd$n, big.mark = ","), format(sd$removed, big.mark = ",")))
pb <- ggplot(sd, aes(n, step)) + geom_col(width = 0.65, fill = c(COL_ALL, "grey65", "grey50", COL_KEEP)[4:1][as.integer(sd$step)]) +
  geom_text(aes(label = lab), hjust = -0.08, size = 5.5 / .pt, family = "Helvetica") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.45)), breaks = seq(0, 8000, 2000), labels = scales::comma) +
  th + theme(axis.title.y = element_blank()) + labs(x = "Nuclei")

## ---- (c) distributions of QC metrics (grey = all nuclei, blue = nuclei kept, dashed = threshold) ----
met <- list(
  list(v = "nCount_RNA", t = "RNA UMIs\n", log = TRUE, th = TH$umi),
  list(v = "nFeature_RNA", t = "Genes detected\n", log = TRUE, th = TH$gene),
  list(v = "log10GenesPerUMI", t = "Complexity\n(log10 genes / log10 UMIs)", log = FALSE, th = TH$cx),
  list(v = "nCount_ATAC", t = "ATAC fragments\nin peaks", log = TRUE, th = TH$frag),
  list(v = "TSS.enrichment", t = "TSS enrichment\n", log = FALSE, th = TH$tss),
  list(v = "nucleosome_signal", t = "Nucleosome signal\n", log = FALSE, th = TH$nuc),
  list(v = "atac_mito_frac", t = "Mitochondrial fraction\n(ATAC)", log = FALSE, th = TH$mito))
## Display range: upper limit near the 99.5th percentile so that outliers do not stretch the axis (nuclei outside go to the end bins)
XL <- list(log10GenesPerUMI = c(0.6, 1), TSS.enrichment = c(0, 10), nucleosome_signal = c(0, 3), atac_mito_frac = c(0, 0.6))
hplot <- function(m, yt = TRUE) {
  x <- qc[[m$v]]; keep <- qc$status == "Retained"
  if (m$log) { x <- log10(pmax(x, 1)); thv <- log10(m$th) } else thv <- m$th
  lim <- if (!is.null(XL[[m$v]])) XL[[m$v]] else range(x)
  x <- pmin(pmax(x, lim[1]), lim[2])
  br <- seq(lim[1], lim[2], length.out = 61)
  d <- rbind(data.frame(x = x, g = "All"), data.frame(x = x[keep], g = "Retained"))
  d$g <- factor(d$g, levels = c("All", "Retained"))
  p <- ggplot(d, aes(x, fill = g)) + geom_histogram(breaks = br, position = "identity", colour = NA) +
    scale_fill_manual(values = c(All = COL_ALL, Retained = COL_KEEP),
                      labels = c(All = "All nuclei (8,093)", Retained = "Retained (6,357)"), name = NULL) +
    geom_vline(xintercept = thv, linetype = "22", linewidth = LW, colour = "black") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05)), labels = scales::comma) +
    th + theme(axis.title.y = if (yt) element_text(size = 6) else element_blank(), plot.margin = margin(2, 3, 2, 2)) +
    labs(x = hy(m$t), y = "Nuclei")
  if (m$log) {
    tk <- 10^(0:5); tk <- tk[log10(tk) >= lim[1] - 0.01 & log10(tk) <= lim[2] + 0.01]
    ## narrow panels: 10^n labels (100, 1,000, 10,000 would overlap)
    p <- p + scale_x_continuous(breaks = log10(tk), labels = parse(text = paste0("10^", log10(tk))),
                                limits = lim + c(-0.05, 0.05) * diff(lim))
  } else p <- p + scale_x_continuous(limits = lim + c(-0.02, 0.02) * diff(lim),
                                      breaks = if (m$v == "TSS.enrichment") seq(0, 10, 2) else waiver())
  p
}
hp <- lapply(seq_along(met), function(i) hplot(met[[i]], yt = (i %in% c(1, 5))))   # y-axis title only in the left column
## legend in the 8th panel
pc <- wrap_plots(hp, nrow = 2) + guide_area() + plot_layout(guides = "collect") &
  theme(legend.position = "right")

## ---- (d) RNA UMIs vs ATAC fragments (coloured by the reason for exclusion) ----
qc$status <- factor(qc$status, levels = c("Retained", "RNA QC", "Doublet", "ATAC QC"))
lab_st <- sprintf("%s (%s)", c("Retained", "RNA QC fail", "Doublet", "ATAC QC fail"),
                  format(as.integer(table(qc$status)), big.mark = ",", trim = TRUE))
names(lab_st) <- levels(qc$status)
set.seed(42); dd <- qc[sample(nrow(qc)), ]
pd <- ggplot(dd, aes(nCount_RNA, pmax(nCount_ATAC, 1), colour = status)) +
  rasterise(geom_point(size = 0.3, stroke = 0), dpi = 600) +
  geom_vline(xintercept = TH$umi, linetype = "22", linewidth = LW) + geom_hline(yintercept = TH$frag, linetype = "22", linewidth = LW) +
  scale_colour_manual(values = COL_ST, labels = lab_st, name = NULL) +
  scale_x_log10(breaks = 10^(1:5), labels = parse(text = paste0("10^", 1:5))) +
  scale_y_log10(breaks = 10^(1:5), labels = parse(text = paste0("10^", 1:5))) +   # 10^n labels as in Fig. 1c
  annotation_logticks(linewidth = LW / 2, short = unit(0.4, "mm"), mid = unit(0.6, "mm"), long = unit(0.8, "mm")) +
  th + theme(aspect.ratio = 1,   # square plotting area
             legend.position = "top", legend.box.spacing = unit(0.5, "mm"), legend.margin = margin(0, 0, 0, 0),
             legend.key.size = unit(2.2, "mm"), legend.key.spacing.y = unit(0, "mm")) +
  guides(colour = guide_legend(ncol = 2, override.aes = list(size = 1.3))) + labs(x = "RNA UMIs", y = "ATAC fragments in peaks")

## ---- save (one file per panel, without labels) ----
save_panel <- function(p, name, w, h) {
  pdf_f <- file.path(FIG, paste0(name, ".pdf"))
  ggsave(pdf_f, p, width = w, height = h, units = "mm", device = grDevices::pdf, useDingbats = FALSE,
         encoding = "WinAnsi")   # so that the en dash can be drawn
  if (nzchar(Sys.which("pdftoppm"))) {
    system(sprintf("pdftoppm -r 300 -png -singlefile '%s' '%s'", pdf_f, file.path(FIG, name)))
  } else ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 300)
  cat("saved:", pdf_f, "\n")
}
save_panel(pa, "Fig1a", 89, 95)
save_panel(pb, "Fig1b", 89, 30)
save_panel(pc, "Fig1c", 122, 64)
save_panel(pd, "Fig1d", 61, 66)
## ---- layout draft (for checking; the illustration at top left is an empty frame; final layout in Illustrator) ----
ph <- ggplot() + annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = NA, colour = "grey60", linewidth = LW, linetype = "22") +
  annotate("text", x = 0.5, y = 0.5, label = "Illustration (sampling, nuclei, Multiome)", size = 6 / .pt, family = "Helvetica", colour = "grey40") +
  theme_void()
## Arrange each panel as an independent element (so that axis alignment does not distort the margins)
W <- function(p) wrap_elements(full = p)
top <- wrap_plots(W(ph), W(pb), ncol = 1, heights = c(63, 32)) | W(pa)
bot <- wrap_plots(W(pc), W(pd), widths = c(122, 61))
mock <- wrap_plots(top, bot, ncol = 1, heights = c(95, 66))
save_panel(mock, "Fig1_layout_mock", 183, 165)
write.csv(data.frame(step = as.character(rev(levels(sd$step))), nuclei = n_step,
                     removed = c(NA, -diff(n_step))), file.path(OUT, "21_fig1_qc_steps.csv"), row.names = FALSE)
print(table(qc$status))
