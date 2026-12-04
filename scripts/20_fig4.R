## 20: Figure 4 (candidate CREs at hormone gene loci)
## For each hormone gene: ATAC coverage per cell type (pseudo-bulk), expression, peaks, gene model and peak-gene links
## All drawn with ggplot (Signac CoveragePlot is not used)
## Output: one file per gene (without panel labels): figures/Fig4_<gene>.pdf (vector, Helvetica) and PNG previews,
##             and figures/Fig4_main.pdf with 4 genes in a 2 x 2 layout for the article (suffix _violin when EXPR = "violin")
## Run from the repository root; set MULTIOME_BASE to use another project folder

## ---- paths ----
BASE <- Sys.getenv("MULTIOME_BASE", ".")
FRAG <- file.path(BASE, "data", "atac_fragments_mod.tsv.gz")   # fragments with chr1-chr24 names (.tbi needed)
OUT <- file.path(BASE, "results"); FIG <- file.path(BASE, "figures"); dir.create(FIG, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(GenomicRanges); library(Rsamtools)
  library(ggplot2); library(patchwork); library(ggforce)
})
so <- readRDS(file.path(OUT, "ol_pituitary_multiome_final.rds"))
md <- so@meta.data

## ---- genes shown (name in the object -> name in the figure) ----
genes <- c(lhb = "lhb", fshb = "fshb", cga = "cga", pomc = "pomc",
           LOC101172582 = "prl", LOC101171460 = "gh", LOC100049402 = "sl", LOC101171658 = "tshba")
EXT  <- 15000   # bp shown upstream and downstream of the gene
BIN  <- 50      # bin width of the coverage (bp)
SMO  <- 3       # number of bins for the moving average
EXPR <- "violin" # how expression is drawn on the right: "bar" (population mean) or "violin" (distribution over nuclei)

## ---- populations shown (representative of each cell type) and colours (as in Fig. 2) ----
hy <- function(x) gsub("-", "\u00ad", x, fixed = TRUE)   # avoid "-" being drawn as a minus sign by the pdf device
show <- data.frame(celltype = c("Lactotrope_1", "Somatotrope_1", "gh+ tshba+", "Somatolactotrope_1", "Thyrotrope",
                                "Gonadotrope_LH", "Gonadotrope_FSH", "Gonadotrope_lhb-low",
                                "Corticotrope", "Melanotrope", "phod1+ cell",
                                "lhx3+ NH_gli3", "Pituicyte-like", "Macrophage"),
                   col = c("#B2182B", "#E08214", "#FDB863", "#B8860B", "#8C510A",
                           "#08519C", "#4292C6", "#9ECAE1", "#54278F", "#9E9AC8", "#66A61E",
                           "#6B6B6B", "#35978F", "#80CDC1"))
show$label <- hy(show$celltype)
pal <- setNames(show$col, show$label)
grp <- setNames(hy(md$celltype), rownames(md))
grp <- grp[grp %in% show$label]
## Normalisation: total "fragments in peaks" of each population (per million)
size_f <- tapply(md[names(grp), "nCount_peaks"], grp, sum) / 1e6

## ---- style (as in Fig. 2 and 3) ----
LW <- 0.5 / .pt
th <- theme_classic(base_size = 6, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = LW, colour = "black"), axis.ticks = element_line(linewidth = LW, colour = "black"),
        axis.ticks.length = unit(0.8, "mm"), axis.text = element_text(size = 5.5, colour = "black"),
        axis.title = element_text(size = 6), strip.background = element_blank(),
        legend.key.size = unit(2.5, "mm"), legend.text = element_text(size = 5.5), legend.title = element_text(size = 6),
        plot.margin = margin(1, 2, 1, 2))
no_x <- theme(axis.line.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank())

## ---- shared data ----
ann <- Annotation(so[["peaks"]])
peaks <- granges(so[["peaks"]])
lk_all <- read.csv(file.path(OUT, "05b_peak_gene_links_allgenes.csv"))
fa <- read.csv(file.path(OUT, "17b_feature_annotation.csv"))
## Expression: normalised SoupX-corrected counts (log1p CP10k), mean per population
xx <- NormalizeData(GetAssayData(so, assay = "RNAsoup", layer = "counts")[, names(grp)], verbose = FALSE)[names(genes), ]
cells_by <- split(names(grp), factor(grp, levels = show$label))
expr_mean <- sapply(cells_by, function(cc) Matrix::rowMeans(xx[, cc, drop = FALSE]))

## ---- figure for one gene ----
fig_gene <- function(feat, left = TRUE, legend = "right") {
  ## left = FALSE: omit population names and left-hand titles (for the right column of the 2 x 2 layout)
  ## legend: position of the link score legend: "right" (outside right), "inside" (in the Links track, bottom right), "inside_left" (same, bottom left), "none"
  lab <- genes[[feat]]
  g <- fa[fa$feature_name == feat, ]
  chr <- g$chr; tss <- if (g$strand == "+") g$start else g$end
  x0 <- g$start - EXT; x1 <- g$end + EXT
  region <- GRanges(chr, IRanges(x0, x1))

  ## (1) Coverage: Tn5 insertion sites of each nucleus (both fragment ends) counted per bin and normalised per population
  tb <- scanTabix(FRAG, param = region)[[1]]
  f <- read.table(text = tb, sep = "\t", col.names = c("chr", "s", "e", "bc", "n"),
                  colClasses = c("character", "integer", "integer", "character", "integer"))
  f <- f[f$bc %in% names(grp), ]
  ins <- data.frame(pos = c(f$s + 1, f$e), grp = rep(grp[f$bc], 2))
  ins <- ins[ins$pos >= x0 & ins$pos <= x1, ]
  brk <- seq(x0, x1 + BIN, by = BIN)
  cv <- do.call(rbind, lapply(show$label, function(gl) {
    h <- hist(ins$pos[ins$grp == gl], breaks = brk, plot = FALSE)$counts
    h <- as.numeric(stats::filter(h, rep(1 / SMO, SMO), sides = 2)); h[is.na(h)] <- 0
    data.frame(pos = head(brk, -1) + BIN / 2, y = h / size_f[[gl]], grp = gl)
  }))
  cv$grp <- factor(cv$grp, levels = show$label)
  ymax <- max(cv$y) * 1.02
  ## peaks linked to this gene (shaded behind the coverage)
  lk <- lk_all[lk_all$gene == feat, ]
  lp <- if (nrow(lk)) StringToGRanges(lk$peak) else GRanges()
  lp_in <- as.data.frame(lp[overlapsAny(lp, region)])
  pc <- ggplot(cv) +
    { if (nrow(lp_in)) geom_rect(data = lp_in, aes(xmin = start, xmax = end, ymin = 0, ymax = Inf),
                                inherit.aes = FALSE, fill = "grey90") } +
    geom_area(aes(pos, y, fill = grp), linewidth = 0) +
    scale_fill_manual(values = pal, guide = "none") +
    facet_grid(grp ~ ., switch = "y") +
    scale_x_continuous(limits = c(x0, x1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, ymax), breaks = NULL, expand = c(0, 0)) +
    labs(y = sprintf("Normalized accessibility (range 0–%.0f)", ymax)) + th + no_x +
    theme(strip.text.y.left = element_text(angle = 0, hjust = 1, size = 5.5), strip.placement = "outside",
          panel.spacing = unit(0.3, "mm"), axis.line.y = element_blank(), axis.ticks.y = element_blank())

  ## (2) expression (right): population mean (log1p CP10k)
  ed <- data.frame(grp = factor(show$label, levels = show$label), mean = expr_mean[feat, ])
  ## Expression is drawn at the bottom of each row, aligned with the coverage baseline; the axis is on top, with no gap to the track below
  if (EXPR == "bar") {
    pe <- ggplot(ed) + geom_rect(aes(xmin = 0, xmax = mean, ymin = 0, ymax = 0.7, fill = grp))
  } else {
    vd <- data.frame(expr = xx[feat, names(grp)], grp = factor(grp, levels = show$label))
    pe <- ggplot(vd) +
      geom_violin(aes(x = expr, y = 0.38, fill = grp), orientation = "y", width = 0.74, scale = "width",
                  linewidth = LW, colour = "black", trim = TRUE)
  }
  pe <- pe + scale_fill_manual(values = pal, guide = "none") + facet_grid(grp ~ .) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05)), n.breaks = 3, position = "top") +
    scale_y_continuous(limits = c(0, 1), breaks = NULL, expand = c(0, 0)) +
    labs(x = bquote(italic(.(lab))), y = NULL) + th +   # the expression axis title is the gene name only (explained in the figure legend)
    theme(strip.text = element_blank(), panel.spacing = unit(0.3, "mm"), axis.line.y = element_blank())

  ## (3) peaks (peaks linked to this gene in black)
  pkr <- peaks[overlapsAny(peaks, region)]
  pk <- as.data.frame(pkr); pk$linked <- overlapsAny(pkr, lp)
  pp <- ggplot(pk) + geom_rect(aes(xmin = start, xmax = end, ymin = 0, ymax = 1, fill = linked)) +
    scale_fill_manual(values = c(`FALSE` = "grey65", `TRUE` = "black"), guide = "none") +
    scale_x_continuous(limits = c(x0, x1), expand = c(0, 0)) + scale_y_continuous(breaks = NULL) +
    labs(y = "Peaks") + th + no_x + theme(axis.line.y = element_blank(), axis.title.y = element_text(angle = 0, vjust = 0.5))

  ## (4) gene model
  a <- ann[overlapsAny(ann, region)]
  a$gene_name[a$gene_name %in% names(genes)] <- genes[a$gene_name[a$gene_name %in% names(genes)]]
  gn <- unique(a$gene_name)
  gd <- do.call(rbind, lapply(seq_along(gn), function(i) {
    b <- a[a$gene_name == gn[i]]
    data.frame(gene = gn[i], start = min(start(b)), end = max(end(b)), strand = as.character(strand(b))[1], row = (i - 1) %% 2)
  }))
  gd$s <- pmax(gd$start, x0); gd$e <- pmin(gd$end, x1); gd$lab_x <- (gd$s + gd$e) / 2
  gd$face <- ifelse(gd$gene == lab, "bold.italic", "italic")
  ex <- as.data.frame(a[a$type == "exon"]); ex$row <- gd$row[match(ex$gene_name, gd$gene)]
  ex$s <- pmax(ex$start, x0); ex$e <- pmin(ex$end, x1)
  ar <- gd; ar$a0 <- ifelse(ar$strand == "+", ar$e - (ar$e - ar$s) * 0.01 - 1, ar$s + (ar$e - ar$s) * 0.01 + 1)
  ar$a1 <- ifelse(ar$strand == "+", ar$e, ar$s)
  pg <- ggplot() +
    geom_segment(data = gd, aes(x = s, xend = e, y = row, yend = row), linewidth = LW) +
    geom_segment(data = ar, aes(x = a0, xend = a1, y = row, yend = row), linewidth = LW,
                 arrow = arrow(length = unit(0.9, "mm"), type = "open")) +
    geom_rect(data = ex, aes(xmin = s, xmax = e, ymin = row - 0.18, ymax = row + 0.18), fill = "black") +
    geom_text(data = gd, aes(x = lab_x, y = row + 0.48, label = gene, fontface = face), size = 1.9, family = "Helvetica") +
    scale_x_continuous(limits = c(x0, x1), expand = c(0, 0)) + scale_y_continuous(limits = c(-0.4, 1.8), breaks = NULL) +
    labs(y = "Genes") + th + no_x + theme(axis.line.y = element_blank(), axis.title.y = element_text(angle = 0, vjust = 0.5))

  ## (5) peak-gene links (arcs from the TSS to the peak centre; depth and colour show the correlation)
  ld <- if (nrow(lk)) data.frame(pc = (start(lp) + end(lp)) / 2, score = lk$score) else data.frame(pc = numeric(), score = numeric())
  ld <- ld[ld$pc >= x0 & ld$pc <= x1, , drop = FALSE]
  bz <- if (nrow(ld)) do.call(rbind, lapply(seq_len(nrow(ld)), function(i)
    data.frame(id = i, x = c(tss, (tss + ld$pc[i]) / 2, ld$pc[i]), y = c(0, -2 * pmax(ld$score[i], 0), 0), score = ld$score[i]))) else NULL
  pl <- ggplot() + { if (!is.null(bz)) geom_bezier(data = bz, aes(x, y, group = id, colour = score), linewidth = 2 * LW) } +
    scale_colour_gradient(low = "grey75", high = "#B2182B", limits = c(0, 0.35), oob = scales::squish, name = "Link score",
                          breaks = c(0, 0.1, 0.2, 0.3)) +
    scale_x_continuous(limits = c(x0, x1), expand = c(0, 0), labels = function(v) format(v / 1000, big.mark = ","),
                       n.breaks = 5) +
    scale_y_continuous(limits = c(-0.72, 0.02), breaks = NULL) +   # the apex of a Bezier curve is at half the depth of the control point
    labs(x = sprintf("%s position (kb)", chr), y = "Links") + th +
    theme(axis.line.y = element_blank(), axis.title.y = element_text(angle = 0, vjust = 0.5))

  ## Put everything in one grid so that the coverage and expression rows line up
  if (legend == "none") pl <- pl + theme(legend.position = "none")
  if (legend %in% c("inside", "inside_left")) pl <- pl + theme(
    legend.position = "inside", legend.direction = "horizontal", legend.title.position = "left",
    legend.position.inside = if (legend == "inside") c(1, 0.05) else c(0.01, 0.05),
    legend.justification = if (legend == "inside") c(1, 0) else c(0, 0),
                                           legend.key.width = unit(3, "mm"), legend.key.height = unit(1.2, "mm"), legend.margin = margin(0, 0, 0, 0),
                                           legend.title = element_text(size = 5.5, vjust = 1))
  if (!left) {
    nol <- theme(axis.title.y = element_blank())
    pc <- pc + nol + theme(strip.text.y.left = element_blank())
    pp <- pp + nol; pg <- pg + nol; pl <- pl + nol
  }
  wrap_plots(A = pc, B = pe, C = pp, D = pg, E = pl, design = "AB\nC#\nD#\nE#",
             heights = c(14, 0.6, 1.5, 1.8), widths = c(10, 1.4), guides = if (legend == "right") "collect" else "keep")
}

for (feat in names(genes)) {
  lab <- genes[[feat]]
  p <- fig_gene(feat)
  f <- file.path(FIG, paste0("Fig4_", lab, if (EXPR == "violin") "_violin" else "", ".pdf"))
  ggsave(f, p, width = 120, height = 110, units = "mm", device = grDevices::pdf, useDingbats = FALSE)
  if (nzchar(Sys.which("pdftoppm"))) {
    system(sprintf("pdftoppm -r 300 -png -singlefile '%s' '%s'", f, sub("\\.pdf$", "", f)))
  } else ggsave(sub("\\.pdf$", ".png", f), p, width = 120, height = 110, units = "mm", dpi = 300)
  cat("saved:", f, "\n")
}

## ---- Fig. 4 of the article: 4 genes in a 2 x 2 layout (population names only in the left column) ----
MAIN <- c("prl", "lhb", "fshb", "pomc")   # top left, top right, bottom left, bottom right
mf <- names(genes)[match(MAIN, genes)]
## one link score legend, in the empty left part of the Links track of the bottom-left panel (fshb)
WL <- c(1.03, 1)   # width ratio of the left and right columns (the left column is wider by the population names, so the tracks have the same width)
p4 <- wrap_plots(fig_gene(mf[1], left = TRUE, legend = "none"), fig_gene(mf[2], left = FALSE, legend = "none"),
                 fig_gene(mf[3], left = TRUE, legend = "inside_left"), fig_gene(mf[4], left = FALSE, legend = "none"),
                 ncol = 2, widths = WL)
f <- file.path(FIG, paste0("Fig4_main", if (EXPR == "violin") "_violin" else "", ".pdf"))
ggsave(f, p4, width = 183, height = 200, units = "mm", device = grDevices::pdf, useDingbats = FALSE)
if (nzchar(Sys.which("pdftoppm"))) {
  system(sprintf("pdftoppm -r 300 -png -singlefile '%s' '%s'", f, sub("\\.pdf$", "", f)))
} else ggsave(sub("\\.pdf$", ".png", f), p4, width = 183, height = 200, units = "mm", dpi = 300)
cat("saved:", f, "\n")
