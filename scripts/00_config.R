## Shared settings -------------------------------------------------------------
## Run every script from the repository root, e.g. Rscript scripts/01_build_object.R
## Inputs are read from data/ and results are written to results/ (see README.md).
## Set the environment variable MULTIOME_BASE to use another project folder.
suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(GenomicRanges); library(rtracklayer)
  library(dplyr); library(ggplot2); library(patchwork); library(Matrix); library(data.table)
})
set.seed(1234)
BASE   <- Sys.getenv("MULTIOME_BASE", ".")
DATA   <- file.path(BASE, "data")
OUT    <- file.path(BASE, "results")
H5     <- file.path(DATA, "filtered_feature_bc_matrix.h5")
FRAG   <- file.path(DATA, "atac_fragments_mod.tsv.gz")   # chromosome names chr1-chr24, chrMT (RefSeq names contain "_", which Seurat changes to "-")
GTF    <- file.path(DATA, "GCF_002234675.1_ASM223467v1_genomic_mod.gtf")
FASTA  <- file.path(DATA, "genome_chr.fa")
METR   <- file.path(DATA, "per_barcode_metrics.csv")
REPORT <- file.path(DATA, "GCF_002234675.1_ASM223467v1_assembly_report.txt")
MACS   <- Sys.getenv("MACS3", unname(Sys.which("macs3")))   # path to the MACS3 executable
EFF_GENOME <- 733566086   # number of non-N bases in ASM223467v1
MT_CHR <- "chrMT"

## Chromosome names (RefSeq accession -> chr number)
rep <- read.delim(REPORT, comment.char = "#", header = FALSE)
chr_map <- setNames(paste0("chr", rep$V1), rep$V7)[rep$V2 == "assembled-molecule"]
STD_CHR <- unname(chr_map[chr_map != "chrMT"])   # chr1..chr24
rename_chr <- function(x) { x <- as.character(x); i <- x %in% names(chr_map); x[i] <- chr_map[x[i]]; x }

dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
theme_set(theme_bw(base_size = 9))
