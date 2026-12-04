## 01: Seurat object (RNA + Cell Ranger ATAC peaks) and QC metrics
source("scripts/00_config.R")

inp <- Read10X_h5(H5)
rna <- inp$`Gene Expression`; atac <- inp$Peaks
cat("RNA:", dim(rna), " ATAC:", dim(atac), "\n")

## Annotation in Signac format (type = exon/cds/utr/gap, gene_name, gene_id, gene_biotype, tx_id)
gtf <- rtracklayer::import(GTF)
gtf <- renameSeqlevels(gtf, rename_chr(seqlevels(gtf)))
ann <- gtf[gtf$type %in% c("exon", "CDS")]
ann$type <- ifelse(ann$type == "CDS", "cds", "exon")
mcols(ann) <- mcols(ann)[, c("type", "gene_id", "gene_name", "gene_biotype", "tx_id")]
ann <- keepSeqlevels(ann, intersect(seqlevels(ann), c(STD_CHR, MT_CHR)), pruning.mode = "coarse")
genome(ann) <- "ASM223467v1"
saveRDS(ann, file.path(OUT, "annotation_signac.rds"))

so <- CreateSeuratObject(rna, assay = "RNA", project = "ol_pituitary")
## Cell Ranger peaks: standard chromosomes only
rownames(atac) <- paste0(rename_chr(sub(":.*", "", rownames(atac))), ":", sub(".*:", "", rownames(atac)))
pk <- StringToGRanges(rownames(atac), sep = c(":", "-"))
keep <- as.character(seqnames(pk)) %in% STD_CHR
atac <- atac[keep, ]
so[["ATAC"]] <- CreateChromatinAssay(atac, sep = c(":", "-"), fragments = FRAG, annotation = ann)

## QC metrics
mt_genes <- unique(gtf$gene_name[as.character(seqnames(gtf)) == MT_CHR & gtf$type == "gene"])
mt_in <- intersect(mt_genes, rownames(so[["RNA"]]))
cat("mito genes in matrix:", length(mt_in), paste(mt_in, collapse = ","), "\n")
so[["percent.mt"]] <- if (length(mt_in)) PercentageFeatureSet(so, features = mt_in, assay = "RNA") else 0
so$log10GenesPerUMI <- log10(so$nFeature_RNA) / log10(so$nCount_RNA)
DefaultAssay(so) <- "ATAC"
so <- NucleosomeSignal(so)
so <- TSSEnrichment(so)   # Signac >= 1.14 has no 'fast' argument
m <- fread(METR)
m <- m[match(colnames(so), m$barcode)]
so$atac_fragments <- m$atac_fragments
so$FRiP <- m$atac_peak_region_fragments / m$atac_fragments
so$pct_reads_in_TSS <- m$atac_TSS_fragments / m$atac_fragments
so$atac_mito_frac <- m$atac_mitochondrial_reads / m$atac_raw_reads
saveRDS(so, file.path(OUT, "01_so_raw.rds"))
write.csv(so@meta.data, file.path(OUT, "01_qc_metrics_per_cell.csv"))
print(summary(so@meta.data[, c("nCount_RNA","nFeature_RNA","percent.mt","log10GenesPerUMI","nCount_ATAC","TSS.enrichment","nucleosome_signal","FRiP")]))
