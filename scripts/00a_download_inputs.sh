#!/bin/bash
# 00a: download the input files into data/ (run from the repository root: bash scripts/00a_download_inputs.sh)
# Then run: python3 scripts/00a_prepare_inputs.py data   and   samtools faidx data/genome_chr.fa
set -euo pipefail
D=${MULTIOME_BASE:-.}/data
mkdir -p "$D/GSE162787"
get() { echo "  $2"; curl -fsSL -o "$1/$2" "$3"; }

# Zenodo record of this dataset (Cell Ranger ARC outputs, fragments, gene annotation, peaks)
Z=https://zenodo.org/records/23939923/files
echo "Zenodo"
for f in filtered_feature_bc_matrix.h5 raw_feature_bc_matrix.h5 per_barcode_metrics.csv summary.csv \
         atac_fragments_mod.tsv.gz atac_fragments_mod.tsv.gz.tbi peaks.bed \
         GCF_002234675.1_ASM223467v1_genomic_mod.gtf.gz; do
  get "$D" "$f" "$Z/$f?download=1"
done
gunzip -f "$D/GCF_002234675.1_ASM223467v1_genomic_mod.gtf.gz"

# NCBI RefSeq assembly GCF_002234675.1 (ASM223467v1)
N=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/002/234/675/GCF_002234675.1_ASM223467v1
echo "NCBI RefSeq assembly"
for f in GCF_002234675.1_ASM223467v1_assembly_report.txt GCF_002234675.1_ASM223467v1_genomic.fna.gz \
         GCF_002234675.1_ASM223467v1_genomic.gff.gz; do
  get "$D" "$f" "$N/$f"
done

# NCBI Gene (gene2ensembl and gene_orthologs are updated continuously; the versions used for the article
# were downloaded in October 2026 and the resulting columns are in feature_annotation.csv of the Zenodo record)
echo "NCBI Gene"
get "$D" gene2ensembl.gz https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2ensembl.gz
get "$D" gene_orthologs.gz https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz
get "$D" Homo_sapiens.gene_info.gz https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz

# JASPAR2024 CORE vertebrates non-redundant motifs
echo "JASPAR2024"
get "$D" JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt \
  https://jaspar.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt

# Ensembl release 94 annotation (gene IDs used by Siddique et al. 2021)
echo "Ensembl 94"
get "$D" Oryzias_latipes.ASM223467v1.94.gtf.gz \
  https://ftp.ensembl.org/pub/release-94/gtf/oryzias_latipes/Oryzias_latipes.ASM223467v1.94.gtf.gz

# Siddique et al. 2021, GEO GSE162787 (medaka pituitary scRNA-seq)
echo "GEO GSE162787"
G=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4959nnn
for s in GSM4959937_Female:2592x9 GSM4959938_Male:3804x9; do
  id=${s%%:*}; gsm=${id%%_*}; dim=${s##*:}
  for f in ${id}_barcodes.tsv.gz ${id}_genes.tsv.gz ${id}_matrix.mtx.gz ${id}_cell_data_${dim}.tsv.gz; do
    get "$D/GSE162787" "$f" "$G/$gsm/suppl/$f"
  done
done
echo "done"
