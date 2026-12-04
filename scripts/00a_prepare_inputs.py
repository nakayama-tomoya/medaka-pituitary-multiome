#!/usr/bin/env python3
"""00a: derive the small reference tables used by the R scripts from public NCBI files.

Run scripts/00a_download_inputs.sh first. Python 3 standard library only.

Usage: python3 scripts/00a_prepare_inputs.py [data_dir]   (default: data)

Reads (in data_dir):
  GCF_002234675.1_ASM223467v1_assembly_report.txt
  GCF_002234675.1_ASM223467v1_genomic.gff.gz
  GCF_002234675.1_ASM223467v1_genomic.fna.gz
  gene2ensembl.gz, gene_orthologs.gz                      (NCBI Gene FTP)
  filtered_feature_bc_matrix.h5                           (Cell Ranger ARC; Zenodo)
Writes (in data_dir):
  chr_map.tsv               RefSeq accession -> chr1..chr24, chrMT
  genome_chr.fa             genome FASTA with chromosome names chr1..chr24, chrMT (index with samtools faidx)
  gff/gff_genes.tsv         gene records of the RefSeq GFF3: ID, GeneID, seqid, start, end, strand, description
  gff/geneid_product.tsv    GeneID and RNA product name (first transcript of each gene in the GFF3,
                            without the transcript-variant suffix)
  gene2ensembl_8090.tsv     gene2ensembl rows for medaka (taxon 8090)
  orth_human_medaka.tsv     gene_orthologs rows linking medaka (8090) and human (9606)
  feature_id_name.csv       Cell Ranger feature ID and the gene name used in the Seurat object (needs h5py)
"""
import csv
import gzip
import os
import re
import sys
import urllib.parse

D = sys.argv[1] if len(sys.argv) > 1 else "data"
ACC = "GCF_002234675.1_ASM223467v1"


def p(*x):
    return os.path.join(D, *x)


def attrs(col9):
    out = {}
    for kv in col9.rstrip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
    return out


def geneid(a):
    for x in a.get("Dbxref", "").split(","):
        if x.startswith("GeneID:"):
            return x[7:]
    return ""


# 1. chromosome names
chr_map = {}
with open(p(ACC + "_assembly_report.txt")) as f:
    for line in f:
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if c[1] == "assembled-molecule":
            chr_map[c[6]] = "chr" + c[0]
with open(p("chr_map.tsv"), "w") as f:
    for k, v in chr_map.items():
        f.write(f"{k}\t{v}\n")
print("chr_map.tsv:", len(chr_map), "chromosomes")

# 2. genome FASTA with chr names (other sequences keep their accession)
fna = p(ACC + "_genomic.fna.gz")
if os.path.exists(fna):
    with gzip.open(fna, "rt") as fi, open(p("genome_chr.fa"), "w") as fo:
        for line in fi:
            if line.startswith(">"):
                acc = line[1:].split()[0]
                line = ">" + chr_map.get(acc, acc) + "\n"
            fo.write(line)
    print("genome_chr.fa written (index it with: samtools faidx data/genome_chr.fa)")
else:
    print("skipped genome_chr.fa:", fna, "not found")

# 3. gene records and products from the GFF3
os.makedirs(p("gff"), exist_ok=True)
n_gene = 0
prod = {}
with gzip.open(p(ACC + "_genomic.gff.gz"), "rt") as fi, open(p("gff", "gff_genes.tsv"), "w") as fo:
    for line in fi:
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 9:
            continue
        a = attrs(c[8])
        if a.get("ID", "").startswith("gene-"):
            fo.write("\t".join([a["ID"], geneid(a), c[0], c[3], c[4], c[6], a.get("description", "")]) + "\n")
            n_gene += 1
        elif "product" in a and a.get("Parent", "").startswith("gene-") and c[2] not in ("CDS", "exon"):
            g = geneid(a)
            if g and g not in prod:
                # decode %2C etc. and drop the ", transcript variant X1" suffix
                prod[g] = re.sub(r", transcript variant [^,]*$", "", urllib.parse.unquote(a["product"]))
with open(p("gff", "geneid_product.tsv"), "w") as fo:
    for g, x in prod.items():
        fo.write(f"{g}\t{x}\n")
print("gff_genes.tsv:", n_gene, "genes; geneid_product.tsv:", len(prod), "genes")

# 4. medaka rows of gene2ensembl; medaka-human rows of gene_orthologs
with gzip.open(p("gene2ensembl.gz"), "rt") as fi, open(p("gene2ensembl_8090.tsv"), "w") as fo:
    for line in fi:
        if line.startswith("8090\t"):
            fo.write(line)
with gzip.open(p("gene_orthologs.gz"), "rt") as fi, open(p("orth_human_medaka.tsv"), "w") as fo:
    for line in fi:
        c = line.split("\t")
        if len(c) >= 5 and {c[0], c[3]} == {"8090", "9606"}:
            fo.write(line)
print("gene2ensembl_8090.tsv and orth_human_medaka.tsv written")

# 5. Cell Ranger feature ID <-> gene name in the Seurat object
#    Seurat::Read10X_h5 makes names unique with make.unique(); CreateSeuratObject replaces "_" with "-".
def make_unique(names):
    seen = set(names)
    count = {}
    out = []
    first = set()
    for n in names:
        if n not in first:
            first.add(n)
            out.append(n)
            continue
        k = count.get(n, 0)
        while True:
            k += 1
            cand = f"{n}.{k}"
            if cand not in seen:
                break
        count[n] = k
        seen.add(cand)
        out.append(cand)
    return out


h5 = p("filtered_feature_bc_matrix.h5")
try:
    import h5py
except ImportError:
    h5py = None
if h5py is None or not os.path.exists(h5):
    print("skipped feature_id_name.csv (needs h5py and", h5, ")")
else:
    with h5py.File(h5, "r") as f:
        ids = [x.decode() for x in f["matrix/features/id"][:]]
        names = [x.decode() for x in f["matrix/features/name"][:]]
        ftype = [x.decode() for x in f["matrix/features/feature_type"][:]]
    uniq = make_unique(names)
    with open(p("feature_id_name.csv"), "w", newline="") as fo:
        w = csv.writer(fo, quoting=csv.QUOTE_NONNUMERIC)
        w.writerow(["id", "name"])
        for i, n, t in zip(ids, uniq, ftype):
            if t == "Gene Expression":
                w.writerow([i, n.replace("_", "-")])
    print("feature_id_name.csv written")
