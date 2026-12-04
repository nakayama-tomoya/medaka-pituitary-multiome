# medaka-pituitary-multiome

Analysis code for:

> Nakayama, T. & Yoshimura, T. A single-nucleus multiome atlas of gene expression and chromatin accessibility in the medaka pituitary. *Scientific Data* (submitted).

The dataset is single-nucleus multiome data (10x Genomics Chromium Single Cell Multiome ATAC + Gene Expression) from the pituitaries of 30 adult female medaka (*Oryzias latipes*). After quality control it contains 6,357 nuclei in 24 populations. The scripts start from the Cell Ranger ARC 2.0.2 outputs and produce the analysed Seurat/Signac object, the tables in the Zenodo record, and the figures and tables of the article.

| Data | Location |
| --- | --- |
| Raw reads | DDBJ Sequence Read Archive [DRA015355](https://ddbj.nig.ac.jp/resource/sra-submission/DRA015355) (BioProject PRJDB14968, BioSample SAMD00566467) |
| Cell Ranger ARC outputs, analysed object, tables | Zenodo, [doi:10.5281/zenodo.23939923](https://doi.org/10.5281/zenodo.23939923) |

## Requirements

The analysis was run on Linux (x86_64, 2 cores, 8 GB RAM) with

- R 4.4.3: Seurat 5.5.1, SeuratObject 5.4.0, Signac 1.16.0, SoupX 1.6.2, scDblFinder 1.23.4, chromVAR 1.30.1, motifmatchr 1.30.0, TFBSTools 1.44.0, mclust 6.1.3, and rtracklayer, GenomicRanges, Rsamtools, hdf5r, data.table, dplyr, ggplot2, patchwork, ggrastr, ggrepel
- MACS3 3.1.0 (found on the `PATH`, or set the environment variable `MACS3` to the executable)
- Python 3 (standard library; `h5py` for the gene feature table), samtools, curl
- `pdftoppm` (poppler) is optional and only used for PNG previews of the figures

## Usage

Run everything from the repository root. Input files go in `data/`; results are written to `results/`, `figures/` and `zenodo_upload/`. Set the environment variable `MULTIOME_BASE` to use another folder for these.

```bash
bash scripts/00a_download_inputs.sh          # Zenodo, NCBI, JASPAR, Ensembl 94, GEO GSE162787
python3 scripts/00a_prepare_inputs.py data   # chromosome names, genome FASTA, gene tables
samtools faidx data/genome_chr.fa
bash scripts/run_all.sh                      # all analysis steps, logs in results/logs/
```

`run_all.sh` runs the scripts in this order. Each script can also be run on its own (`Rscript scripts/<name>.R`) once the previous steps are done.

| Script | Step |
| --- | --- |
| `00_config.R` | Shared settings (paths, chromosome names, effective genome size) |
| `00a_download_inputs.sh`, `00a_prepare_inputs.py` | Download and prepare the inputs |
| `00b_gene_table.R` | Gene table (NCBI GeneID, product, Ensembl ID, human orthologue) |
| `01_build_object.R` | Seurat object and QC metrics |
| `02a_qc_plots.R`, `02b_rna_qc_doublets.R` | QC distributions; RNA QC, doublets (scDblFinder), preliminary clusters |
| `03a_filter_soupx.R` | Final QC filter, ambient RNA correction (SoupX), removal of rRNA genes |
| `03a0_call_peaks.R` | MACS3 peaks per preliminary cluster (75,140 peaks) |
| `03b`–`03e` | Peak counts; SCTransform and PCA; TF-IDF and LSI; WNN, UMAP and clustering |
| `04a`–`04c` | Cluster diagnostics, marker genes, cell-type annotation |
| `05a_motifs_chromvar.R` | JASPAR2024 motifs and chromVAR |
| `05d_DAR.R` | Differentially accessible regions |
| `05b_linkpeaks.R`, `05f_combine_links_allgenes.R` | Peak–gene links (run in chunks) |
| `05c_hormone_cre_catalog.R` | Candidate cis-regulatory elements of hormone genes |
| `06_external_henkel2021.R`, `06b_label_transfer_merged.R` | Comparison with and label transfer from Siddique et al. 2021 (GSE162787) |
| `07_figures.R` | Overview figures and QC summary |
| `08_final_object.R` | Final object |
| `17_zenodo_package.R`, `17b_feature_annotation.R` | Tables of the Zenodo record; gene feature table |
| `18`–`25` | Figures 1–4, Supplementary Figures S1–S2 and tables of the article |

## Notes

- **Peak calling.** The 75,140 peaks were first called with an earlier version of the pipeline. Running `03a0_call_peaks.R` with the final 6,357 nuclei reproduced the same peaks (base-pair Jaccard index 1). If `data/peaks.bed` from the Zenodo record is present, the script compares the new peaks with it.
- **NCBI Gene files.** `gene2ensembl` and `gene_orthologs` are updated continuously, so Ensembl IDs and human orthologues can differ slightly from the published tables. The versions used for the article (downloaded in October 2026) are in `feature_annotation.csv` of the Zenodo record.
- **Siddique et al. 2021.** Scripts, files and columns about this dataset are named `henkel2021` after its corresponding author.
- **Fragment file.** The final object stores the path of the fragment file. After downloading the object, point it to your copy:

  ```r
  frag <- UpdatePath(Fragments(obj[["peaks"]])[[1]], new.path = "/path/to/atac_fragments_mod.tsv.gz")
  Fragments(obj[["peaks"]]) <- NULL
  Fragments(obj[["peaks"]]) <- frag
  ```

- **Locale.** The figure scripts use soft hyphens (U+00AD) in labels. Run them in a UTF-8 locale (`run_all.sh` sets `LANG=C.UTF-8`).
- **Peak–gene links** take the longest (about 7 h for all detected genes on 2 cores). Completed chunks are skipped when `run_all.sh` is restarted.

## License

Code: MIT License (see `LICENSE`). The data are licensed separately (CC BY 4.0; see the Zenodo record).

## Contact

Tomoya Nakayama, Nagoya University (nakayama.tomoya.r8@f.mail.nagoya-u.ac.jp)
