#!/bin/bash
# Run the whole analysis from the repository root: bash scripts/run_all.sh
# Inputs must be in data/ (scripts/00a_download_inputs.sh, then scripts/00a_prepare_inputs.py).
# Logs are written to results/logs/. Completed peak-gene link chunks are skipped, so the script can be restarted.
# Steps 05b take the longest (about 7 h for all genes on 2 cores).
set -euo pipefail
B=${MULTIOME_BASE:-.}
L=$B/results/logs; mkdir -p "$L"
export LANG=C.UTF-8   # needed for the soft hyphens in figure labels

run() {  # run R scripts in order; stop at the first error
  for s in "$@"; do
    echo "$(date '+%F %T') $s"
    Rscript "scripts/$s.R" > "$L/$s.log" 2>&1 || { echo "FAILED: $s (see $L/$s.log)"; exit 1; }
  done
}

linkpeaks() {  # 05b in chunks: $1 = "" (first gene set, chunk 0 = hormone and marker genes) or "all" (remaining genes)
  local mode=$1 dir file c=0
  if [ "$mode" = all ]; then dir=linkpeaks_chunks_all; file=links_all_chunk; c=1; else dir=linkpeaks_chunks; file=links_chunk; fi
  while true; do
    f=$B/results/$dir/$(printf "%s%02d.csv" $file $c)
    if [ ! -s "$f" ]; then
      log=$L/05b_${mode:-first}_chunk$(printf %02d $c).log
      echo "$(date '+%F %T') 05b_linkpeaks ${mode:-first} chunk $c"
      if ! MODE=$mode Rscript scripts/05b_linkpeaks.R $c > "$log" 2>&1; then
        grep -q "subscript out of bounds" "$log" && { rm -f "$log"; break; }   # no more chunks
        echo "FAILED: 05b chunk $c (see $log)"; exit 1
      fi
    fi
    c=$((c + 1))
  done
}

run 00b_gene_table 01_build_object 02a_qc_plots 02b_rna_qc_doublets \
    03a_filter_soupx 03a0_call_peaks 03b_peak_matrix 03c_rna_sct 03d_atac_lsi 03e_wnn \
    04a_cluster_diagnostics 04b_cluster_markers 04c_annotation 05a_motifs_chromvar 05d_DAR
linkpeaks ""
run 05c_hormone_cre_catalog
linkpeaks all
run 05f_combine_links_allgenes 06_external_henkel2021 07_figures 08_final_object 06b_label_transfer_merged \
    17_zenodo_package 17b_feature_annotation \
    21_fig1 18_fig2 19_fig3 20_fig4 24_figS1 25_figS2 22_table_markers 23_table4_hormone_CRE
echo "$(date '+%F %T') all steps finished"
