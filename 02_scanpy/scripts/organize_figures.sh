#!/bin/bash
# Copy figures into numbered folders by analysis step (originals are not changed)
NEW=/scratch/hegde.shw/ipf_scanpy/figures
OLD=/courses/BINF6430.202710/students/hegde.shw/finalproject/scanpy/figures
DEST=/scratch/hegde.shw/ipf_scanpy/figures_organized
rm -rf "$DEST"; mkdir -p "$DEST"

copy() {   # copy <folder name> <source dir> <file patterns...>
  local d="$DEST/$1"; local src="$2"; shift 2
  mkdir -p "$d"
  for p in "$@"; do cp "$src"/$p "$d"/ 2>/dev/null; done
}

# ---- Main analysis (paper method) ----
copy 01_QC_before_filtering          "$OLD" cells_per_sample_preQC.png qc_violin_by_sample.png qc_umi_vs_mt.png scatter_umi_vs_genes_mt.png doublet_score_histograms.png doublet_scores_by_sample.png
copy 02_paper_clustering_before_doublet_removal "$NEW" umap_snn_pre_louvain.png umap_snn_pre_doublets.png umap_snn_pre_qc.png dotplot__snn_pre_markers.png
copy 03_final_clustering              "$NEW" umap_final_louvain.png umap_final_earlier_labels.png umap_final_group_sex.png umap_final_sample.png umap_final_qc.png dotplot__final_markers.png final_resolution_vs_clusters.png
copy 04_final_cell_types              "$NEW" umap_final_cell_type.png umap_final_cell_type_broad.png dotplot__final_cell_type_markers.png
copy 05_final_composition             "$NEW" final_composition_key.png
copy 06_final_DE                      "$NEW" final_volcano_progressive.png
copy 07_final_enrichment              "$NEW" "final_gsea_*.png" "final_ora_*.png"

# ---- Comparison: earlier version (Scanpy graph, no regression) ----
copy 10_earlier_clustering            "$OLD" pca_elbow.png louvain_resolution_vs_clusters.png umap_louvain_resolutions.png umap_louvain.png umap_qc.png umap_sample.png umap_group_sex.png dotplot__markers_by_cluster.png
copy 11_earlier_doublet_removal       "$OLD" umap_clean_louvain.png umap_clean_initial_clusters.png umap_clean_qc.png umap_clean_sample.png umap_clean_group_sex.png dotplot__clean_markers_by_cluster.png
copy 12_earlier_cell_types            "$NEW" umap_cell_type.png umap_cell_type_broad.png dotplot__cell_type_markers.png
copy 13_earlier_composition           "$NEW" composition_key_cell_types.png composition_stacked_per_patient.png
copy 14_earlier_DE                    "$NEW" earlier_volcano_progressive.png
copy 15_earlier_enrichment            "$NEW" "earlier_gsea_*.png" "earlier_ora_*.png"

# ---- Checks ----
copy 20_check_regression              "$NEW" "regression_comparison_*.png" "umap_regressed_*.png" "dotplot__regressed_*.png"
copy 21_check_SNN_on_cleaned_data     "$NEW" "umap_snn_*.png" "dotplot__snn_*.png" snn_resolution_vs_clusters.png
copy 22_check_harmony                 "$NEW" "harmony_comparison_*.png" "*harmony*louvain*.png"
copy 23_check_enrichment_earlier_vs_final "$NEW" "gsea_earlier_vs_final_*.png"

# The SNN-on-cleaned-data patterns also catch the step 02 files; remove those duplicates
rm -f "$DEST"/21_check_SNN_on_cleaned_data/*snn_pre*

find "$DEST" -type d -empty -delete
echo "Organized figures:"
for d in "$DEST"/*/; do echo "  $(basename "$d")  ($(ls "$d" | wc -l) files)"; done
