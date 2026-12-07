# Part 2: Scanpy analysis (QC → clustering → annotation → composition → DE → enrichment)

This folder reproduces the single-cell analysis of **Unterman et al. (2024)**, *Single-cell profiling reveals immune aberrations in progressive idiopathic pulmonary fibrosis*, *American Journal of Respiratory and Critical Care Medicine* 210(4): 484–496, from the Cell Ranger count matrices produced in [`01_cellranger`](../01_cellranger/).

We ran the clustering two ways and carried both through to the end:

| | Earlier pipeline | Final pipeline (paper method) |
|---|---|---|
| Neighbor graph | Scanpy default (distance-weighted, UMAP style) | Seurat-style shared-nearest-neighbor (SNN): Jaccard weights, links below 1/15 pruned |
| Mitochondrial regression | No | Yes, before scaling |
| Doublet removal | Doublet clusters + red blood cells + every cell with Scrublet score > 0.25 | Doublet clusters + red blood cells + neutrophils, clusters only (as in the paper) |

**Main result:** both pipelines reproduce the paper's composition, gene, and pathway findings. The SNN pipeline also reproduces the paper's cluster count (34 vs 35 at resolution 0.8) and resolves two extra T cell types (MAIT, naive CD8).

---

## Contents

1. [Data and environment](#1-data-and-environment)
2. [Folder layout](#2-folder-layout)
3. [Scripts, in the order we ran them](#3-scripts-in-the-order-we-ran-them)
4. [How to run](#4-how-to-run)
5. [Parameters](#5-parameters)
6. [Results](#6-results)
7. [Departures from the paper](#7-departures-from-the-paper)
8. [Problems we hit and how we fixed them](#8-problems-we-hit-and-how-we-fixed-them)
9. [Figures](#9-figures)
10. [Credits and use of AI](#10-credits-and-use-of-ai)

---

## 1. Data and environment

**Input:** 38 Cell Ranger `filtered_feature_bc_matrix.h5` files (Cell Ranger 10.1.0, GRCh38-2024-A), one per SRA run SRR24783206–SRR24783243 (GEO GSE233844). Sample metadata: `sample_metadata.csv` (run, sample label, group, sex).

| Group | Samples |
|---|---|
| Control | 13 (C27, C29–C40) |
| Stable IPF | 13 (S14–S26) |
| Progressive IPF | 12 (P01–P12) |

**Environment:** conda environment exported to [`environment.yml`](../environment.yml). Key versions:

| Package | Version | Note |
|---|---|---|
| Python | 3.11 | |
| scanpy | 1.11.5 | |
| anndata | 0.12.19 | |
| louvain / leidenalg | 0.8.2 / 0.10.2 | needs `setuptools<81` |
| scrublet | 0.2.3 | needs `scipy<1.14` |
| python-igraph | (from conda) | used for Louvain on the SNN graph |
| celltypist | 1.7.1 | model `Immune_All_Low.pkl` |
| pydeseq2 | 0.5.4 | |
| gseapy | 1.3.2 | |

Recreate it with:

```bash
module load anaconda3/2024.06
conda env create -p ./envs/scanpy -f environment.yml
source activate ./envs/scanpy
```

All jobs ran on Northeastern's Explorer cluster (Slurm, `short` partition).

---

## 2. Folder layout

```
02_scanpy/
├── README.md                  ← this file
├── scripts/                   ← every Python and Slurm script (section 3)
├── results/                   ← summary tables (CSV) and job logs
└── figures/                   ← figures, organized by step (section 9)
```

Large `.h5ad` files are **not** in the repository (each is about 5 GB). The scripts recreate them.

---

## 3. Scripts, in the order we ran them

### Shared steps (both pipelines)

| Script | What it does | Output |
|---|---|---|
| `01_load_samples.py` | Reads the 38 Cell Ranger matrices, adds metadata, runs **Scrublet per sample**, computes QC metrics (UMIs, genes, % mitochondrial) | `adata_raw.h5ad` (185,766 cells × 38,606 genes) |
| `02_qc_plots.py` | QC figures: cells per sample, QC violins, UMI vs % mito, doublet score histograms | `figures/01_QC_before_filtering/` |

### Earlier pipeline (Scanpy graph, no regression)

| Script | What it does | Output |
|---|---|---|
| `03_filter_cluster.py` | QC filters (≥ 1,000 UMIs, < 12% mito, genes in ≥ 3 cells) → 3,000 HVGs (`seurat_v3`) → normalize to 10,000 + log1p → scale (max 10) → PCA (30) → neighbors (k = 20) → Louvain 0.8 → UMAP → marker genes (Wilcoxon) | `adata_clustered.h5ad` (161,076 cells, 27 clusters) |
| `04_resolution_sweep.py` | Louvain at resolutions 0.2–2.0 | `results/louvain_resolution_splits.txt`, resolution figures |
| `06_remove_doublets_recluster.py` | Removes doublet clusters 19, 24 and red-blood-cell cluster 26, then cells with Scrublet score > 0.25; re-runs HVG → PCA → neighbors → Louvain → UMAP | `adata_clean.h5ad` (156,404 cells, 24 clusters) |
| `07_annotate.py` | Marker-based labels for the 24 clusters (17 cell types) + CellTypist check (majority voting) | `adata_annotated.h5ad`, `results/annotation_vs_celltypist.csv` |
| `08_composition.py` | Cell type % per patient; Kruskal-Wallis and Mann-Whitney tests | `results/composition_*.csv`, composition figures |

### Final pipeline (SNN graph + regression, paper order)

| Script | What it does | Output |
|---|---|---|
| `06d_snn_before_doublets.py` | On all 161,076 QC cells: regress % mito → scale → PCA (30) → exact kNN (k = 20) → **SNN graph** (Jaccard, prune < 1/15) → Louvain 0.8 (10 random starts, best modularity) → cluster summary (doublet scores, markers, CellTypist) | `snn_pre_obs.h5ad` (34 clusters), `results/snn_pre_cluster_summary.csv` |
| `06e_recluster_final.py` | Removes the chosen doublet/contamination clusters (we passed `20,28,29,31,32,33`), then re-clusters with the same settings + resolution sweep 0.4–1.4 | `adata_clean_final.h5ad` (157,679 cells, 29 clusters) |
| `07c_annotate_final.py` | Labels each cell from its step-A cluster (paper method, no re-clustering; 18 cell types) and from the re-clustered version (comparison); reports agreement | `adata_annotated_final.h5ad` |
| `08c_composition_final.py` | Composition per patient, paper's **two-tailed t-test** + Mann-Whitney + Kruskal-Wallis; adds all monocytes and all lymphocytes | `results/final_composition_tests*.csv`, `figures/final_composition_key.png` |

### Downstream, run on both pipelines

| Script | What it does | Output (prefix `earlier_` or `final_`) |
|---|---|---|
| `09_de.py <h5ad> <tag>` | Classical monocytes: **cell-level Wilcoxon** (paper's test) and **pseudobulk PyDESeq2** (patients as replicates, design `~ sex + group`) | `results/<tag>_wilcoxon_*.csv`, `results/<tag>_pseudobulk_*.csv`, volcano plot |
| `10_enrichment.py <tag>` | **GSEA** (Hallmark, ranked by DESeq2 statistic, 1,000 permutations) and **ORA** (Hallmark + GO BP, background = tested genes) | `results/<tag>_gsea_*.csv`, `results/<tag>_ora_*.csv` |
| `11_enrichment_figures.py` | GSEA bar charts, dot plots, enrichment curves, ORA bars, earlier-vs-final NES correlation | enrichment figures |

### Checks (not part of the final comparison)

| Script | Question it answers | Answer |
|---|---|---|
| `05_harmony.py` | Is integration needed? | No: samples already mixed (median sample entropy 0.887); Harmony mainly merged patient-specific clusters. The paper did not integrate. |
| `06b_regress_mito.py` | Does regression alone (Scanpy graph) change the clusters? | No: still 24 clusters; it merged related subsets. The extra clusters come from the SNN graph. |
| `06c_snn.py`, `07b_annotate_snn.py` | SNN + regression on the already-cleaned cells | 30 clusters; same cell types |

### Helpers

| File | Purpose |
|---|---|
| `run_py.sh` | Generic Slurm wrapper: `sbatch -J name run_py.sh script.py` |
| `*.sh` | One Slurm wrapper per step (CPUs, memory, log path) |
| `organize_figures.sh` | Copies all figures into numbered folders by step (section 9) |

---

## 4. How to run

Paths in the scripts point to our Explorer folders; change `OUT` at the top of each script to your own.

```bash
cd scripts

# Shared
sbatch 01_load_samples.sh
sbatch 02_qc_plots.sh            # or run 02_qc_plots.py in an srun session

# Earlier pipeline
sbatch 03_filter_cluster.sh
sbatch 04_resolution_sweep.sh
sbatch 06_remove_doublets_recluster.sh
sbatch 07_annotate.sh
sbatch 08_composition.sh

# Final pipeline (paper order)
sbatch 06d_snn_before_doublets.sh
#   → inspect results/snn_pre_cluster_summary.csv and pick the doublet clusters
sbatch 06e_recluster_final.sh 20,28,29,31,32,33
J7=$(sbatch --parsable -J 07c_annotate run_py.sh 07c_annotate_final.py)
sbatch -J 08c_composition --dependency=afterok:$J7 run_py.sh 08c_composition_final.py

# DE + enrichment for both versions
DE1=$(sbatch --parsable -J de_earlier 09_de.sh <OUT>/data/adata_annotated.h5ad earlier)
sbatch -J enrich_earlier --dependency=afterok:$DE1 10_enrichment.sh earlier
DE2=$(sbatch --parsable -J de_final --dependency=afterok:$J7 09_de.sh <OUT>/data/adata_annotated_final.h5ad final)
sbatch -J enrich_final --dependency=afterok:$DE2 10_enrichment.sh final

# Figures
sbatch -J 11_enrich_figs run_py.sh 11_enrichment_figures.py
bash organize_figures.sh
```

**Before enrichment and CellTypist** (compute nodes may have no internet), download on the login node:

```bash
mkdir -p ~/.celltypist/data/models
URL=$(curl -s https://celltypist.cog.sanger.ac.uk/models/models.json \
      | grep -o '"url": *"[^"]*Immune_All_Low\.pkl"' | head -1 | sed 's/.*"\(http[^"]*\)"/\1/')
curl -L -o ~/.celltypist/data/models/Immune_All_Low.pkl "$URL"

mkdir -p <OUT>/genesets && cd <OUT>/genesets
for lib in MSigDB_Hallmark_2020 GO_Biological_Process_2023; do
  curl -s -o $lib.gmt "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=$lib"
done
pip install gseapy
```

---

## 5. Parameters

| Step | Setting | Value | Source |
|---|---|---|---|
| Cell filter | UMIs per cell | ≥ 1,000 | Paper |
| Cell filter | % mitochondrial | < 12% | Paper |
| Gene filter | cells per gene | ≥ 3 | Paper |
| Doublets | Scrublet cutoff | 0.25 (fixed; automatic cutoff failed in 12 samples) | Ours |
| HVGs | number, method | 3,000, `seurat_v3` on raw counts | Paper (Seurat `vst`) |
| Normalization | target sum | 10,000 + log1p | Paper |
| Regression | variable | % mitochondrial (final pipeline only) | Paper |
| Scaling | max value | 10 | Paper |
| PCA | components | 30 | Paper |
| Neighbors | k | 20 (exact search for SNN) | Paper |
| SNN | pruning | Jaccard < 1/15 removed | Seurat default |
| Louvain | resolution, starts | 0.8; 10 random starts (SNN) | Paper / Seurat default |
| Seeds | random_state | 0 | Ours |
| Pseudobulk | min cells per patient; gene filter | 20; ≥ 10 counts in ≥ 3 patients | Ours |
| PyDESeq2 | design, alpha | `~ sex + group`, 0.05 | Ours |
| GSEA | ranking, sets, size, permutations | DESeq2 stat; Hallmark; 15–500; 1,000; seed 0 | Ours |

---

## 6. Results

### Cells and clusters

| | Earlier | Final | Paper |
|---|---|---|---|
| Cells after QC | 161,076 | 161,076 | 153,162 |
| Clusters at 0.8, before doublet removal | 27 | **34** | 35 |
| Cells removed (doublets + contamination) | 4,672 (2.9%) | 3,397 (2.1%) | 3,598 (2.3%) |
| Cells remaining | 156,404 | 157,679 | 149,564 |
| Clusters after removal | 24 | 29 (28 without re-clustering) | 30 |
| Cell types | 17 | 18 | 23 |

Final-pipeline doublet clusters had median Scrublet scores of 0.24–0.34; every other cluster was below 0.09. Re-clustering after removal left 96.6% of cells with the same cell type.

### Cell types and CellTypist

CellTypist (Immune_All_Low, majority voting) agreed with our marker-based label for every cluster in both pipelines. Only the SNN clusters produced two extra CellTypist labels: **MAIT cells** and **Tcm/Naive cytotoxic T cells** (naive CD8).

Not separated (paper has them): intermediate monocytes, CD56bright NK cells, and finer effector T cell subsets.

### Composition (mean % of PBMCs: control / stable / progressive)

| Cell type | Earlier | Final | Paper |
|---|---|---|---|
| Classical monocytes | 18.2 / 25.5 / 30.9 | 17.5 / 23.3 / 31.8 | 17.9 / 25.2 / 32.1 |
| All monocytes | — | 25.7 / 33.0 / 43.9 | 27.1 / 33.5 / 43.3 |
| All lymphocytes | — | 70.6 / 62.8 / 51.4 | 69.5 / 62.6 / 52.6 |
| Tregs | 1.8 / 1.2 / 1.9 | 1.8 / 1.1 / 1.8 | – / 1.1 / 1.8 |

Final pipeline, t-test: classical monocytes control vs progressive p = 0.0001; Tregs stable vs progressive p = 0.011 (paper 0.007).

### Differential expression (classical monocytes, progressive vs control)

| Gene | Paper | Wilcoxon log2FC (earlier / final) | Pseudobulk |
|---|---|---|---|
| S100A12 | Up | +0.62 / +0.66 | Up, not significant |
| S100A8 | Up | +0.32 / +0.36 | Up, not significant |
| HLA-DRA | Down | −0.48 / −0.60 | Down, not significant |
| HLA-DRB1 | Down | −0.51 / −0.65 | Down, not significant |

Significant genes (adj. p < 0.05): Wilcoxon ≈ 1,700 per comparison; pseudobulk (final) 252 stable vs control, 140 progressive vs control, 0 progressive vs stable.

### Enrichment (GSEA Hallmark, progressive vs stable)

| Pathway | Earlier NES | Final NES |
|---|---|---|
| TNF-α signaling via NF-κB | −3.04 | −3.07 |
| Inflammatory response | −2.77 | −2.88 |
| Allograft rejection | −2.11 | −2.14 |
| Interferon-γ response | −1.84 | −1.83 |

Negative NES = higher in stable IPF, matching the paper. NES across all 50 Hallmark pathways correlated between pipelines at r = 0.88–0.96. ORA (progressive vs control): metal-ion response genes up, ribosome biogenesis down.

---

## 7. Departures from the paper

| Departure | Why | Effect |
|---|---|---|
| Cell Ranger 10.1.0 (paper 3.0.2) | Old version unsupported | Counts intronic reads: ~11% more UMIs; tested in `01_cellranger` |
| No `cellranger aggr` depth normalization | Samples processed separately | Not tested |
| Scanpy instead of Seurat | Course tools | Re-implemented SNN graph and regression |
| Scrublet scores used to support doublet calls | Paper gives no criteria | Same doublets found by both pipelines |
| Re-clustering after doublet removal | Common practice; paper did not | 96.6% of cells unchanged |
| Pseudobulk DESeq2 added | Cell-level tests inflate significance | Reported alongside the paper's Wilcoxon |
| CellTypist instead of SingleR | Available in Python | Used only as a check |

---

## 8. Problems we hit and how we fixed them

| Problem | Fix |
|---|---|
| `louvain` import error (`pkg_resources`) | `pip install "setuptools<81"` |
| Scrublet `csr_array ... getnnz` error | `conda install "scipy<1.14"` |
| `sc.external.pp.harmony_integrate` shape error | Call `harmonypy.run_harmony` directly and transpose `Z_corr` if needed |
| `/courses` filesystem full ("Disk quota exceeded") | Moved the reference and large `.h5ad` files to `/scratch`; ran later steps from `/scratch/<user>/ipf_scanpy` |
| CellTypist model download timed out on compute nodes | Downloaded the `.pkl` with `curl` on the login node |
| Python killed on the login node | Run Python only through `sbatch` or `srun` |

---

## 9. Figures

`organize_figures.sh` sorts every figure into numbered folders:

| Folder | Contents |
|---|---|
| `01_QC_before_filtering` | Cells per sample, QC violins, UMI vs % mito, doublet scores |
| `02_paper_clustering_before_doublet_removal` | Final pipeline, 34 clusters, doublet scores, markers |
| `03_final_clustering` | 29 clusters, resolution sweep, QC, sample and group UMAPs |
| `04_final_cell_types` | Cell type UMAPs and marker dot plot |
| `05_final_composition` | Composition boxplots |
| `06_final_DE` | Volcano plot |
| `07_final_enrichment` | GSEA bars, dot plot, curves; ORA bars |
| `10`–`15` | The same set for the earlier pipeline |
| `20`–`23` | Checks: regression, SNN on cleaned cells, Harmony, earlier-vs-final NES |

---

