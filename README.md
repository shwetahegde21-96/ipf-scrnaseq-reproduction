# Reproducing Unterman et al. (2024): Single-cell immune profiling of progressive IPF in Scanpy

This repository reproduces the single-cell RNA-seq analysis from:

> Unterman A, Zhao AY, Neumark N, et al. *Single-Cell Profiling Reveals Immune Aberrations in Progressive Idiopathic Pulmonary Fibrosis.* Am J Respir Crit Care Med. 2024;210(4):484–496. GEO: [GSE233844](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE233844)

The paper analyzed PBMCs from patients with idiopathic pulmonary fibrosis (IPF) and controls in **Seurat (R)**. We redid the analysis in **Scanpy (Python)**, starting from the raw sequencing reads. We matched the paper's parameters and, where defaults differ between the tools, its methods. We also added a patient-level (pseudobulk) differential expression test that the paper did not run.

---

## Summary of results

| | Paper | This reproduction |
|---|---|---|
| Cells called by Cell Ranger | 185,613 | 185,766 (97.2% of the paper's barcodes recovered) |
| Clusters (Louvain, resolution 0.8) | 35 | 34 (Seurat-style SNN graph); 27 with Scanpy's default graph |
| Cells removed as doublets or contamination | 2.3% | 2.1% (3,397 cells, 6 clusters) |
| Classical monocytes: control → stable → progressive | 17.9 → 25.2 → 32.1% | 17.5 → 23.3 → 31.8% |
| Intermediate monocytes (CD14⁺ CD16⁺) | 1.9 → 3.0 → 4.7% | 2.4 → 3.7 → 5.6% |
| Monocyte genes (S100A8, S100A12, HLA class II) | Significant per cell | Same direction; with patients as replicates, only HLA-DRB1 and HLA-DRA significant (adjusted p 0.023, 0.049) |

**Bottom line:**
- **Composition:** the shift toward classical monocytes in IPF, and the Treg pattern, reproduced closely.
- **Gene directions:** every target gene moved the same way as in the paper.
- **Gene-level statistics:** overstated by the per-cell test. Only 29% of the per-cell monocyte DEGs (223 of 766) stayed significant when patients were treated as replicates.

---

## Data

- **38 PBMC samples:** 13 controls (C27, C29–C40), 13 stable IPF (S14–S26), 12 progressive IPF (P01–P12). The paper excluded C28 and P13, and so did we.
- **Raw reads:** SRA runs SRR24783206–SRR24783243, 10x Genomics Chromium 3′.
- **Sample metadata:** `metadata/sample_metadata.csv` (group, sex, smoking, race).
- **Stable vs progressive:** defined by outcome. Patients alive after 36 months of follow-up are stable; patients who died within 36 months are progressive.

Raw FASTQs, Cell Ranger outputs and `.h5ad` objects are **not** in this repository because of their size (the final object is about 5 GB). The scripts below regenerate them.

---

## Repository layout

> The file names below are for orientation. Edit them to match the repo before submitting.

```
.
├── README.md
├── environment.yml               # conda environment for the Python analysis
├── metadata/
│   └── sample_metadata.csv       # SRR run → sample, group, sex, smoking, race
├── 01_data/
│   ├── download_sra.sh           # prefetch + fasterq-dump --split-files --include-technical
│   └── make_samplesheet.py       # builds the sample sheet for Cell Ranger
├── 02_cellranger/
│   └── run_cellranger.sh         # SLURM array job, Cell Ranger 10.1.0 count per sample
├── 03_preprocessing/
│   ├── preprocess.py             # load 38 samples, QC, Scrublet, normalize, HVGs, regress, PCA
│   ├── cluster_umap.py           # Seurat-style SNN graph, Louvain, UMAP
│   └── run_pipeline.sh           # SLURM wrapper for the two scripts above
├── 04_annotation/
│   └── ...                       # marker-based annotation, CellTypist check, subclustering
├── 05_figures/
│   └── ...                       # figure scripts / exported figures
├── 06_pseudobulk/
│   ├── make_pseudobulk_table_lowmem.py   # sums counts per patient × cell type
│   ├── pseudobulk_deseq2.py              # PyDESeq2, design ~ sex + group
│   ├── plot_pseudobulk_fig3B.py          # per-patient boxplots with DESeq2 adjusted p
│   └── plot_pseudobulk_violins.py
├── notebooks/                    # interactive alternative to the scripts (see "Option B")
│   ├── preprocessing.ipynb       # QC → Scrublet → normalization → PCA → SNN → Louvain → UMAP
│   ├── figures_2_3.ipynb         # reproduction of the paper's Fig. 2 and Fig. 3
│   └── ipf_scanpy_analysis.Rmd   # full write-up, Python run through reticulate
└── results/
    ├── tables/                   # composition tests, DEG lists, pseudobulk results
    └── figures/
```

---

## Setup

### Software

| Tool | Version | Used for |
|---|---|---|
| SRA Toolkit | 3.x | Downloading FASTQs |
| Cell Ranger | 10.1.0 | Alignment and counting (GRCh38-2024-A reference) |
| Python | 3.11 | Everything after counting |
| Scanpy | 1.11.5 | QC, normalization, clustering, DE |
| python-igraph / leidenalg | — | Louvain clustering backend |
| scikit-misc | — | Required by `highly_variable_genes(flavor="seurat_v3")` |
| CellTypist | — | Annotation check (`Immune_All_Low` model) |
| PyDESeq2 | — | Pseudobulk differential expression |
| decoupler | — | GSEA / over-representation analysis |

```bash
conda env create -f environment.yml
conda activate ipf_scanpy
python -m ipykernel install --user --name ipf_scanpy   # to use the env as a Jupyter kernel
```

On the Northeastern Explorer cluster, call the environment's own Python (`$CONDA_PREFIX/bin/python`) inside batch scripts, so that the system Python isn't picked up instead.

---

## Running the pipeline

Steps 1–2 (downloading and Cell Ranger) run on the cluster either way. After that there are two equivalent routes with the same settings:

- **Option A, scripts (steps 3–6 below):** batch jobs for the full 38-sample run on the cluster.
- **Option B, Jupyter notebooks:** the same analysis one step per cell, with QC plots and figures inline. Best for inspecting each step or rerunning a single part. See [Option B](#option-b-jupyter-notebooks).

### 1. Download reads
```bash
bash 01_data/download_sra.sh
```
Use `--include-technical`: 10x runs store the barcode and UMI read (R1, 26 bp) and the index read (I1, 8 bp) as technical reads. Without it, only the cDNA read (R2, 98 bp) is written and Cell Ranger cannot run.

### 2. Cell Ranger
```bash
sbatch 02_cellranger/run_cellranger.sh
```
Each sample is counted separately with `cellranger count`. We did **not** run `cellranger aggr`.

### 3. QC, preprocessing and clustering
```bash
sbatch 03_preprocessing/run_pipeline.sh
```
Steps and settings, matched to the paper's supplement:

| Step | Setting |
|---|---|
| Cell QC | ≥ 1,000 UMIs, < 12% mitochondrial reads |
| Gene filter | Detected in ≥ 3 cells |
| Doublet scoring | Scrublet per sample, fixed threshold 0.25 |
| Highly variable genes | 3,000, `flavor="seurat_v3"` on raw counts |
| Normalization | Total counts to 10,000 per cell, then `log1p` |
| Regression | Percent mitochondrial reads |
| Scaling | Unit variance, clipped at 10 |
| PCA | 30 components |
| Neighbor graph | Seurat-style SNN: 20 neighbors, Jaccard overlap, edges below 1/15 pruned |
| Clustering | Louvain (igraph), resolution 0.8, best of 10 random starts |
| Doublet / contamination removal | 6 clusters removed (4 doublet, 2 RBC/neutrophil), then reclustered |

### 4. Annotation
- **Marker genes:** clusters were labeled using the paper's marker table (Table E3).
- **Check:** labels were confirmed with CellTypist, which we used in place of the paper's SingleR.
- **Subclustering:** NK cells, monocytes and CD8 T cells were subclustered to recover types that did not form their own clusters:
  - CD56bright vs CD56dim NK cells
  - non-classical monocytes, plus removal of a T/NK–monocyte doublet subcluster
  - memory vs effector CD8 T cells, with MAIT cells moved to innate T cells
- **Intermediate monocytes:** defined as monocytes expressing both CD14 and FCGR3A (CD16) within the classical monocyte clusters.

### 5. Figures and statistics
Open `05_figures/figures_2_3.ipynb` and run the cells in order:
- **Fig. 2A/2B:** per-patient cell type percentages, compared between groups with t-tests.
- **Fig. 3A:** heatmap of per-cell DEGs (Wilcoxon test, Bonferroni correction), IPF vs control.
- **Fig. 3B:** S100A8, S100A12, CTSD and HLA class II score in classical monocytes.

### 6. Pseudobulk (extension)
```bash
python 06_pseudobulk/make_pseudobulk_table_lowmem.py   # reads the .h5ad in chunks; fits in a laptop's memory
python 06_pseudobulk/pseudobulk_deseq2.py
python 06_pseudobulk/plot_pseudobulk_fig3B.py
```
Each patient's classical monocyte counts are summed into one profile and compared with PyDESeq2 (`~ sex + group`). Hallmark GSEA is then run on the DESeq2 ranking.

---

## Option B: Jupyter notebooks

The notebooks reproduce steps 3–5 interactively. Run them on Open OnDemand (Explorer) or locally, with the `ipf_scanpy` kernel. Each step is its own cell, so you can stop, look at the output and rerun one part without starting over.

### `notebooks/preprocessing.ipynb`
Input: the 38 Cell Ranger `filtered_feature_bc_matrix` folders and `metadata/sample_metadata.csv`.

| Cell(s) | What it does | Output to check |
|---|---|---|
| Setup | Imports, paths, random seed | — |
| Load | Reads each sample, adds sample ID and group, concatenates | Cell count per sample |
| QC metrics | Total UMIs, genes per cell, % mitochondrial | Violin and scatter plots per sample |
| Filter | ≥ 1,000 UMIs, < 12% mito, genes in ≥ 3 cells | Cells kept per sample |
| Scrublet | Per-sample doublet scores, fixed threshold 0.25 | Score histograms |
| Normalize / HVGs | 3,000 HVGs (`seurat_v3`), normalize to 10,000, `log1p` | HVG plot |
| Regress / scale / PCA | Regress % mito, scale (max 10), 30 PCs | Elbow plot |
| SNN graph + Louvain | Seurat-style SNN (20 neighbors, prune 1/15), resolution 0.8 | Number of clusters (34) |
| UMAP | For visualization only | UMAP by cluster, sample, group, Scrublet score |
| Save | Writes the processed `.h5ad` | — |

### `notebooks/figures_2_3.ipynb`
Input: the annotated `.h5ad` (after doublet removal, annotation and subclustering).

| Section | Paper figure | What it does |
|---|---|---|
| Label mapping | — | Maps our cell type labels onto the paper's categories |
| Composition | **Fig. 2A, 2B** | Per-patient cell type percentages; boxplots for control / stable / progressive with t-tests |
| Per-cell DE | **Fig. 3A** | Wilcoxon test (Bonferroni), IPF vs control, per major cell type; heatmap of top DEGs |
| Monocyte genes | **Fig. 3B** | Split violins of S100A8, S100A12, CTSD and an HLA class II score in classical monocytes |
| Seurat-style fold change | — | `seurat_logfc()` helper recomputes fold change as `ln(mean + 1)` to compare DEG counts with the paper |

### Notebook tips
- If `highly_variable_genes(flavor="seurat_v3")` fails with `ImportError: skmisc`, install the package into the kernel's own Python from a notebook cell: `!{sys.executable} -m pip install scikit-misc`.
- After changing labels in the mapping cell, rerun the composition cell before plotting so the percentages aren't stale.
- The full 38-sample object needs a lot of memory (about 5 GB on disk). On Open OnDemand, request plenty of memory (we suggest 64 GB).

---

## Deviations from the paper

| Area | Paper | Here | Effect |
|---|---|---|---|
| Cell Ranger | 3.0.2, exons only | 10.1.0, counts intronic reads | About 11% more UMIs per cell; rerunning 2 samples with introns off matched the authors' counts (r = 0.9998) |
| Sample merging | `cellranger aggr` (depth-normalized) | Not used | Slightly more borderline cells pass QC in deeper samples |
| Doublets | Manual cluster inspection | Same, confirmed with Scrublet scores | 2.1% removed vs 2.3% |
| RBC / neutrophil clusters | Kept | Removed (112 cells) and reclustered | Denominators change by < 0.1% |
| Annotation check | SingleR | CellTypist | Agreed with every cluster label |
| Fold change in DE | Seurat v3: natural log with +1 pseudocount | Scanpy: log2, no pseudocount | Many more DEGs pass |log FC| > 0.25 (see below) |
| Patient-level DE | Not done | Pseudobulk with PyDESeq2 | Added |

### Notes on reproducing the methods in Scanpy

- **Neighbor graph:** Scanpy's `sc.pp.neighbors` builds a kNN graph weighted by distance. Seurat builds a shared-nearest-neighbor (SNN) graph weighted by neighborhood overlap. With the same resolution (0.8), the default Scanpy graph gave 27 clusters and our SNN rebuild gave 34. Matching the paper's method mattered more than matching its parameter values.
- **DEG counts:** the paper's supplementary Table E4 lists genes passing Seurat's filters. Keeping only those with adjusted p < 0.05 gives exactly the counts in its Fig. 3A legend. Scanpy's `logfoldchanges` has no pseudocount, so rarely expressed genes get large fold changes and the DEG counts are much higher (e.g., monocytes 368 up / 625 down vs the paper's 12 / 21). Recomputing fold change Seurat's way on the same cells (`ln(mean + 1)`, 10% minimum expression) gives counts close to the paper's for monocytes, CD4 T cells, DCs and NK cells.
- **Version issues we hit:**
  - With scanpy 1.11.5 and scikit-learn 1.9, `sc.pp.neighbors` and Scrublet fail with an error about `csr_array` and `getnnz`. The workaround is `transformer="sklearn"` (or `use_approx_neighbors=False` for Scrublet).
  - Scrublet's automatic threshold needs `scikit-image` and failed in 12 samples, so we used a fixed threshold of 0.25.

---

## Limitations

- Per-cell DE treats cells from the same patient as independent, which overstates significance. That's why we added pseudobulk.
- With 12–13 patients per group, pseudobulk tests have limited power. "Not significant" does not mean "no effect."
- Cell type proportions are compositional (they sum to 100%), and the study has no absolute blood counts.
- Only 8 of the 38 participants are female, so the sex covariate in DESeq2 is estimated roughly.
- Not done: a formal comparison of doublet-removal strategies, a Scrublet threshold sensitivity analysis, and a with/without-intron comparison of cell type proportions.

---

## References

- Unterman A, et al. Am J Respir Crit Care Med. 2024;210(4):484–496.
- Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018;19:15.
- Wolock SL, Lopez R, Klein AM. Scrublet: computational identification of cell doublets in single-cell transcriptomic data. Cell Syst. 2019;8(4):281–291.
- Domínguez Conde C, et al. Cross-tissue immune cell analysis reveals tissue-specific features in humans (CellTypist). Science. 2022;376:eabl5197.
- Muzellec B, et al. PyDESeq2: a Python package for bulk RNA-seq differential expression analysis. Bioinformatics. 2023;39(9):btad547.
- Badia-i-Mompel P, et al. decoupleR: ensemble of computational methods to infer biological activities from omics data. Bioinform Adv. 2022;2(1):vbac016.
- 10x Genomics. Cell Ranger 10.1.0.

---

## Collaborators 
Shweta Hegde and Viveka Patil [@VivekaPatil27]
