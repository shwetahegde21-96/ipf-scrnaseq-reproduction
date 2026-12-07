#!/usr/bin/env python3
"""Filter cells and genes with the paper's thresholds, normalize, select HVGs,
scale, PCA, neighbors, Louvain clustering, UMAP, and cluster markers."""
import matplotlib
matplotlib.use("Agg")
import numpy as np, pandas as pd, scanpy as sc, matplotlib.pyplot as plt

PROJ = "/courses/BINF6430.202710/students/hegde.shw/finalproject"
OUT = f"{PROJ}/scanpy"
sc.settings.figdir = f"{OUT}/figures"
sc.settings.verbosity = 2
sc.settings.set_figure_params(dpi=100, facecolor="white")
SEED = 0

adata = sc.read_h5ad(f"{OUT}/data/adata_raw.h5ad")
print(f"Loaded: {adata.n_obs:,} cells x {adata.n_vars:,} genes", flush=True)

# ---- 1. Filtering (paper's thresholds) ----
sc.pp.filter_genes(adata, min_cells=3)
adata = adata[(adata.obs["total_counts"] >= 1000) & (adata.obs["pct_counts_mt"] < 12)].copy()
print(f"After QC: {adata.n_obs:,} cells x {adata.n_vars:,} genes", flush=True)

# ---- 2. Flag likely doublets (kept for now) ----
adata.obs["doublet_flag"] = adata.obs["doublet_score"] > 0.25
print(f"Cells with doublet score > 0.25: {int(adata.obs['doublet_flag'].sum()):,}", flush=True)

post = adata.obs.groupby(["sample", "label", "group"], observed=True).size().reset_index(name="cells_postQC")
post.to_csv(f"{OUT}/results/cells_per_sample_postQC.csv", index=False)
print(adata.obs.groupby("group", observed=True).size().to_string(), flush=True)

# ---- 3. Raw counts and highly variable genes ----
adata.layers["counts"] = adata.X.copy()
sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="seurat_v3", layer="counts")

# ---- 4. Normalize and log-transform (all genes kept) ----
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# ---- 5. Scale, PCA, neighbors, Louvain, UMAP on the 3,000 HVGs ----
hvg = adata[:, adata.var["highly_variable"]].copy()
sc.pp.scale(hvg, max_value=10)
sc.tl.pca(hvg, n_comps=30, svd_solver="arpack", random_state=SEED)
sc.pp.neighbors(hvg, n_neighbors=20, n_pcs=30, random_state=SEED)
sc.tl.louvain(hvg, resolution=0.8, random_state=SEED)
sc.tl.umap(hvg, random_state=SEED)
print(f"Louvain clusters at resolution 0.8: {hvg.obs['louvain'].nunique()} (paper: 35)", flush=True)

# Copy the results back to the full-gene object
adata.obs["louvain"] = hvg.obs["louvain"]
adata.obsm["X_pca"] = hvg.obsm["X_pca"]
adata.obsm["X_umap"] = hvg.obsm["X_umap"]
adata.obsp["distances"] = hvg.obsp["distances"]
adata.obsp["connectivities"] = hvg.obsp["connectivities"]
adata.uns["neighbors"] = hvg.uns["neighbors"]
adata.uns["pca"] = hvg.uns["pca"]
del hvg

# ---- 6. Cluster summaries ----
cl = adata.obs.groupby("louvain", observed=True).agg(
    cells=("sample", "size"),
    n_samples=("sample", "nunique"),
    pct_doublet_flag=("doublet_flag", lambda x: round(100 * x.mean(), 1)),
    median_doublet_score=("doublet_score", "median"),
    median_umis=("total_counts", "median"),
    median_genes=("n_genes_by_counts", "median"),
    median_pct_mt=("pct_counts_mt", "median"),
)
cl.to_csv(f"{OUT}/results/cluster_summary.csv")
print(cl.to_string(), flush=True)

by_group = pd.crosstab(adata.obs["louvain"], adata.obs["group"])
by_group.to_csv(f"{OUT}/results/cluster_by_group.csv")
pd.crosstab(adata.obs["louvain"], adata.obs["label"]).to_csv(f"{OUT}/results/cluster_by_sample.csv")

# ---- 7. Figures ----
plt.plot(np.arange(1, 31), adata.uns["pca"]["variance_ratio"], "o-")
plt.xlabel("PC"); plt.ylabel("Variance ratio"); plt.title("PCA elbow plot")
plt.savefig(f"{OUT}/figures/pca_elbow.png", dpi=150, bbox_inches="tight"); plt.close()

sc.pl.umap(adata, color="louvain", legend_loc="on data", legend_fontsize=7,
           frameon=False, save="_louvain.png", show=False)
sc.pl.umap(adata, color=["group", "sex"], frameon=False, save="_group_sex.png", show=False)
sc.pl.umap(adata, color="label", frameon=False, save="_sample.png", show=False)
sc.pl.umap(adata, color=["total_counts", "n_genes_by_counts", "pct_counts_mt", "doublet_score"],
           ncols=2, frameon=False, save="_qc.png", show=False)

markers = {
    "T cells": ["CD3E", "CD4", "IL7R", "CCR7", "CD8A", "GZMK"],
    "Treg": ["FOXP3", "IL2RA"],
    "NK": ["NKG7", "GNLY"],
    "B cells": ["MS4A1", "CD79A"],
    "Plasmablasts": ["JCHAIN", "MZB1"],
    "Classical mono": ["CD14", "LYZ", "S100A8", "S100A12"],
    "Non-classical mono": ["FCGR3A", "MS4A7"],
    "cDC": ["FCER1A", "CD1C", "CLEC10A"],
    "pDC": ["LILRA4"],
    "Platelets": ["PPBP", "PF4"],
    "RBC": ["HBB"],
    "Proliferating": ["MKI67"],
}
markers = {k: [g for g in v if g in adata.var_names] for k, v in markers.items()}
sc.pl.dotplot(adata, markers, groupby="louvain", standard_scale="var",
              save="_markers_by_cluster.png", show=False)

# ---- 8. Marker genes for each cluster ----
sc.tl.rank_genes_groups(adata, groupby="louvain", method="wilcoxon", corr_method="bonferroni")
top = sc.get.rank_genes_groups_df(adata, group=None)
top.groupby("group", observed=True).head(25).to_csv(f"{OUT}/results/cluster_markers_top25.csv", index=False)
print("\nTop 8 markers per cluster:", flush=True)
for g, df in top.groupby("group", observed=True):
    print(f"{g}: {', '.join(df.head(8)['names'])}", flush=True)

adata.write_h5ad(f"{OUT}/data/adata_clustered.h5ad")
print(f"\nSaved {OUT}/data/adata_clustered.h5ad")
