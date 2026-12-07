#!/usr/bin/env python3
"""Remove doublets and red blood cells, then re-cluster:
  1. remove clusters 19 and 24 (doublet clusters) and 26 (red blood cells) at resolution 0.8
  2. remove all remaining cells with a Scrublet doublet score > 0.25
  3. redo HVGs, scaling, PCA, neighbors, Louvain (0.8) and UMAP on the cleaned data."""
import matplotlib
matplotlib.use("Agg")
import numpy as np, pandas as pd, scanpy as sc, matplotlib.pyplot as plt

PROJ = "/courses/BINF6430.202710/students/hegde.shw/finalproject"
OUT = f"{PROJ}/scanpy"
sc.settings.figdir = f"{OUT}/figures"
sc.settings.verbosity = 2
sc.settings.set_figure_params(dpi=100, facecolor="white")
SEED = 0
REMOVE = {"19": "doublets (50% flagged)", "24": "doublets (82% flagged)", "26": "red blood cells"}

adata = sc.read_h5ad(f"{OUT}/data/adata_clustered.h5ad")
print(f"Loaded {adata.n_obs:,} cells", flush=True)

# ---- 1. Remove doublet and red blood cell clusters ----
adata.obs["louvain_initial"] = adata.obs["louvain"].astype(str)
removed = adata.obs[adata.obs["louvain_initial"].isin(REMOVE)]
summary = removed.groupby("louvain_initial").size().rename("cells").to_frame()
summary["reason"] = summary.index.map(REMOVE)
print("Removing clusters:\n" + summary.to_string(), flush=True)
pd.crosstab(removed["label"], removed["louvain_initial"]).to_csv(
    f"{OUT}/results/removed_cluster_cells_by_sample.csv")
adata = adata[~adata.obs["louvain_initial"].isin(REMOVE)].copy()
print(f"After removing clusters: {adata.n_obs:,} cells", flush=True)

# ---- 2. Remove remaining cells with doublet score > 0.25 (same cutoff for every sample) ----
flagged = adata.obs[adata.obs["doublet_flag"]]
pd.crosstab(flagged["label"], flagged["group"]).to_csv(
    f"{OUT}/results/removed_scrublet_cells_by_sample.csv")
print(f"Removing {len(flagged):,} more cells with doublet score > 0.25", flush=True)
print(flagged.groupby("group", observed=True).size().to_string(), flush=True)
adata = adata[~adata.obs["doublet_flag"]].copy()
print(f"Remaining: {adata.n_obs:,} cells (paper: 149,564)", flush=True)

# Drop clustering results from before cleaning (kept as louvain_initial)
for c in [c for c in adata.obs.columns if c.startswith("louvain_r")] + ["louvain"]:
    del adata.obs[c]
for k in ["neighbors", "rank_genes_groups", "louvain", "louvain_colors"]:
    adata.uns.pop(k, None)

post = adata.obs.groupby(["sample", "label", "group"], observed=True).size().reset_index(name="cells_clean")
post.to_csv(f"{OUT}/results/cells_per_sample_clean.csv", index=False)
print(adata.obs.groupby("group", observed=True).size().to_string(), flush=True)

# ---- 3. Re-cluster with the same settings ----
sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="seurat_v3", layer="counts")
hvg = adata[:, adata.var["highly_variable"]].copy()
sc.pp.scale(hvg, max_value=10)
sc.tl.pca(hvg, n_comps=30, svd_solver="arpack", random_state=SEED)
sc.pp.neighbors(hvg, n_neighbors=20, n_pcs=30, random_state=SEED)
sc.tl.louvain(hvg, resolution=0.8, random_state=SEED)
sc.tl.umap(hvg, random_state=SEED)
print(f"Louvain clusters after cleaning (resolution 0.8): {hvg.obs['louvain'].nunique()}", flush=True)

adata.obs["louvain"] = hvg.obs["louvain"]
adata.obsm["X_pca"] = hvg.obsm["X_pca"]
adata.obsm["X_umap"] = hvg.obsm["X_umap"]
adata.obsp["distances"] = hvg.obsp["distances"]
adata.obsp["connectivities"] = hvg.obsp["connectivities"]
adata.uns["neighbors"] = hvg.uns["neighbors"]
adata.uns["pca"] = hvg.uns["pca"]
del hvg

# ---- 4. Old clusters -> new clusters ----
mapping = pd.crosstab(adata.obs["louvain_initial"], adata.obs["louvain"])
mapping.to_csv(f"{OUT}/results/initial_vs_clean_clusters.csv")
print("\nWhere each old cluster went (new clusters holding >10% of its cells):", flush=True)
for old in sorted(mapping.index, key=int):
    row = mapping.loc[old]
    kids = row[row > 0.1 * row.sum()].sort_values(ascending=False)
    print(f"old {old} ({row.sum():,}) -> " + ", ".join(f"new {k} ({v:,})" for k, v in kids.items()), flush=True)

# ---- 5. Cluster summary ----
cl = adata.obs.groupby("louvain", observed=True).agg(
    cells=("sample", "size"),
    n_samples=("sample", "nunique"),
    top_sample=("label", lambda x: x.value_counts().index[0]),
    top_sample_pct=("label", lambda x: round(100 * x.value_counts(normalize=True).iloc[0], 1)),
    median_doublet_score=("doublet_score", "median"),
    median_umis=("total_counts", "median"),
    median_genes=("n_genes_by_counts", "median"),
    median_pct_mt=("pct_counts_mt", "median"),
)
cl.to_csv(f"{OUT}/results/cluster_summary_clean.csv")
print("\n" + cl.to_string(), flush=True)
pd.crosstab(adata.obs["louvain"], adata.obs["group"]).to_csv(f"{OUT}/results/cluster_by_group_clean.csv")
pd.crosstab(adata.obs["louvain"], adata.obs["label"]).to_csv(f"{OUT}/results/cluster_by_sample_clean.csv")

# ---- 6. Figures ----
sc.pl.umap(adata, color="louvain", legend_loc="on data", legend_fontsize=7,
           frameon=False, save="_clean_louvain.png", show=False)
sc.pl.umap(adata, color="louvain_initial", legend_loc="on data", legend_fontsize=7,
           frameon=False, save="_clean_initial_clusters.png", show=False)
sc.pl.umap(adata, color=["group", "sex"], frameon=False, save="_clean_group_sex.png", show=False)
sc.pl.umap(adata, color="label", frameon=False, save="_clean_sample.png", show=False)
sc.pl.umap(adata, color=["total_counts", "n_genes_by_counts", "pct_counts_mt", "doublet_score"],
           ncols=2, frameon=False, save="_clean_qc.png", show=False)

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
    "Proliferating": ["MKI67"],
}
markers = {k: [g for g in v if g in adata.var_names] for k, v in markers.items()}
sc.pl.dotplot(adata, markers, groupby="louvain", standard_scale="var",
              save="_clean_markers_by_cluster.png", show=False)

# ---- 7. Marker genes ----
sc.tl.rank_genes_groups(adata, groupby="louvain", method="wilcoxon", corr_method="bonferroni")
top = sc.get.rank_genes_groups_df(adata, group=None)
top.groupby("group", observed=True).head(25).to_csv(
    f"{OUT}/results/cluster_markers_top25_clean.csv", index=False)
print("\nTop 8 markers per cluster:", flush=True)
for g, df in top.groupby("group", observed=True):
    print(f"{g}: {', '.join(df.head(8)['names'])}", flush=True)

adata.write_h5ad(f"{OUT}/data/adata_clean.h5ad")
print(f"\nSaved {OUT}/data/adata_clean.h5ad")
