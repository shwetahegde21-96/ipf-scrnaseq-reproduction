#!/usr/bin/env python3
"""Paper order, step A: regress % mito + SNN Louvain (0.8) on all QC-filtered cells,
before any doublet removal. Summarize clusters so doublet clusters can be identified."""
import matplotlib
matplotlib.use("Agg")
import os, random
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc, anndata as ad
import igraph as ig, celltypist

OUT = "/scratch/hegde.shw/ipf_scanpy"
sc.settings.figdir = f"{OUT}/figures"
SEED, K, RES = 0, 20, 0.8
pd.set_option("display.width", 250)

adata = sc.read_h5ad("/scratch/hegde.shw/scanpy_data/adata_clustered.h5ad")   # 161,076 QC-filtered cells
print(f"Loaded {adata.n_obs:,} cells (before doublet removal)", flush=True)

# What happened to each cell in the earlier analysis
ann = sc.read_h5ad(f"{OUT}/data/adata_annotated.h5ad", backed="r").obs[["cell_type"]]
old = adata.obs["louvain"].astype(str)
fate = pd.Series("kept", index=adata.obs_names)
fate[adata.obs["doublet_flag"].values] = "removed: score > 0.25"
fate[old.isin(["19", "24"]).values] = "removed: doublet cluster"
fate[(old == "26").values] = "removed: red blood cells"
adata.obs["earlier_fate"] = fate.values
adata.obs["earlier_label"] = ann["cell_type"].astype(str).reindex(adata.obs_names).fillna(fate).values

# ---- Regress % mito, scale, PCA, SNN graph, Louvain (paper settings) ----
sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="seurat_v3", layer="counts")
hvg = adata[:, adata.var["highly_variable"]].copy()
sc.pp.regress_out(hvg, ["pct_counts_mt"])
sc.pp.scale(hvg, max_value=10)
sc.tl.pca(hvg, n_comps=30, svd_solver="arpack", random_state=SEED)
sc.pp.neighbors(hvg, n_neighbors=K, n_pcs=30, random_state=SEED, transformer="sklearn")
knn = (hvg.obsp["distances"] > 0).astype(np.float32)
knn = knn + sp.identity(hvg.n_obs, format="csr", dtype=np.float32)
snn = (knn @ knn.T).tocsr()
snn.data = snn.data / (2 * K - snn.data)
snn.data[snn.data < 1 / 15] = 0
snn.setdiag(0); snn.eliminate_zeros()
up = sp.triu(snn, k=1).tocoo()
g = ig.Graph(n=hvg.n_obs, edges=list(zip(up.row.tolist(), up.col.tolist())), directed=False)
g.es["weight"] = up.data.tolist()
best, best_q = None, -np.inf
for i in range(10):
    random.seed(SEED + i)
    part = g.community_multilevel(weights="weight", resolution=RES)
    q = g.modularity(part.membership, weights="weight", resolution=RES)
    if q > best_q:
        best, best_q = part.membership, q
lab = pd.Series(best)
lab = lab.map({o: n for n, o in enumerate(lab.value_counts().index)})
adata.obs["snn_pre"] = pd.Categorical(lab.astype(str).values, categories=[str(i) for i in range(lab.max() + 1)])
print(f"\nSNN clusters before doublet removal: {adata.obs['snn_pre'].nunique()} "
      f"(teammate: 33, paper: 35)", flush=True)

# ---- Cluster summary to find doublet clusters ----
o = adata.obs
grp = o.groupby("snn_pre", observed=True)
lab_ct = pd.crosstab(o["snn_pre"], o["earlier_label"])
smp = pd.crosstab(o["snn_pre"], o["label"])
summary = pd.DataFrame({
    "cells": lab_ct.sum(axis=1),
    "earlier_label": lab_ct.idxmax(axis=1),
    "purity_pct": (100 * lab_ct.max(axis=1) / lab_ct.sum(axis=1)).round(1),
    "pct_in_old_doublet_clusters": (100 * grp["earlier_fate"].apply(lambda x: (x == "removed: doublet cluster").mean())).round(1),
    "pct_score_over_0.25": (100 * grp["doublet_score"].apply(lambda x: (x > 0.25).mean())).round(1),
    "median_doublet_score": grp["doublet_score"].median().round(3),
    "median_umis": grp["total_counts"].median(),
    "median_genes": grp["n_genes_by_counts"].median(),
    "median_pct_mt": grp["pct_counts_mt"].median().round(1),
    "top_sample": smp.idxmax(axis=1),
    "top_sample_pct": (100 * smp.max(axis=1) / smp.sum(axis=1)).round(1),
})
pred = celltypist.annotate(adata, model=os.path.expanduser("~/.celltypist/data/models/Immune_All_Low.pkl"),
                           majority_voting=True, over_clustering="snn_pre")
adata.obs["celltypist_pre"] = pred.predicted_labels["majority_voting"].values
summary["celltypist_label"] = adata.obs.groupby("snn_pre", observed=True)["celltypist_pre"] \
                                       .agg(lambda x: x.value_counts().index[0])
sc.tl.rank_genes_groups(adata, groupby="snn_pre", method="wilcoxon", corr_method="bonferroni")
top = sc.get.rank_genes_groups_df(adata, group=None)
top.groupby("group", observed=True).head(25).to_csv(f"{OUT}/results/snn_pre_cluster_markers_top25.csv", index=False)
summary["top_markers"] = top.groupby("group", observed=True)["names"].apply(lambda x: ", ".join(x.head(6)))
summary.to_csv(f"{OUT}/results/snn_pre_cluster_summary.csv")
print("\nSNN clusters before doublet removal:\n" + summary.to_string(), flush=True)

print("\nWhere the cells removed earlier ended up:")
for f in ["removed: doublet cluster", "removed: red blood cells", "removed: score > 0.25"]:
    where = o.loc[o["earlier_fate"] == f, "snn_pre"].value_counts(normalize=True).head(4) * 100
    print(f"  {f:26s} -> " + ", ".join(f"{k} ({v:.0f}%)" for k, v in where.items()))

# ---- Figures and saved labels ----
sc.tl.umap(hvg, random_state=SEED)
hvg.obs["snn_pre"] = adata.obs["snn_pre"].values
hvg.obs["earlier_fate"] = adata.obs["earlier_fate"].values
sc.pl.umap(hvg, color="snn_pre", legend_loc="on data", legend_fontsize=6, frameon=False,
           title="SNN clusters before doublet removal", save="_snn_pre_louvain.png", show=False)
sc.pl.umap(hvg, color=["doublet_score", "earlier_fate"], frameon=False, save="_snn_pre_doublets.png", show=False)
sc.pl.umap(hvg, color=["total_counts", "pct_counts_mt"], frameon=False, save="_snn_pre_qc.png", show=False)
markers = {"T": ["CD3E", "CD4", "CD8A", "IL7R", "CCR7", "GZMK"], "Treg": ["FOXP3"], "NK": ["NKG7", "GNLY"],
           "B": ["MS4A1", "CD79A"], "Plasma": ["JCHAIN", "MZB1"], "cMono": ["CD14", "LYZ", "S100A8"],
           "ncMono": ["FCGR3A", "MS4A7"], "cDC": ["FCER1A", "CD1C"], "pDC": ["LILRA4"],
           "Plt": ["PPBP", "PF4"], "RBC": ["HBB"], "Prolif": ["MKI67"]}
sc.pl.dotplot(adata, markers, groupby="snn_pre", standard_scale="var", save="_snn_pre_markers.png", show=False)
small = ad.AnnData(obs=adata.obs[["snn_pre", "earlier_fate", "earlier_label", "celltypist_pre",
                                  "doublet_score", "label", "group"]].copy(),
                   obsm={"X_umap": hvg.obsm["X_umap"]})
small.write_h5ad(f"{OUT}/data/snn_pre_obs.h5ad")
print(f"\nSaved {OUT}/data/snn_pre_obs.h5ad")
print("Done")
