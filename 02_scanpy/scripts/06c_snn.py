#!/usr/bin/env python3
"""Check: paper-style clustering on the already-cleaned cells: regress % mito, scale, PCA (30),
Seurat-style SNN graph (k=20, Jaccard, prune < 1/15), Louvain at 0.8, plus a resolution sweep."""
import matplotlib
matplotlib.use("Agg")
import os, random
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc, anndata as ad
import igraph as ig, celltypist, matplotlib.pyplot as plt

OUT = "/scratch/hegde.shw/ipf_scanpy"
sc.settings.figdir = f"{OUT}/figures"
SEED, K, RES = 0, 20, 0.8
pd.set_option("display.width", 220)
adata = sc.read_h5ad(f"{OUT}/data/adata_annotated.h5ad")
print(f"Loaded {adata.n_obs:,} cells", flush=True)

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
print(f"SNN graph: {snn.nnz // 2:,} edges", flush=True)

def louvain(res, starts):
    best, best_q = None, -np.inf
    for i in range(starts):
        random.seed(SEED + i)
        part = g.community_multilevel(weights="weight", resolution=res)
        q = g.modularity(part.membership, weights="weight", resolution=res)
        if q > best_q:
            best, best_q = part.membership, q
    lab = pd.Series(best)
    lab = lab.map({old: new for new, old in enumerate(lab.value_counts().index)})
    return pd.Categorical(lab.astype(str).values, categories=[str(i) for i in range(lab.max() + 1)])

sweep = []
for r in [0.4, 0.6, 0.8, 1.0, 1.2, 1.4]:
    key = f"snn_r{r}"
    hvg.obs[key] = louvain(r, starts=10 if r == RES else 3)
    sizes = hvg.obs[key].value_counts()
    sweep.append({"resolution": r, "n_clusters": len(sizes), "smallest_cluster": int(sizes.min())})
    print(f"  resolution {r}: {len(sizes)} clusters", flush=True)
sweep = pd.DataFrame(sweep)
sweep.to_csv(f"{OUT}/results/snn_resolution_sweep.csv", index=False)
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(sweep["resolution"], sweep["n_clusters"], "o-", label="SNN graph (this run)")
ax.axhline(35, color="red", linestyle="--", label="Paper (35)")
ax.set_xlabel("Louvain resolution"); ax.set_ylabel("Number of clusters"); ax.legend()
plt.savefig(f"{OUT}/figures/snn_resolution_vs_clusters.png", dpi=150, bbox_inches="tight"); plt.close()

hvg.obs["louvain_snn"] = hvg.obs[f"snn_r{RES}"]
n = hvg.obs["louvain_snn"].nunique()
print(f"\nMain clustering, SNN at {RES}: {n} clusters (Scanpy graph: 24, paper: 35)", flush=True)

ct = pd.crosstab(hvg.obs["louvain_snn"], hvg.obs["cell_type"])
smp = pd.crosstab(hvg.obs["louvain_snn"], hvg.obs["label"])
summary = pd.DataFrame({
    "cells": ct.sum(axis=1),
    "earlier_label": ct.idxmax(axis=1),
    "purity_pct": (100 * ct.max(axis=1) / ct.sum(axis=1)).round(1),
    "top_sample": smp.idxmax(axis=1),
    "top_sample_pct": (100 * smp.max(axis=1) / smp.sum(axis=1)).round(1),
    "median_umis": hvg.obs.groupby("louvain_snn", observed=True)["total_counts"].median(),
    "median_pct_mt": hvg.obs.groupby("louvain_snn", observed=True)["pct_counts_mt"].median().round(1),
    "median_doublet_score": hvg.obs.groupby("louvain_snn", observed=True)["doublet_score"].median().round(3),
})
adata.obs["louvain_snn"] = hvg.obs["louvain_snn"].values
pred = celltypist.annotate(adata, model=os.path.expanduser("~/.celltypist/data/models/Immune_All_Low.pkl"),
                           majority_voting=True, over_clustering="louvain_snn")
adata.obs["celltypist_snn"] = pred.predicted_labels["majority_voting"].values
summary["celltypist_label"] = adata.obs.groupby("louvain_snn", observed=True)["celltypist_snn"] \
                                       .agg(lambda x: x.value_counts().index[0])
sc.tl.rank_genes_groups(adata, groupby="louvain_snn", method="wilcoxon", corr_method="bonferroni")
top = sc.get.rank_genes_groups_df(adata, group=None)
top.groupby("group", observed=True).head(25).to_csv(f"{OUT}/results/snn_cluster_markers_top25.csv", index=False)
summary["top_markers"] = top.groupby("group", observed=True)["names"].apply(lambda x: ", ".join(x.head(6)))
summary.to_csv(f"{OUT}/results/snn_cluster_summary.csv")
print("\nSNN clusters:\n" + summary.to_string(), flush=True)

print("\nHow our earlier cell types split across SNN clusters (>10% of their cells):")
split = pd.crosstab(hvg.obs["cell_type"], hvg.obs["louvain_snn"])
for cell, row in split.iterrows():
    parts = row[row > 0.1 * row.sum()]
    print(f"  {cell:30s} -> " + ", ".join(f"{k} ({100 * v / row.sum():.0f}%)" for k, v in parts.items()))

sc.tl.umap(hvg, random_state=SEED)
adata.obsm["X_umap_snn"] = hvg.obsm["X_umap"]
sc.pl.umap(hvg, color="louvain_snn", legend_loc="on data", legend_fontsize=6, frameon=False,
           title=f"SNN Louvain, resolution {RES} ({n} clusters)", save="_snn_louvain.png", show=False)
sc.pl.umap(hvg, color="cell_type", legend_loc="on data", legend_fontsize=5, frameon=False,
           title="Earlier cell types on the SNN UMAP", save="_snn_cell_type.png", show=False)
sc.pl.umap(hvg, color=["group", "sex"], frameon=False, save="_snn_group_sex.png", show=False)
sc.pl.umap(hvg, color="label", frameon=False, save="_snn_sample.png", show=False)
sc.pl.umap(hvg, color=["total_counts", "n_genes_by_counts", "pct_counts_mt", "doublet_score"],
           ncols=2, frameon=False, save="_snn_qc.png", show=False)
sc.pl.umap(hvg, color=[f"snn_r{r}" for r in sweep["resolution"]], ncols=3, legend_loc="on data",
           legend_fontsize=5, frameon=False, save="_snn_resolutions.png", show=False)
markers = {"T": ["CD3E", "CD4", "IL7R", "CCR7", "CD8A", "GZMK"], "Treg": ["FOXP3", "IL2RA"],
           "NK": ["NKG7", "GNLY"], "B": ["MS4A1", "CD79A"], "Plasma": ["JCHAIN", "MZB1"],
           "cMono": ["CD14", "LYZ", "S100A8", "S100A12"], "ncMono": ["FCGR3A", "MS4A7", "CD14"],
           "cDC": ["FCER1A", "CD1C", "CLEC10A"], "pDC": ["LILRA4"], "Plt": ["PPBP", "PF4"],
           "Prolif": ["MKI67"]}
sc.pl.dotplot(adata, markers, groupby="louvain_snn", standard_scale="var",
              save="_snn_markers.png", show=False)
small = ad.AnnData(obs=hvg.obs.copy(), obsm={"X_umap": hvg.obsm["X_umap"], "X_pca": hvg.obsm["X_pca"]})
small.obs["celltypist_snn"] = adata.obs["celltypist_snn"].values
small.write_h5ad(f"{OUT}/data/snn_obs_umap.h5ad")
print(f"\nSaved {OUT}/data/snn_obs_umap.h5ad")
print("Done")
