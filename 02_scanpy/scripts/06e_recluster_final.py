#!/usr/bin/env python3
"""Paper order, steps 3-4: remove the chosen doublet clusters from the pre-removal SNN
clustering, then re-cluster the remaining cells with regression + SNN (paper settings).
Usage: python 06e_recluster_final.py 20,28,29,31,32,33   (SNN cluster numbers to remove)"""
import sys, os, random
import matplotlib; matplotlib.use("Agg")
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc, anndata as ad
import igraph as ig, celltypist, matplotlib.pyplot as plt

REMOVE = [c.strip() for c in sys.argv[1].split(",") if c.strip()]
OUT = "/scratch/hegde.shw/ipf_scanpy"
sc.settings.figdir = f"{OUT}/figures"
SEED, K, RES = 0, 20, 0.8
pd.set_option("display.width", 250)

adata = sc.read_h5ad("/scratch/hegde.shw/scanpy_data/adata_clustered.h5ad")
pre = sc.read_h5ad(f"{OUT}/data/snn_pre_obs.h5ad").obs
assert (pre.index == adata.obs_names).all(), "cell order differs"
adata.obs["snn_pre"] = pre["snn_pre"].astype(str).values
adata.obs["earlier_label"] = pre["earlier_label"].values

# ---- Step 3: remove the doublet clusters (paper: clusters only) ----
removed = adata.obs[adata.obs["snn_pre"].isin(REMOVE)]
print(f"Removing SNN clusters {REMOVE}: {len(removed):,} cells", flush=True)
print(removed.groupby("snn_pre").size().to_string())
pd.crosstab(removed["label"], removed["snn_pre"]).to_csv(f"{OUT}/results/final_removed_cells_by_sample.csv")
adata = adata[~adata.obs["snn_pre"].isin(REMOVE)].copy()
print(f"Remaining: {adata.n_obs:,} cells (paper: 149,564)", flush=True)
print(adata.obs.groupby("group", observed=True).size().to_string())
n_high = int((adata.obs["doublet_score"] > 0.25).sum())
print(f"Cells left with Scrublet score > 0.25 (kept, as in the paper): {n_high:,}", flush=True)
for c in [c for c in adata.obs.columns if c.startswith("louvain")]:
    del adata.obs[c]
for k in ["neighbors", "rank_genes_groups", "louvain", "louvain_colors", "pca", "umap"]:
    adata.uns.pop(k, None)

# ---- Step 4: re-cluster with regression + SNN ----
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

def louvain(res, starts):
    best, best_q = None, -np.inf
    for i in range(starts):
        random.seed(SEED + i)
        part = g.community_multilevel(weights="weight", resolution=res)
        q = g.modularity(part.membership, weights="weight", resolution=res)
        if q > best_q:
            best, best_q = part.membership, q
    lab = pd.Series(best)
    lab = lab.map({o: n for n, o in enumerate(lab.value_counts().index)})
    return pd.Categorical(lab.astype(str).values, categories=[str(i) for i in range(lab.max() + 1)])

sweep = []
for r in [0.4, 0.6, 0.8, 1.0, 1.2, 1.4]:
    adata.obs[f"final_r{r}"] = louvain(r, 10 if r == RES else 3)
    n = adata.obs[f"final_r{r}"].nunique()
    sweep.append({"resolution": r, "n_clusters": n})
    print(f"  resolution {r}: {n} clusters", flush=True)
sweep = pd.DataFrame(sweep); sweep.to_csv(f"{OUT}/results/final_resolution_sweep.csv", index=False)
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(sweep["resolution"], sweep["n_clusters"], "o-"); ax.axhline(35, color="red", ls="--", label="Paper (35)")
ax.set_xlabel("Louvain resolution"); ax.set_ylabel("Number of clusters"); ax.legend()
plt.savefig(f"{OUT}/figures/final_resolution_vs_clusters.png", dpi=150, bbox_inches="tight"); plt.close()

adata.obs["louvain_final"] = adata.obs[f"final_r{RES}"]
n = adata.obs["louvain_final"].nunique()
print(f"\nFinal clustering (SNN, resolution {RES}): {n} clusters (paper: 35)", flush=True)

# ---- Cluster summary for annotation ----
o = adata.obs; grp = o.groupby("louvain_final", observed=True)
lab_ct = pd.crosstab(o["louvain_final"], o["earlier_label"])
smp = pd.crosstab(o["louvain_final"], o["label"])
summary = pd.DataFrame({
    "cells": lab_ct.sum(axis=1), "earlier_label": lab_ct.idxmax(axis=1),
    "purity_pct": (100 * lab_ct.max(axis=1) / lab_ct.sum(axis=1)).round(1),
    "median_doublet_score": grp["doublet_score"].median().round(3),
    "pct_score_over_0.25": (100 * grp["doublet_score"].apply(lambda x: (x > 0.25).mean())).round(1),
    "median_umis": grp["total_counts"].median(), "median_pct_mt": grp["pct_counts_mt"].median().round(1),
    "top_sample": smp.idxmax(axis=1), "top_sample_pct": (100 * smp.max(axis=1) / smp.sum(axis=1)).round(1)})
pred = celltypist.annotate(adata, model=os.path.expanduser("~/.celltypist/data/models/Immune_All_Low.pkl"),
                           majority_voting=True, over_clustering="louvain_final")
adata.obs["celltypist_final"] = pred.predicted_labels["majority_voting"].values
summary["celltypist_label"] = adata.obs.groupby("louvain_final", observed=True)["celltypist_final"] \
                                       .agg(lambda x: x.value_counts().index[0])
sc.tl.rank_genes_groups(adata, groupby="louvain_final", method="wilcoxon", corr_method="bonferroni")
top = sc.get.rank_genes_groups_df(adata, group=None)
top.groupby("group", observed=True).head(25).to_csv(f"{OUT}/results/final_cluster_markers_top25.csv", index=False)
summary["top_markers"] = top.groupby("group", observed=True)["names"].apply(lambda x: ", ".join(x.head(6)))
summary.to_csv(f"{OUT}/results/final_cluster_summary.csv")
print("\nFinal clusters:\n" + summary.to_string(), flush=True)

# ---- UMAP, figures, save ----
sc.tl.umap(hvg, random_state=SEED)
adata.obsm["X_pca"] = hvg.obsm["X_pca"]; adata.obsm["X_umap"] = hvg.obsm["X_umap"]
sc.pl.umap(adata, color="louvain_final", legend_loc="on data", legend_fontsize=6, frameon=False,
           title=f"Final clusters ({n})", save="_final_louvain.png", show=False)
sc.pl.umap(adata, color="earlier_label", legend_loc="on data", legend_fontsize=5, frameon=False,
           save="_final_earlier_labels.png", show=False)
sc.pl.umap(adata, color=["group", "sex"], frameon=False, save="_final_group_sex.png", show=False)
sc.pl.umap(adata, color="label", frameon=False, save="_final_sample.png", show=False)
sc.pl.umap(adata, color=["total_counts", "n_genes_by_counts", "pct_counts_mt", "doublet_score"],
           ncols=2, frameon=False, save="_final_qc.png", show=False)
markers = {"T": ["CD3E", "CD4", "CD8A", "CD8B", "IL7R", "CCR7", "GZMK"], "MAIT": ["KLRB1", "TRDV2"],
           "Treg": ["FOXP3", "IL2RA"], "NK": ["NKG7", "GNLY"], "B": ["MS4A1", "CD79A"],
           "Plasma": ["JCHAIN", "MZB1"], "cMono": ["CD14", "LYZ", "S100A8", "S100A12"],
           "ncMono": ["FCGR3A", "MS4A7"], "cDC": ["FCER1A", "CD1C"], "pDC": ["LILRA4"],
           "Plt": ["PPBP", "PF4"], "RBC": ["HBB"], "Prolif": ["MKI67"]}
markers = {k: [x for x in v if x in adata.var_names] for k, v in markers.items()}
sc.pl.dotplot(adata, markers, groupby="louvain_final", standard_scale="var",
              save="_final_markers.png", show=False)
adata.write_h5ad(f"{OUT}/data/adata_clean_final.h5ad")
print(f"\nSaved {OUT}/data/adata_clean_final.h5ad\nDone")
