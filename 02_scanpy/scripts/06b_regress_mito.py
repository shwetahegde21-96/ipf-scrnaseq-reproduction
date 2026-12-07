#!/usr/bin/env python3
"""Check: re-cluster with % mitochondrial regressed out (as in the paper),
label the new clusters, and compare cell types and composition with our main analysis."""
import matplotlib
matplotlib.use("Agg")
import os
import numpy as np, pandas as pd, scanpy as sc, anndata as ad, matplotlib.pyplot as plt
import celltypist

OUT = "/scratch/hegde.shw/ipf_scanpy"
sc.settings.figdir = f"{OUT}/figures"
SEED = 0
adata = sc.read_h5ad(f"{OUT}/data/adata_annotated.h5ad")
print(f"Loaded {adata.n_obs:,} cells", flush=True)

# ---- 1. Same steps as before, plus regression of % mitochondrial before scaling ----
hvg = adata[:, adata.var["highly_variable"]].copy()
sc.pp.regress_out(hvg, ["pct_counts_mt"])
sc.pp.scale(hvg, max_value=10)
sc.tl.pca(hvg, n_comps=30, svd_solver="arpack", random_state=SEED)
sc.pp.neighbors(hvg, n_neighbors=20, n_pcs=30, random_state=SEED)
sc.tl.louvain(hvg, resolution=0.8, random_state=SEED, key_added="louvain_reg")
sc.tl.umap(hvg, random_state=SEED)
print(f"\nClusters with mito regression: {hvg.obs['louvain_reg'].nunique()} "
      f"(without: 24, teammate SNN + regression: 33, paper: 35)", flush=True)

# ---- 2. Label new clusters from our existing cell types ----
ct = pd.crosstab(hvg.obs["louvain_reg"], hvg.obs["cell_type"])
best = ct.idxmax(axis=1)
purity = (100 * ct.max(axis=1) / ct.sum(axis=1)).round(1)
mapping = pd.DataFrame({"cells": ct.sum(axis=1), "our_label": best, "purity_pct": purity})

# ---- 3. CellTypist majority vote on the new clusters ----
adata.obs["louvain_reg"] = hvg.obs["louvain_reg"].values
pred = celltypist.annotate(adata, model=os.path.expanduser("~/.celltypist/data/models/Immune_All_Low.pkl"),
                           majority_voting=True, over_clustering="louvain_reg")
hvg.obs["celltypist_reg"] = pred.predicted_labels["majority_voting"].values
mapping["celltypist_label"] = hvg.obs.groupby("louvain_reg", observed=True)["celltypist_reg"] \
                                     .agg(lambda x: x.value_counts().index[0])
mapping.to_csv(f"{OUT}/results/regressed_clusters_check.csv")
pd.set_option("display.width", 200)
print("\nNew clusters: our label, purity, and CellTypist label:\n" + mapping.to_string(), flush=True)
print("\nClusters to check by hand (purity below 80%):")
low = mapping[mapping["purity_pct"] < 80]
print(low.to_string() if len(low) else "  none", flush=True)

# ---- 4. Where did the flagged clusters go? ----
print("\nWhere the flagged clusters went:")
for note in ["lower quality", "S17 steroid response", "P09 stress response", "mostly P10",
             "mostly P08", "mostly C32"]:
    cells = hvg.obs["cluster_note"] == note
    where = hvg.obs.loc[cells, "louvain_reg"].value_counts(normalize=True).head(3) * 100
    print(f"  {note:22s} -> " + ", ".join(f"new {k} ({v:.0f}%)" for k, v in where.items()))

# ---- 5. Do cells keep their cell type? ----
hvg.obs["cell_type_reg"] = hvg.obs["louvain_reg"].map(best).astype(str)
same = (hvg.obs["cell_type_reg"] == hvg.obs["cell_type"].astype(str)).mean() * 100
print(f"\nCells keeping the same cell type: {same:.1f}%")
pd.crosstab(hvg.obs["cell_type"], hvg.obs["cell_type_reg"]).to_csv(
    f"{OUT}/results/cell_type_vs_regressed_cell_type.csv")

# ---- 6. Composition: with vs without regression ----
order = ["Control", "Stable IPF", "Progressive IPF"]
rows = []
for col, name in [("cell_type", "without regression"), ("cell_type_reg", "with regression")]:
    pct = pd.crosstab(hvg.obs["sample"], hvg.obs[col], normalize="index") * 100
    pct["group"] = hvg.obs.groupby("sample", observed=True)["group"].first()
    for cell in ["Classical monocytes", "Tregs"]:
        if cell in pct.columns:
            means = pct.groupby("group")[cell].mean()
            rows.append({"analysis": name, "cell_type": cell, **{g: round(means[g], 1) for g in order}})
comp = pd.DataFrame(rows)
comp.to_csv(f"{OUT}/results/composition_with_vs_without_regression.csv", index=False)
print("\nMean % of PBMCs (paper: monocytes 17.9 / 25.2 / 32.1; Tregs stable 1.1, progressive 1.8):")
print(comp.to_string(index=False))

# ---- 7. Figures and saved labels ----
hvg.obs[["louvain_reg", "cell_type_reg", "celltypist_reg"]].to_csv(f"{OUT}/results/regressed_labels_per_cell.csv")
sc.pl.umap(hvg, color="louvain_reg", legend_loc="on data", legend_fontsize=7,
           frameon=False, save="_regressed_louvain.png", show=False)
sc.pl.umap(hvg, color=["cell_type", "cluster_note"], frameon=False,
           save="_regressed_cell_type.png", show=False)
markers = {"T": ["CD3E", "CD4", "IL7R", "CCR7", "CD8A", "GZMK"], "Treg": ["FOXP3", "IL2RA"],
           "NK": ["NKG7", "GNLY"], "B": ["MS4A1", "CD79A"], "Plasma": ["JCHAIN", "MZB1"],
           "cMono": ["CD14", "LYZ", "S100A8", "S100A12"], "ncMono": ["FCGR3A", "MS4A7"],
           "cDC": ["FCER1A", "CD1C"], "pDC": ["LILRA4"], "Plt": ["PPBP", "PF4"], "Prolif": ["MKI67"]}
sc.pl.dotplot(adata, markers, groupby="louvain_reg", standard_scale="var",
              save="_regressed_markers.png", show=False)

# ---- 8. More figures after regression ----
hvg.obs["cell_type_reg"] = hvg.obs["cell_type_reg"].astype("category")
sc.pl.umap(hvg, color="cell_type_reg", legend_loc="on data", legend_fontsize=6, frameon=False,
           title="Cell types after regression", save="_regressed_cell_type_new.png", show=False)
sc.pl.umap(hvg, color="celltypist_reg", frameon=False, title="CellTypist (after regression)",
           save="_regressed_celltypist.png", show=False)
sc.pl.umap(hvg, color=["group", "sex"], frameon=False, save="_regressed_group_sex.png", show=False)
sc.pl.umap(hvg, color="label", frameon=False, save="_regressed_sample.png", show=False)
sc.pl.umap(hvg, color=["total_counts", "n_genes_by_counts", "pct_counts_mt", "doublet_score"],
           ncols=2, frameon=False, save="_regressed_qc.png", show=False)
adata.obs["cell_type_reg"] = hvg.obs["cell_type_reg"].values
sc.pl.dotplot(adata, markers, groupby="cell_type_reg", standard_scale="var",
              save="_regressed_cell_type_markers.png", show=False)

fig, axes = plt.subplots(1, 2, figsize=(16, 7))
sc.pl.embedding(adata, basis="X_umap", color="cell_type", ax=axes[0], show=False, frameon=False,
                legend_loc="on data", legend_fontsize=5, title="Without regression")
sc.pl.embedding(hvg, basis="X_umap", color="cell_type_reg", ax=axes[1], show=False, frameon=False,
                legend_loc="on data", legend_fontsize=5, title="With regression")
plt.tight_layout(); plt.savefig(f"{OUT}/figures/regression_comparison_cell_type.png", dpi=150); plt.close()

colors = {"Control": "tab:blue", "Stable IPF": "tab:orange", "Progressive IPF": "tab:red"}
fig, axes = plt.subplots(2, 2, figsize=(10, 8))
for r, (col, name) in enumerate([("cell_type", "without regression"), ("cell_type_reg", "with regression")]):
    pct = pd.crosstab(hvg.obs["sample"], hvg.obs[col], normalize="index") * 100
    pct["group"] = hvg.obs.groupby("sample", observed=True)["group"].first()
    for c, cell in enumerate(["Classical monocytes", "Tregs"]):
        ax = axes[r, c]
        vals = [pct.loc[pct["group"] == g, cell] if cell in pct else pd.Series(dtype=float) for g in order]
        ax.boxplot(vals, widths=0.5, showfliers=False)
        for i, (g, v) in enumerate(zip(order, vals)):
            ax.scatter(np.random.normal(i + 1, 0.05, len(v)), v, s=16, color=colors[g], zorder=3)
        ax.set_xticks([1, 2, 3], ["Control", "Stable", "Progressive"])
        ax.set_title(f"{cell} ({name})", fontsize=10); ax.set_ylabel("% of PBMCs")
plt.tight_layout(); plt.savefig(f"{OUT}/figures/regression_comparison_composition.png", dpi=150); plt.close()

small = ad.AnnData(obs=hvg.obs.copy(), obsm={"X_umap": hvg.obsm["X_umap"], "X_pca": hvg.obsm["X_pca"]})
small.write_h5ad(f"{OUT}/data/regressed_obs_umap.h5ad")
print(f"Saved {OUT}/data/regressed_obs_umap.h5ad", flush=True)
print("\nDone")
