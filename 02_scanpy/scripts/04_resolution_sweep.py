#!/usr/bin/env python3
"""Run Louvain clustering at several resolutions on the existing neighbor graph
and compare the number of clusters (like FindClusters at several resolutions in Seurat)."""
import matplotlib
matplotlib.use("Agg")
import pandas as pd, scanpy as sc, matplotlib.pyplot as plt

PROJ = "/courses/BINF6430.202710/students/hegde.shw/finalproject"
OUT = f"{PROJ}/scanpy"
sc.settings.figdir = f"{OUT}/figures"
sc.settings.set_figure_params(dpi=80, facecolor="white")
SEED = 0
RESOLUTIONS = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 2.0]

adata = sc.read_h5ad(f"{OUT}/data/adata_clustered.h5ad")
print(f"Loaded {adata.n_obs:,} cells", flush=True)

rows = []
for r in RESOLUTIONS:
    key = f"louvain_r{r}"
    sc.tl.louvain(adata, resolution=r, random_state=SEED, key_added=key)
    n = adata.obs[key].nunique()
    sizes = adata.obs[key].value_counts()
    rows.append({"resolution": r, "n_clusters": n,
                 "largest_cluster": int(sizes.max()), "smallest_cluster": int(sizes.min())})
    print(f"resolution {r}: {n} clusters (largest {sizes.max():,}, smallest {sizes.min():,} cells)", flush=True)

summary = pd.DataFrame(rows)
summary.to_csv(f"{OUT}/results/louvain_resolution_sweep.csv", index=False)
print("\n" + summary.to_string(index=False))

# Number of clusters vs resolution
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(summary["resolution"], summary["n_clusters"], "o-")
ax.axhline(35, color="red", linestyle="--", label="Paper (35 clusters)")
ax.set_xlabel("Louvain resolution"); ax.set_ylabel("Number of clusters")
ax.legend()
plt.savefig(f"{OUT}/figures/louvain_resolution_vs_clusters.png", dpi=150, bbox_inches="tight"); plt.close()

# UMAP for each resolution
sc.pl.umap(adata, color=[f"louvain_r{r}" for r in RESOLUTIONS], ncols=3,
           legend_loc="on data", legend_fontsize=6, frameon=False,
           save="_louvain_resolutions.png", show=False)

# How clusters split between neighboring resolutions (like clustree)
with open(f"{OUT}/results/louvain_resolution_splits.txt", "w") as f:
    for a, b in zip(RESOLUTIONS[:-1], RESOLUTIONS[1:]):
        tab = pd.crosstab(adata.obs[f"louvain_r{a}"], adata.obs[f"louvain_r{b}"])
        f.write(f"\n=== resolution {a} (rows) -> {b} (columns) ===\n")
        for cl, row in tab.iterrows():
            kids = row[row > 0.1 * row.sum()]          # children holding >10% of the parent's cells
            f.write(f"{a} cluster {cl} ({row.sum():,} cells) -> "
                    + ", ".join(f"{b}:{k} ({v:,})" for k, v in kids.items()) + "\n")
print(f"\nCluster splits written to {OUT}/results/louvain_resolution_splits.txt")

# Save all clusterings
adata.obs[[f"louvain_r{r}" for r in RESOLUTIONS]].to_csv(f"{OUT}/results/louvain_resolutions_per_cell.csv")
adata.write_h5ad(f"{OUT}/data/adata_clustered.h5ad")
print(f"Saved resolution columns to {OUT}/data/adata_clustered.h5ad")
