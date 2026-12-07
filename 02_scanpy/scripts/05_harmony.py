#!/usr/bin/env python3
"""Extra comparison (not in the paper): Harmony integration by sample, then
neighbors, Louvain and UMAP on the corrected PCs, compared with the uncorrected results."""
import matplotlib
matplotlib.use("Agg")
import numpy as np, pandas as pd, scanpy as sc, matplotlib.pyplot as plt
from sklearn.metrics import adjusted_rand_score

PROJ = "/courses/BINF6430.202710/students/hegde.shw/finalproject"
OUT = "/scratch/hegde.shw/ipf_scanpy"   # run from scratch while /courses was full
sc.settings.figdir = f"{OUT}/figures"
sc.settings.set_figure_params(dpi=80, facecolor="white")
SEED = 0

adata = sc.read_h5ad(f"{OUT}/data/adata_clean.h5ad")
print(f"Loaded {adata.n_obs:,} cells", flush=True)
adata.obsm["X_umap_uncorrected"] = adata.obsm["X_umap"].copy()

# ---- Harmony on the 30 PCs, correcting for sample ----
import harmonypy
ho = harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs, "sample", random_state=SEED)
Z = np.asarray(ho.Z_corr)
if Z.shape[0] != adata.n_obs:        # older harmonypy returns PCs x cells
    Z = Z.T
adata.obsm["X_pca_harmony"] = Z
print(f"Harmony-corrected PCs: {Z.shape}", flush=True)

# ---- New graph, clusters and UMAP from the corrected PCs ----
sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=20, n_pcs=30,
                random_state=SEED, key_added="harmony")
sc.tl.louvain(adata, resolution=0.8, random_state=SEED,
              neighbors_key="harmony", key_added="louvain_harmony")
sc.tl.umap(adata, neighbors_key="harmony", random_state=SEED)
adata.obsm["X_umap_harmony"] = adata.obsm["X_umap"].copy()
adata.obsm["X_umap"] = adata.obsm["X_umap_uncorrected"]      # keep the original as default

n_before = adata.obs["louvain"].nunique()
n_after = adata.obs["louvain_harmony"].nunique()
ari = adjusted_rand_score(adata.obs["louvain"], adata.obs["louvain_harmony"])
print(f"Clusters without Harmony: {n_before}, with Harmony: {n_after}")
print(f"Adjusted Rand index between the two clusterings: {ari:.3f}")

# ---- How well samples mix within each cluster ----
def sample_mixing(cluster_key):
    rows = []
    n_samples = adata.obs["sample"].nunique()
    for cl, obs in adata.obs.groupby(cluster_key, observed=True):
        p = obs["sample"].value_counts(normalize=True)
        p = p[p > 0]
        entropy = float(-(p * np.log(p)).sum() / np.log(n_samples))   # 0 = one sample, 1 = perfectly even
        rows.append({"cluster": cl, "cells": len(obs), "n_samples": obs["sample"].nunique(),
                     "top_sample_pct": round(100 * p.max(), 1), "sample_entropy": round(entropy, 3)})
    return pd.DataFrame(rows)

mix_before = sample_mixing("louvain")
mix_after = sample_mixing("louvain_harmony")
mix_before.to_csv(f"{OUT}/results/sample_mixing_uncorrected.csv", index=False)
mix_after.to_csv(f"{OUT}/results/sample_mixing_harmony.csv", index=False)
print("\nSample mixing WITHOUT Harmony (clusters dominated by one sample have a high top_sample_pct):")
print(mix_before.sort_values("sample_entropy").to_string(index=False))
print("\nSample mixing WITH Harmony:")
print(mix_after.sort_values("sample_entropy").to_string(index=False))
print(f"\nMedian sample entropy: without {mix_before['sample_entropy'].median():.3f}, "
      f"with {mix_after['sample_entropy'].median():.3f}")

pd.crosstab(adata.obs["louvain"], adata.obs["louvain_harmony"]).to_csv(
    f"{OUT}/results/louvain_vs_louvain_harmony.csv")

# ---- Side-by-side UMAPs ----
for color in ["label", "group", "louvain"]:
    fig, axes = plt.subplots(1, 2, figsize=(16, 7))
    sc.pl.embedding(adata, basis="X_umap_uncorrected", color=color, ax=axes[0], show=False,
                    frameon=False, title=f"Without Harmony ({color})",
                    legend_loc="on data" if color == "louvain" else "right margin", legend_fontsize=6)
    sc.pl.embedding(adata, basis="X_umap_harmony", color=color, ax=axes[1], show=False,
                    frameon=False, title=f"With Harmony ({color})",
                    legend_loc="on data" if color == "louvain" else "right margin", legend_fontsize=6)
    plt.tight_layout()
    plt.savefig(f"{OUT}/figures/harmony_comparison_{color}.png", dpi=150, bbox_inches="tight")
    plt.close()

sc.pl.embedding(adata, basis="X_umap_harmony", color="louvain_harmony", legend_loc="on data",
                legend_fontsize=7, frameon=False, save="_harmony_louvain.png", show=False)

adata.write_h5ad(f"{OUT}/data/adata_harmony.h5ad")
print(f"\nSaved {OUT}/data/adata_harmony.h5ad")
