import matplotlib
matplotlib.use("Agg")
import scanpy as sc, pandas as pd, numpy as np, matplotlib.pyplot as plt

PROJ = "/courses/BINF6430.202710/students/hegde.shw/finalproject"
OUT = f"{PROJ}/scanpy"
sc.settings.figdir = f"{OUT}/figures"
sc.settings.set_figure_params(dpi=100, facecolor="white")

adata = sc.read_h5ad(f"{OUT}/data/adata_raw.h5ad")
order = (adata.obs[["group", "label"]].drop_duplicates()
         .sort_values(["group", "label"])["label"].tolist())
adata.obs["label"] = pd.Categorical(adata.obs["label"], categories=order)

# 1. Cells per sample
counts = adata.obs.groupby(["label", "group"], observed=True).size().reset_index(name="cells")
colors = {"Control": "tab:blue", "Stable IPF": "tab:orange", "Progressive IPF": "tab:red"}
fig, ax = plt.subplots(figsize=(16, 4))
ax.bar(counts["label"].astype(str), counts["cells"], color=counts["group"].map(colors))
ax.set_ylabel("Cells (before QC)")
ax.tick_params(axis="x", rotation=90)
for g, c in colors.items():
    ax.bar(0, 0, color=c, label=g)
ax.legend()
plt.savefig(f"{OUT}/figures/cells_per_sample_preQC.png", dpi=150, bbox_inches="tight"); plt.close()

# 2. QC violins per sample with the paper's cutoffs
metrics = {"total_counts": 1000, "n_genes_by_counts": None, "pct_counts_mt": 12}
fig, axes = plt.subplots(3, 1, figsize=(16, 12))
for ax, (m, cutoff) in zip(axes, metrics.items()):
    sc.pl.violin(adata, m, groupby="label", stripplot=False, rotation=90, ax=ax, show=False)
    if m == "total_counts":
        ax.set_yscale("log")
    if cutoff:
        ax.axhline(cutoff, color="red", linestyle="--", linewidth=1)
    ax.set_xlabel("")
plt.tight_layout()
plt.savefig(f"{OUT}/figures/qc_violin_by_sample.png", dpi=150, bbox_inches="tight"); plt.close()

# 3. UMIs vs % mitochondrial
fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter(adata.obs["total_counts"], adata.obs["pct_counts_mt"], s=1, alpha=0.2)
ax.set_xscale("log")
ax.axvline(1000, color="red", linestyle="--"); ax.axhline(12, color="red", linestyle="--")
ax.set_xlabel("UMIs per cell (log scale)"); ax.set_ylabel("% mitochondrial")
plt.savefig(f"{OUT}/figures/qc_umi_vs_mt.png", dpi=150, bbox_inches="tight"); plt.close()

# 4. UMIs vs genes, colored by % mitochondrial
sc.pl.scatter(adata, x="total_counts", y="n_genes_by_counts", color="pct_counts_mt",
              size=2, save="_umi_vs_genes_mt.png", show=False)

# 5. Doublet scores per sample
fig, ax = plt.subplots(figsize=(16, 4))
sc.pl.violin(adata, "doublet_score", groupby="label", stripplot=False, rotation=90, ax=ax, show=False)
ax.set_xlabel("")
plt.savefig(f"{OUT}/figures/doublet_scores_by_sample.png", dpi=150, bbox_inches="tight"); plt.close()

labels = adata.obs["label"].cat.categories
fig, axes = plt.subplots(5, 8, figsize=(24, 13), sharex=True)
for ax, lab in zip(axes.ravel(), labels):
    sub = adata.obs[adata.obs["label"] == lab]
    ax.hist(sub["doublet_score"], bins=50)
    ax.set_title(f"{lab} ({int(sub['predicted_doublet'].sum())} predicted)", fontsize=9)
for ax in axes.ravel()[len(labels):]:
    ax.axis("off")
plt.tight_layout()
plt.savefig(f"{OUT}/figures/doublet_score_histograms.png", dpi=150, bbox_inches="tight"); plt.close()

# 6. Preview of the paper's filters (nothing is removed here)
obs = adata.obs.copy()
obs["fail_umi"] = obs["total_counts"] < 1000
obs["fail_mt"] = obs["pct_counts_mt"] >= 12
obs["kept"] = ~(obs["fail_umi"] | obs["fail_mt"])
qc = obs.groupby(["label", "group"], observed=True).agg(
    cells=("kept", "size"), fail_umi=("fail_umi", "sum"),
    fail_mt=("fail_mt", "sum"), kept=("kept", "sum")).reset_index()
qc["pct_kept"] = (100 * qc["kept"] / qc["cells"]).round(1)
print(qc.to_string(index=False))
print(f"\nTotal kept: {qc['kept'].sum():,} of {qc['cells'].sum():,} cells "
      f"({100 * qc['kept'].sum() / qc['cells'].sum():.1f}%). Paper kept 149,564.")
genes_kept = int((np.asarray((adata.X > 0).sum(axis=0)).ravel() >= 3).sum())
print(f"Genes found in at least 3 cells: {genes_kept:,} of {adata.n_vars:,}")
qc.to_csv(f"{OUT}/results/qc_filter_preview.csv", index=False)

d = adata.obs.groupby("label", observed=True).agg(
    predicted=("predicted_doublet", "sum"),
    score_over_0_25=("doublet_score", lambda x: (x > 0.25).sum()),
    median_score=("doublet_score", "median"))
print("\n" + d.to_string())
print("\nFigures saved to", f"{OUT}/figures")
