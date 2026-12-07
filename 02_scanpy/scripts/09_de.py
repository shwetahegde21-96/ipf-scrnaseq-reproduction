#!/usr/bin/env python3
"""DE in classical monocytes: cell-level Wilcoxon (paper) and pseudobulk PyDESeq2.
Usage: python 09_de.py <annotated.h5ad> <tag>"""
import sys
import matplotlib; matplotlib.use("Agg")
import numpy as np, pandas as pd, scanpy as sc, matplotlib.pyplot as plt
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

IN, TAG = sys.argv[1], sys.argv[2]
OUT = "/scratch/hegde.shw/ipf_scanpy"
adata = sc.read_h5ad(IN)
mono = adata[adata.obs["cell_type"] == "Classical monocytes"].copy()
del adata
print(f"[{TAG}] Classical monocytes: {mono.n_obs:,} cells", flush=True)
check = ["S100A8", "S100A12", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1"]

# ---- A. Cell-level Wilcoxon (the paper's method) ----
sc.tl.rank_genes_groups(mono, groupby="group", groups=["Stable IPF", "Progressive IPF"],
                        reference="Control", method="wilcoxon", corr_method="bonferroni")
for g in ["Stable IPF", "Progressive IPF"]:
    de = sc.get.rank_genes_groups_df(mono, group=g)
    de.to_csv(f"{OUT}/results/{TAG}_wilcoxon_{g.replace(' ', '_')}_vs_Control.csv", index=False)
    print(f"\nWilcoxon {g} vs Control: {(de['pvals_adj'] < 0.05).sum()} genes adj p < 0.05")
    print(de[de["names"].isin(check)][["names", "logfoldchanges", "pvals_adj"]].to_string(index=False))

# ---- B. Pseudobulk + PyDESeq2 ----
counts = mono.layers["counts"]
samples = mono.obs["sample"].astype(str).values
keep = [s for s in np.unique(samples) if (samples == s).sum() >= 20]
pb = pd.DataFrame({s: np.asarray(counts[samples == s].sum(axis=0)).ravel() for s in keep},
                  index=mono.var_names).T
pb = pb.loc[:, (pb >= 10).sum(axis=0) >= 3].astype(int)
md = mono.obs.groupby("sample", observed=True)[["group", "sex"]].first()
md.index = md.index.astype(str)
md = md.loc[keep]
md["group"] = md["group"].astype(str).map({"Control": "Control", "Stable IPF": "Stable",
                                           "Progressive IPF": "Progressive"})
md["sex"] = md["sex"].astype(str)
print(f"\nPseudobulk: {pb.shape[0]} samples x {pb.shape[1]} genes", flush=True)

dds = DeseqDataSet(counts=pb, metadata=md, design="~ sex + group")
dds.deseq2()
for a, b in [("Stable", "Control"), ("Progressive", "Control"), ("Progressive", "Stable")]:
    ds = DeseqStats(dds, contrast=["group", a, b], alpha=0.05)
    ds.summary()
    res = ds.results_df.sort_values("padj")
    res.to_csv(f"{OUT}/results/{TAG}_pseudobulk_{a}_vs_{b}.csv")
    print(f"\nPseudobulk {a} vs {b}: {(res['padj'] < 0.05).sum()} genes adj p < 0.05")
    print(res.loc[res.index.isin(check), ["log2FoldChange", "padj"]].to_string())

# ---- Volcano plot: progressive vs control ----
res = pd.read_csv(f"{OUT}/results/{TAG}_pseudobulk_Progressive_vs_Control.csv",
                  index_col=0).dropna(subset=["padj"])
sig = (res["padj"] < 0.05) & (res["log2FoldChange"].abs() > 1)
plt.figure(figsize=(5.5, 4.5))
plt.scatter(res["log2FoldChange"], -np.log10(res["padj"]), s=3,
            c=np.where(sig, "red", "grey"))
for gname in check:
    if gname in res.index:
        plt.annotate(gname, (res.loc[gname, "log2FoldChange"], -np.log10(res.loc[gname, "padj"])),
                     fontsize=7)
plt.xlabel("log2 fold change (Progressive vs Control)"); plt.ylabel("-log10 adjusted p")
plt.title(f"Classical monocytes, pseudobulk ({TAG})")
plt.savefig(f"{OUT}/figures/{TAG}_volcano_progressive.png", dpi=150, bbox_inches="tight")
print("\nDone")
