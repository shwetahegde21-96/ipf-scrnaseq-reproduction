#!/usr/bin/env python3
"""Composition per patient for the final annotation, with the paper's t-test plus Mann-Whitney."""
import matplotlib; matplotlib.use("Agg")
import numpy as np, pandas as pd, scanpy as sc, matplotlib.pyplot as plt
from scipy.stats import kruskal, mannwhitneyu, ttest_ind
OUT = "/scratch/hegde.shw/ipf_scanpy"
obs = sc.read_h5ad(f"{OUT}/data/adata_annotated_final.h5ad", backed="r").obs.copy()
order = ["Control", "Stable IPF", "Progressive IPF"]
colors = {"Control": "tab:blue", "Stable IPF": "tab:orange", "Progressive IPF": "tab:red"}
pd.set_option("display.width", 250)
paper = {"Classical monocytes": "17.9 / 25.2 / 32.1", "All monocytes": "27.1 / 33.5 / 43.3",
         "All lymphocytes": "69.5 / 62.6 / 52.6", "Tregs": "stable 1.1 / progressive 1.8"}

def percentages(o, col):
    pct = pd.crosstab(o["sample"], o[col], normalize="index") * 100
    pct["Classical monocytes + complexes"] = pct["Classical monocytes"] + pct.get("Monocyte-platelet complexes", 0)
    br = pd.crosstab(o["sample"], o["cell_type_broad"], normalize="index") * 100
    pct["All monocytes"] = br.get("Monocytes", 0)
    pct["All lymphocytes"] = br[[c for c in ["CD4 T cells", "CD8 T cells", "NK cells", "B cells"] if c in br]].sum(axis=1)
    pct["group"] = o.groupby("sample", observed=True)["group"].first()
    return pct

key = ["Classical monocytes", "Classical monocytes + complexes", "All monocytes", "All lymphocytes",
       "Tregs", "Non-classical monocytes", "NK cells", "Naive CD4 T cells", "Naive CD8 T cells",
       "MAIT cells", "Effector/memory CD8 T cells"]

def report(p, title, fname):
    rows = []
    for cell in [k for k in key if k in p.columns]:
        v = [p.loc[p["group"] == g, cell] for g in order]
        rows.append({"cell_type": cell, **{f"{g} mean": round(x.mean(), 1) for g, x in zip(order, v)},
                     "Kruskal p": kruskal(*v).pvalue,
                     "t-test C vs S": ttest_ind(v[0], v[1]).pvalue, "t-test C vs P": ttest_ind(v[0], v[2]).pvalue,
                     "t-test S vs P": ttest_ind(v[1], v[2]).pvalue,
                     "MW S vs P": mannwhitneyu(v[1], v[2]).pvalue, "paper": paper.get(cell, "")})
    t = pd.DataFrame(rows); t.to_csv(f"{OUT}/results/{fname}", index=False)
    print(f"\n===== {title} =====\n" + t.to_string(index=False, float_format=lambda x: f"{x:.3g}"))

p = percentages(obs, "cell_type"); p.to_csv(f"{OUT}/results/final_composition_per_sample.csv")
report(p, "Final (paper method, no re-clustering)", "final_composition_tests.csv")
report(percentages(obs, "cell_type_reclustered"), "Re-clustered comparison", "final_composition_tests_reclustered.csv")
report(percentages(obs[obs["cluster_note"] != "lower quality"], "cell_type"),
       "Without lower-quality clusters", "final_composition_tests_no_lowquality.csv")

fig, axes = plt.subplots(1, 4, figsize=(17, 4.5))
for ax, cell in zip(axes, ["Classical monocytes", "All monocytes", "All lymphocytes", "Tregs"]):
    v = [p.loc[p["group"] == g, cell] for g in order]
    ax.boxplot(v, widths=0.5, showfliers=False)
    for i, (g, x) in enumerate(zip(order, v)):
        ax.scatter(np.random.normal(i + 1, 0.05, len(x)), x, s=18, color=colors[g], zorder=3)
    ax.set_xticks([1, 2, 3], ["Control", "Stable", "Progressive"]); ax.set_title(cell); ax.set_ylabel("% of PBMCs")
plt.tight_layout(); plt.savefig(f"{OUT}/figures/final_composition_key.png", dpi=150); plt.close()
print("\nDone")
