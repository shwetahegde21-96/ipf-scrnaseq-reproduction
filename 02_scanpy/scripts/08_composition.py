#!/usr/bin/env python3
"""Cell type percentages per patient, compared between groups."""
import matplotlib
matplotlib.use("Agg")
import numpy as np, pandas as pd, scanpy as sc, matplotlib.pyplot as plt
from scipy.stats import kruskal, mannwhitneyu

OUT = "/scratch/hegde.shw/ipf_scanpy"
obs = sc.read_h5ad(f"{OUT}/data/adata_annotated.h5ad", backed="r").obs.copy()
order = ["Control", "Stable IPF", "Progressive IPF"]
colors = {"Control": "tab:blue", "Stable IPF": "tab:orange", "Progressive IPF": "tab:red"}

def percentages(o):
    pct = pd.crosstab(o["sample"], o["cell_type"], normalize="index") * 100
    pct["Classical monocytes + complexes"] = pct["Classical monocytes"] + pct.get("Monocyte-platelet complexes", 0)
    pct["group"] = o.groupby("sample", observed=True)["group"].first()
    return pct

pct = percentages(obs)
pct.to_csv(f"{OUT}/results/composition_percent_per_sample.csv")
pct_hq = percentages(obs[obs["cluster_note"] != "lower quality"])
pct_hq.to_csv(f"{OUT}/results/composition_percent_per_sample_no_lowquality.csv")

paper = {"Classical monocytes": "17.9 / 25.2 / 32.1", "Tregs": "stable 1.1 / progressive 1.8"}
key = ["Classical monocytes", "Classical monocytes + complexes", "Tregs",
       "Non-classical monocytes", "NK cells", "Effector CD8 T cells"]

def report(p, title):
    print(f"\n===== {title} =====")
    rows = []
    for cell in key:
        vals = [p.loc[p["group"] == g, cell] for g in order]
        row = {"cell_type": cell}
        for g, v in zip(order, vals):
            row[f"{g} median"] = round(v.median(), 1)
            row[f"{g} mean"] = round(v.mean(), 1)
        row["Kruskal p (3 groups)"] = kruskal(*vals).pvalue
        row["p Control vs Stable"] = mannwhitneyu(vals[0], vals[1]).pvalue
        row["p Control vs Progressive"] = mannwhitneyu(vals[0], vals[2]).pvalue
        row["p Stable vs Progressive"] = mannwhitneyu(vals[1], vals[2]).pvalue
        row["paper"] = paper.get(cell, "")
        rows.append(row)
    t = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(t.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
    return t

report(pct, "All cells").to_csv(f"{OUT}/results/composition_tests.csv", index=False)
report(pct_hq, "Without lower-quality clusters").to_csv(
    f"{OUT}/results/composition_tests_no_lowquality.csv", index=False)

fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))
for ax, cell in zip(axes, ["Classical monocytes", "Classical monocytes + complexes", "Tregs"]):
    vals = [pct.loc[pct["group"] == g, cell] for g in order]
    ax.boxplot(vals, widths=0.5, showfliers=False)
    for i, (g, v) in enumerate(zip(order, vals)):
        ax.scatter(np.random.normal(i + 1, 0.05, len(v)), v, s=18, color=colors[g], zorder=3)
    ax.set_xticks([1, 2, 3], ["Control", "Stable", "Progressive"])
    ax.set_title(cell, fontsize=10); ax.set_ylabel("% of PBMCs")
plt.tight_layout()
plt.savefig(f"{OUT}/figures/composition_key_cell_types.png", dpi=150); plt.close()

broad = pd.crosstab(obs["sample"], obs["cell_type_broad"], normalize="index") * 100
lab = obs.groupby("sample", observed=True)[["label", "group"]].first()
broad = broad.loc[lab.sort_values(["group", "label"]).index]
broad.index = lab.loc[broad.index, "label"]
broad.plot(kind="bar", stacked=True, figsize=(15, 5), width=0.85, colormap="tab20")
plt.ylabel("% of PBMCs"); plt.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8)
plt.tight_layout(); plt.savefig(f"{OUT}/figures/composition_stacked_per_patient.png", dpi=150); plt.close()
print("\nFigures saved to", f"{OUT}/figures")
