#!/usr/bin/env python3
"""Figures from the saved GSEA and ORA tables, for the earlier and final versions."""
import matplotlib; matplotlib.use("Agg")
import os, numpy as np, pandas as pd, matplotlib.pyplot as plt
OUT = "/scratch/hegde.shw/ipf_scanpy"
R, F = f"{OUT}/results", f"{OUT}/figures"
COMPS = [("Stable", "Control"), ("Progressive", "Control"), ("Progressive", "Stable")]
TAGS = ["earlier", "final"]

def gsea(tag, a, b):
    p = f"{R}/{tag}_gsea_hallmark_{a}_vs_{b}.csv"
    if not os.path.exists(p): return None
    t = pd.read_csv(p)
    t["NES"] = pd.to_numeric(t["NES"], errors="coerce")
    t["FDR"] = pd.to_numeric(t["FDR q-val"], errors="coerce").clip(lower=1e-4)
    return t.dropna(subset=["NES"])

gmt = {}
for line in open(f"{OUT}/genesets/MSigDB_Hallmark_2020.gmt"):
    parts = line.rstrip("\n").split("\t")
    gmt[parts[0]] = set(g for g in parts[2:] if g)

for tag in TAGS:
    # ---- GSEA bar charts: top 15 pathways by |NES| ----
    for a, b in COMPS:
        t = gsea(tag, a, b)
        if t is None: continue
        top = t.reindex(t["NES"].abs().sort_values(ascending=False).index).head(15).iloc[::-1]
        cols = ["tab:red" if (n > 0 and f < 0.05) else "tab:blue" if (n < 0 and f < 0.05)
                else "lightgrey" for n, f in zip(top["NES"], top["FDR"])]
        fig, ax = plt.subplots(figsize=(7, 5.5))
        ax.barh(top["Term"], top["NES"], color=cols); ax.axvline(0, color="black", lw=0.8)
        ax.set_xlabel(f"NES  (left = lower in {a}, right = higher in {a})")
        ax.set_title(f"Hallmark GSEA, classical monocytes: {a} vs {b} ({tag})\n"
                     "red/blue = FDR < 0.05, grey = not significant", fontsize=10)
        plt.tight_layout(); plt.savefig(f"{F}/{tag}_gsea_bar_{a}_vs_{b}.png", dpi=150); plt.close()

    # ---- One dot plot for all three comparisons ----
    tabs = {f"{a} vs {b}": gsea(tag, a, b) for a, b in COMPS}
    tabs = {k: v for k, v in tabs.items() if v is not None}
    keep = sorted(set().union(*[set(v.loc[v["FDR"] < 0.05, "Term"]) for v in tabs.values()])) if tabs else []
    if keep:
        nes = pd.DataFrame({k: v.set_index("Term")["NES"] for k, v in tabs.items()}).reindex(keep)
        fdr = pd.DataFrame({k: v.set_index("Term")["FDR"] for k, v in tabs.items()}).reindex(keep)
        order = nes.mean(axis=1).sort_values().index
        nes, fdr = nes.loc[order], fdr.loc[order]
        fig, ax = plt.subplots(figsize=(6.5, 0.32 * len(order) + 1.8))
        for j, c in enumerate(nes.columns):
            size = (-np.log10(fdr[c].fillna(1))).clip(0, 4) * 45 + 8
            sca = ax.scatter([j] * len(order), range(len(order)), c=nes[c], s=size,
                             cmap="coolwarm", vmin=-3, vmax=3, edgecolors="black", linewidths=0.3)
        ax.set_xticks(range(len(nes.columns)), nes.columns, rotation=20)
        ax.set_yticks(range(len(order)), order, fontsize=8); ax.set_xlim(-0.5, len(nes.columns) - 0.5)
        plt.colorbar(sca, ax=ax, label="NES (red = higher in first group)", shrink=0.6)
        ax.set_title(f"Hallmark GSEA, classical monocytes ({tag})\ndot size = -log10 FDR", fontsize=10)
        plt.tight_layout(); plt.savefig(f"{F}/{tag}_gsea_dot_all.png", dpi=150); plt.close()

    # ---- GSEA enrichment curves, Progressive vs Stable ----
    p = f"{R}/{tag}_pseudobulk_Progressive_vs_Stable.csv"
    if os.path.exists(p):
        rnk = pd.read_csv(p, index_col=0).dropna(subset=["stat"])["stat"].sort_values(ascending=False)
        t = gsea(tag, "Progressive", "Stable")
        for term in ["TNF-alpha Signaling via NF-kB", "Inflammatory Response", "Allograft Rejection"]:
            if term not in gmt: continue
            hit = rnk.index.isin(gmt[term])
            w = np.abs(rnk.values) * hit
            es = np.cumsum(w) / w.sum() - np.cumsum(~hit) / (~hit).sum()
            txt = ""
            if t is not None and term in set(t["Term"]):
                row = t.set_index("Term").loc[term]; txt = f"NES = {row['NES']:.2f}, FDR = {row['FDR']:.3g}"
            fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.5, 4.5), gridspec_kw={"height_ratios": [3, 1]}, sharex=True)
            a1.plot(es, color="green"); a1.axhline(0, color="black", lw=0.6)
            a1.set_ylabel("Running enrichment score")
            a1.set_title(f"{term}\n{tag}, Progressive vs Stable  {txt}", fontsize=10)
            a2.vlines(np.where(hit)[0], 0, 1, color="black", lw=0.4); a2.set_yticks([])
            a2.set_xlabel("Genes ranked by DESeq2 statistic (left = higher in Progressive, right = higher in Stable)")
            plt.tight_layout()
            plt.savefig(f"{F}/{tag}_gsea_curve_{term.replace(' ', '_').replace('/', '-')}.png", dpi=150); plt.close()

    # ---- ORA bar charts ----
    for a, b in COMPS:
        for d in ["up", "down"]:
            p = f"{R}/{tag}_ora_{d}_{a}_vs_{b}.csv"
            if not os.path.exists(p): continue
            t = pd.read_csv(p).sort_values("Adjusted P-value").head(10).iloc[::-1]
            if t.empty: continue
            fig, ax = plt.subplots(figsize=(7.5, 4.5))
            ax.barh(t["Term"].str.slice(0, 60), -np.log10(t["Adjusted P-value"]),
                    color="tab:red" if d == "up" else "tab:blue")
            ax.axvline(-np.log10(0.05), color="black", ls="--", lw=0.8, label="adjusted p = 0.05")
            ax.set_xlabel("-log10 adjusted p"); ax.legend(fontsize=8)
            ax.set_title(f"ORA, genes {d} in {a} vs {b} ({tag})", fontsize=10)
            plt.tight_layout(); plt.savefig(f"{F}/{tag}_ora_{d}_{a}_vs_{b}.png", dpi=150); plt.close()

# ---- Earlier vs final NES for every pathway ----
for a, b in COMPS:
    e, f = gsea("earlier", a, b), gsea("final", a, b)
    if e is None or f is None: continue
    m = e.set_index("Term")[["NES"]].join(f.set_index("Term")[["NES"]], lsuffix="_earlier", rsuffix="_final").dropna()
    r = np.corrcoef(m["NES_earlier"], m["NES_final"])[0, 1]
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(m["NES_earlier"], m["NES_final"], s=14)
    lim = [min(m.min()) - 0.3, max(m.max()) + 0.3]; ax.plot(lim, lim, color="grey", ls="--", lw=0.8)
    for term, row in m.reindex(m["NES_final"].abs().sort_values(ascending=False).index).head(6).iterrows():
        ax.annotate(term, (row["NES_earlier"], row["NES_final"]), fontsize=6)
    ax.set_xlabel("NES, earlier version"); ax.set_ylabel("NES, final version")
    ax.set_title(f"{a} vs {b}: Hallmark NES, r = {r:.2f}", fontsize=10)
    plt.tight_layout(); plt.savefig(f"{F}/gsea_earlier_vs_final_{a}_vs_{b}.png", dpi=150); plt.close()
    print(f"{a} vs {b}: correlation of NES between earlier and final = {r:.3f} ({len(m)} pathways)")
print("Done")
