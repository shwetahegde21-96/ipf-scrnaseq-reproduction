#!/usr/bin/env python3
"""GSEA (Hallmark) and ORA (Hallmark + GO) on pseudobulk results. Usage: python 10_enrichment.py <tag>"""
import sys
import pandas as pd, gseapy as gp
TAG = sys.argv[1]
OUT = "/scratch/hegde.shw/ipf_scanpy"
GMT = {"Hallmark": f"{OUT}/genesets/MSigDB_Hallmark_2020.gmt",
       "GO_BP": f"{OUT}/genesets/GO_Biological_Process_2023.gmt"}
for a, b in [("Stable", "Control"), ("Progressive", "Control"), ("Progressive", "Stable")]:
    res = pd.read_csv(f"{OUT}/results/{TAG}_pseudobulk_{a}_vs_{b}.csv", index_col=0)
    res = res.dropna(subset=["stat", "padj"])
    rnk = res["stat"].sort_values(ascending=False)
    pre = gp.prerank(rnk=rnk, gene_sets=GMT["Hallmark"], min_size=15, max_size=500,
                     permutation_num=1000, seed=0, threads=4, outdir=None)
    t = pre.res2d.sort_values("FDR q-val")
    t.to_csv(f"{OUT}/results/{TAG}_gsea_hallmark_{a}_vs_{b}.csv", index=False)
    print(f"\n=== [{TAG}] GSEA Hallmark, {a} vs {b} (positive NES = higher in {a}) ===")
    print(t[["Term", "NES", "FDR q-val"]].head(12).to_string(index=False))
    for direction, mask in [("up", res["log2FoldChange"] > 0), ("down", res["log2FoldChange"] < 0)]:
        genes = res[(res["padj"] < 0.05) & mask].index.tolist()
        if len(genes) < 5:
            print(f"ORA {direction}: only {len(genes)} genes, skipped"); continue
        enr = gp.enrich(gene_list=genes, gene_sets=[GMT["Hallmark"], GMT["GO_BP"]],
                        background=res.index.tolist(), outdir=None)
        r = enr.results.sort_values("Adjusted P-value")
        r.to_csv(f"{OUT}/results/{TAG}_ora_{direction}_{a}_vs_{b}.csv", index=False)
        print(f"ORA {direction} ({len(genes)} genes):")
        print(r[["Term", "Adjusted P-value"]].head(8).to_string(index=False))
