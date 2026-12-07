#!/usr/bin/env python3
"""Annotate the final data two ways: step A clusters minus removed doublets (paper method, main)
and the re-clustered clusters (comparison). Save adata_annotated_final.h5ad."""
import matplotlib; matplotlib.use("Agg")
import pandas as pd, scanpy as sc
OUT = "/scratch/hegde.shw/ipf_scanpy"
sc.settings.figdir = f"{OUT}/figures"
adata = sc.read_h5ad(f"{OUT}/data/adata_clean_final.h5ad")
print(f"Loaded {adata.n_obs:,} cells", flush=True)

main = {"0": "Classical monocytes", "6": "Classical monocytes", "17": "Classical monocytes",
        "18": "Classical monocytes", "21": "Classical monocytes", "23": "Classical monocytes",
        "24": "Classical monocytes", "11": "Monocyte-platelet complexes",
        "4": "Non-classical monocytes", "13": "Conventional DCs", "27": "Plasmacytoid DCs",
        "1": "Effector/memory CD8 T cells", "16": "MAIT cells", "26": "Naive CD8 T cells",
        "3": "Memory CD4 T cells", "12": "Memory CD4 T cells", "5": "Naive CD4 T cells",
        "14": "Naive CD4 T cells", "15": "Tregs", "2": "NK cells", "10": "NK cells", "9": "NK cells",
        "7": "Naive B cells", "8": "Memory B cells", "19": "Class-switched B cells",
        "30": "Plasmablasts", "22": "Platelets", "25": "Proliferating cells"}
main_notes = {"6": "activated monocytes", "17": "mostly P11", "18": "S17 steroid response",
              "21": "mostly C32", "23": "mostly P10", "24": "P09 stress response",
              "12": "JUNB stress, mostly C27", "14": "lower quality", "9": "lower quality",
              "10": "mostly S19", "19": "mostly P08"}
recl = {"0": "Classical monocytes", "6": "Classical monocytes", "16": "Classical monocytes",
        "17": "Classical monocytes", "20": "Classical monocytes", "23": "Classical monocytes",
        "24": "Classical monocytes", "13": "Monocyte-platelet complexes",
        "4": "Non-classical monocytes", "10": "Conventional DCs", "27": "Plasmacytoid DCs",
        "1": "Effector/memory CD8 T cells", "15": "MAIT cells", "26": "Naive CD8 T cells",
        "3": "Memory CD4 T cells", "5": "Naive CD4 T cells", "11": "Naive CD4 T cells",
        "22": "Naive CD4 T cells", "14": "Tregs", "2": "NK cells", "9": "NK cells", "12": "NK cells",
        "19": "NK cells", "7": "Naive B cells", "8": "Memory B cells",
        "18": "Class-switched B cells", "28": "Plasmablasts", "21": "Platelets",
        "25": "Proliferating cells"}
broad = {"Classical monocytes": "Monocytes", "Non-classical monocytes": "Monocytes",
         "Monocyte-platelet complexes": "Monocytes",
         "Memory CD4 T cells": "CD4 T cells", "Naive CD4 T cells": "CD4 T cells", "Tregs": "CD4 T cells",
         "Effector/memory CD8 T cells": "CD8 T cells", "Naive CD8 T cells": "CD8 T cells",
         "MAIT cells": "CD8 T cells", "NK cells": "NK cells",
         "Naive B cells": "B cells", "Memory B cells": "B cells", "Class-switched B cells": "B cells",
         "Plasmablasts": "B cells", "Conventional DCs": "Dendritic cells",
         "Plasmacytoid DCs": "Dendritic cells", "Platelets": "Platelets",
         "Proliferating cells": "Proliferating cells"}

a, r = adata.obs["snn_pre"].astype(str), adata.obs["louvain_final"].astype(str)
adata.obs["cell_type"] = a.map(main)
adata.obs["cell_type_reclustered"] = r.map(recl)
for col, src in [("cell_type", a), ("cell_type_reclustered", r)]:
    miss = sorted(src[adata.obs[col].isna()].unique().tolist())
    if miss:
        raise SystemExit(f"{col}: clusters without a label: {miss}")
adata.obs["cluster_note"] = a.map(main_notes).fillna("")
adata.obs["cell_type_broad"] = adata.obs["cell_type"].map(broad)

counts = adata.obs["cell_type"].value_counts()
print("\nCells per cell type (main, paper method):\n" +
      (counts.astype(str) + "  (" + (100 * counts / counts.sum()).round(1).astype(str) + "%)").to_string())
agree = (adata.obs["cell_type"] == adata.obs["cell_type_reclustered"]).mean() * 100
print(f"\nCells with the same cell type with vs without re-clustering: {agree:.1f}%")
ct = pd.crosstab(adata.obs["snn_pre"], adata.obs["louvain_final"])
together = (ct.max(axis=1) / ct.sum(axis=1) * 100)
print(f"Median % of a step A cluster's cells staying together after re-clustering: {together.median():.1f}%")
pd.crosstab(adata.obs["cell_type"], adata.obs["cell_type_reclustered"]).to_csv(
    f"{OUT}/results/final_cell_type_vs_reclustered.csv")

sc.pl.umap(adata, color="cell_type", legend_loc="on data", legend_fontsize=5, frameon=False,
           title="Final cell types", save="_final_cell_type.png", show=False)
sc.pl.umap(adata, color="cell_type_broad", frameon=False, save="_final_cell_type_broad.png", show=False)
markers = {"T": ["CD3E", "CD4", "CD8A", "CD8B", "IL7R", "CCR7", "GZMK"], "MAIT": ["KLRB1", "TRDV2"],
           "Treg": ["FOXP3", "IL2RA"], "NK": ["NKG7", "GNLY"], "B": ["MS4A1", "CD79A"],
           "Plasma": ["JCHAIN", "MZB1"], "cMono": ["CD14", "LYZ", "S100A8", "S100A12"],
           "ncMono": ["FCGR3A", "MS4A7"], "cDC": ["FCER1A", "CD1C"], "pDC": ["LILRA4"],
           "Plt": ["PPBP", "PF4"], "Prolif": ["MKI67"]}
markers = {k: [g for g in v if g in adata.var_names] for k, v in markers.items()}
sc.pl.dotplot(adata, markers, groupby="cell_type", standard_scale="var",
              save="_final_cell_type_markers.png", show=False)
adata.write_h5ad(f"{OUT}/data/adata_annotated_final.h5ad")
print(f"\nSaved {OUT}/data/adata_annotated_final.h5ad")
