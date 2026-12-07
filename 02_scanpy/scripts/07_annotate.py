#!/usr/bin/env python3
"""Label the cleaned clusters with cell types from marker genes, check with CellTypist."""
import matplotlib
matplotlib.use("Agg")
import os
import pandas as pd, scanpy as sc
import celltypist

OUT = "/scratch/hegde.shw/ipf_scanpy"
sc.settings.figdir = f"{OUT}/figures"
adata = sc.read_h5ad(f"{OUT}/data/adata_clean.h5ad")
print(f"Loaded {adata.n_obs:,} cells, {adata.obs['louvain'].nunique()} clusters", flush=True)

labels = {
    "0": "Classical monocytes", "6": "Classical monocytes", "15": "Classical monocytes",
    "17": "Classical monocytes", "20": "Classical monocytes",
    "1": "NK cells", "10": "NK cells", "11": "NK cells",
    "2": "Memory CD4 T cells", "3": "Effector CD8 T cells", "4": "Naive T cells",
    "13": "Naive T cells", "5": "Non-classical monocytes", "7": "GZMK+ CD8 T cells",
    "8": "Naive B cells", "9": "Memory B cells", "12": "Tregs",
    "14": "Conventional DCs", "16": "Class-switched B cells",
    "18": "Monocyte-platelet complexes", "19": "Platelets",
    "21": "Plasmacytoid DCs", "22": "Proliferating cells", "23": "Plasmablasts",
}
adata.obs["cell_type"] = adata.obs["louvain"].astype(str).map(labels)
missing = adata.obs.loc[adata.obs["cell_type"].isna(), "louvain"].unique().tolist()
if missing:
    raise SystemExit(f"Clusters without a label: {missing}")

notes = {"10": "lower quality", "13": "lower quality", "15": "S17 steroid response",
         "16": "mostly P08", "17": "mostly C32", "18": "mostly P10", "20": "P09 stress response"}
adata.obs["cluster_note"] = adata.obs["louvain"].astype(str).map(notes).fillna("")

broad = {"Classical monocytes": "Monocytes", "Non-classical monocytes": "Monocytes",
         "Monocyte-platelet complexes": "Monocytes",
         "Memory CD4 T cells": "CD4 T cells", "Naive T cells": "CD4 T cells", "Tregs": "CD4 T cells",
         "Effector CD8 T cells": "CD8 T cells", "GZMK+ CD8 T cells": "CD8 T cells",
         "NK cells": "NK cells", "Naive B cells": "B cells", "Memory B cells": "B cells",
         "Class-switched B cells": "B cells", "Plasmablasts": "B cells",
         "Conventional DCs": "Dendritic cells", "Plasmacytoid DCs": "Dendritic cells",
         "Platelets": "Platelets", "Proliferating cells": "Proliferating cells"}
adata.obs["cell_type_broad"] = adata.obs["cell_type"].map(broad)

counts = adata.obs["cell_type"].value_counts()
print("\nCells per cell type:\n" + (counts.astype(str) + "  (" +
      (100 * counts / counts.sum()).round(1).astype(str) + "%)").to_string(), flush=True)

sc.pl.umap(adata, color="cell_type", legend_loc="on data", legend_fontsize=6,
           frameon=False, save="_cell_type.png", show=False)
sc.pl.umap(adata, color="cell_type_broad", frameon=False, save="_cell_type_broad.png", show=False)
markers = {"T": ["CD3E", "CD4", "IL7R", "CCR7", "CD8A", "GZMK"], "Treg": ["FOXP3", "IL2RA"],
           "NK": ["NKG7", "GNLY"], "B": ["MS4A1", "CD79A"], "Plasma": ["JCHAIN", "MZB1"],
           "cMono": ["CD14", "LYZ", "S100A8", "S100A12"], "ncMono": ["FCGR3A", "MS4A7"],
           "cDC": ["FCER1A", "CD1C"], "pDC": ["LILRA4"], "Plt": ["PPBP", "PF4"], "Prolif": ["MKI67"]}
sc.pl.dotplot(adata, markers, groupby="cell_type", standard_scale="var",
              save="_cell_type_markers.png", show=False)

# Save the labels first, so a CellTypist problem cannot lose them
adata.write_h5ad(f"{OUT}/data/adata_annotated.h5ad")
print("Saved labels before CellTypist", flush=True)

# CellTypist check (model downloaded beforehand on the login node)
model_path = os.path.expanduser("~/.celltypist/data/models/Immune_All_Low.pkl")
pred = celltypist.annotate(adata, model=model_path,
                           majority_voting=True, over_clustering="louvain")
adata.obs["celltypist"] = pred.predicted_labels["majority_voting"].values
agree = pd.crosstab(adata.obs["cell_type"], adata.obs["celltypist"])
agree.to_csv(f"{OUT}/results/annotation_vs_celltypist.csv")
print("\nMost common CellTypist label for each of our cell types:", flush=True)
for ct, row in agree.iterrows():
    print(f"  {ct:30s} -> {row.idxmax()} ({100 * row.max() / row.sum():.0f}%)", flush=True)

pct = pd.crosstab(adata.obs["sample"], adata.obs["cell_type"], normalize="index") * 100
pct.to_csv(f"{OUT}/results/cell_type_percent_per_sample.csv")
adata.write_h5ad(f"{OUT}/data/adata_annotated.h5ad")
print(f"\nSaved {OUT}/data/adata_annotated.h5ad")
