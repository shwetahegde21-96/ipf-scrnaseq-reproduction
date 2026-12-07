#!/usr/bin/env python3
"""Check: apply cell type labels to the SNN clusters from 06c (cleaned cells) and save a new annotated file."""
import matplotlib
matplotlib.use("Agg")
import pandas as pd, scanpy as sc

OUT = "/scratch/hegde.shw/ipf_scanpy"
sc.settings.figdir = f"{OUT}/figures"
adata = sc.read_h5ad(f"{OUT}/data/adata_annotated.h5ad")
snn = sc.read_h5ad(f"{OUT}/data/snn_obs_umap.h5ad")
assert (snn.obs_names == adata.obs_names).all(), "cell order differs"
adata.obs["louvain_snn"] = snn.obs["louvain_snn"].values
adata.obs["celltypist_snn"] = snn.obs["celltypist_snn"].values
adata.obsm["X_umap_snn"] = snn.obsm["X_umap"]
adata.obs["cell_type_scanpy_graph"] = adata.obs["cell_type"].astype(str)

labels = {
    "0": "Effector/memory CD8 T cells",
    "1": "Classical monocytes", "6": "Classical monocytes", "16": "Classical monocytes",
    "17": "Classical monocytes", "20": "Classical monocytes", "23": "Classical monocytes",
    "24": "Classical monocytes",
    "10": "Monocyte-platelet complexes",
    "2": "NK cells", "9": "NK cells", "12": "NK cells",
    "18": "Lower-quality NK/T cells",
    "3": "Memory CD4 T cells",
    "5": "Naive CD4 T cells", "11": "Naive CD4 T cells", "22": "Naive CD4 T cells",
    "25": "Naive CD8 T cells",
    "14": "Tregs", "15": "MAIT cells",
    "4": "Non-classical monocytes", "13": "Conventional DCs", "27": "Plasmacytoid DCs",
    "7": "Naive B cells", "29": "Naive B cells", "8": "Memory B cells",
    "19": "Class-switched B cells", "28": "Plasmablasts",
    "21": "Platelets", "26": "Proliferating cells",
}
notes = {"6": "activated monocytes", "16": "mostly P11", "17": "S17 steroid response",
         "20": "mostly C32", "23": "mostly P10", "24": "P09 stress response",
         "11": "lower quality", "12": "lower quality", "18": "lower quality", "29": "lower quality",
         "19": "mostly P08", "22": "P09 stress", "9": "mostly S19"}
broad = {"Classical monocytes": "Monocytes", "Non-classical monocytes": "Monocytes",
         "Monocyte-platelet complexes": "Monocytes",
         "Memory CD4 T cells": "CD4 T cells", "Naive CD4 T cells": "CD4 T cells", "Tregs": "CD4 T cells",
         "Effector/memory CD8 T cells": "CD8 T cells", "Naive CD8 T cells": "CD8 T cells",
         "MAIT cells": "CD8 T cells", "NK cells": "NK cells", "Lower-quality NK/T cells": "NK cells",
         "Naive B cells": "B cells", "Memory B cells": "B cells", "Class-switched B cells": "B cells",
         "Plasmablasts": "B cells", "Conventional DCs": "Dendritic cells",
         "Plasmacytoid DCs": "Dendritic cells", "Platelets": "Platelets",
         "Proliferating cells": "Proliferating cells"}

c = adata.obs["louvain_snn"].astype(str)
adata.obs["cell_type"] = c.map(labels)
missing = sorted(adata.obs.loc[adata.obs["cell_type"].isna(), "louvain_snn"].unique().tolist())
if missing:
    raise SystemExit(f"Clusters without a label: {missing}")
adata.obs["cluster_note"] = c.map(notes).fillna("")
adata.obs["cell_type_broad"] = adata.obs["cell_type"].map(broad)

counts = adata.obs["cell_type"].value_counts()
print("Cells per cell type (SNN annotation):\n" +
      (counts.astype(str) + "  (" + (100 * counts / counts.sum()).round(1).astype(str) + "%)").to_string())
pd.crosstab(adata.obs["cell_type_scanpy_graph"], adata.obs["cell_type"]).to_csv(
    f"{OUT}/results/cell_type_scanpy_graph_vs_snn.csv")

adata.obsm["X_umap"] = adata.obsm["X_umap_snn"]
sc.pl.umap(adata, color="cell_type", legend_loc="on data", legend_fontsize=5, frameon=False,
           title="Cell types (paper-style SNN clustering)", save="_snn_cell_type_final.png", show=False)
sc.pl.umap(adata, color="cell_type_broad", frameon=False, save="_snn_cell_type_broad.png", show=False)
markers = {"T": ["CD3E", "CD4", "CD8A", "CD8B", "IL7R", "CCR7", "GZMK"], "MAIT": ["KLRB1", "TRDV2"],
           "Treg": ["FOXP3", "IL2RA"], "NK": ["NKG7", "GNLY"], "B": ["MS4A1", "CD79A"],
           "Plasma": ["JCHAIN", "MZB1"], "cMono": ["CD14", "LYZ", "S100A8", "S100A12"],
           "ncMono": ["FCGR3A", "MS4A7"], "cDC": ["FCER1A", "CD1C"], "pDC": ["LILRA4"],
           "Plt": ["PPBP", "PF4"], "Prolif": ["MKI67"]}
markers = {k: [g for g in v if g in adata.var_names] for k, v in markers.items()}
sc.pl.dotplot(adata, markers, groupby="cell_type", standard_scale="var",
              save="_snn_cell_type_markers.png", show=False)
adata.write_h5ad(f"{OUT}/data/adata_annotated_snn.h5ad")
print(f"\nSaved {OUT}/data/adata_annotated_snn.h5ad")
