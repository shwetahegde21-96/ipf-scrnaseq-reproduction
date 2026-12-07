#!/usr/bin/env python3
"""Load all 38 Cell Ranger outputs, run Scrublet per sample, add metadata,
combine into one AnnData object, and calculate QC metrics (no filtering yet)."""
import pandas as pd
import scanpy as sc

PROJ = "/courses/BINF6430.202710/students/hegde.shw/finalproject"
CR = f"{PROJ}/cellranger_outputs"
OUT = f"{PROJ}/scanpy"

sc.settings.verbosity = 2
print("scanpy", sc.__version__)

# Sample metadata, plus the authors' labels (P01, S14, C27, ...) from the GEO comparison
meta = pd.read_csv(f"{PROJ}/sample_metadata.csv")
labels = pd.read_csv(f"{PROJ}/results/geo_vs_cellranger.csv")[["run", "label"]]
meta = meta.merge(labels, left_on="Run", right_on="run", how="left")

adatas = {}
for _, row in meta.iterrows():
    srr = row["Run"]
    a = sc.read_10x_h5(f"{CR}/{srr}/filtered_feature_bc_matrix.h5")
    a.var_names_make_unique()

    # Doublet scores, calculated separately for each sample on raw counts
    sc.pp.scrublet(a, random_state=0)

    a.obs["sample"] = srr
    a.obs["gsm"] = row["Sample Name"]
    a.obs["label"] = row["label"]
    a.obs["group"] = row["group_assignment"]
    a.obs["sex"] = row["sex"]
    adatas[srr] = a
    print(f"{srr} {row['label']} {row['group_assignment']}: {a.n_obs} cells, "
          f"{int(a.obs['predicted_doublet'].sum())} predicted doublets", flush=True)

# Combine; adding the sample ID to each barcode keeps cells from different samples distinct
adata = sc.concat(adatas, label="sample", index_unique="-", merge="same")
adata.obs["group"] = pd.Categorical(adata.obs["group"],
                                    categories=["Control", "Stable IPF", "Progressive IPF"])

# QC metrics
adata.var["mt"] = adata.var_names.str.startswith("MT-")
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
adata.var["hb"] = adata.var_names.str.contains(r"^HB[^(P)]")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], percent_top=None,
                           log1p=False, inplace=True)

print(f"\nCombined: {adata.n_obs:,} cells x {adata.n_vars:,} genes")
print(f"Mitochondrial genes: {int(adata.var['mt'].sum())}")

# Cells per sample before QC
pre = adata.obs.groupby(["sample", "label", "group"], observed=True).agg(
    cells=("total_counts", "size"),
    median_umis=("total_counts", "median"),
    median_genes=("n_genes_by_counts", "median"),
    median_pct_mt=("pct_counts_mt", "median"),
    predicted_doublets=("predicted_doublet", "sum"),
).reset_index()
pre.to_csv(f"{OUT}/results/cells_per_sample_preQC.csv", index=False)
print(pre.to_string(index=False))

adata.write_h5ad(f"{OUT}/data/adata_raw.h5ad")
print(f"\nSaved {OUT}/data/adata_raw.h5ad")
