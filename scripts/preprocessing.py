import gzip
from pathlib import Path

import pandas as pd
import numpy as np
import scanpy as sc
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from scipy.sparse import csr_matrix

#configure paths

counts_path = "data/GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz"
metadata_path = "data/GSE131907_Lung_Cancer_cell_annotation.txt.gz"

Path("results").mkdir(exist_ok=True)

sc.settings.figdir = Path("results")
sc.settings.set_figure_params(dpi=100, dpi_save=300)

#load metadata

print("Loading metadata...")

metadata = pd.read_csv(metadata_path, sep="\t")
metadata = metadata.set_index("Index")

print("Total annotated cells:", len(metadata))

#select primary tumor and lung cells

metadata = metadata[
    metadata["Sample"].str.startswith(
        ("LUNG_T", "LUNG_N"), na=False
    )
]

print("Eligible lung cells:", len(metadata))

#identify availble cells in raw count matrix 

with gzip.open(counts_path, "rt") as f:
    available_cells = f.readline().strip().split("\t")[1:]

metadata = metadata.loc[
    metadata.index.intersection(available_cells)
]

# random selection of 5,000 cells

metadata = metadata.sample(
    n=min(5000, len(metadata)),
    random_state=42
)

selected_cells = metadata.index.tolist()

if not selected_cells:
    raise ValueError("No matching cells found. Check sample names.")

print("Selected cells:", len(selected_cells))

# load selected raw counts

print("Loading raw count matrix...")

counts = pd.read_csv(
    counts_path,
    sep="\t",
    usecols=["Index"] + selected_cells,
    index_col="Index",
    dtype={cell: np.int32 for cell in selected_cells}
)

# 7. Create AnnData object

adata = sc.AnnData(
    X=csr_matrix(counts.T.values),
    obs=metadata.loc[counts.columns].copy(),
    var=pd.DataFrame(index=counts.index)
)

adata.var_names_make_unique()

del counts

print("Dataset before QC:", adata.shape)

# 8. Calculate quality-control metrics

adata.var["mt"] = adata.var_names.str.startswith("MT-")

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    percent_top=None,
    inplace=True
)

# generate QC plots before filtering

sc.pl.violin(
    adata,
    keys=[
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt"
    ],
    jitter=0.4,
    multi_panel=True,
    show=False,
    save="_before_QC.png"
)

plt.close("all")

# apply publication QC filtering

print("Applying QC filters...")

cells_before = adata.n_obs

adata = adata[
    (adata.obs["n_genes_by_counts"] >= 200) &
    (adata.obs["n_genes_by_counts"] <= 10000) &
    (adata.obs["total_counts"] >= 100) &
    (adata.obs["total_counts"] <= 150000) &
    (adata.obs["pct_counts_mt"] <= 20)
].copy()

if adata.n_obs == 0:
    raise ValueError("No cells remained after QC.")

# Retain genes expressed in at least 0.1% of cells

sc.pp.filter_genes(
    adata,
    min_cells=int(np.ceil(0.001 * adata.n_obs))
)

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    percent_top=None,
    inplace=True
)

#QC plots after filtering

sc.pl.violin(
    adata,
    keys=[
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt"
    ],
    jitter=0.4,
    multi_panel=True,
    show=False,
    save="_after_QC.png"
)

plt.close("all")
#reserve raw UMI counts for deep learning
adata.layers["counts"] = adata.X.copy()

#save preprocessed dataset
adata.write_h5ad("data/luad_preprocessed.h5ad")
