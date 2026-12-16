from pathlib import Path

import scanpy as sc
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

# Configure output directory
Path("results").mkdir(exist_ok=True)
sc.settings.figdir = Path("results")
sc.settings.set_figure_params(dpi=100, dpi_save=300)

# Load preprocessed data
adata = sc.read_h5ad("data/luad_preprocessed.h5ad")

print("Starting dataset:", adata.shape)

#Normalize to account for sequencing depths
sc.pp.normalize_total(adata, target_sum=10000)

# Log transformation
sc.pp.log1p(adata)

# Identify highly variable genes
sc.pp.highly_variable_genes(
    adata,
    n_top_genes=2000,
    flavor="seurat"
)

# Visualize highly variable genes
sc.pl.highly_variable_genes(
    adata,
    show=False,
    save="_HVG.png"
)

plt.close("all")

adata = adata[:, adata.var["highly_variable"]].copy()

print("Dataset after HVG selection:", adata.shape)

# Save shared dataset for scVI
# Raw UMI counts remain in layers["counts"]

adata.write_h5ad("data/luad_hvg.h5ad")

#scale data
sc.pp.scale(adata, max_value=10)

#run pca

sc.tl.pca(
    adata,
    n_comps=50,
    random_state=42
)

# Generate elbow plot
sc.pl.pca_variance_ratio(
    adata,
    n_pcs=50,
    log=False,
    show=False,
    save="_elbow.png"
)

plt.close("all")

# Save PCA results
adata.write_h5ad("data/luad_pca.h5ad")

#Construct nearest-neighbor graph
sc.pp.neighbors(
    adata,
    n_neighbors=15,
    n_pcs=50,
    random_state=42
)

# Generate UMAP
sc.tl.umap(adata, random_state=42)

#visualize batch effects
sc.pl.umap(
    adata,
    color=["Cell_type", "Sample", "Sample_Origin"],
    show=False,
    save="_before_integration.png"
)

plt.close("all")

# Save baseline results
adata.write_h5ad("data/luad_pca.h5ad")

#Perform Leiden clustering
sc.tl.leiden(
    adata,
    resolution=1.0,
    random_state=42
)

print("Number of clusters:", adata.obs["leiden"].nunique())

# Visualize clusters and cell type annotations
sc.pl.umap(
    adata,
    color=["leiden", "Cell_type"],
    show=False,
    save="_pca_clusters.png"
)

plt.close("all")

# Save clustering results
adata.write_h5ad("data/luad_pca.h5ad")
