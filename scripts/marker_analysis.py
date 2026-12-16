import scanpy as sc
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

sc.settings.figdir = Path("results")

# Load saved clustering results
adata = sc.read_h5ad("data/luad_pca.h5ad")

# Load full gene expression dataset
markers = sc.read_h5ad("data/luad_preprocessed.h5ad")

# Transfer existing cluster assignments
markers = markers[adata.obs_names].copy()
markers.obs["leiden"] = adata.obs["leiden"].copy()

# Normalize and log-transform expression
sc.pp.normalize_total(markers, target_sum=10000)
sc.pp.log1p(markers)

# Identify marker genes
sc.tl.rank_genes_groups(
    markers,
    groupby="leiden",
    method="wilcoxon"
)

# Save marker gene results
sc.get.rank_genes_groups_df(
    markers,
    group=None
).to_csv(
    "results/pca_cluster_markers.csv",
    index=False
)

# Generate dot plot
sc.pl.rank_genes_groups_dotplot(
    markers,
    n_genes=5,
    show=False,
    save="_pca_markers.png"
)

plt.close("all")