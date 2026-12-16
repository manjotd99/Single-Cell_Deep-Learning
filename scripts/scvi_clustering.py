
import scanpy as sc
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

#configure output directory
sc.settings.figdir = Path("results")
sc.settings.set_figure_params(dpi=100, dpi_save=300)

# load trained scVI dataset
adata = sc.read_h5ad("data/luad_scvi.h5ad")

print("Dataset:", adata.shape)
print("Latent dimensions:", adata.obsm["X_scVI"].shape)

#construct nearest-neighbor graph
sc.pp.neighbors(
    adata,
    n_neighbors=15,
    use_rep="X_scVI",
    random_state=42
)

#generate UMAP
sc.tl.umap(adata, random_state=42)

#perform Leiden clustering
sc.tl.leiden(
    adata,
    resolution=1.0,
    random_state=42
)

print("Number of clusters:",
      adata.obs["leiden"].nunique())

#Visualize results
sc.pl.umap(
    adata,
    color=["leiden", "Cell_type", "Sample", "Sample_Origin"],
    show=False,
    save="_scvi_clusters.png"
)

plt.close("all")

#Save results
adata.write_h5ad("data/luad_scvi.h5ad")

