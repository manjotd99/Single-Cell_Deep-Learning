
import scanpy as sc
import pandas as pd
import numpy as np

from sklearn.metrics import (
    silhouette_score,
    silhouette_samples,
    adjusted_rand_score,
    normalized_mutual_info_score
)

#load both datasets
pca = sc.read_h5ad("data/luad_pca.h5ad")
dl = sc.read_h5ad("data/luad_scvi.h5ad")

#Ensure both datasets contain the same cells
assert set(pca.obs_names) == set(dl.obs_names)

#Match cell order
dl = dl[pca.obs_names].copy()

#extract representations
pca_embedding = pca.obsm["X_pca"][:, :50]
scvi_embedding = dl.obsm["X_scVI"]

#extract published cell-type labels
labels = pca.obs["Cell_type"].astype(str)

#measure biological separation
pca_silhouette = silhouette_score(
    pca_embedding, labels
)

scvi_silhouette = silhouette_score(
    scvi_embedding, labels
)

#compare Leiden clusters with published labels
pca_ari = adjusted_rand_score(
    labels, pca.obs["leiden"]
)

scvi_ari = adjusted_rand_score(
    labels, dl.obs["leiden"]
)

pca_nmi = normalized_mutual_info_score(
    labels, pca.obs["leiden"]
)

scvi_nmi = normalized_mutual_info_score(
    labels, dl.obs["leiden"]
)

#Evaluate sample-associated separation
# Compare samples within the same cell type and tissue origin

def sample_silhouette(embedding, obs):

    scores = []

    groups = obs.groupby(
        ["Cell_type", "Sample_Origin"],
        observed=True
    ).indices

    for group, indices in groups.items():

        samples = obs.iloc[indices]["Sample"]

        if 2 <= samples.nunique() < len(indices):

            values = silhouette_samples(
                embedding[indices],
                samples
            )

            scores.append(np.abs(values).mean())

    return np.mean(scores) if scores else np.nan


pca_sample = sample_silhouette(
    pca_embedding, pca.obs
)

scvi_sample = sample_silhouette(
    scvi_embedding, dl.obs
)

#create comparison table
results = pd.DataFrame({
    "Metric": [
        "Number of clusters",
        "Cell-type silhouette",
        "Adjusted Rand Index",
        "Normalized Mutual Information",
        "Sample silhouette"
    ],
    "PCA": [
        pca.obs["leiden"].nunique(),
        pca_silhouette,
        pca_ari,
        pca_nmi,
        pca_sample
    ],
    "scVI": [
        dl.obs["leiden"].nunique(),
        scvi_silhouette,
        scvi_ari,
        scvi_nmi,
        scvi_sample
    ]
})

#display and save results
print(results.to_string(index=False))

results.to_csv(
    "results/benchmark_metrics.csv",
    index=False
)


