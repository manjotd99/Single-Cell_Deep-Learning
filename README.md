# Deep Learning for Single-Cell Transcriptomics: PCA vs. scVI

## Overview
This project benchmarks traditional principal component analysis (PCA) against scVI, a probabilistic variational autoencoder, for dimensionality reduction and clustering of lung adenocarcinoma single-cell RNA-seq data.

The objective is to evaluate whether nonlinear representation learning improves biological cell-type separation, clustering agreement, and sample mixing.

## Dataset
- **Accession:** [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907)
- **Tissue:** Lung adenocarcinoma and normal lung tissue
- **Initial subset:** 5,000 cells
- **Features:** 2,000 highly variable genes

## Methodology
1. Data preprocessing, quality control, and highly variable gene selection.
2. PCA-based dimensionality reduction using 50 principal components.
3. scVI-based representation learning using 50 latent dimensions.
4. Nearest-neighbor graph construction, UMAP visualization, and Leiden clustering.
5. Quantitative benchmarking against published cell-type annotations.

### Deep Learning Configuration
| Hyperparameter | Value |
|---|---|
| Architecture | Variational autoencoder |
| Latent dimensions | 50 |
| Hidden layers | 2 |
| Hidden units | 128 |
| Dropout | 0.1 |
| Batch normalization | Encoder and decoder |
| Training/validation split | 90/10 |
| Maximum epochs | 100 |
| Early stopping patience | 10 |
| Gene likelihood | Negative binomial |

## Results
![PCA clustering](results/umap_pca_clusters.png)

![scVI clustering](results/umap_scvi_clusters.png)

| Metric | PCA | scVI |
|---|---:|---:|
| Cell-type silhouette ↑ | **0.2111** | 0.1591 |
| Adjusted Rand Index ↑ | 0.3914 | **0.4136** |
| Normalized Mutual Information ↑ | 0.7029 | **0.7206** |
| Absolute sample silhouette ↓ | 0.1844 | **0.1717** |

### Key Findings
- scVI improved clustering agreement with published cell-type annotations.
- scVI achieved approximately 6.9% lower absolute sample silhouette, suggesting improved sample mixing.
- PCA maintained stronger overall cell-type separation.
- Neither method consistently outperformed the other, highlighting the importance of multi-metric benchmarking.

## Limitations
This exploratory benchmark uses a subset of one dataset and cell-level validation. Hyperparameters were not systematically optimized. Sample mixing does not establish technical batch-effect removal, and independent patient-level validation remains future work.

## Technologies
Python · PyTorch · scVI-tools · Scanpy · scikit-learn · Pandas · NumPy · Matplotlib

## Reference
[Kim et al., Nature Communications (2020)](https://doi.org/10.1038/s41467-020-16164-1)

