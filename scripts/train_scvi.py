
import scanpy as sc
import scvi
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

#configure output directory
Path("results").mkdir(exist_ok=True)
sc.settings.figdir = Path("results")

#random seed for reproducibility
scvi.settings.seed = 42

#load preprocessed data
adata = sc.read_h5ad("data/luad_hvg.h5ad")

print("Training dataset:", adata.shape)

#configure scVI to use raw UMI counts
scvi.model.SCVI.setup_anndata(
    adata,
    layer="counts"
)

#initialize variational autoencoder
model = scvi.model.SCVI(
    adata,
    n_latent=50,
    n_hidden=128,
    n_layers=2,
    dropout_rate=0.1,
    use_batch_norm="both",
    gene_likelihood="nb"
)

print(model)

#train model with early stopping
model.train(
    max_epochs=100,
    train_size=0.9,
    validation_size=0.1,
    early_stopping=True,
    early_stopping_patience=10,
    check_val_every_n_epoch=1,
    accelerator="cpu",
    devices=1
)

#Extract training and validation loss
train_loss = model.history["elbo_train"]
val_loss = model.history["elbo_validation"]

#save loss values
train_loss.to_csv("results/scvi_training_loss.csv")
val_loss.to_csv("results/scvi_validation_loss.csv")

# plot training and validation loss
plt.figure(figsize=(8, 5))

plt.plot(
    train_loss.index,
    train_loss.iloc[:, 0],
    label="Training loss"
)

plt.plot(
    val_loss.index,
    val_loss.iloc[:, 0],
    label="Validation loss"
)

plt.xlabel("Epoch")
plt.ylabel("Negative ELBO")
plt.title("scVI Training and Validation Loss")
plt.legend()
plt.tight_layout()

plt.savefig("results/scvi_loss.png", dpi=300)
plt.close()

# extract learned latent representation
adata.obsm["X_scVI"] = model.get_latent_representation()

print(
    "Latent representation shape:",
    adata.obsm["X_scVI"].shape
)

# save trained model
model.save("data/scvi_model", overwrite=True)

# save dataset with latent representation
adata.write_h5ad("data/luad_scvi.h5ad")
print("scVI training complete!")
