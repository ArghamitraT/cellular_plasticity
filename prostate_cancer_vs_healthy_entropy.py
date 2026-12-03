# Annotation entropy (k = 50) of prostate CANCER cells vs HEALTHY prostate cells,
# starting from the raw downloaded data. No cell types are used anywhere.
#
#   Cancer:  cells the AUTHORS labelled tumour (Adeno or NEPC) in the prostate cancer data
#            (Chan et al. 2022, GSE210358). Their tumour file decides which cells are in;
#            SCimilarity is only used for the entropy.
#   Healthy: every cell in the healthy prostate data (GSE117403, 3 donors).
#
# WORKFLOW
#   Step 1. Cancer: read the authors' tumour file, then the 14 per-sample count files,
#           keeping only the tumour cells. Healthy: read the 3 donors' 10x files.
#   Step 2. Preprocess each dataset the SCimilarity way: align genes, lognorm_counts.
#   Step 3. Embed every cell with SCimilarity (128 numbers per cell). Saved to .npy.
#   Step 4. Find each cell's 50 nearest reference cells, count their labels ("hits"),
#           annotation entropy H = -sum_i p_i ln p_i (p_i = share of the 50 with label i).
#   Step 5. Save every cell's result to a CSV.
#   Step 6. Summary per group and per sample/donor.
#   Step 7. Violin plot (cut=0: violins stop at the real min/max, nothing below 0).
#
# Slow steps are saved and reused: if the results CSV exists, Steps 1-5 are skipped;
# if the embeddings exist, Steps 1-3 are skipped.
# Run: python prostate_cancer_vs_healthy_entropy.py   (first run ~20-30 min)

import os

# Numba's default OpenMP threading layer segfaults in this env (pip numba vs
# conda llvm-openmp) during sc.pp.normalize_total. Must be set before importing scanpy.
os.environ["NUMBA_THREADING_LAYER"] = "workqueue"

import glob
import json
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import seaborn as sns
from matplotlib import pyplot as plt
from scimilarity import CellAnnotation, CellEmbedding
from scimilarity.utils import align_dataset, lognorm_counts

warnings.filterwarnings("ignore")
pd.set_option("display.width", 200)
pd.set_option("display.max_rows", 100)
pd.set_option("display.max_columns", 20)


# --------------------------------------------------
# Settings
# --------------------------------------------------

root = "/Users/shivanim/Documents/peer_lab/scimilarity_test"
model_path = os.path.join(root, "models/model_v1.1")
cancer_dir = os.path.join(root, "data/prostate_human_cancer_raw")
tumour_file = os.path.join(cancer_dir, "GSM6428952_obs.alltumorcellsonly.txt.gz")
healthy_dir = os.path.join(root, "data/prostate_healthy_raw")
out_dir = os.path.join(root, "results/prostate_cancer_vs_healthy_entropy")

k = 50
groups = ["Cancer", "Healthy"]                    # left to right in the violin plot
group_colors = {"Cancer": "C0", "Healthy": "C1"}  # C0 = blue, C1 = orange
healthy_donors = ["D17_FACS", "D27_FACS", "Pd"]
min_cells = 50  # per-sample table only shows samples with at least this many cells

# Sample name for each cancer file, by GSM number. Three files don't contain the sample
# name the tumour file uses (JZ_HMP_04 = HMP04, JZHP_3 = HMP13, JZHP_04 = HMP16).
gsm_to_sample = {
    "GSM6428952": "HMP04",  "GSM6428953": "HMP05",  "GSM6428954": "HMP08",
    "GSM6428955": "HMP11_1", "GSM6428956": "HMP11_2", "GSM6428957": "HMP13",
    "GSM6428958": "HMP14B", "GSM6428959": "HMP15",  "GSM6428960": "HMP16",
    "GSM6428961": "HMP17",  "GSM6428962": "HMP19",  "GSM6428963": "HMP20",
    "GSM6428964": "HMP25",  "GSM6428965": "HMP26",
}

os.makedirs(out_dir, exist_ok=True)
embeddings_file = os.path.join(out_dir, "embeddings_cancer_and_healthy.npy")
cells_file = os.path.join(out_dir, "cells_cancer_and_healthy.csv")  # row i = embedding row i
results_csv = os.path.join(out_dir, f"annotation_entropy_cancer_vs_healthy_k{k}.csv")


def annotation_entropy(hits_json):
    counts = np.array(list(json.loads(hits_json).values()))
    p = counts / counts.sum()
    return np.sum(p * np.log(1 / p))  # = -sum p ln p, written so one label gives 0.0 not -0.0


if os.path.exists(results_csv):
    print("Found saved results, skipping Steps 1-5:", results_csv)
    results = pd.read_csv(results_csv, index_col=0)

else:
    if os.path.exists(embeddings_file):
        print("Found saved embeddings, skipping Steps 1-3:", embeddings_file)
        embeddings = np.load(embeddings_file)
        cells = pd.read_csv(cells_file, index_col=0)

    else:
        # --------------------------------------------------
        # Step 1a. Cancer: tumour cells only
        # --------------------------------------------------
        # Tumour file IDs are "<sample>_<barcode>". The count files only have the barcode
        # (barcodes repeat across samples), so each cell's ID is built as sample + barcode.

        tumour = pd.read_csv(tumour_file, sep="\t", index_col=0, usecols=[0, 31])  # ct_general
        print(f"Authors' tumour file: {len(tumour)} tumour cells")

        pieces = []
        for path in sorted(glob.glob(os.path.join(cancer_dir, "*_dense.csv.gz"))):
            sample = gsm_to_sample[os.path.basename(path).split("_")[0]]
            df = pd.read_csv(path, index_col=0)
            df.index = sample + "_" + df.index.astype(str)
            df = df[df.index.isin(tumour.index)].drop(columns="CLUSTER")
            print(f"  {sample}: {len(df)} tumour cells")
            pieces.append(ad.AnnData(
                X=sp.csr_matrix(df.values.astype(np.float32)),
                obs=pd.DataFrame({"group": "Cancer", "sample": sample,
                                  "author_label": tumour.loc[df.index, "ct_general"].values},
                                 index=df.index),
                var=pd.DataFrame(index=df.columns),
            ))
            del df
        # Files have slightly different gene lists; "outer" keeps every gene (missing = 0)
        cancer = ad.concat(pieces, join="outer")
        print(f"Cancer: {cancer.n_obs} cells (tumour file had {len(tumour)})")
        del pieces


        # --------------------------------------------------
        # Step 1b. Healthy: every cell
        # --------------------------------------------------
        # 10x files per donor: matrix (genes x cells), genes (Ensembl ID + name), barcodes.

        pieces = []
        for donor in healthy_donors:
            prefix = os.path.join(healthy_dir, f"GSE117403_{donor}_filtered_")
            X = scipy.io.mmread(prefix + "matrix.mtx.gz").T.tocsr().astype(np.float32)  # -> cells x genes
            genes = pd.read_csv(prefix + "genes.tsv.gz", sep="\t", header=None)[1].values
            barcodes = pd.read_csv(prefix + "barcodes.tsv.gz", sep="\t", header=None)[0].astype(str).values
            piece = ad.AnnData(
                X=X,
                obs=pd.DataFrame({"group": "Healthy", "sample": donor, "author_label": ""},
                                 index=donor + "_" + barcodes),
                var=pd.DataFrame(index=genes),
            )
            piece.var_names_make_unique()  # 34 gene names appear twice
            print(f"  {donor}: {piece.n_obs} cells")
            pieces.append(piece)
        healthy = ad.concat(pieces, join="outer")
        print(f"Healthy: {healthy.n_obs} cells")
        del pieces


        # --------------------------------------------------
        # Steps 2-3. Preprocess + embed, one dataset at a time
        # --------------------------------------------------

        print("\nLoading SCimilarity embedding model...")
        ce = CellEmbedding(model_path)
        upper_to_scim = {gene.upper(): gene for gene in ce.gene_order}

        def embed(adata, name):
            adata.layers["counts"] = adata.X.copy()
            adata = align_dataset(adata, ce.gene_order)
            adata = lognorm_counts(adata)
            print(f"Embedding {name} ({adata.n_obs} cells)...")
            return ce.get_embeddings(adata.X)

        # Cancer gene names are ALL CAPITALS (C1ORF112); SCimilarity uses C1orf112.
        # Rename to SCimilarity's spelling so those ~360 genes aren't dropped.
        cancer.var_names = [upper_to_scim.get(gene.upper(), gene) for gene in cancer.var_names]
        cancer.var_names_make_unique()
        print(f"Cancer genes in SCimilarity's list: {cancer.var_names.isin(ce.gene_order).sum()} of {len(ce.gene_order)}")
        print(f"Healthy genes in SCimilarity's list: {healthy.var_names.isin(ce.gene_order).sum()} of {len(ce.gene_order)}")

        cells = pd.concat([cancer.obs, healthy.obs])
        embeddings = np.vstack([embed(cancer, "cancer"), embed(healthy, "healthy")])
        del ce, cancer, healthy

        np.save(embeddings_file, embeddings)
        cells.to_csv(cells_file)
        print("Saved embeddings:", embeddings_file, embeddings.shape)


    # --------------------------------------------------
    # Step 4. 50 nearest reference cells -> annotation entropy
    # --------------------------------------------------

    print("Loading SCimilarity annotation model...")
    ca = CellAnnotation(model_path)
    _, _, _, nn_stats = ca.get_predictions_knn(embeddings, k=k)

    results = cells.copy()
    results["hits"] = nn_stats["hits"].values  # label counts among the 50 neighbours
    results["annotation_entropy"] = results["hits"].apply(annotation_entropy)


    # --------------------------------------------------
    # Step 5. Save
    # --------------------------------------------------

    results.to_csv(results_csv)
    print("Saved per-cell results:", results_csv)


# --------------------------------------------------
# Step 6. Summary
# --------------------------------------------------

print(f"\nAnnotation entropy per group (k = {k}):")
by_group = results.groupby("group")["annotation_entropy"]
summary = by_group.describe().loc[groups]
summary["frac_zero"] = by_group.apply(lambda h: (h == 0).mean())
print(summary.round(3))

# One median per sample/donor, so one big sample can't drive the result
print(f"\nMedian entropy per sample/donor (samples with >= {min_cells} cells):")
per_sample = results.groupby(["group", "sample"])["annotation_entropy"].agg(["median", "size"])
per_sample = per_sample[per_sample["size"] >= min_cells].round(3)
print(per_sample.to_string())


# --------------------------------------------------
# Step 7. Violin plot
# --------------------------------------------------

n = results["group"].value_counts()
plt.figure(figsize=(10, 8))
sns.violinplot(data=results, x="group", y="annotation_entropy", order=groups,
               hue="group", hue_order=groups, palette=group_colors, legend=False, common_norm=True, cut=0)
plt.xticks(range(len(groups)), [f"{g}\n(n={n[g]})" for g in groups])
plt.ylim(-0.05, results["annotation_entropy"].max() + 0.1)
plt.xlabel("")
plt.ylabel("Annotation entropy")
plt.title(f"Prostate: healthy cells vs authors' tumour cells, k = {k} neighbours")
plt.grid()
# new name so the earlier version (Healthy left, blue) is kept
fig_path = os.path.join(out_dir, f"annotation_entropy_violin_cancer_vs_healthy_k{k}_cancer_left.png")
plt.savefig(fig_path, bbox_inches="tight", dpi=150)
print("\nSaved figure:", fig_path)
plt.show()

print("DONE")
