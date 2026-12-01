# Annotation entropy of SCLC-A cells vs T cells in the MSK lung cancer data
# (adata.combined.mnnc.010920.h5ad, Chan et al. 2021) -- WITHOUT double normalization.
#
# Same as reproduce_annotation_entropy.py except Step 2. That script copies Argha's
# pipeline, which gives SCimilarity the already-normalized X as "counts", so the data
# is normalized twice. Here we first undo the file's normalization to get the true raw
# counts, so SCimilarity normalizes once, the way it was trained.
#
# Results vs reproduce_annotation_entropy.py (all cells, 25% / median / 75%):
#   SCLC-A: 0.60 / 1.11 / 1.50 here   vs   0.38 / 1.02 / 1.50 double-normalized
#   T cell: 0.10 / 0.41 / 0.85 here   vs   0.10 / 0.33 / 0.78 double-normalized
# Same conclusion (SCLC-A higher than T cells), fewer low-entropy SCLC-A cells.
#
# WORKFLOW
#   Step 1. Pick the cells: every SCLC-A cell and every T cell (author labels).
#   Step 2. Preprocess: recover raw counts from the stored X, align genes to
#           SCimilarity, lognorm_counts (normalizes once).
#   Step 3. Embed each cell with SCimilarity (128 numbers per cell).
#   Step 4. Find each cell's k=50 nearest neighbours in the SCimilarity reference
#           and count the reference cell types among them.
#   Step 5. Annotation entropy per cell:
#             p_i = (number of neighbours with cell type i) / 50
#             H   = -sum_i p_i * ln(p_i)
#           50 neighbours of one type -> H = 0; spread over many types -> higher H.
#           (Same as calculate_row_entropy in anotatn_dist_UMAP_space.py.)
#   Step 6. Save every cell's result to a CSV.
#   Step 7. Violin plot of H for each group.
#   Step 8. ECDF plot of H for each group (same data, no smoothing).
#
# If the CSV already exists they're skipped and only the
# summary + plot run (a few seconds), so you can change the plot without recomputing.

import os

# Numba's default OpenMP threading layer segfaults in this env (pip numba vs
# conda llvm-openmp) during sc.pp.normalize_total. Must be set before importing scanpy.
os.environ["NUMBA_THREADING_LAYER"] = "workqueue"

import json
import warnings

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import seaborn as sns
from matplotlib import pyplot as plt
from scimilarity import CellAnnotation, CellEmbedding
from scimilarity.utils import align_dataset, lognorm_counts

warnings.filterwarnings("ignore")


# --------------------------------------------------
# Settings
# --------------------------------------------------

model_path = "/Users/shivanim/Documents/peer_lab/scimilarity_test/models/model_v1.1"
data_path = "/Users/shivanim/Documents/peer_lab/scimilarity_test/data/adata.combined.mnnc.010920.h5ad"
out_dir = "/Users/shivanim/Documents/peer_lab/scimilarity_test/results/annotation_entropy"

label_col = "cell_type_fine"       # author annotation column in the MSK data
cell_types = ["SCLC-A", "T cell"]  # groups to compare (one violin each)
k = 50                             # number of nearest neighbours

# Set to e.g. 1000 for a quick test run (1000 random cells per type).
# None = use every cell of each type (~84k cells, takes a while).
n_per_type = None

rows_per_chunk = 5000  # rows of the 13 GB matrix read at a time (~0.5 GB each)

os.makedirs(out_dir, exist_ok=True)
tag = "all" if n_per_type is None else f"{n_per_type}_per_type"
tag += "_true_counts"  # keeps these files separate from reproduce_annotation_entropy.py's
results_csv = os.path.join(out_dir, f"annotation_entropy_{tag}.csv")


# --------------------------------------------------
# What the MSK data looks like
# --------------------------------------------------
# 147,137 cells x 23,301 genes, stored as a DENSE float32 matrix (13 GB on disk),
# too big to load into 16 GB of RAM, so we read it in chunks with h5py.
#
# obs columns: patient, tissue, histo (SCLC / LUAD / normal), treatment, ...
#   and author cell types at several resolutions: cell_type_coarse, cell_type_general,
#   cell_type_med, cell_type_fine (SCLC-A, SCLC-N, SCLC-P, T cell, Macrophage, ...).
#   (H_knn is Chan et al.'s own entropy of *patient* labels -- not what we compute here.)
#
# X is NOT raw counts: it's already normalized, log2(1 + counts / library_size * 5244.5),
# and obs["libsize"] is log10(library size). We undo it to get the raw counts back:
#   counts = (2^X - 1) * 10^libsize / 5244.5
# This gives whole numbers (checked: within 0.001 of an integer), so it's exact.

def recover_counts(x_log, log10_libsize):
    counts = np.exp2(x_log.astype(np.float64)) - 1
    counts *= (10 ** log10_libsize.astype(np.float64))[:, None] / 5244.5
    return np.round(counts).astype(np.float32)


if os.path.exists(results_csv):
    print("Found saved results, skipping Steps 1-6:", results_csv)
    results = pd.read_csv(results_csv, index_col=0)

else:
    # --------------------------------------------------
    # Step 1. Pick the cells
    # --------------------------------------------------

    print("Reading cell metadata...")
    obs = ad.read_h5ad(data_path, backed="r").obs
    genes = ad.read_h5ad(data_path, backed="r").var_names

    selected = []
    for ct in cell_types:
        idx = np.where(obs[label_col] == ct)[0]
        if n_per_type is not None and len(idx) > n_per_type:
            idx = np.random.default_rng(0).choice(idx, n_per_type, replace=False)
        print(f"  {ct}: {len(idx)} cells")
        selected.append(idx)
    selected = np.sort(np.concatenate(selected))


    # --------------------------------------------------
    # Steps 2-3. Preprocess + SCimilarity embeddings, one chunk at a time
    # --------------------------------------------------

    print("Loading SCimilarity embedding model...")
    ce = CellEmbedding(model_path)

    embeddings = []
    with h5py.File(data_path, "r") as f:
        X = f["X"]
        for start in range(0, X.shape[0], rows_per_chunk):
            end = min(start + rows_per_chunk, X.shape[0])
            rows = selected[(selected >= start) & (selected < end)]
            if len(rows) == 0:
                continue

            # Step 2: undo the file's normalization -> true raw counts in layers["counts"].
            # lognorm_counts then normalizes them once (per 10k + log1p).
            block = X[start:end][rows - start]
            counts = sp.csr_matrix(recover_counts(block, obs["libsize"].values[rows]))
            chunk = ad.AnnData(X=counts, var=pd.DataFrame(index=genes))
            chunk.layers["counts"] = counts
            chunk = align_dataset(chunk, ce.gene_order)  # reorder genes to SCimilarity's list
            chunk = lognorm_counts(chunk)

            # Step 3: embed
            embeddings.append(ce.get_embeddings(chunk.X))
            print(f"  embedded rows {start}-{end} ({len(rows)} cells)")

    embeddings = np.vstack(embeddings)
    print("Embedding shape:", embeddings.shape)
    del ce


    # --------------------------------------------------
    # Step 4. k=50 nearest neighbours in the SCimilarity reference
    # --------------------------------------------------

    # Loads the 8.6 GB reference kNN index
    print("Loading SCimilarity annotation model...")
    ca = CellAnnotation(model_path)

    # nn_stats["hits"]: per cell, a JSON string {"reference cell type": count among the 50}
    predictions, nn_idxs, nn_dists, nn_stats = ca.get_predictions_knn(embeddings, k=k)


    # --------------------------------------------------
    # Step 5. Annotation entropy per cell
    # --------------------------------------------------

    def annotation_entropy(hits_json):
        counts = np.array(list(json.loads(hits_json).values()))
        p = counts / counts.sum()
        return np.sum(p * np.log(1 / p))  # = -sum p ln p, written so one type gives 0.0 not -0.0

    results = pd.DataFrame(
        {
            "cell_type": obs[label_col].values[selected].astype(str),
            "scimilarity_prediction": predictions.values,
            "hits": nn_stats["hits"].values,
            "min_dist": nn_stats["min_dist"].values,
        },
        index=obs.index[selected],
    )
    results["annotation_entropy"] = results["hits"].apply(annotation_entropy)


    # --------------------------------------------------
    # Step 6. Save every cell's result
    # --------------------------------------------------

    results.to_csv(results_csv)
    print("Saved per-cell results:", results_csv)


# --------------------------------------------------
# Summary
# --------------------------------------------------

print("\nAnnotation entropy per group:")
print(results.groupby("cell_type")["annotation_entropy"].describe().round(3))

print("\nTop SCimilarity predictions per group:")
for ct in cell_types:
    top = results.loc[results["cell_type"] == ct, "scimilarity_prediction"].value_counts().head(5)
    print(f"  {ct}: " + ", ".join(f"{name} ({n})" for name, n in top.items()))


# --------------------------------------------------
# Step 7. Violin plot
# --------------------------------------------------

# Same figure size as anotatn_dist_UMAP_space.py. common_norm=True keeps both violins
# on one width scale (like Argha's Figure 7); without it, hue= stretches each to full width.
plt.figure(figsize=(16, 10))
sns.violinplot(data=results, x="cell_type", y="annotation_entropy", order=cell_types,
               hue="cell_type", hue_order=cell_types, legend=False, common_norm=True)
plt.xlabel("Cell clusters")
plt.ylabel("Annotation entropy")
plt.title("MSK Lung cancer data (true counts, normalized once)")
plt.grid()
fig_path = os.path.join(out_dir, f"annotation_entropy_violin_{tag}.png")
plt.savefig(fig_path, bbox_inches="tight", dpi=150)
print("\nSaved figure:", fig_path)
plt.show()


# --------------------------------------------------
# Step 8. ECDF plot
# --------------------------------------------------

# For each entropy value x on the x-axis, the y-axis is the fraction of cells with
# entropy <= x. A curve further to the RIGHT = higher entropy overall.
# The curve's starting height at x = 0 = fraction of cells with entropy exactly 0
# (all 50 neighbours one type). Unlike the violin, nothing is smoothed.
plt.figure(figsize=(8, 6))
sns.ecdfplot(data=results, x="annotation_entropy", hue="cell_type", hue_order=cell_types,
             linewidth=2)
plt.axhline(0.5, color="gray", linestyle="--", linewidth=1)  # where it crosses = the median
plt.xlabel("Annotation entropy")
plt.ylabel("Fraction of cells with entropy ≤ x")
plt.title("MSK Lung cancer data (true counts, normalized once)")
plt.grid(alpha=0.3)
fig_path = os.path.join(out_dir, f"annotation_entropy_ecdf_{tag}.png")
plt.savefig(fig_path, bbox_inches="tight", dpi=150)
print("Saved figure:", fig_path)
plt.show()

print("DONE")
