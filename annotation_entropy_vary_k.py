# Annotation entropy of SCLC-A cells vs T cells in the MSK lung cancer data, repeated
# for several numbers of nearest neighbours: k = 50, 100, 150, 200, 250.
#
# Same preprocessing as annotation_entropy_true_counts.py (raw counts recovered from the
# stored X, normalized once). The only thing that changes between runs is k.
#
# WORKFLOW
#   Step 1. Pick the cells: every SCLC-A cell and every T cell (author labels).
#   Step 2. Preprocess: recover raw counts, align genes to SCimilarity, lognorm_counts.
#   Step 3. Embed each cell with SCimilarity (128 numbers per cell).
#           Embeddings don't depend on k, so they're computed ONCE and saved to a
#           .npy file. Later runs load the file instead of re-embedding.
#   Step 4. For each k: find each cell's k nearest neighbours in the SCimilarity
#           reference and count the reference cell types among them.
#   Step 5. For each k: annotation entropy per cell
#             p_i = (number of neighbours with cell type i) / k
#             H   = -sum_i p_i * ln(p_i)
#           k neighbours of one type -> H = 0; max possible H = ln(k).
#   Step 6. For each k: save every cell's result to a CSV (k in the file name).
#   Step 7. For each k: violin plot and ECDF plot (k in the title and file name).
#   Step 8. Summary across k: median entropy (and 25%-75% range) vs k, one line per group.
#
# Each k's CSV is skipped if it already exists, so re-running only redraws the plots.
# Figures are saved, not shown (10+ pop-up windows otherwise) -- open them from out_dir.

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
out_dir = "/Users/shivanim/Documents/peer_lab/scimilarity_test/results/annotation_entropy_vary_k"

label_col = "cell_type_fine"         # author annotation column in the MSK data
cell_types = ["SCLC-A", "T cell"]    # groups to compare
k_values = [50, 100, 150, 200, 250]  # numbers of nearest neighbours to try

# Set to e.g. 1000 for a quick test run (1000 random cells per type).
# None = use every cell of each type (~84k cells, takes a while).
n_per_type = None

rows_per_chunk = 5000  # rows of the 13 GB matrix read at a time (~0.5 GB each)

os.makedirs(out_dir, exist_ok=True)
tag = "all" if n_per_type is None else f"{n_per_type}_per_type"
tag += "_true_counts"
embeddings_file = os.path.join(out_dir, f"embeddings_{tag}.npy")
cells_file = os.path.join(out_dir, f"cells_{tag}.csv")  # which cell each embedding row is


def results_csv(k):
    return os.path.join(out_dir, f"annotation_entropy_{tag}_k{k}.csv")


# X in the MSK file is already normalized: log2(1 + counts / library_size * 5244.5),
# and obs["libsize"] is log10(library size). Undo it to get the raw counts back.
# (See annotation_entropy_true_counts.py and test_raw_data_normalization.py.)
def recover_counts(x_log, log10_libsize):
    counts = np.exp2(x_log.astype(np.float64)) - 1
    counts *= (10 ** log10_libsize.astype(np.float64))[:, None] / 5244.5
    return np.round(counts).astype(np.float32)


def annotation_entropy(hits_json):
    counts = np.array(list(json.loads(hits_json).values()))
    p = counts / counts.sum()
    return np.sum(p * np.log(1 / p))  # = -sum p ln p, written so one type gives 0.0 not -0.0


# --------------------------------------------------
# Steps 1-3. Pick cells, preprocess, embed (once, then saved)
# --------------------------------------------------

if os.path.exists(embeddings_file):
    print("Found saved embeddings, skipping Steps 1-3:", embeddings_file)
    embeddings = np.load(embeddings_file)
    cells = pd.read_csv(cells_file, index_col=0)

else:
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

            block = X[start:end][rows - start]
            counts = sp.csr_matrix(recover_counts(block, obs["libsize"].values[rows]))
            chunk = ad.AnnData(X=counts, var=pd.DataFrame(index=genes))
            chunk.layers["counts"] = counts
            chunk = align_dataset(chunk, ce.gene_order)
            chunk = lognorm_counts(chunk)

            embeddings.append(ce.get_embeddings(chunk.X))
            print(f"  embedded rows {start}-{end} ({len(rows)} cells)")

    embeddings = np.vstack(embeddings)
    del ce

    # Row i of embeddings = row i of cells
    cells = pd.DataFrame({"cell_type": obs[label_col].values[selected].astype(str)},
                         index=obs.index[selected])
    np.save(embeddings_file, embeddings)
    cells.to_csv(cells_file)
    print("Saved embeddings:", embeddings_file, embeddings.shape)


# --------------------------------------------------
# Steps 4-6. For each k: neighbours, entropy, save
# --------------------------------------------------

ca = None  # the 8.6 GB reference index, loaded only if some k still needs computing
all_results = {}
for k in k_values:
    if os.path.exists(results_csv(k)):
        print(f"k={k}: found saved results, skipping:", results_csv(k))
        all_results[k] = pd.read_csv(results_csv(k), index_col=0)
        continue

    if ca is None:
        print("Loading SCimilarity annotation model...")
        ca = CellAnnotation(model_path)

    print(f"k={k}: finding nearest neighbours...")
    predictions, nn_idxs, nn_dists, nn_stats = ca.get_predictions_knn(embeddings, k=k)

    results = cells.copy()
    results["scimilarity_prediction"] = predictions.values
    results["hits"] = nn_stats["hits"].values
    results["min_dist"] = nn_stats["min_dist"].values
    results["annotation_entropy"] = results["hits"].apply(annotation_entropy)

    results.to_csv(results_csv(k))
    print(f"k={k}: saved per-cell results:", results_csv(k))
    all_results[k] = results


# --------------------------------------------------
# Summary table
# --------------------------------------------------

summary = []
for k, results in all_results.items():
    for ct in cell_types:
        h = results.loc[results["cell_type"] == ct, "annotation_entropy"]
        summary.append({"k": k, "cell_type": ct, "n_cells": len(h),
                        "q25": h.quantile(0.25), "median": h.median(), "q75": h.quantile(0.75),
                        "frac_zero": (h == 0).mean(), "max_possible": np.log(k)})
summary = pd.DataFrame(summary)
print("\nAnnotation entropy per group and k:")
print(summary.round(3).to_string(index=False))
summary.to_csv(os.path.join(out_dir, f"summary_{tag}.csv"), index=False)


# --------------------------------------------------
# Step 7. For each k: violin plot and ECDF plot
# --------------------------------------------------

# Same y-axis on every violin and x-axis on every ECDF, so plots for different k compare directly
h_max = max(r["annotation_entropy"].max() for r in all_results.values())

for k, results in all_results.items():
    # Violin (same style as annotation_entropy_true_counts.py)
    plt.figure(figsize=(16, 10))
    sns.violinplot(data=results, x="cell_type", y="annotation_entropy", order=cell_types,
                   hue="cell_type", hue_order=cell_types, legend=False, common_norm=True)
    plt.ylim(-0.2, h_max + 0.2)
    plt.xlabel("Cell clusters")
    plt.ylabel("Annotation entropy")
    plt.title(f"MSK Lung cancer data (true counts, normalized once), k = {k} neighbours")
    plt.grid()
    plt.savefig(os.path.join(out_dir, f"annotation_entropy_violin_{tag}_k{k}.png"),
                bbox_inches="tight", dpi=150)
    plt.close()

    # ECDF: fraction of cells with entropy <= x. Crossing the dashed line = the median.
    plt.figure(figsize=(8, 6))
    sns.ecdfplot(data=results, x="annotation_entropy", hue="cell_type", hue_order=cell_types,
                 linewidth=2)
    plt.axhline(0.5, color="gray", linestyle="--", linewidth=1)
    plt.xlim(-0.1, h_max + 0.1)
    plt.xlabel("Annotation entropy")
    plt.ylabel("Fraction of cells with entropy ≤ x")
    plt.title(f"MSK Lung cancer data (true counts, normalized once), k = {k} neighbours")
    plt.grid(alpha=0.3)
    plt.savefig(os.path.join(out_dir, f"annotation_entropy_ecdf_{tag}_k{k}.png"),
                bbox_inches="tight", dpi=150)
    plt.close()

print("\nSaved violin + ECDF plots for k =", k_values, "in", out_dir)


# --------------------------------------------------
# Step 8. Summary across k
# --------------------------------------------------

# Line = median entropy, shaded band = 25%-75% of cells. If SCLC-A stays above
# T cells at every k, the result doesn't depend on the choice of k.
plt.figure(figsize=(8, 6))
for ct, color in zip(cell_types, sns.color_palette()):
    s = summary[summary["cell_type"] == ct]
    plt.plot(s["k"], s["median"], marker="o", linewidth=2, color=color, label=ct)
    plt.fill_between(s["k"], s["q25"], s["q75"], color=color, alpha=0.2)
plt.xticks(k_values)
plt.xlabel("Number of nearest neighbours (k)")
plt.ylabel("Annotation entropy (median, 25%-75% shaded)")
plt.title("MSK Lung cancer data (true counts, normalized once)")
plt.legend()
plt.grid(alpha=0.3)
fig_path = os.path.join(out_dir, f"annotation_entropy_vs_k_{tag}.png")
plt.savefig(fig_path, bbox_inches="tight", dpi=150)
plt.close()
print("Saved figure:", fig_path)

print("DONE")
