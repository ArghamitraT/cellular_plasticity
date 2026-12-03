# Prostate cancer cells (authors' tumour labels: Adeno and NEPC) placed on a UMAP of the
# SCimilarity REFERENCE (its embedding space). Adeno and NEPC in separate panels.
#
#   grey   = random sample of the whole SCimilarity reference
#   colour = reference cells with prostate / neuroendocrine labels, chosen by the label
#            NAME only (not by where our cells land), so this isn't SCimilarity annotation
#   black  = our tumour cells
#
# Uses the embeddings saved by prostate_cancer_vs_healthy_entropy.py (run that first).
#
# WHERE THE REFERENCE COMES FROM (see scimilarity_reference_umap/0_probe_reference.py)
#   models/model_v1.1/annotation/labelled_kNN.bin      128-number embedding of each of
#                                                      ~7.9M reference cells (hnswlib index)
#   models/model_v1.1/annotation/reference_labels.tsv  their labels, line i = cell i
#
# WORKFLOW
#   Step 1. Read the reference labels; choose cell IDs: up to n_ref_per_group cells for each
#           colour group, plus n_background random cells from every other label (grey).
#   Step 2. Pull those cells' stored embeddings out of the index: ca.knn.get_items(ids).
#   Step 3. UMAP fit on the reference cells only (cosine distance, like SCimilarity).
#           The map is saved, so later runs skip Steps 1-3.
#   Step 4. Load our tumour cells' embeddings and place them on the map
#           (reducer.transform: each cell lands near the reference cells it resembles).
#   Step 5. Plots: reference only; then Adeno and NEPC side by side, our cells in black.
#
# Run: python prostate_cancer_on_reference_umap.py   (first run ~10-15 min, later ~5 min)

import os

# Numba's default OpenMP threading layer segfaults in this env (pip numba vs
# conda llvm-openmp). UMAP uses numba, so this must be set before importing umap.
os.environ["NUMBA_THREADING_LAYER"] = "workqueue"

import pickle

import numpy as np
import pandas as pd
import seaborn as sns
import umap
from matplotlib import pyplot as plt

pd.set_option("display.width", 200)


# --------------------------------------------------
# Settings
# --------------------------------------------------

root = "/Users/shivanim/Documents/peer_lab/scimilarity_test"
model_path = os.path.join(root, "models/model_v1.1")
embeddings_dir = os.path.join(root, "results/prostate_cancer_vs_healthy_entropy")
out_dir = os.path.join(root, "results/prostate_cancer_on_reference_umap")

tumour_types = ["Adeno", "NEPC"]  # authors' tumour labels (ct_general)
n_ref_per_group = 5000  # reference cells per colour group (random sample)
n_background = 50000    # grey: random reference cells from all other labels

# Colour groups of reference cells: a label goes in a group if it contains the text.
# The labels each rule catches are printed when the script runs.
ref_label_rules = {
    "prostate basal": ["basal cell of prostate epithelium"],
    "prostate luminal": ["luminal cell of prostate epithelium"],
    "prostate smooth muscle": ["smooth muscle cell of prostate"],
    "neuroendocrine": ["neuroendocrine cell"],
}

os.makedirs(out_dir, exist_ok=True)
rng = np.random.default_rng(0)
colors = dict(zip(ref_label_rules, sns.color_palette()))
map_file = os.path.join(out_dir, "reference_umap_model.pkl")
coords_file = os.path.join(out_dir, "reference_umap_coords.csv")


if os.path.exists(map_file):
    print("Found saved reference map, skipping Steps 1-3:", map_file)
    ref = pd.read_csv(coords_file, index_col=0)
    with open(map_file, "rb") as f:
        reducer = pickle.load(f)

else:
    # --------------------------------------------------
    # Step 1. Choose reference cell IDs
    # --------------------------------------------------

    ref_labels = pd.read_csv(os.path.join(model_path, "annotation/reference_labels.tsv"),
                             sep="\t", header=None, usecols=[0])[0]
    print(f"SCimilarity reference: {len(ref_labels)} labelled cells, {ref_labels.nunique()} labels")

    ref_ids, ref_group = [], []
    in_a_group = np.zeros(len(ref_labels), dtype=bool)
    for group, words in ref_label_rules.items():
        match = ref_labels.str.contains("|".join(words), regex=True).values
        in_a_group |= match
        ids = np.where(match)[0]
        print(f"\n{group}: {len(ids)} reference cells with these labels:")
        print(ref_labels[ids].value_counts().to_string())
        if len(ids) > n_ref_per_group:
            ids = rng.choice(ids, n_ref_per_group, replace=False)
        ref_ids.append(ids)
        ref_group += [group] * len(ids)

    # Grey background: random cells from every label NOT in a colour group
    other = np.where(~in_a_group)[0]
    background = rng.choice(other, min(n_background, len(other)), replace=False)
    print(f"\nBackground (grey): {len(background)} random cells out of {len(other)}. Most common:")
    print(ref_labels[background].value_counts().head(10).to_string())
    ref_ids = np.concatenate(ref_ids + [background])
    ref_group += ["other"] * len(background)


    # --------------------------------------------------
    # Step 2. Pull their embeddings out of the reference index
    # --------------------------------------------------

    from scimilarity import CellAnnotation

    print("\nLoading SCimilarity reference index (labelled_kNN.bin, 9.3 GB, takes a minute)...")
    ca = CellAnnotation(model_path)
    ref_emb = np.array(ca.knn.get_items(ref_ids))  # row i = 128 numbers of reference cell ref_ids[i]
    del ca  # free the memory
    print("Reference embeddings:", ref_emb.shape)

    ref = pd.DataFrame({"group": ref_group, "ref_label": ref_labels[ref_ids].values}, index=ref_ids)
    ref.index.name = "reference_cell_id"


    # --------------------------------------------------
    # Step 3. UMAP of the reference (saved)
    # --------------------------------------------------

    print(f"\nFitting UMAP on {len(ref)} reference cells (a few minutes)...")
    reducer = umap.UMAP(metric="cosine", random_state=0)
    ref[["UMAP1", "UMAP2"]] = reducer.fit_transform(ref_emb)
    ref.to_csv(coords_file)
    with open(map_file, "wb") as f:
        pickle.dump(reducer, f)
    print("Saved the map and coordinates in", out_dir)


# --------------------------------------------------
# Step 4. Our tumour cells, placed on the map
# --------------------------------------------------

emb = np.load(os.path.join(embeddings_dir, "embeddings_cancer_and_healthy.npy"))
cells = pd.read_csv(os.path.join(embeddings_dir, "cells_cancer_and_healthy.csv"), index_col=0,
                    low_memory=False)  # row i = emb row i

rows = np.where(cells["author_label"].isin(tumour_types))[0]
query = cells.iloc[rows].copy()
print("\nTumour cells (authors' labels):")
print(query["author_label"].value_counts().to_string())

print("Placing them on the reference map...")
query[["UMAP1", "UMAP2"]] = reducer.transform(emb[rows])
query.to_csv(os.path.join(out_dir, "tumour_cells_on_reference_coords.csv"))


# --------------------------------------------------
# Step 5. Plots
# --------------------------------------------------

def draw_reference(ax, alpha):
    # grey background first, then the colour groups on top
    r = ref[ref["group"] == "other"]
    ax.scatter(r["UMAP1"], r["UMAP2"], s=1, color="lightgrey", label=f"reference, other types (n={len(r)})",
               rasterized=True)
    for group in ref_label_rules:
        r = ref[ref["group"] == group]
        ax.scatter(r["UMAP1"], r["UMAP2"], s=2, color=colors[group], alpha=alpha,
                   label=f"reference {group} (n={len(r)})", rasterized=True)


# a) Reference only
fig, ax = plt.subplots(figsize=(9, 8))
draw_reference(ax, alpha=1)
ax.legend(markerscale=8, loc="center left", bbox_to_anchor=(1, 0.5))
ax.set_xlabel("UMAP1")
ax.set_ylabel("UMAP2")
ax.set_title("SCimilarity reference embedding space\n(prostate and neuroendocrine labels in colour)")
fig_path = os.path.join(out_dir, "reference_umap_prostate_labels.png")
plt.savefig(fig_path, bbox_inches="tight", dpi=150)
plt.close()
print("\nSaved figure:", fig_path)

# b) Adeno and NEPC side by side
fig, axes = plt.subplots(1, len(tumour_types), figsize=(8 * len(tumour_types), 7), sharex=True, sharey=True)
for ax, t in zip(axes, tumour_types):
    draw_reference(ax, alpha=0.5)
    q = query[query["author_label"] == t]
    ax.scatter(q["UMAP1"], q["UMAP2"], s=1, color="black", label=f"our {t} cells", rasterized=True)
    ax.set_title(f"Prostate {t} tumour cells (n={len(q)}, {q['sample'].nunique()} samples)")
    ax.set_xlabel("UMAP1")
axes[0].set_ylabel("UMAP2")
axes[-1].legend(markerscale=8, loc="center left", bbox_to_anchor=(1, 0.5))
fig.suptitle("Prostate cancer cells (black, authors' tumour labels) on the SCimilarity reference UMAP")
fig_path = os.path.join(out_dir, "tumour_cells_on_reference_adeno_vs_nepc.png")
plt.savefig(fig_path, bbox_inches="tight", dpi=150)
print("Saved figure:", fig_path)
plt.show()

print("DONE")
