# VAE step 4d: histogram figure for ONE of the 15 query cells from step 1b, with exact numbers.
#
# Same layout as 4c_histograms.png, but one query cell, so each panel shows its exact
# neighbour %, exact score, and exactly how many real test cells it beats.
#
# Choose the cell with cell_number = its number in 1b_query_cells.csv / the 4c key
# (1 = most ionocyte-like ... 15 = most enteroendocrine-like; 8 = RU1108a_Bambanker_166400411777884).
#
# Score = ELBO with h = mu (higher = fits that type better), VAEs from the folder set by run_label
# in vae_model.py, exactly as in step 4c.
#
# Output (results/vae_elbo/more_query_cells/4c_<VAE folder>/one_cell/):
#   4d_cell<number>_<cell>.png
#
# Run (in the scimilarity conda env, after 1b_pick_more_query_cells.py):
#   python 4d_plot_one_query_cell.py   (a few seconds)

import os

import numpy as np
import pandas as pd
import torch
from matplotlib import pyplot as plt

from vae_model import VAE, vae_folder


# --------------------------------------------------
# Settings
# --------------------------------------------------

cell_number = 15  # which of the 15 query cells (number from the 4c key)

root = "/Users/shivanim/Documents/peer_lab/scimilarity_test"
nn_dir = os.path.join(root, "results/annotation_entropy_vary_k")
steps_dir = os.path.join(root, "results/vae_elbo")
more_dir = os.path.join(steps_dir, "more_query_cells")
vae_dir = os.path.join(steps_dir, vae_folder)
out_dir = os.path.join(more_dir, f"4c_{vae_folder}", "one_cell")
os.makedirs(out_dir, exist_ok=True)

type_colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]  # same as 4c


def file_name(t):
    return t.replace(" ", "_").replace(",", "")


# --------------------------------------------------
# Step 1. The cell, its embedding, the VAEs, the test cells
# --------------------------------------------------

picked = pd.read_csv(os.path.join(more_dir, "1b_query_cells.csv"), index_col=0)
types = [c.replace("pct_", "") for c in picked.columns if c.startswith("pct_")]
cell = picked.index[cell_number - 1]

cells = pd.read_csv(os.path.join(nn_dir, "cells_all_true_counts.csv"), index_col=0)
z = np.load(os.path.join(nn_dir, "embeddings_all_true_counts.npy"))[[cells.index.get_loc(cell)]]


# --------------------------------------------------
# Step 2. Score
# --------------------------------------------------

rows, test_scores = [], {}
for t in types:
    vae = VAE()
    vae.load_state_dict(torch.load(os.path.join(vae_dir, file_name(t) + ".pt")))
    vae.eval()
    held = vae.score(np.load(os.path.join(vae_dir, file_name(t) + "_heldout.npy")))
    q = float(vae.score(z)[0])
    test_scores[t] = held
    rows.append({"type": t, "pct_of_neighbours": picked.loc[cell, f"pct_{t}"], "query_score": q,
                 "typical_real_cell_score": float(np.median(held)),
                 "n_beaten": int((held < q).sum()), "n_test": len(held)})
res = pd.DataFrame(rows)
res["fit_percentile"] = 100 * res.n_beaten / res.n_test
res["rank_by_vae"] = res.query_score.rank(ascending=False, method="min").astype(int)
print(f"Cell {cell_number}: {cell}  (VAEs in {vae_folder}/)")
print(res.round(2).to_string(index=False))


# --------------------------------------------------
# Step 3. Figure
# --------------------------------------------------

# panels ordered by this cell's neighbour % (highest first); each type keeps its own color
color_of = dict(zip(types, type_colors))
res = res.sort_values("pct_of_neighbours", ascending=False, kind="stable")
all_vals = np.concatenate(list(test_scores.values()) + [res.query_score.values])
bins = np.linspace(all_vals.min(), all_vals.max(), 300)
fig, axes = plt.subplots(len(types), 1, figsize=(12, 2.3 * len(types)), sharex=True)
for ax, (_, r) in zip(axes, res.iterrows()):
    col = color_of[r.type]
    ax.hist(test_scores[r.type], bins=bins, color="#8a8a8a", label="real test cells of this type")
    ax.axvline(r.typical_real_cell_score, color="black", ls="--", lw=1, label="typical real cell (median)")
    ax.axvline(r.query_score, color=col, lw=2.5, label="this query cell")
    ax.text(0.01, 0.9, f"query cell: {r.query_score:.1f}   (rank {r.rank_by_vae} of {len(types)} VAEs)\n"
                       f"typical real cell: {r.typical_real_cell_score:.1f}\n"
                       f"query beats {r.n_beaten} of {r.n_test} real cells ({r.fit_percentile:.2f}%)",
            transform=ax.transAxes, va="top", fontsize=9, bbox=dict(facecolor="white", edgecolor="lightgrey"))
    ax.set_title(f"{r.type}  ({r.pct_of_neighbours:.0f}% of neighbours = "
                 f"{r.pct_of_neighbours * 50 / 100:.0f} of 50)", loc="left", fontsize=11)
    ax.set_ylabel("cells")
    ax.grid(axis="x", alpha=0.3)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
handles, labels = axes[0].get_legend_handles_labels()
handles[2] = plt.Line2D([], [], color="#555555", lw=2.5)  # query line is colored by type in each panel
fig.legend(handles, ["real test cells of this type", "typical real cell (median)",
                     "this query cell (colored by type)"],
           loc="upper center", bbox_to_anchor=(0.5, 0.955), fontsize=9, frameon=False, ncol=3)
axes[-1].set_xlabel("ELBO score under that type's VAE (higher = fits the type better)")
fig.suptitle(f"Query cell {cell_number} of 15: {cell}\n"
             f"(panels ordered by % of neighbours, highest first; all panels share the same x-axis; "
             f"VAEs: {vae_folder})", fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.95))
path = os.path.join(out_dir, f"4d_cell{cell_number}_{cell}.png")
fig.savefig(path, bbox_inches="tight", dpi=150)
plt.close(fig)
print("\nSaved", path)
