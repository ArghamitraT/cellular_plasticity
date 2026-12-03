# VAE step 4f: same figure as step 4e, but the VAE gap is expressed in STANDARD DEVIATIONS.
#
#   Top:    SCimilarity  - % of the cell's 50 neighbours that are each of the 5 types
#   Bottom: VAE          - gap in standard deviations (SD) of that type's real test cells:
#
#               gap (SD) = (mean ELBO of real test cells - query ELBO) / SD of real test cells' ELBO
#
#           = the 4e gap divided by how spread out that type's real cells are.
#           0 = fits like a typical real cell; 5 = the query is 5 SDs below a typical real cell.
#           (Same as a z-score with the sign flipped, so bigger bar = fits that type worse.)
#
# Why: each VAE has its own spread of real-cell scores, so a raw gap of 1,000 can be small for one
# type and huge for another. Dividing by each type's SD puts every type on the same yardstick.
#
# Everything else is the same as 4e (cells, order, colors, layout). 4e is not changed.
#
# Output (results/vae_elbo/more_query_cells/4e_<VAE folder>/):
#   4f_neighbours_and_vae_gap_std_<n>cells.png
#   4f_neighbours_and_vae_gap_std_<n>cells.csv
#
# Run (in the scimilarity conda env, after 1b_pick_more_query_cells.py):
#   python 4f_plot_neighbours_and_vae_gap_std.py   (a few seconds)

import os

import numpy as np
import pandas as pd
import torch
from matplotlib import pyplot as plt

from vae_model import VAE, vae_folder


# --------------------------------------------------
# Settings
# --------------------------------------------------

query_cells = [  # numbers = cell number in 1b_query_cells.csv / the 4c key
    "RU1108a_RPMI_134530788088565",               # 1: 82% ionocyte
    "RU1108a_Bambanker_166400411777884",          # 8: current query cell, 54% ionocyte
    "RU1108a_Bambanker_Frozen_164761076919219",   # 13: 50% enteroendocrine
    "RU1108a_Bambanker_Frozen_204954185911141",   # 15: 78% enteroendocrine
]
n_grid_cols = 2  # cells per row of the grid (4 cells -> 2 x 2)

root = "/Users/shivanim/Documents/peer_lab/scimilarity_test"
nn_dir = os.path.join(root, "results/annotation_entropy_vary_k")
steps_dir = os.path.join(root, "results/vae_elbo")
more_dir = os.path.join(steps_dir, "more_query_cells")
vae_dir = os.path.join(steps_dir, vae_folder)
out_dir = os.path.join(more_dir, f"4e_{vae_folder}")  # same folder as 4e
os.makedirs(out_dir, exist_ok=True)

type_colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]  # same as 4c / 4d / 4e


def file_name(t):
    return t.replace(" ", "_").replace(",", "")


# --------------------------------------------------
# Step 1. Neighbour %, embeddings, VAEs, test cells
# --------------------------------------------------

matching = pd.read_csv(os.path.join(more_dir, "1b_all_matching_cells.csv"), index_col=0)
types = [c.replace("pct_", "") for c in matching.columns if c.startswith("pct_")]
color_of = dict(zip(types, type_colors))
missing = [c for c in query_cells if c not in matching.index]
if missing:
    raise ValueError(f"not among the cells with the same 5 neighbour types: {missing}")

cells = pd.read_csv(os.path.join(nn_dir, "cells_all_true_counts.csv"), index_col=0)
emb = np.load(os.path.join(nn_dir, "embeddings_all_true_counts.npy"))
z = emb[[cells.index.get_loc(c) for c in query_cells]]

vaes, mean_real, sd_real = {}, {}, {}
for t in types:
    vae = VAE()
    vae.load_state_dict(torch.load(os.path.join(vae_dir, file_name(t) + ".pt")))
    vae.eval()
    vaes[t] = vae
    held = vae.score(np.load(os.path.join(vae_dir, file_name(t) + "_heldout.npy")))
    mean_real[t] = float(np.mean(held))
    sd_real[t] = float(np.std(held))


# --------------------------------------------------
# Step 2. Score the query cells, compute the gap in SDs
# --------------------------------------------------

rows = []
for t in types:
    q = vaes[t].score(z)
    for c, s in zip(query_cells, q):
        gap = mean_real[t] - float(s)
        rows.append({"cell": c, "type": t, "pct_of_neighbours": matching.loc[c, f"pct_{t}"],
                     "query_score": float(s), "mean_real_cell_score": mean_real[t],
                     "sd_real_cell_score": sd_real[t], "gap": gap, "gap_in_sd": gap / sd_real[t]})
res = pd.DataFrame(rows)
n = len(query_cells)
res.round(3).to_csv(os.path.join(out_dir, f"4f_neighbours_and_vae_gap_std_{n}cells.csv"), index=False)
print(f"VAEs in {vae_folder}/  (gap_in_sd = (mean real test cell score - query score) / SD of real scores)")
print(res.round(1).to_string(index=False))


# --------------------------------------------------
# Step 3. Figure (same as 4e, bottom row in SDs)
# --------------------------------------------------

x = np.arange(len(types))
gap_max = res["gap_in_sd"].max()

gc = min(n_grid_cols, n)                 # grid columns
gr = int(np.ceil(n / gc))                # grid rows; each grid row = a top + a bottom chart
fig, axes = plt.subplots(2 * gr, gc, figsize=(7 * gc, 5.5 * gr), squeeze=False)
for j, c in enumerate(query_cells):
    # this cell's own order: highest neighbour % first (ties keep the usual type order);
    # the same order is used for this cell's bottom chart
    r = res[res.cell == c].set_index("type")
    r = r.sort_values("pct_of_neighbours", ascending=False, kind="stable")
    order = list(r.index)
    cols = [color_of[t] for t in order]
    top, bot = axes[2 * (j // gc), j % gc], axes[2 * (j // gc) + 1, j % gc]

    top.bar(x, r["pct_of_neighbours"], color=cols, width=0.7)
    for xi, v in zip(x, r["pct_of_neighbours"]):
        top.text(xi, v + 1.5, f"{v:.0f}%", ha="center", fontsize=9)
    top.set_ylim(0, 100)
    top.set_title(c, fontsize=10, fontweight="bold")
    top.set_ylabel("% of 50 neighbours\n(SCimilarity)")
    bot.set_ylabel("query score below\nreal-cell mean (SDs, VAE)")

    bot.bar(x, r["gap_in_sd"], color=cols, width=0.7)
    for xi, v in zip(x, r["gap_in_sd"]):
        bot.text(xi, v + gap_max * 0.015, f"{v:.1f}", ha="center", fontsize=9)
    bot.set_ylim(0, gap_max * 1.1)

    for ax in (top, bot):
        ax.set_xticks(x)
        ax.set_xticklabels([t.replace(" cell", "").replace("pulmonary ", "") for t in order], fontsize=9)
        for side in ["top", "right"]:
            ax.spines[side].set_visible(False)
        ax.grid(axis="y", alpha=0.3)
        ax.set_axisbelow(True)

for ax in axes.flat[n * 2:]:  # unused slots if the grid is not full
    ax.set_visible(False)
fig.suptitle("Neighbour % (SCimilarity, top of each pair) vs how far the query cell falls below real "
             "cells (VAE, bottom of each pair)\nVAE gap in standard deviations = (mean ELBO of that type's "
             "real test cells - query ELBO) / SD of real test cells; smaller = fits the type better.",
             fontsize=11)
fig.tight_layout(h_pad=1.5, w_pad=3)
path = os.path.join(out_dir, f"4f_neighbours_and_vae_gap_std_{n}cells.png")
fig.savefig(path, bbox_inches="tight", dpi=150)
plt.close(fig)
print("\nSaved", path)
