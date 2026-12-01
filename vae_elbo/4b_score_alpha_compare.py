# VAE step 4b: does the choice of alpha change the query cell's results? (sensitivity check)
#
# Step 3c chose between alphas using VALIDATION cells only. This script is a CHECK, not a way
# to choose: it redoes step 4 (score the query cell and the test cells) with the VAEs trained
# in step 3c, for each alpha in compare_alphas and each seed, and compares the results.
#
# If the conclusions are the same for every alpha (same rank order of types, query cell still
# far below typical real cells), the findings do not depend on alpha.
#
# Same as step 4:
#   score     = ELBO = -(reconstruction + 1 * KL), with h = mu (higher = fits the type better)
#   test cells = the 20% held-out cells from step 3 (step 3c used the same split)
#   fit percentile = % of test cells the query cell scores higher than
#
# WORKFLOW
#   Step 1. Load the query cell, its neighbour %, and each type's test cells.
#   Step 2. For each alpha x seed x type: load the VAE from step 3c, score test cells + query.
#   Step 3. Tables: every run; then per type, side by side for each alpha (mean of seeds).
#           Checks: is the rank order of types the same? does the query beat < 1% of real
#           cells everywhere? how much does the gap (typical real cell - query) change?
#   Step 4. Figure: one panel per type, test-cell histograms for each alpha (seed 0) and the
#           query cell's score for each alpha and seed.
#
# Output (results/vae_elbo/<tuning_folder>/rescore/):
#   4b_runs.csv          one row per alpha x seed x type
#   4b_compare.csv       per type: each alpha side by side (mean of seeds)
#   4b_histograms.png
#
# Run (in the scimilarity conda env, after 3c_tune_alpha.py): python 4b_score_alpha_compare.py
#   (about a minute)

import os

import numpy as np
import pandas as pd
import torch
from matplotlib import pyplot as plt

from vae_model import VAE

pd.set_option("display.width", 220)


# --------------------------------------------------
# Settings
# --------------------------------------------------

compare_alphas = [0.3, 1]  # alpha 1 = current model; 0.3 = lowest validation loss in step 3c
seeds = [0, 1]
min_neighbours = 2         # same as step 3

root = "/Users/shivanim/Documents/peer_lab/scimilarity_test"
nn_dir = os.path.join(root, "results/annotation_entropy_vary_k")  # query embeddings
steps_dir = os.path.join(root, "results/vae_elbo")
test_dir = os.path.join(steps_dir, "vaes")                       # <type>_heldout.npy = test cells
tuning_folder = "alpha_tuning_v2"  # step 3c's output folder
tune_dir = os.path.join(steps_dir, tuning_folder, "vaes")         # VAEs from step 3c
out_dir = os.path.join(steps_dir, tuning_folder, "rescore")
os.makedirs(out_dir, exist_ok=True)


def file_name(t):
    return t.replace(" ", "_").replace(",", "")


def pct_text(p):
    return "<0.1%" if p < 0.1 else f"{p:.1f}%"


# --------------------------------------------------
# Step 1. Query cell, neighbour %, test cells
# --------------------------------------------------

with open(os.path.join(steps_dir, "current_query_cell.txt")) as f:
    query_cell = f.read().strip()
cells = pd.read_csv(os.path.join(nn_dir, "cells_all_true_counts.csv"), index_col=0)
z_query = np.load(os.path.join(nn_dir, "embeddings_all_true_counts.npy"))[[cells.index.get_loc(query_cell)]]

pct = pd.read_csv(os.path.join(steps_dir, query_cell, "2_neighbour_percent.csv"))
pct = pct[pct["n_neighbours"] >= min_neighbours].set_index("cell_type")
types = list(pct.index)
x_test = {t: np.load(os.path.join(test_dir, file_name(t) + "_heldout.npy")) for t in types}
print(f"Query cell: {query_cell}")
print(f"Comparing alpha {compare_alphas}, seeds {seeds}, on {len(types)} types")


# --------------------------------------------------
# Step 2. Score test cells and the query cell
# --------------------------------------------------

rows, test_scores = [], {}
for a in compare_alphas:
    for s in seeds:
        for t in types:
            path = os.path.join(tune_dir, f"alpha{a}_seed{s}", file_name(t) + ".pt")
            if not os.path.exists(path):
                raise FileNotFoundError(f"{path} missing: run 3c_tune_alpha.py with alpha {a}, seed {s}")
            vae = VAE()
            vae.load_state_dict(torch.load(path))
            vae.eval()
            held = vae.score(x_test[t])
            q = float(vae.score(z_query)[0])
            test_scores[(a, s, t)] = held
            rows.append({"alpha": a, "seed": s, "type": t,
                         "pct_of_neighbours": pct.loc[t, "pct_of_neighbours"],
                         "query_score": q,
                         "typical_real_cell_score": float(np.median(held)),
                         "gap": float(np.median(held)) - q,  # how far below a typical cell
                         "fit_percentile": 100 * (held < q).mean()})
runs = pd.DataFrame(rows)
runs["rank_by_vae"] = (runs.groupby(["alpha", "seed"])["query_score"]
                           .rank(ascending=False, method="min").astype(int))
runs["rank_by_neighbours"] = runs["pct_of_neighbours"].map(
    pct["pct_of_neighbours"].rank(ascending=False, method="min").astype(int))
runs.round(4).to_csv(os.path.join(out_dir, "4b_runs.csv"), index=False)


# --------------------------------------------------
# Step 3. Tables and checks
# --------------------------------------------------

print("\nEvery run (score = ELBO, higher = fits better; gap = typical real cell - query):")
show = runs.copy()
show["query beats"] = [pct_text(p) for p in show["fit_percentile"]]
print(show[["alpha", "seed", "type", "pct_of_neighbours", "query_score", "typical_real_cell_score",
            "gap", "query beats", "rank_by_neighbours", "rank_by_vae"]].round(1).to_string(index=False))

# per type, each alpha side by side (mean of seeds)
mean = runs.groupby(["type", "alpha"])[["query_score", "typical_real_cell_score", "gap",
                                        "fit_percentile"]].mean()
compare = mean.unstack("alpha")
compare.columns = [f"{c}_alpha{a:g}" for c, a in compare.columns]
compare.insert(0, "pct_of_neighbours", pct["pct_of_neighbours"])
compare = compare.loc[types].reset_index()
a_lo, a_hi = min(compare_alphas), max(compare_alphas)
compare["gap_change"] = compare[f"gap_alpha{a_lo:g}"] - compare[f"gap_alpha{a_hi:g}"]
compare["gap_change_pct"] = 100 * compare["gap_change"] / compare[f"gap_alpha{a_hi:g}"]
compare.round(4).to_csv(os.path.join(out_dir, "4b_compare.csv"), index=False)

print(f"\nPer type, mean of seeds (gap change = gap at alpha {a_lo:g} - gap at alpha {a_hi:g}):")
print(compare.round(1).to_string(index=False))

print("\nChecks:")
orders = {(a, s): " > ".join(g.sort_values("query_score", ascending=False)["type"])
          for (a, s), g in runs.groupby(["alpha", "seed"])}
for (a, s), o in orders.items():
    print(f"  alpha {a:g}, seed {s}: VAE order  {o}")
print(f"  neighbour order:          {' > '.join(types)}")
print(f"  same VAE order in every run: {'yes' if len(set(orders.values())) == 1 else 'NO'}")
worst = runs["fit_percentile"].max()
print(f"  query beats at most {pct_text(worst)} of real test cells in any run "
      f"({'still < 1% everywhere' if worst < 1 else 'NOT < 1% everywhere'})")
print(f"  gap changes by {compare['gap_change_pct'].abs().min():.1f}% to "
      f"{compare['gap_change_pct'].abs().max():.1f}% between alpha {a_lo:g} and {a_hi:g}")


# --------------------------------------------------
# Step 4. Figure
# --------------------------------------------------
# One panel per type, all panels share the same x-axis. Filled histograms = test-cell scores
# for each alpha (seed 0). Solid vertical line = query cell, seed 0; dotted = seed 1.
# Same color = same alpha.

colors = {a: c for a, c in zip(sorted(compare_alphas), ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"])}
all_vals = np.concatenate(list(test_scores.values()) + [runs["query_score"].values])
bins = np.linspace(all_vals.min(), all_vals.max(), 300)  # same bins for every panel
fig, axes = plt.subplots(len(types), 1, figsize=(12, 2.6 * len(types)), sharex=True)
for ax, t in zip(np.atleast_1d(axes), types):
    r = runs[runs.type == t]
    for a in compare_alphas:
        ax.hist(test_scores[(a, seeds[0], t)], bins=bins, color=colors[a], alpha=0.45,
                label=f"test cells, alpha {a:g} (seed {seeds[0]})")
        for s, ls in zip(seeds, ["-", ":"]):
            q = r[(r.alpha == a) & (r.seed == s)]["query_score"].iloc[0]
            ax.axvline(q, color=colors[a], lw=2.5, ls=ls,
                       label=f"query, alpha {a:g}, seed {s}")
    lines = [f"alpha {a:g}: query {r[r.alpha == a].query_score.mean():.0f}, "
             f"typical {r[r.alpha == a].typical_real_cell_score.mean():.0f}, "
             f"beats {pct_text(r[r.alpha == a].fit_percentile.mean())}" for a in compare_alphas]
    ax.text(0.01, 0.92, "\n".join(lines), transform=ax.transAxes, va="top", fontsize=9,
            bbox=dict(facecolor="white", edgecolor="lightgrey"))
    ax.set_title(f"{t}  ({pct.loc[t, 'pct_of_neighbours']:.0f}% of neighbours)", loc="left", fontsize=11)
    ax.set_ylabel("cells")
    ax.grid(axis="x", alpha=0.3)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
np.atleast_1d(axes)[0].legend(loc="upper center", fontsize=8, ncol=2, frameon=False)
np.atleast_1d(axes)[-1].set_xlabel("ELBO score under that type's VAE (higher = fits the type better)")
fig.suptitle(f"Does alpha change the result? Query cell {query_cell}\n"
             f"(all panels share the same x-axis; values in the box are means of seeds)", fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(out_dir, "4b_histograms.png"), bbox_inches="tight", dpi=150)
plt.close(fig)
print("\nSaved in", out_dir)
