# VAE step 4c: score the 15 query cells from step 1b on the same 5 VAEs, in two summary figures.
#
# All 15 cells have the same 5 neighbour types (step 1b), so the same 5 VAEs (one per type,
# from step 3) score all of them; no new VAEs are trained. The neighbour % differs per cell.
#
# Score = ELBO with h = mu, exactly as step 4 (higher = fits that type better).
# VAEs: the folder set by run_label in vae_model.py ("" = vaes/, "retrain_1" = vaes_retrain_1/).
#
# Questions:
#   Figure 1 (4c_histograms.png): are the query cells outside every type?
#     One panel per type, shared x-axis. Grey = real test cells of that type; one vertical line per
#     query cell (black = the current query cell from steps 1-4).
#   Figure 2 (4c_score_vs_neighbours.png): does the fit follow the neighbour %?
#     Panel A: every cell x type (75 dots), x = % of neighbours of that type, y = score.
#     Panels B-F: one type each (own y-axis), so the trend inside one type is visible.
#     rho = Spearman rank correlation (+1 = more neighbours of a type always means a better score).
#
# Note: "query beats X% of real cells" is about 0% for nearly every query cell, so it cannot
# tell query cells apart; the figures use the score itself.
#
# WORKFLOW
#   Step 1. Load the 15 query cells (step 1b), their embeddings, the 5 VAEs and their test cells.
#   Step 2. Score every query cell on every VAE.
#   Step 3. Tables + checks (per cell: does the VAE order match the neighbour order?).
#   Step 4. Figure 1 (histograms).
#   Step 5. Figure 2 (score vs neighbour %).
#
# Output (results/vae_elbo/more_query_cells/4c_<VAE folder>/):
#   4c_scores.csv            one row per query cell x type
#   4c_per_cell.csv          one row per query cell: VAE order, neighbour order, rank agreement
#   4c_histograms.png
#   4c_score_vs_neighbours.png
#
# Run (in the scimilarity conda env, after 1b_pick_more_query_cells.py):
#   python 4c_score_more_query_cells.py   (a few seconds)

import os

import numpy as np
import pandas as pd
import torch
from matplotlib import pyplot as plt
from scipy.stats import spearmanr

from vae_model import VAE, run_name, vae_folder

pd.set_option("display.width", 220)


# --------------------------------------------------
# Settings
# --------------------------------------------------

root = "/Users/shivanim/Documents/peer_lab/scimilarity_test"
nn_dir = os.path.join(root, "results/annotation_entropy_vary_k")  # query embeddings
steps_dir = os.path.join(root, "results/vae_elbo")
more_dir = os.path.join(steps_dir, "more_query_cells")            # from step 1b
vae_dir = os.path.join(steps_dir, vae_folder)
out_dir = os.path.join(more_dir, f"4c_{vae_folder}")
os.makedirs(out_dir, exist_ok=True)

# one fixed color per type (categorical slots 1-5, same as the other figures)
type_colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]


def file_name(t):
    return t.replace(" ", "_").replace(",", "")


def pct_text(p):
    return "<0.1%" if p < 0.1 else f"{p:.1f}%"


def short(cell):
    return cell.replace("RU1108a_", "").replace("Bambanker_Frozen", "BF").replace("Bambanker", "B")


# --------------------------------------------------
# Step 1. Query cells, embeddings, VAEs, test cells
# --------------------------------------------------

picked = pd.read_csv(os.path.join(more_dir, "1b_query_cells.csv"), index_col=0)
types = [c.replace("pct_", "") for c in picked.columns if c.startswith("pct_")]
query_cells = list(picked.index)
current = picked.index[picked["is_current_query_cell"]][0]

cells = pd.read_csv(os.path.join(nn_dir, "cells_all_true_counts.csv"), index_col=0)
emb = np.load(os.path.join(nn_dir, "embeddings_all_true_counts.npy"))
z = emb[[cells.index.get_loc(c) for c in query_cells]]

vaes, x_test = {}, {}
for t in types:
    vaes[t] = VAE()
    vaes[t].load_state_dict(torch.load(os.path.join(vae_dir, file_name(t) + ".pt")))
    vaes[t].eval()
    x_test[t] = np.load(os.path.join(vae_dir, file_name(t) + "_heldout.npy"))
print(f"{len(query_cells)} query cells x {len(types)} types; VAE version {run_name}, VAEs in {vae_folder}/")


# --------------------------------------------------
# Step 2. Score
# --------------------------------------------------

test_scores = {t: vaes[t].score(x_test[t]) for t in types}
rows = []
for t in types:
    q = vaes[t].score(z)
    typical = float(np.median(test_scores[t]))
    for c, s in zip(query_cells, q):
        rows.append({"cell": c, "is_current_query_cell": c == current, "type": t,
                     "pct_of_neighbours": picked.loc[c, f"pct_{t}"],
                     "query_score": float(s), "typical_real_cell_score": typical,
                     "gap": typical - float(s),
                     "fit_percentile": 100 * (test_scores[t] < s).mean()})
scores = pd.DataFrame(rows)
scores["rank_by_vae"] = scores.groupby("cell")["query_score"].rank(ascending=False, method="min").astype(int)
scores["rank_by_neighbours"] = (scores.groupby("cell")["pct_of_neighbours"]
                                .rank(ascending=False, method="min").astype(int))
scores.round(4).to_csv(os.path.join(out_dir, "4c_scores.csv"), index=False)


# --------------------------------------------------
# Step 3. Tables and checks
# --------------------------------------------------

per_cell = []
for c in query_cells:
    g = scores[scores.cell == c]
    rho = spearmanr(g["pct_of_neighbours"], g["query_score"]).statistic
    per_cell.append({"cell": c, "is_current_query_cell": c == current,
                     "top_by_neighbours": g.loc[g.pct_of_neighbours.idxmax(), "type"],
                     "top_by_vae": g.loc[g.query_score.idxmax(), "type"],
                     "worst_by_vae": g.loc[g.query_score.idxmin(), "type"],
                     "vae_order": " > ".join(g.sort_values("query_score", ascending=False)["type"]),
                     "rho_neighbours_vs_score": rho,
                     "max_fit_percentile": g["fit_percentile"].max()})
per_cell = pd.DataFrame(per_cell)
per_cell.round(3).to_csv(os.path.join(out_dir, "4c_per_cell.csv"), index=False)

wide = scores.pivot(index="cell", columns="type", values="query_score").loc[query_cells, types]
wide.index = [short(c) + (" <- current" if c == current else "") for c in query_cells]
print("\nQuery score per cell x type (ELBO, higher = fits better; rows ordered as in step 1b):")
print(wide.round(0).to_string())

print("\nPer cell:")
show = per_cell.copy()
show["cell"] = [short(c) for c in show.cell]
print(show[["cell", "top_by_neighbours", "top_by_vae", "worst_by_vae", "rho_neighbours_vs_score",
            "max_fit_percentile"]].round(2).to_string(index=False))

print("\nChecks:")
print(f"  top VAE type = top neighbour type in {(per_cell.top_by_vae == per_cell.top_by_neighbours).sum()}"
      f" of {len(per_cell)} cells")
print(f"  rank agreement (Spearman rho, neighbour % vs score): median {per_cell.rho_neighbours_vs_score.median():.2f}, "
      f"range {per_cell.rho_neighbours_vs_score.min():.2f} to {per_cell.rho_neighbours_vs_score.max():.2f}")
print(f"  query cells beat at most {scores.fit_percentile.max():.1f}% of real test cells "
      f"({'< 1% everywhere' if scores.fit_percentile.max() < 1 else 'NOT < 1% everywhere'})")
for t in types:
    g = scores[scores.type == t]
    print(f"  {t:22s} rho over the 15 cells (neighbour % vs score): "
          f"{spearmanr(g.pct_of_neighbours, g.query_score).statistic:+.2f}")


# --------------------------------------------------
# Step 4. Figure 1: histograms, all query cells
# --------------------------------------------------

all_vals = np.concatenate(list(test_scores.values()) + [scores["query_score"].values])
bins = np.linspace(all_vals.min(), all_vals.max(), 300)
fig, axes = plt.subplots(len(types), 1, figsize=(12, 2.3 * len(types)), sharex=True)
for ax, t, col in zip(axes, types, type_colors):
    g = scores[scores.type == t]
    ax.hist(test_scores[t], bins=bins, color="#8a8a8a", label="real test cells of this type")
    for _, r in g.iterrows():
        cur = r.cell == current
        ax.axvline(r.query_score, color="black" if cur else col, lw=2.2 if cur else 1.2,
                   alpha=1 if cur else 0.7, zorder=3 if cur else 2)
    ax.text(0.01, 0.9, f"query cells: median {g.query_score.median():.0f} "
                       f"(range {g.query_score.min():.0f} to {g.query_score.max():.0f})\n"
                       f"typical real cell: {g.typical_real_cell_score.iloc[0]:.0f}; "
                       f"query cells beat at most {pct_text(g.fit_percentile.max())} of real cells",
            transform=ax.transAxes, va="top", fontsize=9,
            bbox=dict(facecolor="white", edgecolor="lightgrey"))
    ax.set_title(f"{t}  (this type is {g.pct_of_neighbours.min():.0f}-{g.pct_of_neighbours.max():.0f}% "
                 f"of the query cells' neighbours)", loc="left", fontsize=11)
    ax.set_ylabel("cells")
    ax.grid(axis="x", alpha=0.3)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
axes[0].plot([], [], color="#555555", lw=1.2, label=f"one line per query cell ({len(query_cells)}), colored by type")
axes[0].plot([], [], color="black", lw=2.2, label=f"current query cell ({short(current)})")
fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(0.5, 0.955),
           fontsize=9, frameon=False, ncol=3)
axes[-1].set_xlabel("ELBO score under that type's VAE (higher = fits the type better)")
fig.suptitle(f"{len(query_cells)} SCLC-A query cells with the same 5 neighbour types: fit to each type's VAE\n"
             f"(all panels share the same x-axis; VAEs: {vae_folder})", fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(os.path.join(out_dir, "4c_histograms.png"), bbox_inches="tight", dpi=150)
plt.close(fig)


# --------------------------------------------------
# Step 5. Figure 2: score vs neighbour %
# --------------------------------------------------

mean_real = {t: float(test_scores[t].mean()) for t in types}  # mean ELBO of the real test cells
fig, axes = plt.subplots(2, 3, figsize=(15, 9))
axes = axes.ravel()

ax = axes[0]
for t, col in zip(types, type_colors):
    g = scores[scores.type == t]
    ax.scatter(g.pct_of_neighbours, g.query_score, s=40, color=col, edgecolor="white",
               linewidth=1, label=t, zorder=2)
cur = scores[scores.cell == current]
ax.scatter(cur.pct_of_neighbours, cur.query_score, s=90, facecolor="none", edgecolor="black",
           linewidth=1.5, label="current query cell", zorder=3)
rho_all = spearmanr(scores.pct_of_neighbours, scores.query_score).statistic
ax.set_title(f"A. All cells x types (rho = {rho_all:+.2f})", loc="left", fontsize=11)
# large tick on the y-axis + dashed line = mean ELBO of the real test cells. The 5 types' means
# are within ~60 of each other (too close to tell apart on this axis), so one grey tick at their average.
lo_m, hi_m = min(mean_real.values()), max(mean_real.values())
ax.axhline(np.mean(list(mean_real.values())), color="#555555", ls="--", lw=1, zorder=1)
ax.scatter(0, np.mean(list(mean_real.values())), marker=">", s=220, color="#8a8a8a", edgecolor="black",
           linewidth=0.8, transform=ax.get_yaxis_transform(), clip_on=False, zorder=4)
ax.text(0.98, np.mean(list(mean_real.values())), f"mean real cell: {lo_m:.0f} to {hi_m:.0f} (by type)",
        transform=ax.get_yaxis_transform(), ha="right", va="bottom", fontsize=9, color="#333333")
ax.legend(fontsize=8, frameon=False, loc="lower right")

for ax, t, col, letter in zip(axes[1:], types, type_colors, "BCDEF"):
    g = scores[scores.type == t]
    rest = g[g.cell != current]
    ax.scatter(rest.pct_of_neighbours, rest.query_score, s=45, color=col, edgecolor="white",
               linewidth=1, zorder=2)
    c = g[g.cell == current]
    ax.scatter(c.pct_of_neighbours, c.query_score, s=60, color=col, edgecolor="black",
               linewidth=1.5, zorder=3)
    rho = spearmanr(g.pct_of_neighbours, g.query_score).statistic
    ax.set_title(f"{letter}. {t} (rho = {rho:+.2f})", loc="left", fontsize=11)
    # large tick on the y-axis + dashed line = mean ELBO of the real test cells of this type
    ax.axhline(mean_real[t], color="#555555", ls="--", lw=1, zorder=1)
    ax.scatter(0, mean_real[t], marker=">", s=220, color=col, edgecolor="black", linewidth=0.8,
               transform=ax.get_yaxis_transform(), clip_on=False, zorder=4)
    ax.text(0.98, mean_real[t], f"mean real cell: {mean_real[t]:.0f}", transform=ax.get_yaxis_transform(),
            ha="right", va="bottom", fontsize=9, color="#333333")

for ax in axes:
    ax.set_xlabel("% of the query cell's 50 neighbours that are this type")
    ax.set_ylabel("query cell's ELBO score\n(higher = fits better)")
    ax.grid(alpha=0.3)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
fig.suptitle(f"Does the VAE fit follow the neighbour %? {len(query_cells)} SCLC-A query cells x 5 types\n"
             f"(one dot per query cell; panels B-F each have their own y-axis; black outline = current "
             f"query cell;\nlarge tick on the y-axis = mean score of that type's real test cells; "
             f"VAEs: {vae_folder})", fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(out_dir, "4c_score_vs_neighbours.png"), bbox_inches="tight", dpi=150)
plt.close(fig)


# --------------------------------------------------
# Step 6. Figure 3: score vs neighbour %, one marker per query cell
# --------------------------------------------------
# One panel per type. Each query cell has its own marker (color + shape) and number, the same in
# every panel, so one cell can be followed across the 5 types. 15 colors cannot be told apart,
# so 8 colors x 2 shapes (cells 1-8 circles, 9-15 squares), plus the cell's number by each dot.
# Cells are numbered as in step 1b (1 = most ionocyte-like, 15 = most enteroendocrine-like).

cell_colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
cell_style = {c: (cell_colors[i % 8], "o" if i < 8 else "s") for i, c in enumerate(query_cells)}
cell_num = {c: i + 1 for i, c in enumerate(query_cells)}

fig, axes = plt.subplots(2, 3, figsize=(16, 9.5))
axes = axes.ravel()
for ax, t, letter in zip(axes, types, "ABCDE"):
    g = scores[scores.type == t]
    for _, r in g.iterrows():
        col, mk = cell_style[r.cell]
        ax.scatter(r.pct_of_neighbours, r.query_score, s=55, color=col, marker=mk,
                   edgecolor="white", linewidth=1, zorder=3)
        ax.annotate(str(cell_num[r.cell]), (r.pct_of_neighbours, r.query_score), xytext=(5, 2),
                    textcoords="offset points", fontsize=7.5, color="#333333")
    ax.axhline(mean_real[t], color="#555555", ls="--", lw=1, zorder=1)
    ax.scatter(0, mean_real[t], marker=">", s=220, color="#8a8a8a", edgecolor="black", linewidth=0.8,
               transform=ax.get_yaxis_transform(), clip_on=False, zorder=4)
    ax.text(0.98, mean_real[t], f"mean real cell: {mean_real[t]:.0f}", transform=ax.get_yaxis_transform(),
            ha="right", va="bottom", fontsize=9, color="#333333")
    rho = spearmanr(g.pct_of_neighbours, g.query_score).statistic
    ax.set_title(f"{letter}. {t} (rho = {rho:+.2f})", loc="left", fontsize=11)
    ax.set_xlabel("% of the query cell's 50 neighbours that are this type")
    ax.set_ylabel("query cell's ELBO score\n(higher = fits better)")
    ax.grid(alpha=0.3)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)

# same x and y scale in all 5 panels
y_lo = scores["query_score"].min()
y_hi = max(mean_real.values())
pad = 0.04 * (y_hi - y_lo)
for ax in axes[:len(types)]:
    ax.set_xlim(0, scores["pct_of_neighbours"].max() + 5)
    ax.set_ylim(y_lo - pad, y_hi + pad)

# last panel = key: number, marker, cell, its neighbour %
key = axes[-1]
key.axis("off")
key.set_title("Query cells (% of neighbours: ion / ent / T / epi / plasma)", loc="left", fontsize=10)
for i, c in enumerate(query_cells):
    y = 1 - (i + 0.5) / len(query_cells)
    col, mk = cell_style[c]
    key.scatter(0.03, y, s=55, color=col, marker=mk, edgecolor="white", linewidth=1,
                transform=key.transAxes, clip_on=False)
    p = " / ".join(f"{picked.loc[c, f'pct_{t}']:.0f}" for t in types)
    key.text(0.07, y, f"{cell_num[c]:>2}  {short(c)}   ({p})", transform=key.transAxes,
             va="center", fontsize=8.5, family="monospace")

fig.suptitle(f"Does the VAE fit follow the neighbour %? {len(query_cells)} SCLC-A query cells, one marker per cell\n"
             f"(same marker = same cell in every panel; all panels share the same x and y scale; "
             f"large tick on the y-axis = mean score of that type's real test cells; VAEs: {vae_folder})",
             fontsize=12)
fig.tight_layout()
fig.savefig(os.path.join(out_dir, "4c_score_vs_neighbours_by_cell.png"), bbox_inches="tight", dpi=150)
plt.close(fig)
print("\nSaved in", out_dir)
