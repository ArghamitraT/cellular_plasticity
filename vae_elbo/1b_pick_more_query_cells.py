# VAE step 1b: pick more SCLC-A query cells with the SAME neighbour types as the current one.
#
# Goal: score ~15 query cells on the same 5 VAEs (no new VAEs needed, they are per cell type).
#
# "Same neighbours" = among the cell's 50 SCimilarity neighbours (k = 50, raw counts run):
#   - the types with >= min_neighbours neighbours are exactly the current query cell's types, and
#   - every one of the 50 neighbours is one of those types (no other types at all).
# The current query cell (results/vae_elbo/current_query_cell.txt) meets this rule itself.
#
# Choosing n_pick of the matching cells: the current query cell, plus cells spread evenly
# across the neighbour profiles. Matching cells are sorted from most ionocyte-like to most
# enteroendocrine-like (% ionocyte - % enteroendocrine, the two big types), and cells at
# evenly spaced positions in that order are taken. No randomness, so the same cells every time.
#
# WORKFLOW
#   Step 1. Neighbour counts of every SCLC-A cell (from annotation_entropy_vary_k.py, k = 50).
#   Step 2. Keep cells with the same neighbour types as the current query cell.
#   Step 3. Pick n_pick spread across the profiles (current query cell included).
#
# Output (results/vae_elbo/more_query_cells/):
#   1b_all_matching_cells.csv   every matching cell: % of each type, sample, entropy
#   1b_query_cells.csv          the picked cells (same columns)
#
# Run (in the scimilarity conda env): python 1b_pick_more_query_cells.py   (a few seconds)

import json
import os

import numpy as np
import pandas as pd

pd.set_option("display.width", 220)


# --------------------------------------------------
# Settings
# --------------------------------------------------

root = "/Users/shivanim/Documents/peer_lab/scimilarity_test"
neighbours_csv = os.path.join(root, "results/annotation_entropy_vary_k/"
                                    "annotation_entropy_all_true_counts_k50.csv")
steps_dir = os.path.join(root, "results/vae_elbo")
out_dir = os.path.join(steps_dir, "more_query_cells")
os.makedirs(out_dir, exist_ok=True)

query_group = "SCLC-A"
k = 50
min_neighbours = 2  # same as steps 1-3
n_pick = 15         # including the current query cell


# --------------------------------------------------
# Step 1. Neighbour counts of every SCLC-A cell
# --------------------------------------------------

nbrs = pd.read_csv(neighbours_csv, index_col=0)
nbrs = nbrs[nbrs["cell_type"] == query_group]
counts = pd.DataFrame([json.loads(h) for h in nbrs["hits"]], index=nbrs.index).fillna(0).astype(int)

with open(os.path.join(steps_dir, "current_query_cell.txt")) as f:
    query_cell = f.read().strip()
pct_query = pd.read_csv(os.path.join(steps_dir, query_cell, "2_neighbour_percent.csv"))
types = list(pct_query.loc[pct_query["n_neighbours"] >= min_neighbours, "cell_type"])
print(f"{len(counts)} {query_group} cells. Current query cell {query_cell}, neighbour types: {types}")


# --------------------------------------------------
# Step 2. Cells with the same neighbour types
# --------------------------------------------------

main_types_same = (counts[types] >= min_neighbours).all(axis=1) & \
                  ((counts.drop(columns=types) >= min_neighbours).sum(axis=1) == 0)
only_these_types = counts[types].sum(axis=1) == k
match = counts.index[main_types_same & only_these_types]
if query_cell not in match:
    raise RuntimeError("the current query cell does not meet its own rule; check the settings")

table = (counts.loc[match, types] * 100 / k).round(1)
table.columns = [f"pct_{t}" for t in types]
table["sample"] = [c.rsplit("_", 1)[0] for c in match]
table["annotation_entropy"] = nbrs.loc[match, "annotation_entropy"].round(3)
table["ionocyte_minus_enteroendocrine"] = table[f"pct_{types[0]}"] - table[f"pct_{types[1]}"]
table = table.sort_values("ionocyte_minus_enteroendocrine", ascending=False)
table.index.name = "cell"
table.to_csv(os.path.join(out_dir, "1b_all_matching_cells.csv"))
print(f"{main_types_same.sum()} cells have the same main neighbour types; "
      f"{len(match)} of them have no other types at all (used here)")
print("Samples:", table["sample"].value_counts().to_dict())


# --------------------------------------------------
# Step 3. Pick n_pick spread across the profiles
# --------------------------------------------------

others = table.drop(index=query_cell)
positions = np.round(np.linspace(0, len(others) - 1, n_pick - 1)).astype(int)
picked = pd.concat([table.loc[[query_cell]], others.iloc[positions]])
picked = picked.sort_values("ionocyte_minus_enteroendocrine", ascending=False)
picked.insert(0, "is_current_query_cell", picked.index == query_cell)
picked.to_csv(os.path.join(out_dir, "1b_query_cells.csv"))

print(f"\nPicked {len(picked)} cells (most ionocyte-like first; % of the {k} neighbours):")
show = picked.drop(columns="ionocyte_minus_enteroendocrine").copy()
show.columns = [c.replace("pct_", "") for c in show.columns]
print(show.to_string())
print("\nSaved in", out_dir)
