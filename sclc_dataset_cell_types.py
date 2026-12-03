# Chart of the cell types in the MSK SCLC dataset (adata.combined.mnnc.010920.h5ad, Chan et al. 2021).
#
# One horizontal bar per author cell type (obs["cell_type_fine"], the column used in the
# annotation entropy scripts), length = number of cells, colored by the broad category
# (obs["cell_type_general"]: Epithelial / Immune / Mesenchymal).
#
# Note: the dataset is not SCLC only. obs["histo"] says which tumour/sample type each cell
# came from (SCLC, LUAD, normal); the counts here are ALL cells.
#
# Output (results/sclc_dataset_cell_types/):
#   sclc_dataset_cell_types.png
#   sclc_dataset_cell_types.csv   counts per cell type (also split by histo)
#
# Run (in the scimilarity conda env): python sclc_dataset_cell_types.py   (under a minute;
# only the cell metadata is read, not the expression matrix)

import os

import anndata as ad
import pandas as pd
from matplotlib import pyplot as plt


# --------------------------------------------------
# Settings
# --------------------------------------------------

root = "/Users/shivanim/Documents/peer_lab/scimilarity_test"
data_path = os.path.join(root, "data/adata.combined.mnnc.010920.h5ad")
out_dir = os.path.join(root, "results/sclc_dataset_cell_types")
os.makedirs(out_dir, exist_ok=True)

label_col = "cell_type_fine"
group_col = "cell_type_general"
group_colors = {"Epithelial": "#2a78d6", "Immune": "#eb6834", "Mesenchymal": "#1baf7a"}


# --------------------------------------------------
# Step 1. Count cells per type
# --------------------------------------------------

obs = ad.read_h5ad(data_path, backed="r").obs
counts = obs[label_col].value_counts()
group_of = obs.groupby(label_col, observed=True)[group_col].agg(lambda g: g.value_counts().idxmax())
by_histo = pd.crosstab(obs[label_col], obs["histo"])

table = pd.DataFrame({"n_cells": counts, "pct_of_all_cells": (100 * counts / len(obs)).round(2),
                      "category": group_of.reindex(counts.index)})
table = table.join(by_histo.add_prefix("n_from_"))
table.index.name = "cell_type"
table.to_csv(os.path.join(out_dir, "sclc_dataset_cell_types.csv"))
print(f"{len(obs):,} cells, {len(counts)} cell types ({label_col})")
print(table.to_string())


# --------------------------------------------------
# Step 2. Figure
# --------------------------------------------------

t = table.iloc[::-1]  # biggest at the top
fig, ax = plt.subplots(figsize=(9, 8))
ax.barh(t.index, t["n_cells"], color=[group_colors[g] for g in t["category"]], height=0.7)
for y, (n, p) in enumerate(zip(t["n_cells"], t["pct_of_all_cells"])):
    ax.text(n + t["n_cells"].max() * 0.01, y, f"{n:,}  ({p:.1f}%)", va="center", fontsize=8.5)
ax.set_xlim(0, t["n_cells"].max() * 1.22)
ax.set_xlabel("number of cells")
ax.tick_params(axis="y", labelsize=9.5)
ax.grid(axis="x", alpha=0.3)
ax.set_axisbelow(True)
for side in ["top", "right"]:
    ax.spines[side].set_visible(False)
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in group_colors.values()],
          labels=list(group_colors), title="category", loc="lower right", frameon=False)
n_histo = obs["histo"].value_counts()
ax.set_title(f"Cell types in the MSK SCLC dataset (Chan et al. 2021): {len(obs):,} cells, "
             f"{len(counts)} types\n(cells from " +
             ", ".join(f"{h}: {n:,}" for h, n in n_histo.items()) + " samples)",
             loc="left", fontsize=11)
fig.tight_layout()
path = os.path.join(out_dir, "sclc_dataset_cell_types.png")
fig.savefig(path, bbox_inches="tight", dpi=150)
plt.close(fig)
print("\nSaved", path)
