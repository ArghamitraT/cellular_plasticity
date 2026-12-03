# Variation score: how fast each cell's annotation entropy rises as k (number of
# nearest neighbours) increases. Mentor's question: is the rate of change higher for
# SCLC-A than for healthy cell types?
#
# Doesn't recompute anything: reads the per-cell results saved by five_cell_types_test.py
# (5 cell types x k = 50, 100, 150, 200, 250). Run that script first.
#
# WORKFLOW
#   Step 1. Load each k's per-cell results -> a table with one row per cell and one
#           entropy column per k (the same cells appear in every k's CSV).
#   Step 2. Variation score per cell = slope of the best-fit straight line through the
#           cell's 5 (k, entropy) points, times 100:
#             slope = sum_j (k_j - mean_k) * (H_j - mean_H) / sum_j (k_j - mean_k)^2
#           Units: entropy gained per 100 extra neighbours. 0 = entropy doesn't change.
#   Step 3. Save every cell's score to a CSV, print a summary per cell type.
#   Step 4. Violin plot and ECDF plot of the score, one group per cell type.
#
# Run: python variation_score.py   (takes ~1 minute, mostly reading the CSVs)

import os

import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib import pyplot as plt

pd.set_option("display.width", 200)


# --------------------------------------------------
# Settings
# --------------------------------------------------

results_dir = "/Users/shivanim/Documents/peer_lab/scimilarity_test/results/five_cell_types"
out_dir = "/Users/shivanim/Documents/peer_lab/scimilarity_test/results/variation_score"

cell_types = ["SCLC-A", "T cell", "Macrophage", "Fibroblast", "Endothelial"]
k_values = [50, 100, 150, 200, 250]

os.makedirs(out_dir, exist_ok=True)


# --------------------------------------------------
# Step 1. Entropy at every k, one row per cell
# --------------------------------------------------

entropy = {}
for k in k_values:
    r = pd.read_csv(os.path.join(results_dir, f"annotation_entropy_5types_all_true_counts_k{k}.csv"),
                    index_col=0)
    entropy[f"H_k{k}"] = r["annotation_entropy"]
info = r[["cell_type", "patient"]]
H = pd.DataFrame(entropy).loc[info.index]  # rows = cells (matched by name), columns = H_k50 ... H_k250
print("Entropy table:", H.shape, "(cells x k values)")


# --------------------------------------------------
# Step 2. Variation score = slope of entropy vs k
# --------------------------------------------------

k = np.array(k_values, dtype=float)
k_centered = k - k.mean()  # -100, -50, 0, 50, 100
# Because k_centered sums to 0, the mean_H term drops out of the formula:
# slope = sum_j k_centered_j * H_j / sum_j k_centered_j^2  (one dot product per cell)
slope = H.values @ k_centered / (k_centered @ k_centered)

scores = info.copy()
scores["variation_score"] = slope * 100  # entropy gained per 100 extra neighbours
scores = scores.join(H)


# --------------------------------------------------
# Step 3. Save + summary
# --------------------------------------------------

scores_csv = os.path.join(out_dir, "variation_score_5types.csv")
scores.to_csv(scores_csv)
print("Saved per-cell scores:", scores_csv)

print("\nVariation score (entropy gained per 100 neighbours) per cell type:")
print(scores.groupby("cell_type")["variation_score"].describe().loc[cell_types].round(3))


# --------------------------------------------------
# Step 4. Plots
# --------------------------------------------------

# Violin: same style as the entropy violins. Higher = entropy rises faster with k.
# cut=0 stops each violin at the real min/max score (no smoothed tails past the data).
plt.figure(figsize=(16, 10))
sns.violinplot(data=scores, x="cell_type", y="variation_score", order=cell_types,
               hue="cell_type", hue_order=cell_types, legend=False, common_norm=True, cut=0)
plt.axhline(0, color="gray", linewidth=1)
plt.xlabel("Cell clusters")
plt.ylabel("Variation score (entropy gained per 100 neighbours)")
plt.title("MSK Lung cancer data: rate of change of annotation entropy, k = 50 to 250")
plt.grid()
fig_path = os.path.join(out_dir, "variation_score_violin_5types.png")
plt.savefig(fig_path, bbox_inches="tight", dpi=150)
print("\nSaved figure:", fig_path)
plt.show()

# ECDF: fraction of cells with score <= x. Curve further RIGHT = faster rate of change.
plt.figure(figsize=(8, 6))
sns.ecdfplot(data=scores, x="variation_score", hue="cell_type", hue_order=cell_types, linewidth=2)
plt.axhline(0.5, color="gray", linestyle="--", linewidth=1)
plt.xlabel("Variation score (entropy gained per 100 neighbours)")
plt.ylabel("Fraction of cells with score ≤ x")
plt.title("Rate of change of annotation entropy, k = 50 to 250")
plt.grid(alpha=0.3)
fig_path = os.path.join(out_dir, "variation_score_ecdf_5types.png")
plt.savefig(fig_path, bbox_inches="tight", dpi=150)
print("Saved figure:", fig_path)
plt.show()

print("DONE")
