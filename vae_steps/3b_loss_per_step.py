# VAE step 3b: training loss, reconstruction and KL at EVERY training step, for both VAE versions.
#
# Why: to see how much each part (reconstruction, KL) contributes to the total loss
#      (loss = reconstruction + KL = -ELBO) while the VAE learns.
#
# Step 3 only saved the VALIDATION loss every 200 steps, so this script trains the VAEs again
# and records the training loss of every step (one step = one batch of 256 cells).
# It replays step 3 exactly (same random seeds, same cell split, same order of types), so it
# should rebuild the same VAEs; it checks this against the saved <type>.pt files and prints
# "same as saved VAE: yes/no". It does NOT overwrite the saved VAEs or the step 3-4 results.
#
# Uses both versions directly (vae_model_learned_variance.py and vae_model_fixed_variance.py), so the
# switch in vae_model.py does not matter here.
#
# Output, per version, in its own folder results/vae_steps/3b_loss_per_step/<run_name>/:
#   3b_loss_per_step.csv   type, step, recon, kl, loss (training batch means)
#   3b_loss_per_step.png   rows: all three on one axis (contribution), then reconstruction,
#                          KL and total loss on their own scales; one column per type.
#                          Faint line = every step; dark line = average of 200 steps;
#                          dashed line = step of the VAE that was kept (lowest validation loss).
#
# Run (in the scimilarity conda env): python 3b_loss_per_step.py   (~20-30 min, both versions)

import os

import numpy as np
import pandas as pd
import torch
from matplotlib import pyplot as plt

import vae_model_learned_variance
import vae_model_fixed_variance

root = "/Users/shivanim/Documents/peer_lab/scimilarity_test"
steps_dir = os.path.join(root, "results/vae_steps")
ref_dir = os.path.join(steps_dir, "reference_embeddings")
min_neighbours = 2   # same as step 3
heldout_frac = 0.2   # same as step 3
smooth = 200         # steps averaged for the dark line

with open(os.path.join(steps_dir, "current_query_cell.txt")) as f:
    query_cell = f.read().strip()
cell_dir = os.path.join(steps_dir, query_cell)
pct = pd.read_csv(os.path.join(cell_dir, "2_neighbour_percent.csv"))
types = list(pct.loc[pct["n_neighbours"] >= min_neighbours, "cell_type"])


def file_name(t):
    return t.replace(" ", "_").replace(",", "")


for mod in [vae_model_learned_variance, vae_model_fixed_variance]:
    print(f"\n===== VAE version: {mod.run_name} =====")
    vae_dir = os.path.join(steps_dir, f"3_vaes_{mod.run_name}")
    out_dir = os.path.join(steps_dir, "3b_loss_per_step", mod.run_name)  # own folder, apart from steps 3-4
    os.makedirs(out_dir, exist_ok=True)

    # same seeds and same order of random draws as step 3
    rng = np.random.default_rng(0)
    torch.manual_seed(0)
    logs, best_step = [], {}
    for t in types:
        x = np.load(os.path.join(ref_dir, file_name(t) + ".npy"))
        x = x[rng.permutation(len(x))]
        n_held = int(len(x) * heldout_frac)
        x_held, x_train = x[:n_held], x[n_held:]

        vae, curve = mod.train_vae(x_train, rng)
        vae.score(x_train[:n_held])  # step 3 does these two scores, which use random
        vae.score(x_held)      # numbers; repeat them so the next type matches

        saved = torch.load(os.path.join(vae_dir, file_name(t) + ".pt"))
        same = all(torch.equal(saved[k], v) for k, v in vae.state_dict().items())
        c = pd.DataFrame(curve, columns=["step", "recon", "kl"])
        best_step[t] = int(c.loc[(c.recon + c.kl).idxmin(), "step"])
        log = pd.DataFrame(vae.train_log, columns=["step", "recon", "kl"])
        log["loss"] = log.recon + log.kl
        log.insert(0, "type", t)
        logs.append(log)
        print(f"  {t}: done (same as saved VAE: {'yes' if same else 'NO'}; "
              f"kept VAE from step {best_step[t]})")

    logs = pd.concat(logs, ignore_index=True)
    logs.insert(0, "vae_version", mod.run_name)
    logs.to_csv(os.path.join(out_dir, "3b_loss_per_step.csv"), index=False)

    # how big each part is: mean of training batches around a few steps
    print("\nTraining loss = reconstruction + KL (mean of the 200 steps up to each step):")
    rows = []
    for t in types:
        lt = logs[logs.type == t].set_index("step")
        for s in [1000, 5000, 10000, 20000]:
            w = lt.loc[s - smooth:s - 1]
            rows.append({"type": t, "step": s, "recon": w.recon.mean(), "kl": w.kl.mean(),
                         "loss": w.loss.mean()})
    print(pd.DataFrame(rows).round(4).to_string(index=False))

    # figure: rows = all together, recon, KL, total loss; one column per type
    panels = [("all", "all three on one axis\n(how much each adds to the loss)"),
              ("recon", f"{mod.recon_label}"),
              ("kl", "KL divergence"),
              ("loss", "total loss = recon + KL\n(= -ELBO, lower = better)")]
    colors = {"recon": "tab:blue", "kl": "tab:orange", "loss": "black"}
    fig, axes = plt.subplots(len(panels), len(types), figsize=(4 * len(types), 12), squeeze=False)
    for j, t in enumerate(types):
        lt = logs[(logs.type == t) & (logs.step >= smooth)].set_index("step")
        for i, (part, label) in enumerate(panels):
            ax = axes[i, j]
            for p in (["recon", "kl", "loss"] if part == "all" else [part]):
                if part != "all":
                    ax.plot(lt.index, lt[p], color=colors[p], alpha=0.25, lw=0.5)
                ax.plot(lt.index, lt[p].rolling(smooth, min_periods=1).mean(),
                        color=colors[p], lw=1.2, label=p if part == "all" else None)
            ax.axvline(best_step[t], color="grey", ls="--", lw=1)
            ax.set_title(t if i == 0 else "")
            ax.grid(alpha=0.3)
            if part == "all" and j == 0:
                ax.legend(fontsize=8)
            if j == 0:
                ax.set_ylabel(label)
            if i == len(panels) - 1:
                ax.set_xlabel("training step (1 step = 1 batch of 256 cells)")
    fig.suptitle(f"Training loss at every step ({mod.run_name}); starts at step {smooth}. "
                 "Faint = every step, dark = 200-step average, dashed = VAE that was kept")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "3b_loss_per_step.png"), bbox_inches="tight", dpi=150)
    plt.close(fig)
    mod.write_run_info(out_dir, query_cell, "3b_loss_per_step.py")
    print("Saved in", out_dir)
