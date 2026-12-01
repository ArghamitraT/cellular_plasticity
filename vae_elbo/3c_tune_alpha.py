# VAE step 3c: tune alpha, the weight on the KL part of the training loss.
#
#   training loss = reconstruction + alpha * KL      (alpha = 1 is the normal VAE, = -ELBO)
#
# Question: which alpha gives the VAE that best describes cells of its type?
#
# METHOD
#   - Same cells, same model, same settings as step 3 (vae_model.py); ONLY alpha changes.
#     The cell split is replayed from step 3, so the fit / validation / test cells are exactly
#     the ones the current VAEs (results/vae_elbo/vaes/) used:
#        72% fit (the VAE learns from these)  8% validation (used to choose)  20% test (not used here)
#   - Every alpha is trained with several random seeds (seed = starting weights and order of
#     batches), to see how much a result moves just by chance.
#   - Every alpha x seed group is trained the SAME way as step 3 (3_train_vaes.py): the seed is
#     set ONCE, then the 5 types are trained one after another (each type continues the random
#     numbers where the previous one stopped). Nothing else is added. So every alpha gets the
#     same procedure, and alpha 1, seed 0 should equal step 3's retrain_1 VAEs
#     (results/vae_elbo/vaes_retrain_1/); the script checks this.
#   - YARDSTICK, the same for every alpha: validation loss = mean over validation cells of
#     reconstruction + 1 * KL, with h = mu (= minus the ELBO score used in step 4).
#     KL is always counted at full weight here. Otherwise a small alpha would look better
#     only because it shrinks the KL part of its own loss.
#   - Early stopping uses the same yardstick (checked every check_every steps; the step with the
#     lowest validation loss is kept), exactly like step 3.
#   - Best alpha = lowest validation loss, averaged over seeds and over the cell types.
#     If it is within seed noise of alpha = 1, keep alpha = 1 (simpler, and the proper ELBO).
#   - The test cells and the SCLC query cell are NOT used to choose alpha (no double dipping).
#
# WORKFLOW
#   Step 1. Replay step 3's split for each type (and check it matches the saved test cells).
#   Step 2. For each alpha x seed: train the 5 types in a row (like step 3). Finished
#           alpha x seed groups are skipped, so the script can be stopped and restarted
#           (an unfinished group is redone from its first type).
#   Step 3. Tables: per run, per type x alpha (mean over seeds), per alpha (mean over types).
#   Step 4. Figure: validation loss, reconstruction and KL against alpha.
#
# Output (results/vae_elbo/alpha_tuning_v2/):
#   runs.csv                 one row per type x alpha x seed: validation loss, recon, KL, best step
#   summary_by_type.csv      mean and seed spread per type x alpha
#   summary_by_alpha.csv     mean over types per alpha, and difference from alpha = 1
#   alpha_tuning.png         the figure
#   vaes/alpha<a>_seed<s>/<type>.pt and <type>_curve.csv   every trained VAE and its curve
#   run_info.txt
#
# Run (in the scimilarity conda env): python 3c_tune_alpha.py
#   (~1-2 min per VAE; 5 alphas x 2 seeds x 5 types = 50 VAEs, ~1-1.5 hours)

import datetime
import os

import numpy as np
import pandas as pd
import torch
from matplotlib import pyplot as plt

import vae_model
from vae_model import VAE, batch_size, check_every, train_steps

pd.set_option("display.width", 200)


# --------------------------------------------------
# Settings
# --------------------------------------------------

alphas = [0.1, 0.3, 1, 3, 10]  # about 3x apart each; 1 = current model
seeds = [0, 1]
min_neighbours = 2   # same as step 3
heldout_frac = 0.2   # same as step 3

root = "/Users/shivanim/Documents/peer_lab/scimilarity_test"
steps_dir = os.path.join(root, "results/vae_elbo")
ref_dir = os.path.join(steps_dir, "reference_embeddings")
saved_vae_dir = os.path.join(steps_dir, "vaes")  # step 3's VAEs (only their test cells are read)
check_vae_dir = os.path.join(steps_dir, "vaes_retrain_1")  # step 3 retrained today, seed 0
out_dir = os.path.join(steps_dir, "alpha_tuning_v2")
os.makedirs(out_dir, exist_ok=True)

with open(os.path.join(steps_dir, "current_query_cell.txt")) as f:
    query_cell = f.read().strip()
pct = pd.read_csv(os.path.join(steps_dir, query_cell, "2_neighbour_percent.csv"))
types = list(pct.loc[pct["n_neighbours"] >= min_neighbours, "cell_type"])  # same order as step 3


def file_name(t):
    return t.replace(" ", "_").replace(",", "")


# --------------------------------------------------
# Step 1. Replay step 3's split
# --------------------------------------------------
# Step 3 used one random generator (seed 0) for all types, in this order:
#   per type: shuffle the cells -> first 20% = test; then inside train_vae, shuffle the
#   remaining 80% -> first 10% of them = validation, the rest = fit.
# Repeating the same draws gives the same cells.

rng = np.random.default_rng(0)
split = {}
for t in types:
    x = np.load(os.path.join(ref_dir, file_name(t) + ".npy"))
    x = x[rng.permutation(len(x))]
    n_held = int(len(x) * heldout_frac)
    x_test, x_train = x[:n_held], x[n_held:]
    if not np.array_equal(x_test, np.load(os.path.join(saved_vae_dir, file_name(t) + "_heldout.npy"))):
        raise RuntimeError(f"{t}: replayed split does not match step 3's test cells")
    perm = rng.permutation(len(x_train))
    n_val = len(x_train) // 10
    split[t] = (x_train[perm[n_val:]], x_train[perm[:n_val]], n_held)  # (fit, validation, n test)
    print(f"{t}: {len(perm) - n_val} fit, {n_val} validation, {n_held} test "
          f"(matches step 3's split)")


# --------------------------------------------------
# Step 2. Train every type x alpha x seed
# --------------------------------------------------

def train_with_alpha(x_fit, x_val, alpha):
    # Same as vae_model.train_vae, except: loss = recon + alpha * KL, and the split is given.
    # Validation (early stopping and the yardstick) always uses recon + 1 * KL with h = mu.
    # The seed is NOT set here: it is set once per alpha x seed group (like step 3).
    x_fit = torch.tensor(x_fit, dtype=torch.float32)
    x_val = torch.tensor(x_val, dtype=torch.float32)
    vae = VAE()
    opt = torch.optim.Adam(vae.parameters(), lr=1e-3)
    best_val, best_state, curve = np.inf, None, []
    for step in range(train_steps):
        batch = x_fit[torch.randint(len(x_fit), (batch_size,))]
        recon, kl = vae.loss_per_cell(batch)
        loss = (recon + alpha * kl).mean()
        opt.zero_grad()
        loss.backward()
        opt.step()
        if step % check_every == 0 or step == train_steps - 1:
            with torch.no_grad():
                r, k = vae.loss_per_cell(x_val, sample=False)
            val = (r + k).mean().item()
            curve.append((step, r.mean().item(), k.mean().item(), val))
            if val < best_val:
                best_val, best_state = val, {n: p.clone() for n, p in vae.state_dict().items()}
    vae.load_state_dict(best_state)
    vae.eval()
    return vae, pd.DataFrame(curve, columns=["step", "val_recon", "val_kl", "val_loss"])


runs_file = os.path.join(out_dir, "runs.csv")
runs = pd.read_csv(runs_file) if os.path.exists(runs_file) else pd.DataFrame()
done = set() if runs.empty else set(zip(runs.alpha, runs.seed))
todo = [(a, s) for a in alphas for s in seeds if (a, s) not in done]
print(f"\n{len(done)} alpha x seed groups already done, {len(todo)} to train "
      f"({len(types)} VAEs each, ~1-2 min per VAE)")

for i, (a, s) in enumerate(todo, 1):
    torch.manual_seed(s)  # once per group, like step 3
    run_dir = os.path.join(out_dir, "vaes", f"alpha{a}_seed{s}")
    os.makedirs(run_dir, exist_ok=True)
    rows = []
    for t in types:
        start = datetime.datetime.now()
        x_fit, x_val, n_held = split[t]
        vae, curve = train_with_alpha(x_fit, x_val, a)
        torch.save(vae.state_dict(), os.path.join(run_dir, file_name(t) + ".pt"))
        curve.to_csv(os.path.join(run_dir, file_name(t) + "_curve.csv"), index=False)

        same = ""
        if a == 1 and s == 0:  # same procedure as step 3, so should equal step 3's retrain_1 VAE
            saved = torch.load(os.path.join(check_vae_dir, file_name(t) + ".pt"))
            same = all(torch.equal(saved[k], v) for k, v in vae.state_dict().items())
            same = f"; same as step 3 (retrain_1): {'yes' if same else 'NO'}"
        best = curve.loc[curve.val_loss.idxmin()]
        rows.append({"type": t, "alpha": a, "seed": s,
                     "val_loss": best.val_loss, "val_recon": best.val_recon, "val_kl": best.val_kl,
                     "best_step": int(best.step), "n_fit": len(x_fit), "n_val": len(x_val)})
        mins = (datetime.datetime.now() - start).total_seconds() / 60
        print(f"  [group {i}/{len(todo)}] alpha {a}, seed {s}, {t}: validation loss "
              f"{best.val_loss:.2f} (recon {best.val_recon:.2f}, KL {best.val_kl:.2f}, "
              f"best step {int(best.step)}) - {mins:.1f} min{same}")
    runs = pd.concat([runs, pd.DataFrame(rows)], ignore_index=True)
    runs.to_csv(runs_file, index=False)  # saved after every group, so a restart skips it


# --------------------------------------------------
# Step 3. Tables
# --------------------------------------------------

runs = runs[runs.alpha.isin(alphas) & runs.seed.isin(seeds) & runs.type.isin(types)]

by_type = (runs.groupby(["type", "alpha"])
               .agg(val_loss=("val_loss", "mean"),
                    seed_spread=("val_loss", lambda v: v.max() - v.min()),
                    val_recon=("val_recon", "mean"), val_kl=("val_kl", "mean"),
                    best_step=("best_step", "mean"))
               .reset_index())
by_type.to_csv(os.path.join(out_dir, "summary_by_type.csv"), index=False)

# mean over types: each type counts equally (validation loss is per cell already)
by_alpha = by_type.groupby("alpha").agg(val_loss=("val_loss", "mean"),
                                        seed_spread=("seed_spread", "mean"),
                                        val_recon=("val_recon", "mean"),
                                        val_kl=("val_kl", "mean")).reset_index()
by_alpha["diff_from_alpha_1"] = by_alpha.val_loss - by_alpha.loc[by_alpha.alpha == 1, "val_loss"].iloc[0]
by_alpha.to_csv(os.path.join(out_dir, "summary_by_alpha.csv"), index=False)

print("\nValidation loss per type (recon + 1 * KL, mean of seeds; lower = better):")
print(by_type.pivot(index="alpha", columns="type", values="val_loss")[types].round(2).to_string())
print("\nBest alpha per type:")
for t in types:
    bt = by_type[by_type.type == t]
    b = bt.loc[bt.val_loss.idxmin()]
    a1 = bt.loc[bt.alpha == 1].iloc[0]
    print(f"  {t:22s} alpha {b.alpha:<4g} (validation loss {b.val_loss:.2f}; alpha 1: {a1.val_loss:.2f}; "
          f"seed spread at alpha 1: {a1.seed_spread:.2f})")

print("\nMean over types (shared alpha):")
print(by_alpha.round(2).to_string(index=False))
best = by_alpha.loc[by_alpha.val_loss.idxmin()]
noise = by_alpha.loc[by_alpha.alpha == 1, "seed_spread"].iloc[0]
print(f"\nLowest validation loss: alpha {best.alpha:g}, {abs(best.diff_from_alpha_1):.2f} lower than alpha 1.")
print(f"Seed noise (mean difference between the two seeds at alpha 1): {noise:.2f}")
if best.alpha == 1:
    print("-> alpha 1 is best: keep the current VAEs.")
elif abs(best.diff_from_alpha_1) <= noise:
    print("-> difference is within seed noise: keep alpha 1.")
else:
    print(f"-> alpha {best.alpha:g} is better by more than seed noise.")


# --------------------------------------------------
# Step 4. Figure
# --------------------------------------------------
# Columns: validation loss (the yardstick), its reconstruction part, its KL part.
# One line per cell type (mean of seeds), dots = each seed. Lower = better in the first column.

colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]  # one per type, fixed order
cols = [("val_loss", "validation loss = recon + 1 x KL\n(lower = better)"),
        ("val_recon", "reconstruction part"),
        ("val_kl", "KL part")]
fig, axes = plt.subplots(1, len(cols), figsize=(15, 4.8))
for ax, (col, title) in zip(axes, cols):
    for t, c in zip(types, colors):
        r = runs[runs.type == t]
        m = r.groupby("alpha")[col].mean()
        ax.plot(m.index, m.values, color=c, lw=2, marker="o", markersize=8, label=t)
        ax.scatter(r.alpha, r[col], color=c, s=12, alpha=0.5, zorder=3)
    ax.axvline(1, color="grey", ls="--", lw=1)
    ax.set_xscale("log")
    ax.set_xticks(alphas)
    ax.set_xticklabels([f"{a:g}" for a in alphas])
    ax.set_xlabel("alpha (weight on KL during training)")
    ax.set_title(title, fontsize=11)
    ax.grid(alpha=0.3)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
axes[0].legend(fontsize=8, frameon=False)
fig.suptitle("Tuning alpha: validation cells only; big dots = mean of seeds, small dots = each seed, "
             "dashed = alpha 1 (current model)", fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(out_dir, "alpha_tuning.png"), bbox_inches="tight", dpi=150)
plt.close(fig)

with open(os.path.join(out_dir, "run_info.txt"), "a") as f:
    f.write(f"{datetime.datetime.now():%Y-%m-%d %H:%M}  3c_tune_alpha.py  query cell {query_cell}\n"
            f"    alphas={alphas}, seeds={seeds}, types={types}\n"
            f"    model: {vae_model.run_name} ({vae_model.version_description})\n"
            f"    latent_dim={vae_model.latent_dim}, hidden={vae_model.hidden}, train_steps={train_steps}, "
            f"batch_size={batch_size}, check_every={check_every}, learning rate=1e-3\n")
print("\nSaved in", out_dir)
