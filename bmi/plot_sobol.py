#!/usr/bin/env python3
"""Two-panel Sobol' index figure for the FUSE 2048-member ensemble."""
import os, csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CSV_IN  = os.path.expanduser("~/fuse_grid_test/sobol_indices_N64.csv")
OUT_DIR = os.path.expanduser("~/fuse_grid_test/figures")
os.makedirs(OUT_DIR, exist_ok=True)

rows = []
with open(CSV_IN) as fh:
    for r in csv.DictReader(fh):
        rows.append({"name": r["parameter"],
                     "S1": float(r["S1"]), "S1c": float(r["S1_conf"]),
                     "ST": float(r["ST"]), "STc": float(r["ST_conf"])})

rows.sort(key=lambda d: d["ST"])
names = [d["name"] for d in rows]
y = range(len(rows))

fig, axes = plt.subplots(1, 2, figsize=(11, 6.2), sharey=True)
for ax, key, ckey, title, colour in [
        (axes[0], "S1", "S1c", r"First-order index $S_1$", "#4C72B0"),
        (axes[1], "ST", "STc", r"Total-order index $S_T$", "#C44E52")]:
    ax.barh(list(y), [d[key] for d in rows], xerr=[d[ckey] for d in rows],
            color=colour, alpha=0.85, height=0.7,
            error_kw=dict(ecolor="0.3", lw=1, capsize=2.5, capthick=1))
    ax.axvline(0.0, color="0.4", lw=0.8)
    ax.set_xlabel(title)
    ax.grid(axis="x", ls=":", lw=0.6, alpha=0.7)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)

xmax = max(max(d["S1"] + d["S1c"] for d in rows),
           max(d["ST"] + d["STc"] for d in rows)) * 1.05
xmin = min(0.0, min(d["S1"] - d["S1c"] for d in rows)) * 1.05
for ax in axes:
    ax.set_xlim(xmin, xmax)

n_zero = sum(1 for d in rows if d["ST"] < 1e-6)
if n_zero:
    axes[0].axhspan(-0.6, n_zero - 0.4, color="0.5", alpha=0.10, zorder=0)
    axes[0].text(xmax * 0.97, (n_zero - 1) / 2.0,
                 f"{n_zero} parameters with\nindices indistinguishable\nfrom zero",
                 ha="right", va="center", fontsize=8.5, color="0.35", style="italic")

axes[0].set_yticks(list(y))
axes[0].set_yticklabels(names, fontsize=8, family="monospace")
axes[0].set_ylim(-0.8, len(rows) - 0.2)

fig.suptitle("Sobol' sensitivity of mean annual streamflow to FUSE parameters\n"
             r"Saltelli sample, $N_{\mathrm{base}}=64$ (2048 model evaluations), "
             "95% bootstrap confidence intervals", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.94))

fig.savefig(os.path.join(OUT_DIR, "sobol_indices_N64.png"), dpi=300)
fig.savefig(os.path.join(OUT_DIR, "sobol_indices_N64.pdf"))
print("wrote", OUT_DIR + "/sobol_indices_N64.{png,pdf}")

print("\ntop parameters by ST:")
for d in sorted(rows, key=lambda d: d["ST"], reverse=True)[:6]:
    print(f"  {d['name']:<12} S1={d['S1']:+.4f}+-{d['S1c']:.4f}   ST={d['ST']:.4f}+-{d['STc']:.4f}")
