"""Catalogue A (PLAN 4c-bis): 4x4 matrices as heatmaps with the numbers in the cells.

Input: the JSON written by `inspect point`. Shows g_{mu nu}, g^{mu nu} and
their product (which must be the identity). The t-phi block is the frame
dragging; it is zero for a = 0.

    python -m viz.matrices --json data/m1/point.json --out data/m1/fig/matrices.png
"""
import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import SymLogNorm

LABELS = ["t", "r", r"$\theta$", r"$\phi$"]


def draw_matrix(ax, m, title, cmap="RdBu_r", linthresh=0.1):
    m = np.asarray(m, dtype=float)
    vmax = max(np.abs(m).max(), 1e-12)
    norm = SymLogNorm(linthresh=linthresh, vmin=-vmax, vmax=vmax, base=10)
    ax.imshow(m, cmap=cmap, norm=norm)
    for i in range(4):
        for j in range(4):
            v = m[i, j]
            text = "0" if abs(v) < 1e-14 else f"{v:.3g}"
            ax.text(j, i, text, ha="center", va="center", fontsize=9,
                    color="black" if abs(v) < 0.6 * vmax else "white")
    ax.set_xticks(range(4), LABELS)
    ax.set_yticks(range(4), LABELS)
    ax.xaxis.tick_top()
    ax.set_title(title, pad=24)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--json", required=True, help="output of `inspect point`")
    p.add_argument("--out", required=True, help="figure path (.png or .pdf)")
    args = p.parse_args()

    d = json.loads(Path(args.json).read_text())
    cfg = d["config"]["spacetime"]
    fig, axes = plt.subplots(1, 3, figsize=(14, 5))
    draw_matrix(axes[0], d["g"], r"$g_{\mu\nu}$")
    draw_matrix(axes[1], d["g_inv"], r"$g^{\mu\nu}$")
    draw_matrix(axes[2], d["g_times_g_inv"], r"$g_{\mu\alpha}\,g^{\alpha\nu}$")
    fig.suptitle(
        f"{d['model']}: a={cfg.get('a', cfg.get('a2'))}, Q={cfg.get('Q', cfg.get('Q2'))}"
        f" at r={d['r']:.3g}, $\\theta$={d['theta']:.3g}   "
        f"(max |g g$^{{-1}}$ - I| = {d['max_identity_error']:.1e})",
        y=0.01, va="bottom", fontsize=11)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)
    print("wrote", out)


if __name__ == "__main__":
    main()
