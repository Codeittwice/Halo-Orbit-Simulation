"""Region maps of the M8 sweep (PLAN section 4d): projections of the 4D sample onto two parameters.

    python plot_regions.py --summary ../data/m8/stage1_summary.csv --catalogue ../data/m8/stage1_catalogue.csv \
        --x a --y Q --out ../data/m8/fig/regions_a_Q.png

Three panels per projection, binned (arcsinh axes so both signs and large ranges fit):
  1. fraction of sampled points with a stable halo minimum ("halo exists")
  2. minimum E among those halos in the bin
  3. fraction of the halos in the bin that are energetically unbound (E >= mu = 1)
Columns are read by name. Cells with no sample are blank.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

S0 = 0.1  # arcsinh scale: linear below ~0.1, logarithmic above


def tr(v):
    return np.arcsinh(np.asarray(v) / S0)


def ticks(lo, hi):
    vals = [-1e4, -1e2, -1, -0.01, 0, 0.01, 1, 1e2, 1e4]
    vals = [v for v in vals if lo <= tr(v) <= hi]
    return tr(vals), [("%g" % v) for v in vals]


def load(path):
    return np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding=None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary", required=True)
    ap.add_argument("--catalogue", required=True)
    ap.add_argument("--x", required=True)
    ap.add_argument("--y", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--bins", type=int, default=30)
    a = ap.parse_args()
    s, c = load(a.summary), load(a.catalogue)
    x, y = tr(s[a.x]), tr(s[a.y])
    xe = np.linspace(x.min(), x.max(), a.bins + 1)
    ye = np.linspace(y.min(), y.max(), a.bins + 1)
    n, _, _ = np.histogram2d(x, y, bins=[xe, ye])
    h, _, _ = np.histogram2d(x, y, bins=[xe, ye], weights=(s["has_halo"] > 0).astype(float))
    frac = np.where(n > 0, h / np.maximum(n, 1), np.nan)

    mask = (c["equatorial"] == 0) & (c["type"] == 0) & (c["stable_J"] == 1)
    cx, cy, cE, bound = tr(c[a.x][mask]), tr(c[a.y][mask]), c["E"][mask], c["E_lt_mu"][mask]
    minE = np.full((a.bins, a.bins), np.nan)
    unb = np.full((a.bins, a.bins), np.nan)
    ix = np.clip(np.digitize(cx, xe) - 1, 0, a.bins - 1)
    iy = np.clip(np.digitize(cy, ye) - 1, 0, a.bins - 1)
    for i in range(a.bins):
        for j in range(a.bins):
            sel = (ix == i) & (iy == j)
            if sel.any():
                minE[i, j] = cE[sel].min()
                unb[i, j] = 1.0 - bound[sel].mean()

    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))
    panels = [
        (frac, "fraction of points with a stable halo", "viridis", None),
        (np.sign(minE) * np.log10(1 + np.abs(minE)), "min E of halos: sign(E) log10(1+|E|)", "plasma", None),
        (unb, "fraction of halos with E >= mu (unbound)", "coolwarm", (0, 1)),
    ]
    for ax, (z, title, cmap, lim) in zip(axs, panels):
        m = ax.pcolormesh(xe, ye, np.ma.masked_invalid(z.T), cmap=cmap, vmin=lim[0] if lim else None, vmax=lim[1] if lim else None)
        fig.colorbar(m, ax=ax)
        ax.set_title(title, fontsize=9)
        ax.set_xlabel(a.x)
        ax.set_ylabel(a.y)
        tx, lx = ticks(xe[0], xe[-1])
        ty, ly = ticks(ye[0], ye[-1])
        ax.set_xticks(tx, lx)
        ax.set_yticks(ty, ly)
    fig.suptitle("Sweep projection (%s, %s): %d points, %d with a stable halo" % (a.x, a.y, len(s), int((s["has_halo"] > 0).sum())), fontsize=10)
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    fig.savefig(a.out, dpi=140, bbox_inches="tight")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
