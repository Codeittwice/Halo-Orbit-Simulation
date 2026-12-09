"""E_eff map (PLAN 4c, M4 first version): contours in the meridional plane (rho, z).

    python -m viz.potential --csv ../data/m4/potential_kerr.csv --out ../data/m4/fig/potential_kerr.png

Input: CSV from `potential_map` (columns by name). Forbidden cells (D < 0) are shaded grey.
Grid minima (green dots) and maxima (red triangles) are only a first look; the halo finder
(M5) will mark the exact stationary points. The ring (r=0) sits at rho = a, z = 0.
"""
import argparse
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load_grid(path):
    d = np.genfromtxt(path, delimiter=",", names=True)
    meta = json.load(open(path + ".json"))
    nr = len(np.unique(d["r"]))
    nt = len(d) // nr
    if nr * nt != len(d) or d["r"][0] != d["r"][1]:
        raise ValueError("expected a full grid with r as the slow index (as written by potential_map)")
    shape = (nr, nt)
    return {k: d[k].reshape(shape) for k in d.dtype.names}, meta


def grid_extrema(E, mirror_last_column):
    """Interior strict local minima / maxima on the (r, theta) grid (NaN cells excluded).
    If the last theta column is the equator (theta_max = pi/2) it is mirrored (E_eff is symmetric)."""
    mins, maxs = [], []
    if mirror_last_column:
        E = np.hstack([E, E[:, -2:-1]])
    else:
        E = np.hstack([E, np.full((E.shape[0], 1), np.nan)])
    for i in range(1, E.shape[0] - 1):
        for j in range(1, E.shape[1] - 1):
            nb = E[i - 1:i + 2, j - 1:j + 2].copy()
            c = nb[1, 1]
            if np.isnan(nb).any():
                continue
            nb[1, 1] = np.nan
            if c < np.nanmin(nb):
                mins.append((i, j))
            elif c > np.nanmax(nb):
                maxs.append((i, j))
    return mins, maxs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--halo-csv", help="output of apps/halo: mark exact stationary points (min o, saddle x, max ^)")
    ap.add_argument("--raw", action="store_true", help="plot in (r, theta) instead of (rho, z)")
    a = ap.parse_args()
    g, meta = load_grid(a.csv)
    cfg = meta["config"]
    spin = cfg["spacetime"].get("a", float(np.sqrt(cfg["spacetime"].get("a2", 0.0))))
    E = g["E_eff"]
    X, Y = (g["r"], g["theta"]) if a.raw else (g["rho"], g["z"])

    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    forb = np.where(g["forbidden"] > 0.5, 1.0, np.nan)
    if np.isfinite(forb).any():
        ax.pcolormesh(X, Y, forb, cmap="Greys", vmin=0, vmax=2, shading="auto", alpha=0.6)
    lo, hi = np.nanmin(E), np.nanpercentile(E, 90)
    cs = ax.contourf(X, Y, np.ma.masked_invalid(E), levels=np.linspace(lo, hi, 28), cmap="viridis", extend="max")
    ax.contour(X, Y, np.ma.masked_invalid(E), levels=np.linspace(lo, hi, 28), colors="k", linewidths=0.25)
    fig.colorbar(cs, label=r"$E_\mathrm{eff}$")
    mins, maxs = grid_extrema(E, abs(g["theta"].max() - np.pi / 2) < 1e-9)
    ax.plot([X[i, j] for i, j in mins], [Y[i, j] for i, j in mins], "o", color="lime", mec="k", label="grid minimum")
    ax.plot([X[i, j] for i, j in maxs], [Y[i, j] for i, j in maxs], "^", color="red", mec="k", label="grid maximum")
    if not a.raw:
        ax.plot([spin], [0], "k*", ms=11, label=f"ring (a={spin:.3g})")
        ax.set_xlabel(r"$\rho=\sqrt{r^2+a^2}\sin\theta$  [M]")
        ax.set_ylabel(r"$z=r\cos\theta$  [M]")
        ax.set_aspect("equal")
    else:
        ax.set_xlabel("r [M]")
        ax.set_ylabel(r"$\theta$")
        ax.invert_yaxis()
    if a.halo_csv:
        h = np.genfromtxt(a.halo_csv, delimiter=",", names=True)
        h = np.atleast_1d(h)
        if h.dtype.names is None or h.size == 0:  # header-only CSV: no stationary points
            h = np.zeros(0, dtype=[("type", float), ("r0", float), ("theta0", float)])
        mk = {0: ("o", "gold", "min (finder)"), 1: ("^", "red", "max (finder)"), 2: ("X", "white", "saddle (finder)")}
        for code, (m, c, lab) in mk.items():
            sel = h["type"] == code
            if not sel.any():
                continue
            rr, tt = h["r0"][sel], h["theta0"][sel]
            xs, ys = (rr, tt) if a.raw else (np.sqrt(rr**2 + spin**2) * np.sin(tt), rr * np.cos(tt))
            ax.plot(xs, ys, m, color=c, mec="k", ms=10, label=lab, zorder=5)
    p = cfg["particle"]
    ax.set_title(rf"$E_\mathrm{{eff}}$: a={spin:.3g}, q̃={p['qt']}, L={p['L']}  (forbidden: {meta['forbidden_cells']} cells)")
    ax.legend(loc="upper right", fontsize=8)
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    fig.tight_layout()
    fig.savefig(a.out, dpi=130)
    print("wrote", a.out, f"| grid minima {len(mins)}, maxima {len(maxs)}")


if __name__ == "__main__":
    main()
