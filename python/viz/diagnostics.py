"""Catalogue C (PLAN 4c-bis): metric diagnostics on the meridional plane (rho, z).

Input: CSV from `inspect grid` (read by column name) and its .json sidecar
(for a). Panels: Sigma, Delta, g_tt (ergoregion where g_tt > 0, boundary drawn)
and g_phiphi (negative = closed timelike curves, which for Q != 0 appear near the
ring even at r > 0, where 2 M r < Q^2). The ring singularity (r = 0, theta = pi/2) sits at rho = a, z = 0.

    python -m viz.diagnostics --csv data/m1/grid.csv --out data/m1/fig/diagnostics.png
"""
import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import SymLogNorm


def load(csv_path):
    table = np.genfromtxt(csv_path, delimiter=",", names=True)
    side = json.loads(Path(str(csv_path) + ".json").read_text())
    nr, nth = side["grid"]["Nr"], side["grid"]["Ntheta"]
    cols = {name: table[name].reshape(nr, nth) for name in side["columns"]}
    cfg = side["config"]["spacetime"]
    a = cfg["a"] if "a" in cfg else np.sqrt(cfg.get("a2", 0.0))
    return cols, a, side


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--csv", required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args()

    c, a, side = load(args.csv)
    r, th = c["r"], c["theta"]
    rho = np.sqrt(r**2 + a**2) * np.sin(th)  # Cartesian-like cylindrical radius
    z = r * np.cos(th)

    panels = [
        ("Sigma", r"$\Sigma$", "viridis", False),
        ("Delta", r"$\Delta$", "viridis", False),
        ("g_tt", r"$g_{tt}$  (red: $g_{tt}>0$, ergoregion)", "RdBu_r", True),
        ("g_phiphi", r"$g_{\phi\phi}$  (blue: $g_{\phi\phi}<0$, closed timelike curves)",
         "RdBu_r", True),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(17, 5), sharey=True)
    for ax, (key, title, cmap, centred) in zip(axes, panels):
        f = c[key]
        # (rho, z) is a curvilinear grid, so use gouraud shading (no cell-edge guessing).
        if centred:
            vmax = np.nanmax(np.abs(f))
            norm = SymLogNorm(linthresh=0.1, vmin=-vmax, vmax=vmax, base=10)
            mesh = ax.pcolormesh(rho, z, f, cmap=cmap, norm=norm, shading="gouraud")
            ax.contour(rho, z, f, levels=[0.0], colors="k", linewidths=1.5)
        else:
            mesh = ax.pcolormesh(rho, z, f, cmap=cmap, shading="gouraud")
        fig.colorbar(mesh, ax=ax, shrink=0.8)
        ax.plot([a], [0.0], "ko", ms=5)  # ring singularity
        ax.set_aspect("equal")
        ax.set_xlabel(r"$\rho=\sqrt{r^2+a^2}\sin\theta\ [M]$")
        ax.set_title(title)
    axes[0].set_ylabel(r"$z=r\cos\theta\ [M]$")
    cfg = side["config"]["spacetime"]
    fig.suptitle(f"{side['model']}  {json.dumps({k: v for k, v in cfg.items() if k != 'type'})}"
                 "   (black dot: ring singularity; black curve: zero level)",
                 y=0.01, va="bottom", fontsize=11)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)
    print("wrote", out)


if __name__ == "__main__":
    main()
