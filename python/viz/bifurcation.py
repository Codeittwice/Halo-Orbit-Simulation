"""Halo family vs L (PLAN 4c 'families', first version): bifurcation of the equatorial minimum.

    python -m viz.bifurcation --dir ../data/m5/lscan --out ../data/m5/fig/bifurcation.png

Input: the L*.csv files written by tools/lscan.py (columns by name). Solid = stable (Hessian positive
definite), dashed = unstable. Shows how the equatorial minimum turns into a saddle at L_crit while a
pair of mirror halo minima (theta0 and pi - theta0) appears; omega_theta -> 0 at the bifurcation.
"""
import argparse, glob, os, re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    fam = {"halo": [], "eq_min": [], "eq_saddle": []}
    for f in glob.glob(os.path.join(a.dir, "L*.csv")):
        L = float(re.search(r"L(-?[0-9.]+)\.csv$", f).group(1))
        d = np.atleast_1d(np.genfromtxt(f, delimiter=",", names=True))
        for r in d:
            if r["equatorial"] == 0 and r["type"] == 0:
                key = "halo"
            elif r["equatorial"] == 1 and r["type"] == 0:
                key = "eq_min"
            elif r["equatorial"] == 1:
                key = "eq_saddle"
            else:
                continue  # off-equator saddles/maxima are not part of this family plot
            fam[key].append((L, r["r0"], np.degrees(r["theta0"]), r["E"], r["omega_r_t"], r["omega_theta_t"]))
    fam = {k: np.array(sorted(v)) for k, v in fam.items() if v}
    fig, ax = plt.subplots(1, 4, figsize=(18, 4.2))
    style = {"halo": ("tab:green", "-", "halo minimum (stable)"), "eq_min": ("tab:blue", "-", "equatorial minimum (stable)"),
             "eq_saddle": ("tab:red", "--", "equatorial saddle (unstable)")}
    for k, v in fam.items():
        c, ls, lab = style[k]
        ax[0].plot(v[:, 0], v[:, 2], ls, color=c, marker="o", ms=3, label=lab)
        ax[1].plot(v[:, 0], v[:, 1], ls, color=c, marker="o", ms=3)
        ax[2].plot(v[:, 0], v[:, 3], ls, color=c, marker="o", ms=3)
        if k != "eq_saddle":
            ax[3].plot(v[:, 0], v[:, 4], ls, color=c, marker="o", ms=3, label=r"$\omega_r$ " + k)
            ax[3].plot(v[:, 0], v[:, 5], ":", color=c, marker="s", ms=3, label=r"$\omega_\theta$ " + k)
    ax[0].set(xlabel="L", ylabel=r"$\theta_0$ [deg]", title="pitchfork at L_crit (pole on top)")
    ax[0].invert_yaxis()
    ax[0].legend(fontsize=7)
    ax[1].set(xlabel="L", ylabel=r"$r_0$ [M]", title="radius")
    ax[2].set(xlabel="L", ylabel="E", title="energy")
    ax[3].set(xlabel="L", ylabel=r"$\omega$ (coordinate time)", title=r"$\omega_\theta \to 0$ at the bifurcation")
    ax[3].legend(fontsize=6)
    for x in ax:
        x.grid(alpha=0.3)
    fig.tight_layout()
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    fig.savefig(a.out, dpi=130)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
