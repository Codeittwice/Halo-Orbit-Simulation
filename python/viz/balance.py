"""Force-balance maps (PLAN 4b). Reads CSV columns by name.

  python -m viz.balance A --csv ../data/m6b/balance_A.csv --out ../data/m6b/fig/balance_A.png
  python -m viz.balance B --csv ../data/m6b/balance_B.csv --out ../data/m6b/fig/balance_B.png
A: existence (any solution) and stability (E_eff Hessian positive definite) in the (r0, Q) plane.
B: A_theta(theta, omega) heatmap, zero contour of A_theta, A_r = 0 contour; non-timelike cells blank.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load(path):
    d = np.genfromtxt(path, delimiter=",", names=True)
    return d


def plot_a(csv, out):
    d = load(csv)
    r_u, q_u = np.unique(d["r"]), np.unique(d["Q"])
    exist = np.zeros((len(q_u), len(r_u)))
    stable = np.zeros_like(exist)
    ri = {v: i for i, v in enumerate(r_u)}
    qi = {v: i for i, v in enumerate(q_u)}
    for row in d:
        i, j = qi[row["Q"]], ri[row["r"]]
        if row["nsol"] > 0:
            exist[i, j] = 1
            if row["stable"] == 1:
                stable[i, j] = 1
    code = exist + stable  # 0 none, 1 exists (unstable), 2 stable exists
    fig, ax = plt.subplots(figsize=(7, 5))
    cmap = matplotlib.colors.ListedColormap(["#f2f2f2", "#f0c27b", "#3b7dd8"])
    ax.pcolormesh(r_u, q_u, code, cmap=cmap, vmin=0, vmax=2, shading="nearest")
    ax.set_xlabel("r0")
    ax.set_ylabel("Q")
    ax.set_title("Force balance at fixed theta0: circular orbit exists (orange), stable (blue)")
    ax.title.set_fontsize(9)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print("wrote", out, "cells with a solution:", int(exist.sum()), "stable:", int(stable.sum()))


def plot_b(csv, out):
    d = load(csv)
    th, w = np.unique(d["theta"]), np.unique(d["omega"])
    At = d["A_theta"].reshape(len(th), len(w))
    Ar = d["A_r"].reshape(len(th), len(w))
    fig, ax = plt.subplots(figsize=(7, 5))
    v = np.nanpercentile(np.abs(At), 90)
    m = ax.pcolormesh(w, np.degrees(th), At, cmap="RdBu_r", vmin=-v, vmax=v, shading="nearest")
    ax.contour(w, np.degrees(th), np.ma.masked_invalid(At), levels=[0], colors="k", linewidths=1.2)
    ax.contour(w, np.degrees(th), np.ma.masked_invalid(Ar), levels=[0], colors="g", linewidths=1.2, linestyles="--")
    fig.colorbar(m, label="A_theta")
    ax.set_xlabel("omega = dphi/dt")
    ax.set_ylabel("theta (deg)")
    ax.set_title("A_theta (colour), A_theta=0 (black), A_r=0 (green dashed); crossings = circular orbits", fontsize=9)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["A", "B"])
    ap.add_argument("--csv", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    (plot_a if a.mode == "A" else plot_b)(a.csv, a.out)
