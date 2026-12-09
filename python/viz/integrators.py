"""Integrator comparison (viz F): energy drift, DOPRI step size, Poincare section.

    python -m viz.integrators --dopri ../data/m3/dopri5.csv --gl ../data/m3/gl_h2.csv \
        --rk4 ../data/m3/rk4_h2.csv --poincare ../data/m3/poincare.csv --out ../data/m3/fig/integrators.png

CSV columns are read BY NAME (schema_version 1, see the .csv.json sidecars).
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load(path):
    return np.genfromtxt(path, delimiter=",", names=True)


def poincare_points(d):
    """Crossings of the equatorial plane theta = pi/2 going toward larger theta (p_theta > 0)."""
    th, r, pr, pth = d["theta"] - np.pi / 2, d["r"], d["p_r"], d["p_theta"]
    idx = np.where((th[:-1] < 0) & (th[1:] >= 0))[0]
    f = -th[idx] / (th[idx + 1] - th[idx])  # linear interpolation fraction
    return r[idx] + f * (r[idx + 1] - r[idx]), pr[idx] + f * (pr[idx + 1] - pr[idx])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dopri", required=True)
    ap.add_argument("--gl", required=True)
    ap.add_argument("--rk4", required=True)
    ap.add_argument("--poincare", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    dp, gl, rk, pc = load(a.dopri), load(a.gl), load(a.rk4), load(a.poincare)

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    floor = 1e-17  # plot floor so exact zeros show on a log axis
    for d, name, c in [(rk, "RK4 (h=2)", "tab:red"), (gl, "Gauss-Legendre (h=2)", "tab:blue"),
                       (dp, "DOPRI5 (rtol 1e-12)", "tab:green")]:
        ax[0].semilogy(d["lambda"], np.maximum(d["dH"], floor), label=name, color=c, lw=1)
    ax[0].set(xlabel=r"affine time $\lambda$", ylabel=r"$|H-H_0|$ / max(1,|H_0|)",
              title="Energy drift: RK4 grows, GL bounded")
    ax[0].legend(fontsize=8)

    m = dp["h"] > 0
    ax[1].semilogy(dp["lambda"][m], dp["h"][m], color="tab:green", lw=0.8)
    ax[1].set(xlabel=r"$\lambda$", ylabel="accepted step h",
              title="DOPRI5 step: small at periapsis, large at apoapsis")

    r, pr = poincare_points(pc)
    ax[2].plot(r, pr, ".", ms=3)
    ax[2].set(xlabel="r", ylabel=r"$p_r$", title=f"Poincare section, equator crossings ({len(r)} points)")
    for x in ax:
        x.grid(alpha=0.3)
    fig.tight_layout()
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    fig.savefig(a.out, dpi=130)
    print("wrote", a.out)


if __name__ == "__main__":
    main()

