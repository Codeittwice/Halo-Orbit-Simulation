"""Spacetime diagrams (catalogue E, M4): light cones, frame dragging, embedding diagram.

    python -m viz.spacetime --csv ../data/m4/grid_bh.csv --out ../data/m4/fig/spacetime_bh.png

Input: CSV from `inspect grid` with an ODD number of theta points (so theta = pi/2 is a grid
line). All metric components come from the C++ metric (no second implementation here).
  A: light cones in the (r, t) plane at fixed phi; the cone half-slope is dr/dt = +-sqrt(-g_tt/g_rr),
     valid only outside the ergoregion (g_tt < 0); inside it no static observer exists.
  B: frame-dragging: the angular velocity omega = -g_tphi/g_phiphi of ZAMOs and the two null
     angular velocities Omega_pm (dr = 0), which bound every timelike dphi/dt at that radius.
  C: embedding of the t = const equatorial slice: rho = sqrt(g_phiphi), dz/dr = sqrt(g_rr - rho'^2);
     drawn only where the root is real.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def equatorial(path):
    d = np.genfromtxt(path, delimiter=",", names=True)
    th = np.unique(d["theta"])
    t_eq = th[np.argmin(np.abs(th - np.pi / 2))]
    m = d["theta"] == t_eq
    return {k: d[k][m] for k in d.dtype.names}, t_eq


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    e, t_eq = equatorial(a.csv)
    r, gtt, gtp, grr, gpp = e["r"], e["g_tt"], e["g_tphi"], e["g_rr"], e["g_phiphi"]

    fig = plt.figure(figsize=(17, 5.2))
    ax = fig.add_subplot(1, 3, 1)
    sel = np.linspace(0, len(r) - 1, 14).astype(int)
    for i in sel:
        if gtt[i] < 0 and grr[i] > 0:
            s = np.sqrt(-gtt[i] / grr[i])  # dr/dt of the null rays; dt per unit dr = 1/s
            ax.plot([r[i] - 0.3, r[i], r[i] + 0.3], [0.3 / s, 0, 0.3 / s], color="tab:blue", lw=1.1)
        else:
            ax.plot(r[i], 0, "x", color="tab:red")  # ergoregion: no static observer, no cone at fixed phi
    erg = np.where(np.diff(np.sign(gtt)) != 0)[0]
    for k in erg:
        ax.axvline(r[k], color="tab:red", ls="--", lw=1, label="ergosurface (g_tt = 0)")
    ax.set(xlabel="r [M]", ylabel="t (future up, rays dt = dr / s)", title="A: light cones, equatorial plane, fixed phi")
    ax.set_ylim(-0.1, 3.5)
    h, l = ax.get_legend_handles_labels()
    if l:
        ax.legend(dict(zip(l, h)).values(), dict(zip(l, h)).keys(), fontsize=8)

    ax = fig.add_subplot(1, 3, 2)
    disc = gtp**2 - gtt * gpp
    om = -gtp / gpp
    good = (disc >= 0) & (gpp != 0)
    op, omn = np.full_like(r, np.nan), np.full_like(r, np.nan)
    op[good] = (-gtp[good] + np.sqrt(disc[good])) / gpp[good]
    omn[good] = (-gtp[good] - np.sqrt(disc[good])) / gpp[good]
    ax.plot(r, om, "k", label=r"$\omega=-g_{t\phi}/g_{\phi\phi}$ (ZAMO)")
    ax.plot(r, op, "tab:blue", label=r"$\Omega_+$ (null, co-rotating)")
    ax.plot(r, omn, "tab:orange", label=r"$\Omega_-$ (null, counter-rot.)")
    ax.axhline(0, color="gray", lw=0.5)
    ax.set(xlabel="r [M]", ylabel=r"$d\phi/dt$", title="B: frame dragging: the cone tilts with omega")
    ax.set_ylim(-1.5, 1.5)
    ax.legend(fontsize=8)

    ax = fig.add_subplot(1, 3, 3, projection="3d")
    rho = np.sqrt(np.maximum(gpp, 0))
    drho = np.gradient(rho, r)
    arg = grr - drho**2
    ok = (arg > 0) & (gpp > 0)
    z = np.cumsum(np.where(ok, np.sqrt(np.where(ok, arg, 0)), 0) * np.gradient(r))
    z = z - z[ok][-1] if ok.any() else z
    phi = np.linspace(0, 2 * np.pi, 80)
    R, P = np.meshgrid(rho[ok], phi)
    Z = np.tile(z[ok], (len(phi), 1))
    ax.plot_surface(R * np.cos(P), R * np.sin(P), Z, cmap="viridis", alpha=0.85, linewidth=0)
    ax.set(title="C: embedding of the equatorial slice (t = const)", xlabel="x", ylabel="y", zlabel="z")
    fig.tight_layout()
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    fig.savefig(a.out, dpi=130)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
