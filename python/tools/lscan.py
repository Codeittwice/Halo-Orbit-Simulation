"""Diagnostic: scan L at fixed (a2, Q2, qt) with build/apps/halo.exe and tabulate the stationary points.

    python tools/lscan.py --halo ../build/apps/halo.exe --config ../configs/kovar_fig4b_literal.json \
        --Ls 0.1 0.5 1.0 --out-dir ../data/m5/lscan
"""
import argparse, csv, json, os, subprocess

TYPE = {0: "min", 1: "max", 2: "saddle", 3: "degenerate"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--halo", required=True)
    ap.add_argument("--config", required=True)
    ap.add_argument("--Ls", type=float, nargs="+", required=True)
    ap.add_argument("--qt", type=float, default=None)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    base = json.load(open(a.config))
    if a.qt is not None:
        base["particle"]["qt"] = a.qt
    os.makedirs(a.out_dir, exist_ok=True)
    print(f"qt = {base['particle']['qt']}")
    for L in a.Ls:
        base["particle"]["L"] = L
        base["output"]["csv"] = os.path.join(a.out_dir, f"L{L}.csv")
        cp = os.path.join(a.out_dir, "c.json")
        json.dump(base, open(cp, "w"))
        subprocess.run([a.halo, cp], capture_output=True, check=True)
        rows = list(csv.DictReader(open(base["output"]["csv"])))
        parts = []
        for r in rows:
            tag = "eq" if float(r["equatorial"]) == 1 else "HALO"
            parts.append(f"{TYPE[int(float(r['type']))]}/{tag} r={float(r['r0']):.4f} th={float(r['theta0']) * 57.29578:.1f}deg "
                         f"E={float(r['E']):.4f} stableJ={r['purely_imaginary'][0]} wr={float(r['omega_r_t']):.4f} wth={float(r['omega_theta_t']):.4f} res={float(r['residual_max']):.0e}")
        print(f"L={L:5.2f}: " + (" || ".join(parts) if parts else "no stationary points"))


if __name__ == "__main__":
    main()
