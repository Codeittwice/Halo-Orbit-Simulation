"""M7 control: scan (qt, L) for the a = Q = 0.5 black hole outside the horizon, count halo minima and E^2 < 1.

    python tools/li_control.py --halo ../build/apps/halo.exe --config ../configs/m7_li_control.json --out ../data/m7/summary.csv
"""
import argparse, csv, json, os, subprocess, tempfile
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--halo", required=True)
    ap.add_argument("--config", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--qmin", type=float, default=-10)
    ap.add_argument("--qmax", type=float, default=10)
    ap.add_argument("--nq", type=int, default=41)
    ap.add_argument("--Lmin", type=float, default=-12)
    ap.add_argument("--Lmax", type=float, default=12)
    ap.add_argument("--nL", type=int, default=25)
    a = ap.parse_args()
    base = json.load(open(a.config))
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    tmp = tempfile.mkdtemp()
    rows, n_runs, n_halo_min, n_halo_E2 = [], 0, 0, 0
    for q in np.linspace(a.qmin, a.qmax, a.nq):
        for L in np.linspace(a.Lmin, a.Lmax, a.nL):
            base["particle"]["qt"], base["particle"]["L"] = float(q), float(L)
            out = os.path.join(tmp, "o.csv")
            base["output"]["csv"] = out
            cp = os.path.join(tmp, "c.json")
            json.dump(base, open(cp, "w"))
            subprocess.run([a.halo, cp], capture_output=True, check=True)
            n_runs += 1
            for r in csv.DictReader(open(out)):
                if float(r["equatorial"]) == 0 and int(float(r["type"])) == 0:
                    n_halo_min += 1
                    e2 = float(r["E2_lt_1"]) == 1
                    n_halo_E2 += e2
                    rows.append([q, L, float(r["r0"]), float(r["theta0"]), float(r["E"]), float(r["E2_lt_1"]),
                                 float(r["E_lt_mu"]), float(r["purely_imaginary"]), float(r["omega_r_t"]), float(r["omega_theta_t"])])
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["qt", "L", "r0", "theta0", "E", "E2_lt_1", "E_lt_mu", "purely_imaginary", "omega_r_t", "omega_theta_t"])
        w.writerows(rows)
    print(f"runs {n_runs}, halo minima {n_halo_min}, with E^2<1: {n_halo_E2}")
    for r in rows[:15]:
        print("  q=%.2f L=%.2f r=%.3f th=%.1fdeg E=%.4f E2<1=%d" % (r[0], r[1], r[2], np.degrees(r[3]), r[4], r[5]))


if __name__ == "__main__":
    main()
