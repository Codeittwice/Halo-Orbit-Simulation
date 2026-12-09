"""Diagnostic scan (not a pipeline stage): run build/apps/halo.exe over a (qt, L) grid at fixed a2, Q2
and report where an OFF-EQUATOR MINIMUM (a halo) exists. Used for the PLAN section 8 convention question.

    python tools/qscan.py --halo ../build/apps/halo.exe --a2 0.6 --Q2 0.95 --out ../data/m5/qscan_fig4b.json
"""
import argparse, json, os, subprocess, tempfile, itertools
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--halo", required=True)
    ap.add_argument("--a2", type=float, required=True)
    ap.add_argument("--Q2", type=float, required=True)
    ap.add_argument("--qmin", type=float, default=-20)
    ap.add_argument("--qmax", type=float, default=20)
    ap.add_argument("--nq", type=int, default=41)
    ap.add_argument("--Ls", type=float, nargs="+", default=[0.2, 0.5, 1.0, 2.0, 3.0, 5.0, -0.5, -1.0, -2.0])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    results, nhalo_min = [], 0
    with tempfile.TemporaryDirectory() as d:
        for q, L in itertools.product(np.linspace(a.qmin, a.qmax, a.nq), a.Ls):
            cfg = {"spacetime": {"type": "kerr_newman", "M": 1.0, "a2": a.a2, "Q2": a.Q2, "convention": "internal"},
                   "field": {"type": "kn_charge"}, "particle": {"qt": float(q), "L": float(L), "mu": 1.0},
                   "search": {"r_min": 0.05, "r_max": 20.0, "Nr": 120, "theta_min": 0.05, "Ntheta": 60},
                   "output": {"csv": os.path.join(d, "o.csv")}}
            cp = os.path.join(d, "c.json")
            json.dump(cfg, open(cp, "w"))
            subprocess.run([a.halo, cp], capture_output=True, check=True)
            side = json.load(open(os.path.join(d, "o.csv.json")))
            c = side["counts"]
            rec = {"qt": float(q), "L": float(L), "points": side["stationary_points"], "counts": c}
            results.append(rec)
            nhalo_min += c["halo_minima"] > 0
    summary = {"a2": a.a2, "Q2": a.Q2, "runs": len(results), "runs_with_halo_minimum": int(nhalo_min), "results": results}
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    json.dump(summary, open(a.out, "w"), indent=1)
    print(f"a2={a.a2} Q2={a.Q2}: {len(results)} runs, {nhalo_min} with an off-equator minimum")
    sad = sum(1 for r in results if r["counts"]["saddle"] > 0)
    print(f"runs with any saddle (incl. equatorial): {sad}")


if __name__ == "__main__":
    main()
