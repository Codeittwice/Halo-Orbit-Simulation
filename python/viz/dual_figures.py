"""Dual-number figures (PLAN 4c-bis, catalogue F; explainer docs/explain/dual.md).

1. graph:  computational graph of one expression with (v, d) at every node.
           Input: JSON from `build/apps/dual_trace` (the numbers come from the C++).
2. fd:     why dual numbers beat finite differences (teaching demo; uses a tiny
           pure-Python mirror of dual.hpp, because the point is the error curve
           over many step sizes, not physics).

    python -m viz.dual_figures graph --json ../data/m2/trace_r.json --out ../docs/explain/fig/dual_graph.png
    python -m viz.dual_figures fd --out ../docs/explain/fig/dual_vs_fd.png
"""
import argparse
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def draw_graph(trace, out):
    nodes = {n["id"]: n for n in trace["nodes"]}
    # Layer = longest path from a leaf; rows spread evenly inside a layer.
    depth = {}
    for nid in sorted(nodes):
        ins = nodes[nid]["inputs"]
        depth[nid] = 0 if not ins else 1 + max(depth[i] for i in ins)
    layers = {}
    for nid, dpt in depth.items():
        layers.setdefault(dpt, []).append(nid)
    pos = {}
    for dpt, ids in layers.items():
        for k, nid in enumerate(sorted(ids)):
            pos[nid] = (dpt, -(k - (len(ids) - 1) / 2.0) * 1.35)

    fig, ax = plt.subplots(figsize=(11, 5.2))
    for nid, node in nodes.items():
        for src in node["inputs"]:
            (x0, y0), (x1, y1) = pos[src], pos[nid]
            # An edge that skips a layer is curved so it does not cross the boxes between.
            # It bends away from the centre line: upper edges arc above, lower edges below.
            skips = depth[nid] - depth[src] > 1
            rad = (-0.3 if y0 > 0 else 0.3) if skips else 0.0
            ax.annotate("", xy=(x1 - 0.2, y1), xytext=(x0 + 0.2, y0),
                        arrowprops=dict(arrowstyle="->", color="0.45", lw=1.2, shrinkA=2,
                                        shrinkB=2, connectionstyle=f"arc3,rad={rad}"))
    colors = {"variable": "#cfe3f7", "constant": "#eeeeee", "mul": "#fde7c4",
              "cos": "#e2f2d3", "add": "#f6cfcf"}
    for nid, node in nodes.items():
        x, y = pos[nid]
        text = f"{node['label']}\nv = {node['v'] + 0.0:.5g}\nd = {node['d'] + 0.0:.5g}"  # +0.0: no "-0"
        ax.text(x, y, text, ha="center", va="center", fontsize=9,
                bbox=dict(boxstyle="round,pad=0.35", fc=colors.get(node["op"], "w"), ec="0.3"))
    ax.set_xlim(-0.6, max(layers) + 0.6)
    ys = [p[1] for p in pos.values()]
    ax.set_ylim(min(ys) - 0.9, max(ys) + 0.9)
    ax.axis("off")
    ax.set_title(
        f"{trace['expression']}   at a={trace['a']}, r={trace['r']}, "
        f"$\\theta$={trace['theta']};   d = derivative w.r.t. {trace['wrt']}\n"
        "each box holds (value v, derivative d); every operation updates both",
        fontsize=10)
    fig.tight_layout()
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)
    print("wrote", out)


class PyDual:
    """Pure-Python mirror of halo::Dual<double> (teaching only)."""

    def __init__(self, v, d=0.0):
        self.v, self.d = v, d

    def __add__(self, o):
        o = o if isinstance(o, PyDual) else PyDual(o)
        return PyDual(self.v + o.v, self.d + o.d)

    def __mul__(self, o):
        o = o if isinstance(o, PyDual) else PyDual(o)
        return PyDual(self.v * o.v, self.d * o.v + self.v * o.d)

    def __truediv__(self, o):
        q = self.v / o.v
        return PyDual(q, (self.d - q * o.d) / o.v)


def dsin(a):
    return PyDual(math.sin(a.v), math.cos(a.v) * a.d)


def dsqrt(a):
    s = math.sqrt(a.v)
    return PyDual(s, a.d / (2 * s))


def draw_fd(out):
    x0 = 1.3

    def f(x):
        return math.sin(x * x) / math.sqrt(1 + x)

    def fdual(x):
        return dsin(x * x) / dsqrt(PyDual(1.0) + x)

    s = math.sqrt(1 + x0)
    exact = (2 * x0 * math.cos(x0 * x0) * s - math.sin(x0 * x0) / (2 * s)) / (1 + x0)
    dual_err = abs(fdual(PyDual(x0, 1.0)).d - exact)
    hs = [10 ** (-e / 4) for e in range(0, 57)]  # 1 .. 1e-14
    fd_err = [abs((f(x0 + h) - f(x0 - h)) / (2 * h) - exact) for h in hs]

    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    ax.loglog(hs, fd_err, "o-", ms=3, label="central finite difference")
    ax.axhline(max(dual_err, 1e-17), color="tab:red", lw=2,
               label=f"dual number (error {dual_err:.1e}, no step size)")
    ax.set_xlabel("step size h")
    ax.set_ylabel(r"|derivative $-$ exact|")
    ax.set_title(r"$f(x)=\sin(x^2)/\sqrt{1+x}$ at $x=1.3$: truncation error (large h)"
                 "\nvs rounding error (small h)", fontsize=10)
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)
    print("wrote", out, f"(best FD error {min(fd_err):.1e}, dual error {dual_err:.1e})")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("graph")
    g.add_argument("--json", required=True)
    g.add_argument("--out", required=True)
    f = sub.add_parser("fd")
    f.add_argument("--out", required=True)
    args = p.parse_args()
    if args.cmd == "graph":
        draw_graph(json.loads(Path(args.json).read_text(encoding="utf-8")), args.out)
    else:
        draw_fd(args.out)


if __name__ == "__main__":
    main()
