"""Gallery of every figure found under data/**/fig/*.png as gallery/index.html (PLAN catalogue, M8).

    python -m viz.gallery --root .. --out ../gallery/index.html
"""
import argparse
import glob
import html
import os


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="..")
    ap.add_argument("--out", default="../gallery/index.html")
    a = ap.parse_args()
    figs = sorted(glob.glob(os.path.join(a.root, "data", "**", "fig", "*.png"), recursive=True))
    outdir = os.path.dirname(os.path.abspath(a.out))
    os.makedirs(outdir, exist_ok=True)
    cards = []
    for f in figs:
        rel = os.path.relpath(os.path.abspath(f), outdir).replace("\\", "/")
        cards.append('<figure><a href="%s"><img src="%s" loading="lazy"></a><figcaption>%s</figcaption></figure>'
                     % (rel, rel, html.escape(os.path.relpath(f, a.root).replace("\\", "/"))))
    page = ("<!doctype html><meta charset='utf-8'><title>Halo simulator gallery</title>"
            "<style>body{font-family:sans-serif;margin:2rem;background:#fafafa}figure{display:inline-block;margin:.6rem;max-width:30rem;vertical-align:top}"
            "img{max-width:100%%;border:1px solid #ccc}figcaption{font-size:.8rem;color:#555}</style>"
            "<h1>Figures (%d)</h1>%s" % (len(figs), "\n".join(cards)))
    open(a.out, "w", encoding="utf-8").write(page)
    print("wrote", a.out, "with", len(figs), "figures")


if __name__ == "__main__":
    main()
