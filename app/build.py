"""Inline core.js and the gallery figures into template.html -> app/halo_explorer.html (one standalone file)."""
import base64, json, pathlib
d = pathlib.Path(__file__).parent
root = d.parent
CAPTIONS = [
 ("data/m1/fig/matrices_bh.png", "The metric as numbers (black hole)", "The 'ruler' of curved space at one point, shown as a table of colours: the metric g, its inverse, and their product (which must be the identity, a clean diagonal). The clean diagonal is the check that the formulas are right."),
 ("data/m1/fig/matrices_naked.png", "The metric as numbers (naked singularity)", "Same check for the case with no horizon (too much spin/charge for a black hole). Again the product is the identity."),
 ("data/m1/fig/diagnostics_bh.png", "Where space is special (black hole)", "Maps of three quantities of the spacetime: where space is dragged around so hard that nothing can stand still (the ergoregion), the horizon function, and the size function. They show the shape of the object around which the particle moves."),
 ("data/m1/fig/diagnostics_naked.png", "Where space is special (naked singularity)", "Same maps without a horizon: the region near the centre is reachable from outside, which is where the unusual halo orbits live."),
 ("data/m1/fig/diagnostics_naked_zoom.png", "Zoom near the centre (naked singularity)", "A close-up of the previous map near the ring-shaped singularity."),
 ("data/m3/fig/integrators.png", "How accurate is the orbit calculator?", "We follow a particle for a very long time with three methods. The vertical axis is the error in a quantity that must stay constant. The best method keeps it at about 1e-13, i.e. the numbers can be trusted."),
 ("data/m4/fig/potential_kerr.png", "Energy landscape, no charge (Kerr)", "The colour picture from the explorer's first tab, for a spinning object without charge. Valleys are circular orbits; here they are all in the equator plane."),
 ("data/m4/fig/potential_charged.png", "Energy landscape with charge", "Same, with a charged particle and charged object. The shape of the valleys changes, and off-plane valleys can appear."),
 ("data/m4/fig/spacetime_bh.png", "Pictures of the black-hole spacetime", "Schematic diagrams of how the black hole bends light and space, used to check the geometry before trusting the orbit calculations."),
 ("data/m5/fig/potential_L05.png", "The halo orbits (main result)", "Energy landscape for a=sqrt(0.6), Q=sqrt(0.95), q=-5, L=0.5 with the found orbits marked. The green dots away from the equator are the stable halo orbits."),
 ("data/m5/fig/bifurcation.png", "Why halos appear: the pitchfork", "As L decreases, the flat orbit in the equator plane becomes unstable near L=0.94 and two halo orbits split off above and below. This is the same plot as the 'L scan' tab."),
 ("data/m6b/fig/balance_A.png", "Second method: where can an orbit sit?", "Instead of fixing L first we ask, at each position and charge, whether a circular orbit exists at all (orange) and whether it is stable (blue). It agrees with the first method."),
 ("data/m6b/fig/balance_B.png", "Second method: force balance on a grid", "The sideways force on the particle for different angles and speeds. Where the black and green lines cross, the forces cancel: a circular orbit."),
 ("data/m8/fig/regions_a_Q.png", "Big scan: where do halos exist? (spin vs charge)", "100,000 parameter combinations were tried. Left: fraction with a stable halo; middle: lowest energy found; right: fraction of halos that are not bound. Axes: spin a and object charge Q."),
 ("data/m8/fig/regions_qt_a.png", "Big scan: particle charge vs spin", "Same scan viewed against the particle's charge-to-mass q and the spin a."),
 ("data/m8/fig/regions_qt_Q.png", "Big scan: particle charge vs object charge", "Same scan viewed against the particle's charge-to-mass q and the object charge Q."),
]
gal = []
for rel, title, text in CAPTIONS:
    f = root / rel
    if f.exists():
        gal.append({"src": "data:image/png;base64," + base64.b64encode(f.read_bytes()).decode(), "title": title, "text": text})
core = (d / "core.js").read_text(encoding="utf-8").replace("if (typeof module", "if (false && typeof module")
html = (d / "template.html").read_text(encoding="utf-8").replace("/*CORE*/", core).replace("/*GALLERY*/[]", json.dumps(gal))
(d / "halo_explorer.html").write_text(html, encoding="utf-8")
print("wrote", d / "halo_explorer.html", len(html) // 1024, "KB,", len(gal), "figures")
