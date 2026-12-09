"""Inline core.js into template.html -> app/halo_explorer.html (one standalone file)."""
import pathlib
d = pathlib.Path(__file__).parent
core = (d / "core.js").read_text(encoding="utf-8").replace("if (typeof module", "if (false && typeof module")
(d / "halo_explorer.html").write_text((d / "template.html").read_text(encoding="utf-8").replace("/*CORE*/", core), encoding="utf-8")
print("wrote", d / "halo_explorer.html")
