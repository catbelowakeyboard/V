#!/usr/bin/env python3
"""Inline the files in src/ into a single self-contained vortexlab.html (written to the repo root)."""
from pathlib import Path
src = Path(__file__).resolve().parent
root = src.parent
html = (src / "template.html").read_text()
for tag, name in [("/*__STYLE__*/", "style.css"), ("/*__CORE__*/", "core.js"), ("/*__PARAMS__*/", "params.js"), ("/*__UI__*/", "ui.js")]:
    html = html.replace(tag, (src / name).read_text())
(root / "vortexlab.html").write_text(html)
print("wrote", root / "vortexlab.html", len(html), "bytes")
