#!/usr/bin/env python3
"""Inline src/ into a single self-contained vortexlab.html."""
from pathlib import Path
root = Path(__file__).parent
src = root / "src"
html = (src / "template.html").read_text()
for tag, name in [("/*__STYLE__*/", "style.css"), ("/*__CORE__*/", "core.js"), ("/*__PARAMS__*/", "params.js"), ("/*__UI__*/", "ui.js")]:
    html = html.replace(tag, (src / name).read_text())
(root / "vortexlab.html").write_text(html)
print("wrote vortexlab.html", len(html), "bytes")
