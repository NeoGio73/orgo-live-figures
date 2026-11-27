"""Build ../index.html from the page template and the computed surface data.

Run from this folder:  python3 build.py
"""
from pathlib import Path

here = Path(__file__).resolve().parent
template = (here / "figure.template.html").read_text()
data = (here / "allyl_data.json").read_text()
assert "</script" not in data
(here.parent / "index.html").write_text(template.replace("/*DATA*/", data))
print("wrote", here.parent / "index.html")
