"""Compute the four halomethanes for the Section 10.1 live figure -> halomethanes_data.json"""
import json, sys
from pathlib import Path
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[2] / 'tools'))
from esp_surface import compute, methyl

out = {}
for x, d in [('F', 1.39), ('Cl', 1.78), ('Br', 1.94), ('I', 2.14)]:
    out[x] = compute('CH3' + x, methyl(x, d))
(here / 'halomethanes_data.json').write_text(json.dumps(out))
