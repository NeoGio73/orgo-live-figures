"""Compute CH3I and CH3MgI for the Section 10.6 live figure -> grignard_data.json"""
import json, sys
from pathlib import Path
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[2] / 'tools'))
from esp_surface import compute, methyl

out = {
    'CH3I': compute('CH3I', methyl('I', 2.14)),
    'CH3MgI': compute('CH3MgI', methyl('Mg', 2.10, extra=[('I', 4.65)])),
}
(here / 'grignard_data.json').write_text(json.dumps(out))
