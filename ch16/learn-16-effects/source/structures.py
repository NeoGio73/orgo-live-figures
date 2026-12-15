"""Structures and data for the Chapter 16 page on Sections 16.4–16.5 (RDKit).

1. The monosubstituted benzenes of the textbook's Table 16.2 (orientation of
   nitration), with the table's ortho/meta/para percentages.
2. The compounds of the two worked examples.
3. If ../../directing-effects/source/dir_summary.json exists (written by that
   figure's export.py), the computed protonation energies of each ring site,
   relative to benzene, for the arenium-ion explorer.
Writes structures.json.  Run: python3 structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from common16 import entry

# Table 16.2 (textbook): Y, SMILES of C6H5Y, label, class, ortho, meta, para (%)
T162 = [
    ("NMe3", None, "–N(CH₃)₃⁺", "m", 2, 87, 11),
    ("NO2", "[Nh]c1ccccc1", "–NO₂", "m", 7, 91, 2),
    ("CO2H", "OC(=O)c1ccccc1", "–CO₂H", "m", 22, 76, 2),
    ("CN", "N#Cc1ccccc1", "–CN", "m", 17, 81, 2),
    ("CO2CH3", "COC(=O)c1ccccc1", "–CO₂CH₃", "m", 28, 66, 6),
    ("COCH3", "CC(=O)c1ccccc1", "–COCH₃", "m", 26, 72, 2),
    ("CHO", "O=Cc1ccccc1", "–CHO", "m", 19, 72, 9),
    ("F", "Fc1ccccc1", "–F", "opd", 13, 1, 86),
    ("Cl", "Clc1ccccc1", "–Cl", "opd", 35, 1, 64),
    ("Br", "Brc1ccccc1", "–Br", "opd", 43, 1, 56),
    ("I", "Ic1ccccc1", "–I", "opd", 45, 1, 54),
    ("CH3", "Cc1ccccc1", "–CH₃", "opa", 63, 3, 34),
    ("OH", "Oc1ccccc1", "–OH", "opa", 50, 0, 50),
    ("NHCOCH3", "CC(=O)Nc1ccccc1", "–NHCOCH₃", "opa", 19, 2, 79),
]
OUT = {"t162": []}
for k, smi, lab, cls, o, m, p in T162:
    assert o + m + p == 100, k
    e = {"key": k, "label": lab, "cls": cls, "o": o, "m": m, "p": p}
    if smi:
        x = entry(smi, "C₆H₅" + lab[1:])
        e["svg"], e["formula"] = x["svg"], x["formula"]
    OUT["t162"].append(e)

for k, s, n in [("toluene", "Cc1ccccc1", "toluene"),
                ("otsa", "Cc1ccccc1[Sh]", "o-toluenesulfonic acid"),
                ("ptsa", "Cc1ccc([Sh])cc1", "p-toluenesulfonic acid"),
                ("pmba", "Cc1ccc(cc1)C(=O)O", "p-methylbenzoic acid"),
                ("bmba", "Cc1ccc(cc1Br)C(=O)O", "3-bromo-4-methylbenzoic acid"),
                ("benzaldehyde", "O=Cc1ccccc1", "benzaldehyde"),
                ("chlorobenzene", "Clc1ccccc1", "chlorobenzene"),
                ("phenol", "Oc1ccccc1", "phenol"),
                ("benzene", "c1ccccc1", "benzene")]:
    OUT[k] = entry(s, n)

summ = os.path.join(HERE, "dir_summary.json")   # written by ../../directing-effects/source/export.py
if os.path.exists(summ):
    OUT["computed"] = json.load(open(summ))
    print("computed energies included")
json.dump(OUT, open(os.path.join(HERE, "structures.json"), "w"), ensure_ascii=False)
print(len(OUT["t162"]), "Table 16.2 rows")
