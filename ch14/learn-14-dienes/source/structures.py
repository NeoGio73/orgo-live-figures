"""Structure drawings for the Chapter 14 dienes page (RDKit 2026.03.6).
Writes structures.json: {key: {name, smiles, formula, svg}}.  Run: python3 structures.py
"""
import json, re
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

MOLS = [  # key, SMILES, name
    ("butadiene", "C=CC=C", "1,3-butadiene"),
    ("pentadiene14", "C=CCC=C", "1,4-pentadiene"),
    ("isoprene", "C=CC(C)=C", "isoprene (2-methyl-1,3-butadiene)"),
    ("chloroprene", "C=CC(Cl)=C", "chloroprene (2-chloro-1,3-butadiene)"),
    ("allene", "C=C=C", "allene"),
    ("butene1", "C=CCC", "1-butene"),
    ("cyclohexadiene", "C1=CCCC=C1", "1,3-cyclohexadiene"),
    ("br12", "C=CC(C)Br", "3-bromo-1-butene (1,2 adduct)"),
    ("br14", "C/C=C/CBr", "1-bromo-2-butene (1,4 adduct)"),
    ("dibr12", "C=CC(Br)CBr", "3,4-dibromo-1-butene (1,2 adduct)"),
    ("dibr14", "BrC/C=C/CBr", "1,4-dibromo-2-butene (1,4 adduct)"),
    ("diene", "C1=C(C)C=CCC1", "2-methyl-1,3-cyclohexadiene"),
    ("p12a", "CC1(Cl)C=CCCC1", "3-chloro-3-methylcyclohexene (1,2)"),
    ("p14a", "CC1=CC(Cl)CCC1", "3-chloro-1-methylcyclohexene (1,4)"),
    ("p2", "CC1=CCCCC1Cl", "6-chloro-1-methylcyclohexene (1,2 = 1,4)"),
    ("pentadiene13", "C=C/C=C/C", "1,3-pentadiene"),
]


def svg_of(mol, name):
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    o = d.drawOptions()
    o.fixedBondLength = 34; o.padding = 0.12; o.bondLineWidth = 2; o.minFontSize = 15
    o.useBWAtomPalette(); o.clearBackground = False
    d.DrawMolecule(mol); d.FinishDrawing()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText()).replace("#000000", "currentColor")
    return svg.replace("<svg ", f'<svg role="img" aria-label="{name}" ', 1)


out = {}
for key, smi, name in MOLS:
    m = Chem.MolFromSmiles(smi); assert m is not None, smi
    rdDepictor.Compute2DCoords(m)
    out[key] = {"name": name, "smiles": smi, "formula": rdMolDescriptors.CalcMolFormula(m), "svg": svg_of(m, name)}
    print(f"{key:15s} {out[key]['formula']:8s} {Chem.MolToSmiles(m)}")
# the three HCl products of Worked Example 14.1 are isomers of C7H11Cl and all different
assert len({Chem.MolToSmiles(Chem.MolFromSmiles(out[k]['smiles'])) for k in ("p12a", "p14a", "p2")}) == 3
assert {out[k]['formula'] for k in ("p12a", "p14a", "p2")} == {"C7H11Cl"}
json.dump(out, open("structures.json", "w"))
