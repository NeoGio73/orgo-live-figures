"""Draw the structures used on the Chapter 12 IR page
(RDKit 2026.03.6). Fragment ions are not drawn: the page names them by formula.

A highlighted bond marks the bond that breaks in a worked example.
Writes structures.json: {key: {name, svg}}. Each SMILES is checked for its formula first.
Run:  python3 structures.py
"""
import json
import re
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, rdDepictor, Descriptors
from rdkit.Chem.Draw import rdMolDraw2D

MOLS = {
    "acetone": ("CC(C)=O", "C3H6O", 58, "acetone"),
    "allylalc": ("C=CCO", "C3H6O", 58, "2-propen-1-ol"),
}
CUTS = {}

NOMINAL = {"C": 12, "H": 1, "N": 14, "O": 16, "Cl": 35, "Br": 79}


def nominal(mol):
    m = Chem.AddHs(mol)
    return sum(NOMINAL[a.GetSymbol()] for a in m.GetAtoms())


def draw(mol, name, bond=None):
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    o = d.drawOptions()
    o.fixedBondLength = 28
    o.padding = 0.12
    o.bondLineWidth = 2
    o.useBWAtomPalette()
    o.clearBackground = False
    o.minFontSize = 14
    if bond:
        b = mol.GetBondBetweenAtoms(*bond).GetIdx()
        o.highlightBondWidthMultiplier = 14
        d.DrawMolecule(mol, highlightAtoms=[], highlightBonds=[b],
                       highlightBondColors={b: (0.85, 0.35, 0.65)})
    else:
        d.DrawMolecule(mol)
    d.FinishDrawing()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText())
    svg = svg.replace("#000000", "currentColor")
    return svg.replace("<svg ", f'<svg role="img" aria-label="{name}" ', 1)


mols, out = {}, {}
for key, (smi, formula, nom, name) in MOLS.items():
    mol = Chem.MolFromSmiles(smi)
    assert mol is not None, smi
    f = rdMolDescriptors.CalcMolFormula(mol)
    assert f == formula, (key, f, formula)
    assert nominal(mol) == nom, (key, nominal(mol), nom)
    rdDepictor.Compute2DCoords(mol)
    mols[key] = mol
    out[key] = {"name": name, "svg": draw(mol, name)}
    print(f"{key:14s} {f:8s} M={nom:4d} exact {Descriptors.ExactMolWt(mol):.4f}  {name}")

for key, (src, bond, name) in CUTS.items():
    mol = mols[src]
    a, b = (mol.GetAtomWithIdx(i).GetSymbol() for i in bond)
    assert mol.GetBondBetweenAtoms(*bond) is not None, key
    out[key] = {"name": MOLS[src][3], "svg": draw(mol, name, bond)}
    print(f"{key:14s} marked bond {bond} ({a}-{b})")

json.dump(out, open("structures.json", "w"))
