"""Draw the neutral parent structures used on the Chapter 12 mass spectrometry page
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
    # key: (SMILES, expected formula, expected nominal mass, name)
    "propane": ("CCC", "C3H8", 44, "propane"),
    "hexane": ("CCCCCC", "C6H14", 86, "hexane"),
    "neopentane": ("CC(C)(C)C", "C5H12", 72, "2,2-dimethylpropane"),
    "mch": ("CC1CCCCC1", "C7H14", 98, "methylcyclohexane"),
    "ecp": ("CCC1CCCC1", "C7H14", 98, "ethylcyclopentane"),
    "chloroethane": ("CCCl", "C2H5Cl", 64, "chloroethane"),
    "bromohexane": ("CCCCCCBr", "C6H13Br", 164, "1-bromohexane"),
    "butyrophenone": ("CCCC(=O)c1ccccc1", "C10H12O", 148, "butyrophenone"),
    "alcohol": ("CC(C)C(O)CC", "C6H14O", 102, "2-methyl-3-pentanol"),
    "tea": ("CCN(CC)CC", "C6H15N", 101, "triethylamine"),
}
# (key, atoms of the bond to mark) for worked examples; the key gets a "_cut" twin
CUTS = {
    "mch_cut": ("mch", (0, 1), "methylcyclohexane: the bond to the methyl group"),
    "ecp_cut": ("ecp", (1, 2), "ethylcyclopentane: the bond to the ethyl group"),
    "alcohol_cutA": ("alcohol", (1, 3), "2-methyl-3-pentanol: the bond to the isopropyl group"),
    "alcohol_cutB": ("alcohol", (3, 5), "2-methyl-3-pentanol: the bond to the ethyl group"),
    "butyrophenone_cut": ("butyrophenone", (2, 3), "butyrophenone: the bond between the carbonyl carbon and the propyl group"),
}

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
