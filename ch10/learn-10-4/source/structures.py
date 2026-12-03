"""Draw the skeletal structures used on the Section 10.4 learning page (RDKit 2026.03.6).

Writes structures.json: {key: svg}. Each SMILES is checked for its formula first.
Run:  python3 structures.py
"""
import json
import re
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

# Products are laid out to match their starting material, so the ring sits the
# same way and students can see where the bromine and the double bond moved.
TEMPLATES = {
        "chx": ("[#6]1~[#6]~[#6]~[#6]~[#6]~[#6]1", ["brchx", "chd"]),
    "mch": ("[#6;!R]~[#6;R]1~[#6]~[#6]~[#6]~[#6]~[#6]1", ["brmch", "brmch2"]),
    "octene": ("[CH3]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]", ["br3oct1ene", "br1oct2ene"]),
}

MOLS = {
    # key: (SMILES, expected formula, name)
    "allylA": ("C=C[CH2]", "C3H5", "allyl radical, form A"),
    "allylB": ("[CH2]C=C", "C3H5", "allyl radical, form B"),
    "nbs": ("O=C1CCC(=O)N1Br", "C4H4BrNO2", "N-bromosuccinimide"),
    "octene": ("CCCCCCC=C", "C8H16", "1-octene"),
    "br3oct1ene": ("CCCCCC(Br)C=C", "C8H15Br", "3-bromo-1-octene"),
    "br1oct2ene": ("BrCC=CCCCCC", "C8H15Br", "1-bromo-2-octene"),
    "dmch": ("CC1(C)CC=CCC1", "C8H14", "4,4-dimethylcyclohexene"),
    "dmchAB": ("CC1(C)CC=CCC1", "C8H14", "4,4-dimethylcyclohexene with its allylic positions labeled A and B"),
    # 4,4-dimethylcyclohexene products are built from the starting material below
    # (same atom numbering), so they can be drawn on its ring; these SMILES are checked
    # against them.
    "pA1": ("CC1(C)CCC=CC1Br", "C8H13Br", "3-bromo-4,4-dimethylcyclohexene"),
    "pA2": ("CC1(C)C=CC(Br)CC1", "C8H13Br", "6-bromo-3,3-dimethylcyclohexene"),
    "pB": ("CC1(C)CC=CC(Br)C1", "C8H13Br", "3-bromo-5,5-dimethylcyclohexene"),
    "pB2": ("CC1(C)CC(Br)C=CC1", "C8H13Br", "3-bromo-5,5-dimethylcyclohexene"),
    "chx": ("[#6]1~[#6]~[#6]~[#6]~[#6]~[#6]1", ["brchx", "chd"]),
    "mch": ("[#6;!R]~[#6;R]1~[#6]~[#6]~[#6]~[#6]~[#6]1", ["brmch", "brmch2"]),
    "octene": ("[CH3]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]~[#6]", ["br3oct1ene", "br1oct2ene"]),
}

MOLS = {
    # key: (SMILES, expected formula, name)
    "allylA": ("C=C[CH2]", "C3H5", "allyl radical, form A"),
    "allylB": ("[CH2]C=C", "C3H5", "allyl radical, form B"),
    "nbs": ("O=C1CCC(=O)N1Br", "C4H4BrNO2", "N-bromosuccinimide"),
    "octene": ("CCCCCCC=C", "C8H16", "1-octene"),
    "br3oct1ene": ("CCCCCC(Br)C=C", "C8H15Br", "3-bromo-1-octene"),
    "br1oct2ene": ("BrCC=CCCCCC", "C8H15Br", "1-bromo-2-octene"),
    "dmch": ("CC1(C)CC=CCC1", "C8H14", "4,4-dimethylcyclohexene"),
    "dmchAB": ("CC1(C)CC=CCC1", "C8H14", "4,4-dimethylcyclohexene with its allylic positions labeled A and B"),
    # The 4,4-dimethylcyclohexene products are written with their atoms in the same
    # order as the starting material (Me, C4, Me, C3, C2, C1, C6, C5, then Br), so each
    # one can be drawn on the starting material's ring.
    "pA1": ("CC1(C)C(Br)C=CCC1", "C8H13Br", "3-bromo-4,4-dimethylcyclohexene"),
    "pA2": ("CC1(C)C=CC(Br)CC1", "C8H13Br", "6-bromo-3,3-dimethylcyclohexene"),
    "pB": ("CC1(C)CC=CC(Br)C1", "C8H13Br", "3-bromo-5,5-dimethylcyclohexene"),
    "pB2": ("CC1(C)CC(Br)C=CC1", "C8H13Br", "3-bromo-5,5-dimethylcyclohexene"),
    "chx": ("C1=CCCCC1", "C6H10", "cyclohexene"),
    "brchx": ("BrC1C=CCCC1", "C6H9Br", "3-bromocyclohexene"),
    "chd": ("C1=CC=CCC1", "C6H8", "1,3-cyclohexadiene"),
    "mch": ("C=C1CCCCC1", "C7H12", "methylenecyclohexane"),
    "brmch": ("BrCC1=CCCCC1", "C7H11Br", "1-(bromomethyl)cyclohexene"),
    "brmch2": ("C=C1CCCCC1Br", "C7H11Br", "2-bromo-1-methylenecyclohexane"),
}

mols = {}
for key, (smi, formula, name) in MOLS.items():
    mol = Chem.MolFromSmiles(smi)
    assert mol is not None, smi
    f = rdMolDescriptors.CalcMolFormula(mol)
    assert f == formula, (key, f, formula)
    rdDepictor.Compute2DCoords(mol)
    mols[key] = mol
from rdkit.Geometry import Point2D
# dmch atoms: 0 Me, 1 C4, 2 Me, 3 C3, 4 C2, 5 C1, 6 C6, 7 C5.
# (Br on, double bond from, double bond to) for each product
BUILD = {"pA1": (3, (5, 4), (5, 4)), "pA2": (5, (5, 4), (4, 3)),
         "pB": (6, (5, 4), (5, 4)), "pB2": (4, (5, 4), (5, 6))}
ref = mols["dmch"].GetConformer()
cmap = {i: Point2D(ref.GetAtomPosition(i).x, ref.GetAtomPosition(i).y) for i in range(8)}
for k, (br_on, old_db, new_db) in BUILD.items():
    rw = Chem.RWMol(Chem.MolFromSmiles(MOLS["dmch"][0]))
    rw.GetBondBetweenAtoms(*old_db).SetBondType(Chem.BondType.SINGLE)
    rw.GetBondBetweenAtoms(*new_db).SetBondType(Chem.BondType.DOUBLE)
    rw.AddBond(br_on, rw.AddAtom(Chem.Atom(35)), Chem.BondType.SINGLE)
    m = rw.GetMol()
    for a in m.GetAtoms():
        a.SetNoImplicit(False); a.SetNumExplicitHs(0)
    Chem.SanitizeMol(m)
    assert Chem.MolToSmiles(m) == Chem.MolToSmiles(mols[k]), k
    rdDepictor.Compute2DCoords(m, coordMap=cmap)
    mols[k] = m
rdDepictor.Compute2DCoords(mols["dmchAB"], coordMap=cmap)
for ref, (smarts, keys) in TEMPLATES.items():
    patt = Chem.MolFromSmarts(smarts)
    for k in keys:
        rdDepictor.GenerateDepictionMatching2DStructure(mols[k], mols[ref], refPatt=patt)

# allylic positions of 4,4-dimethylcyclohexene: atom 3 is C3 (A), atom 6 is C6 (B)
mols["dmchAB"].GetAtomWithIdx(3).SetProp("atomNote", "A")
mols["dmchAB"].GetAtomWithIdx(6).SetProp("atomNote", "B")

out = {}
for key, (smi, formula, name) in MOLS.items():
    mol = mols[key]
    f = rdMolDescriptors.CalcMolFormula(mol)
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    o = d.drawOptions()
    o.fixedBondLength = 28
    o.padding = 0.12
    o.bondLineWidth = 2
    o.useBWAtomPalette()
    o.annotationFontScale = 1.5
    o.annotationColour = (0.8, 0.1, 0.45)
    o.clearBackground = False
    d.DrawMolecule(mol)
    d.FinishDrawing()
    svg = d.GetDrawingText()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", svg)
    # draw in the page's text colour so the structures work in light and dark mode
    svg = svg.replace("#000000", "currentColor")
    svg = svg.replace("<svg ", f'<svg role="img" aria-label="{name}" ', 1)
    out[key] = {"name": name, "svg": svg}
    print(f"{key:11s} {f:10s} {name}")

json.dump(out, open("structures.json", "w"))
