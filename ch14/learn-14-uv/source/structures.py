"""Structures for the Chapter 14 UV page (RDKit 2026.03.6).
Table 14.2 compounds, Problem 14-15-style compounds (conjugated or not, checked by
a SMARTS search for C=C conjugated with C=C, C=O or an aromatic ring), and
11-cis- and all-trans-retinal with their double-bond geometry checked (CIP).
Writes structures.json.  Run: python3 structures.py
"""
import json, re
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, rdDepictor, rdCIPLabeler
from rdkit.Chem.Draw import rdMolDraw2D

TABLE = [  # key, SMILES, name, lambda max (nm, Table 14.2 / Section 14.7-14.8)
    ("butadiene", "C=CC=C", "1,3-butadiene", 217),
    ("isoprene", "C=CC(C)=C", "2-methyl-1,3-butadiene", 220),
    ("chd13", "C1=CCCC=C1", "1,3-cyclohexadiene", 256),
    ("hexatriene", "C=C/C=C/C=C", "1,3,5-hexatriene", 258),
    ("octatetraene", "C=C/C=C/C=C/C=C", "1,3,5,7-octatetraene", 290),
    ("butenone", "C=CC(C)=O", "3-buten-2-one", 219),
    ("benzene", "c1ccccc1", "benzene", 254),
]
WINDOW = [  # key, SMILES, name  (absorbs in 200-400 nm if it has a conjugated pi system)
    ("chd14", "C1=CCC=CC1", "1,4-cyclohexadiene"),
    ("chd13", "C1=CCCC=C1", "1,3-cyclohexadiene"),
    ("aspirin", "CC(=O)Oc1ccccc1C(=O)O", "aspirin"),
    ("indole", "c1ccc2[nH]ccc2c1", "indole"),
    ("cyclohexene", "C1=CCCCC1", "cyclohexene"),
    ("pentadiene14", "C=CCC=C", "1,4-pentadiene"),
    ("ethylene", "C=C", "ethylene"),
    ("butadiene", "C=CC=C", "1,3-butadiene"),
    ("butenone", "C=CC(C)=O", "3-buten-2-one"),
    ("benzene", "c1ccccc1", "benzene"),
    ("cyclohexanol", "OC1CCCCC1", "cyclohexanol"),
    ("hexatriene", "C=C/C=C/C=C", "1,3,5-hexatriene"),
]
CONJ = Chem.MolFromSmarts("[$([#6]=[#6]-[#6]=[#6,#8]),$(a)]")


def svg_of(mol, name, hl=None):
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    o = d.drawOptions()
    o.fixedBondLength = 30; o.padding = 0.12; o.bondLineWidth = 2; o.minFontSize = 14
    o.useBWAtomPalette(); o.clearBackground = False
    if hl:
        o.atomHighlightsAreCircles = True
        rgb = {a: (0.84, 0.25, 0.54) for a in hl}
        d.DrawMolecule(mol, highlightAtoms=list(hl), highlightAtomColors=rgb, highlightBonds=[], highlightAtomRadii={a: 0.4 for a in hl})
    else:
        d.DrawMolecule(mol)
    d.FinishDrawing()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText()).replace("#000000", "currentColor")
    return svg.replace("<svg ", f'<svg role="img" aria-label="{name}" ', 1)


out = {"table": {}, "window": {}, "retinal": {}}
for key, smi, name, lam in TABLE:
    m = Chem.MolFromSmiles(smi); rdDepictor.Compute2DCoords(m)
    out["table"][key] = {"name": name, "lmax": lam, "svg": svg_of(m, name)}
for key, smi, name in WINDOW:
    m = Chem.MolFromSmiles(smi); rdDepictor.Compute2DCoords(m)
    conj = m.HasSubstructMatch(CONJ)
    out["window"][key] = {"name": name, "conj": bool(conj), "svg": svg_of(m, name)}
    print(f"{key:12s} conjugated: {conj}")
assert not out["window"]["chd14"]["conj"] and out["window"]["chd13"]["conj"] and not out["window"]["pentadiene14"]["conj"] and out["window"]["indole"]["conj"]

from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers


def chain_numbers(m):
    """Walk the polyene chain from the aldehyde carbon: {15: idx, 14: idx, ..., 7: idx}."""
    ald = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "C" and any(n.GetSymbol() == "O" for n in a.GetNeighbors())][0]
    path, prev, cur = [ald], None, ald
    while len(path) < 9:
        nxt = [n.GetIdx() for n in m.GetAtomWithIdx(cur).GetNeighbors() if n.GetSymbol() == "C" and n.GetIdx() != prev and n.GetDegree() > 1 and n.GetIdx() not in path]
        prev, cur = cur, nxt[0]; path.append(cur)
    return {15 - i: a for i, a in enumerate(path)}


ALLT = "CC1=C(C(CCC1)(C)C)/C=C/C(=C/C=C/C(=C/C=O)/C)/C"
mt = Chem.MolFromSmiles(ALLT)
nm = chain_numbers(mt)
rw = Chem.RWMol(mt)
bd = rw.GetBondBetweenAtoms(nm[11], nm[12]); bd.SetStereo(Chem.BondStereo.STEREONONE)
for x in (nm[10], nm[13]):
    for nb in rw.GetAtomWithIdx(x).GetBonds():
        if nb.GetBondType() == Chem.BondType.SINGLE: pass
cis = None
for iso in EnumerateStereoisomers(rw.GetMol()):
    rdCIPLabeler.AssignCIPLabels(iso)
    n2 = chain_numbers(iso)
    b2 = iso.GetBondBetweenAtoms(n2[11], n2[12])
    if b2.HasProp("_CIPCode") and b2.GetProp("_CIPCode") == "Z": cis = Chem.MolToSmiles(iso)
assert cis
RET = {"all-trans": ALLT, "11-cis": cis}
for key, smi in RET.items():
    m = Chem.MolFromSmiles(smi)
    rdCIPLabeler.AssignCIPLabels(m)
    # walk the chain from the aldehyde carbon (C15) to number C15..C7
    num = chain_numbers(m)          # C15 ... C7
    geo = {}
    for a, b in ((13, 14), (11, 12), (9, 10), (7, 8)):
        bd = m.GetBondBetweenAtoms(num[a], num[b])
        assert bd.GetBondType() == Chem.BondType.DOUBLE, (key, a, b)
        geo[f"C{a}=C{b}"] = bd.GetProp("_CIPCode")
    print(key, geo)
    want = {"all-trans": {"C13=C14": "E", "C11=C12": "E", "C9=C10": "E", "C7=C8": "E"},
            "11-cis": {"C13=C14": "E", "C11=C12": "Z", "C9=C10": "E", "C7=C8": "E"}}[key]
    assert geo == want, (key, geo)
    rdDepictor.Compute2DCoords(m)
    out["retinal"][key] = {"name": key + "-retinal", "formula": rdMolDescriptors.CalcMolFormula(m), "geo": geo,
                           "svg": svg_of(m, key + "-retinal, C11 and C12 highlighted", hl=[num[11], num[12]])}
json.dump(out, open("structures.json", "w"))
