"""Structures for the Chapter 15 benzene page (RDKit 2026.03.6).

1. Table 15.1 compounds.
2. Name builder: every disubstituted benzene from 8 groups at 1,2 / 1,3 / 1,4,
   named by the rules of Section 15.1:
   - a group with an accepted parent name becomes C1, by seniority
     COOH (benzoic acid) > CHO (benzaldehyde) > OH (phenol) > NH2 (aniline) > CH3 (toluene);
     two CH3 groups give dimethylbenzene;
   - otherwise both are prefixes on "benzene", alphabetical, and the first
     alphabetically gets C1 when the numbering otherwise ties.
   Two identical groups that would each be a parent (OH, NH2, CHO, COOH) are left out.
   Each structure is built as SMILES and its relative positions are checked by
   counting ring bonds between the two substituted ring carbons; the page draws
   the ring itself from the positions.
Writes structures.json.  Run: python3 structures.py
"""
import json, re
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

TABLE = [  # key, SMILES, common name, systematic description, bp/mp
    ("toluene", "Cc1ccccc1", "toluene", "methylbenzene", "bp 111 °C"),
    ("phenol", "Oc1ccccc1", "phenol", "hydroxybenzene", "mp 43 °C"),
    ("aniline", "Nc1ccccc1", "aniline", "aminobenzene", "bp 184 °C"),
    ("acetophenone", "CC(=O)c1ccccc1", "acetophenone", "methyl phenyl ketone", "mp 21 °C"),
    ("benzaldehyde", "O=Cc1ccccc1", "benzaldehyde", "C₆H₅CHO", "bp 178 °C"),
    ("benzoic", "OC(=O)c1ccccc1", "benzoic acid", "C₆H₅COOH", "mp 122 °C"),
    ("oxylene", "Cc1ccccc1C", "ortho-xylene", "1,2-dimethylbenzene", "bp 144 °C"),
    ("styrene", "C=Cc1ccccc1", "styrene", "ethenylbenzene", "bp 145 °C"),
]
GROUPS = {  # key: (SMILES fragment, prefix, parent name or None, seniority)
    "Br": ("Br", "bromo", None, 0), "Cl": ("Cl", "chloro", None, 0), "NO2": ("[N+](=O)[O-]", "nitro", None, 0),
    "CH3": ("C", "methyl", "toluene", 1), "NH2": ("N", "amino", "aniline", 2), "OH": ("O", "hydroxy", "phenol", 3),
    "CHO": ("C=O", "formyl", "benzaldehyde", 4), "COOH": ("C(=O)O", "carboxy", "benzoic acid", 5),
}
LABEL = {"Br": "–Br", "Cl": "–Cl", "NO2": "–NO₂", "CH3": "–CH₃", "NH2": "–NH₂", "OH": "–OH", "CHO": "–CHO", "COOH": "–COOH"}
POS = {"ortho": 2, "meta": 3, "para": 4}
OMP = {"ortho": "o", "meta": "m", "para": "p"}


def svg_of(mol, name):
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    o = d.drawOptions()
    o.fixedBondLength = 30; o.padding = 0.12; o.bondLineWidth = 2; o.minFontSize = 14
    o.useBWAtomPalette(); o.clearBackground = False
    d.DrawMolecule(mol); d.FinishDrawing()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText()).replace("#000000", "currentColor")
    return svg.replace("<svg ", f'<svg role="img" aria-label="{name}" ', 1)


def ring_smiles(a, b, rel):
    """Benzene with group a on C1 and group b on C2, C3 or C4."""
    fa, fb = GROUPS[a][0], GROUPS[b][0]
    k = POS[rel]
    atoms = ["c"] * 6
    s = ""
    for i in range(1, 7):
        sub = fa if i == 1 else fb if i == k else None
        s += "c" + ("1" if i == 1 else "") + (f"({sub})" if sub else "")
    return s + "1"


def name_of(a, b, rel):
    k = POS[rel]
    pa, pb = GROUPS[a], GROUPS[b]
    if a == b:
        if a == "CH3":
            return f"1,{k}-dimethylbenzene", f"{OMP[rel]}-xylene ({OMP[rel]}-dimethylbenzene)"
        return f"1,{k}-di{pa[1]}benzene", f"{OMP[rel]}-di{pa[1]}benzene"
    if pa[3] or pb[3]:
        par, oth = (a, b) if pa[3] > pb[3] else (b, a)
        return f"{k}-{GROUPS[oth][1]}{GROUPS[par][2]}", f"{OMP[rel]}-{GROUPS[oth][1]}{GROUPS[par][2]}"
    first, second = sorted([a, b], key=lambda g: GROUPS[g][1])
    return f"1-{GROUPS[first][1]}-{k}-{GROUPS[second][1]}benzene", f"{OMP[rel]}-{GROUPS[first][1]}{GROUPS[second][1]}benzene"


out = {"table": {}, "names": {}}
for key, smi, nm, sysn, prop in TABLE:
    m = Chem.MolFromSmiles(smi); rdDepictor.Compute2DCoords(m)
    out["table"][key] = {"name": nm, "sys": sysn, "prop": prop, "formula": rdMolDescriptors.CalcMolFormula(m), "svg": svg_of(m, nm)}

keys = list(GROUPS)
for i, a in enumerate(keys):
    for b in keys[i:]:
        if a == b and GROUPS[a][3] > 1:
            continue
        for rel in POS:
            smi = ring_smiles(a, b, rel)
            m = Chem.MolFromSmiles(smi); assert m is not None, smi
            # check the positions: shortest ring path between the two substituted ring carbons
            ring_c = [at.GetIdx() for at in m.GetAtoms() if at.GetIsAromatic()]
            subst = [c for c in ring_c if any(not n.GetIsAromatic() for n in m.GetAtomWithIdx(c).GetNeighbors())]
            assert len(subst) == 2, smi
            d = len(Chem.GetShortestPath(m, subst[0], subst[1])) - 1
            assert d == POS[rel] - 1, (smi, d)
            iupac, common = name_of(a, b, rel)
            rdDepictor.Compute2DCoords(m)
            out["names"][f"{a}|{b}|{rel}"] = {"iupac": iupac, "omp": common, "smiles": Chem.MolToSmiles(m),
                                              "formula": rdMolDescriptors.CalcMolFormula(m)}
out["labels"] = LABEL
out["groups"] = {g: {"prefix": v[1], "parent": v[2], "sen": v[3]} for g, v in GROUPS.items()}
# spot checks against names used in the textbook (Section 15.1)
assert out["names"]["Br|CH3|para"]["iupac"] == "4-bromotoluene" and out["names"]["Br|CH3|para"]["omp"] == "p-bromotoluene"
assert out["names"]["Br|Cl|para"]["omp"] == "p-bromochlorobenzene"
assert out["names"]["Cl|NH2|meta"]["omp"] == "m-chloroaniline"
assert out["names"]["Cl|Cl|ortho"]["omp"] == "o-dichlorobenzene"
assert out["names"]["CH3|CH3|meta"]["iupac"] == "1,3-dimethylbenzene"
print(len(out["names"]), "disubstituted benzenes (drawn in the page from their positions)")
json.dump(out, open("structures.json", "w"))
