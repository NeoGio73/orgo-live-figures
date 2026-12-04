"""Structures and signal counts for the Chapter 13 basics page (RDKit 2026.03.6).

For each molecule, atoms are grouped into equivalence classes with RDKit's
canonical ranking (breakTies=False), which treats topologically equivalent atoms
as one class. The list only holds molecules for which that matches real NMR
equivalence at room temperature (no alkenes with two different =CH2 hydrogens,
no CH2 groups next to a stereocenter).

Writes structures.json: {key: {name, n_h, n_c, svg_h, svg_c, svg}}:
  svg     plain skeletal structure
  svg_h   every H drawn, each class of H in its own color
  svg_c   carbons colored by class
Run:  python3 structures.py
"""
import json, re
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

MOLS = [  # key, SMILES, name, expected (1H signals, 13C signals)
    ("methylacetate", "CC(=O)OC", "methyl acetate", (2, 3)),
    ("acetone", "CC(C)=O", "acetone", (1, 2)),
    ("butanone", "CCC(C)=O", "2-butanone", (3, 4)),
    ("pentanone", "CCC(=O)CC", "3-pentanone", (2, 3)),
    ("ether", "CCOCC", "diethyl ether", (2, 2)),
    ("chloropropane", "CCCCl", "1-chloropropane", (3, 3)),
    ("isopropylcl", "CC(C)Cl", "2-chloropropane", (2, 2)),
    ("mtbe", "COC(C)(C)C", "tert-butyl methyl ether", (2, 3)),
    ("neopentane", "CC(C)(C)C", "2,2-dimethylpropane", (1, 2)),
    ("toluene", "Cc1ccccc1", "toluene", (4, 5)),
    ("pxylene", "Cc1ccc(C)cc1", "p-xylene", (2, 3)),
    ("ethylacetate", "CCOC(C)=O", "ethyl acetate", (3, 4)),
    ("methylpropanoate", "CCC(=O)OC", "methyl propanoate", (3, 4)),
    ("propanoic", "CCC(=O)O", "propanoic acid", (3, 3)),
    ("dichloroethane", "ClCCCl", "1,2-dichloroethane", (1, 1)),
    ("chloroethane", "CCCl", "chloroethane", (2, 2)),
    ("ethanol", "CCO", "ethanol", (3, 2)),
    ("aceticacid", "CC(=O)O", "acetic acid", (2, 2)),
    ("benzene", "c1ccccc1", "benzene", (1, 1)),
    ("cyclohexane", "C1CCCCC1", "cyclohexane (at room temperature)", (1, 1)),
]
PALETTE = [(0.85, 0.25, 0.55), (0.10, 0.55, 0.60), (0.90, 0.55, 0.10), (0.35, 0.40, 0.85), (0.35, 0.65, 0.25), (0.60, 0.35, 0.70)]


def svg_of(mol, name, hl=None):
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    o = d.drawOptions()
    o.fixedBondLength = 30; o.padding = 0.12; o.bondLineWidth = 2; o.minFontSize = 14
    o.useBWAtomPalette(); o.clearBackground = False
    if hl:
        atoms = sorted(hl)
        o.atomHighlightsAreCircles = True
        d.DrawMolecule(mol, highlightAtoms=atoms, highlightAtomColors=hl, highlightBonds=[],
                       highlightAtomRadii={a: 0.42 for a in atoms})
    else:
        d.DrawMolecule(mol)
    d.FinishDrawing()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText()).replace("#000000", "currentColor")
    return svg.replace("<svg ", f'<svg role="img" aria-label="{name}" ', 1)


out = {}
for key, smi, name, (eh, ec) in MOLS:
    m0 = Chem.MolFromSmiles(smi); assert m0 is not None, smi
    m = Chem.AddHs(m0)
    rank = list(Chem.CanonicalRankAtoms(m, breakTies=False))
    hcls = sorted({rank[a.GetIdx()] for a in m.GetAtoms() if a.GetSymbol() == "H"})
    ccls = sorted({rank[a.GetIdx()] for a in m.GetAtoms() if a.GetSymbol() == "C"})
    assert (len(hcls), len(ccls)) == (eh, ec), (key, len(hcls), len(ccls))
    rdDepictor.Compute2DCoords(m)
    hl_h = {a.GetIdx(): PALETTE[hcls.index(rank[a.GetIdx()]) % len(PALETTE)] for a in m.GetAtoms() if a.GetSymbol() == "H"}
    hl_c = {a.GetIdx(): PALETTE[ccls.index(rank[a.GetIdx()]) % len(PALETTE)] for a in m.GetAtoms() if a.GetSymbol() == "C"}
    rdDepictor.Compute2DCoords(m0)
    mc = Chem.Mol(m0)
    rank0 = list(Chem.CanonicalRankAtoms(m0, breakTies=False))
    c0 = sorted({rank0[a.GetIdx()] for a in m0.GetAtoms() if a.GetSymbol() == "C"})
    assert len(c0) == ec
    hl_c0 = {a.GetIdx(): PALETTE[c0.index(rank0[a.GetIdx()]) % len(PALETTE)] for a in m0.GetAtoms() if a.GetSymbol() == "C"}
    out[key] = {"name": name, "formula": rdMolDescriptors.CalcMolFormula(m0), "n_h": eh, "n_c": ec,
                "svg": svg_of(m0, name), "svg_h": svg_of(m, name + ", each kind of hydrogen in its own color", hl_h),
                "svg_c": svg_of(mc, name + ", each kind of carbon in its own color", hl_c0)}
    print(f"{key:18s} {out[key]['formula']:8s} 1H signals {eh}  13C signals {ec}")
json.dump(out, open("structures.json", "w"))
