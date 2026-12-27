"""Structures for the Chapter 13 13C NMR page (RDKit 2026.03.6).

Carbons are grouped into equivalence classes with RDKit's canonical ranking
(breakTies=False). Ranking ignores the cis/trans difference between two CH3
groups on the same C=C carbon, so for those molecules SPLIT names the atoms
that are really different and they get classes of their own; the expected
count is asserted either way.

For each molecule: formula, number of 13C signals, a drawing with each class of
carbon colored and lettered (a, b, c ... in order along the SMILES), and for
each class its atoms, attached H count (for DEPT) and, where the page gives a
spectrum, its chemical shift.

Shifts: the book lists the line positions (Figures 13.19 and 13.20, Worked
Examples 13.3 and 13.4) but assigns them only for 2-methyl-1-propanol. The other
assignments here are the standard ones (CH3 next to CH2 lowest; O-CH3 about 50;
C=O highest; the =CH2 of an acrylate above the =CH), marked "ours" on the page.

Writes structures.json.  Run:  python3 structures.py
"""
import json, re
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

PALETTE = ["#d64089", "#1a8c99", "#e68a19", "#5966d9", "#59a640", "#9959b3", "#b35a2d", "#2d7fb3"]

# key, SMILES, name, expected 13C signals, shifts by SMILES atom index (or None), split, source
MOLS = [
    ("butanone", "CCC(C)=O", "2-butanone", 4, {0: 9, 1: 38, 2: 208, 3: 32}, None, "Figure 13.19a; assignment ours"),
    ("methylpropanoate", "CCC(=O)OC", "methyl propanoate", 4, {0: 9, 1: 29, 2: 175, 5: 52}, None, "typical values (not from the chapter text); assignment ours"),
    ("ethylacrylate", "C=CC(=O)OCC", "ethyl acrylate", 5, {0: 130.3, 1: 128.5, 2: 166.0, 5: 60.5, 6: 14.1}, None, "Worked Example 13.3; assignment ours"),
    ("methylpropanol", "CC(C)CO", "2-methyl-1-propanol", 3, {0: 19.0, 1: 31.7, 3: 69.5}, None, "Worked Example 13.4"),
    ("bromoacetophenone", "CC(=O)c1ccc(Br)cc1", "p-bromoacetophenone", 6, None, None, "Figure 13.19b"),
    ("methylcyclohexene", "CC1=CCCCC1", "1-methylcyclohexene", 7, None, None, "Section 13.13"),
    ("methylenecyclohexane", "C=C1CCCCC1", "methylenecyclohexane", 5, None, None, "Section 13.13"),
    # practice (Problem 13-17 and others)
    ("methylcyclopentane", "CC1CCCC1", "methylcyclopentane", 4, None, None, "Problem 13-17"),
    ("oxylene", "Cc1ccccc1C", "1,2-dimethylbenzene", 4, None, None, "Problem 13-17"),
    ("methylbutene", "CC=C(C)C", "2-methyl-2-butene", 5, None, [3, 4], "Problem 13-17"),
    ("methylpentanone", "CCC(=O)C(C)C", "2-methyl-3-pentanone", 5, None, None, "Problem 13-17"),
    ("dimethylpentene", "CCC(C)=C(C)C", "2,3-dimethyl-2-pentene", 7, None, [5, 6], "Problem 13-17"),
    ("acetone", "CC(C)=O", "acetone", 2, None, None, ""),
    ("ethylacetate", "CCOC(C)=O", "ethyl acetate", 4, None, None, ""),
    ("diethylether", "CCOCC", "diethyl ether", 2, None, None, ""),
    ("toluene", "Cc1ccccc1", "toluene", 5, None, None, ""),
    ("pxylene", "Cc1ccc(C)cc1", "p-xylene", 3, None, None, ""),
    ("tbutanol", "CC(C)(C)O", "2-methyl-2-propanol", 2, None, None, ""),
    ("cyclohexanone", "O=C1CCCCC1", "cyclohexanone", 4, None, None, ""),
    ("pentanol", "CCCCCO", "1-pentanol", 5, None, None, "Figure 13.18"),
    ("pentanone3", "CCC(=O)CC", "3-pentanone", 3, None, None, ""),
    ("butylbenzene", "CCCCc1ccccc1", "butylbenzene", 8, None, None, ""),
]


def svg_of(mol, name, hl=None):
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    o = d.drawOptions()
    o.fixedBondLength = 46; o.padding = 0.12; o.bondLineWidth = 2; o.minFontSize = 16
    o.annotationFontScale = 0.85
    o.useBWAtomPalette(); o.clearBackground = False
    if hl:
        atoms = sorted(hl)
        o.atomHighlightsAreCircles = True
        rgb = {a: tuple(int(hl[a][i:i + 2], 16) / 255 for i in (1, 3, 5)) for a in atoms}
        d.DrawMolecule(mol, highlightAtoms=atoms, highlightAtomColors=rgb, highlightBonds=[],
                       highlightAtomRadii={a: 0.42 for a in atoms})
    else:
        d.DrawMolecule(mol)
    d.FinishDrawing()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText()).replace("#000000", "currentColor")
    return svg.replace("<svg ", f'<svg role="img" aria-label="{name}" ', 1)


out = {}
for key, smi, name, expect, shifts, split, src in MOLS:
    m = Chem.MolFromSmiles(smi); assert m is not None, smi
    rank = list(Chem.CanonicalRankAtoms(m, breakTies=False))
    carbons = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "C"]
    if split:  # cis/trans CH3 pair: give each its own class
        top = max(rank) + 1
        for j, a in enumerate(split):
            rank[a] = top + j
    order = []  # classes in SMILES order
    for a in carbons:
        if rank[a] not in order:
            order.append(rank[a])
    assert len(order) == expect, (key, len(order), expect)
    classes = []
    for i, r in enumerate(order):
        atoms = [a for a in carbons if rank[a] == r]
        nh = {m.GetAtomWithIdx(a).GetTotalNumHs() for a in atoms}
        assert len(nh) == 1
        hyb = str(m.GetAtomWithIdx(atoms[0]).GetHybridization())
        c = {"letter": "abcdefgh"[i], "atoms": atoms, "nH": nh.pop(), "n": len(atoms),
             "sp": "sp2" if hyb in ("SP2",) or m.GetAtomWithIdx(atoms[0]).GetIsAromatic() else "sp3",
             "color": PALETTE[i % len(PALETTE)]}
        if shifts:
            got = {shifts[a] for a in atoms if a in shifts}
            assert len(got) == 1, (key, atoms, got)
            c["delta"] = got.pop()
        classes.append(c)
    if shifts:  # every listed index must be a carbon
        assert all(m.GetAtomWithIdx(a).GetSymbol() == "C" for a in shifts), key
    rdDepictor.Compute2DCoords(m)
    mc = Chem.Mol(m)
    hl = {}
    for c in classes:
        for a in c["atoms"]:
            mc.GetAtomWithIdx(a).SetProp("atomNote", c["letter"])
            hl[a] = c["color"]
    out[key] = {"name": name, "smiles": smi, "formula": rdMolDescriptors.CalcMolFormula(m),
                "n_c_atoms": len(carbons), "n_c": expect, "source": src, "classes": classes,
                "svg": svg_of(m, name), "svg_c": svg_of(mc, name + ", each kind of carbon in its own color", hl)}
    kinds = " ".join(f"{c['letter']}:{'C' if c['nH']==0 else 'CH'+(str(c['nH']) if c['nH']>1 else '')}"
                     + (f"@{c['delta']}" if 'delta' in c else "") for c in classes)
    print(f"{key:20s} {out[key]['formula']:9s} C atoms {len(carbons):2d}  signals {expect}  {kinds}")
json.dump(out, open("structures.json", "w"))
