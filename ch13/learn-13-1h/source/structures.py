"""Structures for the Chapter 13 1H NMR page (RDKit 2026.03.6).

1. Signal counts for the practice problems (same rules as the basics page:
   topological symmetry classes, on molecules where that matches real NMR).
2. The replacement test of Section 13.7: for a chosen pair of hydrogens, replace
   each in turn by Cl (on a 3D structure, so the new stereocenter gets its real
   configuration) and compare the two products:
     same canonical isomeric SMILES            -> homotopic
     mirror images of each other                -> enantiotopic
     same constitution, not mirror images       -> diastereotopic
     different constitution                     -> unrelated (constitutionally heterotopic)
3. Drawings used in worked examples.
Writes structures.json.  Run:  python3 structures.py
"""
import json, re
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D


def svg_of(mol, name, hl=None, scale_note=None):
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    o = d.drawOptions()
    o.fixedBondLength = 30; o.padding = 0.12; o.bondLineWidth = 2; o.minFontSize = 14
    o.useBWAtomPalette(); o.clearBackground = False
    if hl:
        o.atomHighlightsAreCircles = True
        d.DrawMolecule(mol, highlightAtoms=sorted(hl), highlightAtomColors=hl, highlightBonds=[],
                       highlightAtomRadii={a: 0.42 for a in hl})
    else:
        d.DrawMolecule(mol)
    d.FinishDrawing()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText()).replace("#000000", "currentColor")
    return svg.replace("<svg ", f'<svg role="img" aria-label="{name}" ', 1)


out = {"count": {}, "replace": [], "draw": {}}

# ---------- 1. signal counts ----------
COUNT = [("CC(=O)OC", "methyl acetate", 2), ("CCC(C)=O", "2-butanone", 3), ("CCC(=O)CC", "3-pentanone", 2),
         ("CCOCC", "diethyl ether", 2), ("CCCCl", "1-chloropropane", 3), ("CC(C)Cl", "2-chloropropane", 2),
         ("COC(C)(C)C", "tert-butyl methyl ether", 2), ("Cc1ccccc1", "toluene", 4), ("Cc1ccc(C)cc1", "p-xylene", 2),
         ("CCOC(C)=O", "ethyl acetate", 3), ("CCC(=O)O", "propanoic acid", 3), ("ClCCCl", "1,2-dichloroethane", 1),
         ("CCBr", "bromoethane", 2), ("CC(C)Br", "2-bromopropane", 2), ("COC(=O)C(C)(C)C", "methyl 2,2-dimethylpropanoate", 2),
         ("CCC(C)(C)O", "2-methyl-2-butanol", 4), ("CC(Cl)Cl", "1,1-dichloroethane", 2), ("ClCC(Cl)Cl", "1,1,2-trichloroethane", 2)]
for smi, name, n in COUNT:
    m0 = Chem.MolFromSmiles(smi); m = Chem.AddHs(m0)
    rank = list(Chem.CanonicalRankAtoms(m, breakTies=False))
    k = len({rank[a.GetIdx()] for a in m.GetAtoms() if a.GetSymbol() == "H"})
    assert k == n, (name, k, n)
    rdDepictor.Compute2DCoords(m0)
    out["count"][name] = {"formula": rdMolDescriptors.CalcMolFormula(m0), "n_h": n, "svg": svg_of(m0, name)}

# ---------- 2. replacement test ----------
def classify(smi, carbon, h_pick, other):
    """Replace hydrogens on chosen carbons by Cl in a 3D structure and compare."""
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    p = AllChem.ETKDGv3(); p.randomSeed = 7
    assert AllChem.EmbedMolecule(m, p) == 0
    Chem.AssignStereochemistryFrom3D(m)

    def hs_on(c):
        return [n.GetIdx() for n in m.GetAtomWithIdx(c).GetNeighbors() if n.GetSymbol() == "H"]

    ha = hs_on(carbon)[h_pick[0]]
    hb = hs_on(other[0])[other[1]]

    def replaced(h):
        rw = Chem.RWMol(m)
        rw.GetAtomWithIdx(h).SetAtomicNum(17)
        mm = rw.GetMol(); Chem.SanitizeMol(mm)
        Chem.AssignStereochemistryFrom3D(mm)
        return Chem.MolToSmiles(Chem.RemoveHs(mm))

    sa, sb = replaced(ha), replaced(hb)
    flat = lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False)
    mirror = lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s.replace("@@", "!").replace("@", "@@").replace("!", "@")))
    if sa == sb: verdict = "homotopic"
    elif flat(sa) != flat(sb): verdict = "unrelated"
    elif mirror(sa) == sb: verdict = "enantiotopic"
    else: verdict = "diastereotopic"
    return sa, sb, verdict


REPL = [  # (SMILES, label, carbon index, which H on it, (other carbon, which H), expected)
    ("CCCC", "butane: two H of the same CH₃ group (C1)", 0, (0,), (0, 1), "homotopic"),
    ("CCCC", "butane: an H on C1 and an H on C4", 0, (0,), (3, 0), "homotopic"),
    ("CCCC", "butane: the two H on C2", 1, (0,), (1, 1), "enantiotopic"),
    ("CCCC", "butane: an H on C1 and an H on C2", 0, (0,), (1, 0), "unrelated"),
    ("C[C@@H](O)CC", "(R)-2-butanol: the two H on C3", 3, (0,), (3, 1), "diastereotopic"),
    ("CCBr", "bromoethane: the two H of the CH₂Br group", 1, (0,), (1, 1), "enantiotopic"),
]
for smi, label, c, hp, oth, expect in REPL:
    sa, sb, v = classify(smi, c, hp, oth)
    assert v == expect, (label, v, sa, sb)
    ma, mb = Chem.MolFromSmiles(sa), Chem.MolFromSmiles(sb)
    rdDepictor.Compute2DCoords(ma); rdDepictor.Compute2DCoords(mb)
    out["replace"].append({"label": label, "verdict": v, "a": sa, "b": sb,
                           "svg_a": svg_of(ma, "product A, " + sa), "svg_b": svg_of(mb, "product B, " + sb)})
    print(f"{label:48s} {v:15s} {sa}  |  {sb}")

# ---------- 3. drawings ----------
for key, smi, name in [("methylbutanol", "CCC(C)(C)O", "2-methyl-2-butanol"),
                       ("cyclohexylmethanol", "OCC1CCCCC1", "cyclohexylmethanol"),
                       ("methylcyclohexanol", "CC1(O)CCCCC1", "1-methylcyclohexanol"),
                       ("methylenecyclohexane", "C=C1CCCCC1", "methylenecyclohexane"),
                       ("pivalate", "COC(=O)C(C)(C)C", "methyl 2,2-dimethylpropanoate"),
                       ("bromoethane", "CCBr", "bromoethane"), ("bromopropane", "CC(C)Br", "2-bromopropane"),
                       ("cinnamaldehyde", "O=C/C=C/c1ccccc1", "trans-cinnamaldehyde")]:
    m = Chem.MolFromSmiles(smi); rdDepictor.Compute2DCoords(m)
    out["draw"][key] = {"name": name, "svg": svg_of(m, name)}

json.dump(out, open("structures.json", "w"))
print("counts", len(out["count"]), "replacement pairs", len(out["replace"]), "drawings", len(out["draw"]))
