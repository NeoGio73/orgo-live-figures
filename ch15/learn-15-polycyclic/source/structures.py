"""Structures for the Chapter 15 polycyclic and spectroscopy page (RDKit 2026.03.6).

1. Polycyclic aromatics of Section 15.6 (naphthalene, anthracene, benzo[a]pyrene,
   coronene) and azulene, each checked for formula and RDKit aromaticity.
2. Naphthalene's Kekulé resonance forms, enumerated (not drawn by hand) with
   ResonanceMolSupplier(KEKULE_ALL); the book shows three.
3. Fused heterocycles (quinoline, isoquinoline, indole, purine): each ring N's
   π-electron contribution counted from a Kekulé form (in a ring double bond: 1;
   otherwise its lone pair: 2) and drawn as an atom note; and the biomolecules
   the book names (quinine, tryptophan, adenine, guanine) with the ring highlighted.
4. p-Bromotoluene with its three kinds of H marked, for the simulated 1H spectrum.
Writes structures.json.  Run: python3 structures.py
"""
import json, re
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

rdDepictor.SetPreferCoordGen(True)


def svg_of(mol, name, notes=None, hl=None, hlcol=None, scale=30, kek=True):
    m = Chem.Mol(mol)
    if kek:
        Chem.Kekulize(m, clearAromaticFlags=True)
    rdDepictor.Compute2DCoords(m)
    if notes:
        for i, t in notes.items():
            m.GetAtomWithIdx(i).SetProp("atomNote", t)
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    o = d.drawOptions()
    o.fixedBondLength = scale; o.padding = 0.12; o.bondLineWidth = 2; o.minFontSize = 14; o.annotationFontScale = 0.75
    o.useBWAtomPalette(); o.clearBackground = False
    if hl:
        d.DrawMolecule(m, highlightAtoms=hl, highlightBonds=[b.GetIdx() for b in m.GetBonds() if b.GetBeginAtomIdx() in hl and b.GetEndAtomIdx() in hl],
                       highlightAtomColors={i: hlcol.get(i, (0.55, 0.85, 0.85)) if isinstance(hlcol, dict) else (0.55, 0.85, 0.85) for i in hl},
                       highlightBondColors={b.GetIdx(): (0.55, 0.85, 0.85) for b in m.GetBonds() if b.GetBeginAtomIdx() in hl and b.GetEndAtomIdx() in hl})
    else:
        d.DrawMolecule(m)
    d.FinishDrawing()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText()).replace("#000000", "currentColor")
    return svg.replace("<svg ", f'<svg role="img" aria-label="{name}" ', 1)


def check(smi, formula, aromatic=True):
    m = Chem.MolFromSmiles(smi)
    assert m is not None, smi
    f = rdMolDescriptors.CalcMolFormula(m)
    assert f == formula, (smi, f, formula)
    if aromatic is not None:
        ar = all(a.GetIsAromatic() for a in m.GetAtoms() if a.IsInRing())
        assert ar == aromatic, (smi, ar)
    return m


out = {"pah": {}, "het": {}, "bio": {}, "res": []}
PAH = [("naphthalene", "c1ccc2ccccc2c1", "C10H8", "10 π electrons; about 250 kJ/mol (60 kcal/mol) of extra stability; Br₂/Fe gives 1-bromonaphthalene (75 %)."),
       ("anthracene", "c1ccc2cc3ccccc3cc2c1", "C14H10", "Three rings fused in a line: 14 π electrons."),
       ("benzo[a]pyrene", "c1ccc2c(c1)cc1ccc3cccc4ccc2c1c34", "C20H12", "One of the cancer-causing substances in tobacco smoke."),
       ("coronene", "c1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61", "C24H12", "Six rings around a seventh (the book counts six): a small piece of a graphite sheet."),
       ("azulene", "c1ccc2cccc2cc1", "C10H8", "A blue isomer of naphthalene: a seven-membered ring fused to a five-membered ring (Problem 15-11).")]
for name, smi, f, note in PAH:
    m = check(smi, f)
    pi = sum(1 for a in m.GetAtoms() if a.GetIsAromatic())  # every aromatic C here gives 1
    out["pah"][name] = {"svg": svg_of(m, name, scale=24), "formula": f, "pi": pi, "note": note}
    print(f"{name:15s} {f:8s} π={pi}")

# naphthalene resonance forms: every Kekulé structure = every way to pick C=C bonds
# so that each carbon is in exactly one (perfect matchings of the carbon skeleton)
nap = Chem.MolFromSmiles("c1ccc2ccccc2c1")
edges = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetIdx()) for b in nap.GetBonds()]
def matchings(free, chosen):
    if not free:
        yield list(chosen); return
    a0 = min(free)
    for u, v, bi in edges:
        if a0 in (u, v) and u in free and v in free:
            yield from matchings(free - {u, v}, chosen + [bi])
kek = []
for mt in matchings(set(range(nap.GetNumAtoms())), []):
    k = Chem.RWMol(Chem.MolFromSmiles("c1ccc2ccccc2c1")); Chem.Kekulize(k, clearAromaticFlags=True)
    for bd in k.GetBonds():
        bd.SetBondType(Chem.BondType.DOUBLE if bd.GetIdx() in mt else Chem.BondType.SINGLE); bd.SetIsAromatic(False)
    for at in k.GetAtoms(): at.SetIsAromatic(False)
    k = k.GetMol(); Chem.SanitizeMol(k, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_SETAROMATICITY)
    kek.append((tuple(sorted(mt)), k))
assert len(kek) == 3, len(kek)
base = Chem.Mol(nap); rdDepictor.Compute2DCoords(base)
for i, (pat, k) in enumerate(kek):
    k.RemoveAllConformers(); k.AddConformer(base.GetConformer(), assignId=True)
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1); o = d.drawOptions()
    o.fixedBondLength = 26; o.padding = 0.12; o.bondLineWidth = 2; o.useBWAtomPalette(); o.clearBackground = False
    d.DrawMolecule(k); d.FinishDrawing()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText()).replace("#000000", "currentColor").replace("<svg ", f'<svg role="img" aria-label="naphthalene resonance form {i + 1}" ', 1)
    out["res"].append(svg)
print("naphthalene Kekulé forms:", len(kek))

HET = [("quinoline", "c1ccc2ncccc2c1", "C9H7N", "Contains the quinine ring."),
       ("isoquinoline", "c1ccc2cnccc2c1", "C9H7N", ""),
       ("indole", "c1ccc2[nH]ccc2c1", "C8H7N", "The ring of tryptophan."),
       ("purine", "c1ncc2nc[nH]c2n1", "C5H4N4", "The ring system of adenine and guanine (Problem 15-12).")]
for name, smi, f, note in HET:
    m = check(smi, f)
    k = Chem.Mol(m); Chem.Kekulize(k, clearAromaticFlags=True)
    notes, ns = {}, []
    for a in k.GetAtoms():
        if a.GetSymbol() == "N":
            dbl = any(b.GetBondType() == Chem.BondType.DOUBLE for b in a.GetBonds())
            c = 1 if dbl else 2
            notes[a.GetIdx()] = str(c); ns.append({"i": a.GetIdx(), "pi": c, "kind": "pyridine-like" if dbl else "pyrrole-like (N–H)"})
    pi = sum(1 for a in k.GetAtoms() if a.GetSymbol() == "C") + sum(n["pi"] for n in ns)
    assert pi % 4 == 2, (name, pi)
    nidx = [n["i"] for n in ns]
    out["het"][name] = {"svg": svg_of(m, name, hl=nidx), "svgN": svg_of(m, name + " with π electrons per N", notes=notes, hl=nidx),
                        "formula": f, "pi": pi, "N": ns, "note": note}
    print(f"{name:12s} {f:8s} π={pi} N:", [(n['kind'], n['pi']) for n in ns])

BIO = [("tryptophan", "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O", "C11H12N2O2", "indole", "an amino acid"),
       ("quinine", "COc1ccc2nccc([C@@H](O)[C@@H]3C[C@@H]4CCN3C[C@@H]4C=C)c2c1", "C20H24N2O2", "quinoline", "an antimalarial drug"),
       ("adenine", "Nc1ncnc2[nH]cnc12", "C5H5N5", "purine", "a base in DNA and RNA"),
       ("guanine", "Nc1nc2[nH]cnc2c(=O)[nH]1", "C5H5N5O", "purine", "a base in DNA and RNA")]
for name, smi, f, ring, role in BIO:
    m = check(smi, f, aromatic=None)
    core = Chem.MolFromSmarts({"indole": "c1ccc2[nX3]ccc2c1", "quinoline": "c1ccc2ncccc2c1", "purine": "[#6,#7]1[#7][#6][#7][#6]2[#6]1[#7][#6][#7]2"}[ring])
    hit = m.GetSubstructMatch(core)
    assert hit, (name, ring)
    out["bio"][name] = {"svg": svg_of(m, name, hl=list(hit), scale=24), "formula": f, "ring": ring, "role": role}
    print(f"{name:12s} {f:11s} {ring} ring atoms {len(hit)}")

# p-bromotoluene: color the three kinds of H
pbt = Chem.AddHs(Chem.MolFromSmiles("Cc1ccc(Br)cc1"))
ring_h_near_me, ring_h_near_br, me_h = [], [], []
for a in pbt.GetAtoms():
    if a.GetSymbol() != "H":
        continue
    c = a.GetNeighbors()[0]
    if not c.GetIsAromatic():
        me_h.append(a.GetIdx()); continue
    nb = [x for x in c.GetNeighbors() if x.GetIsAromatic()]
    near_me = any(any(y.GetSymbol() == "C" and not y.GetIsAromatic() for y in x.GetNeighbors()) for x in nb)
    (ring_h_near_me if near_me else ring_h_near_br).append(a.GetIdx())
assert len(ring_h_near_me) == 2 and len(ring_h_near_br) == 2 and len(me_h) == 3
cols = {}
for i in ring_h_near_br: cols[i] = (0.95, 0.70, 0.55)
for i in ring_h_near_me: cols[i] = (0.60, 0.80, 0.95)
for i in me_h: cols[i] = (0.65, 0.90, 0.65)
hl = ring_h_near_br + ring_h_near_me + me_h
m2 = Chem.Mol(pbt); Chem.Kekulize(m2, clearAromaticFlags=True); rdDepictor.Compute2DCoords(m2)
d = rdMolDraw2D.MolDraw2DSVG(-1, -1); o = d.drawOptions()
o.fixedBondLength = 30; o.padding = 0.1; o.bondLineWidth = 2; o.minFontSize = 13; o.useBWAtomPalette(); o.clearBackground = False
d.DrawMolecule(m2, highlightAtoms=hl, highlightAtomColors=cols, highlightBonds=[]); d.FinishDrawing()
out["pbt"] = {"svg": re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText()).replace("#000000", "currentColor").replace("<svg ", '<svg role="img" aria-label="p-bromotoluene with its three kinds of hydrogen colored" ', 1),
              "formula": rdMolDescriptors.CalcMolFormula(pbt)}
print("p-bromotoluene", out["pbt"]["formula"], "H sets 2/2/3")

json.dump(out, open("structures.json", "w"), ensure_ascii=False, separators=(",", ":"))
print("wrote structures.json", round(len(json.dumps(out)) / 1024), "KB")
