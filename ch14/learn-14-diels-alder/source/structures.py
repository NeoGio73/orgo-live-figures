"""Structures and computed geometries for the Chapter 14 Diels-Alder page (RDKit 2026.03.6).

1. Product builder: each diene + dienophile pair is joined with a reaction
   SMARTS (C1 and C4 of the diene bond to the two dienophile carbons; C2=C3
   becomes the new double bond). Where the product has new stereocenters, every
   stereoisomer is embedded in 3D (ETKDG + MMFF) and the one the textbook's rules
   predict is kept: substituents from a cis dienophile cis on the ring (and
   trans from trans), and for a cyclic diene the endo isomer (the dienophile's
   substituent on the side of the two-carbon C=C bridge). Pairs where both
   partners are unsymmetrical are left out: their orientation (regiochemistry)
   is not covered in Sections 14.4-14.6.
2. s-cis / s-trans: MMFF energy and C1...C4 distance as the C1-C2-C3-C4
   dihedral is scanned from 0 to 180 degrees (constrained MMFF minimizations),
   for 1,3-butadiene, (2E,4E)- and (2Z,4Z)-2,4-hexadiene.
3. Endo and exo adducts of 1,3-cyclopentadiene and maleic anhydride in 3D.
4. Polymer segments (3 repeat units) with checked Z/E double bonds.
Writes structures.json.  Run: python3 structures.py
"""
import json, re, itertools
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors, rdDepictor, rdMolTransforms, rdCIPLabeler
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
from rdkit.Chem.Draw import rdMolDraw2D

DIENES = [  # key, SMILES (atoms 0-3 are the diene C1-C4), name, symmetric?, cyclic bridge atom
    ("butadiene", "C=CC=C", "1,3-butadiene", True),
    ("dmb", "C=C(C)C(C)=C", "2,3-dimethyl-1,3-butadiene", True),
    ("isoprene", "C=C(C)C=C", "isoprene (2-methyl-1,3-butadiene)", False),
    ("cpd", "C1=CC=CC1", "1,3-cyclopentadiene", True),
    ("chd", "C1=CC=CCC1", "1,3-cyclohexadiene", True),
]
DIENOPHILES = [  # key, SMILES (atoms 0-1 are the C=C or C#C), name, symmetric?, good?, cis/trans/None
    ("butenone", "C=CC(C)=O", "3-buten-2-one", False, True, None),
    ("propenal", "C=CC=O", "propenal (acrolein)", False, True, None),
    ("acrylate", "C=CC(=O)OCC", "ethyl propenoate (ethyl acrylate)", False, True, None),
    ("acrylonitrile", "C=CC#N", "propenenitrile (acrylonitrile)", False, True, None),
    ("maleic", "C1=CC(=O)OC1=O", "maleic anhydride", True, True, "cis"),
    ("quinone", "C1=CC(=O)C=CC1=O", "benzoquinone", True, True, "cis"),
    ("cisester", "C(/C)=C\\C(=O)OC", "methyl cis-2-butenoate", False, True, "cis"),
    ("transester", "C(/C)=C/C(=O)OC", "methyl trans-2-butenoate", False, True, "trans"),
    ("propynoate", "C#CC(=O)OC", "methyl propynoate", False, True, None),
    ("ethylene", "C=C", "ethylene", True, False, None),
    ("cyclohexene", "C1=CCCCC1", "cyclohexene", True, False, "cis"),
]


def svg_of(mol, name, w=-1, h=-1, hl=None):
    d = rdMolDraw2D.MolDraw2DSVG(w, h)
    o = d.drawOptions()
    o.fixedBondLength = 34; o.padding = 0.12; o.bondLineWidth = 2; o.minFontSize = 15
    o.useBWAtomPalette(); o.clearBackground = False
    if hl:
        o.atomHighlightsAreCircles = True
        rgb = {a: tuple(int(c[i:i + 2], 16) / 255 for i in (1, 3, 5)) for a, c in hl.items()}
        d.DrawMolecule(mol, highlightAtoms=sorted(hl), highlightAtomColors=rgb, highlightBonds=[], highlightAtomRadii={a: 0.38 for a in hl})
    else:
        d.DrawMolecule(mol)
    d.FinishDrawing()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText()).replace("#000000", "currentColor")
    return svg.replace("<svg ", f'<svg role="img" aria-label="{name}" ', 1)


def draw(m, name, hl=None):
    m = Chem.Mol(m)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    rdDepictor.Compute2DCoords(m)
    Chem.WedgeMolBonds(m, m.GetConformer())
    return svg_of(m, name, hl=hl)


def embed(m, seed=7):
    mh = Chem.AddHs(m)
    p = AllChem.ETKDGv3(); p.randomSeed = seed
    if AllChem.EmbedMolecule(mh, p) != 0:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(mh, p) != 0:
            return None   # this stereoisomer cannot be built (e.g. an impossible trans ring fusion)
    AllChem.MMFFOptimizeMolecule(mh, maxIters=2000)
    return mh


def side(mh, ring, a):
    """Signed distance of atom a from the mean plane of ring atoms."""
    X = mh.GetConformer().GetPositions()
    P = X[ring]; c = P.mean(0); u, s, vt = np.linalg.svd(P - c); n = vt[2]
    return float((X[a] - c) @ n)


out = {"dienes": {}, "dienophiles": {}, "pairs": {}, "scan": {}, "endoexo": {}, "polymers": {}}
for key, smi, name, sym in DIENES:
    m = Chem.MolFromSmiles(smi)
    out["dienes"][key] = {"name": name, "smiles": smi, "sym": sym, "svg": draw(m, name, {i: c for i, c in zip((0, 3), ("#1a8c99", "#1a8c99"))})}
for key, smi, name, sym, good, ct in DIENOPHILES:
    m = Chem.MolFromSmiles(smi)
    mt = m.GetSubstructMatch(Chem.MolFromSmarts("[#6]=,#[#6]"))
    out["dienophiles"][key] = {"name": name, "smiles": smi, "sym": sym, "good": good, "ct": ct, "svg": draw(m, name, {mt[0]: "#d64089", mt[1]: "#d64089"})}

rxn_ene = AllChem.ReactionFromSmarts("[C:1]=[C:2]-[C:3]=[C:4].[C:5]=[C:6]>>[C:1]1-[C:2]=[C:3]-[C:4]-[C:6]-[C:5]-1")
rxn_yne = AllChem.ReactionFromSmarts("[C:1]=[C:2]-[C:3]=[C:4].[C:5]#[C:6]>>[C:1]1-[C:2]=[C:3]-[C:4]-[C:6]=[C:5]-1")


def run_pair(dk, dsmi, dsym, pk, psmi, psym, ct):
    d = Chem.MolFromSmiles(dsmi); p = Chem.MolFromSmiles(psmi)
    rx = rxn_yne if "#" in psmi.split("C(=O)")[0][:3] else rxn_ene
    # map the diene's C1 (atom 0) and the dienophile's alkene atoms explicitly
    prods, first = set(), None
    for ps in rx.RunReactants((d, p)):
        q = ps[0]
        Chem.SanitizeMol(q)
        for at in q.GetAtoms():
            if at.HasProp("old_mapno"): at.SetIntProp("mapno", at.GetIntProp("old_mapno"))
        prods.add(Chem.MolToSmiles(q))
        if first is None: first = q
    prods = sorted(prods)
    if len(prods) > 1:  # unsymmetrical pairs give two orientations
        assert not (dsym or psym), (dk, pk, prods)
    base = Chem.Mol(first)
    opts = StereoEnumerationOptions(onlyUnassigned=True, unique=True)
    isomers = list(EnumerateStereoisomers(base, options=opts))
    centers = Chem.FindMolChiralCenters(base, includeUnassigned=True, useLegacyImplementation=False)
    if len(isomers) == 1 or len(centers) == 1:   # achiral, or one new stereocenter: racemic, drawn without stereo
        return Chem.MolFromSmiles(prods[0]), ("racemic" if len(centers) == 1 else "")
    best, note = None, ""
    for iso in isomers:
        mh = embed(iso)
        if mh is None: continue
        mp = {at.GetIntProp("mapno"): at.GetIdx() for at in mh.GetAtoms() if at.HasProp("mapno")}
        ok_ring = [mp[k] for k in (1, 2, 3, 4, 6, 5)]
        c2, c3 = mp[2], mp[3]
        dc = [mp[5], mp[6]]
        subs = []
        for a in dc:
            heavy = [n.GetIdx() for n in mh.GetAtomWithIdx(a).GetNeighbors() if n.GetSymbol() != "H" and n.GetIdx() not in ok_ring]
            subs.append(heavy[0] if heavy else None)
        ri = mh.GetRingInfo()
        six = [list(r) for r in ri.AtomRings()]
        verdict = {}
        if all(s is not None for s in subs) and ct:
            X = mh.GetConformer().GetPositions()
            P = X[ok_ring]; c0 = P.mean(0); _, _, vt = np.linalg.svd(P - c0); nrm = vt[2]
            def up(a, sub):
                hs = [n.GetIdx() for n in mh.GetAtomWithIdx(a).GetNeighbors() if n.GetSymbol() == "H"]
                return (X[sub] - X[a]) @ nrm > (X[hs[0]] - X[a]) @ nrm
            same = up(dc[0], subs[0]) == up(dc[1], subs[1])
            verdict["ct"] = "cis" if same else "trans"
        alkyne = "#" in psmi[:3]
        if dk in ("cpd", "chd") and not alkyne:
            # bridge atoms: ring atoms of the diene not in the cyclohexene ring
            X = mh.GetConformer().GetPositions()
            bridge = [n.GetIdx() for a in (mp[1], mp[4]) for n in mh.GetAtomWithIdx(a).GetNeighbors()
                      if n.GetSymbol() == "C" and n.GetIdx() not in ok_ring]
            def ewg(x):
                at = mh.GetAtomWithIdx(x)
                return at.GetSymbol() == "C" and any(mh.GetBondBetweenAtoms(x, n.GetIdx()).GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE) and n.GetSymbol() in "ON" for n in at.GetNeighbors())
            sub_atoms = [s for s in subs if s is not None and ewg(s)] or [s for s in subs if s is not None]
            if not sub_atoms: sub_atoms = None
            mid_cc = X[[c2, c3]].mean(0)
            br = X[bridge].mean(0)
            if sub_atoms is None:
                verdict["endo"] = True
            else:
                dcc = np.mean([np.linalg.norm(X[s] - mid_cc) for s in sub_atoms]); dbr = np.mean([np.linalg.norm(X[s] - br) for s in sub_atoms])
                verdict["endo"] = bool(dcc < dbr)
        want_ct = ct
        good = (want_ct is None or verdict.get("ct") == want_ct) and (dk not in ("cpd", "chd") or alkyne or verdict.get("endo"))
        if good:
            best = iso; note = ("cis" if want_ct == "cis" else "trans" if want_ct == "trans" else "")
            if dk in ("cpd", "chd") and not alkyne: note = (note + ", endo").strip(", ")
            break
    assert best is not None, (dk, pk)
    return best, note


for (dk, dsmi, dname, dsym), (pk, psmi, pname, psym, good, ct) in itertools.product(DIENES, DIENOPHILES):
    if not (dsym or psym):
        out["pairs"][dk + "+" + pk] = {"skip": True}
        continue
    if dk in ("cpd", "chd") and pk in ("cyclohexene",):
        out["pairs"][dk + "+" + pk] = {"skip": True}
        continue
    m, note = run_pair(dk, dsmi, dsym, pk, psmi, psym, ct)
    smi = Chem.MolToSmiles(m)
    mirror = Chem.MolToSmiles(Chem.MolFromSmiles(smi.replace("@@", "!").replace("@", "@@").replace("!", "@")))
    if "@" in smi and mirror != smi:
        note = (note + "; racemic, one enantiomer drawn").strip("; ")
    if pk == "ethylene": note = note.replace("endo", "").strip(", ")
    out["pairs"][dk + "+" + pk] = {"smiles": smi, "formula": rdMolDescriptors.CalcMolFormula(m), "note": note,
                                   "svg": draw(m, "Diels–Alder product of " + dname + " and " + pname)}
    print(f"{dk:10s} + {pk:14s} -> {smi:45s} {note}")

# the textbook example: 1,3-butadiene + 3-buten-2-one -> 3-cyclohexenyl methyl ketone
assert Chem.MolToSmiles(Chem.MolFromSmiles(out["pairs"]["butadiene+butenone"]["smiles"])) == Chem.MolToSmiles(Chem.MolFromSmiles("CC(=O)C1CC=CCC1"))

# ---- 2. s-cis / s-trans dihedral scans ----
def scan(smi, name, key):
    """MMFF relaxed scan of the C=C-C=C dihedral, 0 to 180 degrees. A single sweep that starts each angle from the last
    geometry can stay stuck in a strained shape and then snap (the review found an 18 kJ/mol drop between neighbors for
    the Z,Z diene), so each angle takes the lowest energy of a forward sweep, a backward sweep and 6 fresh embeddings."""
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    p = AllChem.ETKDGv3(); p.randomSeed = 11
    AllChem.EmbedMolecule(m, p); AllChem.MMFFOptimizeMolecule(m)
    patt = Chem.MolFromSmarts("[CX3]=[CX3]-[CX3]=[CX3]")
    ids = m.GetSubstructMatch(patt)
    props = AllChem.MMFFGetMoleculeProperties(m)
    angles = list(range(0, 181, 10))
    def relax(mol, ang):
        conf = mol.GetConformer(); rdMolTransforms.SetDihedralDeg(conf, *ids, float(ang))
        ff = AllChem.MMFFGetMoleculeForceField(mol, props); ff.MMFFAddTorsionConstraint(*ids, False, float(ang), float(ang), 1e5)
        ff.Minimize(maxIts=5000)
        return AllChem.MMFFGetMoleculeForceField(mol, props).CalcEnergy(), mol.GetConformer().GetPositions().copy()
    best = {}
    def keep(ang, e, X):
        if ang not in best or e < best[ang][0]: best[ang] = (e, X)
    for order in (angles, angles[::-1]):   # the two sweeps
        mm = Chem.Mol(m)
        for ang in order: keep(ang, *relax(mm, ang))
    for seed in range(6):                    # fresh starting shapes at every angle
        mm = Chem.Mol(m); q = AllChem.ETKDGv3(); q.randomSeed = 100 + seed; AllChem.EmbedMolecule(mm, q); AllChem.MMFFOptimizeMolecule(mm)
        for ang in angles: keep(ang, *relax(Chem.Mol(mm), ang))
    rows = []
    for ang in angles:
        e, X = best[ang]
        rows.append({"deg": ang, "kcal": e, "d14": float(np.linalg.norm(X[ids[0]] - X[ids[3]])),
                     "xyz": [[a.GetSymbol()] + [round(float(v), 3) for v in X[a.GetIdx()]] for a in m.GetAtoms()]})
    emin = min(r["kcal"] for r in rows)
    for r in rows:
        r["kJ"] = round((r["kcal"] - emin) * 4.184, 2); del r["kcal"]
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()] for b in m.GetBonds()]
    out["scan"][key] = {"name": name, "ids": list(ids), "bonds": bonds, "rows": rows}
    jumps = max(abs(a["kJ"] - b["kJ"]) for a, b in zip(rows, rows[1:]))
    print(f"scan {key}: s-cis (0 deg) {rows[0]['kJ']:.1f} kJ/mol, d14 {rows[0]['d14']:.2f} A; s-trans {rows[-1]['kJ']:.1f} kJ/mol; top {max(r['kJ'] for r in rows):.1f} kJ/mol at {max(rows, key=lambda r: r['kJ'])['deg']} deg; largest step {jumps:.1f} kJ/mol")


scan("C=CC=C", "1,3-butadiene", "butadiene")
scan("C/C=C/C=C/C", "(2E,4E)-2,4-hexadiene", "ee")
scan("C/C=C\\C=C/C", "(2Z,4Z)-2,4-hexadiene", "zz")
zz = Chem.MolFromSmiles("C/C=C\\C=C/C"); rdCIPLabeler.AssignCIPLabels(zz)
assert sorted(b.GetProp("_CIPCode") for b in zz.GetBonds() if b.HasProp("_CIPCode")) == ["Z", "Z"]
ee = Chem.MolFromSmiles("C/C=C/C=C/C"); rdCIPLabeler.AssignCIPLabels(ee)
assert sorted(b.GetProp("_CIPCode") for b in ee.GetBonds() if b.HasProp("_CIPCode")) == ["E", "E"]

# ---- 3. endo and exo adducts in 3D ----
endo_smi = out["pairs"]["cpd+maleic"]["smiles"]
base = Chem.MolFromSmiles(endo_smi)
for iso in EnumerateStereoisomers(Chem.MolFromSmiles(Chem.MolToSmiles(base, isomericSmiles=False))):
    mh = embed(iso)
    if mh is None: continue
    X = mh.GetConformer().GetPositions()
    s = Chem.MolToSmiles(iso)
    # classify: anhydride carbonyl carbons closer to the C=C bridge (endo) or to the CH2 bridge (exo)
    dbl = [b for b in mh.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE and b.GetBeginAtom().GetSymbol() == "C" and b.GetEndAtom().GetSymbol() == "C"][0]
    ch2 = [a.GetIdx() for a in mh.GetAtoms() if a.GetSymbol() == "C" and a.GetTotalNumHs(includeNeighbors=True) == 2][0]
    co = [a.GetIdx() for a in mh.GetAtoms() if a.GetSymbol() == "C" and any(n.GetSymbol() == "O" and mh.GetBondBetweenAtoms(a.GetIdx(), n.GetIdx()).GetBondType() == Chem.BondType.DOUBLE for n in a.GetNeighbors())]
    mid = X[[dbl.GetBeginAtomIdx(), dbl.GetEndAtomIdx()]].mean(0)
    dcc = np.mean([np.linalg.norm(X[c] - mid) for c in co]); dch2 = np.mean([np.linalg.norm(X[c] - X[ch2]) for c in co])
    kind = "endo" if dcc < dch2 else "exo"
    if kind in out["endoexo"]: continue
    if not Chem.MolFromSmiles(s).GetNumAtoms(): continue
    # only the meso-type isomers with both anhydride bonds on one face form a 5-ring; others fail to embed sensibly
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()] for b in mh.GetBonds()]
    # frame: z along the C=C bond, y from the C=C toward the CH2 bridge
    za = X[dbl.GetEndAtomIdx()] - X[dbl.GetBeginAtomIdx()]; za /= np.linalg.norm(za)
    up = X[ch2] - mid; ya = up - (up @ za) * za; ya /= np.linalg.norm(ya); xa = np.cross(ya, za)
    Xc = X - X.mean(0); Xf = np.stack([Xc @ xa, Xc @ ya, Xc @ za], 1)
    out["endoexo"][kind] = {"smiles": s, "d_CO_to_CC": round(float(dcc), 2), "d_CO_to_CH2": round(float(dch2), 2),
                            "atoms": [[a.GetSymbol()] + [round(float(v), 3) for v in Xf[a.GetIdx()]] for a in mh.GetAtoms()], "bonds": bonds,
                            "svg": draw(iso, kind + " adduct of cyclopentadiene and maleic anhydride")}
    print(kind, s, f"C=O carbons to C=C {dcc:.2f} A, to CH2 {dch2:.2f} A")
assert set(out["endoexo"]) == {"endo", "exo"}
assert out["pairs"]["cpd+maleic"]["smiles"] == out["endoexo"]["endo"]["smiles"]

# ---- 4. polymer segments ----
POLY = [  # key, name, repeat unit (left-to-right, main chain atoms 0..3), Z/E
    ("pbd_z", "cis-polybutadiene", "1,3-butadiene", "C/C=C\\C", "Z"),
    ("pbd_e", "trans-polybutadiene", "1,3-butadiene", "C/C=C/C", "E"),
    ("rubber", "natural rubber (Z-polyisoprene)", "isoprene", "C/C(C)=C\\C", "Z"),
    ("gutta", "gutta-percha (E-polyisoprene)", "isoprene", "C/C(C)=C/C", "E"),
    ("neoprene", "neoprene (Z-polychloroprene)", "chloroprene", "C/C(Cl)=C/C", "Z"),
    ("phenyl", "poly(2-phenyl-1,3-butadiene), Problem 14-11", "2-phenyl-1,3-butadiene", "CC(c1ccccc1)=CC", None),
]
for key, name, mono, unit, ez in POLY:
    smi = unit + unit[1:] + unit[1:]   # three units joined through their CH2 ends: C...C + ...
    smi = unit + "".join(unit[1:] if i else "" for i in range(2))
    # build explicitly: CH3-[unit]-[unit]-[unit]-CH3 with each unit = CH2-C(R)=CH-CH2
    core = unit[1:]  # "/C(R)=C\C"
    smi = "C" + "C" + core + "C" + core + "C" + core.rstrip("C") + "C"
    smi = "CC" + core + "C" + core + "C" + core
    m = Chem.MolFromSmiles(smi); assert m is not None, smi
    rdCIPLabeler.AssignCIPLabels(m)
    labs = [b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode")]
    assert labs == ([ez] * 3 if ez else []), (key, smi, labs)
    out["polymers"][key] = {"name": name, "monomer": mono, "ez": ez, "smiles": smi, "svg": draw(m, name + ", three repeat units")}
    print(f"polymer {key:9s} {smi}  {labs}")

json.dump(out, open("structures.json", "w"))
