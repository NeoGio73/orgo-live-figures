"""Shared drawing helpers for the section pages from Chapter 18 on (RDKit).
Copied from ../ch16/common16.py, with charged oxygen and magnesium labels that
draw formal charges circled (⊖, ⊕), the user's convention:
  [Om] -> O with a circled minus (alkoxide, phenoxide), [Sm] -> S with a circled
  minus (thiolate), [Ox] -> OH2 with a circled plus (oxonium), [Mb] -> MgBr.
The circled charge is drawn as an SVG circle with a line (two for plus), so it
needs no special font glyph.

draw(smiles, name): an SVG skeletal structure with currentColor ink.
Charged groups that would need formal charges are written as condensed labels
instead, so no drawing shows an uncircled charge: in a SMILES string,
  [Nh]  -> "NO2" label (nitro), [Sh] -> "SO3H" label, [Th] -> "CO2H" label is not
  needed (carboxylic acids are drawn in full).
The placeholder atoms are dummy atoms whose atomLabel is set before drawing.
formula(smiles) gives the molecular formula with the placeholders expanded.
"""
import re
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

LABELS = {"[Nh]": ("NO<sub>2</sub>", "[N+]([O-])(=O)"), "[Sh]": ("SO<sub>3</sub>H", "S(=O)(=O)(O)"),
          "[Om]": ("O", "[O-]"), "[Ox]": ("OH<sub>2</sub>", "[OH2+]"), "[Sm]": ("S", "[S-]"), "[Mb]": ("MgBr", "[Mg]Br"),
          "[Ts]": ("OTos", "OS(=O)(=O)c1ccc(C)cc1"), "[Tm]": ("OSi(CH<sub>3</sub>)<sub>3</sub>", "O[Si](C)(C)C"),
          "[Qp]": ("OPP", "OP(=O)(O)OP(=O)(O)O"), "[Qs]": ("SCoA", "S"),   # OPP = diphosphate, as in the textbook; SCoA formula counted as SH
          "[Qd]": ("DMT", "C(c1ccccc1)(c1ccc(OC)cc1)(c1ccc(OC)cc1)"),   # all three rings as branches: the next atom bonds to the central carbon   # 4,4'-dimethoxytrityl, as in the textbook
          "[Qi]": ("silica", "[SiH3]"), "[Qn]": ("DNA", "[H]"), "[Qr]": ("tRNA", "[H]"), "[Qg]": ("sugar", "[H]"),
          "[Qa]": ("SACP", "S"), "[Qz]": ("Enz", "[H]"), "[Ra]": ("R", "C"), "[Rb]": ("R'", "C"),
          "[Qe]": (" ", "[H]"), "[Qm]": ("Ru", "[Ru]"), "[Qt]": ("Ti", "[Ti]")}   # [Qe]: the chain continues, drawn as a wavy bond (a polymer drawn as a segment); Ru = the metathesis catalyst's metal; Ti = the Ziegler–Natta titanium   # SACP = acyl carrier protein (formula counted as SH); Enz = the enzyme   # stand-ins for a support or the rest of a chain: formula not meaningful


CHARGE = {"[Om]": -1, "[Sm]": -1, "[Ox]": 1}


def _labelled(smiles):
    s, marks = smiles, []
    for tag, (lab, _real) in LABELS.items():
        while tag in s:
            s = s.replace(tag, f"[{len(marks) + 1}*]", 1)
            marks.append((lab, CHARGE.get(tag, 0)))
    m = Chem.MolFromSmiles(s)
    assert m is not None, smiles
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0 and a.GetIsotope():
            a.SetProp("atomLabel", marks[a.GetIsotope() - 1][0]); a.SetIntProp("fc", marks[a.GetIsotope() - 1][1]); a.SetIsotope(0)
    return m


def real(smiles):
    s = smiles
    for tag, (_lab, r) in LABELS.items():
        if r: s = s.replace(tag, r)
    m = Chem.MolFromSmiles(s)
    assert m is not None, smiles
    return m


def formula(smiles):
    return rdMolDescriptors.CalcMolFormula(real(smiles))


def draw(smiles, name, scale=30, hl=None, wedge_terminal=False, zigzag=False, coordgen=False, chiral_h=False, all_h=False, layout_from=None):
    """SVG of the structure; every formal charge is drawn circled. hl: atom indices to highlight.
    wedge_terminal: put each chirality center's wedge or hash on its bond to a one-atom branch (a methyl), as
    textbooks draw tactic polymers, instead of wherever RDKit puts it.
    zigzag: lay a chain whose every branch is one atom (a polypropylene segment) out as a regular zigzag, each
    branch pointing straight out from its vertex, so the wedges and hashes read as in Figure 31.2.
    coordgen: lay out the 2D structure with CoordGen, which draws bridged ring systems (morphine) far more cleanly.
    chiral_h: draw the hydrogen on each chirality center, so the wedge or hash shows all four groups (R/S practice).
    all_h: draw every hydrogen with its bond (a line-bond structure of CH4, NH3, H2O, CH3OH...).
    layout_from: a SMILES with the same atoms in the same order (a resonance partner): its 2D layout is used, so the
    forms are drawn atom for atom alike and only the bonds and charges move."""
    m = _labelled(smiles)
    if all_h:
        m = Chem.AddHs(m)
    elif chiral_h:
        m = Chem.AddHs(m, onlyOnAtoms=tuple(a.GetIdx() for a in m.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED))
    Chem.Kekulize(m, clearAromaticFlags=True)   # keep the drawn double bonds as written
    fcs = {}
    for a in m.GetAtoms():
        if a.HasProp("fc") and a.GetIntProp("fc"):
            fcs[a.GetIdx()] = a.GetIntProp("fc")
        elif a.GetFormalCharge():
            fcs[a.GetIdx()] = a.GetFormalCharge()
            h = a.GetTotalNumHs(); a.SetFormalCharge(0); a.SetNoImplicit(True); a.SetNumExplicitHs(h)
    m.UpdatePropertyCache(strict=False)
    if zigzag:
        ends = [x.GetIdx() for x in m.GetAtoms() if x.GetAtomicNum() == 0]
        chain, prev, cur = [ends[0]], -1, ends[0]
        while True:
            nxt = [n.GetIdx() for n in m.GetAtomWithIdx(cur).GetNeighbors() if n.GetIdx() != prev and (n.GetDegree() > 1 or n.GetAtomicNum() == 0)]
            if not nxt: break
            prev, cur = cur, nxt[0]; chain.append(cur)
        conf = Chem.Conformer(m.GetNumAtoms()); pos = {}
        for k, i in enumerate(chain): pos[i] = (k * 1.3, 0.75 * (k % 2))
        for i in chain:
            for n in m.GetAtomWithIdx(i).GetNeighbors():
                if n.GetIdx() not in pos: pos[n.GetIdx()] = (pos[i][0], pos[i][1] + (1.5 if pos[i][1] > 0 else -1.5))
        assert len(pos) == m.GetNumAtoms(), name
        from rdkit.Geometry import Point3D
        for i, (x, y) in pos.items(): conf.SetAtomPosition(i, Point3D(x, y, 0.0))
        m.RemoveAllConformers(); m.AddConformer(conf)
    if coordgen:
        from rdkit.Chem import rdDepictor
        rdDepictor.SetPreferCoordGen(True); rdDepictor.Compute2DCoords(m); rdDepictor.SetPreferCoordGen(False)
    if layout_from:
        from rdkit.Chem import rdDepictor
        lsmi, _, sh = layout_from.partition("|")   # "SMILES|1": each atom takes the place of the next one (the other Kekulé form of a ring)
        t = _labelled(lsmi); Chem.Kekulize(t, clearAromaticFlags=True); rdDepictor.Compute2DCoords(t)
        assert t.GetNumAtoms() == m.GetNumAtoms(), (name, "layout_from needs the same atoms")
        if not m.GetNumConformers(): rdDepictor.Compute2DCoords(m)
        c, ct, n, k = m.GetConformer(), t.GetConformer(), m.GetNumAtoms(), int(sh or 0)
        for i in range(n): c.SetAtomPosition(i, ct.GetAtomPosition((i + k) % n))
    m = rdMolDraw2D.PrepareMolForDrawing(m, kekulize=False, addChiralHs=True)
    for a in m.GetAtoms():   # chain-continues ends ([Qe]): no label, and the bond to them drawn wavy
        if a.HasProp("atomLabel") and a.GetProp("atomLabel") == " ":
            for b in a.GetBonds(): b.SetBondDir(Chem.BondDir.UNKNOWN)
    if wedge_terminal:
        for b in m.GetBonds():
            if b.GetBondDir() in (Chem.BondDir.BEGINWEDGE, Chem.BondDir.BEGINDASH): b.SetBondDir(Chem.BondDir.NONE)
        conf = m.GetConformer()
        for a in m.GetAtoms():
            if a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED: continue
            br = [b for b in a.GetBonds() if b.GetOtherAtom(a).GetDegree() == 1 and b.GetOtherAtom(a).GetAtomicNum() > 1]
            assert br, name
            Chem.WedgeBond(br[0], a.GetIdx(), conf)
    d = rdMolDraw2D.MolDraw2DSVG(-1, -1)
    o = d.drawOptions()
    o.prepareMolsBeforeDrawing = False
    o.fixedBondLength = scale; o.padding = 0.2; o.bondLineWidth = 2; o.minFontSize = 14
    o.useBWAtomPalette(); o.clearBackground = False
    if sum(1 for a in m.GetAtoms() if a.GetAtomicNum() != 1) <= 3: o.explicitMethyl = True
    if hl:
        o.setHighlightColour((0.05, 0.43, 0.47, 0.35)); o.highlightRadius = 0.45
        d.DrawMolecule(m, highlightAtoms=list(hl), highlightBonds=[])
    else:
        d.DrawMolecule(m)
    d.FinishDrawing()
    svg = re.sub(r"<\?xml[^>]*\?>\s*", "", d.GetDrawingText()).replace("#000000", "currentColor")
    assert "+" not in re.sub(r"<[^>]+>", "", svg), name   # no uncircled charge text
    marks, pts = "", []
    for i, fc in fcs.items():
        a = m.GetAtomWithIdx(i)
        p = d.GetDrawCoords(i)
        lab = re.sub(r"<[^>]+>", "", a.GetProp("atomLabel")) if a.HasProp("atomLabel") else ("" if a.GetAtomicNum() == 6 else a.GetSymbol() + "H" * a.GetTotalNumHs())
        import math
        angs = sorted(math.atan2(d.GetDrawCoords(nb.GetIdx()).y - p.y, d.GetDrawCoords(nb.GetIdx()).x - p.x) for nb in a.GetNeighbors())
        if len(angs) >= 2:   # in the widest gap between its bonds, the upper one when gaps tie
            gaps = [((angs[(k + 1) % len(angs)] - angs[k]) % (2 * math.pi) or 2 * math.pi, angs[k]) for k in range(len(angs))]
            gmax = max(g for g, _ in gaps)
            g, a0 = min((x for x in gaps if x[0] > 0.9 * gmax), key=lambda x: math.sin(x[1] + x[0] / 2))
            t = a0 + g / 2
            dist = 13 if not lab else 14 + 2.5 * (len(lab) - 1)
            x, y = p.x + dist * math.cos(t), p.y + dist * math.sin(t)
        elif lab:            # one bond: beyond the label, away from the bond, lifted a little when the bond is level
            q = d.GetDrawCoords(a.GetNeighbors()[0].GetIdx()) if angs else None
            ax, ay = (p.x - q.x, p.y - q.y) if q else (1.0, -1.0)
            L = (ax * ax + ay * ay) ** 0.5 or 1; ax, ay = ax / L, ay / L
            right = ax > -0.3
            x = p.x + (9 + 6.5 * (len(lab) - 1) if right else -9)
            y = p.y + (12 if ay > 0.75 else -12)   # below only when the label hangs straight down
        else:
            x, y = p.x + 9, p.y - 9
        # if the mark would sit on a bond line or another mark (crowded phosphates), move it round its atom to the clearest spot
        segs = [((d.GetDrawCoords(b.GetBeginAtomIdx()).x, d.GetDrawCoords(b.GetBeginAtomIdx()).y), (d.GetDrawCoords(b.GetEndAtomIdx()).x, d.GetDrawCoords(b.GetEndAtomIdx()).y)) for b in m.GetBonds()]
        def seg_d(px, py, s):
            (x1, y1), (x2, y2) = s; vx, vy = x2 - x1, y2 - y1; L2 = vx * vx + vy * vy or 1e-9
            tt = max(0.0, min(1.0, ((px - x1) * vx + (py - y1) * vy) / L2)); return math.hypot(px - x1 - tt * vx, py - y1 - tt * vy)
        others = [(d.GetDrawCoords(k).x, d.GetDrawCoords(k).y) for k in range(m.GetNumAtoms()) if k != i and (m.GetAtomWithIdx(k).GetAtomicNum() != 6 or m.GetAtomWithIdx(k).HasProp("atomLabel"))]
        def clear(px, py): return min([seg_d(px, py, s) for s in segs] + [math.hypot(px - ox, py - oy) - 4 for ox, oy in others] + [math.hypot(px - qx, py - qy) - 6 for qx, qy in pts] + [99.0])
        if clear(x, y) < 7.5:
            rad = max(13.0, math.hypot(x - p.x, y - p.y))
            x, y = max(((p.x + rad * math.cos(k * math.pi / 12), p.y + rad * math.sin(k * math.pi / 12)) for k in range(24)), key=lambda c: clear(*c))
        pts.append((x, y))
        marks += f'<circle cx="{x:.1f}" cy="{y:.1f}" r="6" fill="none" stroke="currentColor" stroke-width="1.3"/>'
        marks += f'<line x1="{x - 3.3:.1f}" y1="{y:.1f}" x2="{x + 3.3:.1f}" y2="{y:.1f}" stroke="currentColor" stroke-width="1.5"/>'
        if fc > 0:
            marks += f'<line x1="{x:.1f}" y1="{y - 3.3:.1f}" x2="{x:.1f}" y2="{y + 3.3:.1f}" stroke="currentColor" stroke-width="1.5"/>'
    if marks:   # widen the view box so a mark at the edge is not cut off
        vb = re.search(r"viewBox='([\d.\s-]+)'", svg)
        x0, y0, w, h = map(float, vb.group(1).split())
        # 12 px all round, and more where a mark (radius 6) would still reach the edge, as beside a one-atom ion
        l = max(12.0, x0 - min(px for px, _ in pts) + 9); r = max(12.0, max(px for px, _ in pts) + 9 - (x0 + w))
        t = max(12.0, y0 - min(py for _, py in pts) + 9); b = max(12.0, max(py for _, py in pts) + 9 - (y0 + h))
        svg = svg.replace(vb.group(0), f"viewBox='{x0 - l:g} {y0 - t:g} {w + l + r:g} {h + t + b:g}'", 1)
        svg = re.sub(r"width='([\d.]+)px' height='([\d.]+)px'", lambda mm: f"width='{float(mm.group(1)) + l + r:g}px' height='{float(mm.group(2)) + t + b:g}px'", svg, 1)
        svg = re.sub(r"<rect style='opacity:1.0;fill:#FFFFFF[^>]*>", "", svg)
        svg = svg.replace("</svg>", marks + "</svg>")
    return svg.replace("<svg ", f'<svg role="img" aria-label="{name}" ', 1)


def entry(smiles, name, hl=None, wedge_terminal=False, zigzag=False, coordgen=False, chiral_h=False, all_h=False, layout_from=None, **kw):
    e = {"name": name, "smiles": smiles, "formula": formula(smiles), "svg": draw(smiles, name, hl=hl, wedge_terminal=wedge_terminal, zigzag=zigzag, coordgen=coordgen, chiral_h=chiral_h, all_h=all_h, layout_from=layout_from)}
    e.update(kw)
    return e
