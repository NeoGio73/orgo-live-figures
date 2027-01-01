"""Fischer projections and Haworth projections of sugars, computed from SMILES (RDKit), for the
Chapter 25 section pages. Same entry format as molsvg.entry: {name, smiles, formula, svg}.

Nothing is typed in by hand: a 3D model of the molecule (ETKDG) decides every left/right and up/down.
  fischer(smiles, name): open-chain sugar, carbonyl end at the top. At each stereocenter, with the chain
    neighbours U (up) and D (down) pointing away from the viewer and the two other groups toward the viewer,
    the group g with (u x d) . g < 0 is drawn on the right.
  haworth(smiles, name): pyranose or furanose ring, ring oxygen at the back right (pyranose) or back
    (furanose), the anomeric carbon on the right. The ring normal n is taken so that O -> C1 -> C2 ... runs
    clockwise seen from +n (as drawn); of the two groups on a ring carbon, the one further along n is "up".
SVG ink is currentColor; subscripts as tspans.
"""
import re
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors

FONT = "font-family='Helvetica, Arial, sans-serif' font-size='15'"


def _mol3d(smiles, seed=7):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(m, randomSeed=seed) == 0, smiles
    return m, m.GetConformer().GetPositions()


def _label(m, center, nb, rname=None):
    """Condensed text for the group on atom nb, seen from center."""
    a = m.GetAtomWithIdx(nb)
    s = a.GetSymbol()
    heavy = [x for x in a.GetNeighbors() if x.GetIdx() != center and x.GetSymbol() != "H"]
    nh = sum(1 for x in a.GetNeighbors() if x.GetSymbol() == "H")
    if s == "H": return "H"
    if s in ("F", "Cl", "Br", "I"): return s
    if s == "O":
        if not heavy: return "OH" if nh else "O"
        c = heavy[0]
        if c.GetSymbol() == "C" and c.GetDegree() == 4 and sum(1 for x in c.GetNeighbors() if x.GetSymbol() == "H") == 3: return "OCH3"
        if c.GetSymbol() == "C" and any(b.GetBondType() == Chem.BondType.DOUBLE for b in c.GetBonds()) and c.GetDegree() == 3 \
                and sum(1 for x in c.GetNeighbors() if x.GetSymbol() == "H") == 0:
            cc = [x for x in c.GetNeighbors() if x.GetSymbol() == "C"]
            if cc and sum(1 for x in cc[0].GetNeighbors() if x.GetSymbol() == "H") == 3: return "OAc"
        return rname or "OR"
    if s == "N":
        if nh == 2: return "NH2"
        if heavy and heavy[0].GetSymbol() == "C": return "NHAc"
        return "NHR"
    if s == "C":
        os_ = [x for x in a.GetNeighbors() if x.GetSymbol() == "O"]
        dbl = any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(a).GetSymbol() == "O" for b in a.GetBonds())
        if dbl and nh == 1: return "CHO"
        if dbl and any(x.GetTotalNumHs(includeNeighbors=True) == 1 for x in os_ if x.GetIdx() != center): return "CO2H"
        if nh == 2 and len(os_) == 1:
            o = os_[0]
            if sum(1 for x in o.GetNeighbors() if x.GetSymbol() == "H"): return "CH2OH"
            r_ = [x for x in o.GetNeighbors() if x.GetIdx() != nb]
            if r_ and r_[0].GetSymbol() == "C":
                h3 = sum(1 for x in r_[0].GetNeighbors() if x.GetSymbol() == "H")
                if h3 == 3: return "CH2OCH3"
                if any(b.GetBondType() == Chem.BondType.DOUBLE for b in r_[0].GetBonds()) and \
                        any(sum(1 for y in x.GetNeighbors() if y.GetSymbol() == "H") == 3 for x in r_[0].GetNeighbors() if x.GetSymbol() == "C"):
                    return "CH2OAc"
            if r_ and r_[0].GetSymbol() == "Si": return "CH2OSiR3"
            return "CH2OR" if rname is None else "CH2" + rname
        if nh == 3: return "CH3"
        ss = [x for x in a.GetNeighbors() if x.GetSymbol() == "S"]
        if nh == 2 and len(os_) == 0 and ss and ss[0].GetTotalNumHs() == 1: return "CH2SH"
        if nh == 2 and len(os_) == 0: return "CH3" if False else "CH2R"
    return rname or "R"


def _text(x, y, s, anchor="middle"):
    """SVG text with digits after a letter as subscripts."""
    parts = re.split(r"(?<=[A-Za-z)])(\d+)", s)
    out = ""
    for i, p in enumerate(parts):
        if not p: continue
        out += f"<tspan baseline-shift='sub' font-size='11'>{p}</tspan>" if i % 2 else p
    return f"<text x='{x:.1f}' y='{y:.1f}' text-anchor='{anchor}' dominant-baseline='central' {FONT} fill='currentColor'>{out}</text>"


def _wrap(body, x0, y0, w, h, name):
    return (f"<svg role='img' aria-label='{name}' xmlns='http://www.w3.org/2000/svg' width='{w:.0f}px' height='{h:.0f}px' "
            f"viewBox='{x0:.0f} {y0:.0f} {w:.0f} {h:.0f}'>{body}</svg>")


def _formula(smiles):
    return rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(smiles))


# ------------------------------------------------------------------ Fischer
def _chain(m):
    """Carbon chain of an open-chain sugar, carbonyl end first (the aldehyde carbon, or for a ketose the
    terminal carbon on the carbonyl side), as atom indices."""
    cs = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "C"]
    adj = {i: [n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors() if n.GetSymbol() == "C"] for i in cs}
    ends = [i for i in cs if len(adj[i]) == 1]
    best = None
    for s in ends:
        path, prev = [s], None
        while True:
            nx = [j for j in adj[path[-1]] if j != prev]
            if not nx: break
            prev = path[-1]; path.append(nx[0])
        if best is None or len(path) > len(best): best = path
    def carbonyl_pos(path):
        for k, i in enumerate(path):
            a = m.GetAtomWithIdx(i)
            if any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(a).GetSymbol() == "O" for b in a.GetBonds()): return k
        return len(path)
    f, r = carbonyl_pos(best), carbonyl_pos(best[::-1])
    if f == r:   # no carbonyl, or one at each end (alditols, aldaric acids): top = the end written first in the SMILES
        return best if best[0] < best[-1] else best[::-1]
    return best if f < r else best[::-1]


def fischer(smiles, name, hl=None):
    m, X = _mol3d(smiles)
    ch = _chain(m)
    rows = []
    for k, i in enumerate(ch):
        a = m.GetAtomWithIdx(i)
        if k == 0 or k == len(ch) - 1:
            rows.append(("end", _label(m, ch[1] if k == 0 else ch[-2], i)))
            continue
        U, D = ch[k - 1], ch[k + 1]
        others = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() not in (U, D)]
        if len(others) == 1:   # C=O of a ketose
            rows.append(("mid", "C=O")); continue
        u, d = X[U] - X[i], X[D] - X[i]
        ax = np.cross(u, d)
        g1, g2 = others
        right = g1 if ax @ (X[g1] - X[i]) < 0 else g2
        left = g2 if right == g1 else g1
        rows.append(("x", _label(m, i, left), _label(m, i, right)))
    # draw
    dy, arm = 44, 46
    body = ""; cx = 0.0
    n = len(rows)
    ys = [k * dy for k in range(n)]
    top_label, bot_label = rows[0][1], rows[-1][1]
    for k in range(n - 1):   # vertical bonds, cut short at the end labels and the C=O row
        y1 = ys[k] + (11 if rows[k][0] in ("end", "mid") else 0)
        y2 = ys[k + 1] - (11 if rows[k + 1][0] in ("end", "mid") else 0)
        body += f"<line x1='{cx}' y1='{y1:.1f}' x2='{cx}' y2='{y2:.1f}' stroke='currentColor' stroke-width='2'/>"
    for k, r in enumerate(rows):
        y = ys[k]
        if r[0] in ("end", "mid"):
            body += _text(cx, y, r[1])
        else:
            hlk = hl and (k in hl)
            col = " stroke='#0e6e78'" if hlk else " stroke='currentColor'"
            body += f"<line x1='{cx - arm:.1f}' y1='{y}' x2='{cx + arm:.1f}' y2='{y}'{col} stroke-width='2'/>"
            body += _text(cx - arm - 4, y, r[1], "end") + _text(cx + arm + 4, y, r[2], "start")
    w = 2 * (arm + 4 + 9 * max(len(r[1]) if r[0] == "x" else 0 for r in rows) + 12) + 20
    w = max(w, 140)
    return {"name": name, "smiles": smiles, "formula": _formula(smiles),
            "svg": _wrap(body, -w / 2, -22, w, ys[-1] + 44, name), "fischer": [list(r) for r in rows]}


# ------------------------------------------------------------------ Haworth
def _ring(m):
    ri = m.GetRingInfo()
    for r in ri.AtomRings():
        if len(r) in (5, 6) and any(m.GetAtomWithIdx(i).GetSymbol() == "O" for i in r):
            return list(r)
    raise ValueError("no sugar ring")


def _order(m, ring, anomeric=None):
    """Ring atoms in the order O, C1 (anomeric), C2, ... ."""
    O = [i for i in ring if m.GetAtomWithIdx(i).GetSymbol() == "O"][0]
    cand = [n.GetIdx() for n in m.GetAtomWithIdx(O).GetNeighbors() if n.GetIdx() in ring]
    def exo_O(i): return sum(1 for n in m.GetAtomWithIdx(i).GetNeighbors() if n.GetSymbol() == "O" and n.GetIdx() not in ring)
    c1 = anomeric if anomeric is not None else max(cand, key=exo_O)
    seq = [O, c1]
    while len(seq) < len(ring):
        nx = [n.GetIdx() for n in m.GetAtomWithIdx(seq[-1]).GetNeighbors() if n.GetIdx() in ring and n.GetIdx() not in seq]
        seq.append(nx[0])
    return seq


def haworth(smiles, name, rname=None, anomeric=None, ring_index=0):
    m, X = _mol3d(smiles)
    rings = [list(r) for r in m.GetRingInfo().AtomRings() if len(r) in (5, 6) and any(m.GetAtomWithIdx(i).GetSymbol() == "O" for i in r)]
    ring = rings[ring_index]
    seq = _order(m, ring, anomeric)
    P = X[seq]; c = P.mean(0)
    _, v = np.linalg.eigh((P - c).T @ (P - c)); nrm = v[:, 0]
    # clockwise O -> C1 -> C2 seen from +n
    t = sum(np.cross(P[k] - c, P[(k + 1) % len(P)] - c) @ nrm for k in range(len(P)))
    if t > 0: nrm = -nrm
    subs = []   # per ring carbon: (up label, down label)
    for i in seq[1:]:
        ex = [n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in ring]
        if len(ex) == 1: ex.append(None)
        g = sorted(ex, key=lambda j: -1e9 if j is None else (X[j] - X[i]) @ nrm, reverse=True)
        up, dn = g
        lab = lambda j: "" if j is None else _label(m, i, j, rname)
        subs.append((lab(up), lab(dn)))
    # geometry of the drawing: O back right, C1 right, then clockwise along the front
    if len(seq) == 6:
        pts = [(46, -26), (104, 8), (64, 46), (-12, 46), (-72, 8), (-22, -26)]   # O, C1..C5
    else:
        pts = [(30, -30), (104, 4), (52, 46), (-12, 46), (-58, 4)]               # O, C1..C4
    front = {(1, 2), (2, 3), (3, 4)}
    cy = sum(p[1] for p in pts) / len(pts)
    body = ""
    L = len(pts)
    def cut(xa, ya, xb, yb, d=10):
        ln = ((xb - xa) ** 2 + (yb - ya) ** 2) ** 0.5
        return xa + (xb - xa) * d / ln, ya + (yb - ya) * d / ln
    for k in range(L):
        a, b = k, (k + 1) % L
        (x1, y1), (x2, y2) = pts[a], pts[b]
        if a == 0: x1, y1 = cut(x1, y1, x2, y2)
        if b == 0: x2, y2 = cut(x2, y2, x1, y1)
        wdt = 5 if (a, b) in front else 2
        body += f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='currentColor' stroke-width='{wdt}' stroke-linecap='round'/>"
    body += _text(pts[0][0], pts[0][1], "O")
    ys = []
    for k, (up, dn) in enumerate(subs, start=1):
        x, y = pts[k]
        for lab, sgn in ((up, -1), (dn, 1)):
            if not lab: continue
            side = k in (1, L - 1)   # the anomeric carbon (right) and the last ring carbon (left)
            inner = not side and ((y < cy and sgn > 0) or (y > cy and sgn < 0))
            ln = 12 if inner else (30 if side and L == 5 else 24)
            body += f"<line x1='{x}' y1='{y}' x2='{x}' y2='{y + sgn * ln}' stroke='currentColor' stroke-width='2'/>"
            ty = y + sgn * (ln + 9); ys.append(ty)
            body += _text(x, ty, lab)
    xs = [p[0] for p in pts]
    x0, x1_ = min(xs) - 40, max(xs) + 40
    y0, y1_ = min(ys + [pts[0][1]]) - 14, max(ys + [p[1] for p in pts]) + 14
    return {"name": name, "smiles": smiles, "formula": _formula(smiles),
            "svg": _wrap(body, x0, y0, x1_ - x0, y1_ - y0, name), "haworth": {"ring": len(seq), "subs": subs}}


# ------------------------------------------------------------------ open-chain SMILES from a Fischer pattern
def chain_smiles(pattern, top="C=O", bottom="CO", groups=None):
    """Open-chain SMILES from a Fischer pattern, top (carbonyl end) to bottom.
    pattern: one character per stereocenter, 'R' = OH (or the group) on the right, 'L' = on the left.
    top: SMILES of the top carbon written toward the chain ("C=O" aldehyde -> O=C..., "C(=O)O" acid ...).
    bottom: SMILES of the end, written from the chain ("CO" = CH2OH, "C" = CH3, "C(=O)O" = CO2H).
    groups: optional list of substituent SMILES per stereocenter (default "O" = OH).
    Rule (checked against D-glyceraldehyde, PubChem 79014): U[C@H](X)D has X on the right."""
    tops = {"C=O": "O=C", "C(=O)O": "OC(=O)", "CO": "OC"}
    s = tops.get(top, top)
    for k, p in enumerate(pattern):
        g = (groups or [None] * len(pattern))[k] or "O"
        s += ("[C@H]" if p == "R" else "[C@@H]") + f"({g})"
    return s + bottom
