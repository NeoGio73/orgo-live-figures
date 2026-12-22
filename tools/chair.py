"""Chair cyclohexane drawings as small SVGs for the section-page tools (a {"name", "svg"} dict, like a molecule).

The drawing is a projection of a real chair (puckering slightly exaggerated, as textbooks draw it), so axial bonds are
vertical and every equatorial bond is parallel to the ring bonds one removed, automatically.

chair(subs, name, all_bonds=False, flip=False, numbers=False): subs maps ring carbon 1-6 to {"ax": label, "eq": label};
a label is drawn at the end of its bond ("" draws the bond with no label). all_bonds=True draws every axial bond (red) and
equatorial bond (blue). Ring carbons: C1 is the bottom-left apex (axial down), C4 the top-right apex (axial up); C2 is the
next carbon up from C1. flip=True draws the same molecule after a ring flip: every carbon moves one place around the
drawing (its up/down character swaps) and its axial and equatorial labels swap, staying on the same face of the ring.
The frontmost ring bond is drawn heavy. Digits in labels become subscripts.
"""
import numpy as np

def _frame():
    r, h = 1.25, 0.38
    C = np.array([[r * np.cos(np.radians(60 * k)), r * np.sin(np.radians(60 * k)), h * (1 if k % 2 else -1)] for k in range(6)])
    ax = np.array([[0, 0, 1 if k % 2 else -1] for k in range(6)], float)
    eq = []
    for k in range(6):
        o = C[k].copy(); o[2] = 0; o /= np.linalg.norm(o)
        eq.append(o * np.cos(np.radians(19.5)) - ax[k] * np.sin(np.radians(19.5)))
    t, s = np.radians(74), np.radians(50)
    Rz = np.array([[np.cos(s), -np.sin(s), 0], [np.sin(s), np.cos(s), 0], [0, 0, 1]])
    Rx = np.array([[1, 0, 0], [0, np.cos(t), -np.sin(t)], [0, np.sin(t), np.cos(t)]])
    R = Rx @ Rz
    def proj(P): Q = P @ R.T; return np.c_[-Q[:, 0], -Q[:, 1]], Q[:, 2]   # mirrored left-right; screen y down; depth
    c2, depth = proj(C); a2, _ = proj(C + ax); e2, _ = proj(C + np.array(eq))
    adir, edir = a2 - c2, e2 - c2
    start = int(np.argmax(c2[:, 1] - c2[:, 0]))   # bottom-left apex
    nb = [(start - 1) % 6, (start + 1) % 6]
    nxt = min(nb, key=lambda j: c2[j, 1])        # the neighbour higher on screen is C2
    step = nxt - start if abs(nxt - start) == 1 else (1 if nxt == (start + 1) % 6 else -1)
    order = [(start + step * i) % 6 for i in range(6)]   # order[k-1] = template atom for carbon k
    return c2, depth, adir, edir, order

C2D, DEPTH, ADIR, EDIR, ORDER = _frame()

def _lab(t):
    return "".join(f'<tspan baseline-shift="sub" font-size="9">{c}</tspan>' if c.isdigit() else c for c in t)

def chair(subs=None, name="", all_bonds=False, flip=False, numbers=False, size=1.0, L=0.62):
    subs = subs or {}
    pos = {k: ORDER[(k - 1 + (1 if flip else 0)) % 6] for k in range(1, 7)}   # template atom for carbon k
    if flip: subs = {k: {"ax": v.get("eq"), "eq": v.get("ax")} for k, v in subs.items()}
    S = 50.0
    P = {k: C2D[pos[k]] * S for k in pos}
    items, xs, ys = [], [], []
    def line(a, b, col="#222", w=2.0):
        items.append(f'<line x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}" stroke="{col}" stroke-width="{w}" stroke-linecap="round"/>')
        xs.extend([a[0], b[0]]); ys.extend([a[1], b[1]])
    def text(p, t, anchor, col="#222"):
        items.append(f'<text x="{p[0]:.1f}" y="{p[1] + 4:.1f}" text-anchor="{anchor}" font-size="12" font-family="sans-serif" fill="{col}">{_lab(t)}</text>')
        wdt = 7 * len(t)
        xs.extend([p[0] - (wdt if anchor == "end" else wdt / 2 if anchor == "middle" else 0), p[0] + (wdt if anchor == "start" else wdt / 2 if anchor == "middle" else 0)]); ys.extend([p[1] - 9, p[1] + 9])
    bonds = [(k, k % 6 + 1) for k in range(1, 7)]
    front = min(bonds, key=lambda b: DEPTH[pos[b[0]]] + DEPTH[pos[b[1]]])
    for a, b in bonds: line(P[a], P[b], w=3.6 if (a, b) == front else 2.0)
    for k in range(1, 7):
        for kind, d, col in (("ax", ADIR[pos[k]], "#c0392b"), ("eq", EDIR[pos[k]], "#2a6fb0")):
            lab = subs.get(k, {}).get(kind)
            if lab is None and not all_bonds: continue
            end = P[k] + d * S * L
            line(P[k], end, col=col if lab is None else "#222", w=1.8)
            if lab:
                u = d / np.linalg.norm(d); tp = P[k] + d * S * L + u * 9
                anc = "middle" if abs(u[0]) < 0.45 else ("start" if u[0] > 0 else "end")
                text(tp, lab, anc, "#222" if lab == "H" else "#c0611a")
        if numbers: text(P[k] + np.array([6, 14]), str(k), "start", "#888")
    x0, x1, y0, y1 = min(xs) - 6, max(xs) + 6, min(ys) - 6, max(ys) + 6
    w, h = x1 - x0, y1 - y0
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{x0:.1f} {y0:.1f} {w:.1f} {h:.1f}" width="{w * size:.0f}" height="{h * size:.0f}">' + "".join(items) + "</svg>"
    return {"name": name, "svg": svg}
