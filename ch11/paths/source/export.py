"""Build ch11/paths/path_data.js: the SN2 and E2 reaction paths of Chapter 11, taken from
the Computed Mechanism Animations project (github.com/NeoGio73/mechanism-animations,
Zenodo 10.5281/zenodo.24798890; content CC BY 4.0), where they were computed on the
author's own computer with ORCA 6.1.1 and pysisyphus:

  geometries and path   M06-2X-D3(0)/ma-def2-SVP, SMD solvent, true mass-weighted IRC
  energies on the path   DLPNO-CCSD(T)/ma-def2-TZVP single points, same solvent
  free energies          from each reaction's card (card.md)

Nothing is recomputed here: frames are thinned (evenly in distance moved), the
coupled-cluster curve is read off (frames without a coupled-cluster point are filled
by linear interpolation), and bond lengths are measured on the frames.
Run: MA_REPO=/path/to/mechanism-animations python3 export.py
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MA = os.environ.get("MA_REPO", "/home/claude/neogio73/mechanism-animations")
VIEWER = "https://neogio73.github.io/mechanism-animations/web/viewer/index.html?r="
CREDIT = ("An original companion figure for Chapter 11 of John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), "
          "free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. "
          "Not affiliated with or endorsed by OpenStax.")


def man(rid): return json.load(open(os.path.join(MA, "reactions", rid, "04_meshes", "manifest.json")))


def curve(m):
    E = [c for c in m["curves"] if c["key"].startswith("DLPNO")][0]["E_kJ"]
    idx = [i for i, e in enumerate(E) if e is not None]
    return np.interp(range(len(E)), idx, [E[i] for i in idx]).tolist(), len(E) - len(idx)


def pick(frames, its, n=70):
    """About n frames, evenly spaced in how far the atoms move, always keeping the TS."""
    X = [np.array(f["xyz"]) for f in frames]
    s = [0.0]
    for a, b in zip(X, X[1:]): s.append(s[-1] + float(np.sqrt(((a - b) ** 2).sum(1).mean())))
    targets = np.linspace(0, s[-1], n)
    keep = sorted(set(int(np.argmin(np.abs(np.array(s) - t))) for t in targets) | {its})
    return keep


def orient(frames, ref):
    """Turn all frames together: the reference frame's longest direction along x, flattest along y (toward the camera)."""
    F = [np.array(f, dtype=float) for f in frames]
    c = F[ref].mean(0); Y = F[ref] - c
    w, v = np.linalg.eigh(Y.T @ Y)
    R = np.stack([v[:, 2], v[:, 0], v[:, 1]], axis=1)
    if np.linalg.det(R) < 0: R[:, 1] *= -1
    return [((f - c) @ R).tolist() for f in F]


def d(f, a, b): return float(np.linalg.norm(np.array(f[a]) - np.array(f[b])))


def pm(x): return f"{x * 100:.0f}"


paths = []
# ---------- SN2: hydroxide + bromomethane (atoms: C0 Br1 O2 H3 (on O) H4-6) ----------
m = man("sn2_hydroxide_bromomethane_m062x"); E, nmiss = curve(m); its0 = m["ts_frame"]
keep = pick(m["frames"], its0)
frames = orient([m["frames"][i]["xyz"] for i in keep], keep.index(its0))
its = keep.index(its0); Es = [round(E[i], 1) for i in keep]
els = m["symbols"]
vals = [f"{pm(d(f, 0, 2))} / {pm(d(f, 0, 1))} pm" for f in frames]
ts = frames[its]
umb = []   # how far the carbon sits out of the plane of its three H atoms, + toward Br, − toward O
for f in frames:
    P = np.array(f); hpl = P[[4, 5, 6]].mean(0); u = P[1] - P[2]; u /= np.linalg.norm(u)
    umb.append(float((P[0] - hpl) @ u))
flip = next(i for i in range(len(umb)) if umb[i] < 0)
paths.append({"id": "sn2", "tab": "Figures 11.4–11.5", "sub": "S<sub>N</sub>2, one step",
    "title": "HO⁻ + CH₃Br → CH₃OH + Br⁻, in water", "frames": [[[e] + [round(v, 3) for v in x] for e, x in zip(els, f)] for f in frames],
    "energies": Es, "start": 0, "center": [0, 0, 0], "view": 9,
    "xlabel": "reaction progress →", "marks": [{"i": its, "label": "TS"}], "forming": [[0, 2], [0, 1]],
    "ezero": "relative to HO⁻ and CH₃Br apart",
    "watch": {"type": "value", "values": vals, "label": "C–O / C–Br", "sub": "C–O forming, C–Br breaking"},
    "stages": [
        {"from": 0, "to": its - 1, "text": "Hydroxide comes in on the side of the carbon opposite the bromine, 180° away from it (backside attack). As it comes closer, the three H atoms are pushed back toward the bromine."},
        {"from": its, "to": its, "text": f"The transition state: the C–O bond ({pm(d(ts, 0, 2))} pm) is partly made and the C–Br bond ({pm(d(ts, 0, 1))} pm) partly broken, at the same time. O, C and Br are in a line, and the carbon and its three H atoms are almost flat, as in Figure 11.5."},
        {"from": its + 1, "to": len(frames) - 1, "text": "Bromide leaves from the far side. The three H atoms have swung through the plane to the other side, like an umbrella turning inside out in the wind: this is the inversion of configuration (Walden inversion)."}],
    "text": ("One step, no intermediate: a transition state with one imaginary frequency (619i cm⁻¹), its O–C–Br angle 178.7°. "
             f"The curve is the electronic energy along the path; its peak, {max(Es):.0f} kJ/mol above the separated molecules, is not yet the "
             "free energy of activation. With thermal corrections and the cost of bringing two molecules together, ΔG‡ comes out at 97.6 kJ/mol, "
             "against 94.9 kJ/mol measured from rates in water."),
    "link": {"href": VIEWER + "sn2_hydroxide_bromomethane_m062x", "label": "Watch the electron pairs move on this path (tracked orbitals) ↗"}})

# ---------- E2: ethoxide + 2-bromopropane (Cβ0 Cα1 C2 Br3 ... H5 the β-H; O13) ----------
m = man("e2_ethoxide_2_bromopropane_m062x"); E2, nmiss2 = curve(m); its0 = m["ts_frame"]
keep = pick(m["frames"], its0, 80)
frames = orient([m["frames"][i]["xyz"] for i in keep], keep.index(its0))
its = keep.index(its0); Es = [round(E2[i], 1) for i in keep]
els = m["symbols"]
vals = [f"{pm(d(f, 13, 5))} / {pm(d(f, 0, 5))} / {pm(d(f, 1, 3))}" for f in frames]
ts = frames[its]


def dihed(p0, p1, p2, p3):
    p0, p1, p2, p3 = map(np.array, (p0, p1, p2, p3))
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2; b1n = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1n) * b1n; w = b2 - (b2 @ b1n) * b1n
    return float(np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w)))


hcb = abs(dihed(ts[5], ts[0], ts[1], ts[3]))
oh = [d(f, 13, 5) for f in frames]; cbr = [d(f, 1, 3) for f in frames]
i_h = next(i for i in range(its, len(frames)) if oh[i] < 1.10)      # proton essentially moved
paths.append({"id": "e2", "tab": "Figures 11.18–11.19", "sub": "E2, anti periplanar",
    "title": "EtO⁻ + (CH₃)₂CHBr → CH₂=CHCH₃ + EtOH + Br⁻, in ethanol", "frames": [[[e] + [round(v, 3) for v in x] for e, x in zip(els, f)] for f in frames],
    "energies": Es, "start": 0, "center": [0, 0, 0], "view": 11,
    "xlabel": "reaction progress →", "marks": [{"i": its, "label": "TS"}], "forming": [[13, 5], [0, 5], [1, 3]],
    "ezero": "relative to EtO⁻ and 2-bromopropane apart",
    "watch": {"type": "value", "values": vals, "label": "O–H / C–H / C–Br, pm", "sub": "O–H forming; C–H and C–Br breaking"},
    "stages": [
        {"from": 0, "to": its - 1, "text": f"Ethoxide reaches for a hydrogen on the carbon next to the C–Br carbon. That H and the Br are anti periplanar: on opposite sides, with H–C–C–Br in one plane (the dihedral angle is {hcb:.0f}° at the transition state)."},
        {"from": its, "to": its, "text": f"The transition state, one step: O–H forming ({pm(d(ts, 13, 5))} pm), C–H breaking ({pm(d(ts, 0, 5))} pm), C–Br already stretched ({pm(d(ts, 1, 3))} pm, from 200 pm), and the C–C bond shortening toward a double bond ({pm(d(ts, 0, 1))} pm)."},
        {"from": its + 1, "to": len(frames) - 1, "text": "The proton moves to the oxygen first; bromide leaves just after, taking the C–Br electron pair with it, and the C=C double bond of propene is made. No intermediate is found anywhere along the path."}],
    "text": ("One step through a transition state with one imaginary frequency (1389i cm⁻¹). "
             f"The curve is the electronic energy; its peak is {max(Es):.0f} kJ/mol above the separated molecules. "
             "The free energy of activation comes out at 97.9 kJ/mol, against 105.1 kJ/mol measured for the E2 part of this reaction "
             "(sodium ethoxide in ethanol, 25 °C). Only the anti periplanar path was computed; in the flask about a fifth of the product comes from the competing S<sub>N</sub>2 reaction."),
    "link": {"href": VIEWER + "e2_ethoxide_2_bromopropane_m062x", "label": "Watch the electron pairs move on this path (tracked orbitals) ↗"}})

HOW = ("<p>Both paths come from the <a href=\"https://github.com/NeoGio73/mechanism-animations\">Computed Mechanism Animations</a> project "
       "(J. Picione, <a href=\"https://doi.org/10.26434/chemrxiv.15013446/v1\">ChemRxiv 2026</a>; data and code "
       "<a href=\"https://doi.org/10.5281/zenodo.24798890\">Zenodo 10.5281/zenodo.24798890</a>, content CC BY 4.0), computed with ORCA 6.1.1 and pysisyphus. "
       "Geometries: M06-2X-D3(0)/ma-def2-SVP with the SMD continuum solvent (water for S<sub>N</sub>2, ethanol for E2); the path is the true intrinsic reaction coordinate "
       "(mass-weighted steepest descent from the transition state, 0.05 bohr·amu<sup>½</sup> steps). Energies on the path: DLPNO-CCSD(T)/ma-def2-TZVP single points "
       f"in the same solvent ({nmiss} of 342 S<sub>N</sub>2 frames and {nmiss2} of 532 E2 frames had no coupled-cluster point; there the curve is interpolated). "
       "The plotted curves are electronic energies relative to the two reactant molecules apart. The free energies of activation in the text add M06-2X thermal "
       "corrections at 298 K and 1 M, counting rotational symmetry numbers; the measured values are from the project's reaction cards. "
       "Shown here: about 70–80 frames of each path, evenly spaced in how far the atoms move, always including the transition state. "
       "A bond is drawn when two atoms are within 1.15 times the sum of their covalent radii; a bond the reaction makes or breaks is drawn thin and orange while it is longer.</p>"
       "<p>What this is not: the minimum-energy path, not a movie of one molecule. There is no temperature, no vibration, and no solvent molecules: "
       "the solvent is a continuum, so the hydrogen bonds to hydroxide, ethoxide and the leaving bromide are missing.</p>")

data = {"id": "ch11-paths", "title": "Substitution and elimination paths, computed", "where": "Live figure for Figures 11.4, 11.5, 11.18 and 11.19",
        "caption": "<b>Live figure.</b> The S<sub>N</sub>2 and E2 reactions of Chapter 11 as computed paths. Drag the slider or press Play; each frame is a point on the energy curve.",
        "credit": CREDIT, "how": HOW, "ms": 90, "paths": paths}
out = os.path.join(HERE, "..", "path_data.js")
with open(out, "w") as f: f.write("window.PATH_DATA=" + json.dumps(data, ensure_ascii=False, separators=(",", ":")) + ";\n")
print("wrote", out, round(os.path.getsize(out) / 1024), "KB")
for p in paths:
    E = p["energies"]; i = p["marks"][0]["i"]
    print(p["id"], len(p["frames"]), "frames, TS at", i, "E_TS", E[i], "max", max(E), "first", E[0], "last", E[-1])
    print("  ", p["stages"][1]["text"][:230])
print("SN2 umbrella flips at frame", flip, "TS", paths[0]["marks"][0]["i"]); print("E2 dihedral", round(hcb, 1), "proton moved by frame", i_h)
