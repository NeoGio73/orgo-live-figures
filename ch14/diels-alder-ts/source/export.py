"""Build the reaction-path figures from compute.py's transition states and scan
(ch15/hydrogenation/source/compute.py writes them to EN_IN):

  ch14/diels-alder-ts/path_data.js   Diels-Alder TS (Figure 14.8) and the
                                     butadiene s-trans/s-cis scan (Section 14.5)
  ch13/ring-flip/path_data.js        cyclohexane ring flip (Section 13.2)

Frames along each TS path are the geometries of the two downhill optimizations
started 0.25 Å either side of the TS along its imaginary mode (not an intrinsic
reaction coordinate, which would need smaller, mass-weighted steps); frames that
moved less than 0.04 Å (RMS) from the last kept one are dropped.  The energy of
every kept frame is a B3LYP/6-31G* single point, computed here (so this script
needs PySCF) and cached in EN_IN/<key>_frames.json.
The records are kept in ch15/hydrogenation/source/energy_data (the default EN_IN).
Run: python3 export.py   (in an environment with PySCF)
"""
import json, os, math
import numpy as np
from pyscf import gto, dft

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
IN = os.environ.get("EN_IN", os.path.join(ROOT, "ch15", "hydrogenation", "source", "energy_data"))
HART = 2625.4996
CREDIT = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."


def J(k): return json.load(open(os.path.join(IN, k + ".json")))


def sp(els, X):
    mol = gto.M(atom=list(zip(els, X)), basis="6-31g*", unit="Ang", verbose=0)
    mf = dft.RKS(mol); mf.xc = "b3lyp"; mf.conv_tol = 1e-8
    return mf.kernel()


def thin(frames, tol=0.04, cap=45):
    keep = [frames[0]]
    for f in frames[1:]:
        if np.sqrt(((np.array(f) - np.array(keep[-1])) ** 2).sum(1).mean()) > tol: keep.append(f)
    if np.array(frames[-1]).tolist() != np.array(keep[-1]).tolist(): keep.append(frames[-1])
    if len(keep) > cap:
        idx = np.unique(np.round(np.linspace(0, len(keep) - 1, cap)).astype(int)); keep = [keep[i] for i in idx]
    return keep


def ts_path(key, first_side_test):
    """Frames from one minimum through the TS to the other; first_side_test(frames) True for the side to put first."""
    d = J(key); els = [a["el"] for a in d["atoms"]]; ts = [a["xyz"] for a in d["atoms"]]
    sides = {}
    for lab in ("plus", "minus"):
        fr = thin([ts] + d["paths"][lab]["frames"])
        sides[lab] = fr
    first = "plus" if first_side_test(sides["plus"]) else "minus"
    second = "minus" if first == "plus" else "plus"
    frames = list(reversed(sides[first])) + sides[second][1:]
    its = len(sides[first]) - 1
    cache = os.path.join(IN, key + "_frames.json")
    if os.path.exists(cache) and json.load(open(cache))["n"] == len(frames):
        E = json.load(open(cache))["E"]
    else:
        E = [sp(els, f) for f in frames]
        json.dump({"n": len(frames), "E": E}, open(cache, "w"))
    # keep only frames that go steadily downhill away from the TS (an optimizer can take an uphill step)
    keep = [its]
    for i in range(its - 1, -1, -1):
        if E[i] < E[keep[0]]: keep.insert(0, i)
    for i in range(its + 1, len(frames)):
        if E[i] < E[keep[-1]]: keep.append(i)
    # at most 16 frames on the long, flat approach side, evenly spaced
    pos = keep.index(its)
    if pos > 16:
        idx = sorted(set(np.round(np.linspace(0, pos - 7, 10)).astype(int).tolist()) | set(range(pos - 6, pos)))
        keep = [keep[i] for i in idx] + keep[pos:]
    its = keep.index(its)
    return els, [frames[i] for i in keep], [E[i] for i in keep], its, d


def orient(frames, ref, face=True):
    """Turn all frames together so the reference frame's flattest direction faces the camera (y)."""
    F = [np.array(f, dtype=float) for f in frames]
    c = F[ref].mean(0); Y = F[ref] - c
    w, v = np.linalg.eigh(Y.T @ Y)           # ascending: v[:,0] is the flattest direction
    R = np.stack([v[:, 2], v[:, 0], v[:, 1]], axis=1) if face else np.stack([v[:, 2], v[:, 1], v[:, 0]], axis=1)
    if np.linalg.det(R) < 0: R[:, 1] *= -1
    return [((f - c) @ R).tolist() for f in F]


def fmt_frames(els, frames):
    return [[[e] + [round(float(v), 3) for v in x] for e, x in zip(els, f)] for f in frames]


def dist(f, a, b): return float(np.linalg.norm(np.array(f[a]) - np.array(f[b])))


def dihed(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1n) * b1n; w = b2 - (b2 @ b1n) * b1n
    return math.degrees(math.atan2(np.cross(b1n, v) @ w, v @ w))


def write(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f: f.write("window.PATH_DATA=" + json.dumps(data, ensure_ascii=False, separators=(",", ":")) + ";\n")
    print("wrote", path, round(os.path.getsize(path) / 1024), "KB")


paths14 = []
# ---------- Diels–Alder ----------
if os.path.exists(os.path.join(IN, "da_ts.json")):
    # atoms 2–3 and 4–5 form the new sigma bonds (see compute.py)
    els, frames, E, its, d = ts_path("da_ts", lambda fr: dist(fr[-1], 2, 3) > 2.5)
    frames = orient(frames, its, face=False)
    scis, eth = J("butadiene_scis"), J("ethylene")
    zero = scis["E_631"] + eth["E_631"]
    Erel = [(e - zero) * HART for e in E]
    hbar = (d["H_tz"] - scis["H_tz"] - eth["H_tz"]) * HART
    prod = d["paths"]["plus" if dist(d["paths"]["plus"]["frames"][-1], 2, 3) < 2 else "minus"]
    r_ts = (dist([a["xyz"] for a in d["atoms"]], 2, 3), dist([a["xyz"] for a in d["atoms"]], 4, 5))
    end_sep = dist(frames[0], 2, 3)
    cen = [0, 0, 0]
    paths14.append({"id": "da", "tab": "Figure 14.8", "sub": "Diels–Alder TS", "title": "1,3-Butadiene + ethylene → cyclohexene",
        "frames": fmt_frames(els, frames), "energies": [round(x, 1) for x in Erel], "start": its, "center": cen, "view": 12,
        "xlabel": "reaction progress →", "marks": [{"i": its, "label": "TS"}], "forming": [[2, 3], [4, 5]],
        "ezero": "relative to s-cis butadiene + ethylene, apart",
        "watch": {"type": "dist", "a": 2, "b": 3, "label": "Forming C–C bond", "sub": "dashed orange while it forms"},
        "stages": [{"from": 0, "to": its - 1, "text": "The diene, in its s-cis shape, and the dienophile approach face to face, their p orbitals pointing at each other."},
                   {"from": its, "to": its, "text": f"The transition state: both new C–C bonds are partly formed at once ({r_ts[0] * 100:.0f} and {r_ts[1] * 100:.0f} pm), in one cyclic, six-membered arrangement. This is the single step of the textbook's Figure 14.8."},
                   {"from": its + 1, "to": len(frames) - 1, "text": "Downhill to cyclohexene: two new σ bonds and a new π bond between the diene's middle carbons, all in one step."}],
        "text": f"Computed transition state with one imaginary frequency ({abs(d['imaginary'][0]):.0f}i cm⁻¹); its two forming bonds are the same length, so both form at once (a concerted, synchronous reaction). Enthalpy of activation from s-cis butadiene + ethylene: <b>{hbar:.0f} kJ/mol</b> (B3LYP/def2-TZVP//6-31G*, 25 °C). Cyclohexene lies {-(prod["E_end_631"] - zero) * HART:.0f} kJ/mol below the reactants (B3LYP/6-31G* electronic energy). The plotted curve is that same B3LYP/6-31G* electronic energy, which puts the transition state {Erel[its]:.0f} kJ/mol above the reactants; the {hbar:.0f} kJ/mol enthalpy uses a larger basis set and thermal corrections. The frames just before the transition state are distorted geometries from the start of the downhill optimization, so the shoulder there and the sharp drop after it are not the shape of the true path. Play the path or drag the slider."})
# ---------- s-cis / s-trans scan ----------
if os.path.exists(os.path.join(IN, "butadiene_scan.json")):
    sc = J("butadiene_scan"); pts = sc["points"]
    E0 = pts[0]["E_631"]; Erel = [(p["E_631"] - E0) * HART for p in pts]
    els_s = [a[0] for a in pts[0]["atoms"]]
    fr = orient([[a[1:] for a in p["atoms"]] for p in pts], 0)
    fr = [[[e] + [round(v, 3) for v in x] for e, x in zip(els_s, f)] for f in fr]
    angs = [p["dihedral"] for p in pts]
    i90 = int(np.argmax(Erel)); imin = min(range(len(Erel)), key=lambda i: Erel[i] if angs[i] < 90 else 1e9)
    cen = [0, 0, 0]
    paths14.append({"id": "scis", "tab": "Section 14.5", "sub": "s-trans ⇄ s-cis", "title": "Rotating 1,3-butadiene from s-trans to s-cis",
        "frames": fr, "energies": [round(x, 1) for x in Erel], "start": 0, "center": cen, "view": 10, "xs": [180 - a for a in angs],
        "xlabel": "C=C–C=C dihedral angle: 180° (s-trans) → 0° (s-cis)", "marks": [{"i": 0, "label": "180°"}, {"i": len(angs) - 1, "label": "0°"}],
        "ezero": "relative to s-trans butadiene",
        "watch": {"type": "value", "values": [f"{a}°" for a in angs], "label": "C=C–C=C dihedral", "sub": "held at each value, the rest relaxed"},
        "stages": [{"from": 0, "to": 0, "text": "s-trans: the two C=C bonds on opposite sides of the single bond. The most stable shape."},
                   {"from": 1, "to": len(angs) - 2, "text": "Turning about the C2–C3 single bond breaks up the π overlap between the two double bonds; the energy rises to a maximum near 105°, close to where the p orbitals of C2 and C3 are perpendicular."},
                   {"from": len(angs) - 1, "to": len(angs) - 1, "text": "Fully s-cis (planar): the shape the Diels–Alder reaction needs, here slightly strained by the two inner hydrogens at C1 and C4."}],
        "text": f"A relaxed scan of the C=C–C=C dihedral angle (B3LYP/6-31G*). The highest point, {max(Erel):.0f} kJ/mol above s-trans, is at {angs[i90]}°. On the s-cis side the lowest energy is {Erel[imin]:.0f} kJ/mol above s-trans, at {angs[imin]}°: the real s-cis form is twisted a little out of plane. Dienes held s-trans by a ring, or crowded in their s-cis form, can't react (textbook Figure 14.10)."})
if paths14:
    write(os.path.join(ROOT, "ch14", "diels-alder-ts", "path_data.js"), {"id": "reaction-paths-14", "ms": 120,
        "title": "Reaction paths, computed: Chapter 14", "where": "Live figure for Figure 14.8 and the s-cis/s-trans conformations of Section 14.5",
        "caption": "<b>Live figure.</b> The Diels–Alder reaction of 1,3-butadiene with ethylene followed through its computed transition state, and the rotation that brings butadiene into the s-cis shape the reaction needs. The energy plot moves with the model.",
        "how": "<p>Geometries at B3LYP/6-31G* in PySCF with the geomeTRIC optimizer. The transition state was found by a transition-state search started from a cyclohexene whose two new bonds were held at 2.25 Å, with the analytic Hessian supplied; it has exactly one imaginary frequency. The path shown is two downhill optimizations started a little to either side of it along that vibration, a close relative of the textbook's reaction coordinate but not a true intrinsic reaction coordinate, so the steps are uneven; the energy of each frame is a B3LYP/6-31G* single point. The far reactant end is where the optimization stopped while the two molecules drifted apart. The activation enthalpy adds the 6-31G* thermal corrections at 25 °C to B3LYP/def2-TZVP energies. The scan holds the C=C–C=C dihedral at each value and relaxes everything else.</p>",
        "credit": "An original companion figure for Figure 14.8 and Section 14.5 of " + CREDIT, "paths": paths14})
# ---------- ring flip ----------
if os.path.exists(os.path.join(IN, "cyclohexane_ts.json")):
    def is_chair(fr):   # chair end: the lower-energy minimum; decide by the end geometry's ring torsions
        X = np.array(fr[-1]); C = [i for i in range(6)]
        t = [dihed(X[C[i]], X[C[(i + 1) % 6]], X[C[(i + 2) % 6]], X[C[(i + 3) % 6]]) for i in range(6)]
        return all(abs(abs(x) - 55) < 15 for x in t) and len({np.sign(x) for x in t}) == 2
    els, frames, E, its, d = ts_path("cyclohexane_ts", is_chair)
    frames = orient(frames, 0, face=False)
    ch = J("cyclohexane")
    Erel = [(e - E[0]) * HART for e in E]
    hbar = (d["H_tz"] - ch["H_tz"]) * HART
    ebar = (d["E_tz"] + d["ZPE"] - ch["E_tz"] - ch["ZPE"]) * HART
    ring = [i for i, e in enumerate(els) if e == "C"]
    tors = []
    for f in frames:
        X = np.array(f); tors.append(f"{dihed(X[ring[0]], X[ring[1]], X[ring[2]], X[ring[3]]):.0f}°".replace("-", "−"))
    cen = [0, 0, 0]
    tb = Erel[-1]
    _rs = os.path.join(ROOT, "ch13", "ring-flip", "source", "records", "summary.json")
    tbz = json.load(open(_rs))["twistboat_E_zpe"] if os.path.exists(_rs) else None
    gbar = (d["G_tz"] - ch["G_tz"]) * HART
    rate = 1.380649e-23 * 298.15 / 6.62607e-34 * math.exp(-gbar * 1000 / (8.314 * 298.15))
    sup = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")
    _e = math.floor(math.log10(rate)); _m = round(rate / 10 ** _e)
    sci_rate = (f"{_m} × " if _m > 1 else "") + "10" + str(_e).translate(sup)
    write(os.path.join(ROOT, "ch13", "ring-flip", "path_data.js"), {"id": "ring-flip", "ms": 140,
        "title": "The cyclohexane ring flip, computed", "where": "Live figure for Section 13.2: why cyclohexane shows one ¹H NMR peak at room temperature and two at −90 °C",
        "caption": "<b>Live figure.</b> The first half of a cyclohexane ring flip, computed: from the chair over the half-chair transition state to the twist-boat. From the twist-boat the ring goes on to the other chair over a second, equivalent half-chair: the same path run in reverse, in a copy of the ring turned in space. In the new chair every axial hydrogen has become equatorial.",
        "how": "<p>Geometries at B3LYP/6-31G* in PySCF with the geomeTRIC optimizer. The transition state was found by a transition-state search started from a ring with four adjacent carbons held in one plane, with the analytic Hessian supplied; it has one imaginary frequency. The path is two downhill optimizations started a little to either side of it along that vibration (not a true intrinsic reaction coordinate, so the steps are uneven); each frame's energy is a B3LYP/6-31G* single point. The barrier uses B3LYP/def2-TZVP energies with 6-31G* zero-point and thermal corrections, from frequency calculations on the chair, the transition state and the twist-boat (one imaginary frequency for the transition state, none for the two minima); their records are in source/records.</p>",
        "credit": "An original companion figure for Section 13.2 of " + CREDIT,
        "paths": [{"id": "flip", "tab": "Ring flip", "sub": "chair → twist-boat", "title": "Chair → half-chair → twist-boat",
                   "frames": fmt_frames(els, frames), "energies": [round(x, 1) for x in Erel], "start": 0, "center": cen, "view": 11,
                   "xlabel": "ring-flip progress →", "marks": [{"i": its, "label": "TS"}], "ezero": "relative to the chair",
                   "watch": {"type": "value", "values": tors, "label": "Ring torsion C1–C2–C3–C4", "sub": "about ±55° in a chair"},
                   "stages": [{"from": 0, "to": 0, "text": "The chair: every C–C bond staggered, no strain."},
                              {"from": 1, "to": its - 1, "text": "One end of the ring folds upward; the C–C bonds start to eclipse."},
                              {"from": its, "to": its, "text": "The half-chair transition state: four carbons nearly in one plane, several bonds eclipsed. This is the top of the barrier."},
                              {"from": its + 1, "to": len(frames) - 1, "text": f"Downhill to the twist-boat, a shallow minimum {tb:.0f} kJ/mol above the chair on the plotted curve" + (f" ({tbz:.0f} kJ/mol at def2-TZVP with zero-point energy)" if tbz is not None else "") + f". From here the ring continues to the other chair."}],
                   "text": f"Computed barrier: <b>{ebar:.0f} kJ/mol</b> (B3LYP/def2-TZVP energy with zero-point energy; enthalpy {hbar:.0f} kJ/mol at 25 °C), against the textbook's 45 kJ/mol. The plotted curve and its {max(Erel):.0f} kJ/mol peak are B3LYP/6-31G* electronic energies. With the computed free energy of activation, {gbar:.0f} kJ/mol, the Eyring equation gives about {sci_rate} crossings per second from a chair to the twist-boat at 25 °C: far too fast for NMR to tell axial from equatorial hydrogens, so the spectrum shows one averaged peak; at −90 °C the flip slows enough to see two. Imaginary frequency of the transition state: {abs(d['imaginary'][0]):.0f}i cm⁻¹."}]})
