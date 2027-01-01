"""Package the Chapter 4 live figure (RING4_OUT/*.json from compute.py). Writes ../data/index.js, ../data/<view>.js and figure.template.html.
Views: strain (Figure 4.4 recomputed, C3-C8), bent (cyclopropane's bent bond), rings (C3-C6 rings and the twist-boat),
axial (Table 4.1 recomputed; disubstituted cyclohexanes; molecular mechanics), poly (decalins, norbornane, camphor).
Run: RING4_OUT=dir python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("RING4_OUT", os.path.join(HERE, "ring4_data"))
M = load_dir(IN)
def J(name):
    p = os.path.join(IN, name + ".json"); return json.load(open(p)) if os.path.exists(p) else None
views, mols = [], {}
def X(d): return np.array([a["xyz"] for a in d["atoms"]])
def ents(keys, names): return {k: mol_entry(M[k], n) for k, n in zip(keys, names)}
def plane_angle(P, a, b, c, d):
    """fold angle between planes a-b-c and a-d-c (sharing edge a-c), 0 for flat"""
    n1 = np.cross(P[b] - P[a], P[c] - P[a]); n2 = np.cross(P[c] - P[a], P[d] - P[a])
    return float(np.degrees(np.arccos(abs(n1 @ n2) / np.linalg.norm(n1) / np.linalg.norm(n2))))
def ring_atoms(d, n):
    P = X(d); e = [a["el"] for a in d["atoms"]]; C = [i for i in range(len(e)) if e[i] == "C"]
    nb = {i: [j for j in C if j != i and np.linalg.norm(P[i] - P[j]) < 1.7] for i in C}
    order = [C[0]]
    while len(order) < n:
        nxt = [j for j in nb[order[-1]] if j not in order]; order.append(nxt[0])
    return order
TEAL, ORANGE, GREY = "#2a7f84", "#c0611a", "#888"

# ---------------------------------------------------------------- strain (Figure 4.4)
ST = {k: J(f"st_{k}") for k in [f"ring{n}" for n in range(3, 9)] + ["hexane", "heptane", "octane"]}
if all(ST.values()):
    def H(d, key): return (d[key] + d["h298_corr_hartree"]) * HART
    S = {}
    for key, lab in (("e_cc", "CC"), ("e_b3lyp_tz", "B3LYP-D3")):
        inc = (H(ST["octane"], key) - H(ST["hexane"], key)) / 2
        S[lab] = {n: H(ST[f"ring{n}"], key) - n * inc for n in range(3, 9)}
    BOOKV = {3: 115, 4: 110, 5: 26, 6: 0}
    ns = list(range(3, 9))
    rows = [[f"cyclo{['propane','butane','pentane','hexane','heptane','octane'][n - 3]}", f"{S['CC'][n]:.0f} kJ/mol", f"{S['CC'][n] / n:.1f} kJ/mol", f"{S['B3LYP-D3'][n]:.0f} kJ/mol", f"{BOOKV[n]} kJ/mol" if n in BOOKV else "in the bar graph, no number given"] for n in ns]
    pts = []
    for n in ns:
        pts.append({"x": n, "y": S["CC"][n], "label": "", "color": TEAL, "title": f"C{n}: DLPNO-CCSD(T) {S['CC'][n]:.0f} kJ/mol"})
        pts.append({"x": n, "y": S["B3LYP-D3"][n], "label": "", "color": ORANGE, "open": True, "title": f"C{n}: B3LYP-D3 {S['B3LYP-D3'][n]:.0f} kJ/mol"})
        if n in BOOKV: pts.append({"x": n, "y": BOOKV[n], "label": "", "color": GREY, "title": f"C{n}: textbook {BOOKV[n]} kJ/mol"})
    svg = scatter(pts, "carbons in the ring", "strain energy, kJ/mol", (2.5, 8.5), (-20, 160), legend=[["coupled cluster, DLPNO-CCSD(T)", TEAL, False], ["B3LYP-D3", ORANGE, True], ["textbook (Sections 4.3–4.4)", GREY, False]], xstep=1, ystep=20, signed=False)
    m = S["CC"]
    inc_a = (H(ST["heptane"], "e_cc") - H(ST["hexane"], "e_cc")); inc_b = (H(ST["octane"], "e_cc") - H(ST["heptane"], "e_cc"))
    txt = (f"Figure 4.4, computed: each ring's strain, its enthalpy minus that of the same number of CH₂ units in a strain-free chain, the comparison that heats of combustion make. "
           f"The CH₂ unit's enthalpy comes from the straight, all-anti chains (half the difference between octane and hexane); hexane to heptane and heptane to octane give the same increment to within {abs(inc_a - inc_b):.1f} kJ/mol, so it is consistent along the chain. "
           f"Coupled-cluster theory, the most accurate method used here, gives cyclopropane {m[3]:.0f} kJ/mol (textbook 115 kJ/mol), cyclobutane {m[4]:.0f} kJ/mol (110 kJ/mol), cyclopentane {m[5]:.0f} kJ/mol (26 kJ/mol) and cyclohexane {m[6]:.0f} kJ/mol (0 kJ/mol): "
           "the textbook's pattern, with cyclohexane essentially strain-free and C₃ and C₄ about equally strained in total. "
           f"Per CH₂, though, cyclopropane's strain ({m[3] / 3:.0f} kJ/mol) is well above cyclobutane's ({m[4] / 4:.0f} kJ/mol), as its 60° angles suggest. "
           f"Cycloheptane ({m[7]:.0f} kJ/mol) and cyclooctane ({m[8]:.0f} kJ/mol) carry the strain of medium rings that the textbook's bar graph shows. "
           "The calculation gives each ring's total strain only, not how it divides among angle, torsional and steric strain.")
    views.append({"id": "strain", "kind": "plot", "tab": "Section 4.3", "sub": "ring strain", "title": "Ring strain, recomputed", "text": txt,
                  "variants": [{"label": "Strain by ring size", "svg": svg}],
                  "table": {"caption": "Enthalpies at 298.15 K, calculated in ORCA 6.1.1 on the author's computer: B3LYP-D3(BJ)/6-31G* geometries and harmonic frequencies (zero-point and thermal enthalpy; no imaginary frequencies), single points at DLPNO-CCSD(T)/cc-pVTZ (frozen core, NormalPNO) and B3LYP-D3(BJ)/def2-TZVP. Strain = H(ring) − n × [H(octane) − H(hexane)]/2, all-anti chains. Cyclopentane's very soft pseudorotation (19 cm⁻¹) is treated as an ordinary vibration, which may put its strain about 1 kJ/mol too high. Textbook: Sections 4.3 and 4.4.",
                            "head": ["Ring", "Strain, coupled cluster", "Per CH₂", "Strain, B3LYP-D3", "Textbook"], "rows": rows}})
    STRAIN_CC = m
else:
    STRAIN_CC = None

# ---------------------------------------------------------------- bent bonds
if "ibo_cyclopropane" in M and "ibo_propane" in M:
    keys = ["ibo_cyclopropane", "ibo_propane"]
    off = {k: M[k]["offset_A"] * 100 for k in keys}; cc = {k: M[k]["cc_A"] * 100 for k in keys}
    txt = (f"Section 4.4, computed: one C–C bond orbital of cyclopropane and one of propane (intrinsic bond orbitals, found from the computed wave function with no hybrid orbitals assumed). "
           f"Propane's bond orbital is centered on the line between the two carbons (its largest amplitude {abs(off['ibo_propane']):.0f} pm from the axis). "
           f"Cyclopropane's bows outward: its largest amplitude, in the plane of the ring, sits {abs(off['ibo_cyclopropane']):.0f} pm {'outside' if off['ibo_cyclopropane'] < 0 else 'inside'} the C–C line. "
           f"The orbitals can't point straight at each other around a 60° angle, so they overlap off the line: a bent bond, weaker than a normal one (textbook: 255 versus 370 kJ/mol). The two carbons are {cc['ibo_cyclopropane']:.0f} pm apart, against {cc['ibo_propane']:.0f} pm in propane.")
    views.append({"id": "bent", "kind": "3d", "tab": "Section 4.4", "sub": "bent bonds", "mols": keys, "colors": {k: [0.0, 0.5] for k in keys},
                  "scale": {"neg": "one phase (−)", "pos": "the other phase (+)", "note": "Orbital lobes: the two colors are the two signs of the wave function."}, "mapLabel": "Show the orbital lobes",
                  "title": "Bent bonds in cyclopropane", "text": txt,
                  "table": {"caption": "Intrinsic bond orbitals of the B3LYP/6-31G* wave function at the B3LYP/6-31G* geometries, isosurface ±0.06 bohr<sup>−3/2</sup>; offset: where the orbital's amplitude is largest along the line through the bond midpoint, perpendicular to the bond, in the C–C–C plane.",
                            "head": ["Molecule", "C–C length", "Orbital maximum off the C–C line"], "rows": [["cyclopropane", f"{cc['ibo_cyclopropane']:.0f} pm", f"{abs(off['ibo_cyclopropane']):.0f} pm {'outward' if off['ibo_cyclopropane'] < 0 else 'inward'}"], ["propane", f"{cc['ibo_propane']:.0f} pm", f"{abs(off['ibo_propane']):.0f} pm"]]}})
    for k in keys:
        d = M[k]; d["_e"] = np.sign(d["_e"]).astype(np.float32) * 0.5
        P = X(d); C = [i for i, a in enumerate(d["atoms"]) if a["el"] == "C"][:3]   # face-on: the C-C-C plane in the screen, the bond along x
        o = (P[C[0]] + P[C[1]]) / 2; ex = P[C[1]] - P[C[0]]; ex /= np.linalg.norm(ex)
        ez = np.cross(ex, P[C[2]] - P[C[0]]); ez /= np.linalg.norm(ez); ey = np.cross(ez, ex)
        Rm = np.array([ex, ey, ez])
        for a, p in zip(d["atoms"], P): a["xyz"] = [round(float(v), 5) for v in Rm @ (p - o)]
        d["_v"] = ((d["_v"] - o) @ Rm.T).astype(np.float32)
    mols["bent"] = {k: mol_entry({**M[k], "charge": 0}, M[k]["name"]) for k in keys}

# ---------------------------------------------------------------- ring shapes
RK = [("cyclopropane", "cyclopropane"), ("cyclobutane", "cyclobutane"), ("cyclopentane", "cyclopentane"), ("cyclohexane", "cyclohexane, chair"), ("twistboat", "cyclohexane, twist-boat")]
if all(k in M for k, _ in RK):
    keys = [k for k, _ in RK]; col, sc = shared_scale(M, keys)
    P4 = X(M["cyclobutane"]); r4 = ring_atoms(M["cyclobutane"], 4); fold = plane_angle(P4, r4[0], r4[1], r4[2], r4[3])
    P5 = X(M["cyclopentane"]); r5 = ring_atoms(M["cyclopentane"], 5)
    def oop(P, r):   # largest distance of a ring atom from the best plane of the other four
        best = 0
        for i in r:
            o = [j for j in r if j != i]; c = P[o].mean(0); n = np.linalg.svd(P[o] - c)[2][2]; best = max(best, abs((P[i] - c) @ n))
        return best * 100
    P6 = X(M["cyclohexane"]); r6 = ring_atoms(M["cyclohexane"], 6)
    a6 = np.mean([angle(M["cyclohexane"], r6[i - 1], r6[i], r6[(i + 1) % 6]) for i in range(6)])
    a3 = np.mean([angle(M["cyclopropane"], 0, 1, 2)])
    TB, C6 = J("st_twistboat"), J("st_ring6")
    if TB and C6:
        tb = (TB["e_cc"] + TB["h298_corr_hartree"] - C6["e_cc"] - C6["h298_corr_hartree"]) * HART; TBNOTE = "twist-boat energy: DLPNO-CCSD(T)/cc-pVTZ enthalpies at 298 K on B3LYP-D3(BJ)/6-31G* geometries (ORCA; the twist-boat is a true minimum, no imaginary frequency)"
    else:
        tb = (M["twistboat"]["energy_hartree"] - M["cyclohexane"]["energy_hartree"]) * HART; TBNOTE = "twist-boat energy from B3LYP/6-31+G* single points, without zero-point energy"
    def tors(d, r):
        P = X(d); out = []
        for i in range(len(r)):
            p0, p1, p2, p3 = (P[r[(i + j) % len(r)]] for j in range(4))
            b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2; b1n = b1 / np.linalg.norm(b1)
            v = b0 - (b0 @ b1n) * b1n; w = b2 - (b2 @ b1n) * b1n
            out.append(abs(np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w))))
        return out
    t6 = tors(M["cyclohexane"], r6); rtb = ring_atoms(M["twistboat"], 6); ttb = tors(M["twistboat"], rtb)
    txt = (f"Sections 4.4 and 4.5, computed: the shapes rings actually take. Cyclopropane is flat, C–C–C {a3:.0f}°. "
           f"Cyclobutane is folded: the two halves of the ring meet at {fold:.0f}° from flat (textbook: about 25°), trading a little angle strain for less eclipsing. "
           f"Cyclopentane puckers too. The textbook describes four carbons in about the same plane with the fifth bent out of it (the envelope); the computed structure is the closely related twist, with two neighboring carbons pushed to opposite sides, each {oop(P5, r5):.0f} pm from the plane of the other four. "
           "The two shapes are almost equal in energy, and the ring passes easily from one to the other. "
           f"Chair cyclohexane has C–C–C angles of {a6:.1f}° (textbook 111.5°) and ring torsions of {np.mean(t6):.0f}° (a perfectly staggered bond would be 60°), every bond staggered. "
           f"The twist-boat lies {tb:.0f} kJ/mol above the chair (textbook: about 23 kJ/mol); its ring torsions range from {min(ttb):.0f}° to {max(ttb):.0f}°, so some bonds are partly eclipsed. "
           "Turn each ring edge-on to see the puckering; the charge map can be switched on below.")
    views.append({"id": "rings", "kind": "3d", "mapOff": True, "tab": "Sections 4.4–4.5", "sub": "ring shapes", "mols": keys, "colors": col, "scale": sc, "title": "How rings pucker", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* geometries (the twist-boat started from the Chapter 13 ring-flip figure's twist-boat); " + TBNOTE + ". Textbook: Sections 4.4 and 4.5.",
                            "head": ["Ring", "Computed", "Textbook"],
                            "rows": [["cyclopropane C–C–C", f"{a3:.0f}°", "60°"], ["cyclobutane fold", f"{fold:.0f}°", "about 25°"], ["cyclopentane shape", f"twist: two carbons each {oop(P5, r5):.0f} pm out of plane", "one carbon out of the plane of the other four"], ["chair ring torsion", f"{np.mean(t6):.0f}°", "staggered"],
                                     ["chair C–C–C", f"{a6:.1f}°", "111.5°"], ["twist-boat above chair", f"{tb:.0f} kJ/mol", "about 23 kJ/mol"]]}})
    for k in keys:   # seen from just above the ring's mean plane, so the puckering shows
        d = M[k]; P = X(d); r = ring_atoms(d, {"cyclopropane": 3, "cyclobutane": 4, "cyclopentane": 5}.get(k, 6)); o = P[r].mean(0)
        nrm = np.linalg.svd(P[r] - o)[2][2]; ex = P[r[0]] - o; ex -= (ex @ nrm) * nrm; ex /= np.linalg.norm(ex)
        L = np.array([ex, nrm, np.cross(ex, nrm)])   # ring frame; the viewer's camera sits at (0, -0.55, 0.85)
        u = np.array([0, 0.85, 0.55]); u /= np.linalg.norm(u); c = np.array([0, -0.55, 0.85]); c /= np.linalg.norm(c)
        t = np.radians(15); nt = np.cos(t) * u + np.sin(t) * c; A = np.array([[1.0, 0, 0], nt, np.cross([1.0, 0, 0], nt)]).T
        Rm = A @ L
        for a, p in zip(d["atoms"], P): a["xyz"] = [round(float(v), 5) for v in Rm @ (p - o)]
        d["_v"] = ((d["_v"] - o) @ Rm.T).astype(np.float32)
    mols["rings"] = ents(keys, [n for _, n in RK])

# ---------------------------------------------------------------- axial / equatorial (Table 4.1)
TAB = [("Me", "CH₃", 3.8), ("Et", "CH₂CH₃", 4.0), ("iPr", "CH(CH₃)₂", 4.6), ("tBu", "C(CH₃)₃", 11.4), ("Ph", "C₆H₅", 6.3),
       ("F", "F", 0.5), ("Cl", "Cl", 1.0), ("Br", "Br", 1.0), ("OH", "OH", 2.1), ("CN", "CN", 0.4), ("CO2H", "CO₂H", 2.9)]
AX = {k: J(f"ax_{k}") for k, _, _ in TAB}
RTLN2 = 8.314462618e-3 * 298.15 * np.log(2)
CHIRAL_MOLECULE = {"trans12"}   # trans-1,2-dimethylcyclohexane: the mirror image of each conformation belongs to the other enantiomer
def twin(d, f):   # a chiral conformation of an achiral molecule has an equal-energy mirror-image twin: −RT ln 2 in free energy
    return -RTLN2 if d["forms"][f].get("chiral_conf") and d["family"] not in CHIRAL_MOLECULE else 0.0
def dE(d, key, a="ax", b="eq"): return (d["forms"][a][key] - d["forms"][b][key]) * HART
def dG(d, a="ax", b="eq"):
    A, B = d["forms"][a], d["forms"][b]
    return (A["e_cc"] + A["g298_corr_hartree"] - B["e_cc"] - B["g298_corr_hartree"]) * HART + twin(d, a) - twin(d, b)
def dMM(d, a="ax", b="eq"): return d["forms"][a]["mmff_kJ"] - d["forms"][b]["mmff_kJ"]
def mf(x, unit=""): return ("0.0" if abs(x) < 0.05 else f"{x:.1f}".replace("-", "−")) + unit
def ku(x): return mf(x, " kJ/mol")
def gap(x): return ("+" if x > 0 else "") + ku(x)
if all(AX.values()):
    R = {k: {"G": dG(AX[k]), "CC": dE(AX[k], "e_cc"), "B3LYP-D3": dE(AX[k], "e_b3lyp_tz"), "MMFF94": dMM(AX[k]), "tw": twin(AX[k], "ax") - twin(AX[k], "eq"),
             "book": 2 * v, "ok": all(AX[k]["forms"][f]["kind_after_opt"] == f for f in ("ax", "eq"))} for k, _, v in TAB}
    nm = dict((k, n) for k, n, _ in TAB)
    pts = []
    for k, n, v in TAB:
        dx, dy = 8, -8
        if k in ("Cl", "Br", "F", "CN"): dy = 14 if k in ("Br", "CN") else -8
        if k == "Et": dx, dy = -54, 14
        if k == "iPr": dx, dy = 8, 14
        pts.append({"x": R[k]["book"], "y": R[k]["G"], "label": n, "color": TEAL, "dx": dx, "dy": dy, "title": f"{n}: textbook 2 × {v} = {2 * v:.1f} kJ/mol; coupled cluster ΔG {ku(R[k]['G'])}; MMFF94 {ku(R[k]['MMFF94'])}"})
        pts.append({"x": R[k]["book"], "y": R[k]["MMFF94"], "label": "", "color": ORANGE, "open": True, "title": f"{n}: MMFF94 {ku(R[k]['MMFF94'])}"})
    hi = max(max(r["G"], r["MMFF94"], r["book"]) for r in R.values()) + 2
    svg = scatter(pts, "textbook: 2 × Table 4.1 value, kJ/mol", "computed axial − equatorial, kJ/mol", (-2, 26), (-4, max(26, hi)), line=[[-2, -2], [26, 26], "computed = textbook"],
                  legend=[["quantum chemistry (coupled cluster, free energy)", TEAL, False], ["molecular mechanics (MMFF94)", ORANGE, True]], xstep=4, ystep=4, signed=True)
    rows = [[n, ku(2 * v), ku(R[k]['G']), ku(R[k]['CC']), ku(R[k]['B3LYP-D3']), ku(R[k]['MMFF94'])] for k, n, v in TAB]
    devs = {k: R[k]["G"] - R[k]["book"] for k, _, _ in TAB}
    big = sorted(devs, key=lambda k: -abs(devs[k]))[:3]
    small = [k for k in ("F", "Cl", "Br", "CN") if abs(R[k]["G"]) < 3]
    near0 = [nm[k] for k in ("F", "CN") if abs(R[k]["G"]) < 0.5]
    neg_mm = [nm[k] for k, n, v in TAB if R[k]["MMFF94"] <= -0.05]
    tw_plus = [nm[k] for k, _, _ in TAB if R[k]["tw"] > 0]; tw_minus = [nm[k] for k, _, _ in TAB if R[k]["tw"] < 0]
    alk = [R[k]["G"] for k in ("Me", "Et", "iPr")]
    txt = ("Table 4.1, computed: for each substituent, the free energy of the axial chair minus the equatorial chair at 25 °C, set against twice the textbook's per-interaction value "
           "(two 1,3-diaxial interactions per axial group). Each chair is in the lowest conformation an MMFF94 and GFN2-xTB search found. "
           "Free energy is what sets the axial-to-equatorial ratio in a sample (ΔG = −RT ln K; the textbook writes the same relation with ΔE). "
           + (f"Where the best conformation of one chair is chiral and the other's is not, the chiral one has an equal-energy mirror-image twin, worth RT ln 2 = {RTLN2:.1f} kJ/mol of free energy, and that is counted here "
              f"(it favors equatorial for {', '.join(tw_plus)}" + (f" and axial for {', '.join(tw_minus)}" if tw_minus else "") + "). " if tw_plus or tw_minus else "")
           + f"tert-Butyl comes out {ku(R['tBu']['G'])} (textbook 22.8 kJ/mol): far too costly to sit axial, so it locks the ring. "
           + (f"Methyl, ethyl and isopropyl all come out near 8 kJ/mol ({mf(alk[0])}, {mf(alk[1])} and {ku(alk[2])}), where the textbook has a small rise (7.6, 8.0 and 9.2 kJ/mol); "
              "differences this small are within this method's uncertainty. " if max(alk) - min(alk) < 1.5 else
              f"Methyl, ethyl and isopropyl come out {mf(alk[0])}, {mf(alk[1])} and {ku(alk[2])} (textbook 7.6, 8.0 and 9.2 kJ/mol). ")
           + f"The small or thin groups barely care: {', '.join(nm[k] + ' ' + ku(R[k]['G']) for k in small)}" + (f"; for {' and '.join(near0)} the two chairs are essentially equal in the isolated molecule. " if near0 else ". ")
           + f"The largest gaps from the textbook are {', '.join(nm[k] + ' (' + gap(devs[k]) + ')' for k in big)}. "
           "Measured axial–equatorial free energies come mostly from solution, and these are isolated molecules, so solvent effects are not included; whether they explain these gaps was not tested. "
           + f"The open circles are molecular mechanics (MMFF94), a force field of the kind described in the chapter's Chemistry Matters. It lands within {max(abs(R[k]['MMFF94'] - R[k]['G']) for k in ('Me', 'Et', 'iPr')):.1f} kJ/mol of the quantum values for methyl, ethyl and isopropyl and {ku(abs(R['tBu']['MMFF94'] - R['tBu']['G']))} "
           + ("above" if R['tBu']['MMFF94'] > R['tBu']['G'] else "below") + " for tert-butyl"
           + (f", and it puts {', '.join(neg_mm)} axial below equatorial." if neg_mm else "."))
    di = {k: J(f"ax_{k}") for k in ("trans12", "cis12", "tBuCl")}
    if all(di.values()):
        t12 = dG(di["trans12"], "ax,ax", "eq,eq"); c12 = dG(di["cis12"], "ax,eq", "eq,ax"); tbc = dG(di["tBuCl"], "ax,eq", "eq,ax")
        txt += (f" Disubstituted (Section 4.8): trans-1,2-dimethylcyclohexane's diaxial chair lies {ku(t12)} above the diequatorial one (textbook 11.4 kJ/mol); "
                f"cis-1,2-dimethylcyclohexane's two chairs are mirror images, so they are exactly equal (the computed difference, {abs(c12):.1f} kJ/mol, is numerical noise; textbook: equal); "
                f"and cis-1-tert-butyl-4-chlorocyclohexane keeps tert-butyl equatorial and Cl axial, the other chair {ku(tbc)} higher (textbook 20.8 kJ/mol).")
        for lab, d, a, b, bk in (("trans-1,2-dimethyl: a,a − e,e", di["trans12"], "ax,ax", "eq,eq", "11.4 kJ/mol"), ("cis-1,2-dimethyl: the two chairs", di["cis12"], "ax,eq", "eq,ax", "0 kJ/mol (equal)"),
                                 ("cis-1-tert-butyl-4-chloro: t-Bu axial − Cl axial", di["tBuCl"], "ax,eq", "eq,ax", "20.8 kJ/mol")):
            if lab.startswith("cis-1,2"): rows.append([lab, bk, "0 kJ/mol (mirror images)", ku(dE(d, 'e_cc', a, b)), ku(dE(d, 'e_b3lyp_tz', a, b)), ku(dMM(d, a, b))])
            else: rows.append([lab, bk, ku(dG(d, a, b)), ku(dE(d, 'e_cc', a, b)), ku(dE(d, 'e_b3lyp_tz', a, b)), ku(dMM(d, a, b))])
    bad = [n for k, n, _ in TAB if not R[k]["ok"]]
    views.append({"id": "axial", "kind": "plot", "tab": "Sections 4.7–4.8", "sub": "axial vs equatorial", "title": "Axial versus equatorial, recomputed", "text": txt + (f" (Note: {', '.join(bad)} changed conformation during optimization.)" if bad else ""),
                  "variants": [{"label": "Table 4.1", "svg": svg}],
                  "table": {"caption": "For each chair, conformers searched with MMFF94 (RDKit), the three best re-ranked with GFN2-xTB, the lowest optimized at B3LYP-D3(BJ)/6-31G* with frequencies in ORCA 6.1.1 on the author's computer (every structure a true minimum, still the intended chair after optimization). "
                                       f"ΔG: DLPNO-CCSD(T)/cc-pVTZ energy plus the B3LYP-D3(BJ)/6-31G* free-energy correction at 298.15 K (quasi-RRHO entropy), gas phase, with RT ln 2 = {RTLN2:.2f} kJ/mol for a chiral conformation's mirror-image twin "
                                       "(chirality tested by superimposing each structure on its mirror image with RDKit). ΔE: electronic energies only, DLPNO-CCSD(T)/cc-pVTZ and B3LYP-D3(BJ)/def2-TZVP. MMFF94: the lowest force-field energies. "
                                       "Axial minus equatorial. Textbook: Table 4.1 (doubled) and Section 4.8.",
                            "head": ["Substituent or compound", "Textbook", "ΔG, coupled cluster", "ΔE, coupled cluster", "ΔE, B3LYP-D3", "MMFF94"], "rows": rows}})

# ---------------------------------------------------------------- polycyclic
PK = [("norbornane", "norbornane"), ("camphor", "camphor")]
dec = {k: J(f"ax_{k}") for k in ("transdecalin", "cisdecalin")}
HAVE_DEC = all(dec.values())
if all(k in M for k, _ in PK) and HAVE_DEC:
    for k, nm in (("transdecalin", "trans-decalin"), ("cisdecalin", "cis-decalin")):
        f = dec[k]["forms"]["chairs"]; sym = [a["el"] for a in f["atoms"]]; P = X(f)
        bonds = [[i, j, 0] for i in range(len(sym)) for j in range(i + 1, len(sym)) if np.linalg.norm(P[i] - P[j]) < (1.25 if "H" in (sym[i], sym[j]) else 1.7)]
        M[k] = {"key": k, "charge": 0, "atoms": f["atoms"], "bonds": bonds}
    cD, tD = dec["cisdecalin"]["forms"]["chairs"], dec["transdecalin"]["forms"]["chairs"]
    dd = (cD["e_cc"] + cD["g298_corr_hartree"] - tD["e_cc"] - tD["g298_corr_hartree"]) * HART - (RTLN2 if cD.get("chiral_conf") and not tD.get("chiral_conf") else 0.0)
    dh = (cD["e_cc"] + cD["h298_corr_hartree"] - tD["e_cc"] - tD["h298_corr_hartree"]) * HART
    db = (dec["cisdecalin"]["forms"]["chairs"]["e_b3lyp_tz"] - dec["transdecalin"]["forms"]["chairs"]["e_b3lyp_tz"]) * HART
    dm = dec["cisdecalin"]["forms"]["chairs"]["mmff_kJ"] - dec["transdecalin"]["forms"]["chairs"]["mmff_kJ"]
    keys = [k for k, _ in PK]; col, sc = shared_scale(M, keys)
    txt = (f"Section 4.9, computed: trans- and cis-decalin (both rings chairs), norbornane and camphor. "
           f"cis-Decalin is {dd:.1f} kJ/mol less stable than trans in free energy and {dh:.1f} kJ/mol in enthalpy (coupled cluster). "
           f"Its chair–chair form is chiral and flips into an equal-energy mirror image, while trans-decalin has a single form; the free energy counts both (RT ln 2 = {RTLN2:.1f} kJ/mol). "
           "In trans-decalin each ring is attached to the other through two equatorial bonds; in cis-decalin one bond is axial. Applying the textbook's gauche-butane bookkeeping, that brings three gauche-butane-like interactions, 3 × 3.8 = 11.4 kJ/mol. "
           f"Norbornane's six-membered ring is a locked boat, bridged across by a single CH₂; camphor is a substituted norbornane, with the C=O oxygen red on its charge map.")
    views.append({"id": "poly", "kind": "3d", "tab": "Section 4.9", "sub": "polycyclic", "mols": ["transdecalin", "cisdecalin"] + keys,
                  "colors": dict({k: list(col[keys[0]]) for k in ("transdecalin", "cisdecalin")}, **col), "scale": dict(sc, note="Norbornane and camphor share this color scale; the decalins are shown without charge maps."), "title": "Polycyclic molecules", "text": txt,
                  "table": {"caption": "Decalins: lowest MMFF94 chair–chair conformers re-ranked with GFN2-xTB, optimized at B3LYP-D3(BJ)/6-31G* with frequencies (ORCA 6.1.1); ΔG and ΔH at 298.15 K from DLPNO-CCSD(T)/cc-pVTZ energies with the B3LYP-D3(BJ)/6-31G* thermal corrections; ΔE at B3LYP-D3(BJ)/def2-TZVP. Norbornane and camphor: B3LYP/6-31G* geometries and B3LYP/6-31+G* charge maps. The decalins are shown without charge maps.",
                            "head": ["Quantity", "ΔG, coupled cluster (mirror image counted)", "ΔH, coupled cluster", "ΔE, B3LYP-D3", "MMFF94"], "rows": [["cis-decalin − trans-decalin", f"{dd:.1f} kJ/mol", f"{dh:.1f} kJ/mol", f"{db:.1f} kJ/mol", f"{dm:.1f} kJ/mol"]]}})
    mols["poly"] = {"transdecalin": {"name": "trans-decalin", "atoms": M["transdecalin"]["atoms"], "bonds": M["transdecalin"]["bonds"], "charge": 0},
                    "cisdecalin": {"name": "cis-decalin", "atoms": M["cisdecalin"]["atoms"], "bonds": M["cisdecalin"]["bonds"], "charge": 0}}
    mols["poly"].update(ents(keys, [n for _, n in PK]))

elif all(k in M for k, _ in PK):
    keys = [k for k, _ in PK]; col, sc = shared_scale(M, keys)
    txt = ("Section 4.9, computed: norbornane, bicyclo[2.2.1]heptane, and camphor. Norbornane's six-membered ring is a locked boat, bridged across by a single CH₂, "
           "so it can never flip to a chair; camphor is a substituted norbornane, with the C=O oxygen red on its charge map.")
    views.append({"id": "poly", "kind": "3d", "tab": "Section 4.9", "sub": "polycyclic", "mols": keys, "colors": col, "scale": sc, "title": "Polycyclic molecules", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* geometries and B3LYP/6-31+G* electrostatic potential maps.", "head": ["Molecule", "Formula"],
                            "rows": [["norbornane", "C₇H₁₂"], ["camphor", "C₁₀H₁₆O"]]}})
    mols["poly"] = ents(keys, [n for _, n in PK])

ORDER = ["strain", "bent", "rings", "axial", "poly"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Ring strain, axial and equatorial chairs, the decalins and the twist-boat were calculated in ORCA 6.1.1 on the author's computer: B3LYP-D3(BJ)/6-31G* optimizations with analytic frequencies "
       "(zero-point energy, enthalpy and free energy at 298.15 K, quasi-RRHO entropy; no imaginary frequencies), then single points at DLPNO-CCSD(T)/cc-pVTZ (RHF reference, frozen core, NormalPNO) and B3LYP-D3(BJ)/def2-TZVP. "
       "The DFT steps used the RIJCOSX approximation (def2/J auxiliary basis). Ring strain is the ring's enthalpy minus n CH₂ increments, each half the difference between all-anti octane and hexane, with heptane as a check. For each chair, the starting conformer came from an MMFF94 search (RDKit) re-ranked with GFN2-xTB, "
       "and each optimized structure was checked to still be the intended chair with its groups axial or equatorial.</p>"
       "<p>Charge maps: B3LYP/6-31G* geometries, B3LYP/6-31+G* electrostatic potential on the 0.002 e/bohr<sup>3</sup> surface. Bent bonds: intrinsic bond orbitals of the B3LYP/6-31G* wave function.</p>")
index = {"title": "Cycloalkanes, computed", "where": "Live figure for Sections 4.3–4.9",
         "caption": "<b>Live figure.</b> Ring strain from cyclopropane to cyclooctane recomputed; cyclopropane's bent bonds; how rings pucker; the axial–equatorial energies of Table 4.1 and Section 4.8 recomputed, with molecular mechanics beside them; and polycyclic molecules.",
         "credit": "An original companion figure for Chapter 4 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
t = open(os.path.join(ROOT, "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Cycloalkanes")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
records({k: v for k, v in M.items() if "_e" in v or "atoms" in v}, os.path.join(HERE, "ring4_records"))
for k in ["st_" + x for x in ST] + ["ax_" + k for k, _, _ in TAB] + ["ax_trans12", "ax_cis12", "ax_tBuCl", "ax_transdecalin", "ax_cisdecalin"]:
    d = J(k)
    if d: json.dump(d, open(os.path.join(HERE, "ring4_records", k + ".json"), "w"), indent=0)
for v in views: print(v["id"], "|", v["text"], "\n")
