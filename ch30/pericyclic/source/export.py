"""Package the Chapter 30 live figure. Writes ../data/index.js and ../data/<view>.js and figure.template.html.

  * Figures 30.2 and 30.3: the pi molecular orbitals of 1,3-butadiene and 1,3,5-hexatriene, taken from the Chapter 14
    calculation (ch14/conjugated-pi/source/pi_data.json: B3LYP/6-31G* geometry and orbitals, isosurfaces at
    +-0.05 e^1/2/bohr^3/2). Each orbital is drawn as a surface whose two phases are colored blue (+) and red (-).
  * Section 30.3 and 30.8 transition states (PERI30_OUT/<key>.json from orca_import.py, ORCA on Omen): cyclobutene and cis-3,4-dimethylcyclobutene
    conrotatory openings, chair and boat Cope, Claisen; barriers from def2-TZVP energies plus 6-31G* thermal corrections; IRC energy profiles.
Run: [PERI30_OUT=/path] python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
from figexport import *  # noqa: F401,F403

PI = json.load(open(os.path.join(ROOT, "ch14", "conjugated-pi", "source", "pi_data.json")))
IN = os.environ.get("PERI30_OUT", os.path.join(HERE, "peri30_data"))
T = load_dir(IN) if os.path.isdir(IN) else {}
views, mols = [], {}
PHASE = 0.5   # value given to each phase's vertices (a.u. on the color scale); only the sign matters

def mesh(s):
    q = unpack(s["p"], "<i2").astype(np.float32) * 8 / 32767
    f = unpack(s["i"], "<u4" if s["w"] == 4 else "<u2").astype(np.uint32)
    return q.reshape(-1, 3), f.reshape(-1, 3)

def orbital_entry(m, k, label):
    o = m["pi"][k]; vs, fs, es = [], [], []; n0 = 0
    for ph, sign in (("pos", 1.0), ("neg", -1.0)):
        if ph not in o["surf"]: continue
        v, f = mesh(o["surf"][ph]); vs.append(v); fs.append(f + n0); es.append(np.full(len(v), sign * PHASE, np.float32)); n0 += len(v)
    d = {"charge": 0, "atoms": m["atoms"], "bonds": [[a, b, 0] for a, b, *_ in m["bonds"]], "_v": np.vstack(vs), "_f": np.vstack(fs), "_e": np.concatenate(es)}
    return mol_entry(d, label)

def labels(m):
    nocc = m["nocc"]; n = len(m["pi"]); out = []
    for k in range(n):
        star = "*" if k >= nocc else ""
        tag = " · HOMO" if k == nocc - 1 else " · LUMO" if k == nocc else ""
        out.append(f"ψ{str(k + 1).translate(str.maketrans('0123456789', '₀₁₂₃₄₅₆₇₈₉'))}{star}{tag}")
    return out

def ev(x): return f"{x:.2f} eV".replace("-", "−")
SCALE = {"neg": "one phase (−)", "pos": "the other phase (+)", "note": "Orbital lobes: blue and red are the two algebraic signs (phases) of the wave function; which one is called + is arbitrary, only whether two lobes match matters."}
for key, fig, tab in (("butadiene", "Figure 30.2", "1,3-butadiene"), ("hexatriene", "Figure 30.3", "1,3,5-hexatriene")):
    m = [x for x in PI["mols"] if x["key"] == key][0]; L = labels(m); n = len(m["pi"]); nocc = m["nocc"]
    keys = [f"{key}{k + 1}" for k in range(n)]
    mols[key] = {kk: orbital_entry(m, k, L[k]) for k, kk in enumerate(keys)}
    E = [p["eV"] for p in m["pi"]]
    if key == "butadiene":
        txt = ("Figure 30.2, computed: the four π molecular orbitals of 1,3-butadiene (B3LYP/6-31G*), lowest energy on the left. ψ₁ has no node between nuclei, ψ₂ one, ψ₃* two and ψ₄* three; the two bonding orbitals hold the four π electrons. "
               "Look only at the end carbons, C1 and C4, where the new σ bond forms in an electrocyclic reaction. In the ground-state HOMO, ψ₂, the two end lobes on the same face have opposite colors, so the ends must turn the same way, conrotatory, to bring like lobes together: the thermal reaction. "
               "Light promotes an electron from ψ₂ to ψ₃*, which becomes the HOMO of the excited state, and its end lobes on the same face match: disrotatory, the photochemical reaction (Table 30.1).")
        rows = [[L[k], ev(E[k]), "filled" if k < nocc else "empty", str(k)] for k in range(n)]
    else:
        txt = ("Figure 30.3, computed: the six π molecular orbitals of (E)-1,3,5-hexatriene (B3LYP/6-31G*; only the (Z) isomer can actually close to a ring, but its end lobes have the same phases), from ψ₁ (no nodes) to ψ₆* (five). In the ground state the three bonding orbitals are filled. "
               "Now the HOMO, ψ₃, has matching end lobes on the same face, the reverse of butadiene's: thermal ring closure of a triene is disrotatory. "
               "In the excited state ψ₄* is the HOMO, with opposite end lobes: photochemical closure is conrotatory. Three electron pairs against two: odd and even give opposite rules.")
        rows = [[L[k], ev(E[k]), "filled" if k < nocc else "empty", str(k)] for k in range(n)]
    col = {kk: [0.0, PHASE] for kk in keys}
    views.append({"id": key, "kind": "3d", "tab": fig, "sub": f"{tab} π MOs", "mols": keys, "colors": col, "scale": SCALE, "mapLabel": "Show the orbital lobes",
                  "title": f"The π molecular orbitals of {tab}", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* orbital energies (Kohn–Sham) and isosurfaces at ±0.05 e<sup>1/2</sup>/bohr<sup>3/2</sup>, from the Chapter 14 live figure's calculation. An asterisk marks an antibonding orbital.",
                            "head": ["Orbital", "Energy", "Ground state", "Nodes between nuclei"], "rows": rows}})

# ---------------------------------------------------------------- transition states (ORCA on Omen; orca_import.py)
R_kJ = 8.314462618e-3
def m(x, nd=0): return f"{x:.{nd}f}".replace("-", "−")
TEAL, ORANGE, PURPLE, GOLD, GREY = "#1b9e8f", "#e07b39", "#7a5bc2", "#c9a227", "#6b7280"
REACT = [("cb_conrot", "cyclobutene", "butadiene", (2, 3)), ("dmcb_conrot", "dmcb", "ez_hexadiene", (1, 4)),
         ("cope_chair", "hexadiene", "hexadiene", (2, 10)), ("cope_boat", "hexadiene", "hexadiene", (2, 10)), ("claisen", "ave", "pentenal", (2, 10))]
if all(k in T for k in ["cb_conrot", "dmcb_conrot", "cope_chair", "cope_boat", "claisen", "cyclobutene", "butadiene", "dmcb", "ez_hexadiene", "hexadiene", "ave", "pentenal"]):
    PART = {"cb_conrot": [(2, 3)], "dmcb_conrot": [(1, 4)], "cope_chair": [(2, 10), (0, 8)], "cope_boat": [(2, 10), (0, 8)], "claisen": [(2, 10), (0, 8)]}
    for ts, pr in PART.items():   # transition states: ordinary bonds plus the ones breaking or forming, none of the cross-ring contacts a long cutoff catches
        at = T[ts]["atoms"]
        def keep(i, j, r):
            if (min(i, j), max(i, j)) in pr: return True
            hy = "H" in (at[i]["el"], at[j]["el"]); return r < (1.25 if hy else 1.70)
        T[ts]["bonds"] = [bd for bd in T[ts]["bonds"] if keep(*bd)]
        for i, j in pr:
            if not any({i, j} == {a_, b_} for a_, b_, _ in T[ts]["bonds"]): T[ts]["bonds"].append([i, j, float(np.linalg.norm(np.array(at[i]["xyz"]) - np.array(at[j]["xyz"])))])
    Hh = lambda k: (T[k]["e_tz"] + T[k]["h_corr"]) * HART
    Gg = lambda k: (T[k]["e_tz"] + T[k]["g_corr"]) * HART
    def dist(k, i, j):
        X = np.array([a["xyz"] for a in T[k]["atoms"]]); return float(np.linalg.norm(X[i] - X[j])) * 100
    B = {ts: {"dH": Hh(ts) - Hh(r), "dG": Gg(ts) - Gg(r), "rH": Hh(p) - Hh(r), "rG": Gg(p) - Gg(r), "imag": T[ts]["imag_cm"][0]} for ts, r, p, _ in REACT}
    sc, scn = shared_scale(T, ["cyclobutene", "cb_conrot", "butadiene"])
    def SHAPEof(s_): return {"neg": s_["neg"], "pos": s_["pos"], "note": "These views are about shape, so they open with the map hidden; switch it on to see the charge distribution (one shared color scale per view)."}
    SHAPE = SHAPEof(scn)
    def tsrow(lab, ts):
        b = B[ts]; return [lab, m(b["dH"]), m(b["dG"]), m(b["rH"]), f"{b['imag']:.0f}i cm⁻¹"]
    HEAD = ["Reaction", "ΔH‡, kJ/mol", "ΔG‡, kJ/mol", "ΔH (overall), kJ/mol", "Imaginary frequency of the transition state, cm⁻¹"]
    CAP = ("Gas phase, 298.15 K, 1 atm. Geometries and frequencies at B3LYP-D3(BJ)/6-31G* (ORCA 6.1.1: Opt or OptTS, then analytic Freq; each transition state has exactly one imaginary frequency, "
           "and an IRC from it connects the reactant and product); energies at B3LYP-D3(BJ)/def2-TZVP with the 6-31G* thermal corrections (ΔG‡ with ORCA's quasi-RRHO entropy; RIJCOSX throughout).")
    # 30.3: cyclobutene opening
    b = B["cb_conrot"]; d = dist("cb_conrot", 2, 3)
    Xc = np.array([a["xyz"] for a in T["cyclobutene"]["atoms"]]); d0 = max(r for i, j, r in T["cyclobutene"]["bonds"] if T["cyclobutene"]["atoms"][i]["el"] == T["cyclobutene"]["atoms"][j]["el"] == "C") * 100
    txt = ("Section 30.3, computed: cyclobutene opening to 1,3-butadiene, with the transition state between them. Turn the middle structure and look at the two CH₂ ends: "
           "both have twisted the same way, like two wheels on one axle. That is conrotatory motion, the path the HOMO of butadiene (ψ₂ in Figure 30.2) allows for the thermal reaction. "
           f"In the transition state the breaking C–C bond is stretched to {d:.0f} pm (from {d0:.0f} pm in cyclobutene), and its one imaginary vibration, {b['imag']:.0f}i cm⁻¹, is that twisting, ring-opening motion. "
           f"The barrier comes out at {m(b['dH'])} kJ/mol in enthalpy; the measured activation energy is 136 kJ/mol (32.5 kcal/mol), which corresponds to an activation enthalpy of about 134 kJ/mol (Ea − RT), close to it. "
           f"The opening releases {m(-b['rH'])} kJ/mol (to s-trans-butadiene), because it relieves the strain of the four-membered ring (this method overstates it: gas-phase heats of formation give roughly 47 kJ/mol). "
           "That is why the book says the diene-to-cyclobutene closure is seen only in reverse: the equilibrium lies far on the diene side, so heating a cyclobutene opens it, and heating butadiene does not close it.")
    views.append({"id": "conrot", "kind": "3d", "tab": "Section 30.3", "sub": "cyclobutene opening", "mols": ["cyclobutene", "cb_conrot", "butadiene"], "colors": sc, "scale": SHAPE, "mapOff": True,
                  "title": "Cyclobutene opens conrotatory", "text": txt,
                  "table": {"caption": CAP + " Measured activation energy (32.5 kcal/mol): the gas-phase kinetics of W. D. Walters and co-workers, as quoted in later studies of cyclobutene ring opening.", "head": HEAD, "rows": [tsrow("cyclobutene → 1,3-butadiene", "cb_conrot")]}})
    mols["conrot"] = {"cyclobutene": mol_entry(T["cyclobutene"], "cyclobutene"), "cb_conrot": mol_entry(T["cb_conrot"], "transition state (conrotatory)"), "butadiene": mol_entry(T["butadiene"], "1,3-butadiene (s-trans)")}
    # 30.3: cis-3,4-dimethylcyclobutene
    b = B["dmcb_conrot"]; d = dist("dmcb_conrot", 1, 4)
    sc2, sc2n = shared_scale(T, ["dmcb", "dmcb_conrot", "ez_hexadiene"])
    txt = ("Section 30.3, computed: the book's test case, cis-3,4-dimethylcyclobutene. Both methyls start on the same face of the ring. "
           "In the conrotatory transition state the two ring carbons turn the same way, so one methyl swings outward, away from the ring, and the other swings inward, toward the other end. "
           "Followed downhill (an IRC calculation from the transition state), the path ends at (2E,4Z)-2,4-hexadiene: the outward methyl becomes E, the inward one Z, just as the book's figure of the thermal ring openings shows. "
           "A disrotatory opening would have turned both methyls outward and given (2E,4E); that path is not followed when the reaction is run by heating. "
           f"The breaking bond is {d:.0f} pm long in the transition state, and the barrier is {m(b['dH'])} kJ/mol, about the same as for cyclobutene itself; the opening releases {m(-b['rH'])} kJ/mol.")
    views.append({"id": "dmcb", "kind": "3d", "tab": "Section 30.3", "sub": "cis-3,4-dimethylcyclobutene", "mols": ["dmcb", "dmcb_conrot", "ez_hexadiene"], "colors": sc2, "scale": SHAPEof(sc2n), "mapOff": True,
                  "title": "One methyl out, one in: (2E,4Z)", "text": txt,
                  "table": {"caption": CAP, "head": HEAD, "rows": [tsrow("cis-3,4-dimethylcyclobutene → (2E,4Z)-2,4-hexadiene", "dmcb_conrot")]}})
    mols["dmcb"] = {"dmcb": mol_entry(T["dmcb"], "cis-3,4-dimethylcyclobutene"), "dmcb_conrot": mol_entry(T["dmcb_conrot"], "transition state (conrotatory)"), "ez_hexadiene": mol_entry(T["ez_hexadiene"], "(2E,4Z)-2,4-hexadiene")}
    # 30.8: Cope
    bc, bb = B["cope_chair"], B["cope_boat"]
    sc3, sc3n = shared_scale(T, ["hexadiene", "cope_chair", "cope_boat"])
    txt = ("Section 30.8, computed: the Cope rearrangement of 1,5-hexadiene into itself, through the six-membered cyclic transition state the book describes. "
           "It can go two ways. In the chair transition state the six carbons sit like a cyclohexane chair; in the boat, like a cyclohexane boat. "
           f"In both, one C–C σ bond is breaking while a new one forms at the other end, each {dist('cope_chair', 2, 10):.0f} pm long in the chair ({dist('cope_boat', 2, 10):.0f} pm in the boat): "
           "the two bonds change at the same time, a single concerted step. "
           f"The chair lies lower: its barrier is {m(bc['dH'])} kJ/mol against {m(bb['dH'])} kJ/mol for the boat, {int(m(bb['dH'])) - int(m(bc['dH']))} kJ/mol apart. Fewer eclipsed, crowded hydrogens, as in a cyclohexane chair (Chapter 4), are part of the usual explanation; an orbital interaction between the two allyl halves in the boat is another, and the calculation doesn't separate them. "
           "Measured values are 140 kJ/mol for the chair and 187 kJ/mol for the boat (33.5 and 44.7 kcal/mol). This method gets the order right and the chair close, but places the boat too low. "
           "The overall reaction energy is zero, since the product is the same molecule.")
    views.append({"id": "cope", "kind": "3d", "tab": "Section 30.8", "sub": "Cope: chair and boat", "mols": ["hexadiene", "cope_chair", "cope_boat"], "colors": sc3, "scale": SHAPEof(sc3n), "mapOff": True,
                  "title": "The Cope rearrangement: chair or boat?", "text": txt,
                  "table": {"caption": CAP + " Measured ΔH‡: 33.5 ± 0.5 kcal/mol (chair) and 44.7 ± 2.0 kcal/mol (boat; M. J. Goldstein and M. S. Benzon, J. Am. Chem. Soc. 1972, 94, 7147), as compiled in PubMed Central article PMC2837782.",
                            "head": HEAD, "rows": [tsrow("1,5-hexadiene, chair transition state", "cope_chair"), tsrow("1,5-hexadiene, boat transition state", "cope_boat")]}})
    mols["cope"] = {"hexadiene": mol_entry(T["hexadiene"], "1,5-hexadiene"), "cope_chair": mol_entry(T["cope_chair"], "chair transition state"), "cope_boat": mol_entry(T["cope_boat"], "boat transition state")}
    # 30.8: Claisen
    bl = B["claisen"]; co, cc = dist("claisen", 2, 10), dist("claisen", 0, 8)
    q = T["claisen"]["iao_charges"]; X = np.array([a["xyz"] for a in T["claisen"]["atoms"]]); el = [a["el"] for a in T["claisen"]["atoms"]]
    heavy = [i for i, e in enumerate(el) if e != "H"]
    owner = {i: (i if el[i] != "H" else min(heavy, key=lambda j: np.linalg.norm(X[i] - X[j]))) for i in range(len(el))}
    allyl = sum(q[i] for i in range(len(el)) if owner[i] in (0, 1, 2))
    sc4, sc4n = shared_scale(T, ["ave", "claisen", "pentenal"])
    txt = ("Section 30.8, computed: the Claisen rearrangement of allyl vinyl ether to 4-pentenal, the simplest case of the reaction the book draws. "
           "The transition state is again a six-membered chair, but this time it is lopsided: "
           f"the C–O bond that is breaking has stretched to {co:.0f} pm, while the C–C bond that is forming is still {cc:.0f} pm long. "
           "Bond breaking runs ahead of bond making: the two happen simultaneously in the sense the textbook means, one concerted step, but not to the same extent. "
           f"Switch on the map: the allyl part of the transition state carries {sgn(allyl)} e of charge and the oxygen end the balance, so the transition state is slightly polar, like an allyl cation beside an enolate. "
           "Polar solvents are known to speed the reaction up (in water mostly by hydrogen bonding to the oxygen), which fits. "
           f"The barrier is {m(bl['dH'])} kJ/mol, lower than the Cope's (the textbook gives no measured value to compare), and the reaction releases {m(-bl['rH'])} kJ/mol, because it trades a C=C π bond for a stronger C=O π bond. "
           "That is what makes the Claisen rearrangement run one way only.")
    views.append({"id": "claisen", "kind": "3d", "tab": "Section 30.8", "sub": "Claisen", "mols": ["ave", "claisen", "pentenal"], "colors": sc4, "scale": sc4n,
                  "title": "The Claisen rearrangement: a lopsided chair", "text": txt,
                  "table": {"caption": CAP + " Charges from intrinsic atomic orbitals (B3LYP/6-31+G*), each hydrogen counted with its carbon; electrostatic potential at B3LYP/6-31+G* on the 0.002 e/bohr³ surface.",
                            "head": HEAD, "rows": [tsrow("allyl vinyl ether → 4-pentenal", "claisen")]}})
    mols["claisen"] = {"ave": mol_entry(T["ave"], "allyl vinyl ether"), "claisen": mol_entry(T["claisen"], "transition state (chair)"), "pentenal": mol_entry(T["pentenal"], "4-pentenal")}
    # the five paths
    ser = []; LAB = {"cb_conrot": "cyclobutene opening", "dmcb_conrot": "cis-3,4-dimethylcyclobutene opening", "cope_chair": "Cope, chair", "cope_boat": "Cope, boat", "claisen": "Claisen"}
    COL = {"cb_conrot": TEAL, "dmcb_conrot": PURPLE, "cope_chair": ORANGE, "cope_boat": GOLD, "claisen": GREY}
    lo, hi = 0, 0
    for ts, r, p, (i, j) in REACT:
        ir = T[ts]["irc"]; e = np.array(ir["e"]); Xs = [np.array(x) for x in ir["xyz"]]
        if np.linalg.norm(Xs[0][i] - Xs[0][j]) > np.linalg.norm(Xs[-1][i] - Xs[-1][j]): e = e[::-1]; Xs = Xs[::-1]
        s = np.concatenate([[0], np.cumsum([np.sqrt(((Xs[k + 1] - Xs[k]) ** 2).sum()) for k in range(len(Xs) - 1)])])
        it = int(np.argmax(e)); s = s - s[it]
        y = (e - T[r]["e_631gs"]) * HART
        ser.append({"xs": list(map(float, s)), "ys": list(map(float, y)), "color": COL[ts], "label": LAB[ts]}); lo = min(lo, y.min()); hi = max(hi, y.max())
    gaps = [(T[ts]["e_631gs"] - T[r]["e_631gs"]) * HART - B[ts]["dH"] for ts, r, p, _ in REACT]
    xr = (np.floor(min(min(c["xs"]) for c in ser)), np.ceil(max(max(c["xs"]) for c in ser)))
    svg = curves(ser, "distance along the path, Å (reactant ← transition state at 0 → product)", "energy relative to the reactant's most stable form, kJ/mol", xr, (np.floor(lo / 50) * 50, np.ceil(hi / 50) * 50 + 50), xstep=1, ystep=50)
    txt = ("Sections 30.3 and 30.8, computed: each transition state followed downhill in both directions (an intrinsic reaction coordinate, IRC), so every curve is one complete reaction: "
           "reactant on the left, the transition state at the top (distance 0), product on the right. "
           "Each is a single hill with no valley partway, the mark of a concerted pericyclic reaction: no intermediate is formed. "
           "Both cyclobutene openings and the Claisen run downhill overall, ending well below where they started; the two Cope curves end where they started, because the product is the same molecule as the reactant. "
           "The boat Cope curve stands well above the chair one, the chair-versus-boat difference of the Cope view. "
           "Two cautions when reading heights. Each IRC runs downhill only until it reaches the nearest valley, so its ends are conformers of the reactant and product that lie closest to the transition state, often less stable ones, and several curves start and end above zero. "
           f"(The Claisen run is the exception at its product end: optimized, that end lies {m((T['pentenal']['e_631gs'] - T['claisen']['irc_ends_opt']['forward']) * HART)} kJ/mol below the 4-pentenal conformer used in the table, so the table's ΔH for that reaction may be about that much too high.) "
           f"And the path energies are 6-31G* electronic energies, which put each top {m(min(gaps))} to {m(max(gaps))} kJ/mol above the barriers in the table, worked out with the larger basis set and with thermal energy included.")
    views.append({"id": "paths", "kind": "plot", "tab": "Sections 30.3 and 30.8", "sub": "five reaction paths", "title": "Five pericyclic reactions, start to finish", "text": txt,
                  "variants": [{"label": "Energy along each path", "svg": svg}],
                  "table": {"caption": CAP, "head": HEAD,
                            "rows": [tsrow("cyclobutene → 1,3-butadiene", "cb_conrot"), tsrow("cis-3,4-dimethylcyclobutene → (2E,4Z)-2,4-hexadiene", "dmcb_conrot"),
                                     tsrow("Cope, chair", "cope_chair"), tsrow("Cope, boat", "cope_boat"), tsrow("Claisen: allyl vinyl ether → 4-pentenal", "claisen")]}})

ORDER = ["butadiene", "hexatriene", "conrot", "dmcb", "cope", "claisen", "paths"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>The π molecular orbitals come from the Chapter 14 live figure's calculation: B3LYP/6-31G* geometries and Kohn–Sham orbitals in PySCF, the π orbitals picked as those at least 95% made of out-of-plane functions, "
       "drawn as isosurfaces at ±0.05 e<sup>1/2</sup>/bohr<sup>3/2</sup>.</p>"
       "<p>The transition states were computed in ORCA 6.1.1 on the author's computer: B3LYP-D3(BJ)/6-31G* optimizations with RIJCOSX (OptTS for the transition states, from hand-built guesses refined by constrained GFN2-xTB; minima from RDKit MMFF conformers) and analytic frequencies, with ORCA's quasi-RRHO entropy for ΔG‡, "
       "an IRC from each transition state to confirm the reactant and product it connects, and B3LYP-D3(BJ)/def2-TZVP single-point energies. The Claisen and cis-3,4-dimethylcyclobutene IRCs, which first stopped at an 80-step limit, were rerun to completion (up to 500 steps) on a second computer with the same ORCA version, and both ends of each were optimized and confirmed as minima (orca/ch30_irc_z8). Charge maps and charges at those geometries in PySCF (B3LYP/6-31+G*), as in the book's other live figures.</p>")
index = {"title": "Pericyclic reactions, computed", "where": "Live figure for Sections 30.1–30.8",
         "caption": "<b>Live figure.</b> The π molecular orbitals of butadiene and hexatriene, whose end lobes decide conrotatory or disrotatory, and the computed transition states of a cyclobutene opening, the Cope rearrangement (chair and boat) and the Claisen rearrangement.",
         "credit": "An original companion figure for Chapter 30 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
t = open(os.path.join(ROOT, "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Pericyclic reactions")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"][:120])
