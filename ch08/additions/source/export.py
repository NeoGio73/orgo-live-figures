"""Package the Chapter 8 live figure (ALK8_OUT/*.json from compute.py). Writes ../data/index.js, ../data/<view>.js and figure.template.html.
Views: bromo (bromonium ions), hydration (ethylene + water versus temperature), hbts (hydroboration transition states),
energies (each addition to ethylene), carbene (dichlorocarbene beside the methyl cation), polymer (one polymerization step).
Run: ALK8_OUT=dir python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("ALK8_OUT", os.path.join(HERE, "alk8_data"))
import symnum
SIGMA = symnum.load_table(HERE)   # rotational symmetry numbers: PySCF's thermo() used 1 for most nonlinear molecules
def S(k):
    p = os.path.join(IN, f"sp_{k}.json")
    if not os.path.exists(p): return None
    d = json.load(open(p)); return None if "failed" in d else symnum.fix(d, k, SIGMA)
views, mols = [], {}
TEAL, ORANGE, GREY, PURPLE, BLUE = "#2a7f84", "#c0611a", "#888", "#7a5aa6", "#2f6db0"
R_kJ, T0 = 8.314462618e-3, 298.15
def H(d): return d["e_wb97mv"] + d["h_corr"]
def G(d): return d["e_wb97mv"] + d["g_corr"]
def kfmt(k, svg=False):   # an equilibrium constant: 0.052, 41, or 1.6 × 10³ (×10<sup>3</sup> in HTML)
    if 0.01 <= k < 1000: return f"{k:.2g}"
    e = int(np.floor(np.log10(k))); man = f"{k / 10 ** e:.1f}"
    sup = str(e).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")) if svg else None
    return f"{man} × 10{sup}" if svg else f"{man} × 10<sup>{str(e).replace('-', '−')}</sup>"
def m(x, nd=0): return f"{x:.{nd}f}".replace("-", "−")
def rx(left, right, f=H):
    a = [S(k) for k, _ in left]; b = [S(k) for k, _ in right]
    if any(x is None for x in a + b): return None
    return (sum(c * f(x) for (k, c), x in zip(right, b)) - sum(c * f(x) for (k, c), x in zip(left, a))) * HART
def dist(d, i, j):
    X = np.array([a["xyz"] for a in d["atoms"]]); return float(np.linalg.norm(X[i] - X[j])) * 100

# ---------------------------------------------------------------- bromonium ions
BR = [("brom_ethylene", "ethylene"), ("brom_propene", "propene"), ("brom_isobutene", "2-methylpropene")]
if all(S(k) for k, _ in BR):
    recs = []
    for k, lab in BR:
        d = S(k); e = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
        br = e.index("Br"); cs = [i for i, s in enumerate(e) if s == "C"]
        a, b = sorted(((i, j) for i in cs for j in cs if i < j), key=lambda p: np.linalg.norm(X[p[0]] - X[p[1]]))[0]
        deg = lambda i: sum(1 for k2 in cs if k2 != i and np.linalg.norm(X[k2] - X[i]) < 1.65)
        lo, hi = (a, b) if deg(a) <= deg(b) else (b, a)      # lo: less substituted carbon
        q = d.get("iao_charges")
        def qg(i): return q[i] + sum(q[j] for j, s in enumerate(e) if s == "H" and np.linalg.norm(X[j] - X[i]) < 1.2)
        def qsub(i): return qg(i) + sum(qg(j) for j in cs if j not in (a, b) and np.linalg.norm(X[j] - X[i]) < 1.65)   # with its methyl groups
        recs.append({"lab": lab, "r_lo": dist(d, br, lo), "r_hi": dist(d, br, hi), "cc": dist(d, lo, hi), "q_lo": qsub(lo), "q_hi": qsub(hi), "imag": d["n_imag"]})
    svg = hbars([(r["lab"], r["r_hi"] - r["r_lo"], [GREY, TEAL, ORANGE][k], f"{r['r_hi'] - r['r_lo']:.0f} pm  ({r['r_lo']:.0f} and {r['r_hi']:.0f} pm)") for k, r in enumerate(recs)],
                "how much longer the C–Br bond to the more substituted carbon is, pm", (0, 80), L=150, rowh=44, xstep=10)
    e_, p_, i_ = recs
    open_ = i_["r_hi"] > 250
    txt = (f"Sections 8.2 and 8.3, computed: bromonium ions, alkene + Br⁺, optimized from a symmetric bridged start. In ethylene's, the bromine bridges both carbons equally, {e_['r_lo']:.0f} pm from each: "
           "the three-membered ring of the Kimball–Roberts proposal, which blocks one face and forces the second bromine, or water, to come in from the other. "
           f"Give one carbon a methyl group and the bridge tilts: in the propene ion the bromine sits {p_['r_lo']:.0f} pm from the CH₂ but {p_['r_hi']:.0f} pm from the CH(CH₃). "
           + (f"With two methyls (2-methylpropene) the bridge all but breaks: {i_['r_lo']:.0f} pm to the CH₂ and {i_['r_hi']:.0f} pm to the tertiary carbon, far longer than a bond, so this ion is close to an open tertiary carbocation with a bromine next door. "
              if open_ else f"With two methyls (2-methylpropene) it tilts further: {i_['r_lo']:.0f} pm to the CH₂ and {i_['r_hi']:.0f} pm to the tertiary carbon. ")
           + f"The more loosely held carbon carries more of the positive charge ({sgn(i_['q_hi'])} on the tertiary carbon with its two methyl groups in the 2-methylpropene ion, against {sgn(i_['q_lo'])} on its CH₂ group, in units of e), "
           "which is why water attacks it in halohydrin formation: the OH goes to the more substituted carbon, the Markovnikov direction, even though no free carbocation forms. "
           "Ions computed alone, in the gas phase; a solvent would stabilize them and would probably leave the trend, though it could change how open the most unsymmetrical ion is (not computed).")
    rows = [[r["lab"], f"{r['r_lo']:.0f}", f"{r['r_hi']:.0f}", f"{r['cc']:.0f}", sgn(r["q_lo"]), sgn(r["q_hi"])] for r in recs]
    views.append({"id": "bromo", "kind": "plot", "tab": "Sections 8.2–8.3", "sub": "bromonium ions", "title": "How evenly does bromine bridge?", "text": txt,
                  "variants": [{"label": "How lopsided the bridge is", "svg": svg}],
                  "table": {"caption": "B3LYP-D3(BJ)/def2-SVP geometries of the gas-phase cations (analytic frequencies: all real), started from a symmetric bridge. Distances in pm; charges (in units of e) from intrinsic atomic orbitals, each alkene carbon counted with its substituents: the hydrogens and methyl groups bonded to it. 'CH₂': the less substituted alkene carbon.",
                            "head": ["Bromonium ion of", "C–Br to CH₂", "C–Br to other C", "C–C", "Charge, CH₂ end", "Charge, other end"], "rows": rows}})

# ---------------------------------------------------------------- hydration versus temperature
HYD = ([("ethylene", 1), ("water", 1)], [("ethanol", 1)])
dH = rx(*HYD); dG = rx(*HYD, f=G)
if dH is not None:
    dS = (dH - dG) / T0                       # kJ/(K mol)
    Tc = dH / dS                              # K where dG = 0
    ts = np.arange(25, 301, 5); dGt = [dH - (t + 273.15) * dS for t in ts]
    K = lambda t: np.exp(-(dH - (t + 273.15) * dS) / (R_kJ * (t + 273.15)))
    svg = curves([{"xs": list(ts), "ys": dGt, "color": TEAL, "label": "ΔG° = ΔH° − TΔS° for ethylene + H₂O → ethanol (gases)"}],
                 "temperature, °C", "ΔG°, kJ/mol", (25, 300), (np.floor(min(dGt) / 10) * 10, np.ceil(max(dGt) / 10) * 10 + 10), xstep=25, ystep=10,
                 notes=[[250, dH - 523.15 * dS, f"250 °C: K ≈ {kfmt(K(250), svg=True)}", "middle"], [Tc - 273.15, 0, f"ΔG° = 0 near {Tc - 273.15:.0f} °C", "start"]])
    EXP_H = -234.0 - 52.4 + 241.83          # NIST WebBook: ethanol(g) −234 ± 2, ethylene(g) 52.4 ± 0.5; CODATA: water(g) −241.83 kJ/mol
    EXP_G = -167.9 - 68.4 + 228.6           # standard Gibbs energies of formation (CRC Handbook): ethanol(g) −167.9, ethylene(g) 68.4, water(g) −228.6 kJ/mol
    Tc_exp = EXP_H / ((EXP_H - EXP_G) / 298.15)
    txt = (f"Section 8.4, computed: ethylene + water → ethanol, all as gases. The addition releases heat: the calculation gives ΔH° = {m(dH, 1)} kJ/mol, "
           f"more than measured heats of formation give ({m(EXP_H, 1)} kJ/mol), an overshoot of about {abs(dH - EXP_H):.0f} kJ/mol, larger than this method's errors for the hydrogenations of Chapter 7, so read the numbers below as approximate. "
           f"The same goes for ΔG°: measured free energies of formation give {m(EXP_G, 1)} kJ/mol at 25 °C, against the computed {m(dG, 1)} kJ/mol, and put the crossing near {Tc_exp - 273.15:.0f} °C rather than the computed {Tc - 273.15:.0f} °C. "
           f"What matters is the shape. Two molecules become one, so ΔS° is negative ({m(dS * 1000)} J/(K·mol) computed) and the −TΔS° term grows with temperature: "
           f"ΔG° is negative at room temperature ({m(dG, 1)} kJ/mol computed, K ≈ {kfmt(K(25))}), crosses zero near {Tc - 273.15:.0f} °C, and is clearly positive at the 250 °C of the industrial process ({m(dH - 523.15 * dS, 1)} kJ/mol, K ≈ {kfmt(K(250))}). "
           "At 250 °C and 1 atm, most of the ethylene would stay unreacted at equilibrium. "
           "So why run hot? Because, as the textbook says, the process needs high temperatures and strongly acidic conditions to run at a usable rate (no rates were computed here). Industry trades a less favorable equilibrium for a usable rate, pushes the equilibrium back toward ethanol with high pressure (two moles of gas become one), and recycles the unreacted ethylene. "
           "It is the same balance as Chapter 7's cracking, in the opposite direction: entropy favors the side with more molecules, more so as the temperature rises. "
           "The line assumes ΔH° and ΔS° keep their 25 °C values, a fair approximation over this range.")
    rows = [[f"{t} °C", m(dH - (t + 273.15) * dS, 1), kfmt(K(t))] for t in (25, 100, 150, 200, 250, 300)]
    views.append({"id": "hydration", "kind": "plot", "tab": "Section 8.4", "sub": "hydration and temperature", "title": "Ethylene + water: why 250 °C is a compromise", "text": txt,
                  "variants": [{"label": "ΔG° versus temperature", "svg": svg}],
                  "table": {"caption": f"ΔH° = {m(dH, 1)} kJ/mol and ΔS° = {m(dS * 1000, 1)} J/(K·mol) at 298.15 K and 1 atm, gas phase: B3LYP-D3(BJ)/6-31G* geometries and frequencies (lowest MMFF94 conformers), ωB97M-V/def2-TZVP energies. ΔG°(T) = ΔH° − TΔS°; K = e<sup>−ΔG°/RT</sup>. Measured ΔH° from heats of formation: ethanol(g) −234 ± 2 and ethylene(g) 52.4 ± 0.5 kJ/mol (NIST Chemistry WebBook), water(g) −241.83 kJ/mol (CODATA).",
                            "head": ["Temperature", "ΔG°, kJ/mol (computed)", "K (computed)"], "rows": rows}})

# ---------------------------------------------------------------- hydroboration transition states
A, Mk, BH3, PR = S("ts_hb_anti"), S("ts_hb_mark"), S("BH3"), S("propene")
if A and Mk and BH3 and PR and A["n_imag"] == 1 and Mk["n_imag"] == 1:
    E0 = BH3["e_wb97mv"] + PR["e_wb97mv"]; H0 = H(BH3) + H(PR)
    def info(t):
        e = [a["el"] for a in t["atoms"]]; X = np.array([a["xyz"] for a in t["atoms"]]); b = e.index("B"); q = t["iao_charges"]
        c1, c2 = t["c1"], t["c2"]; cb = min((c1, c2), key=lambda i: np.linalg.norm(X[i] - X[b])); co = c2 if cb == c1 else c1
        hm = min((j for j, s in enumerate(e) if s == "H"), key=lambda j: np.linalg.norm(X[j] - X[co]) + (9 if np.linalg.norm(X[j] - X[b]) > 1.6 else 0))
        def qg(i): return q[i] + sum(q[j] for j, s in enumerate(e) if s == "H" and j != hm and np.linalg.norm(X[j] - X[i]) < 1.2)
        def qsub(i):   # the carbon with all its substituents: its own H atoms plus any methyl group on it (not the other alkene carbon)
            me = [j for j, s in enumerate(e) if s == "C" and j not in (c1, c2) and np.linalg.norm(X[j] - X[i]) < 1.65]
            return qg(i) + sum(qg(j) for j in me)
        return {"dE": (t["e_wb97mv"] - E0) * HART, "dH": (H(t) - H0) * HART, "bc": dist(t, b, cb), "ch": dist(t, co, hm), "bh": dist(t, b, hm),
                "q_co": qg(co), "q_co_sub": qsub(co), "q_cb": qg(cb), "imag": t["imag_cm"][0]}
    ia, im = info(A), info(Mk)
    lv = [(0.08, 0.0, "BH₃ + propene", "min"), (0.5, ia["dE"], "B to CH₂ (observed)", "ts"), (0.5, im["dE"], "B to CH (Markovnikov)", "ts")]
    def bar(lab, v, col, t): return (lab, v, col, t)
    svg = hbars([bar("B to CH₂: ΔE‡", ia["dE"], TEAL, f"{m(ia['dE'], 1)} kJ/mol"), bar("B to CH: ΔE‡", im["dE"], ORANGE, f"{m(im['dE'], 1)} kJ/mol"),
                 bar("B to CH₂: ΔH‡", ia["dH"], TEAL, f"{m(ia['dH'], 1)} kJ/mol"), bar("B to CH: ΔH‡", im["dH"], ORANGE, f"{m(im['dH'], 1)} kJ/mol")],
                "energy of the transition state relative to BH₃ + propene, kJ/mol", (min(0, np.floor(min(ia["dE"], im["dE"], ia["dH"], im["dH"]) / 10) * 10 - 10), np.ceil(max(ia["dE"], im["dE"], ia["dH"], im["dH"], 0) / 10) * 10 + 20), L=170, xstep=10)
    gap = im["dE"] - ia["dE"]
    ratio = np.exp((im["dH"] - ia["dH"]) / (R_kJ * T0))
    sa = A.get("scan") or []; sm = Mk.get("scan") or []
    def bar_scan(sc):
        es = [e for _, e in sc]; j = int(np.argmin(es[:4])); return (max(es[j + 1:]) - es[j]) * HART if len(es) > j + 1 else None
    ba, bm = bar_scan(sa), bar_scan(sm)
    txt = (f"Section 8.5, computed: the two ways BH₃ can add to propene, each through a single four-center transition state in which the C–B and C–H bonds form together on the same face. "
           f"With boron going to the CH₂ end (the observed, non-Markovnikov direction) the transition state lies {m(-ia['dE'], 1)} kJ/mol below the separated molecules; with boron going to the CH carbon, {m(-im['dE'], 1)} kJ/mol below. "
           f"The observed path is lower by {m(gap, 1)} kJ/mol ({m(im['dH'] - ia['dH'], 1)} kJ/mol in enthalpy), so it is strongly preferred. "
           "Both transition states lie below the separated molecules because BH₃, with its empty orbital, first binds to the π electrons in a complex; from that complex each path climbs a little before running down to the product. "
           + (f"The second chart follows each path in a constrained scan: from its π complex the boron-to-CH₂ path climbs less than {max(1, round(ba)):.0f} kJ/mol before running down to the product, the boron-to-CH path about {bm:.0f} kJ/mol. " if ba is not None and bm is not None else "")
           + f"In the preferred transition state the boron is {ia['bc']:.0f} pm from the CH₂ carbon and the moving hydrogen {ia['ch']:.0f} pm from the other carbon, still {ia['bh']:.0f} pm from boron: both bonds forming at once, on one face, which is why the addition is syn. "
           f"Counting the carbon receiving the hydrogen with all its substituents (its H atoms and, on the observed path, the methyl group), it carries {sgn(ia['q_co_sub'])} on the observed path against {sgn(im['q_co_sub'])} on the other: more positive charge at the more substituted carbon, the classic electronic argument. The calculation doesn't separate that from the steric effect; "
           "it fits the book's explanation, that the bulky BH₂ group bonds more easily to the less crowded carbon. "
           f"Each transition state has exactly one imaginary vibration ({ia['imag']:.0f}i and {im['imag']:.0f}i cm⁻¹), the motion of the bonds forming. "
           "These are gas-phase numbers for free BH₃; in the lab, BH₃ comes from its THF complex, which must give up its B–O bond first, so the energies relative to the starting materials would be quite different (that complex wasn't computed here).")
    rows = [["B to CH₂ (non-Markovnikov)", m(ia["dE"], 1), m(ia["dH"], 1), f"{ia['bc']:.0f}", f"{ia['ch']:.0f}", sgn(ia["q_co_sub"]), f"{ia['imag']:.0f}i"],
            ["B to CH (Markovnikov)", m(im["dE"], 1), m(im["dH"], 1), f"{im['bc']:.0f}", f"{im['ch']:.0f}", sgn(im["q_co_sub"]), f"{im['imag']:.0f}i"]]
    variants = [{"label": "Transition-state energies", "svg": svg}]
    eb = lambda d: d.get("e_b3lyp", d.get("e_b3lyp_631gs"))
    e0b = eb(BH3) + eb(PR)
    ser = []
    for t, col, lab in ((A, TEAL, "boron to CH₂"), (Mk, ORANGE, "boron to CH")):
        sc = t.get("scan") or []
        if len(sc) > 2:
            xs = [d * 100 for d, _ in sc]; ys = [(e - e0b) * HART for _, e in sc]
            ser.append({"xs": xs, "ys": ys, "color": col, "label": f"{lab}: constrained scan (B3LYP-D3)", "dots": list(zip(xs, ys))})
    if ser:
        lo = min(min(c["ys"]) for c in ser); hi = max(max(c["ys"]) for c in ser)
        variants.append({"label": "The path, step by step", "svg": curves(ser, "C···H distance as the hydrogen moves from boron to carbon, pm (right to left)", "energy relative to BH₃ + propene, kJ/mol",
                                                                          (120, 260), (np.floor(lo / 10) * 10 - 10, np.ceil(hi / 10) * 10 + 20), xstep=20, ystep=10)})
    views.append({"id": "hbts", "kind": "plot", "tab": "Section 8.5", "sub": "hydroboration", "title": "Hydroboration's two transition states", "text": txt,
                  "variants": variants,
                  "table": {"caption": "Relative to BH₃ + propene. Transition states located with geomeTRIC at B3LYP-D3(BJ)/6-31G* from a numerical starting Hessian; analytic frequencies (one imaginary each); ωB97M-V/def2-TZVP energies; ΔH at 298 K. Distances in pm; charge (in units of e) on the carbon receiving H (with its substituents), intrinsic atomic orbitals.",
                            "head": ["Path", "ΔE‡, kJ/mol", "ΔH‡, kJ/mol", "B–C, pm", "C···H, pm", "Charge on C receiving H (with its substituents)", "Imaginary frequency"], "rows": rows}})

# ---------------------------------------------------------------- addition energies
AD = [("H₂ → ethane", [("ethylene", 1), ("H2", 1)], [("ethane", 1)]),
      ("Cl₂ → 1,2-dichloroethane", [("ethylene", 1), ("Cl2", 1)], [("dichloroethane", 1)]),
      ("Br₂ → 1,2-dibromoethane", [("ethylene", 1), ("Br2", 1)], [("dibromoethane", 1)]),
      ("H₂O → ethanol", [("ethylene", 1), ("water", 1)], [("ethanol", 1)]),
      ("½ O₂ → oxirane", [("ethylene", 1), ("O2", 0.5)], [("oxirane", 1)]),
      ("oxirane + H₂O → glycol", [("oxirane", 1), ("water", 1)], [("ethylene_glycol", 1)]),
      ("+ butane → hexane (one polymer step)", [("ethylene", 1), ("butane", 1)], [("hexane", 1)])]
ar = [(lab, rx(l, r), rx(l, r, f=G)) for lab, l, r in AD]
ar = [a for a in ar if a[1] is not None]
if len(ar) == len(AD):
    bars = []
    for lab, h, g in ar: bars += [(lab, h, TEAL, f"ΔH° {m(h)}"), ("", g, ORANGE, f"ΔG° {m(g)}")]
    svg = hbars(bars, "kJ/mol at 25 °C (teal: ΔH°; orange: ΔG°)", (np.floor(min(min(h, g) for _, h, g in ar) / 50) * 50, 100), L=250, rowh=22, xstep=50)
    d = {lab: (h, g) for lab, h, g in ar}
    hyd = d["H₂ → ethane"][0]
    def rel(k): return f"{m(-d[k][0])} kJ/mol"
    txt = (f"Sections 8.2–8.10, computed: each addition in this chapter, done to ethylene, as isolated molecules at 25 °C. "
           f"Every addition releases heat, because each trades the C=C π bond, the weaker part of the double bond, for two new σ bonds (the oxirane row, a ring opening, is driven by relieving ring strain instead). "
           f"Adding Cl₂ releases the most, {rel('Cl₂ → 1,2-dichloroethane')}; Br₂ releases less, {rel('Br₂ → 1,2-dibromoethane')}, because C–Br bonds are weaker than C–Cl bonds. "
           f"Hydrogenation releases {rel('H₂ → ethane')} (Table 7.2: 136 kJ/mol). Water releases the least, {rel('H₂O → ethanol')}, and its ΔG° is only {m(d['H₂O → ethanol'][1])} kJ/mol, so heat can tip it back (see the hydration view). "
           f"Epoxidation by oxygen, the industrial route to oxirane, releases {rel('½ O₂ → oxirane')}, and opening the strained ring with water another {rel('oxirane + H₂O → glycol')}. "
           f"Adding one ethylene to a chain, modeled as butane + ethylene → hexane, releases {rel('+ butane → hexane (one polymer step)')}. "
           "In every case ΔG° is less negative than ΔH° (orange bars shorter than teal): fewer molecules come out than go in (two become one, or one and a half become one for ½ O₂), and that costs entropy. "
           f"Treat the sizes as approximate: this method overshoots, by {abs(hyd + 136):.0f} kJ/mol for hydrogenation (against Table 7.2) and by about 15 kJ/mol for hydration (against measured heats of formation; see the hydration view), but the order and the reasons hold. "
           "Lab reagents such as peroxyacids, OsO₄ or BH₃ change the route and the rate; these numbers are the overall energy of turning ethylene into each product.")
    rows = [[("" if lab.startswith("oxirane") else "ethylene + ") + lab, m(h, 1), m(g, 1), m((h - g) / T0 * 1000)] for lab, h, g in ar]
    views.append({"id": "energies", "kind": "plot", "tab": "Sections 8.2–8.10", "sub": "addition energies", "title": "How much each addition releases", "text": txt,
                  "variants": [{"label": "ΔH° and ΔG°", "svg": svg}],
                  "table": {"caption": "Gas phase, 298.15 K, 1 atm. B3LYP-D3(BJ)/6-31G* geometries (def2-SVP for the whole molecule when it contains bromine) and analytic frequencies of the lowest MMFF94 conformers; O₂ as the triplet; ωB97M-V/def2-TZVP energies.",
                            "head": ["Reaction", "ΔH°, kJ/mol", "ΔG°, kJ/mol", "ΔS°, J/(K·mol)"], "rows": rows}})

# ---------------------------------------------------------------- polymerization step
PL = ([("ethylene", 1), ("butane", 1)], [("hexane", 1)])
ph = rx(*PL)
if ph is not None:
    pg = rx(*PL, f=G); ps = (ph - pg) / T0; Tc = ph / ps
    svg = hbars([("ΔH°", ph, TEAL, f"{m(ph, 1)} kJ/mol"), ("−TΔS° at 25 °C", -T0 * ps, ORANGE, f"+{m(-T0 * ps, 1)} kJ/mol"), ("ΔG° at 25 °C", pg, BLUE, f"{m(pg, 1)} kJ/mol")],
                "kJ/mol per ethylene added", (np.floor(ph / 20) * 20 - 20, np.ceil(-T0 * ps / 20) * 20 + 40), L=150, xstep=20)
    txt = (f"Section 8.10, computed: one propagation step, ethylene adding to a chain, modeled as butane + ethylene → hexane (the chain grows by –CH₂CH₂–). "
           f"Each ethylene added releases {m(-ph)} kJ/mol of heat: a π bond becomes a σ bond. That's why polymerization reactors need cooling, and why the propagation steps run downhill once a radical starts them. "
           f"But each monomer locked into the chain loses its freedom to move, ΔS° = {m(ps * 1000)} J/(K·mol), and the −TΔS° term grows with temperature. "
           f"Above the <i>ceiling temperature</i>, ΔH°/ΔS°, about {Tc - 273.15:.0f} °C here for gas-phase molecules at 1 bar, adding a monomer would no longer be favorable, and a chain would tend to unzip. "
           "Real polymerizations run in liquids or under high pressure, where monomers lose less entropy on joining and the ceiling temperature is different, but the balance is the same. "
           "This is the energy side of the chain reaction drawn in the text; the radical initiator only supplies the start.")
    rows = [["ΔH°", m(ph, 1) + " kJ/mol"], ["ΔS°", m(ps * 1000, 1) + " J/(K·mol)"], ["ΔG° at 25 °C", m(pg, 1) + " kJ/mol"], ["Ceiling temperature ΔH°/ΔS°", f"{Tc - 273.15:.0f} °C"]]
    views.append({"id": "polymer", "kind": "plot", "tab": "Section 8.10", "sub": "polymerization energy", "title": "The energy of one polymerization step", "text": txt,
                  "variants": [{"label": "ΔH°, −TΔS° and ΔG°", "svg": svg}],
                  "table": {"caption": "Butane + ethylene → hexane, gas phase, 1 bar. B3LYP-D3(BJ)/6-31G* geometries and frequencies of the lowest MMFF94 (all-anti) conformers; ωB97M-V/def2-TZVP energies. Conformational entropy of the chains is not included.",
                            "head": ["Quantity", "Value"], "rows": rows}})

# ---------------------------------------------------------------- carbene vs carbocation maps
MP = [("dichlorocarbene", "dichlorocarbene, :CCl₂"), ("methyl_cation", "methyl cation, CH₃⁺")]
Mm = {}
for k, _ in MP:
    p = os.path.join(IN, k + ".json")
    if os.path.exists(p):
        x = json.load(open(p)); x["_v"] = unpack(x["verts"], "<f4").reshape(-1, 3); x["_f"] = unpack(x["faces"], "<u4").reshape(-1, 3); x["_e"] = unpack(x["esp"], "<f4"); Mm[k] = x
if len(Mm) == 2:
    c, cat = Mm["dichlorocarbene"], Mm["methyl_cation"]
    col = {"dichlorocarbene": own_relative(Mm, "dichlorocarbene"), "methyl_cation": own_relative(Mm, "methyl_cation")}
    sc = {"neg": "relatively electron-rich", "pos": "relatively electron-poor", "note": "Each molecule has its own color scale, centered on its own median: the cation is positive everywhere, so on a shared scale it would be all blue."}
    q = c["iao_charges"]; e = [a["el"] for a in c["atoms"]]; ci = e.index("C")
    X = np.array([a["xyz"] for a in c["atoms"]]); cl = [i for i, s in enumerate(e) if s == "Cl"]
    v1, v2 = X[cl[0]] - X[ci], X[cl[1]] - X[ci]; ang = np.degrees(np.arccos(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2)))
    txt = (f"Section 8.9, computed: dichlorocarbene beside the methyl cation, the comparison the book draws. "
           "Each map is colored on its own scale, centered on the molecule's average, so that the pattern of electron-rich and electron-poor regions shows. "
           "Both have a blue region above and below the carbon, perpendicular to the plane of the atoms: the empty p orbital that makes each an electrophile. "
           "The difference is in the plane: the carbene has a red region pointing out from the carbon, away from the two chlorines, where its lone pair sits in the third sp² lobe. The cation has none. "
           f"The most negative point on the carbene's surface ({sgn(c['esp_min_au'] * HART, 0)} kJ/mol) lies straight out from the carbon along the lone pair, and the most positive ({sgn(c['esp_max_au'] * HART, 0)} kJ/mol) above the molecule, over the empty p orbital. "
           f"The Cl–C–Cl angle comes out at {ang:.0f}°, well under the 120° of an ideal sp² carbon: the lone pair crowds the two C–Cl bonds together. "
           f"Overall the carbene is neutral (its carbon carries {sgn(q[ci])} and each chlorine {sgn(q[cl[0]])}), while CH₃⁺ carries a full +1, which is why its map is positive everywhere. "
           "Turn the molecules to look along the empty p orbital and then edge-on at the lone pair.")
    rows = [["dichlorocarbene, :CCl₂", f"{sgn(c['esp_min_au'] * HART, 0)} kJ/mol", f"{sgn(c['esp_max_au'] * HART, 0)} kJ/mol"],
            ["methyl cation, CH₃⁺", f"{sgn(cat['esp_min_au'] * HART, 0)} kJ/mol", f"{sgn(cat['esp_max_au'] * HART, 0)} kJ/mol"]]
    views.append({"id": "carbene", "kind": "3d", "tab": "Section 8.9", "sub": "carbene and cation", "mols": [k for k, _ in MP], "colors": col, "scale": sc, "title": "A carbene and a carbocation", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* geometries (singlet dichlorocarbene); electrostatic potential at B3LYP/6-31+G* on the 0.002 e/bohr³ surface; charges from intrinsic atomic orbitals.",
                            "head": ["Molecule", "Least positive (most negative) point", "Most positive point"], "rows": rows}})
    mols["carbene"] = {k: mol_entry(Mm[k], n) for k, n in MP}

ORDER = ["bromo", "hydration", "hbts", "energies", "carbene", "polymer"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Molecules: lowest MMFF94 conformers (RDKit) optimized at B3LYP-D3(BJ)/6-31G* (def2-SVP for the whole molecule when it contains bromine) with geomeTRIC, analytic harmonic frequencies, thermal corrections at 298.15 K and 1 atm; "
       "electronic energies at ωB97M-V/def2-TZVP (PySCF). O₂ as the triplet.</p>"
       "<p>Hydroboration transition states: a constrained scan of the forming C–H distance from the π complex (eight points, 250 to 130 pm), then a geomeTRIC transition-state search from the highest scan point with a numerical starting Hessian, checked by analytic frequencies (one imaginary each).</p>"
       "<p>Bromonium ions: B3LYP-D3(BJ)/def2-SVP, from a symmetric bridge. Charge maps: B3LYP/6-31G* geometries, B3LYP/6-31+G* electrostatic potential on the 0.002 e/bohr<sup>3</sup> surface. Charges: intrinsic atomic orbitals.</p>")
index = {"title": "Alkene additions, computed", "where": "Live figure for Sections 8.2–8.10",
         "caption": "<b>Live figure.</b> How evenly bromine bridges in bromonium ions; why ethylene hydration is a compromise between equilibrium and rate; hydroboration's two transition states; the energy each addition releases; dichlorocarbene beside the methyl cation; and the energy of a polymerization step.",
         "credit": "An original companion figure for Chapter 8 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, {k: v for k, v in mols.items() if v})
t = open(os.path.join(ROOT, "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Alkene additions")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
rec = os.path.join(HERE, "alk8_records"); os.makedirs(rec, exist_ok=True)
records(Mm, rec)
for f in os.listdir(IN):
    if f.startswith("sp_"): json.dump(json.load(open(os.path.join(IN, f))), open(os.path.join(rec, f), "w"), indent=0)
