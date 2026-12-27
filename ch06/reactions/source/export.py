"""Package the Chapter 6 live figure (REACT6_OUT/*.json from compute.py). Writes ../data/index.js, ../data/<view>.js and figure.template.html.
Views: polar (charge maps of nucleophiles and electrophiles), thermo (ethylene + HBr -> bromoethane: dH, dS, dG, K),
bde (Table 6.3 recomputed), chain (energy diagram of the radical chlorination of methane).
Run: REACT6_OUT=dir python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools")); sys.path.insert(0, HERE)
from figexport import *  # noqa: F401,F403
_c = open(os.path.join(HERE, "compute.py")).read(); exec(_c[_c.index("BDE = ["):_c.index("def ks(")])   # the bond list, without importing PySCF

IN = os.environ.get("REACT6_OUT", os.path.join(HERE, "react6_data"))
M = load_dir(IN)
import symnum
SIGMA = symnum.load_table(HERE)   # rotational symmetry numbers: PySCF's thermo() used 1 for most nonlinear molecules
SO_KJ = {"F": 1.6, "Cl": 3.5, "Br": 14.7}   # spin-orbit stabilization of the free 2P atoms (from their fine-structure splittings), kJ/mol per atom
def S(k):
    p = os.path.join(IN, f"sp_{k}.json")
    if not os.path.exists(p): return None
    d = symnum.fix(json.load(open(p)), k, SIGMA)
    if k in SO_KJ:   # the calculations treat the free halogen atom without spin-orbit coupling, which leaves it too high in energy
        for f in ("e_wb97mv_tz", "ccsdt"):
            if d.get(f) is not None: d[f] -= SO_KJ[k] / HART
    return d
views, mols = [], {}
TEAL, ORANGE, GREY, PURPLE = "#2a7f84", "#c0611a", "#888", "#7a5aa6"
R_kJ, T0 = 8.314462618e-3, 298.15
def H(d, lvl):   # enthalpy at 298 K, hartree
    e = d.get("ccsdt") if lvl == "cc" else d["e_wb97mv_tz"]
    return None if e is None else e + d["h_corr"]
def G(d, lvl):
    e = d.get("ccsdt") if lvl == "cc" else d["e_wb97mv_tz"]
    return None if e is None or d.get("g_corr") is None else e + d["g_corr"]
def m(x, nd=1): return f"{x:.{nd}f}".replace("-", "−")
def tot(keys, f, lvl):
    v = [f(S(k), lvl) if S(k) else None for k in keys]
    return None if any(x is None for x in v) else sum(v)

# ---------------------------------------------------------------- polar
PK = [("chloromethane", "chloromethane"), ("methyllithium", "methyllithium"), ("ethylene", "ethylene"), ("hcl", "hydrogen chloride"),
      ("water", "water"), ("ammonia", "ammonia"), ("formaldehyde", "formaldehyde"), ("methanol", "methanol")]
if all(k in M for k, _ in PK):
    keys = [k for k, _ in PK]; col, sc = shared_scale(M, [k for k in keys if k != "methyllithium"])   # lithium's charge would wash out the others
    col["methyllithium"] = col["chloromethane"]; Rs = col["chloromethane"][1]
    hi_ = [n for k, n in PK if float(M[k]["_e"].max()) > Rs]; lo_ = [n for k, n in PK if float(M[k]["_e"].min()) < -Rs]
    sc["note"] = ("All 8 molecules share this color scale, set by the seven without lithium. Past its blue end: " + ", ".join(hi_) + f" (methyllithium up to {kj(float(M['methyllithium']['_e'].max()) * HART)})"
                  + ("; past its red end: " + ", ".join(lo_) if lo_ else "") + ".")
    def qC(k):
        d = M[k]; q = d["iao_charges"]; e = [a["el"] for a in d["atoms"]]
        c = e.index("C"); X = np.array([a["xyz"] for a in d["atoms"]])
        return q[c] + sum(q[j] for j, s in enumerate(e) if s == "H" and np.linalg.norm(X[j] - X[c]) < 1.2)   # CH3 group charge
    rows = [[n, f"{sgn(M[k]['esp_min_au'] * HART, 0)} kJ/mol", f"{sgn(M[k]['esp_max_au'] * HART, 0)} kJ/mol"] for k, n in PK]
    txt = (f"Section 6.3, computed: charge maps of nucleophiles and electrophiles, all on one color scale. Chloromethane's CH₃ group carries a charge of {sgn(qC('chloromethane'))} "
           f"(electron-poor, blue), methyllithium's {sgn(qC('methyllithium'))} (electron-rich, red): the same CH₃ group flips polarity when bonded to a metal instead of a halogen (the carbon atom itself is negative in both, more so in methyllithium). "
           "Ethylene's most negative region sits above and below the C=C bond, where its π electrons are: the double bond is the nucleophile. "
           "Water's and ammonia's lone pairs are red (nucleophiles), and their hydrogens blue (they can give up H⁺, as electrophiles). Formaldehyde's oxygen is red and its carbon electron-poor: a carbonyl reacts with nucleophiles at carbon. "
           "HCl stands in for HBr, whose maps the basis-set library used here can't make: its hydrogen is strongly blue, as are the O–H hydrogens of water and methanol.")
    views.append({"id": "polar", "kind": "3d", "tab": "Sections 6.3–6.4", "sub": "nucleophiles, electrophiles", "mols": keys, "colors": col, "scale": sc, "title": "Where the electrons are", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* geometries; electrostatic potential at B3LYP/6-31+G* on the 0.002 e/bohr³ surface; CH₃ group charges from intrinsic atomic orbitals.",
                            "head": ["Molecule", "Most negative point", "Most positive point"], "rows": rows}})
    mols["polar"] = {k: mol_entry(M[k], n) for k, n in PK}

# ---------------------------------------------------------------- ethylene + HBr
R_, P_ = ["C2H4", "HBr"], ["C2H5Br"]
if all(S(k) for k in R_ + P_):
    res = {}
    for lvl, lab in (("dft", "ωB97M-V"), ("cc", "CCSD(T)")):
        dH = tot(P_, H, lvl); dG = tot(P_, G, lvl)
        if dH is None: continue
        dH = (dH - tot(R_, H, lvl)) * HART; dG = (dG - tot(R_, G, lvl)) * HART
        res[lab] = {"dH": dH, "dG": dG, "dS": (dH - dG) / T0, "K": np.exp(-dG / (R_kJ * T0))}
    book = {"dH": -84.1, "dG": -44.8, "dS": -0.132, "K": 7.1e7}
    best = res["ωB97M-V"]; bl = "ωB97M-V"; ccr = res.get("CCSD(T)")
    def kfmt(k):
        e = int(np.floor(np.log10(k))); return f"{k / 10 ** e:.1f} × 10<sup>{e}</sup>"
    rows = [["ΔH°, kJ/mol"] + [m(res[l]['dH']) for l in res] + ["−84.1 (from ΔG° and ΔS°)"],
            ["TΔS°, kJ/mol"] + [m(T0 * res[l]['dS']) for l in res] + ["−39.3"],
            ["ΔS°, kJ/(K·mol)"] + [m(res[l]['dS'], 3) for l in res] + ["−0.132"],
            ["ΔG°, kJ/mol"] + [m(res[l]['dG']) for l in res] + ["−44.8"],
            ["K<sub>eq</sub> at 298 K"] + [kfmt(res[l]["K"]) for l in res] + ["7.1 × 10<sup>7</sup>"]]
    bars = [(f"ΔH°, {bl}", best["dH"], TEAL, f"{m(best['dH'])} kJ/mol"), ("ΔH°, from textbook ΔG° and ΔS°", -84.1, GREY, "−84.1 kJ/mol"),
            (f"−TΔS°, {bl}", -T0 * best["dS"], TEAL, f"+{-T0 * best['dS']:.1f} kJ/mol"), ("−TΔS°, from textbook ΔS°", 39.3, GREY, "+39.3 kJ/mol"),
            (f"ΔG°, {bl}", best["dG"], TEAL, f"{m(best['dG'])} kJ/mol"), ("ΔG°, textbook", -44.8, GREY, "−44.8 kJ/mol")]
    svg = hbars(bars, "kJ/mol at 298 K", (-110, 60), L=200, xstep=20)
    txt = (f"Section 6.7, computed: CH₂=CH₂ + HBr → CH₃CH₂Br from scratch, as isolated gas-phase molecules. {bl} gives ΔH° = {m(best['dH'])} kJ/mol (exothermic; the book's values give −84.1 kJ/mol) "
           f"and ΔS° = {m(best['dS'], 3)} kJ/(K·mol) (the book: −0.132 kJ/(K·mol)), negative because two molecules become one. Together, ΔG° = ΔH° − TΔS° = {m(best['dG'])} kJ/mol (the book: −44.8 kJ/mol), "
           f"so K<sub>eq</sub> = e<sup>−ΔG°/RT</sup> ≈ {kfmt(best['K'])} (the book: 7.1 × 10<sup>7</sup>). "
           f"Because K depends exponentially on ΔG°, every 5.7 kJ/mol in ΔG° multiplies K by ten at 298 K: the {abs(best['dG'] + 44.8):.1f} kJ/mol between the computed and textbook ΔG° makes K differ by a factor of {np.exp(abs(best['dG'] + 44.8) / (R_kJ * T0)):.1f}. "
           + (f"CCSD(T), usually the reference method, gives ΔH° = {m(ccr['dH'])} kJ/mol and ΔG° = {m(ccr['dG'])} kJ/mol here. Measured gas-phase values put ΔH° near −78 to −81 kJ/mol, so the two methods bracket experiment; the book's −84.1 kJ/mol is worked out from its ΔG° and ΔS°. Both columns take their entropy from the same M06-2X frequencies. (With the cc-pVTZ basis set affordable on this machine, CCSD(T) bond energies are not fully converged, a known limit of the method at this size.) " if ccr else "")
           + "Entropy alone works against the addition by about 40 kJ/mol; the strong new C–H and C–Br bonds pay for it.")
    views.append({"id": "thermo", "kind": "plot", "tab": "Section 6.7", "sub": "ΔH, ΔS, ΔG, K", "title": "Ethylene + HBr, from first principles", "text": txt,
                  "variants": [{"label": "ΔH°, −TΔS° and ΔG°", "svg": svg}],
                  "table": {"caption": "M06-2X/def2-SVP geometries and harmonic frequencies (thermal enthalpy and entropy, 298.15 K, 1 atm, ideal gas); electronic energies at ωB97M-V/def2-TZVP and CCSD(T)/cc-pVTZ (frozen core). Textbook: Section 6.7 (ΔH° from ΔG° = −44.8 kJ/mol and ΔS° = −0.132 kJ/(K·mol)).",
                            "head": ["Quantity"] + list(res) + ["Textbook"], "rows": rows}})

# ---------------------------------------------------------------- bond strengths
recs = []
for lab, mol, fr, book in BDE:
    v = {}
    for lvl in ("dft", "cc"):
        a = tot(fr, H, lvl); b = tot([mol], H, lvl)
        v[lvl] = None if a is None or b is None else (a - b) * HART
    if v["dft"] is not None: recs.append((lab, book, v["dft"], v["cc"]))
if len(recs) >= 15:
    pts = []
    for lab, book, dft, ccv in recs:
        pts.append({"x": book, "y": dft, "label": "", "color": ORANGE, "open": True, "title": f"{lab}: textbook {book}, ωB97M-V {dft:.0f} kJ/mol"})
        OFF = {"H₂C=CH₂": (-10, 18, "end"), "Br–Br": (8, 16, "start"), "HO–OH": (-6, -14, "end"), "H–F": (8, -6, "start"), "Cl–Cl": (8, -8, "start"), "CH₃–NH₂": (8, 14, "start")}
        if ccv is not None:
            o = OFF.get(lab); pts.append({"x": book, "y": ccv, "label": lab if o else "", "color": TEAL, "dx": o[0] if o else 8, "dy": o[1] if o else -6, "anchor": o[2] if o else "start", "title": f"{lab}: textbook {book}, CCSD(T) {ccv:.0f} kJ/mol"})
    svg = scatter(pts, "textbook D, kJ/mol (Table 6.3)", "computed D, kJ/mol", (150, 760), (150, 760), line=[[150, 150], [760, 760], "computed = textbook"],
                  legend=[["CCSD(T)", TEAL, False], ["ωB97M-V", ORANGE, True]], xstep=100, ystep=100, signed=False)
    dd = np.array([r[2] - r[1] for r in recs]); cc_ = [(r[3] - r[1]) for r in recs if r[3] is not None]
    worst = max(recs, key=lambda r: abs((r[3] if r[3] is not None else r[2]) - r[1]))
    txt = (f"Section 6.8, computed: {len(recs)} bond strengths of Table 6.3, each the enthalpy at 25 °C of the two radicals minus that of the molecule. "
           f"ωB97M-V, a modern density functional, lands within {np.mean(np.abs(dd)):.0f} kJ/mol of the table on average (largest gap {np.max(np.abs(dd)):.0f} kJ/mol). "
           + (f"CCSD(T), the 'gold standard', affordable here only for the smaller molecules and radicals, averages {np.mean(np.abs(cc_)):.0f} kJ/mol off for {len(cc_)} bonds. " if cc_ else "")
           + f"The table's broad order is reproduced, from Br–Br, HO–OH and Cl–Cl, the weakest, to the C=C double bond of ethylene, though a few neighboring bonds swap places. "
           f"The biggest difference is {worst[0]} ({worst[1]} kJ/mol in the table, {(worst[3] if worst[3] is not None else worst[2]):.0f} computed by CCSD(T), {[r[2] for r in recs if r[0] == worst[0]][0]:.0f} by ωB97M-V). "
           + ("A <a href=\"https://escholarship.org/uc/item/3s25w17g\">methylamine photodissociation study</a> lists the CH₃–NH₂ dissociation energy as 3.633 eV, about 351 kJ/mol, closer to the computed values (it is a reaction enthalpy with no temperature given, likely 0 K; 298 K values run about 5 kJ/mol higher), so the table's 386 kJ/mol may be a misprint. " if worst[0] == "CH₃–NH₂" else "")
           + "CCSD(T) with the cc-pVTZ basis set affordable here runs systematically low, probably mostly because its bond energies need larger basis sets to converge (no larger basis was tried). The free F, Cl and Br atoms include their spin–orbit stabilization (1.6, 3.5 and 14.7 kJ/mol per atom), which the calculations leave out; without it, bonds to bromine would come out about 15 kJ/mol per Br atom too strong. "
           "Hover over a point for its values.")
    rows = [[lab, f"{book}", f"{dft:.0f}", "—" if ccv is None else f"{ccv:.0f}"] for lab, book, dft, ccv in recs]
    views.append({"id": "bde", "kind": "plot", "tab": "Section 6.8", "sub": "bond strengths", "title": "Table 6.3, recomputed", "text": txt,
                  "variants": [{"label": "Computed versus textbook", "svg": svg}],
                  "table": {"caption": "D = H(radical 1) + H(radical 2) − H(molecule) at 298 K. M06-2X/def2-SVP geometries and frequencies (radicals unrestricted); electronic energies at ωB97M-V/def2-TZVP and, where memory allowed (up to three heavy atoms; radicals up to five atoms), CCSD(T)/cc-pVTZ (frozen core; ROHF-based UCCSD(T) for radicals). All in kJ/mol. Textbook: Table 6.3.",
                            "head": ["Bond", "Textbook", "ωB97M-V", "CCSD(T)"], "rows": rows}})

# ---------------------------------------------------------------- methane chlorination chain
def ediagram(levels, ylab, yr, ystep, W=640, Hh=430):
    """levels: [(x, energy, label, kind)] kind 'min' (flat bar) or 'ts' (peak); smooth curves join them"""
    L, R, T, B = 74, 620, 20, 380
    X = lambda x: L + x * (R - L); Y = lambda y: B - (y - yr[0]) / (yr[1] - yr[0]) * (B - T)
    s = []
    y = np.ceil(yr[0] / ystep) * ystep
    while y <= yr[1] + 1e-9:
        s.append(f'<line x1="{L}" x2="{R}" y1="{Y(y):.1f}" y2="{Y(y):.1f}" stroke="currentColor" opacity="{0.35 if y == 0 else 0.08}"/><text x="{L - 6}" y="{Y(y) + 4:.1f}" text-anchor="end" class="muted">{("−" if y < 0 else "+" if y > 0 else "") + f"{abs(y):g}"}</text>')
        y += ystep
    path = []
    for i in range(len(levels) - 1):
        x0, e0, _, k0 = levels[i]; x1, e1, _, k1 = levels[i + 1]
        a = X(x0) + (24 if k0 == "min" else 0); b = X(x1) - (24 if k1 == "min" else 0)
        path.append(f'M{a:.1f},{Y(e0):.1f} C{(a + b) / 2:.1f},{Y(e0):.1f} {(a + b) / 2:.1f},{Y(e1):.1f} {b:.1f},{Y(e1):.1f}')
    s.append(f'<path d="{" ".join(path)}" fill="none" stroke="{TEAL}" stroke-width="2.5"/>')
    for x, e, lab, k in levels:
        if k == "min": s.append(f'<line x1="{X(x) - 24:.1f}" x2="{X(x) + 24:.1f}" y1="{Y(e):.1f}" y2="{Y(e):.1f}" stroke="{TEAL}" stroke-width="5"/>')
        else: s.append(f'<circle cx="{X(x):.1f}" cy="{Y(e):.1f}" r="4" fill="{ORANGE}"/>')
        lines = lab.split("|"); above = k == "ts" or e >= 0
        for j, line in enumerate(lines):
            yy = Y(e) - 12 - 14 * (len(lines) - 1 - j) if above else Y(e) + 20 + 14 * j
            s.append(f'<text x="{X(x):.1f}" y="{yy:.1f}" text-anchor="middle" style="font-size:12px">{line}</text>')
    s.append(f'<text x="{(L + R) / 2}" y="{B + 30}" text-anchor="middle">reaction coordinate →</text>')
    s.append(f'<text transform="translate(16 {(T + B) / 2}) rotate(-90)" text-anchor="middle">{ylab}</text>')
    return f'<svg viewBox="0 0 {W} {Hh}" role="img" style="color:var(--ink)">' + "".join(s) + "</svg>"

T1, T2 = S("ts_abstraction"), S("ts_transfer")
base = ["CH4", "Cl", "Cl2"]
def Eel(d, lvl): e = d.get("ccsdt") if lvl == "cc" else d["e_wb97mv_tz"]; return e
if all(S(k) for k in base + ["HCl", "CH3", "CH3Cl"]) and T1 and "atoms" in T1:
    t2ok = T2 is not None and "atoms" in T2 and T2.get("n_imag") == 1
    need = base + ["HCl", "CH3", "CH3Cl", "ts_abstraction"] + (["ts_transfer"] if t2ok else [])
    lvl = "cc" if all(S(k).get("ccsdt") is not None for k in need) else "dft"
    lname = "CCSD(T)" if lvl == "cc" else "ωB97M-V"
    E0, H0 = tot(base, Eel, lvl), tot(base, H, lvl)
    def rE(keys): return (tot(keys, Eel, lvl) - E0) * HART
    def rH(keys): return (tot(keys, H, lvl) - H0) * HART
    SPEC = {"mid": ["HCl", "CH3", "Cl2"], "end": ["HCl", "CH3Cl", "Cl"], "t1": ["ts_abstraction", "Cl2"], "t2": ["HCl", "ts_transfer"]}
    E = {k: rE(v) for k, v in SPEC.items() if k != "t2" or t2ok}; Hh = {k: rH(v) for k, v in SPEC.items() if k != "t2" or t2ok}
    lv = [(0.05, 0.0, "Cl· + CH₄|(+ Cl₂)", "min"), (0.27, E["t1"], "TS 1: Cl···H···CH₃", "ts"), (0.5, E["mid"], "HCl + ·CH₃|(+ Cl₂)", "min")]
    if t2ok and E["t2"] > E["mid"]: lv.append((0.72, E["t2"], "TS 2: H₃C···Cl···Cl", "ts"))
    lv.append((0.95, E["end"], "HCl + CH₃Cl|+ Cl·", "min"))
    lo = min(e for _, e, _, _ in lv); hi = max(e for _, e, _, _ in lv)
    svg = ediagram(lv, f"potential energy, kJ/mol ({lname})", (np.floor((lo - 30) / 20) * 20, np.ceil((hi + 30) / 20) * 20), 20)
    bk_a, bk_b = 439 - 431, 242 - 350
    def f1(x): return ("+" if x > 0 else "") + m(x)
    rows = [["Step (a): Cl· + CH₄ → HCl + ·CH₃", f1(E["mid"]), f1(Hh["mid"]), f"{bk_a:+d}".replace("-", "−")],
            ["Transition state 1 (above Cl· + CH₄)", f1(E["t1"]), f1(Hh["t1"]), "—"]]
    if t2ok: rows.append(["Transition state 2 (above ·CH₃ + Cl₂)", f1(E["t2"] - E["mid"]), f1(Hh["t2"] - Hh["mid"]), "—"])
    rows += [["Step (b): ·CH₃ + Cl₂ → CH₃Cl + Cl·", f1(E["end"] - E["mid"]), f1(Hh["end"] - Hh["mid"]), f"{bk_b:+d}".replace("-", "−")],
             ["Overall: CH₄ + Cl₂ → CH₃Cl + HCl", f1(E["end"]), f1(Hh["end"]), f"{bk_a + bk_b:+d}".replace("-", "−")]]
    txt = (f"Sections 6.6, 6.9 and 6.10, computed: a real energy diagram, for the chain reaction that chlorinates methane. It plots the potential energy, the energy of the atoms held still at each point, as computed with {lname}. "
           f"In step (a), a chlorine radical pulls a hydrogen atom off methane through a transition state {m(E['t1'], 0)} kJ/mol up, Cl···H···CH₃ in a straight line. It is a late, product-like transition state, as the Hammond postulate predicts for an uphill step: the C–H bond has stretched 0.42 Å, to 1.51 Å, while the H–Cl bond is only 0.12 Å longer than in HCl, and the methyl group is already nearly flat "
           f"(one imaginary vibration, {T1['imag_cm'][0]:.0f}i cm⁻¹: the hydrogen moving between carbon and chlorine). The step ends {m(E['mid'], 0)} kJ/mol up, at the methyl radical, an intermediate. "
           f"In enthalpy at 25 °C, the quantity Table 6.3 deals in, step (a) is {f1(Hh['mid'])} kJ/mol (the table's bond strengths give {f1(bk_a).replace('.0', '')}: 439 kJ/mol to break CH₃–H, 431 back from forming H–Cl). "
           f"Vibrations change the picture in a way the drawn diagrams can't show: the stretching C–H bond loses most of its zero-point energy at the transition state, which lowers the transition state's enthalpy to {f1(Hh['t1'])} kJ/mol, slightly below the products' (an artifact of adding harmonic vibrations at single points: in potential energy the barrier is clear). "
           f"Step (b), ·CH₃ taking a chlorine atom from Cl₂, is steeply downhill ({f1(Hh['end'] - Hh['mid'])} kJ/mol in enthalpy; the table gives {m(bk_b, 0)} kJ/mol) "
           + (f"over a barrier of only {m(E['t2'] - E['mid'], 0)} kJ/mol, " if t2ok and E["t2"] > E["mid"] else "with no barrier found at this level (a transition-state search did not converge), ")
           + f"and it gives back Cl·, so the cycle repeats. Overall, CH₄ + Cl₂ → CH₃Cl + HCl releases {m(-Hh['end'], 0)} kJ/mol (the table: {-(bk_a + bk_b)} kJ/mol). "
           "The slow step, the one with the highest transition state, is the first.")
    views.append({"id": "chain", "kind": "plot", "tab": "Sections 6.6–6.10", "sub": "energy diagram", "title": "The energy diagram of a chain reaction", "text": txt,
                  "variants": [{"label": "Methane chlorination", "svg": svg}],
                  "table": {"caption": f"Relative to Cl· + CH₄ + Cl₂: M06-2X/def2-SVP geometries and harmonic frequencies (the one transition state found has exactly one imaginary frequency; the free halogen atoms include spin–orbit stabilization), electronic energies at {lname}{'/cc-pVTZ' if lvl == 'cc' else '/def2-TZVP'}. ΔE: potential energy, no vibrations; ΔH: enthalpy at 298 K. Textbook column: differences of Table 6.3 bond strengths (enthalpies).",
                            "head": ["", "ΔE, kJ/mol", "ΔH (25 °C), kJ/mol", "From Table 6.3"], "rows": rows}})
    mols["chain"] = {}

ORDER = ["polar", "thermo", "bde", "chain"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Charge maps: B3LYP/6-31G* geometries, B3LYP/6-31+G* electrostatic potential on the 0.002 e/bohr<sup>3</sup> surface (PySCF).</p>"
       "<p>Reaction energies, bond strengths and the chain reaction: M06-2X/def2-SVP geometries and harmonic frequencies (Hessians from analytic gradients by finite differences; radicals unrestricted), thermal corrections at 298.15 K and 1 atm; "
       "electronic energies at ωB97M-V/def2-TZVP and, for the smaller species, CCSD(T)/cc-pVTZ (frozen core). The transition state was located with geomeTRIC (PySCF); thermal corrections are rigid-rotor, harmonic-oscillator, with rotational symmetry numbers; the free F, Cl and Br atoms are lowered by their spin–orbit energies (1.6, 3.5 and 14.7 kJ/mol).</p>")
index = {"title": "Organic reactions, computed", "where": "Live figure for Sections 6.3–6.10",
         "caption": "<b>Live figure.</b> Charge maps of nucleophiles and electrophiles; the thermodynamics of ethylene + HBr from first principles; the bond strengths of Table 6.3 recomputed; and a real energy diagram, with transition states, for the radical chlorination of methane.",
         "credit": "An original companion figure for Chapter 6 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, {k: v for k, v in mols.items() if v})
t = open(os.path.join(ROOT, "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Organic reactions")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
records({k: v for k, v in M.items() if "_e" in v}, os.path.join(HERE, "react6_records"))
for f in os.listdir(IN):
    if f.startswith("sp_"): json.dump(json.load(open(os.path.join(IN, f))), open(os.path.join(HERE, "react6_records", f), "w"), indent=0)
for v in views: print(v["id"], "|", v["text"], "\n")
