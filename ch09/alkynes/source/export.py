"""Package the Chapter 9 live figure (ALK9_OUT/*.json from compute.py). Writes ../data/index.js, ../data/<view>.js and figure.template.html.
Views: maps (acetylene and the secondary vinylic cation), vinylcat (making vinylic versus alkyl cations), h2 (two-step hydrogenation),
acidity (gas-phase acidities), anions (alkyl, vinylic and acetylide anion maps).
Run: ALK9_OUT=dir python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("ALK9_OUT", os.path.join(HERE, "alk9_data"))
def S(k):
    p = os.path.join(IN, f"sp_{k}.json"); return json.load(open(p)) if os.path.exists(p) else None
def MAP(k):
    p = os.path.join(IN, k + ".json")
    if not os.path.exists(p): return None
    x = json.load(open(p)); x["_v"] = unpack(x["verts"], "<f4").reshape(-1, 3); x["_f"] = unpack(x["faces"], "<u4").reshape(-1, 3); x["_e"] = unpack(x["esp"], "<f4"); return x
views, mols = [], {}
TEAL, ORANGE, GREY, PURPLE, BLUE = "#2a7f84", "#c0611a", "#888", "#7a5aa6", "#2f6db0"
T0, HP = 298.15, 2.5 * 8.314462618e-3 * 298.15          # H+ enthalpy, kJ/mol
def H(d): return d["e_wb97mv"] + d["h_corr"]
def m(x, nd=0): return f"{x:.{nd}f}".replace("-", "−")
def rx(left, right):
    a = [S(k) for k in left]; b = [S(k) for k in right]
    if any(x is None for x in a + b): return None
    return (sum(H(x) for x in b) - sum(H(x) for x in a)) * HART
def geo(d):
    return [a["el"] for a in d["atoms"]], np.array([a["xyz"] for a in d["atoms"]])

# ---------------------------------------------------------------- maps: acetylene and the vinylic cation
A, V = MAP("acetylene"), MAP("vinyl_cation_2")
if A and V:
    M2 = {"acetylene": A, "vinyl_cation_2": V}
    col = {k: own_relative(M2, k) for k in M2}
    sc = {"neg": "relatively electron-rich", "pos": "relatively electron-poor", "note": "Each molecule has its own color scale, centered on its own median: the cation is positive everywhere."}
    e, X = geo(A); cs = [i for i, s in enumerate(e) if s == "C"]; cc = np.linalg.norm(X[cs[0]] - X[cs[1]]) * 100
    def vmin(x):   # where the most negative / most positive surface points are, relative to the C≡C axis
        e_, X_ = geo(x); c_ = [i for i, s in enumerate(e_) if s == "C"]
        ax = X_[c_[1]] - X_[c_[0]]; ax /= np.linalg.norm(ax); mid = X_[c_].mean(0)
        i, j = int(np.argmin(x["_e"])), int(np.argmax(x["_e"]))
        def perp(p): d = p - mid; return np.linalg.norm(d - (d @ ax) * ax) / np.linalg.norm(d)
        return perp(x["_v"][i]), perp(x["_v"][j])
    pmin, pmax = vmin(A)
    ev, Xv = geo(V); cv = [i for i, s in enumerate(ev) if s == "C"]
    def nH(i): return sum(1 for j, s in enumerate(ev) if s == "H" and np.linalg.norm(Xv[j] - Xv[i]) < 1.2)
    def nC(i): return sum(1 for j in cv if j != i and np.linalg.norm(Xv[j] - Xv[i]) < 1.6)
    cp = [i for i in cv if nC(i) == 2 and nH(i) == 0]
    lin = None
    if cp:
        nb = [j for j in cv if j != cp[0] and np.linalg.norm(Xv[j] - Xv[cp[0]]) < 1.6]
        a1, a2 = Xv[nb[0]] - Xv[cp[0]], Xv[nb[1]] - Xv[cp[0]]; lin = np.degrees(np.arccos(a1 @ a2 / np.linalg.norm(a1) / np.linalg.norm(a2)))
    txt = (f"Section 9.3, computed: acetylene and a secondary vinylic cation, CH₂=C⁺–CH₃, the two molecules the book shows as charge maps. "
           f"Acetylene is linear, with a C≡C bond of {cc:.0f} pm (the book: 120 pm). Its most negative region wraps around the middle of the molecule, perpendicular to the C≡C axis: "
           "the two π bonds, at right angles to each other, add up to a cylinder of electron density, the negative belt. The hydrogens at the ends are the electron-poor (blue) regions. "
           + (f"In the vinylic cation the positive carbon is sp-hybridized: its two bonds to carbon make an angle of {lin:.0f}°, nearly a straight line. " if lin else "")
           + "Its most electron-poor regions lie above and below that carbon, where the empty p orbital is, and they are perpendicular to the π bond of the C=C next to it: an empty orbital that the π electrons can't help fill. "
           "Turn the cation to look along the C=C⁺ axis and the two regions line up at right angles.")
    rows = [["acetylene", f"{sgn(A['esp_min_au'] * HART, 0)} kJ/mol", f"{sgn(A['esp_max_au'] * HART, 0)} kJ/mol"],
            ["CH₂=C⁺–CH₃", f"{sgn(V['esp_min_au'] * HART, 0)} kJ/mol", f"{sgn(V['esp_max_au'] * HART, 0)} kJ/mol"]]
    views.append({"id": "maps", "kind": "3d", "tab": "Section 9.3", "sub": "acetylene and a vinylic cation", "mols": ["acetylene", "vinyl_cation_2"], "colors": col, "scale": sc,
                  "title": "A negative belt and an empty p orbital", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* geometries" + ("; analytic frequencies found no imaginary ones" if A.get("n_imag") == 0 and V.get("n_imag") == 0 else "") + "; electrostatic potential at B3LYP/6-31+G* on the 0.002 e/bohr³ surface.", "head": ["Molecule", "Least positive (most negative) point", "Most positive point"], "rows": rows}})
    mols["maps"] = {"acetylene": mol_entry(A, "acetylene"), "vinyl_cation_2": mol_entry(V, "CH₂=C⁺–CH₃ (vinylic cation)")}

# ---------------------------------------------------------------- vinylic versus alkyl cations
VC = [("methyl: CH₃Cl", "CH3Cl", "CH3+", PURPLE), ("primary alkyl: CH₃CH₂Cl", "C2H5Cl", "C2H5+", ORANGE), ("secondary vinylic: CH₂=CClCH₃", "2chloropropene", "propen2yl+", BLUE),
      ("secondary alkyl: (CH₃)₂CHCl", "iPrCl", "iPr+", TEAL), ("tertiary alkyl: (CH₃)₃CCl", "tBuCl", "tBu+", GREY), ("primary vinylic: CH₂=CHCl", "chloroethylene", "vinyl+", "#b23a48")]
vr = [(lab, rx([a], [b, "Cl-"]), col) for lab, a, b, col in VC]
if all(v is not None for _, v, _ in vr):
    vr.sort(key=lambda r: -r[1])
    svg = hbars([(lab, v, col, f"{m(v)} kJ/mol") for lab, v, col in vr], "ΔH° for R–Cl → R⁺ + Cl⁻ in the gas phase, kJ/mol", (0, 1100), L=230, xstep=200)
    d = {lab.split(":")[0]: v for lab, v, _ in vr}
    vb = S("vinyl+_bridged"); db = (H(vb) - H(S("vinyl+"))) * HART if vb else None
    txt = (f"Section 9.3, computed: the energy to pull chloride off a vinylic chloride, set beside Chapter 7's alkyl chlorides (same method). "
           f"The secondary vinylic cation, CH₂=C⁺–CH₃, costs {m(d['secondary vinylic'])} kJ/mol, between the primary alkyl cation ({m(d['primary alkyl'])} kJ/mol) and the secondary alkyl cation ({m(d['secondary alkyl'])} kJ/mol): "
           "close to the book's rule that a secondary vinylic cation forms about as readily as a primary alkyl one. "
           "One caution: the primary alkyl value is for the ethyl cation as computed in Chapter 7, which is bridged, a hydrogen shared between its two carbons; the classical CH₃CH₂⁺ the book draws would cost more. "
           f"The primary vinylic cation, CH₂=CH⁺, drawn classically, costs {m(d['primary vinylic'])} kJ/mol, more than any cation here except CH₃⁺ ({m(d['methyl'])} kJ/mol). "
           + (f"It has a bridged form too, a hydrogen over the middle of the C≡C, and the calculation puts that {m(-db)} kJ/mol lower (correlated calculations in the literature give about 13 kJ/mol). "
              "So even the best a primary vinylic chloride can do in the gas phase is a bridged ion, not the classical cation, which fits the book's remark that there is no clear evidence a primary vinylic cation exists. " if db is not None and db < 0 else
              "At that cost it is hard to imagine it forming in a reaction, which fits the book's remark that there is no clear evidence for one. ")
           + "That is why alkyne additions often avoid free vinylic cations and take more complex paths. All values are for isolated ions; a solvent would lower them all a great deal.")
    rows = [[lab, m(v, 1)] for lab, v, _ in vr]
    views.append({"id": "vinylcat", "kind": "plot", "tab": "Section 9.3", "sub": "vinylic cations", "title": "How hard is a vinylic cation to make?", "text": txt,
                  "variants": [{"label": "R–Cl → R⁺ + Cl⁻", "svg": svg}],
                  "table": {"caption": "ΔH° at 298.15 K, gas phase. B3LYP-D3(BJ)/6-31G* geometries and analytic frequencies (all minima), ωB97M-V/def2-TZVPD energies. Alkyl rows from Chapter 7's figure; the primary vinylic row is the classical ion (the bridged ion, a separate minimum, is lower, as the text says).", "head": ["Chloride", "ΔH°, kJ/mol"], "rows": rows}})

# ---------------------------------------------------------------- two-step hydrogenation
HS = [("acetylene", "ethylene", "ethane", "acetylene"), ("propyne", "propene", "propane", "propyne"), ("2-butyne → cis-2-butene", None, None, None)]
steps = []
for alk, ene, ane, lab in (("acetylene", "ethylene", "ethane", "acetylene"), ("propyne", "propene", "propane", "propyne"), ("2butyne", "cis2butene", "butane", "2-butyne")):
    a = rx([alk, "H2"], [ene]); b = rx([ene, "H2"], [ane])
    if a is not None and b is not None: steps.append((lab, a, b, ene))
if len(steps) == 3:
    bars = []
    for lab, a, b, ene in steps:
        bars += [(f"{lab}: first H₂", a, TEAL, f"{m(a)} kJ/mol"), ("  second H₂", b, ORANGE, f"{m(b)} kJ/mol")]
    svg = hbars(bars, "ΔH° for each hydrogenation step, kJ/mol", (-200, 60), L=200, rowh=28, xstep=40)
    tr = rx(["2butyne", "H2"], ["trans2butene"])
    diffs = [a - b for _, a, b, _ in steps]
    txt = (f"Section 9.5, computed: alkyne + H₂ → alkene, then alkene + H₂ → alkane, for three alkynes. In each, the first step releases more heat than the second, as the book says: "
           + "; ".join(f"{lab} {m(-a)} then {m(-b)} kJ/mol" for lab, a, b, _ in steps)
           + f". The first step releases {m(-max(diffs))}–{m(-min(diffs))} kJ/mol more. "
           "One way to read this: the first π bond broken, one of the alkyne's two, is weaker than the π bond left in the alkene (the C–H bonds formed differ between the steps too). "
           + (f"For 2-butyne, adding H₂ to give the trans alkene, the product of the lithium/ammonia reduction, releases more, {m(-tr)} kJ/mol: trans is more stable than cis, as in Chapter 7. " if tr is not None else "")
           + "Gas-phase enthalpies at 25 °C; this method runs about 5 kJ/mol high for alkene hydrogenation (Chapter 7) and about 8 kJ/mol high for the first step of acetylene (against measured heats of formation), so read the sizes as approximate; the difference between the steps is the point.")
    rows = [[lab, m(a, 1), m(b, 1), m(a + b, 1)] for lab, a, b, _ in steps]
    views.append({"id": "h2", "kind": "plot", "tab": "Section 9.5", "sub": "hydrogenation in two steps", "title": "Alkyne → alkene → alkane", "text": txt,
                  "variants": [{"label": "Each step's ΔH°", "svg": svg}],
                  "table": {"caption": "ΔH° at 298.15 K, gas phase. B3LYP-D3(BJ)/6-31G* geometries and analytic frequencies, ωB97M-V/def2-TZVP energies; alkenes and alkanes from Chapter 7. 2-Butyne goes through cis-2-butene (Lindlar).", "head": ["Alkyne", "First H₂, kJ/mol", "Second H₂, kJ/mol", "Both, kJ/mol"], "rows": rows}})

# ---------------------------------------------------------------- gas-phase acidity
AC = [("methane, CH₄", "a_methane", "a_methyl-", 60), ("ethylene, H₂C=CH₂", "a_ethylene", "a_vinyl-", 44), ("ammonia, NH₃", "a_ammonia", "a_amide-", 35), ("acetylene, HC≡CH", "a_acetylene", "a_acetylide-", 25)]
ar = []
for lab, a, b, pk in AC:
    x = rx([a], [b])
    if x is not None: ar.append((lab, x + HP, pk))
if len(ar) == 4:
    lo = min(v for _, v, _ in ar)
    ref = [v for lab, v, _ in ar if lab.startswith("acetylene")][0]
    svg = hbars([(lab, v - ref, [GREY, ORANGE, PURPLE, TEAL][i], f"+{m(v - ref)} kJ/mol (pKa {pk})") for i, (lab, v, pk) in enumerate(ar)],
                "cost to remove H⁺, above acetylene's, kJ/mol (gas phase; longer bar: weaker acid)", (0, 260), L=170, xstep=50)
    dd = {lab.split(",")[0]: v for lab, v, _ in ar}
    order_ok = dd["acetylene"] < dd["ammonia"] < dd["ethylene"] < dd["methane"]
    txt = (f"Section 9.7, computed: the enthalpy to remove a proton from each molecule in the gas phase, where no solvent muddies the comparison. "
           f"Methane needs {m(dd['methane'])} kJ/mol, ethylene {m(dd['ethylene'])} kJ/mol, ammonia {m(dd['ammonia'])} kJ/mol and acetylene {m(dd['acetylene'])} kJ/mol. "
           + ("The order matches the pKa values of Table 9.1 and of Section 9.7's text (ammonia, 35), with ammonia between ethylene and acetylene. That placement is the whole story of sodium amide: "
              f"amide ion, NH₂⁻, holds a proton far more tightly than acetylide does ({m(dd['ammonia'] - dd['acetylene'])} kJ/mol here), so it pulls H⁺ off acetylene easily. "
              f"Against ethylene the computed gas-phase margin is slim, only {m(dd['ethylene'] - dd['ammonia'])} kJ/mol, smaller than this method's likely error, so ammonia and ethylene are close at this level of theory (measured gas-phase values, 1688 kJ/mol for ammonia and 1704 ± 9 kJ/mol for ethylene in the NIST Chemistry WebBook, put the gap near 16 kJ/mol); in solution, where the pKa values were measured or estimated, the gap is 9 pKa units, and amide can't deprotonate ethylene. " if order_ok else "The order differs from Table 9.1 here; see the table. ")
           + f"From methane to acetylene, the carbon's hybridization goes from sp³ to sp² to sp, and the cost of removing H⁺ falls by {m(dd['methane'] - dd['acetylene'])} kJ/mol: "
           "the more s character in the orbital that keeps the electron pair, the more stable the anion. "
           "The numbers are huge because separating + and − charges in a vacuum is expensive; in solution the costs fall enormously, but the order is what the pKa scale reflects.")
    rows = [[lab, m(v, 1), f"{pk}"] for lab, v, pk in ar]
    views.append({"id": "acidity", "kind": "plot", "tab": "Section 9.7", "sub": "acidity", "title": "Amide ion, acetylene and ethylene: the computed acidity order", "text": txt,
                  "variants": [{"label": "Gas-phase acidity, relative to acetylene", "svg": svg}],
                  "table": {"caption": "ΔH°acid = H(R⁻) + H(H⁺) − H(RH) at 298.15 K, gas phase; H(H⁺) = 5/2 RT. B3LYP-D3(BJ)/6-31+G* geometries and analytic frequencies, ωB97M-V/def2-TZVPD energies (diffuse functions for the anions). pKa: Table 9.1 and Section 9.7.",
                            "head": ["Acid", "ΔH°acid, kJ/mol", "pKa (textbook)"], "rows": rows}})

# ---------------------------------------------------------------- anion maps
AN = [("methyl_anion", "methyl anion (sp³)"), ("vinyl_anion", "vinyl anion (sp²)"), ("acetylide", "acetylide anion (sp)")]
Ma = {k: MAP(k) for k, _ in AN}
if all(Ma.values()):
    col, sc = shared_scale(Ma, [k for k, _ in AN])
    def lone(k):
        x = Ma[k]; e, X = geo(x); i = int(np.argmin(x["_e"])); return x["esp_min_au"] * HART
    def qC(k):
        x = Ma[k]; e, X = geo(x); q = x["iao_charges"]
        cs = [i for i, s in enumerate(e) if s == "C"]
        def nh(i): return sum(1 for j, s in enumerate(e) if s == "H" and np.linalg.norm(X[j] - X[i]) < 1.2)
        c = min(cs, key=lambda i: nh(i)) if k != "methyl_anion" else cs[0]
        if k == "vinyl_anion": c = min(cs, key=lambda i: (nh(i), 0))
        return q[c]
    mins = {k: lone(k) for k, _ in AN}
    q3 = {k: qC(k) for k, _ in AN}
    def qall(k):   # all carbons together, each with its hydrogens: where the extra electron pair sits, by carbon frame
        x = Ma[k]; e, X = geo(x); q = x["iao_charges"]
        return sum(q[i] for i, s_ in enumerate(e) if s_ == "C") + sum(q[i] for i, s_ in enumerate(e) if s_ == "H")
    def qcarb(k):
        x = Ma[k]; e, _ = geo(x); q = x["iao_charges"]; return sum(q[i] for i, s_ in enumerate(e) if s_ == "C")
    em, Xm = geo(Ma["methyl_anion"]); hs = [i for i, s_ in enumerate(em) if s_ == "H"]; c0 = em.index("C")
    hch = np.mean([angle(Ma["methyl_anion"], hs[a], c0, hs[b]) for a, b in ((0, 1), (0, 2), (1, 2))])
    pyr = hch < 117
    txt = (f"Section 9.7, computed: the three anions on one color scale. "
           + (f"CH₃⁻ comes out pyramidal (H–C–H {hch:.0f}°), with its lone pair in an sp³-like orbital, as the book draws it. " if pyr else f"CH₃⁻ comes out nearly planar here (H–C–H {hch:.0f}°). ")
           + f"The charge on the anionic carbon falls from {sgn(q3['methyl_anion'])} in CH₃⁻ to {sgn(q3['vinyl_anion'])} in the vinyl anion and {sgn(q3['acetylide'])} in acetylide (in units of e; a charge below −1 is possible because the hydrogens carry a little positive charge), "
           f"but most of that drop is charge spreading to the second carbon: counted over all the carbons, the three carry {sgn(qcarb('methyl_anion'))}, {sgn(qcarb('vinyl_anion'))} and {sgn(qcarb('acetylide'))}. "
           "So one atom's charge can't isolate the effect of s character. "
           f"The most negative point on each surface, at the lone pair ({m(mins['methyl_anion'])}, {m(mins['vinyl_anion'])} and {m(mins['acetylide'])} kJ/mol), doesn't line up with the book's trend either, because the anions differ in size and shape as well as hybridization. "
           "The book's point, that an orbital with more s character holds its pair closer to the nucleus, shows most cleanly in the acidity view, where acetylene gives up its proton far more easily than ethylene or methane. Turn each anion to look at the lone pair end-on.")
    rows = [[n, f"{sgn(Ma[k]['esp_min_au'] * HART, 0)} kJ/mol", sgn(qC(k)), sgn(qcarb(k))] for k, n in AN]
    views.append({"id": "anions", "kind": "3d", "tab": "Section 9.7", "sub": "anion maps", "mols": [k for k, _ in AN], "colors": col, "scale": sc, "title": "Alkyl, vinylic and acetylide anions", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* geometries" + ("; analytic frequencies found no imaginary ones" if all(Ma[k].get("n_imag") == 0 for k, _ in AN) else "") + "; electrostatic potential at B3LYP/6-31+G* on the 0.002 e/bohr³ surface; charges from intrinsic atomic orbitals.", "head": ["Anion", "Most negative point", "Charge on the anionic carbon, e", "Charge on all carbons, e"], "rows": rows}})
    mols["anions"] = {k: mol_entry(Ma[k], n) for k, n in AN}

ORDER = ["maps", "vinylcat", "h2", "acidity", "anions"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Charge maps: B3LYP/6-31G* geometries, B3LYP/6-31+G* electrostatic potential on the 0.002 e/bohr<sup>3</sup> surface (PySCF).</p>"
       "<p>Reaction enthalpies: lowest MMFF94 conformers (RDKit) optimized at B3LYP-D3(BJ)/6-31G* (6-31+G* for the acidity set) with geomeTRIC, analytic harmonic frequencies, thermal corrections at 298.15 K; "
       "electronic energies at ωB97M-V/def2-TZVP (def2-TZVPD for ions, chlorides and the acidity set).</p>")
index = {"title": "Alkynes, computed", "where": "Live figure for Sections 9.3–9.7",
         "caption": "<b>Live figure.</b> Acetylene's negative belt and a vinylic cation's empty p orbital; how hard vinylic cations are to make; alkyne hydrogenation in two steps; the gas-phase acidities behind sodium amide's reactions; and the alkyl, vinylic and acetylide anions.",
         "credit": "An original companion figure for Chapter 9 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, {k: v for k, v in mols.items() if v})
t = open(os.path.join(ROOT, "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Alkynes")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
rec = os.path.join(HERE, "alk9_records"); os.makedirs(rec, exist_ok=True)
allmaps = {k: x for k, x in {"acetylene": A, "vinyl_cation_2": V, **{k: MAP(k) for k, _ in AN}}.items() if x}
records(allmaps, rec)
for f in os.listdir(IN):
    if f.startswith("sp_"): json.dump(json.load(open(os.path.join(IN, f))), open(os.path.join(rec, f), "w"), indent=0)
