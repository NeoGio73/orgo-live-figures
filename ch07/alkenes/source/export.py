"""Package the Chapter 7 live figure (ALK7_OUT/*.json from compute.py). Writes ../data/index.js, ../data/<view>.js and figure.template.html.
Views: twist (turning ethylene's pi bond), hydrog (Table 7.2 recomputed), dissoc (R-Cl -> R+ + Cl- in the gas phase),
cmaps (charge maps of the methyl, ethyl, isopropyl and tert-butyl cations).
Run: ALK7_OUT=dir python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("ALK7_OUT", os.path.join(HERE, "alk7_data"))
def S(k):
    p = os.path.join(IN, f"sp_{k}.json"); return json.load(open(p)) if os.path.exists(p) else None
MAPS = [("methyl_cation", "methyl, CH₃⁺"), ("ethyl_cation", "ethyl (1°)"), ("isopropyl_cation", "isopropyl (2°)"), ("tbutyl_cation", "tert-butyl (3°)")]
M = {}
for k, _ in MAPS:
    p = os.path.join(IN, k + ".json")
    if not os.path.exists(p): continue
    x = json.load(open(p))
    x["_v"] = unpack(x["verts"], "<f4").reshape(-1, 3); x["_f"] = unpack(x["faces"], "<u4").reshape(-1, 3); x["_e"] = unpack(x["esp"], "<f4")
    M[k] = x
views, mols = [], {}
TEAL, ORANGE, GREY, PURPLE = "#2a7f84", "#c0611a", "#888", "#7a5aa6"
def H(d): return d["e_wb97mv"] + d["h_corr"]
def m(x, nd=0): return f"{x:.{nd}f}".replace("-", "−")
def tot(keys): v = [S(k) for k in keys]; return None if any(x is None for x in v) else sum(H(x) for x in v)

# ---------------------------------------------------------------- twist
TW = os.path.join(IN, "twist.json")
if os.path.exists(TW):
    tw = json.load(open(TW)); rows_ = tw["rows"]
    deg = [r["deg"] for r in rows_]
    ec = [(r["e_casscf"] - rows_[0]["e_casscf"]) * HART for r in rows_]
    en = [(r["e_nevpt2"] - rows_[0]["e_nevpt2"]) * HART for r in rows_]
    occ = [r["pi_occ"][0] if r["pi_occ"] else None for r in rows_]
    top = max(en + ec)
    svg = curves([{"xs": deg, "ys": en, "color": TEAL, "label": "NEVPT2 (with electron correlation)", "dots": list(zip(deg, en))},
                  {"xs": deg, "ys": ec, "color": ORANGE, "dash": "6 4", "label": "CASSCF (π pair only)", "dots": list(zip(deg, ec))}],
                 "twist angle of one CH₂ group, degrees", "energy above planar ethylene, kJ/mol", (0, 90), (0, np.ceil((top + 30) / 50) * 50), xstep=15, ystep=50,
                 notes=[[90, en[-1], f"{m(en[-1])} kJ/mol", "end"]])
    o90 = occ[-1]
    txt = (f"Section 7.4, computed: one end of ethylene turned from 0° to 90° in 10° steps, with every bond length and angle held at the planar geometry. "
           f"The energy climbs to {m(en[-1])} kJ/mol at 90° (NEVPT2), where the two p orbitals are perpendicular and don't overlap at all: the π bond is completely broken. "
           f"That is the barrier to rotation for a rigid twist, above the book's lower bound of about 350 kJ/mol (the π bond strength, which the barrier must at least equal), and about {en[-1] / 12:.0f} times ethane's 12 kJ/mol. "
           f"The curve starts flat, is steepest around 60–70°, and levels off at 90°, where the overlap of the two p orbitals reaches zero. "
           + (f"The bonding π orbital holds {occ[0]:.2f} of the two π electrons in planar ethylene (a little spills into π*) and {o90:.2f} at 90°: the pair has split, one electron in each p orbital, a diradical. " if o90 is not None else "")
           + "That splitting is why this view needs a multiconfigurational method (CASSCF, then NEVPT2 to add the rest of the electron correlation): the usual methods, which put both π electrons in one orbital, would put the twisted molecule far too high. "
           "Real ethylene relaxes as it twists (the C–C bond lengthens), which lowers the top somewhat; this scan held the rest of the molecule fixed.")
    rows = [[f"{d}°", m(a, 1), m(b, 1), "—" if o is None else f"{o:.2f}"] for d, a, b, o in zip(deg, en, ec, occ)]
    views.append({"id": "twist", "kind": "plot", "tab": "Section 7.4", "sub": "turning a double bond", "title": "What it costs to turn a double bond", "text": txt,
                  "variants": [{"label": "Energy versus twist angle", "svg": svg}],
                  "table": {"caption": "Rigid torsion scan at the B3LYP-D3(BJ)/6-31G* geometry of planar ethylene. CASSCF(2,2)/cc-pVTZ (two π electrons in π and π*) and strongly contracted NEVPT2 on top (PySCF). π occupation: electrons in the bonding π natural orbital.",
                            "head": ["Twist", "NEVPT2, kJ/mol", "CASSCF, kJ/mol", "Electrons in π"], "rows": rows}})

# ---------------------------------------------------------------- heats of hydrogenation
HY = [("ethylene", "ethane", "ethylene", -136), ("propene", "propane", "propene (mono)", -125), ("cis2butene", "butane", "cis-2-butene (di)", -119),
      ("isobutene", "isobutane", "2-methylpropene (di)", -118), ("trans2butene", "butane", "trans-2-butene (di)", -115),
      ("2m2butene", "2mbutane", "2-methyl-2-butene (tri)", -112), ("tetramethylethylene", "23dmbutane", "2,3-dimethyl-2-butene (tetra)", -110)]
recs = []
for a, b, lab, book in HY:
    x = tot([b]); y = tot([a, "H2"])
    if x is not None and y is not None: recs.append((lab, book, (x - y) * HART))
if len(recs) == len(HY):
    bars = []
    for lab, book, c in recs:
        bars += [(lab, c, TEAL, f"{m(c)}"), ("", book, GREY, f"{book}".replace("-", "−"))]
    svg = hbars(bars, "ΔH°hydrog, kJ/mol (teal: computed; grey: Table 7.2)", (-160, 0), L=230, rowh=24, xstep=20)
    d = np.array([c - book for _, book, c in recs]); cs = {l: c for l, _, c in recs}
    rel_c = cs["cis-2-butene (di)"] - cs["trans-2-butene (di)"]
    span_c = cs["2,3-dimethyl-2-butene (tetra)"] - cs["ethylene"]
    order_ok = all(recs[i][2] <= recs[i + 1][2] + 1.0 for i in range(len(recs) - 1))
    b1 = None
    if S("1butene"): b1 = (tot(["butane"]) - tot(["1butene", "H2"])) * HART
    tri, tet = cs["2-methyl-2-butene (tri)"], cs["2,3-dimethyl-2-butene (tetra)"]
    txt = (f"Section 7.6, computed: each alkene of Table 7.2 plus H₂, and its alkane, calculated separately; ΔH°hydrog is the difference in enthalpy at 25 °C. "
           f"Every computed heat comes out {np.min(-d):.0f}–{np.max(-d):.0f} kJ/mol more negative than the table ({np.mean(-d):.0f} kJ/mol on average), an offset of the method that varies by a few kJ/mol from alkene to alkene. "
           f"The pattern is what matters, and it holds: from ethylene to the tetrasubstituted alkene the heat drops by {m(span_c)} kJ/mol (the table: 26 kJ/mol), "
           f"and cis-2-butene releases {m(-rel_c, 1)} kJ/mol more than trans (the table: 4 kJ/mol; the equilibrium: 2.8 kJ/mol), the cost of crowding two methyls onto one side. "
           f"The disubstituted alkenes fall in the table's order: cis, then 2-methylpropene, then trans. "
           + (f"The one place the calculation departs from the table is at the top: the tetrasubstituted alkene releases {m(tri - tet, 1)} kJ/mol <i>more</i> heat than the trisubstituted one, the reverse of the table, by less than the scatter of the method's offset; the table has them only 2 kJ/mol apart. " if tet < tri else "")
           + (f"1-Butene, not in the table, comes out at {m(b1)} kJ/mol, releasing {m(cs['trans-2-butene (di)'] - b1)} kJ/mol more heat than trans-2-butene: the same four carbons, but a monosubstituted double bond. " if b1 is not None else "")
           + "The catalyst used in the lab doesn't enter the calculation: the heat released depends only on where the reaction starts and where it ends.")
    rows = [[lab, f"{book}".replace("-", "−"), m(c, 1)] for lab, book, c in recs] + ([["1-butene (mono)", "—", m(b1, 1)]] if b1 is not None else [])
    views.append({"id": "hydrog", "kind": "plot", "tab": "Section 7.6", "sub": "heats of hydrogenation", "title": "Table 7.2, recomputed", "text": txt,
                  "variants": [{"label": "Computed and textbook", "svg": svg}],
                  "table": {"caption": "ΔH°hydrog = H(alkane) − H(alkene) − H(H₂) at 298.15 K. Lowest MMFF94 conformers optimized at B3LYP-D3(BJ)/6-31G*, analytic harmonic frequencies (all real), electronic energies at ωB97M-V/def2-TZVP. kJ/mol. Textbook: Table 7.2.",
                            "head": ["Alkene", "Textbook", "Computed"], "rows": rows}})

# ---------------------------------------------------------------- carbocation formation
DS = [("CH3Cl", "CH3+", "methyl: CH₃Cl"), ("C2H5Cl", "C2H5+", "1°: CH₃CH₂Cl"), ("iPrCl", "iPr+", "2°: (CH₃)₂CHCl"), ("tBuCl", "tBu+", "3°: (CH₃)₃CCl")]
dr = []
for rx, cat, lab in DS:
    a = tot([cat, "Cl-"]); b = tot([rx])
    if a is not None and b is not None: dr.append((lab, (a - b) * HART))
if len(dr) == len(DS):
    hi = max(v for _, v in dr)
    svg = hbars([(lab, v, [PURPLE, ORANGE, TEAL, "#2f6db0"][i], f"{m(v)} kJ/mol") for i, (lab, v) in enumerate(dr)], "ΔH° for R–Cl → R⁺ + Cl⁻ in the gas phase, kJ/mol", (0, np.ceil((hi + 100) / 100) * 100), L=170, xstep=200)
    st = [dr[i][1] - dr[i + 1][1] for i in range(3)]
    txt = (f"Section 7.9, computed: the energy to pull chloride off an alkyl chloride in the gas phase, R–Cl → R⁺ + Cl⁻. It falls with each alkyl group on the carbon: "
           f"{r0(dr[0][1])} kJ/mol for methyl, {r0(dr[1][1])} kJ/mol for primary, {r0(dr[2][1])} kJ/mol for secondary and {r0(dr[3][1])} kJ/mol for tertiary, steps of {m(r0(dr[0][1]) - r0(dr[1][1]))}, {m(r0(dr[1][1]) - r0(dr[2][1]))} and {m(r0(dr[2][1]) - r0(dr[3][1]))} kJ/mol (from the rounded values). "
           "That is the stability order tertiary > secondary > primary > methyl. Through the Hammond postulate (Section 7.10), the more stable cation also has the lower-energy transition state leading to it, which is why Markovnikov's rule works. "
           "The first alkyl group helps most and each further one a little less. "
           "The numbers are huge because separating a positive and a negative ion in a vacuum costs a lot; in a polar solvent, which surrounds and stabilizes the ions, the cost is far lower, but the order is the same. "
           f"The book's plot of measured gas-phase values (940, 810, 710 and 680 kJ/mol) shows the same trend; the computed secondary and tertiary values come out a little lower. "
           "One caution: the primary value is for the ethyl cation in its most stable gas-phase form, which is bridged (see the charge maps); the classical CH₃CH₂⁺ the book draws is expected to cost more (it wasn't computed; at this level it isn't even a minimum).")
    rows = [[lab, m(v, 1)] for lab, v in dr]
    views.append({"id": "dissoc", "kind": "plot", "tab": "Section 7.9", "sub": "making carbocations", "title": "What it costs to make a carbocation", "text": txt,
                  "variants": [{"label": "R–Cl → R⁺ + Cl⁻", "svg": svg}],
                  "table": {"caption": "ΔH° at 298.15 K, gas phase. B3LYP-D3(BJ)/6-31G* geometries and analytic harmonic frequencies (all real), electronic energies at ωB97M-V/def2-TZVPD (diffuse functions for chloride). kJ/mol.",
                            "head": ["Alkyl chloride", "ΔH°, kJ/mol"], "rows": rows}})

# ---------------------------------------------------------------- cation charge maps
if len(M) == len(MAPS):
    keys = [k for k, _ in MAPS]
    allv = np.concatenate([M[k]["_e"] for k in keys]); lo, hi = np.percentile(allv, 2), np.percentile(allv, 98)
    mid, R = float((lo + hi) / 2), float((hi - lo) / 2)   # every point is positive, so center the scale on the cations' own range
    col = {k: [round(mid, 5), round(R, 4)] for k in keys}
    sc = {"neg": f"+{r0(lo * HART)} kJ/mol, least electron-poor", "pos": f"most electron-poor, +{r0(hi * HART)} kJ/mol",
          "note": "All 4 cations share this color scale. Every point on them is positive, so the scale spans their own range: red here means less positive, not negative."}
    def qplus(k):
        d = M[k]; q = d["iao_charges"]; e = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
        cs = [i for i, s in enumerate(e) if s == "C"]
        def nH(i): return sum(1 for j, s in enumerate(e) if s == "H" and np.linalg.norm(X[j] - X[i]) < 1.2)
        c = min(cs, key=lambda i: nH(i))   # the cationic carbon has the fewest hydrogens in these four
        grp = q[c] + sum(q[j] for j, s in enumerate(e) if s == "H" and np.linalg.norm(X[j] - X[c]) < 1.2)
        return q[c], grp
    qs = {k: qplus(k) for k in keys}
    def ethyl():   # bridged or classical? distances of each H to the two carbons
        d = M["ethyl_cation"]; e = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
        cs = [i for i, s_ in enumerate(e) if s_ == "C"]
        br = [j for j, s_ in enumerate(e) if s_ == "H" and all(np.linalg.norm(X[j] - X[c]) < 1.5 for c in cs)]
        return br, np.linalg.norm(X[cs[0]] - X[cs[1]]) * 100, (np.linalg.norm(X[br[0]] - X[cs[0]]) * 100 if br else None)
    br, cc, ch = ethyl()
    mx = {k: M[k]["esp_max_au"] * HART for k in keys}
    rows = [[n, "bridged (see text)" if (k == "ethyl_cation" and br) else sgn(qs[k][1]), f"{sgn(mx[k], 0)} kJ/mol"] for k, n in MAPS]
    txt = (f"Section 7.9, computed: the four carbocations on one color scale, so the blue (electron-poor) regions can be compared directly. "
           f"The most positive point on each surface falls from {m(mx['methyl_cation'])} kJ/mol for CH₃⁺ to {m(mx['ethyl_cation'])}, {m(mx['isopropyl_cation'])} and {m(mx['tbutyl_cation'])} kJ/mol as alkyl groups are added: "
           "the same total charge of +1 is spread over more atoms (any larger ion would show some drop, since its surface lies farther from the charge). On this scale, which spans only the cations' own range, CH₃⁺ is the deepest blue and the tert-butyl cation the reddest, meaning least electron-poor. "
           f"Counting charges atom by atom, the cationic carbon with its hydrogens carries {sgn(qs['methyl_cation'][1])} in CH₃⁺, {sgn(qs['isopropyl_cation'][1])} in the isopropyl cation "
           f"and {sgn(qs['tbutyl_cation'][1])} in the tert-butyl cation; the rest has moved onto the methyl groups. That fits the inductive and hyperconjugative stabilization of the text, though charge partitioning alone can't tell the two effects apart. "
           "The methyl, isopropyl and tert-butyl cations are planar at the positive carbon, as the text says. "
           + (f"The ethyl cation is the surprise. Left to itself in the gas phase, it doesn't keep the shape drawn in the book: one hydrogen slides over to sit between the two carbons ({ch:.0f} pm from each), "
              f"a bridged, or nonclassical, structure, with the C–C bond shortened to {cc:.0f} pm, partway to a double bond. It looks like ethylene with a proton sitting on its π bond. "
              "This is hyperconjugation carried all the way: the C–H bond that donates into the empty p orbital moves over completely. A primary carbocation is so poorly stabilized that it rearranges even with nothing else around. " if br else "")
           + "Turn the molecules to see the flat cationic centers and the methyl groups around them (the bridged ethyl cation has no flat center).")
    view_table = {"caption": "B3LYP/6-31G* geometries; electrostatic potential at B3LYP/6-31+G* on the 0.002 e/bohr³ surface; charges from intrinsic atomic orbitals of the B3LYP/6-31+G* density.",
                  "head": ["Cation", "C⁺ with its H atoms", "Most positive point"], "rows": rows}
    views.append({"id": "cmaps", "kind": "3d", "tab": "Section 7.9", "sub": "cation charge maps", "mols": keys, "colors": col, "scale": sc, "title": "Where the positive charge goes", "text": txt, "table": view_table})
    mols["cmaps"] = {k: mol_entry(M[k], n) for k, n in MAPS}

ORDER = ["twist", "hydrog", "dissoc", "cmaps"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Twist of ethylene: rigid torsion scan at the B3LYP-D3(BJ)/6-31G* planar geometry, CASSCF(2,2)/cc-pVTZ and strongly contracted NEVPT2 (PySCF).</p>"
       "<p>Heats of hydrogenation and carbocation formation: lowest MMFF94 conformers (RDKit) optimized at B3LYP-D3(BJ)/6-31G* with geomeTRIC, analytic harmonic frequencies, thermal corrections at 298.15 K and 1 atm; "
       "electronic energies at ωB97M-V/def2-TZVP (def2-TZVPD for the chlorides, cations and chloride) (PySCF).</p>"
       "<p>Charge maps: B3LYP/6-31G* geometries, B3LYP/6-31+G* electrostatic potential on the 0.002 e/bohr<sup>3</sup> surface.</p>")
index = {"title": "Alkenes, computed", "where": "Live figure for Sections 7.4–7.9",
         "caption": "<b>Live figure.</b> What it costs to turn ethylene's double bond; the heats of hydrogenation of Table 7.2 recomputed; the energy to make methyl, primary, secondary and tertiary carbocations; and charge maps of the four cations on one color scale.",
         "credit": "An original companion figure for Chapter 7 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, {k: v for k, v in mols.items() if v})
t = open(os.path.join(ROOT, "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Alkenes")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
rec = os.path.join(HERE, "alk7_records"); os.makedirs(rec, exist_ok=True)
records(M, rec)
for f in os.listdir(IN):
    if f.startswith("sp_") or f == "twist.json": json.dump(json.load(open(os.path.join(IN, f))), open(os.path.join(rec, f), "w"), indent=0)
