"""Package the Chapter 2 live figure (POL2_OUT/<key>.json from compute.py). Writes ../data/index.js, ../data/<view>.js and figure.template.html.
Views: dipoles (Table 2.1 recomputed), polar (methanol, methyllithium, DMSO), resonance (acetate, carbonate, benzene, the acetone
and 2,4-pentanedione anions), acids (conjugate bases of methanol, acetic acid and acetone), lewis (BF3 + dimethyl ether),
hbond (water, ammonia and methane dimers).
Run: POL2_OUT=dir python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("POL2_OUT", os.path.join(HERE, "pol2_data"))
M = load_dir(IN)
views, mols = [], {}
def q(k, i): return M[k]["iao_charges"][i]
def qs(k, i): return sgn(q(k, i))
def pm(k, i, j): return bond(M[k], i, j) * 100
def gq(k, i):
    """charge of heavy atom i plus the hydrogens on it (a CH3, CH2 or OH group)"""
    d = M[k]; X = np.array([a["xyz"] for a in d["atoms"]])
    hs = [j for j, a in enumerate(d["atoms"]) if a["el"] == "H" and np.linalg.norm(X[j] - X[i]) < 1.25]
    return q(k, i) + sum(q(k, j) for j in hs)
def gs(k, i): return sgn(gq(k, i))
def ents(keys, names): return {k: mol_entry(M[k], n) for k, n in zip(keys, names)}

# ---------------------------------------------------------------- Table 2.1
DIP = [("NaCl", "NaCl", 9.00), ("formaldehyde", "CH₂O", 2.33), ("CH3Cl", "CH₃Cl", 1.87), ("water", "H₂O", 1.85), ("methanol", "CH₃OH", 1.70),
       ("acetic", "CH₃CO₂H", 1.70), ("methanethiol", "CH₃SH", 1.52), ("ammonia", "NH₃", 1.47), ("methylamine", "CH₃NH₂", 1.31),
       ("CO2", "CO₂", 0), ("methane", "CH₄", 0), ("ethane", "CH₃CH₃", 0), ("benzene", "benzene", 0)]
if all("dipole_D" in M.get(k, {}) for k, _, _ in DIP):
    mu = {k: M[k]["dipole_D"] for k, _, _ in DIP}
    polar = [(k, n, v) for k, n, v in DIP if v > 0]
    dev = {k: mu[k] - v for k, n, v in polar}
    lab_off = {"CH₃OH": (10, 14), "CH₃CO₂H": (-10, -10, "end"), "H₂O": (10, -10), "CH₃Cl": (-10, -8, "end"), "NH₃": (10, 14), "CH₃SH": (-10, -8, "end"), "CH₃NH₂": (10, 6), "CH₂O": (10, 4)}
    pts = []
    for k, n, v in polar:
        o = lab_off.get(n, (10, -9)); pts.append({"x": v, "y": mu[k], "label": n if v > 3 else "", "color": "#4c78a8", "dx": o[0], "dy": o[1], "anchor": o[2] if len(o) > 2 else "start",
                                                   "title": f"{n}: measured {v:.2f} D, computed {mu[k]:.2f} D"})
    zero = [n for k, n, v in DIP if v == 0]
    pts.append({"x": 0, "y": max(mu[k] for k, n, v in DIP if v == 0), "label": "CO₂, CH₄, ethane, benzene (0)", "color": "#888", "dx": 10, "dy": -9, "title": "all computed 0.00 D"})
    small = [(k, n, v) for k, n, v in polar if v < 3]
    svgA = scatter(pts, "measured dipole moment (Table 2.1), D", "computed dipole moment, D", (0, 10), (0, 10), line=[[0, 0], [10, 10], "computed = measured"], xstep=1, ystep=1, signed=False)
    ptsB = [dict(p, label=n) for p, (k, n, v) in zip(pts, polar) if v < 3] + [pts[-1]]
    svgB = scatter(ptsB, "measured dipole moment (Table 2.1), D", "computed dipole moment, D", (0, 2.6), (0, 2.6), line=[[0, 0], [2.6, 2.6], "computed = measured"], xstep=0.5, ystep=0.5, signed=False)
    rows = [[n, f"{mu[k]:.2f} D", f"{v:.2f} D" if v else "0"] for k, n, v in DIP]
    mx = max(abs(x) for x in dev.values()); kk = max(dev, key=lambda k: abs(dev[k]))
    order_comp = [n for k, n, v in sorted(polar, key=lambda t: -mu[t[0]])]
    txt = (f"Table 2.1, computed: the dipole moment of each molecule calculated from its electron distribution (B3LYP/aug-cc-pVTZ). "
           f"NaCl, a gas-phase ion pair, comes out {mu['NaCl']:.2f} D against the measured 9.00 D. Water {mu['water']:.2f}, methanol {mu['methanol']:.2f} and ammonia {mu['ammonia']:.2f} D (measured 1.85 D, 1.70 D, 1.47 D), and methylamine {mu['methylamine']:.2f} D (1.31 D). "
           f"Every polar molecule lands within {mx:.2f} D of the measured value (largest gap: {dict((k, n) for k, n, v in DIP)[kk]}). "
           f"CO₂, methane, ethane and benzene come out zero to within 0.0001 D: their symmetry cancels the bond dipoles. The second tab zooms in on the cluster of small molecules.")
    views.append({"id": "dipoles", "kind": "plot", "tab": "Table 2.1", "sub": "dipole moments", "title": "Dipole moments, recomputed", "text": txt,
                  "variants": [{"label": "All", "svg": svgA}, {"label": "Under 3 D", "svg": svgB}],
                  "table": {"caption": "Computed: B3LYP/aug-cc-pVTZ dipole moments at B3LYP/6-31G* geometries, isolated molecules (gas phase). Measured: Table 2.1.",
                            "head": ["Molecule", "Computed", "Measured (Table 2.1)"], "rows": rows}})

# ---------------------------------------------------------------- polar bonds (2.1, 2.3)
PK = [("methanol", "methanol"), ("methyllithium", "methyllithium"), ("DMSO", "dimethyl sulfoxide")]
if all(k in M for k, _ in PK):
    keys = [k for k, _ in PK]; _, sc = shared_scale(M, keys)
    col = {k: [0.0, round(float(-np.percentile(M[k]["_e"], 2)), 4)] for k in keys}   # each on its own range set by its negative side, white = zero; stronger positive regions saturate blue
    sc = {"neg": "electron-rich (δ−)", "pos": "electron-poor (δ+)", "note": "Each molecule is colored on its own range, set by nearly its most negative region (the 2nd percentile; white is zero potential)."}
    txt = (f"Sections 2.1 and 2.3, computed: charge maps of methanol, methyllithium and dimethyl sulfoxide, with each atom's partial charge (intrinsic atomic orbital charges). "
           f"In methanol the C–O bond is polarized toward oxygen: the CH₃ end carries {gs('methanol', 0)} e and the OH end {gs('methanol', 1)} e (oxygen itself {qs('methanol', 1)} e): on the map, oxygen's lone-pair side is red and the O–H hydrogen blue. "
           f"In methyllithium it runs the other way: lithium is {qs('methyllithium', 0)} e and the CH₃ group {gs('methyllithium', 1)} e: the lithium end of the map is deep blue and the CH₃ end red. "
           f"In dimethyl sulfoxide the formal charges, S<sup>+</sup> and O<sup>−</sup>, point the right way: sulfur {qs('DMSO', 1)} e, oxygen {qs('DMSO', 3)} e, the oxygen red and the sulfur and methyl end blue. "
           f"Oxygen's charge is close to its formal −1, and sulfur's even exceeds +1: formal charges are bookkeeping, and they don't measure real charge.")
    views.append({"id": "polar", "kind": "3d", "tab": "Sections 2.1 and 2.3", "sub": "polar bonds, formal charges", "mols": keys, "colors": col, "scale": sc,
                  "title": "Polar bonds and formal charges", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* intrinsic-atomic-orbital (IAO) partial charges at B3LYP/6-31G* geometries, gas phase. A group's charge includes its hydrogens.",
                            "head": ["Molecule", "Atom", "Partial charge (e)"],
                            "rows": [["methanol", "CH₃ group", gs("methanol", 0)], ["methanol", "OH group (O alone)", f"{gs('methanol', 1)} ({qs('methanol', 1)})"], ["methyllithium", "Li", qs("methyllithium", 0)], ["methyllithium", "CH₃ group", gs("methyllithium", 1)],
                                     ["dimethyl sulfoxide", "S (formal +1)", qs("DMSO", 1)], ["dimethyl sulfoxide", "O (formal −1)", qs("DMSO", 3)]]}})
    mols["polar"] = ents(keys, [n for _, n in PK])

# ---------------------------------------------------------------- resonance (2.4-2.6)
RK = [("acetate", "acetate"), ("enolate", "acetone anion"), ("acac", "2,4-pentanedione anion"), ("carbonate", "carbonate"), ("benzene", "benzene")]
if all(k in M for k, _ in RK):
    keys = [k for k, _ in RK]
    col, sc = shared_scale(M, ["acetate", "enolate", "acac"])
    col["carbonate"] = own_relative(M, "carbonate"); col["benzene"] = own_relative(M, "benzene")
    sc["note"] = (f"The three −1 ions share this scale. Carbonate (−2) and benzene (neutral) are each colored on their own range, centered on their median: carbonate is negative everywhere ({kj(float(M['carbonate']['_e'].min()) * HART)} to {kj(float(M['carbonate']['_e'].max()) * HART)}), so on it blue means only less negative.")
    co = [pm("acetate", 1, 2), pm("acetate", 1, 3)]
    cc6 = [pm("benzene", i, (i + 1) % 6) for i in range(6)]
    oc = [pm("carbonate", 1, j) for j in (0, 2, 3)]
    rows = [["acetate", "C–O bonds", f"{co[0]:.1f} and {co[1]:.1f} pm (measured 127 pm)"], ["acetate", "O charges", f"{qs('acetate', 2)}, {qs('acetate', 3)} e"],
            ["carbonate", "C–O bonds", f"{min(oc):.1f}–{max(oc):.1f} pm"], ["carbonate", "O charges", ", ".join(qs("carbonate", j) for j in (0, 2, 3)) + " e"],
            ["benzene", "C–C bonds", f"{min(cc6):.1f}–{max(cc6):.1f} pm"],
            ["acetone anion", "O / CH₂ group charges", f"{qs('enolate', 3)} / {gs('enolate', 2)} e"],
            ["2,4-pentanedione anion", "O, O / central CH charges", f"{qs('acac', 2)}, {qs('acac', 6)} / {gs('acac', 3)} e"]]
    txt = (f"Sections 2.4–2.6, computed. Acetate's two C–O bonds come out equal to within 0.1 pm, {co[0]:.1f} and {co[1]:.1f} pm (measured 127 pm), between a C–O single bond (135 pm) and a C=O double bond (120 pm), "
           f"and its two oxygens carry nearly the same charge ({qs('acetate', 2)} and {qs('acetate', 3)} e): one hybrid, not two forms. Carbonate's three C–O bonds are all {np.mean(oc):.1f} pm, its three oxygens equal; benzene's six C–C bonds are all {np.mean(cc6):.1f} pm. "
           f"In the acetone anion (Rule 3) the two forms aren't equal, and the charges show it: oxygen holds more of the negative charge ({qs('enolate', 3)} e) than the CH₂ group ({gs('enolate', 2)} e). "
           f"The 2,4-pentanedione anion spreads its charge over both oxygens ({qs('acac', 2)} and {qs('acac', 6)} e) and the central CH ({gs('acac', 3)} e), the three places its three resonance forms put it.")
    views.append({"id": "resonance", "kind": "3d", "tab": "Sections 2.4–2.6", "sub": "resonance", "mols": keys, "colors": col, "scale": sc,
                  "title": "Resonance hybrids", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* geometries and B3LYP/6-31+G* IAO charges of the isolated ions (gas phase); a group's charge includes its hydrogens. Measured acetate C–O: Section 2.4.",
                            "head": ["Species", "Quantity", "Computed"], "rows": rows}})
    mols["resonance"] = ents(keys, [n for _, n in RK])

# ---------------------------------------------------------------- acids (2.10)
AK = [("methoxide", "methoxide (from methanol, pKa 15.54)"), ("acetate", "acetate (from acetic acid, 4.76)"), ("enolate", "acetone anion (from acetone, 19.3)")]
if all(k in M for k, _ in AK):
    keys = [k for k, _ in AK]; col, sc = shared_scale(M, keys)
    mins = {k: M[k]["esp_min_au"] * HART for k in keys}
    rows = [["methoxide", "15.54", qs("methoxide", 1), "—", kj(mins["methoxide"])],
            ["acetate", "4.76", f"{qs('acetate', 2)}, {qs('acetate', 3)}", "—", kj(mins["acetate"])],
            ["acetone anion", "19.3", qs("enolate", 3), gs("enolate", 2), kj(mins["enolate"])]]
    txt = (f"Section 2.10, computed: the conjugate bases of methanol, acetic acid and acetone on one color scale. All three put negative charge on oxygen, but not equally. "
           f"Methoxide holds it on one oxygen ({qs('methoxide', 1)} e), and its map is the most intensely red ({kj(mins['methoxide'])} at its most negative). "
           f"Acetate shares it between two oxygens ({qs('acetate', 2)} and {qs('acetate', 3)} e), so neither is as negative ({kj(mins['acetate'])}): spreading the charge makes a more stable, weaker base, which the textbook gives as why acetic acid (pK<sub>a</sub> 4.76) is so much stronger an acid than methanol (15.54). The most negative surface potential is only a rough guide to base strength: the acetone anion's is the least negative of the three, yet acetone (pK<sub>a</sub> 19.3) is the weakest acid. "
           f"The acetone anion splits its charge between oxygen ({qs('enolate', 3)} e) and its CH₂ group ({gs('enolate', 2)} e), as its two resonance forms suggest.")
    views.append({"id": "acids", "kind": "3d", "tab": "Section 2.10", "sub": "organic acids", "mols": keys, "colors": col, "scale": sc,
                  "title": "Conjugate bases of organic acids", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* IAO charges and the most negative electrostatic potential on the 0.002 e/bohr<sup>3</sup> surface, at B3LYP/6-31G* geometries of the isolated ions. pKa of the acid: Section 2.10.",
                            "head": ["Conjugate base", "pKa of the acid", "O charge (e)", "CH₂ group charge (e)", "Most negative surface potential"], "rows": rows}})
    mols["acids"] = ents(keys, ["methoxide", "acetate", "acetone anion"])

# ---------------------------------------------------------------- Lewis (2.11)
LK = [("BF3", "BF₃ (Lewis acid)"), ("dimethylether", "dimethyl ether (Lewis base)"), ("BF3_OMe2", "the acid–base complex")]
if all(k in M for k, _ in LK):
    keys = [k for k, _ in LK]; col, sc = shared_scale(M, keys)
    bo = pm("BF3_OMe2", 1, 3)
    fbf = [angle(M["BF3_OMe2"], i, 3, j) for i, j in ((4, 5), (4, 6), (5, 6))]
    bf3g = sum(q("BF3_OMe2", i) for i in (3, 4, 5, 6))
    dE = (M["BF3"]["energy_hartree"] + M["dimethylether"]["energy_hartree"] - M["BF3_OMe2"]["energy_hartree"]) * HART
    txt = (f"Section 2.11, computed: BF₃ and dimethyl ether before and after they bond, on one color scale. "
           f"In BF₃, boron is strongly positive ({qs('BF3', 1)} e), with an empty p orbital perpendicular to the flat molecule. Dimethyl ether's oxygen donates a lone pair into it, making a B–O bond {bo:.0f} pm long, and BF₃ bends from flat toward a pyramid (F–B–F {np.mean(fbf):.0f}° instead of 120°). "
           f"Electrons flow from the ether to BF₃: the BF₃ part of the complex carries {sgn(bf3g)} e and the ether part {sgn(-bf3g)} e. Boron itself goes from {qs('BF3', 1)} to {qs('BF3_OMe2', 3)} e and oxygen from {qs('dimethylether', 1)} to {qs('BF3_OMe2', 1)} e. On the maps the BF₃ end of the complex turns red and the ether end blue, as the textbook's maps show. "
           f"Forming the complex releases about {r0(dE)} kJ/mol (B3LYP/6-31+G* electronic energy at B3LYP/6-31G* geometries, gas phase, with no dispersion term or counterpoise correction; B3LYP alone tends to underbind such complexes).")
    views.append({"id": "lewis", "kind": "3d", "tab": "Section 2.11", "sub": "Lewis acids and bases", "mols": keys, "colors": col, "scale": sc,
                  "title": "A Lewis acid–base reaction", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* IAO charges at B3LYP/6-31G* geometries, gas phase; binding is the electronic energy difference, without zero-point or thermal corrections.",
                            "head": ["Atom", "Before", "After (complex)"],
                            "rows": [["B", qs("BF3", 1), qs("BF3_OMe2", 3)], ["O", qs("dimethylether", 1), qs("BF3_OMe2", 1)], ["F (each, average)", sgn(np.mean([q("BF3", i) for i in (0, 2, 3)])), sgn(np.mean([q("BF3_OMe2", i) for i in (4, 5, 6)]))]]}})
    mols["lewis"] = ents(keys, ["BF₃", "dimethyl ether", "BF₃–O(CH₃)₂"])

# ---------------------------------------------------------------- noncovalent (2.12)
HK = [("water_dimer", "water dimer", "O"), ("ammonia_dimer", "ammonia dimer", "N"), ("methane_dimer", "methane dimer", "C")]
if all(k in M for k, _, _ in HK):
    keys = [k for k, _, _ in HK]; col, sc = shared_scale(M, keys)
    KC = 4.184
    def hb(k, el):
        d = M[k]; n = d["n_first"]; X = np.array([a["xyz"] for a in d["atoms"]]); e = [a["el"] for a in d["atoms"]]
        return min(np.linalg.norm(X[i] - X[j]) for i in range(n) if e[i] == "H" for j in range(n, len(e)) if e[j] == el) * 100, \
               min(np.linalg.norm(X[j] - X[i]) for j in range(n, len(e)) if e[j] == "H" for i in range(n) if e[i] == el) * 100
    B = {k: M[k]["binding_cp_kJ"] for k in keys}; S = {k: M[k]["s22_kcal"] * KC for k in keys}; D = {k: M[k]["dispersion_kJ"] for k in keys}
    hw = min(hb("water_dimer", "O")); ha = min(hb("ammonia_dimer", "N"))
    rows = [[n, f"{B[k]:.1f} kJ/mol", f"{S[k]:.1f} kJ/mol", f"{D[k]:.1f} kJ/mol"] for k, n, _ in HK]
    txt = (f"Section 2.12, computed: three pairs of molecules on one color scale. In the water dimer, one water's O–H points at a lone pair on the other's oxygen: a hydrogen bond, H···O {hw:.0f} pm, blue hydrogen facing red oxygen. "
           f"The interaction energy is {B['water_dimer']:.1f} kJ/mol (the benchmark value is {S['water_dimer']:.1f} kJ/mol); with the molecules' zero-point vibrations, actually pulling the pair apart takes less, about 13 kJ/mol measured. The ammonia dimer's N–H···N hydrogen bond (H···N {ha:.0f} pm) is weaker, {B['ammonia_dimer']:.1f} kJ/mol (benchmark {S['ammonia_dimer']:.1f} kJ/mol), in part, in the usual explanation, because N is less electronegative than O and its N–H is less polar; this method overbinds the ammonia pair a little. "
           f"Two methane molecules, with no dipole at all, still attract, but only by {B['methane_dimer']:.1f} kJ/mol (benchmark {S['methane_dimer']:.1f} kJ/mol; the pair here settled with one C–H pointing at the other molecule's face, not the benchmark's staggered face-to-face arrangement, so part of the gap is geometry), all of it from dispersion: without the dispersion term the two would slightly repel. "
           f"Even the water dimer's hydrogen bond is small next to a covalent bond (an O–H bond takes roughly 500 kJ/mol to break), but water's many hydrogen bonds together keep it liquid.")
    views.append({"id": "hbond", "kind": "3d", "tab": "Section 2.12", "sub": "noncovalent interactions", "mols": keys, "colors": col, "scale": sc,
                  "title": "Hydrogen bonds and dispersion", "text": txt,
                  "table": {"caption": "Interaction energies at B3LYP-D3(BJ)/def2-TZVP geometries and level, counterpoise-corrected, the molecules as they sit in the pair; dispersion: the D3 term's share. Benchmark: CCSD(T) complete-basis-set values of the S22 set (P. Jurečka, J. Šponer, J. Černý and P. Hobza, <i>Phys. Chem. Chem. Phys.</i> 2006, 8, 1985), 5.02, 3.17 and 0.53 kcal/mol, at their own geometries.",
                            "head": ["Pair", "Binding, computed", "Benchmark (S22)", "Dispersion part"], "rows": rows}})
    mols["hbond"] = ents(keys, [n for _, n, _ in HK])

ORDER = ["dipoles", "polar", "resonance", "acids", "lewis", "hbond"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Molecules and ions: lowest of 12 RDKit conformers, B3LYP/6-31G* geometry optimization in PySCF with geomeTRIC (gas phase), then B3LYP/6-31+G* for intrinsic-atomic-orbital (IAO) partial charges and the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface (the charge maps). "
       "Dipole moments: B3LYP/aug-cc-pVTZ at the same geometries.</p>"
       "<p>Hydrogen-bonded and dispersion pairs: optimized at B3LYP-D3(BJ)/def2-TZVP; interaction energies with the Boys–Bernardi counterpoise correction, compared with the S22 benchmark set.</p>")
index = {"title": "Polarity, resonance, acids and bases, computed", "where": "Live figure for Sections 2.1–2.12",
         "caption": "<b>Live figure.</b> Table 2.1's dipole moments recomputed; charge maps of polar bonds, formal charges, resonance hybrids, conjugate bases and a Lewis acid–base complex; and the strengths of hydrogen bonds and dispersion.",
         "credit": "An original companion figure for Chapter 2 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
t = open(os.path.join(ROOT, "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Polarity, resonance, acids and bases")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
records(M, os.path.join(HERE, "pol2_records"))
for v in views: print(v["id"], "|", v["text"], "\n")
