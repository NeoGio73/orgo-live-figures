"""Package the Chapter 20 acids (ACID20_OUT/<key>.json from compute.py) for the live figure.
Writes ../data/index.js and ../data/<view>.js, acid20_records/, figure.template.html, and
../../learn-20-effects/source/acid20_summary.json.  Run: ACID20_OUT=/path python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
from figexport import *  # noqa: F401,F403
sys.path.insert(0, HERE)
from acid_list import ACIDS

IN = os.environ.get("ACID20_OUT", os.path.join(HERE, "acid20_data"))
M = load_dir(IN)
RT10 = 8.314462618e-3 * 298.15 * np.log(10)
BENZ = ["PhCOOH", "pNO2", "pCN", "pCl", "pMe", "pOMe"]
SHORT = {"HCOOH": "HCO₂H", "AcOH": "CH₃CO₂H", "EtCOOH": "CH₃CH₂CO₂H", "TFA": "CF₃CO₂H", "glyc": "HOCH₂CO₂H", "acryl": "H₂C=CHCO₂H", "EtOH": "CH₃CH₂OH",
         "PhCOOH": "benzoic", "pNO2": "p-NO₂", "pCN": "p-CN", "pCl": "p-Cl", "pMe": "p-CH₃", "pOMe": "p-OCH₃"}
have = [k for k in ACIDS if k in M and k + "_base" in M]
missing = [k for k in ACIDS if k not in have]
if missing: print("missing:", missing)
A = {}
for k in have:
    w = (M[k + "_base"]["energy_water_hartree"] - M[k]["energy_water_hartree"]) * HART
    g = (M[k + "_base"]["energy_hartree"] - M[k]["energy_hartree"]) * HART
    A[k] = {"name": ACIDS[k][2], "pKa": ACIDS[k][3], "w": w, "g": g}
ref = A["AcOH"]
for k, a in A.items(): a["dw"], a["dg"] = a["w"] - ref["w"], a["g"] - ref["g"]
acids = [k for k in have if k != "EtOH"]
x = np.array([A[k]["dw"] for k in acids]); y = np.array([A[k]["pKa"] for k in acids])
b, a0 = np.polyfit(x, y, 1); pred = a0 + b * x; r2 = 1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum()
for k in A: A[k]["fit"] = a0 + b * A[k]["dw"]
spread = 1 / b / RT10
nt = [k for k in acids if k != "TFA"]; xn = np.array([A[k]["dw"] for k in nt]); yn = np.array([A[k]["pKa"] for k in nt])
bn, an = np.polyfit(xn, yn, 1); r2n = 1 - ((yn - (an + bn * xn)) ** 2).sum() / ((yn - yn.mean()) ** 2).sum()
print("fit: kJ/mol per pKa", round(1 / b, 2), "R2", round(r2, 3), "spread", round(spread, 2))
for k in have: print(f"{k:7s} pKa {A[k]['pKa']:5.2f}  dW {A[k]['dw']:+7.1f}  dG {A[k]['dg']:+7.1f}  fit {A[k]['fit']:5.2f}")
bx = np.array([A[k]["dw"] for k in BENZ if k in A]); by = np.array([A[k]["pKa"] for k in BENZ if k in A])
bb, ba = np.polyfit(bx, by, 1); br2 = 1 - ((by - (ba + bb * bx)) ** 2).sum() / ((by - by.mean()) ** 2).sum()
border_calc = [k for k in sorted([k for k in BENZ if k in A], key=lambda k: A[k]["dw"])]
border_book = sorted([k for k in BENZ if k in A], key=lambda k: A[k]["pKa"])
print("benzoic R2", round(br2, 3), "order calc", border_calc, "book", border_book)

COL = lambda k: "#7a5bb5" if k == "EtOH" else "#c0611a" if k in BENZ else "#167a78"
OFF = {"HCOOH": (-9, -9, "end"), "AcOH": (9, -9, "start"), "EtCOOH": (9, 14, "start"), "TFA": (9, 4, "start"), "glyc": (-9, 14, "end"), "acryl": (9, -9, "start"), "EtOH": (-9, -9, "end"),
       "PhCOOH": (-9, -9, "end"), "pNO2": (9, 4, "start"), "pCN": (9, 4, "start"), "pCl": (-9, 14, "end"), "pMe": (9, 14, "start"), "pOMe": (9, -9, "start")}
def pts(keys, key, off=OFF, label=lambda k: SHORT[k]):
    return [{"x": A[k]["pKa"], "y": A[k][key], "label": label(k), "color": COL(k), "open": k == "EtOH", "dx": off[k][0], "dy": off[k][1], "anchor": off[k][2],
             "title": f"{A[k]['name']}: pKa {A[k]['pKa']}, computed {kj(A[k][key])} relative to acetic acid"} for k in keys]
def rng(v, pad=10, step=20): return (np.floor((min(v) - pad) / step) * step, np.ceil((max(v) + pad) / step) * step)
legend = [("carboxylic acids", "#167a78", 0), ("benzoic acids (Table 20.4)", "#c0611a", 0), ("ethanol (not in the fit)", "#7a5bb5", 1)]
allk = have
yw = rng([A[k]["dw"] for k in allk]); yg = rng([A[k]["dg"] for k in allk], step=40)
x_top = min(17, a0 + b * yw[1]) if b > 0 else 17
line = [[x0, (x0 - a0) / b] for x0 in (-0.5, x_top)]   # stops at the top of the plot
few = lambda k: SHORT[k] if k in ("TFA", "EtOH") else ""
OFF["EtOH"] = (-10, 20, "end")
svg_w = scatter(pts(allk, "dw", label=few), "measured pK<tspan baseline-shift='sub' font-size='9'>a</tspan> (Tables 20.3, 20.4; ethanol from Section 20.2) → weaker acid",
                "ΔE to remove H⁺, kJ/mol, relative to acetic acid (in water)", (-0.5, 17), yw, line=line + [f"fit to the carboxylic acids, R² = {r2:.2f}"], legend=legend, xstep=2, ystep=20)
svg_g = scatter(pts(allk, "dg", label=few), "measured pK<tspan baseline-shift='sub' font-size='9'>a</tspan> → weaker acid", "ΔE to remove H⁺, kJ/mol, relative to acetic acid (gas phase)", (-0.5, 17), yg, legend=[(l.replace(" (not in the fit)", ""), c, o) for l, c, o in legend], xstep=2, ystep=40)
OFFB = {"PhCOOH": (9, -9, "start"), "pNO2": (9, 4, "start"), "pCN": (9, 4, "start"), "pCl": (9, 4, "start"), "pMe": (-9, -9, "end"), "pOMe": (9, 4, "start")}
bk = [k for k in BENZ if k in A]
by_ = rng([A[k]["dw"] for k in bk], pad=4, step=5)
svg_b = scatter(pts(bk, "dw", OFFB), "measured pK<tspan baseline-shift='sub' font-size='9'>a</tspan> of p-Y-benzoic acid (Table 20.4)", "ΔE to remove H⁺, kJ/mol, relative to acetic acid (in water)",
                (3.3, 4.6), by_, line=[[3.3, (3.3 - ba) / bb], [4.6, (4.6 - ba) / bb], f"fit, R² = {br2:.2f}"], xstep=0.2, ystep=5)
tbl = {"caption": f"ΔE = E(A⁻) − E(HA), relative to acetic acid; electronic energies. Fit over {len(acids)} carboxylic acids.",
       "head": ["Acid", "Measured pKa", "ΔE in water", "ΔE gas phase", "Fitted pKa"],
       "rows": [[A[k]["name"], f"{A[k]['pKa']:.2f}", kj(A[k]["dw"]), kj(A[k]["dg"]), "(not fitted)" if k == "EtOH" else f"{A[k]['fit']:.1f}"] for k in sorted(have, key=lambda k: A[k]["pKa"])]}
eth = A.get("EtOH")
same_order = border_calc == border_book
v1 = {"id": "scale", "kind": "plot", "tab": "Tables 20.3, 20.4", "sub": "acidity, computed", "title": "How hard is it to take H⁺ off a carboxylic acid?",
      "text": (f"Each point is one acid: across, its measured pK<sub>a</sub>; up, the computed energy to remove H⁺ in water, relative to acetic acid. The carboxylic acids fall near one line (R² = {r2:.2f}), "
               f"with trifluoroacetic acid far to the strong side. That one point anchors the fit: without it R² is {r2n:.2f}, and within the crowd near pK<sub>a</sub> 3.4–4.9 several neighbors come out in the wrong order. "
               f"As in Chapter 17, the calculation exaggerates the spread: about {1 / b:.0f} kJ/mol per measured pK<sub>a</sub> unit against the ideal {RT10:.2f} kJ/mol ({1 / bn:.0f} kJ/mol without trifluoroacetic acid). "
               + (f"Ethanol (open circle) comes out {kj(eth['dw']).lstrip('+')} harder to deprotonate than acetic acid, the alkoxide-versus-carboxylate gap of Section 20.2; the measured gap of about 11 pK<sub>a</sub> units is about {kj((16.0 - 4.76) * RT10).lstrip('+')} in free energy, so here too the model exaggerates, though less than for the acids: ethanol sits below the extended fit line. " if eth else "")
               + "The points crowded near pK<sub>a</sub> 4–5 are named in the table (hover over a point to see its name), and the second tab zooms in on the benzoic acids of Table 20.4."),
      "table": tbl,
      "variants": [{"label": "In water", "svg": svg_w},
                   {"label": "Benzoic acids", "svg": svg_b, "text": (f"Six of the p-Y-benzoic acids of Table 20.4 computed. "
                     + ("The calculation puts them in exactly Table 20.4's order, " if same_order else "The calculation keeps the main trend of Table 20.4, though not every neighbor is in order, ")
                     + f"from p-nitro (strongest) to p-methoxy (weakest), R² = {br2:.2f}. Electron-withdrawing groups stabilize the carboxylate; donating groups destabilize it: the same groups that deactivate or activate the ring in Chapter 16.")},
                   {"label": "Gas phase", "svg": svg_g, "text": "Without solvent, most of the differences grow and some neighbors change places, probably in part because an isolated anion has nothing around it to stabilize its charge. The largest gains are for the p-nitro and p-cyano benzoic acids, whose groups spread the charge; glycolate gains from an internal O–H···O⁻ hydrogen bond in its computed shape. The comparison shows how much water shapes real acidity."}]}

# ---- formate and formic acid; ethoxide and acetate
def CO(d):
    el = [x["el"] for x in d["atoms"]]; c = [i for i, e in enumerate(el) if e == "C" and sum(1 for p, q, r in d["bonds"] if i in (p, q) and "O" in (el[p], el[q])) == 2][0]
    return sorted(r for p, q, r in d["bonds"] if c in (p, q) and "O" in (el[p], el[q]))
fa, ft = CO(M["HCOOH"]), CO(M["HCOOH_base"])
col2, sc2 = shared_scale(M, ["HCOOH"]); col2["HCOOH_base"] = own_relative(M, "HCOOH_base")
v2 = {"id": "formate", "kind": "3d", "tab": "Section 20.2", "sub": "formate", "mols": ["HCOOH", "HCOOH_base"], "colors": col2,
      "scale": {"neg": sc2["neg"], "pos": sc2["pos"], "note": "Formic acid on this scale; formate, negative all over, relative to its own median (red more negative)."},
      "title": "Formic acid and formate",
      "text": (f"Computed, formic acid has a C=O of {fa[0] * 100:.0f} pm and a C–O of {fa[1] * 100:.0f} pm (textbook: 120 and 134 pm). In formate the two C–O bonds come out equal, "
               f"{ft[0] * 100:.0f} and {ft[1] * 100:.0f} pm (textbook: both 127 pm), and the map is red equally over both oxygens: the charge and the π bond are shared, a resonance hybrid of two equivalent structures."),
      "table": {"caption": "Computed (B3LYP/6-31G* geometries) beside the textbook's values", "head": ["", "Shorter C–O", "Longer C–O", "Textbook"],
                "rows": [["formic acid", f"{fa[0] * 100:.0f} pm", f"{fa[1] * 100:.0f} pm", "120 and 134 pm"], ["formate", f"{ft[0] * 100:.0f} pm", f"{ft[1] * 100:.0f} pm", "127 and 127 pm"]]}}
allv = np.concatenate([M[k]["_e"] for k in ("EtOH_base", "AcOH_base")]); IONCOL, IONSC, IONR = range_scale(allv, "more negative", "less negative")
def omin(k):
    d = M[k]; X = np.array([a["xyz"] for a in d["atoms"]]); os_ = [i for i, a in enumerate(d["atoms"]) if a["el"] == "O"]
    return min(float(d["_e"][np.linalg.norm(d["_v"] - X[i], axis=1) < 1.9].mean()) * HART for i in os_)
qO = lambda k: [round(q, 2) for q, a in zip(M[k]["iao_charges"], M[k]["atoms"]) if a["el"] == "O"]
v3 = {"id": "ions", "kind": "3d", "tab": "Section 20.2", "sub": "alkoxide vs carboxylate", "mols": ["EtOH_base", "AcOH_base"], "colors": {"EtOH_base": IONCOL, "AcOH_base": IONCOL},
      "scale": dict(IONSC, note="Both anions are negative all over, so they share a relative scale, from " + kj(IONR[0]) + " to " + kj(IONR[1]) + " (the 2nd to 98th percentile of their potentials)."),
      "title": "Ethoxide and acetate: localized and delocalized charge",
      "text": (f"Ethoxide's negative charge sits on its one oxygen (partial charge {sgn(qO('EtOH_base')[0])} e), and the map is deep red there (average {kj(omin('EtOH_base'))} near the oxygen). "
               f"Acetate shares it between two equivalent oxygens ({', '.join(sgn(q) + ' e' for q in qO('AcOH_base'))}), each less negative (about {kj(omin('AcOH_base'))}). "
               "The spread-out carboxylate is more stable, which is why acetic acid is about 10¹¹ times as acidic as ethanol."),
      "table": {"caption": "Computed in the gas phase", "head": ["Anion", "Charge on each O", "Average potential near O"],
                "rows": [["ethoxide", ", ".join(sgn(q) for q in qO("EtOH_base")), kj(omin("EtOH_base"))], ["acetate", ", ".join(sgn(q) for q in qO("AcOH_base")), kj(omin("AcOH_base"))]]}}

names = {"HCOOH": "formic acid", "HCOOH_base": "formate", "EtOH_base": "ethoxide", "AcOH_base": "acetate"}
views = [v1, v2, v3]
mols = {v["id"]: {k: mol_entry(M[k], names[k]) for k in v["mols"]} for v in views if v["kind"] == "3d"}
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Each acid and its conjugate base were built from SMILES with RDKit and optimized in the gas phase at B3LYP/6-31G* in PySCF (density fitting; geomeTRIC), one conformer each (the lowest of 12 MMFF conformers). At each gas-phase geometry, B3LYP/6-31+G* (diffuse functions, which anions need) "
       "gave the gas-phase energy, the energy in water (IEF-PCM, ε = 78.4), IAO partial charges and the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface.</p>"
       "<p>The energy plotted is ΔE = E(A<sup>−</sup>) − E(HA), relative to acetic acid's; the proton's own energy is the same for every acid and drops out. These are electronic energies, not free energies, so they are compared with the measured p<i>K</i><sub>a</sub> values through a straight-line fit. "
       "A continuous solvent can't form hydrogen bonds, so it under-stabilizes small anions and exaggerates the spread. Bond lengths are from the B3LYP/6-31G* geometries; the textbook gives formate's from X-ray studies of sodium formate and does not say where formic acid's come from.</p>")
index = {"title": "Carboxylic acids, computed", "where": "Live figure for Sections 20.2 and 20.4",
         "caption": "<b>Live figure.</b> Most of the acids of Tables 20.3 and 20.4 computed in water and the gas phase against their measured pK<sub>a</sub> values, formate's two equal C–O bonds, and ethoxide beside acetate.",
         "credit": "An original companion figure for Chapter 20 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
records(M, os.path.join(HERE, "acid20_records"))
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Carboxylic Acids")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"][:700])
