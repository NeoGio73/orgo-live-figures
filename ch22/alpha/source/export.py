"""Package the Chapter 22 molecules (ALPHA22_OUT/<key>.json from compute.py) for the live figure.
Writes ../data/index.js and ../data/<view>.js, alpha22_records/, and figure.template.html.
Run: ALPHA22_OUT=/path python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
sys.path.insert(0, HERE)
from figexport import *  # noqa: F401,F403
from species22 import SPECIES, ACIDS, ENOLS

IN = os.environ.get("ALPHA22_OUT", os.path.join(HERE, "alpha22_data"))
M = load_dir(IN)
RT = 8.314462618e-3 * 298.15
RT10 = RT * np.log(10)
CH = ["acac", "EAA", "DEM", "AcCl", "MeCHO", "Me2CO", "AcSMe", "EtOAc", "MeCN", "DMA"]   # the C–H acids of Table 22.1 (AcCl dropped below if its anion falls apart)
SHORT = {"acac": "2,4-pentanedione", "EAA": "ethyl acetoacetate", "DEM": "diethyl malonate", "MeOH": "CH₃OH", "AcCl": "CH₃COCl", "MeCHO": "CH₃CHO",
         "Me2CO": "acetone", "AcSMe": "CH₃COSCH₃", "EtOAc": "CH₃CO₂Et", "MeCN": "CH₃CN", "DMA": "CH₃CON(CH₃)₂", "iPr2NH": "HN(i-Pr)₂", "AcOH": "CH₃CO₂H", "C2H6": "ethane"}
C_CH, C_X, C_OPEN = "#167a78", "#7a5bb5", "#c0611a"
REUSED = {"AcOH": "acetic acid", "Me2CO": "acetone", "MeCHO": "acetaldehyde", "AcCl": "acetyl chloride", "AcSMe": "S-methyl thioacetate", "EtOAc": "ethyl acetate", "DMA": "N,N-dimethylacetamide"}
def exname(k): return SPECIES[k][1] if k in SPECIES else REUSED[k]

# ---------------------------------------------------------------- view 1: acidity, Table 22.1
def has_bond(d, e1, e2):
    el = [a["el"] for a in d["atoms"]]
    return any({el[i], el[j]} == {e1, e2} for i, j, r in d["bonds"])
# acetyl chloride's enolate loses Cl⁻ in the optimization (ketene + chloride), so it is not an enolate and is left out
ketene = "AcCl_base" in M and not has_bond(M["AcCl_base"], "C", "Cl")
have = [k for k, (a, b, n, p) in ACIDS.items() if a in M and b in M and not (k == "AcCl" and ketene)]
print("missing acids:", [k for k in ACIDS if k not in have])
A = {}
for k in have:
    a, b, row, pka = ACIDS[k]
    A[k] = {"row": row, "pKa": pka, "w": (M[b]["energy_water_hartree"] - M[a]["energy_water_hartree"]) * HART, "g": (M[b]["energy_hartree"] - M[a]["energy_hartree"]) * HART}
ref = A["Me2CO"]
for k, a in A.items(): a["dw"], a["dg"] = a["w"] - ref["w"], a["g"] - ref["g"]
CH = [k for k in CH if not (k == "AcCl" and ketene)]
fitk = [k for k in CH if k in A]
x = np.array([A[k]["pKa"] for k in fitk]); y = np.array([A[k]["dw"] for k in fitk])
slope, icpt = np.polyfit(x, y, 1); r2 = float(np.corrcoef(x, y)[0, 1] ** 2)
order_calc = sorted(fitk, key=lambda k: A[k]["dw"])
for k in sorted(A, key=lambda k: A[k]["pKa"]): print(f"{k:7s} pKa {A[k]['pKa']:3d}  dW {A[k]['dw']:+7.1f}  dG {A[k]['dg']:+7.1f}")
print("fit slope kJ/mol per pKa", round(slope, 2), "R2", round(r2, 3))
OFF = {"acac": (9, 4, "start"), "EAA": (9, 4, "start"), "DEM": (9, 4, "start"), "MeOH": (-9, -9, "end"), "AcCl": (9, 14, "start"), "MeCHO": (-9, 14, "end"),
       "Me2CO": (0, -13, "middle"), "AcSMe": (9, 16, "start"), "EtOAc": (-9, -9, "end"), "MeCN": (9, 14, "start"), "DMA": (9, 4, "start"), "iPr2NH": (-10, 14, "end"), "AcOH": (9, 4, "start"), "C2H6": (-9, 4, "end")}
def col(k): return C_CH if k in CH else C_OPEN if k == "C2H6" else C_X
def pts(keys, key, only=None):
    return [{"x": A[k]["pKa"], "y": A[k][key], "label": SHORT[k] if only is None or k in only else "", "color": col(k), "open": k not in CH, "dx": OFF[k][0], "dy": OFF[k][1], "anchor": OFF[k][2],
             "title": (f"{SHORT[k]}: pKa ≈ 60 (Section 22.5)" if k == "C2H6" else f"{SHORT[k]} ({A[k]['row']}): pKa {A[k]['pKa']}") + f", computed {kj(A[k][key])} relative to acetone"} for k in keys]
def rng(v, pad=15, step=40): return (np.floor((min(v) - pad) / step) * step, np.ceil((max(v) + pad) / step) * step)
legend = [("C–H acids (fitted)", C_CH, 0), ("O–H and N–H acids", C_X, 1), ("ethane, pKa ≈ 60", C_OPEN, 1)]
legend_g = [("C–H acids", C_CH, 0), ("O–H and N–H acids", C_X, 1)]
main = [k for k in have if k != "C2H6"]
xr = (0, 40)
yw = rng([A[k]["dw"] for k in main], pad=45); yg = rng([A[k]["dg"] for k in main], step=50)
line = [[xr[0], icpt + slope * xr[0]], [xr[1], icpt + slope * xr[1]], f"fit to the C–H acids, R² = {r2:.2f}"]
pk = "approximate pK<tspan baseline-shift='sub' font-size='9'>a</tspan> (Table 22.1) → weaker acid"
svg_w = scatter(pts(main, "dw"), pk, "ΔE to remove H⁺, kJ/mol, relative to acetone (in water)", xr, yw, line=line, legend=legend[:2], xstep=5, ystep=40)
svg_g = scatter(pts(main, "dg"), pk, "ΔE to remove H⁺, kJ/mol, relative to acetone (gas phase)", xr, yg, legend=legend_g, xstep=5, ystep=50)
allk = have
xr2 = (0, 65); yw2 = rng([A[k]["dw"] for k in allk])
svg_e = scatter(pts(allk, "dw", only={"acac", "DEM", "Me2CO", "DMA", "iPr2NH", "C2H6", "AcOH", "MeOH"}), "approximate pK<tspan baseline-shift='sub' font-size='9'>a</tspan> → weaker acid", "ΔE to remove H⁺, kJ/mol, relative to acetone (in water)", xr2, yw2,
                line=[[0, icpt], [65, icpt + slope * 65], "the C–H fit, extended"], legend=legend, xstep=10, ystep=40)
out_order = [k for k in order_calc]
book_order = sorted(fitk, key=lambda k: A[k]["pKa"])
def swaps_sentence():
    sw = [(a, b) for i, a in enumerate(fitk) for b in fitk[i + 1:] if (A[a]["pKa"] - A[b]["pKa"]) * (A[a]["dw"] - A[b]["dw"]) < 0]
    if not sw: return "Every pair is in the table's order. "
    return ("The only pairs out of the table's order are " + "; ".join(f"{SHORT[a]} and {SHORT[b]} ({kj(A[a]['dw'])} and {kj(A[b]['dw'])}, pK<sub>a</sub> {A[a]['pKa']} and {A[b]['pKa']})" for a, b in sw) + ", close calls. ")
dic = ["acac", "EAA", "DEM"]; mono = [k for k in fitk if k not in dic]
dic_first = all(A[d]["dw"] < min(A[m]["dw"] for m in mono) for d in dic if d in A)
amide_last = "DMA" in A and A["DMA"]["dw"] == max(A[k]["dw"] for k in fitk)
resid = {k: A[k]["dw"] - (icpt + slope * A[k]["pKa"]) for k in ("AcOH", "iPr2NH", "MeOH") if k in A}
print("O-H/N-H residuals", {k: round(v, 1) for k, v in resid.items()})
txt1 = (f"Each point is one row of Table 22.1: across, its approximate pK<sub>a</sub>; up, the computed energy to remove the proton in water, relative to acetone. "
        f"The carbon acids (filled) fall near one line (R² = {r2:.2f}), from 2,4-pentanedione at the acidic end to N,N-dimethylacetamide at the other. "
        + ("The three β-dicarbonyl compounds are the easiest of the carbon acids to deprotonate, " if dic_first else "")
        + ("and the amide is the hardest of the carbonyl compounds, as the table says. " if amide_last else "")
        + swaps_sentence()
        + f"The line rises about {slope:.1f} kJ/mol per pK<sub>a</sub> unit, against the ideal {RT10:.1f} kJ/mol. Part of the excess is likely the continuum water model, as in Chapters 17 and 20; the table's pK<sub>a</sub> values are also approximate, and those of the ester, nitrile and amide can't be measured in water. "
        + (f"Of the open points, the table's O–H and N–H acids, acetic acid and diisopropylamine fall on the carbon line ({kj(resid['AcOH'])} and {kj(resid['iPr2NH'])} from it); methanol does not ({kj(resid['MeOH']).lstrip('+')} above it). Small anions with the charge on one atom, such as methoxide, are a known weak spot of continuum solvent models." if len(resid) == 3 and abs(resid["AcOH"]) < 15 and abs(resid["iPr2NH"]) < 15 and resid["MeOH"] > 20 else "The open points are the table's O–H and N–H acids, which need not fall on the carbon line. ")
        + (" Acetyl chloride (pK<sub>a</sub> 16) is not plotted: when its α proton is removed in the gas-phase optimization, the anion lets go of chloride and becomes ketene, H₂C=C=O, with a loosely held chloride ion (2.5 Å away), so there is no enolate to compare. Base does turn acid chlorides into ketenes in the laboratory." if ketene else ""))
tblA = {"caption": f"ΔE = E(conjugate base) − E(acid), relative to acetone; electronic energies, B3LYP/6-31+G*. Fit over the {len(fitk)} C–H acids. * The ethyl anion is probably not bound in the gas phase; its gas-phase value depends on the basis set holding the electron.",
        "head": ["Table 22.1 row", "Example computed", "pKa", "ΔE in water", "ΔE gas phase"],
        "rows": [[A[k]["row"] if k != "C2H6" else "alkane (Section 22.5)", exname(ACIDS[k][0]), str(A[k]["pKa"]) if k != "C2H6" else "≈ 60", kj(A[k]["dw"]), kj(A[k]["dg"]) + (" *" if k == "C2H6" else "")] for k in sorted(have, key=lambda k: A[k]["pKa"])]}
vA = {"id": "acid", "kind": "plot", "tab": "Table 22.1", "sub": "α acidity, computed", "title": "How hard is it to remove an α hydrogen?", "text": txt1, "table": tblA,
      "variants": [{"label": "In water", "svg": svg_w},
                   {"label": "With ethane", "svg": svg_e, "text": (f"Adding ethane (pK<sub>a</sub> about 60, Section 22.5): its anion has no carbonyl group to share the charge, and it comes out {kj(A['C2H6']['dw']).lstrip('+')} harder to form than acetone's enolate in water"
                     + (f", close to where the carbon-acid line puts pK<sub>a</sub> 60 ({kj(icpt + slope * 60).lstrip('+')})." if abs(A['C2H6']['dw'] - (icpt + slope * 60)) < 40 else
                        f"; the carbon-acid line extended to pK<sub>a</sub> 60 would predict {kj(icpt + slope * 60).lstrip('+')}.")
                     + " The carbonyl group's effect on acidity, a factor of about 10⁴⁰, is the largest gap on the chart.") if "C2H6" in A else ""},
                   {"label": "Gas phase", "svg": svg_g, "text": (f"Without solvent the order shifts. The spread among the carbon acids grows, while several values relative to acetone shrink (ethyl acetate, acetonitrile, the amide, diisopropylamine and acetic acid), so there is no single rule. Some anions that spread the charge over several atoms gain: 2,4-pentanedione goes from {kj(A['acac']['dw'])} in water to {kj(A['acac']['dg'])}, and the thioester from {kj(A['AcSMe']['dw'])} to {kj(A['AcSMe']['dg'])}, passing acetaldehyde. "
                     f"Methoxide, with its charge on one oxygen, loses most (acetate, with two oxygens sharing it, also loses): methanol goes from {kj(A['MeOH']['dw'])} to {kj(A['MeOH']['dg'])}. Water's role in real acidity is large.")}]}

# ---------------------------------------------------------------- view 2: keto–enol
EN = {}
for kk, (ek, name, pct) in ENOLS.items():
    if kk in M and ek in M:
        EN[kk] = {"name": name, "pct": pct, "w": (M[ek]["energy_water_hartree"] - M[kk]["energy_water_hartree"]) * HART, "g": (M[ek]["energy_hartree"] - M[kk]["energy_hartree"]) * HART}
        if pct is not None: EN[kk]["book"] = -RT * np.log((pct / 100) / (1 - pct / 100))
for k, e in EN.items(): print("enol", k, round(e["w"], 1), round(e["g"], 1), round(e.get("book", float("nan")), 1))
def pct(p): return (f"{p:.7f}".rstrip("0").rstrip(".") if p < 0.01 else f"{p:g}") + "%"
def hbook(e): return f"  ({pct(e['pct'])} enol)" if e.get("pct") is not None else ""
ENO = [k for k in ["Me2CO", "chx", "EtOAc", "acac"] if k in EN]
def ebars(idx, lab):
    v = [EN[k][idx] for k in ENO]; lo, hi = min(0, min(v)), max(0, max(v))
    return hbars([(EN[k]["name"], EN[k][idx], C_X if k == "acac" else C_CH, kj(EN[k][idx]) + (hbook(EN[k]) if idx == "w" else "")) for k in ENO], lab,
                 (np.floor((lo - 10) / 20) * 20, np.ceil((hi + 70) / 20) * 20), xstep=40, L=150)
order_ok = "acac" in EN and "Me2CO" in EN and "chx" in EN and EN["acac"]["w"] < EN["chx"]["w"] < EN["Me2CO"]["w"]
txt2 = ("How much energy does it cost to turn each carbonyl compound into its enol? In water: " + ", ".join(f"{EN[k]['name']} {kj(EN[k]['w'])}" for k in ENO) + ". "
        + ("The order matches the textbook's enol contents: acetone has the least enol, cyclohexanone more, and 2,4-pentanedione, the only one that is mostly enol, has by far the cheapest enol. " if order_ok else "")
        + (f"The ester's enol is the most costly ({kj(EN['EtOAc']['w'])}); the textbook says esters have even less enol than ketones such as cyclohexanone. " if "EtOAc" in EN and EN["EtOAc"]["w"] == max(EN[k]["w"] for k in ENO) else "")
        + (f"The textbook's percentages correspond to free energies of about {kj(EN['Me2CO']['book'])} (acetone) and {kj(EN['chx']['book'])} (cyclohexanone); "
           "the computed values, with no zero-point or entropy terms and an approximate method, are higher, but the order and the very large gap between simple ketones and the 1,3-diketone are what the calculation reproduces. "
           f"The textbook's 76% enol for 2,4-pentanedione ({kj(EN['acac']['book'])}) is not a value for water, where the enol content is much lower, so it can't be compared directly with the in-water bar. " if all(k in EN for k in ("Me2CO", "chx", "acac")) else "")
        + "2,4-Pentanedione's enol is held by conjugation and an internal O–H···O=C hydrogen bond.")
def hb_acac():
    d = M.get("acac_enol")
    if not d: return None
    el = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
    nb = lambda i: [b if a == i else a for a, b, _ in d["bonds"] if i in (a, b)]
    best = None
    for h in (i for i, e in enumerate(el) if e == "H"):
        o = nb(h)[0]
        if el[o] != "O": continue
        for j, e in enumerate(el):
            if e == "O" and j != o:
                r = float(np.linalg.norm(X[h] - X[j])); best = r if best is None or r < best else best
    return best
hb = hb_acac()
if hb: txt2 = txt2.replace("an internal O–H···O=C hydrogen bond.", f"an internal O–H···O=C hydrogen bond ({hb:.2f} Å in the computed structure).")
vE = {"id": "enol", "kind": "plot", "tab": "Section 22.1", "sub": "keto vs enol", "title": "What does an enol cost?", "text": txt2,
      "table": {"caption": "ΔE = E(enol) − E(keto form); electronic energies, B3LYP/6-31+G*. Textbook free energies from ΔG = −RT ln K, K = [enol]/[keto], 25 °C.",
                "head": ["Compound", "ΔE in water", "ΔE gas phase", "Textbook % enol", "Textbook ΔG"],
                "rows": [[EN[k]["name"], kj(EN[k]["w"]), kj(EN[k]["g"]), pct(EN[k]["pct"]) if EN[k]["pct"] is not None else "less than ketones", kj(EN[k]["book"]) if EN[k].get("book") is not None else "not given"] for k in ENO]},
      "variants": [{"label": "In water", "svg": ebars("w", "computed ΔE, enol − keto, in water, kJ/mol (lower: more enol)")},
                   {"label": "Gas phase", "svg": ebars("g", "computed ΔE, enol − keto, gas phase, kJ/mol"), "text": f"Without solvent the 2,4-pentanedione enol is favored more ({kj(EN['acac']['g'])} against {kj(EN['acac']['w'])} in water): in the solvent model the more polar diketo form gains more (about 10 kJ/mol), so the enol's advantage shrinks in water. (In real water, hydrogen bonds to the solvent also compete with the internal one; the model has no water molecules.) The textbook's 76% does not name a solvent; the measured enol content of 2,4-pentanedione is higher in the gas phase or in nonpolar solvents and lower in water."}]}

# ---------------------------------------------------------------- view 3: ethenol vs propene
def face(d, i, r=1.6, rad=1.9):
    X = np.array([a["xyz"] for a in d["atoms"]]); nb = [b if a == i else a for a, b, _ in d["bonds"] if i in (a, b)]
    n = np.cross(X[nb[1]] - X[nb[0]], X[nb[2]] - X[nb[0]]); n /= np.linalg.norm(n)
    vals = []
    for s in (1, -1):
        m = np.linalg.norm(d["_v"] - (X[i] + s * r * n), axis=1) < rad
        vals.append(float(d["_e"][m].mean()) * HART)
    return sum(vals) / 2
def ch2_terminal(d):
    el = [a["el"] for a in d["atoms"]]
    for i, e in enumerate(el):
        nbs = [b if a == i else a for a, b, _ in d["bonds"] if i in (a, b)]
        if e == "C" and sorted(el[j] for j in nbs) == ["C", "H", "H"]:
            c2 = [j for j in nbs if el[j] == "C"][0]
            if [a for a, b, r in d["bonds"] if {a, b} == {i, c2} and r < 1.40]: return i, c2
def withH(d, i): return d["iao_charges"][i] + sum(d["iao_charges"][j] for a, b, _ in d["bonds"] for j in ((b,) if a == i else (a,) if b == i else ()) if d["atoms"][j]["el"] == "H")
ek = ["MeCHO_enol", "propene"]
col3, sc3 = shared_scale(M, ek)
fx = {}
for k in ek:
    c1, c2 = ch2_terminal(M[k]); fx[k] = {"face": face(M[k], c1), "q": withH(M[k], c1), "cc": bond(M[k], c1, c2)}
print("enol map", fx)
HOMO = json.load(open(os.path.join(IN, "homo22.txt")))
def fmt_ev(x): return f"{x:.2f}".replace("-", "−")
def homo_share(k):
    c1, c2 = ch2_terminal(M[k]); sh = HOMO[k]["share"]
    return sh[str(c1)], sh[str(c2)]
he, hp = HOMO["MeCHO_enol"]["homo_eV"], HOMO["propene"]["homo_eV"]
se, sp = homo_share("MeCHO_enol"), homo_share("propene")
def ohdist():
    d = M["MeCHO_enol"]; el = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
    o = el.index("O"); h = [b if a == o else a for a, b, _ in d["bonds"] if o in (a, b) and el[b if a == o else a] == "H"][0]
    return float(np.linalg.norm(X[h] - X[ch2_terminal(d)[0]]))
vM = {"id": "enolmap", "kind": "3d", "tab": "Section 22.2", "sub": "enol vs alkene", "mols": ek, "colors": col3, "scale": sc3, "title": "Ethenol beside propene",
      "text": ("Ethenol (vinyl alcohol, the enol of acetaldehyde) and propene, on one color scale. Section 22.2 says the enol is the better nucleophile, with electron density pushed onto its α carbon by the oxygen's lone pair. "
               + (f"The calculation agrees. The enol's highest occupied orbital, the electrons a nucleophile gives up, is {he - hp:.2f} eV higher in energy than propene's ({fmt_ev(he)} against {fmt_ev(hp)} eV), so they are given up more readily. "
                  f"And that orbital is pushed toward the CH₂ end: {se[0] * 100:.0f}% of it is on the CH₂ carbon and {se[1] * 100:.0f}% on the other C=C carbon in ethenol, against {sp[0] * 100:.0f}% and {sp[1] * 100:.0f}% in propene. "
                  if he > hp and se[0] - se[1] > sp[0] - sp[1] else "")
               + f"The CH₂ group also carries more negative charge in the enol ({sgn(fx['MeCHO_enol']['q'])} e against {sgn(fx['propene']['q'])} e, IAO charges with H atoms included). "
               + (f"The colors alone are misleading here: over the CH₂ end the potential is less negative in ethenol ({kj(fx['MeCHO_enol']['face'])}) than in propene ({kj(fx['propene']['face'])}), largely because the enol's own O–H hydrogen sits only {ohdist():.1f} Å from that carbon and its positive charge raises the potential nearby. A map shows the whole molecule's charges at once, which is why the orbital is the better guide to where an electrophile attacks."
                  if fx["MeCHO_enol"]["face"] > fx["propene"]["face"] else
                  f"Over the CH₂ end the potential is {kj(fx['MeCHO_enol']['face'])} in the enol and {kj(fx['propene']['face'])} in propene.")),
      "table": {"caption": "Computed in the gas phase (B3LYP/6-31+G* at B3LYP/6-31G* geometries)", "head": ["Molecule", "HOMO energy", "HOMO on CH₂ C / other C=C carbon", "Charge on CH₂ (with its H), e", "Potential over the CH₂ carbon (faces)"],
                "rows": [["ethenol", f"{fmt_ev(he)} eV", f"{se[0] * 100:.0f}% / {se[1] * 100:.0f}%", sgn(fx["MeCHO_enol"]["q"]), kj(fx["MeCHO_enol"]["face"])],
                         ["propene", f"{fmt_ev(hp)} eV", f"{sp[0] * 100:.0f}% / {sp[1] * 100:.0f}%", sgn(fx["propene"]["q"]), kj(fx["propene"]["face"])]]}}

# ---------------------------------------------------------------- view 4: the acetone enolate
d = M["Me2CO_base"]; el = [a["el"] for a in d["atoms"]]
o = el.index("O"); co = [b if a == o else a for a, b, _ in d["bonds"] if o in (a, b)][0]
cs = [b if a == co else a for a, b, _ in d["bonds"] if co in (a, b) and el[b if a == co else a] == "C"]
ca = min(cs, key=lambda c: bond(d, co, c)); cm = max(cs, key=lambda c: bond(d, co, c))
k0 = M["Me2CO"]; el0 = [a["el"] for a in k0["atoms"]]; o0 = el0.index("O"); c0 = [b if a == o0 else a for a, b, _ in k0["bonds"] if o0 in (a, b)][0]
cc0 = [bond(k0, c0, c) for c in [b if a == c0 else a for a, b, _ in k0["bonds"] if c0 in (a, b) and el0[b if a == c0 else a] == "C"]]
qO, qCa = d["iao_charges"][o], withH(d, ca)
me0 = [b if a == c0 else a for a, b, _ in k0["bonds"] if c0 in (a, b) and el0[b if a == c0 else a] == "C"]
qO0, qMe0 = k0["iao_charges"][o0], float(np.mean([withH(k0, c) for c in me0]))
pr = M["propene"]; elp = [a["el"] for a in pr["atoms"]]
cc_db = min(bond(pr, a, b) for a, b, _ in pr["bonds"] if elp[a] == "C" and elp[b] == "C")
vN = {"id": "enolate", "kind": "3d", "tab": "Section 22.6", "sub": "an enolate ion", "mols": ["Me2CO_base"], "colors": {"Me2CO_base": own_relative(M, "Me2CO_base")},
      "scale": {"neg": "more negative", "pos": "less negative", "note": "The whole ion is negative, so the colors show the potential relative to the ion's own average: red where the extra charge gathers."},
      "title": "The acetone enolate ion",
      "text": (f"The textbook's Figure 22.6, computed. The negative charge is shared: the oxygen carries {sgn(qO)} e and the α CH₂ group {sgn(qCa)} e (IAO charges, H atoms included), and the map is red over both ends, redder over the oxygen. "
               f"Compared with acetone (O {sgn(qO0)} e, each CH₃ {sgn(qMe0)} e), the CH₂ group takes up more of the new charge ({sgn(qCa - qMe0)} e) than the oxygen ({sgn(qO - qO0)} e). "
               f"The bonds show the same thing: the C–O bond is {bond(d, co, o) * 100:.0f} pm (acetone's C=O is {bond(k0, c0, o0) * 100:.0f} pm) and the C–C bond to the α carbon is {bond(d, co, ca) * 100:.0f} pm, "
               f"between acetone's C–C single bonds ({np.mean(cc0) * 100:.0f} pm) and a C=C double bond (propene's, {cc_db * 100:.0f} pm). The enolate is a hybrid of a vinylic alkoxide and an α-keto carbanion, and it can react at either end; reaction at carbon is the more common."),
      "table": {"caption": "Computed in the gas phase (B3LYP/6-31+G* at B3LYP/6-31G* geometries); acetone for comparison", "head": ["", "Acetone enolate", "Acetone"],
                "rows": [["C–O", f"{bond(d, co, o) * 100:.0f} pm", f"{bond(k0, c0, o0) * 100:.0f} pm"], ["C–C to the α carbon", f"{bond(d, co, ca) * 100:.0f} pm", f"{np.mean(cc0) * 100:.0f} pm"],
                         ["charge on O", f"{sgn(qO)} e", f"{sgn(qO0)} e"], ["charge on the α CH₂ / CH₃ (with H)", f"{sgn(qCa)} e", f"{sgn(qMe0)} e"]]}}

views = [vE, vM, vA, vN]
NAMES = {"MeCHO_enol": "ethenol", "propene": "propene", "Me2CO_base": "acetone enolate"}
mols = {v["id"]: {k: mol_entry(M[k], NAMES[k]) for k in v["mols"]} for v in views if v["kind"] == "3d"}
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Each molecule was built from SMILES with RDKit and optimized at B3LYP/6-31G* in PySCF (density fitting; geomeTRIC) in the gas phase. At each geometry, B3LYP/6-31+G* (diffuse functions, which anions need) gave the gas-phase energy, the energy in water (IEF-PCM, ε = 78.4), "
       "intrinsic atomic orbital (IAO) partial charges and, where shown, the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface. For ethenol and propene, homo.py also gives the energy of the highest occupied orbital and its share on each atom (by projection onto the IAOs). Molecules shared with Chapters 19–21 (acetone, acetaldehyde, acetyl chloride, S-methyl thioacetate, ethyl acetate, N,N-dimethylacetamide, acetic acid and acetate) are the same calculations. Each species is one conformer: the lowest of 12 MMFF conformers, optimized at B3LYP/6-31G*.</p>"
       "<p>Table 22.1 draws its examples as pictures, so one example was chosen for each row: 2,4-pentanedione, ethyl acetoacetate and diethyl malonate (the esters of Section 22.7), methanol, acetyl chloride, acetaldehyde, acetone, S-methyl thioacetate, ethyl acetate, acetonitrile, N,N-dimethylacetamide and diisopropylamine, with acetic acid and ethane. "
       "The deprotonation energy is ΔE = E(conjugate base) − E(acid), relative to acetone. The enol energy is ΔE = E(enol) − E(keto form). Both are electronic energies, with no zero-point, thermal or entropy terms; the textbook's percentages are turned into free energies with ΔG = −RT ln K at 25 °C.</p>"
       "<p>“Potential over the faces” is the mean surface potential within 1.9 Å of the two points 1.6 Å above and below the carbon, along the normal to the plane of its three neighbors, as in Chapters 19 and 21.</p>")
index = {"title": "α Hydrogens, enols and enolates, computed", "where": "Live figure for Sections 22.1, 22.2, 22.5 and 22.6",
         "caption": "<b>Live figure.</b> What an enol costs, why an enol is a better nucleophile than an alkene, how acidic α hydrogens are across Table 22.1, and where an enolate keeps its charge.",
         "credit": "An original companion figure for Chapter 22 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
records(M, os.path.join(HERE, "alpha22_records"))
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Carbonyl Alpha-Substitution Reactions")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"][:1800])
for v in vA["variants"] + vE["variants"]: print("  var", v["label"], "|", v.get("text", "")[:600])
