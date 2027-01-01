"""Package the Chapter 24 molecules (AMINE24_OUT/<key>.json from compute.py) for the live figure.
Writes ../data/index.js and ../data/<view>.js, amine24_records/, and figure.template.html.
Run: AMINE24_OUT=/path python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
sys.path.insert(0, HERE)
from figexport import *  # noqa: F401,F403
from species24 import SPECIES, PLANAR

IN = os.environ.get("AMINE24_OUT", os.path.join(HERE, "amine24_data"))
M = load_dir(IN)
C_A, C_B, C_C, C_D = "#167a78", "#c0611a", "#7a5bb5", "#3d6fb6"
RT10 = 8.314462618e-3 * 298.15 * np.log(10)   # kJ/mol per pKa unit at 25 °C
def E(k, w=True): return M[k]["energy_water_hartree" if w else "energy_hartree"]
def nm(k): return SPECIES[k][1]
def pk(x, nd=2): return f"{x:.{nd}f}"
def X(d): return np.array([a["xyz"] for a in d["atoms"]])
def nbrs(d, i): return [b if a == i else a for a, b, _ in d["bonds"] if i in (a, b)]
def nitrogens(d): return [i for i, a in enumerate(d["atoms"]) if a["el"] == "N"]
def angle_sum(d, n):
    nb = nbrs(d, n); return sum(angle(d, nb[i], n, nb[j]) for i in range(len(nb)) for j in range(i + 1, len(nb)))
def lp_dir(d, n):
    """direction of the nitrogen lone pair: opposite the sum of its bond vectors; for a flat N, the ring/plane normal"""
    x = X(d); u = sum((x[j] - x[n]) / np.linalg.norm(x[j] - x[n]) for j in nbrs(d, n)); L = np.linalg.norm(u)
    if L > 0.25: return [-u / L]
    nb = nbrs(d, n); v = np.cross(x[nb[1]] - x[n], x[nb[2]] - x[n] if len(nb) > 2 else x[nb[0]] - x[n]); v /= np.linalg.norm(v)
    return [v, -v]
def lp_pot(d, n, r=1.6, rad=1.9):
    """mean surface potential (kJ/mol) within rad Å of the point(s) r Å out along the lone pair"""
    x = X(d); vals = [float(d["_e"][np.linalg.norm(d["_v"] - (x[n] + r * u), axis=1) < rad].mean()) * HART for u in lp_dir(d, n)]
    return sum(vals) / len(vals)
def plain_entry(d, name):
    return {"name": name, "charge": d["charge"], "atoms": d["atoms"], "bonds": [[i, j] for i, j, *_ in d["bonds"]]}
def rng(v, pad=10, step=20): return (np.floor((min(v) - pad) / step) * step, np.ceil((max(v) + pad) / step) * step)

views, mols, NAMES = [], {}, {}

# ---------------------------------------------------------------- Section 24.2, Figure 24.2: pyramidal inversion
INV = [("NH3", "ammonia"), ("MeNH2", "methylamine"), ("NMe3", "trimethylamine"), ("aniline", "aniline")]
INV = [t for t in INV if t[0] in M and t[0] + "_pl" in M]
inv = {}
for k, n_ in INV:
    d0, d1 = M[k], M[k + "_pl"]; n0 = nitrogens(d0)[0]; n1 = nitrogens(d1)[0]
    inv[k] = {"name": n_, "bar": (E(k + "_pl", False) - E(k, False)) * HART, "barw": (E(k + "_pl") - E(k)) * HART,
              "sum0": angle_sum(d0, n0), "sum1": angle_sum(d1, n1)}
    print("inversion", k, {a: round(b, 1) for a, b in inv[k].items() if a != "name"})
if inv:
    tm = inv.get("NMe3"); an = inv.get("aniline")
    txt = ("Figure 24.2, computed. The amine's nitrogen passes through a planar transition state as it turns inside out. Here each amine was optimized twice: once freely (pyramidal), and once with the nitrogen and its three neighbors held in one plane, which stands in for the inversion transition state (a constrained structure; it was not checked by frequencies). "
           "Barrier (gas phase, electronic energy): " + ", ".join(f"{v['name']} {kj(v['bar']).lstrip('+')}" for v in inv.values()) + ". "
           + (f"The textbook's value is about 25 kJ/mol. Trimethylamine comes out at {kj(tm['bar']).lstrip('+')}: the same order of magnitude, low enough that inversion happens millions of times a second at room temperature, so an amine with three different groups on nitrogen can't be kept as one enantiomer. " if tm else "")
           + (f"Aniline is the outlier. Its nitrogen is already much flatter (the three angles around it sum to {an['sum0']:.0f}°, against 360° for planar and {inv['MeNH2']['sum0']:.0f}° in methylamine), because its lone pair overlaps with the ring, so it has almost nothing to invert: the barrier is only {kj(an['bar']).lstrip('+')}. That same overlap is why aniline is a weak base (Section 24.4). " if an and "MeNH2" in inv else ""))
    keys = [k for k, _ in INV if k in ("NMe3", "aniline")]
    mk = []
    for k in keys:
        for kk, lab in ((k, f"{inv[k]['name']}"), (k + "_pl", "planar TS")):
            mk.append(kk); NAMES[kk] = lab
    views.append({"id": "inversion", "kind": "3d", "tab": "Figure 24.2", "sub": "pyramidal inversion", "mols": mk, "title": "Turning an amine inside out", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* electronic energies at B3LYP/6-31G* geometries; the transition state is the optimized structure with the nitrogen held planar. Sum of the three angles at N: 360° is flat, 328.4° is ideal sp³.",
                            "head": ["Amine", "Inversion barrier (gas)", "Barrier in water", "Sum of angles at N, minimum", "Sum at the transition state"],
                            "rows": [[v["name"], kj(v["bar"]), kj(v["barw"]), f"{v['sum0']:.1f}°", f"{v['sum1']:.1f}°"] for v in inv.values()]}})
    mols["inversion"] = {k: plain_entry(M[k], NAMES[k]) for k in mk}

# ---------------------------------------------------------------- Section 24.3: the lone pair, amine vs amide
LP = [k for k in ("NMe3", "MeNH2", "AcNH2") if k in M]
lp = {k: {"pot": lp_pot(M[k], nitrogens(M[k])[0]), "q": M[k]["iao_charges"][nitrogens(M[k])[0]], "sum": angle_sum(M[k], nitrogens(M[k])[0])} for k in LP}
print("lone pairs", {k: {a: round(b, 2) for a, b in v.items()} for k, v in lp.items()})
col, sc = shared_scale(M, LP)
for k in LP: NAMES[k] = nm(k)
views.append({"id": "lonepair", "kind": "3d", "tab": "Section 24.3", "sub": "amine vs amide", "mols": LP, "colors": col, "scale": sc, "title": "Where is nitrogen's lone pair?",
              "text": ("The electrostatic potential on each molecule's surface, on one color scale. In trimethylamine and methylamine, the red cap beyond the nitrogen is the lone pair, the electron-rich site that makes amines basic and nucleophilic: "
                       + f"the potential there averages {kj(lp['NMe3']['pot'])} in trimethylamine and {kj(lp['MeNH2']['pot'])} in methylamine. A deeper cap does not mean a stronger base, though: trimethylamine is the stronger base in the gas phase (Table 24.1 view), because its methyl groups also stabilize the ammonium ion. "
                       + f"Acetamide's nitrogen is flat (angles summing to {lp['AcNH2']['sum']:.0f}°, against {lp['MeNH2']['sum']:.0f}° in methylamine), and over its faces the potential is only {kj(lp['AcNH2']['pot'])}: "
                       + "the lone pair has been pulled into the carbonyl group, and the electron-rich region has moved to the oxygen. That is why amides are not basic. "
                       + f"The IAO charge on nitrogen tells part of the same story: {sgn(lp['MeNH2']['q'])} in methylamine and {sgn(lp['AcNH2']['q'])} in acetamide, whose nitrogen loses lone-pair density to the C=O but keeps a large charge from its bonds."),
              "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries. Lone-pair potential: mean surface potential within 1.9 Å of the point 1.6 Å out from N along the lone pair (for a flat N, the average over both faces).",
                        "head": ["Molecule", "Potential at the N lone pair", "IAO charge on N", "Sum of angles at N"],
                        "rows": [[nm(k), kj(lp[k]["pot"]), sgn(lp[k]["q"]), f"{lp[k]['sum']:.1f}°"] for k in LP]}})
mols["lonepair"] = {k: mol_entry(M[k], NAMES[k]) for k in LP}

# ---------------------------------------------------------------- Section 24.3, Table 24.1: basicity
T241 = [("NH3", "NH4", "ammonia", 9.26), ("MeNH2", "MeNH3", "methylamine", 10.64), ("EtNH2", "EtNH3", "ethylamine", 10.75), ("Et2NH", "Et2NH2", "diethylamine", 10.98),
        ("pyrrolidine", "pyrrolidineH", "pyrrolidine", 11.27), ("Et3N", "Et3NH", "triethylamine", 10.76), ("aniline", "anilineH", "aniline", 4.63),
        ("pyridine", "pyridineH", "pyridine", 5.25), ("pyrimidine", "pyrimidineH", "pyrimidine", 1.3), ("pyrrole", "pyrroleC2H", "pyrrole", 0.4), ("imidazole", "imidazoleH", "imidazole", 6.95)]
T241 = [t for t in T241 if t[0] in M and t[1] in M]
B = {}
for b, h, n_, p in T241:
    B[b] = {"name": n_, "pKa": p, "w": (E(h) - E(b)) * HART, "g": (E(h, False) - E(b, False)) * HART}
ref = B["NH3"]
for k, v in B.items(): v["dw"], v["dg"] = v["w"] - ref["w"], v["g"] - ref["g"]
ks = list(B); x = np.array([B[k]["pKa"] for k in ks]); yw_ = np.array([B[k]["dw"] for k in ks])
s1, i1 = np.polyfit(x, yw_, 1); r2 = 1 - ((yw_ - (i1 + s1 * x)) ** 2).sum() / ((yw_ - yw_.mean()) ** 2).sum()
print("basicity fit: kJ/mol per pKa", round(s1, 2), "ideal", round(-RT10, 2), "R2", round(r2, 3))
for k in ks: print(f"  {k:12s} pKa {B[k]['pKa']:5.2f} dW {B[k]['dw']:+7.1f} dG {B[k]['dg']:+7.1f}")
ALK = ("MeNH2", "EtNH2", "Et2NH", "pyrrolidine", "Et3N")
COLB = lambda k: C_A if k in ALK else C_D if k == "NH3" else C_B if k in ("aniline",) else C_C
SH = {"NH3": "NH₃", "MeNH2": "MeNH₂", "EtNH2": "EtNH₂", "Et2NH": "Et₂NH", "pyrrolidine": "pyrrolidine", "Et3N": "Et₃N", "aniline": "aniline", "pyridine": "pyridine", "pyrimidine": "pyrimidine", "pyrrole": "pyrrole", "imidazole": "imidazole"}
OFF = {"NH3": (-9, -8, "end"), "MeNH2": (-9, -9, "end"), "EtNH2": (9, -9, "start"), "Et2NH": (9, 4, "start"), "pyrrolidine": (9, 14, "start"), "Et3N": (-9, 16, "end"),
       "aniline": (9, 4, "start"), "pyridine": (9, 4, "start"), "pyrimidine": (9, 4, "start"), "pyrrole": (9, 4, "start"), "imidazole": (9, 4, "start")}
def bpts(key, label=lambda k: SH[k]):
    return [{"x": B[k]["pKa"], "y": B[k][key], "label": label(k), "color": COLB(k), "dx": OFF[k][0], "dy": OFF[k][1], "anchor": OFF[k][2],
             "title": f"{B[k]['name']}: pKa {B[k]['pKa']}, computed {kj(B[k][key])} relative to ammonia"} for k in ks]
legend = [("ammonia", C_D, 0), ("alkylamines", C_A, 0), ("aniline", C_B, 0), ("aromatic heterocycles", C_C, 0)]
XL = "measured pK<tspan baseline-shift='sub' font-size='9'>a</tspan> of the ammonium ion (Table 24.1) → stronger base"
ln = [[x0, i1 + s1 * x0] for x0 in (-0.5, 12)]
svg_bw = scatter(bpts("dw"), XL, "ΔE to add H⁺, kJ/mol, relative to ammonia (in water)", (-0.5, 12), rng([B[k]["dw"] for k in ks]), line=ln + [f"least-squares line, R² = {r2:.2f}"], legend=legend, xstep=2, ystep=20)
svg_bg = scatter(bpts("dg"), XL, "ΔE to add H⁺, kJ/mol, relative to ammonia (gas phase)", (-0.5, 12), rng([B[k]["dg"] for k in ks], step=40), legend=legend, xstep=2, ystep=40)
alk_w = [B[k]["dw"] for k in ALK if k in B]; alk_g = [B[k]["dg"] for k in ALK if k in B]
order_g = sorted([k for k in ("NH3", "MeNH2", "Et2NH", "Et3N") if k in B], key=lambda k: B[k]["dg"])
txt_b = ("Table 24.1, computed. For each base, the energy of adding a proton (ΔE = E(ammonium ion) − E(amine), in water), relative to ammonia, against the measured pK<sub>a</sub>. More negative means the base takes the proton more eagerly. "
         f"The trend follows the textbook: the alkylamines cluster together, {min(alk_w):+.0f} to {max(alk_w):+.0f} kJ/mol from ammonia, while aniline ({kj(B['aniline']['dw'])}), pyridine ({kj(B['pyridine']['dw'])}), pyrimidine ({kj(B['pyrimidine']['dw'])}) and pyrrole ({kj(B['pyrrole']['dw'])}) are all much worse at holding a proton. ".replace("+-", "−").replace("-", "−")
         + f"The least-squares line has a slope of {abs(s1):.1f} kJ/mol per pK<sub>a</sub> unit; a perfect model would give {RT10:.1f} kJ/mol per unit (RT ln 10). A continuum solvent model is known to describe charged ions roughly, so read the order and the spread rather than the slope. "
         + "Pyrrole's conjugate acid is computed as the one protonated on C2, the most stable of the three (Section 24.9 and the electrophile view). Every protonated form of pyrrole loses the aromatic sextet; protonation on carbon gives a cation whose charge is shared by resonance (an iminium ion), protonation on nitrogen one where it is not.")
txt_bg = ("Without solvent the picture changes: " + " < ".join(f"{B[k]['name']} ({kj(B[k]['dg'])})" for k in reversed(order_g)) + " in eagerness to take a proton. "
          + "In the gas phase each added alkyl group makes the amine a stronger base, because the alkyl groups spread out the ammonium ion's positive charge. In water that advantage is largely cancelled; this is usually explained by hydrogen bonding between water and the N–H hydrogens, which ions with more of them enjoy more, and it is why most simple alkylamines sit at pK<sub>a</sub> 10 to 11. The continuum water model has no hydrogen bonds, and inside the alkylamine cluster its order doesn't match Table 24.1 (it still ranks triethylamine as the strongest base).")
views.append({"id": "basicity", "kind": "plot", "tab": "Table 24.1", "sub": "basicity", "title": "Which bases hold a proton best?", "text": txt_b,
              "table": {"caption": "ΔE = E(BH⁺) − E(B), relative to ammonia; electronic energies, B3LYP/6-31+G* at B3LYP/6-31G* geometries, water by IEF-PCM. Pyrrole: protonated at C2.",
                        "head": ["Base", "pKa (Table 24.1)", "ΔE in water", "ΔE gas phase"],
                        "rows": [[B[k]["name"], pk(B[k]["pKa"]), kj(B[k]["dw"]), kj(B[k]["dg"])] for k in sorted(ks, key=lambda k: -B[k]["pKa"])]},
              "variants": [{"label": "In water", "svg": svg_bw}, {"label": "Gas phase", "svg": svg_bg, "text": txt_bg}]})

# ---------------------------------------------------------------- Section 24.4, Figure 24.5 and Table 24.2
AR = [k for k in ("aniline", "MeNH2") if k in M]
ar = {}
for k in AR:
    d = M[k]; n = nitrogens(d)[0]; c = [j for j in nbrs(d, n) if d["atoms"][j]["el"] == "C"][0]
    ar[k] = {"pot": lp_pot(d, n), "q": d["iao_charges"][n], "sum": angle_sum(d, n), "cn": bond(d, n, c)}
for k in ("anilineH", "MeNH3"):
    d = M[k]; n = nitrogens(d)[0]; c = [j for j in nbrs(d, n) if d["atoms"][j]["el"] == "C"][0]; ar[k] = {"q": d["iao_charges"][n], "cn": bond(d, n, c)}
print("aryl", {k: {a: round(b, 3) for a, b in v.items()} for k, v in ar.items()})
dd = B["aniline"]["w"] - B["MeNH2"]["w"]
ddg = B["aniline"]["g"] - B["MeNH2"]["g"]
col, sc = shared_scale(M, AR)
views.append({"id": "aryl", "kind": "3d", "tab": "Figure 24.5", "sub": "aniline vs methylamine", "mols": AR, "colors": col, "scale": sc, "title": "Aniline's lone pair is shared with the ring",
              "text": (f"Aniline and methylamine on one color scale. Methylamine's lone pair is a concentrated red cap ({kj(ar['MeNH2']['pot'])} at the lone pair); aniline's is weaker ({kj(ar['aniline']['pot'])}): the lone pair has spread into the π system. "
                       + f"The geometry shows it as well. Aniline's nitrogen is flatter (angles summing to {ar['aniline']['sum']:.0f}°, against {ar['MeNH2']['sum']:.0f}° in methylamine), and its C–N bond is shorter ({ar['aniline']['cn'] * 100:.0f} pm against {ar['MeNH2']['cn'] * 100:.0f} pm), partly double from the resonance forms that put the lone pair on the ring. "
                       + f"In the anilinium ion the lone pair is gone, and the C–N bond lengthens to {ar['anilineH']['cn'] * 100:.0f} pm, by {(ar['anilineH']['cn'] - ar['aniline']['cn']) * 100:.0f} pm, against {(ar['MeNH3']['cn'] - ar['MeNH2']['cn']) * 100:.0f} pm when methylamine is protonated: the extra lengthening is the resonance stabilization lost on protonation. "
                       + f"That is Figure 24.5 in numbers. Adding a proton to aniline is {kj(dd).lstrip('+')} less favorable than adding one to methylamine (in water), the computed counterpart of the measured difference of {10.64 - 4.63:.2f} pK<sub>a</sub> units ({(10.64 - 4.63) * RT10:.0f} kJ/mol). In water the calculation overstates the gap, as the slope of the Table 24.1 plot also shows (in the gas phase it gives {kj(ddg).lstrip('+')}), but it gets the direction, consistent with the textbook's resonance explanation."),
              "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries; lone-pair potential as in the amine-vs-amide view",
                        "head": ["", "Potential at the N lone pair", "IAO charge on N", "Sum of angles at N", "C–N bond"],
                        "rows": [[nm(k), kj(ar[k]["pot"]), sgn(ar[k]["q"]), f"{ar[k]['sum']:.1f}°", f"{ar[k]['cn'] * 100:.0f} pm"] for k in AR]
                                + [[nm(k), "—", sgn(ar[k]["q"]), "—", f"{ar[k]['cn'] * 100:.0f} pm"] for k in ("anilineH", "MeNH3")]}})
for k in AR: NAMES[k] = nm(k)
mols["aryl"] = {k: mol_entry(M[k], NAMES[k]) for k in AR}

T242 = [("pNH2", "pNH2H", "–NH₂", 6.15), ("pOMe", "pOMeH", "–OCH₃", 5.34), ("pMe", "pMeH", "–CH₃", 5.08), ("aniline", "anilineH", "–H", 4.63),
        ("pCl", "pClH", "–Cl", 3.98), ("pCN", "pCNH", "–CN", 1.74), ("pNO2", "pNO2H", "–NO₂", 1.00)]
T242 = [t for t in T242 if t[0] in M and t[1] in M]
A2 = {}
for b, h, y, p in T242:
    A2[b] = {"y": y, "pKa": p, "w": (E(h) - E(b)) * HART, "g": (E(h, False) - E(b, False)) * HART}
for k, v in A2.items(): v["dw"], v["dg"] = v["w"] - A2["aniline"]["w"], v["g"] - A2["aniline"]["g"]
k2 = list(A2); x2 = np.array([A2[k]["pKa"] for k in k2]); y2 = np.array([A2[k]["dw"] for k in k2])
s2, i2 = np.polyfit(x2, y2, 1); r22 = 1 - ((y2 - (i2 + s2 * x2)) ** 2).sum() / ((y2 - y2.mean()) ** 2).sum()
calc_order = [A2[k]["y"] for k in sorted(k2, key=lambda k: A2[k]["dw"])]; book_order = [A2[k]["y"] for k in sorted(k2, key=lambda k: -A2[k]["pKa"])]
print("anilines fit", round(s2, 2), "R2", round(r22, 3), "calc", calc_order, "book", book_order)
def apts(key):
    return [{"x": A2[k]["pKa"], "y": A2[k][key], "label": "Y = " + A2[k]["y"], "color": C_A if A2[k]["pKa"] > 4.63 else C_D if k == "aniline" else C_B, "dx": 9, "dy": 4, "anchor": "start",
             "title": f"p-Y-aniline, Y = {A2[k]['y']}: pKa {A2[k]['pKa']}, computed {kj(A2[k][key])} relative to aniline"} for k in k2]
leg2 = [("activating Y (Table 24.2)", C_A, 0), ("aniline itself", C_D, 0), ("deactivating Y", C_B, 0)]
XL2 = "measured pK<tspan baseline-shift='sub' font-size='9'>a</tspan> of the p-Y-anilinium ion (Table 24.2) → stronger base"
svg_aw = scatter(apts("dw"), XL2, "ΔE to add H⁺, kJ/mol, relative to aniline (in water)", (0, 7), rng([A2[k]["dw"] for k in k2], pad=5, step=10),
                 line=[[0, i2], [7, i2 + 7 * s2], f"least-squares line, R² = {r22:.2f}"], legend=leg2, xstep=1, ystep=10)
svg_ag = scatter(apts("dg"), XL2, "ΔE to add H⁺, kJ/mol, relative to aniline (gas phase)", (0, 7), rng([A2[k]["dg"] for k in k2], pad=5, step=20), legend=leg2, xstep=1, ystep=20)
same = calc_order == book_order
rows245 = [("methylamine + H⁺", B["MeNH2"]["dw"], C_A, kj(B["MeNH2"]["dw"])), ("aniline + H⁺", B["aniline"]["dw"], C_B, kj(B["aniline"]["dw"]))]
svg245 = hbars(rows245, "ΔE to add H⁺ in water, kJ/mol, relative to ammonia", rng([r[1] for r in rows245] + [0], pad=10, step=20), xstep=20, L=170, rowh=46)
views.append({"id": "anilines", "kind": "plot", "tab": "Table 24.2", "sub": "substituted anilines", "title": "Substituents and arylamine basicity",
              "text": (f"Table 24.2, computed. The energy of protonating each p-substituted aniline in water, relative to aniline itself, against the measured pK<sub>a</sub>. "
                       + ("The computed order matches the table exactly: " if same else "The computed order, from most to least eager to take a proton: ")
                       + ", ".join(calc_order) + ". "
                       + f"Electron-donating groups push electron density toward the nitrogen and make protonation easier; electron-withdrawing groups pull it away. "
                       + f"p-Nitroaniline is the extreme: its protonation is {kj(A2['pNO2']['dw']).lstrip('+')} less favorable than aniline's, because the nitro group draws the lone pair into the ring even more strongly (an extra resonance form puts it on the nitro oxygens). "
                       + f"The line's slope is {abs(s2):.1f} kJ/mol per pK<sub>a</sub> unit (R² = {r22:.2f}), against {RT10:.1f} kJ/mol for a perfect model. p-Bromoaniline (pK<sub>a</sub> 3.86) is left out: the basis set used here has no bromine."),
              "table": {"caption": "ΔE = E(anilinium) − E(aniline), relative to aniline itself; electronic energies, B3LYP/6-31+G* at B3LYP/6-31G* geometries",
                        "head": ["Y", "pKa (Table 24.2)", "ΔE in water", "ΔE gas phase"],
                        "rows": [[A2[k]["y"], pk(A2[k]["pKa"]), kj(A2[k]["dw"]), kj(A2[k]["dg"])] for k in k2]},
              "variants": [{"label": "Table 24.2", "svg": svg_aw}, {"label": "Gas phase", "svg": svg_ag, "text": "The same comparison without solvent. " + ("The order is the same." if [A2[k]["y"] for k in sorted(k2, key=lambda k: A2[k]["dg"])] == calc_order else "The order shifts in places; the substituent effects are larger without water to screen the charges.")},
                           {"label": "Figure 24.5", "svg": svg245, "text": f"Figure 24.5 as two bars: protonating aniline is {kj(dd).lstrip('+')} less favorable than protonating methylamine in water. The measured pK<sub>a</sub> values, 4.63 and 10.64, differ by {10.64 - 4.63:.2f} units, which is {(10.64 - 4.63) * RT10:.0f} kJ/mol of free energy."}]})

# ---------------------------------------------------------------- Section 24.9: heterocycles
HET = [k for k in ("pyrrole", "imidazole", "pyridine", "pyrimidine") if k in M]
het = {}
for k in HET:
    d = M[k]; out = []
    for n in nitrogens(d):
        hasH = any(d["atoms"][j]["el"] == "H" for j in nbrs(d, n))
        x = X(d); u = sum((x[j] - x[n]) / np.linalg.norm(x[j] - x[n]) for j in nbrs(d, n) if d["atoms"][j]["el"] != "H"); u = -u / np.linalg.norm(u)
        pot = float(d["_e"][np.linalg.norm(d["_v"] - (x[n] + 1.6 * u), axis=1) < 1.9].mean()) * HART
        out.append({"nh": hasH, "pot": pot, "q": d["iao_charges"][n]})
    het[k] = out
print("hetero", {k: [(o["nh"], round(o["pot"]), round(o["q"], 2)) for o in v] for k, v in het.items()})
col, sc = shared_scale(M, HET)
for k in HET: NAMES[k] = nm(k)
def nd(k, nh): return [o for o in het[k] if o["nh"] == nh]
views.append({"id": "hetero", "kind": "3d", "tab": "Section 24.9", "sub": "which N is basic?", "mols": HET, "colors": col, "scale": sc, "title": "Pyrrole-like and pyridine-like nitrogens",
              "text": ("Four aromatic heterocycles on one color scale. Look just outside each nitrogen, in the plane of the ring. "
                       + f"A pyridine-like nitrogen keeps its lone pair in an sp² orbital in that plane, outside the π system, and the potential there is strongly negative: {kj(nd('pyridine', False)[0]['pot'])} in pyridine and {kj(nd('imidazole', False)[0]['pot'])} at imidazole's basic nitrogen. "
                       + f"A pyrrole-like N–H nitrogen has given its lone pair to the aromatic sextet; its lone pair is in the p orbital, above and below the ring, not in the plane, where the potential beyond its hydrogen is positive ({kj(nd('pyrrole', True)[0]['pot'])} in pyrrole). There is no in-plane lone pair for a proton to take. "
                       + f"Pyrimidine's nitrogens ({kj(nd('pyrimidine', False)[0]['pot'])}) are less negative than pyridine's: each nitrogen pulls electron density from the other, the inductive effect that lowers its pK<sub>a</sub> to 1.3 (the IAO charges on the two nitrogens don't show this; the potential, what a proton meets, does). "
                       + "The red over pyrrole's ring faces is the other half of the story: the nitrogen's lone pair makes pyrrole's carbons electron-rich, and so very reactive toward electrophiles."),
              "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries. In-plane potential: mean surface potential within 1.9 Å of the point 1.6 Å out from N, along the bisector of its two ring bonds.",
                        "head": ["Molecule", "Nitrogen", "In-plane potential beyond N", "IAO charge on N", "pKa (Table 24.1)"],
                        "rows": [[nm(k), "N–H (pyrrole-like)" if o["nh"] else "pyridine-like", kj(o["pot"]), sgn(o["q"]), {"pyrrole": "0.4", "imidazole": "6.95", "pyridine": "5.25", "pyrimidine": "1.3"}[k]] for k in HET for o in het[k]]}})
mols["hetero"] = {k: mol_entry(M[k], NAMES[k]) for k in HET}

PYR = [(k, l) for k, l in (("pyrroleC2H", "H⁺ at C2"), ("pyrroleC3H", "H⁺ at C3"), ("pyrroleNH", "H⁺ at N")) if k in M]
PYD = [(k, l) for k, l in (("pyC2", "H⁺ at C2"), ("pyC3", "H⁺ at C3"), ("pyC4", "H⁺ at C4")) if k in M]
pr = {k: (E(k) - min(E(kk) for kk, _ in PYR)) * HART for k, _ in PYR}
pd = {k: (E(k) - min(E(kk) for kk, _ in PYD)) * HART for k, _ in PYD}
print("pyrrole sigma", {k: round(v, 1) for k, v in pr.items()}, "pyridine sigma", {k: round(v, 1) for k, v in pd.items()})
svg_pr = hbars([(l, pr[k], C_A if pr[k] < 1 else C_B, kj(pr[k]) if pr[k] >= 0.5 else "0 (most stable)") for k, l in PYR], "energy relative to the most stable, in water, kJ/mol", (0, np.ceil((max(pr.values()) + 40) / 20) * 20), xstep=20, L=150, rowh=42)
svg_pd = hbars([(l, pd[k], C_A if pd[k] < 1 else C_B, kj(pd[k]) if pd[k] >= 0.5 else "0 (most stable)") for k, l in PYD], "energy relative to the most stable, in water, kJ/mol", (0, np.ceil((max(pd.values()) + 40) / 20) * 20), xstep=20, L=150, rowh=42)
best_pyd = min(pd, key=pd.get)
views.append({"id": "eas", "kind": "plot", "tab": "Figure 24.8", "sub": "where electrophiles attack", "title": "Where do pyrrole and pyridine take an electrophile?",
              "text": ("A proton is the simplest electrophile. Adding H⁺ to each position gives the σ complex, the cationic intermediate of electrophilic substitution, and the more stable intermediate marks the favored position. "
                       + f"For pyrrole, H⁺ at C3 gives an intermediate {kj(pr['pyrroleC3H']).lstrip('+')} less stable than H⁺ at C2, as Figure 24.8 predicts from resonance: three forms for C2 attack, two for C3. "
                       + f"Adding H⁺ to the nitrogen is worse still ({kj(pr['pyrroleNH']).lstrip('+')}), because the positive charge then sits on nitrogen with no resonance to share it (every protonated form loses the aromatic sextet, but protonation on carbon gives a resonance-stabilized iminium ion). That is also why pyrrole is so weakly basic: when it does take a proton, it takes it on carbon, at C2."),
              "table": {"caption": "Electronic energies in water (IEF-PCM), B3LYP/6-31+G* at B3LYP/6-31G* geometries; each set relative to its most stable member",
                        "head": ["Ring", "Where H⁺ adds", "Relative energy"],
                        "rows": [["pyrrole", l, kj(pr[k])] for k, l in PYR] + [["pyridine (N not protonated)", l, kj(pd[k])] for k, l in PYD]},
              "variants": [{"label": "Pyrrole", "svg": svg_pr},
                           {"label": "Pyridine", "svg": svg_pd,
                            "text": (f"For pyridine (nitrogen not protonated), the most stable σ complex is the one from attack at {dict(PYD)[best_pyd].replace('H⁺ at ', '')}"
                                     + (f": {kj(pd['pyC2']).lstrip('+')} below attack at C2 and {kj(pd['pyC4']).lstrip('+')} below attack at C4. " if best_pyd == "pyC3" else ". ")
                                     + ("The textbook's text gives no reason for the position. The usual one: attack at C2 or C4 gives an intermediate with one resonance form that puts the positive charge on the electronegative, electron-poor nitrogen, which has only six electrons there; attack at C3 never does. " if best_pyd == "pyC3" else "")
                                     + "The whole ring is still deactivated: the electronegative nitrogen withdraws electron density inductively, and in real conditions the basic nitrogen is also protonated or complexed, putting a positive charge on the ring, so bromination needs 300 °C.")}]})

# ---------------------------------------------------------------- Section 24.7: Hofmann vs Zaitsev
if "1-pentene" in M and "E2-pentene" in M:
    dz = (E("1-pentene", False) - E("E2-pentene", False)) * HART
    print("hofmann 1-pentene vs E-2-pentene", round(dz, 1))
    svgH = hbars([("(E)-2-pentene (Zaitsev)", 0.0, C_A, "0"), ("1-pentene (Hofmann, major)", dz, C_B, kj(dz))], "energy relative to (E)-2-pentene, gas phase, kJ/mol", (0, np.ceil((dz + 15) / 5) * 5), xstep=5, L=200, rowh=44)
    views.append({"id": "hofmann", "kind": "plot", "tab": "Section 24.7", "sub": "Hofmann vs Zaitsev", "title": "The Hofmann product is the less stable alkene",
                  "text": (f"Two of the alkenes that (1-methylbutyl)trimethylammonium hydroxide could give ((Z)-2-pentene is the third). 1-Pentene, the major Hofmann product, is {kj(dz).lstrip('+')} less stable than (E)-2-pentene, the product Zaitsev's rule would predict. "
                           + "So the Hofmann elimination does not give the more stable alkene: the product is decided at the E2 transition state, not by the stability of the product. "
                           + "The textbook's explanation, probably steric: the bulky trimethylammonium leaving group crowds the inner β hydrogens, and hydroxide removes a proton from the most accessible position, the CH₃ at the end of the chain. No transition state was computed here to test that."),
                  "table": {"caption": "B3LYP/6-31+G* electronic energies at B3LYP/6-31G* geometries, gas phase", "head": ["Alkene", "Energy relative to (E)-2-pentene"], "rows": [["(E)-2-pentene", kj(0)], ["1-pentene", kj(dz)]]},
                  "variants": [{"label": "Gas phase", "svg": svgH}]})

order = ["inversion", "lonepair", "basicity", "aryl", "anilines", "hofmann", "hetero", "eas"]
views = sorted(views, key=lambda v: order.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Each molecule was built from SMILES with RDKit (the lowest of 12 MMFF conformers) and optimized at B3LYP/6-31G* in PySCF (density fitting; geomeTRIC) in the gas phase. At each geometry, B3LYP/6-31+G* gave the gas-phase energy, the energy in water (IEF-PCM, ε = 78.4), "
       "intrinsic atomic orbital (IAO) partial charges and, where shown, the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface.</p>"
       "<p>Inversion transition states: the same amine optimized with the dihedral angle between its nitrogen and three neighbors held at 180° (geomeTRIC constraint), which holds the nitrogen planar. Protonation energies are ΔE = E(BH⁺) − E(B), electronic energies with no zero-point, thermal or entropy terms; "
       "they are shown relative to ammonia (Table 24.1) or aniline (Table 24.2), so the energy of the bare proton cancels. The σ complexes add H⁺ to one ring position; pyridine's keep the nitrogen unprotonated. p-Bromoaniline is left out because the 6-31+G* basis set in PySCF has no bromine.</p>")
index = {"title": "Amines and heterocycles, computed", "where": "Live figure for Sections 24.2–24.4, 24.7 and 24.9",
         "caption": "<b>Live figure.</b> How an amine inverts, where nitrogen's lone pair is in amines, amides, aniline and aromatic heterocycles, how well each base holds a proton, and where pyrrole and pyridine take an electrophile.",
         "credit": "An original companion figure for Chapter 24 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
records(M, os.path.join(HERE, "amine24_records"))
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Amines and Heterocycles")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"][:2000])
for v in views:
    for vv in v.get("variants", [])[1:]: print("  var", v["id"], vv["label"], "|", vv.get("text", "")[:900])
