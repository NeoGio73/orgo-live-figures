"""Package the Chapter 1 live figure (BOND1_OUT/*.json from compute.py). Writes ../data/index.js, ../data/<view>.js and figure.template.html.

Views: "bonds" (Table 1.2 recomputed: bond lengths and bond dissociation energies), "hybrids" (intrinsic bond orbitals of
methane, ethane, ethylene and acetylene), "mo" (H2 sigma/sigma* and ethylene pi/pi*), "hetero" (Section 1.10 molecules:
bond angles and charge maps).
Run: BOND1_OUT=dir python3 export.py
"""
import json, os, sys
from itertools import combinations
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("BOND1_OUT", os.path.join(HERE, "bond1_data"))
M = load_dir(IN)
SP = {k[3:]: json.load(open(os.path.join(IN, k + ".json"))) for k in [f[:-5] for f in os.listdir(IN) if f.startswith("sp_")]}
views, mols = [], {}
PHASE = 0.5
SCALE_MO = {"neg": "one phase (−)", "pos": "the other phase (+)",
            "note": "Orbital lobes: blue and red are the two algebraic signs (phases) of the wave function; which one is called + is arbitrary, only whether two lobes match matters."}
def m(x): return f"{x}".replace("-", "−")

def X(d): return np.array([a["xyz"] for a in d["atoms"]])
RCOV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "P": 1.07, "S": 1.05}
def near(d, i):
    P = X(d); e = [a["el"] for a in d["atoms"]]
    return [j for j in range(len(P)) if j != i and np.linalg.norm(P[j] - P[i]) < 1.25 * (RCOV[e[i]] + RCOV[e[j]])]
def ang(d, a, b, c):
    P = X(d); u, v = P[a] - P[b], P[c] - P[b]; return float(np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v))))
def dist(d, a, b): P = X(d); return float(np.linalg.norm(P[a] - P[b]) * 100)   # pm
def angles_at(d, center, e1, e2):
    """mean angle e1-center-e2 over all neighbor pairs of those elements"""
    nb = near(d, center); out = []
    for a, b in combinations(nb, 2):
        ea, eb = d["atoms"][a]["el"], d["atoms"][b]["el"]
        if {ea, eb} == {e1, e2} or (ea == eb == e1 == e2): out.append(ang(d, a, center, b))
    return out
def elidx(d, el): return [i for i, a in enumerate(d["atoms"]) if a["el"] == el]

# ---------------------------------------------------------------- Table 1.2: lengths and strengths
BDE = [("CH4", "C–H", ["CH3", "H"], 439, "methane"), ("C2H6", "C–C", ["CH3", "CH3"], 377, "ethane"), ("C2H6", "C–H", ["C2H5", "H"], 421, "ethane"),
       ("C2H4", "C=C", ["CH2", "CH2"], 728, "ethylene"), ("C2H4", "C–H", ["C2H3", "H"], 464, "ethylene"), ("C2H2", "C≡C", ["CH", "CH"], 965, "acetylene"),
       ("C2H2", "C–H", ["C2H", "H"], 558, "acetylene")]
LEN = {("CH4", "C–H"): 109, ("C2H6", "C–C"): 153, ("C2H6", "C–H"): 109, ("C2H4", "C=C"): 134, ("C2H4", "C–H"): 109, ("C2H2", "C≡C"): 120, ("C2H2", "C–H"): 106}
COL = {"methane": "#4c78a8", "ethane": "#54a24b", "ethylene": "#e45756", "acetylene": "#b279a2"}
have = all(k in SP for b in BDE for k in [b[0]] + b[2])
KT = 298.15 * 8.314462618e-3   # kJ/mol
def h298(d):
    """enthalpy above the electronic energy at 298.15 K, kJ/mol: scaled zero-point energy, vibrational heat content
    (harmonic, frequencies scaled by 0.9806), translation 3/2 RT, rotation (RT linear, 3/2 RT nonlinear) and pV = RT"""
    n = len(d["atoms"]); w = np.array([x for x in d["freqs_cm"] if x > 1]) * 0.9806
    th = w * 1.239841984e-4 * 96.48533212 / KT   # h nu / kT
    vib = float(np.sum(w * 1.239841984e-4 * 96.48533212 / np.expm1(th))) if len(w) else 0.0
    rot = 0.0 if n == 1 else (1.0 if len(d["freqs_cm"]) == 3 * n - 5 else 1.5) * KT
    return d["zpe_hartree"] * HART + vib + 1.5 * KT + rot + KT
if have:
    assert len(SP["C2H"]["freqs_cm"]) == 4 and len(SP["C2H2"]["freqs_cm"]) == 7 and len(SP["CH"]["freqs_cm"]) == 1
    CC = all("ccsdt_hartree" in SP[k] for k in SP)
    def DH(mol, frags, key):
        return (sum(SP[f][key] for f in frags) - SP[mol][key]) * HART + sum(h298(SP[f]) for f in frags) - h298(SP[mol])
    def blen(mol, b):
        d = SP[mol]; C = elidx(d, "C")
        if b == "C–H": return np.mean([dist(d, c, h) for c in C for h in elidx(d, "H") if dist(d, c, h) < 125])
        return dist(d, C[0], C[1])
    R = [dict(mol=a, bond=b, name=n, D=DH(a, fr, "ccsdt_hartree") if CC else None, Db=DH(a, fr, "energy_hartree"), Dt=t, L=blen(a, b), Lt=LEN[(a, b)]) for a, b, fr, t, n in BDE]
    best = "D" if CC else "Db"
    dev = [r[best] - r["Dt"] for r in R]; devb = [r["Db"] - r["Dt"] for r in R]
    pts = []
    for r in R:
        lab = f"{r['bond']} ({r['name']})"
        dy, dx, anc = {"C–H (ethane)": (4, -14, "end"), "C–C (ethane)": (4, -14, "end"), "C≡C (acetylene)": (4, -14, "end"), "C–H (methane)": (16, 12, "start")}.get(lab, (-10, 10, "start"))
        if CC: pts.append({"x": r["Dt"], "y": r["D"], "label": lab, "color": COL[r["name"]], "dx": dx, "dy": dy, "anchor": anc,
                           "title": f"{r['name']} {r['bond']}: textbook {r['Dt']}, CCSD(T) {r0(r['D'])}, B3LYP {r0(r['Db'])} kJ/mol"})
        pts.append({"x": r["Dt"], "y": r["Db"], "label": "" if CC else lab, "color": COL[r["name"]], "open": True, "dx": dx, "dy": dy, "anchor": anc,
                    "title": f"{r['name']} {r['bond']}: textbook {r['Dt']}, B3LYP {r0(r['Db'])} kJ/mol"})
    leg = [["CCSD(T)", "#666", False], ["B3LYP", "#666", True]] if CC else None
    svgD = scatter(pts, "textbook bond strength (Table 1.2), kJ/mol", "computed bond strength, kJ/mol", (300, 1000), (300, 1000), line=[[300, 300], [1000, 1000], "computed = textbook"], legend=leg, xstep=100, ystep=100, signed=False)
    ptsL = [{"x": r["Lt"], "y": r["L"], "label": f"{r['bond']} ({r['name']})", "color": COL[r["name"]], "dx": 10, "dy": -9,
             "title": f"{r['name']} {r['bond']}: textbook {r['Lt']}, computed {r['L']:.1f} pm"} for r in R if r["bond"] != "C–H" or r["mol"] in ("CH4", "C2H2")]
    svgL = scatter(ptsL, "textbook bond length (Table 1.2), pm", "computed bond length, pm", (100, 160), (100, 160), line=[[100, 100], [160, 160], "computed = textbook"], xstep=10, ystep=10, signed=False)
    rows = [[f"{r['name']}, {r['bond']}", f"{r['L']:.1f} pm", f"{r['Lt']} pm"] + ([f"{r0(r['D'])} kJ/mol"] if CC else []) + [f"{r0(r['Db'])} kJ/mol", f"{r['Dt']} kJ/mol"] for r in R]
    g = {(r["mol"], r["bond"]): r for r in R}
    cc = [g[("C2H6", "C–C")], g[("C2H4", "C=C")], g[("C2H2", "C≡C")]]
    ch = [g[("C2H6", "C–H")], g[("CH4", "C–H")], g[("C2H4", "C–H")], g[("C2H2", "C–H")]]
    order_ok = cc[0][best] < cc[1][best] < cc[2][best] and ch[0][best] < ch[1][best] < ch[2][best] < ch[3][best]
    ratio = cc[1][best] / cc[0][best]
    txt = (f"Table 1.2, computed: the bond lengths and bond strengths of methane, ethane, ethylene and acetylene, calculated from scratch. "
           f"A bond's strength is the energy needed to pull the molecule apart into the two pieces that bond leaves (gas phase, 25 °C), computed here two ways: by CCSD(T), a high-level wave-function method (filled circles), and by the much cheaper B3LYP (open circles). "
           f"CCSD(T) gives {r0(cc[0][best])}, {r0(cc[1][best])} and {r0(cc[2][best])} kJ/mol for the C–C, C=C and C≡C bonds against the textbook's 377, 728 and 965 kJ/mol, with lengths {cc[0]['L']:.1f}, {cc[1]['L']:.1f} and {cc[2]['L']:.1f} pm against 153, 134 and 120 pm. "
           + (f"By CCSD(T) the double bond is {ratio:.2f} times as strong as the single bond (B3LYP: {cc[1]['Db'] / cc[0]['Db']:.2f}; textbook 1.93). The textbook explains 'less than twice' by the sideways π overlap being weaker than the head-on σ overlap; this calculation doesn't test that, since the two bonds break into different pieces (two CH₂ against two CH₃). " if ratio < 2 else
              f"The double bond comes out {ratio:.2f} times as strong as the single bond (textbook 1.93). ")
           + f"The C–H bonds {'follow the same order as Table 1.2' if order_ok else 'come out'}: ethane {r0(ch[0][best])}, methane {r0(ch[1][best])}, ethylene {r0(ch[2][best])} and acetylene {r0(ch[3][best])} kJ/mol, "
           f"strongest and shortest ({ch[3]['L']:.1f} pm), where, in the textbook's explanation, the carbon's hybrid has the most s character. "
           f"Both methods land within {max(abs(r[k] - r['Dt']) / r['Dt'] for r in R for k in (best, 'Db')) * 100:.1f}% of every textbook value (CCSD(T) within {r0(max(abs(x) for x in dev))} kJ/mol, B3LYP within {r0(max(abs(x) for x in devb))} kJ/mol), and both come out a little low; points on the dashed line would agree exactly. "
           f"CCSD(T)'s shortfall grows from the single to the triple bond ({r0(cc[0]['Dt'] - cc[0][best])}, {r0(cc[1]['Dt'] - cc[1][best])} and {r0(cc[2]['Dt'] - cc[2][best])} kJ/mol), probably mostly because the cc-pVTZ basis set typically underbinds multiple bonds; no larger basis set was tried, and the frozen core and B3LYP geometries play a part too.")
    views.append({"id": "bonds", "kind": "plot", "tab": "Table 1.2", "sub": "bond lengths and strengths", "title": "Table 1.2, recomputed", "text": txt,
                  "variants": [{"label": "Bond strength", "svg": svgD}, {"label": "Bond length", "svg": svgL}],
                  "table": {"caption": "Bond strengths are bond dissociation enthalpies at 298 K in the gas phase: electronic energies (CCSD(T)/cc-pVTZ, frozen core, or B3LYP/def2-TZVP) at B3LYP/6-31G* geometries, plus zero-point and thermal energies from B3LYP/6-31G* harmonic frequencies (scaled by 0.9806). The pieces are relaxed (CH₂ triplet, CH doublet); C₂H was kept linear, where B3LYP/6-31G* finds its bend imaginary (197i cm⁻¹, a saddle point), so its bend's zero-point and thermal energy (about 6 kJ/mol) is left out, and acetylene's C–H strength comes out about that much too low. C–H lengths are averages. Textbook: Table 1.2 and Sections 1.6–1.9.",
                            "head": ["Bond", "Length, computed", "Textbook"] + (["Strength, CCSD(T)"] if CC else []) + ["B3LYP", "Textbook"], "rows": rows}})

# ---------------------------------------------------------------- orbitals
def orb(d, name):
    e = np.sign(d["_e"]).astype(np.float32) * PHASE
    return mol_entry({**d, "_e": e, "charge": 0}, name)
IBO = [("ibo_CH4_CH", "methane: a C–H σ bond (sp³–1s)"), ("ibo_C2H6_CC", "ethane: the C–C σ bond (sp³–sp³)"),
       ("ibo_C2H4_sigma", "ethylene: the C=C σ bond (sp²–sp²)"), ("ibo_C2H4_pi", "ethylene: the C=C π bond (p–p)"),
       ("ibo_C2H2_sigma", "acetylene: the C≡C σ bond (sp–sp)"), ("ibo_C2H2_pi1", "acetylene: one of the two π bonds (p–p)")]
if all(k in M for k, _ in IBO):
    keys = [k for k, _ in IBO]
    s = {k: 100 * M[k]["s_share"] for k in keys}
    def hyb(p):
        if p < 3: return "p (no s)"
        n = (100 - p) / p; return f"sp<sup>{n:.1f}</sup>"
    IDEAL = {"ibo_CH4_CH": "sp³, 25%", "ibo_C2H6_CC": "sp³, 25%", "ibo_C2H4_sigma": "sp², 33%", "ibo_C2H4_pi": "p, 0%", "ibo_C2H2_sigma": "sp, 50%", "ibo_C2H2_pi1": "p, 0%"}
    rows = [[n.split(":")[0], n.split(": ")[1].split(" (")[0], f"{s[k]:.0f}%", hyb(s[k]), IDEAL[k]] for k, n in IBO]
    txt = (f"Sections 1.6–1.9, computed: the bond orbitals of methane, ethane, ethylene and acetylene, found by localizing each molecule's computed electron density into two-electron bonds (intrinsic bond orbitals), with no hybridization assumed. "
           f"They come out looking like the textbook's: one fat lobe pointing along each σ bond, and π orbitals with two lobes above and below the bond axis and a node in the plane between them (ethylene's π lobes sit above and below the molecular plane). "
           f"Their s character on carbon follows the hybridization: the C–C σ bonds are {s['ibo_C2H6_CC']:.0f}% s in ethane, {s['ibo_C2H4_sigma']:.0f}% in ethylene and {s['ibo_C2H2_sigma']:.0f}% in acetylene, close to the ideal 25%, 33% and 50% of sp³, sp² and sp (methane's C–H bond: {s['ibo_CH4_CH']:.0f}%), "
           f"and the π bonds have none ({s['ibo_C2H4_pi']:.0f}% in both): pure p. "
           f"Turn ethylene to look along the C=C axis: the σ bond fills the axis, the π bond leaves it empty. Acetylene's second π bond, not shown, is the same shape turned 90°.")
    views.append({"id": "hybrids", "kind": "3d", "tab": "Sections 1.6–1.9", "sub": "hybrid bond orbitals", "mols": keys, "colors": {k: [0.0, PHASE] for k in keys},
                  "scale": SCALE_MO, "mapLabel": "Show the orbital lobes", "title": "Hybrid orbitals, computed", "text": txt,
                  "table": {"caption": "Intrinsic bond orbitals (Knizia 2013) from B3LYP/6-31G* at B3LYP/6-31G* geometries, isosurfaces at ±0.06 bohr<sup>−3/2</sup>. s character: the 2s share of the orbital's population on carbon, from intrinsic atomic orbitals; sp<sup>n</sup> with n = (p share)/(s share). A population share need not equal the ideal hybrid exactly: methane's C–H comes out sp<sup>3.3</sup> though methane is sp³ by symmetry. The 3D views draw every bond as one stick, whatever its order.",
                            "head": ["Molecule", "Bond orbital", "s character on carbon", "Computed hybrid", "Ideal"], "rows": rows}})
    SHORT = {"ibo_CH4_CH": "methane C–H σ", "ibo_C2H6_CC": "ethane C–C σ", "ibo_C2H4_sigma": "ethylene C=C σ", "ibo_C2H4_pi": "ethylene C=C π", "ibo_C2H2_sigma": "acetylene C≡C σ", "ibo_C2H2_pi1": "acetylene C≡C π"}
    mols["hybrids"] = {k: orb(M[k], SHORT[k]) for k, n in IBO}

MO = [("mo_H2_sigma", "H₂: σ bonding MO"), ("mo_H2_sigmastar", "H₂: σ* antibonding MO"), ("mo_C2H4_pi", "ethylene: π bonding MO"), ("mo_C2H4_pistar", "ethylene: π* antibonding MO")]
if all(k in M for k, _ in MO):
    keys = [k for k, _ in MO]
    E = {k: M[k]["eV"] for k in keys}
    ev = lambda x: f"{x:.2f} eV".replace("-", "−")
    rows = [[n, ev(E[k]), "2 electrons" if M[k]["occ"] > 1 else "empty", "1" if "star" in k else "0"] for k, n in MO]
    txt = (f"Section 1.11, computed: the molecular orbitals of H₂ and the π molecular orbitals of ethylene (B3LYP/6-31G*), red and blue marking the two signs of the wave function. "
           f"Adding the two hydrogen 1s orbitals with the same sign gives the egg-shaped σ bonding MO, its electrons concentrated between the nuclei, at {ev(E['mo_H2_sigma'])}; subtracting them gives the σ* antibonding MO, {ev(E['mo_H2_sigmastar'])}, "
           f"with a node, a plane of zero density, between the nuclei. The two electrons go into the bonding MO. "
           f"Ethylene's two p orbitals combine the same way, sideways: the π bonding MO ({ev(E['mo_C2H4_pi'])}, filled) has lobes of one sign spanning both carbons above the plane and the other sign below, and the π* antibonding MO ({ev(E['mo_C2H4_pistar'])}, empty) changes sign between the carbons. "
           f"The π MO is the same shape as the localized π bond in Sections 1.6–1.9: in a molecule with only one π bond, the two pictures agree.")
    views.append({"id": "mo", "kind": "3d", "tab": "Section 1.11", "sub": "molecular orbitals", "mols": keys, "colors": {k: [0.0, PHASE] for k in keys},
                  "scale": SCALE_MO, "mapLabel": "Show the orbital lobes", "title": "Bonding and antibonding molecular orbitals", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* Kohn–Sham orbital energies (an empty orbital's energy is only a rough guide) at B3LYP/6-31G* geometries; isosurfaces at ±0.06 bohr<sup>−3/2</sup>.",
                            "head": ["Orbital", "Energy", "Ground state", "Nodes between the nuclei"], "rows": rows}})
    mols["mo"] = {k: orb(M[k], n.replace(":", "").replace(" bonding MO", "").replace(" antibonding MO", "")) for k, n in MO}

# ---------------------------------------------------------------- Section 1.10
HET = [("NH3", "ammonia"), ("H2O", "water"), ("methylamine", "methylamine"), ("methanol", "methanol"),
       ("methanethiol", "methanethiol"), ("dimethylsulfide", "dimethyl sulfide"), ("methylphosphate", "methyl phosphate")]
if all(k in M for k, _ in HET):
    def one(d, center_el, a, b):
        c = elidx(d, center_el)[0]; v = angles_at(d, c, a, b); return float(np.mean(v)), float(np.min(v)), float(np.max(v))
    A = {"NH3": one(M["NH3"], "N", "H", "H"), "H2O": one(M["H2O"], "O", "H", "H"),
         "MA_HNH": one(M["methylamine"], "N", "H", "H"), "MA_CNH": one(M["methylamine"], "N", "C", "H"),
         "MeOH": one(M["methanol"], "O", "C", "H"), "MeSH": one(M["methanethiol"], "S", "C", "H"), "DMS": one(M["dimethylsulfide"], "S", "C", "C"),
         "OPO": one(M["methylphosphate"], "P", "O", "O")}
    f1 = lambda x: f"{x:.1f}°"
    mp = M["methylphosphate"]; Pi = elidx(mp, "P")[0]; Os = [j for j in near(mp, Pi) if mp["atoms"][j]["el"] == "O"]
    ester = [j for j in Os if any(mp["atoms"][k]["el"] == "C" for k in near(mp, j))]; assert len(ester) == 1
    tt = [ang(mp, a, Pi, b) for a, b in combinations([o for o in Os if o not in ester], 2)]; te = [ang(mp, ester[0], Pi, o) for o in Os if o not in ester]
    PO = {"tt": (min(tt), max(tt)), "te": (min(te), max(te))}
    rows = [["ammonia", "H–N–H", f1(A["NH3"][0]), "—"], ["water", "H–O–H", f1(A["H2O"][0]), "—"],
            ["methylamine", "H–N–H", f1(A["MA_HNH"][0]), "107.1°"], ["methylamine", "C–N–H", f1(A["MA_CNH"][0]), "110.3°"],
            ["methanol", "C–O–H", f1(A["MeOH"][0]), "108.5°"], ["methanethiol", "C–S–H", f1(A["MeSH"][0]), "96.5°"],
            ["dimethyl sulfide", "C–S–C", f1(A["DMS"][0]), "99.1°"],
            ["methyl phosphate", "O–P–O, unesterified oxygens", f"{PO['tt'][0]:.1f}–{PO['tt'][1]:.1f}°", "typically 110–112° (all O–P–O)"],
            ["methyl phosphate", "O–P–O, to the ester oxygen", f"{PO['te'][0]:.1f}–{PO['te'][1]:.1f}°", ""]]
    keys = [k for k, _ in HET]
    small = keys[:-1]
    col, sc = shared_scale(M, small)
    col["methylphosphate"] = own_relative(M, "methylphosphate")
    sc["note"] = "The six neutral molecules share this color scale; the methyl phosphate dianion, negative everywhere, is colored on its own range (its least negative regions blue)."
    qN, qO, qS = M["methylamine"]["iao_charges"][1], M["methanol"]["iao_charges"][1], M["methanethiol"]["iao_charges"][1]
    txt = (f"Section 1.10, computed: molecules with nitrogen, oxygen, sulfur and phosphorus, on one color scale (methyl phosphate on its own). "
           f"The angles at nitrogen and oxygen stay close to tetrahedral: {f1(A['MA_HNH'][0])} (H–N–H) and {f1(A['MA_CNH'][0])} (C–N–H) in methylamine against the measured 107.1° and 110.3°, {f1(A['MeOH'][0])} (C–O–H) in methanol against 108.5°, "
           f"and {f1(A['NH3'][0])} and {f1(A['H2O'][0])} in ammonia and water. Nitrogen and oxygen are sp³; the hybrids that don't bond hold lone pairs, which show as the red (electron-rich) regions of the charge maps. "
           f"Sulfur is different: {f1(A['MeSH'][0])} in methanethiol and {f1(A['DMS'][0])} in dimethyl sulfide (measured 96.5° and 99.1°), well below tetrahedral, as the textbook's figure shows. "
           f"Phosphorus in methyl phosphate (optimized in water, as the dianion) is sp³, bonded to four oxygens: its six O–P–O angles average {A['OPO'][0]:.1f}°, the three between the unesterified oxygens {PO['tt'][0]:.1f}–{PO['tt'][1]:.1f}° and the three to the ester oxygen {PO['te'][0]:.1f}–{PO['te'][1]:.1f}°. The textbook gives typically 110–112°: none of the six computed angles falls in that range, though their average comes close. "
           f"Nitrogen ({sgn(qN)} e in methylamine) and oxygen ({sgn(qO)} e in methanol) both carry large negative partial charges; sulfur, about as electronegative as carbon, carries almost none ({sgn(qS)} e in methanethiol).")
    views.append({"id": "hetero", "kind": "3d", "tab": "Section 1.10", "sub": "N, O, S and P", "mols": keys, "colors": col, "scale": sc,
                  "title": "Hybridization of nitrogen, oxygen, phosphorus and sulfur", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* geometries (methyl phosphate in implicit water), gas phase otherwise; angles averaged over equivalent pairs; methyl phosphate's as ranges. Charge maps: B3LYP/6-31+G* electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface. Measured: Section 1.10.",
                            "head": ["Molecule", "Angle", "Computed", "Measured (textbook)"], "rows": rows}})
    for k in keys:   # bonds by covalent radii (the stored list missed S-H)
        d = M[k]; d["bonds"] = [[i, j, 0] for i in range(len(d["atoms"])) for j in near(d, i) if j > i]
    mols["hetero"] = {k: mol_entry(M[k], n) for k, n in HET}

ORDER = ["bonds", "hybrids", "mo", "hetero"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Methane, ethane, ethylene, acetylene, H₂ and the fragments their bonds break into (H, CH₃, C₂H₅, C₂H₃, C₂H, triplet CH₂, CH): (U)B3LYP/6-31G* geometry optimization in PySCF with geomeTRIC and analytic harmonic frequencies (scaled by 0.9806) for the zero-point and thermal energies, "
       "then single points by CCSD(T)/cc-pVTZ (frozen core; ROHF orbitals for the open-shell pieces) and by (U)B3LYP/def2-TZVP. Bond strengths are bond dissociation enthalpies at 298 K in the gas phase, which is what Table 1.2's values match (the book doesn't say). Every DFT step used density fitting (def2-universal-jkfit).</p>"
       "<p>Bond orbitals: intrinsic bond orbitals (G. Knizia, <i>J. Chem. Theory Comput.</i> 2013, 9, 4834) of the B3LYP/6-31G* wave function, localized without any assumption about hybridization; s character from their populations on carbon's intrinsic atomic orbitals. "
       "Molecular orbitals: the canonical Kohn–Sham orbitals. Both are drawn as isosurfaces at ±0.06 bohr<sup>−3/2</sup>, the color giving the sign.</p>"
       "<p>Section 1.10 molecules: lowest of 12 RDKit conformers, B3LYP/6-31G* optimization (methyl phosphate in implicit water, as the dianion, with its charges and charge map from the water density), then B3LYP/6-31+G* for IAO partial charges and the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface (the charge maps).</p>")
index = {"title": "Structure and bonding, computed", "where": "Live figure for Sections 1.5–1.11",
         "caption": "<b>Live figure.</b> Table 1.2 recalculated from scratch, the hybrid bond orbitals of methane, ethane, ethylene and acetylene, bonding and antibonding molecular orbitals, and the bond angles and charge maps of N, O, S and P compounds.",
         "credit": "An original companion figure for Chapter 1 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
t = open(os.path.join(ROOT, "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Structure and bonding")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
records({k: v for k, v in M.items()}, os.path.join(HERE, "bond1_records"))
for v in views: print(v["id"], "|", v["text"], "\n")
