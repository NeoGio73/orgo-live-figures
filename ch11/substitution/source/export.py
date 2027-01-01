"""Package the Chapter 11 calculations for the live figure (ch11/substitution).

Inputs: SUB11_OUT/<key>.json (compute.py: species, path-frame charge maps, kie.json, chairs.json)
        SN2TS_OUT/<key>_ts.json (sn2ts.py: identity S_N2 transition states, with surfaces)
Writes ../data/index.js and ../data/<view>.js, sub11_records/, and figure.template.html.
Run: SUB11_OUT=/path SN2TS_OUT=/path python3 export.py
"""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("SUB11_OUT", os.path.join(HERE, "sub11_data"))
TSIN = os.environ.get("SN2TS_OUT", os.path.join(HERE, "sn2ts_data"))
M = load_dir(IN)
KIE = json.load(open(os.path.join(IN, "kie.json"))) if os.path.exists(os.path.join(IN, "kie.json")) else None
CH_PATH = os.environ.get("CHAIRS_JSON", os.path.join(IN, "chairs.json"))
CH = json.load(open(CH_PATH)) if os.path.exists(CH_PATH) else None
TS = {}
for f in sorted(os.listdir(TSIN)):
    if f.endswith("_ts.json"):
        d = json.load(open(os.path.join(TSIN, f)))
        if "verts" in d:
            d["_v"] = unpack(d["verts"], "<f4").reshape(-1, 3); d["_f"] = unpack(d["faces"], "<u4").reshape(-1, 3); d["_e"] = unpack(d["esp"], "<f4")
        d["charge"] = -1
        TS[d["key"]] = d
C_A, C_B, C_C = "#167a78", "#c0611a", "#7a5bb5"
RT = 8.314462618e-3 * 298.15
def sci_html(x):   # 5 × 10<sup>4</sup>
    e = int(math.floor(math.log10(x))); return f"{x / 10 ** e:.0f} × 10<sup>{e}</sup>"
def E(k, w=True): return M[k]["energy_water_hartree" if w else "energy_hartree"]
COV = {"H": 0.31, "C": 0.76, "O": 0.66, "Cl": 1.02, "Br": 1.20}


def bonds_of(atoms, extra=()):
    X = np.array([a["xyz"] for a in atoms]); B = []
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            r = float(np.linalg.norm(X[i] - X[j]))
            if r < 1.15 * (COV[atoms[i]["el"]] + COV[atoms[j]["el"]]) or (i, j) in extra: B.append([i, j, round(r, 4)])
    return B


def offset_scale(D, keys, what):
    """One color scale for ions: centered on the median potential of all the surfaces in the view, so that where the
    charge sits shows (on a scale centered on zero, an ion is one color all over)."""
    allv = np.concatenate([D[k]["_e"] for k in keys]); med = float(np.median(allv))
    col, sc, (lo, hi) = range_scale(allv, what[0], what[1])
    who = "Both surfaces share" if len(keys) == 2 else f"All {len(keys)} surfaces share"
    sc["note"] = f"{who} this scale, from {kj(lo)} to {kj(hi)} (the 2nd to 98th percentile of their potentials): every surface is {'negative' if med < 0 else 'positive'} overall, and the colors show where the charge is more or less concentrated."
    return {k: col for k in keys}, sc


def plain_entry(atoms, bonds, name, charge=0):
    return {"name": name, "charge": charge, "atoms": atoms, "bonds": [[i, j] for i, j, *_ in bonds]}


views, mols, NAMES = [], {}, {}

# ---------------------------------------------------------------- view: Figure 11.5, charge at the S_N2 transition state
P3 = ["sn2_start", "sn2_ts", "sn2_end"]
if all(k in M for k in P3):
    col, sc = offset_scale(M, P3, ("more negative", "less negative"))
    NM = {"sn2_start": "start: HO⁻ + CH₃Br", "sn2_ts": "transition state", "sn2_end": "end: CH₃OH + Br⁻"}
    def grp(d, i):  # charge of an atom with its H atoms
        X = np.array([a["xyz"] for a in d["atoms"]])
        return d["iao_charges"][i] + sum(d["iao_charges"][j] for j in range(len(d["atoms"])) if d["atoms"][j]["el"] == "H" and np.linalg.norm(X[j] - X[i]) < 1.2)
    Q = {k: {"O": grp(M[k], 2), "CH3": grp(M[k], 0), "Br": M[k]["iao_charges"][1]} for k in P3}
    for k in P3: print("charges", k, {a: round(b, 2) for a, b in Q[k].items()})
    shared = Q["sn2_ts"]["O"] > Q["sn2_start"]["O"] and Q["sn2_ts"]["Br"] < Q["sn2_start"]["Br"]
    txt = ("Three frames of the computed S<sub>N</sub>2 path in the other figure, each with its electrostatic potential on one color scale. "
           f"Charges (IAO, with H atoms included): at the start, the OH group carries {sgn(Q['sn2_start']['O'])} and the bromine {sgn(Q['sn2_start']['Br'])}; "
           f"at the transition state, OH {sgn(Q['sn2_ts']['O'])}, CH₃ {sgn(Q['sn2_ts']['CH3'])}, Br {sgn(Q['sn2_ts']['Br'])}; "
           f"at the end, OH {sgn(Q['sn2_end']['O'])} and Br {sgn(Q['sn2_end']['Br'])}. "
           + ("So the negative charge that began on hydroxide is shared by the oxygen and the bromine at the transition state, as Figure 11.5 says: neither end carries all of it. "
              if shared else "The charge moves from the oxygen to the bromine along the path. ")
           + "The red of the incoming hydroxide fades as the red of the leaving bromide grows.")
    views.append({"id": "ts", "kind": "3d", "tab": "Figure 11.5", "sub": "charge at the TS", "mols": P3, "colors": col, "scale": sc,
                  "title": "The negative charge is shared at the transition state", "text": txt,
                  "table": {"caption": "B3LYP/def2-SVPD single points (gas phase) on frames of the M06-2X path (frame 0, the transition state, the last frame); IAO charges with H atoms included, in units of e",
                            "head": ["Frame", "OH", "CH₃", "Br"], "rows": [[NM[k], sgn(Q[k]["O"]), sgn(Q[k]["CH3"]), sgn(Q[k]["Br"])] for k in P3]}})
    mols["ts"] = {k: mol_entry(M[k], NM[k]) for k in P3}

# ---------------------------------------------------------------- view: Section 11.3, steric hindrance
SUBN = [("me", "MeCl", "methyl"), ("et", "EtCl", "ethyl (1°)"), ("ipr", "iPrCl", "isopropyl (2°)"), ("neo", "neoCl", "neopentyl"), ("tbu", "tBuCl", "tert-butyl (3°)")]
SUBN = [s for s in SUBN if s[0] in TS and s[1] in M and "Cl-" in M]
if SUBN:
    bar = {}
    for ts, sub, nm in SUBN:
        rf = TS[ts].get("ref")  # reactants computed at the transition state's own level (ORCA)
        bw = (TS[ts]["energy_water_hartree"] - (rf["sub_water"] + rf["cl_water"] if rf else E(sub) + E("Cl-"))) * HART
        bg = (TS[ts]["energy_hartree"] - (rf["sub_gas"] + rf["cl_gas"] if rf else E(sub, False) + E("Cl-", False))) * HART
        bar[ts] = (bw, bg, TS[ts]["r_ts"])
        print("sn2", ts, round(bw, 1), round(bg, 1), TS[ts]["r_ts"])
    order = [s[0] for s in sorted(SUBN, key=lambda s: bar[s[0]][0])]
    gorder = [s[0] for s in sorted(SUBN, key=lambda s: bar[s[0]][1])]
    book = ["me", "et", "ipr", "neo", "tbu"]
    same = [k for k in book if k in order] == order
    gsame = [k for k in book if k in gorder] == gorder
    def rpm(k):
        rb = TS[k].get("r_both")
        if rb and abs(rb[0] - rb[1]) > 0.005: return f"{min(rb) * 100:.0f} and {max(rb) * 100:.0f} pm"
        return f"{bar[k][2] * 100:.0f} pm"
    NM = {s[0]: s[2] for s in SUBN}
    ts_ok = [s[0] for s in SUBN if "_v" in TS[s[0]]]
    txt = ("Transition states of the identity reaction Cl⁻ + R–Cl → Cl–R + Cl⁻, each with the reacting carbon between two chlorines. "
           "Barrier in water, from the separated chloride ion and alkyl chloride: " + ", ".join(f"{NM[k]} {kj(bar[k][0])}" for k in order) + ". "
           + ("That is the textbook's order exactly: methyl > primary > secondary > neopentyl > tertiary in rate (Section 11.3). "
              if same else
              ("In the gas phase the order is the textbook's exactly: methyl > primary > secondary > neopentyl > tertiary in rate (Section 11.3). "
               + ("In water, neopentyl and tert-butyl swap places. The tert-butyl transition state is carbocation-like, its carbon framework between two chloride ions: with long C–Cl bonds, its two chlorines together carry a charge of "
                + f"{sum(TS['tbu']['iao_charges'][j] for j in (TS['tbu']['cl_in'], TS['tbu']['cl_out'])):.2f} e (IAO charges), against ".replace("-", "−")
                + f"{sum(TS['neo']['iao_charges'][j] for j in (TS['neo']['cl_in'], TS['neo']['cl_out'])):.2f} e in neopentyl's,".replace("-", "−") + " and water stabilizes concentrated charge most. "
                "Real tertiary halides take the S<sub>N</sub>1 or E2 route instead (Sections 11.4 and 11.8). "
                if "iao_charges" in TS["tbu"] and "iao_charges" in TS["neo"] else "In water, neopentyl and tert-butyl swap places. ")
               if gsame and "neo" in bar and "tbu" in bar else
               "The textbook's order is methyl > primary > secondary > neopentyl > tertiary; the computed order differs in places. "))
           + (f"In the gas phase the methyl transition state even lies {kj(-bar['me'][1]).lstrip('+')} below the separated ion and molecule at this level: the chloride is held by the C–Cl dipole all the way in. B3LYP is known to put S<sub>N</sub>2 barriers too low, and higher-level calculations put this one slightly above the separated pair, so read the absolute barriers as low and compare their order. "
              if "me" in bar and bar["me"][1] < 0 else "")
           + f"The barrier grows by {r0(bar[order[-1]][0] - bar[order[0]][0])} kJ/mol from {NM[order[0]]} to {NM[order[-1]]}. "
           + f"The groups also push the chlorines away: the C–Cl distance at the transition state is {rpm('me')} for methyl"
           + (f" and {rpm('tbu')} for tert-butyl" if "tbu" in bar else "") + ". "
           "Electronic energies only: the entropy of bringing two particles together adds roughly the same amount to each barrier, so the order is what to compare.")
    views.append({"id": "steric", "kind": "3d" if ts_ok == [s[0] for s in SUBN] else "plot", "tab": "Section 11.3", "sub": "steric hindrance",
                  "mols": [s[0] for s in SUBN], "title": "Crowding the backside raises the barrier", "text": txt,
                  "table": {"caption": ("B3LYP/6-31+G* in ORCA; each transition state a true saddle point (one imaginary frequency), gas-phase geometries, water by CPCM single points; reactants at the same level. Where the two C–Cl distances differ slightly, the search settled on a less symmetric saddle point, with a methyl hydrogen turned toward one chlorine; the energy effect is small"
                                        if all("imag_cm" in TS[k] for k in order) else
                                        "B3LYP/6-31+G*; transition states with both C–Cl bonds held equal (the identity reaction's symmetric saddle point), gas-phase geometries, water by IEF-PCM"),
                            "head": ["Substrate", "Barrier, water", "Barrier, gas", "C–Cl at the TS"] + (["Imaginary frequency"] if all("imag_cm" in TS[k] for k in order) else []),
                            "rows": [[NM[k], kj(bar[k][0]), kj(bar[k][1]), rpm(k) + ("" if TS[k].get("bracketed", True) else " (not bracketed)")]
                                     + ([f"{abs(TS[k]['imag_cm']):.0f}i cm⁻¹"] if "imag_cm" in TS[k] else []) for k in order]}})
    if views[-1]["kind"] == "3d":
        col, sc = offset_scale(TS, [s[0] for s in SUBN], ("more negative", "less negative")); views[-1]["colors"] = col; views[-1]["scale"] = sc
        mols["steric"] = {}
        for ts, sub, nm in SUBN:
            d = TS[ts]; c = d["center"]; n = len(d["atoms"]) - 1
            d["bonds"] = bonds_of(d["atoms"], extra={(min(c, 0), max(c, 0)), (min(c, n), max(c, n))})
            mols["steric"][ts] = mol_entry(d, nm.split(" (")[0])
    else:
        rows = [(NM[k], bar[k][0], C_B, kj(bar[k][0])) for k in order]
        views[-1]["variants"] = [{"label": "In water", "svg": hbars(rows, "computed barrier in water, kJ/mol", (0, np.ceil(max(r[1] for r in rows) / 20 + 1) * 20), xstep=20, L=170)}]

# ---------------------------------------------------------------- view: Section 11.5, carbocations
CAT = [("Me+", "MeCl_w", "methyl"), ("Et+", "EtCl_w", "ethyl (1°)"), ("iPr+", "iPrCl_w", "isopropyl (2°)"), ("tBu+", "tBuCl_w", "tert-butyl (3°)"),
       ("allyl+", "allylCl_w", "allyl (1°)"), ("Bn+", "BnCl_w", "benzyl (1°)")]
SHORT = {"Me+": "methyl", "Et+": "ethyl", "iPr+": "isopropyl", "tBu+": "tert-butyl", "allyl+": "allyl", "Bn+": "benzyl"}
CAT = [c for c in CAT if c[0] in M and c[1] in M and "Cl-_w" in M]
if CAT:
    het = {c[0]: (E(c[0]) + E("Cl-_w") - E(c[1])) * HART for c in CAT}
    for k, v in het.items(): print("heterolysis", k, round(v, 1))
    NM = {c[0]: c[2] for c in CAT}
    order = sorted(het, key=lambda k: het[k])
    alk = [k for k in ("tBu+", "iPr+", "Et+", "Me+") if k in het]
    alk_ok = all(het[a] < het[b] for a, b in zip(alk, alk[1:]))
    res_vs_2 = {k: het[k] - het.get("iPr+", np.nan) for k in ("allyl+", "Bn+") if k in het}
    def cmp2(k):
        x = res_vs_2[k]
        return "about the same as" if abs(x) < 15 else ("below" if x < 0 else "above")
    # where the positive charge sits in allyl and benzyl (IAO, H included)
    def cq(d):
        X = np.array([a["xyz"] for a in d["atoms"]]); out = []
        for i, a in enumerate(d["atoms"]):
            if a["el"] != "C": continue
            q = d["iao_charges"][i] + sum(d["iao_charges"][j] for j in range(len(X)) if d["atoms"][j]["el"] == "H" and np.linalg.norm(X[j] - X[i]) < 1.2)
            out.append(q)
        return out
    al = sorted(cq(M["allyl+"]), reverse=True) if "allyl+" in M else []
    bridge = None
    if "Et+" in M:   # did a hydrogen move to bridge the two carbons?
        X = np.array([a["xyz"] for a in M["Et+"]["atoms"]]); el = [a["el"] for a in M["Et+"]["atoms"]]
        cs = [i for i, e in enumerate(el) if e == "C"]
        for i, e in enumerate(el):
            if e == "H":
                dd = [np.linalg.norm(X[i] - X[c]) for c in cs]
                if max(dd) < 1.45: bridge = float(np.mean(dd))
    txt = ("The energy to split each alkyl chloride into its carbocation and a chloride ion, in water (the slow step of an S<sub>N</sub>1 reaction, as a reaction energy): "
           + ", ".join(f"{NM[k]} {kj(het[k])}" for k in order) + ". "
           + ("The alkyl cations fall in the textbook's order, 3° < 2° < 1° < methyl in cost, that is, 3° > 2° > 1° > methyl in stability. " if alk_ok else "The alkyl cations don't all fall in the textbook's order. ")
           + ("The textbook says a primary allylic or benzylic cation is about as stable as a secondary one. "
              + " ".join(f"The primary {'allyl' if k == 'allyl+' else 'benzyl'} cation comes out "
                         + ("level with the secondary isopropyl cation" if abs(x) < 15 else
                            (f"{r0(-x)} kJ/mol easier to form than the secondary isopropyl cation" + (", between secondary and tertiary" if "tBu+" in het and het[k] > het["tBu+"] else "")) if x < 0 else
                            f"{r0(x)} kJ/mol harder to form than the secondary isopropyl cation")
                         + f" ({kj(x)})." for k, x in res_vs_2.items()) + " "
              + ("So this calculation puts benzyl nearer tertiary than the book's rule of thumb does; the rule is a rough guide, and the benzene ring spreads the charge over more atoms than an allyl group can. " if "Bn+" in res_vs_2 and res_vs_2["Bn+"] < -15 else "")
              if len(res_vs_2) == 2 and not np.isnan(list(res_vs_2.values())[0]) else "")
           + (f"In the allyl cation the two end carbons carry {sgn(al[0])} and {sgn(al[1])} (IAO charges with their H atoms, in units of e): the positive charge is shared by both ends, as the two resonance forms of Figure 11.13 say. " if len(al) >= 2 else "")
           + (f"One caution: the ethyl cation did not stay a simple CH₃–CH₂⁺. A hydrogen moved to bridge the two carbons ({bridge * 100:.0f} pm from each), a known feature of this smallest primary cation, which shares the charge that way; so its number is, if anything, an underestimate of what a plain primary carbocation costs. "
              if bridge else "")
           + "Electronic energies in water as a continuous medium: real solvent molecules also hydrogen-bond to the chloride and orient around the cation (Figure 11.15).")
    ck = [c[0] for c in CAT]
    col, sc = offset_scale(M, ck, ("less positive", "more positive"))
    views.append({"id": "cations", "kind": "3d", "tab": "Figure 11.13", "sub": "carbocation stability", "mols": ck, "colors": col, "scale": sc,
                  "title": "Which carbocations form most easily?", "text": txt,
                  "table": {"caption": "ΔE = E(R⁺) + E(Cl⁻) − E(R–Cl), electronic, in water (IEF-PCM); B3LYP/6-31+G* at B3LYP/6-31G* geometries optimized in water",
                            "head": ["Carbocation", "R–Cl → R⁺ + Cl⁻ in water", "Relative to tert-butyl"],
                            "rows": [[NM[k], kj(het[k]), kj(het[k] - het["tBu+"]) if "tBu+" in het else "—"] for k in order]}})
    mols["cations"] = {c[0]: mol_entry(M[c[0]], SHORT[c[0]]) for c in CAT}

# ---------------------------------------------------------------- view: Section 11.7, Zaitsev's rule
ZA = [("2-butene vs 1-butene", "1-butene", [("t-2-butene", "trans-2-butene"), ("c-2-butene", "cis-2-butene")], "81% 2-butene, 19% 1-butene"),
      ("2-methyl-2-butene vs 2-methyl-1-butene", "2M1B", [("2M2B", "2-methyl-2-butene")], "70% : 30%"),
      ("1-methylcyclohexene vs methylenecyclohexane", "MCH", [("1MCH", "1-methylcyclohexene")], "major : minor (Worked Example 11.3)")]
ZA = [z for z in ZA if z[1] in M and all(k in M for k, _ in z[2])]
if ZA:
    rows, trows, ok = [], [], True
    LESS = {"1-butene": "1-butene", "2M1B": "2-methyl-1-butene", "MCH": "methylenecyclohexane"}
    for title, ref, mores, book in ZA:
        rows.append((LESS[ref], 0.0, C_B, "0 (reference)"))
        for k, nm in mores:
            d = (E(k, False) - E(ref, False)) * HART
            ok = ok and d < 0
            rows.append((nm, d, C_A, kj(d))); trows.append([title, nm, kj(d), book])
            print("zaitsev", k, round(d, 1))
    lo = min(r[1] for r in rows)
    svg = hbars(rows, "energy relative to the less substituted alkene, kJ/mol (gas)", (np.floor(lo / 5 - 1) * 5, 10), xstep=5, L=190, rowh=34)
    txt = ("Zaitsev's rule says the major alkene is the more substituted one, which is usually the more stable one. Computed energies of each more substituted alkene relative to the less substituted alkene it competes with: "
           + "; ".join(f"{r[1]} {r[2]}" for r in trows) + ". "
           + ("Every more substituted alkene is lower in energy, in line with the textbook's product ratios. " if ok else "Not every more substituted alkene comes out lower in energy. ")
           + "A caution: these are the products' energies, not the transition states that decide the ratios. Zaitsev's rule is usually explained by the transition state already having some double-bond character, so what stabilizes the alkene also stabilizes the path to it.")
    views.append({"id": "zaitsev", "kind": "plot", "tab": "Section 11.7", "sub": "Zaitsev's rule", "title": "The more substituted alkene is more stable", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries (gas phase), electronic energies; product ratios from Section 11.7 and Worked Example 11.3",
                            "head": ["Comparison", "More substituted alkene", "ΔE", "Textbook products"], "rows": trows},
                  "variants": [{"label": "Gas phase", "svg": svg}]})

# ---------------------------------------------------------------- view: Section 11.8, the deuterium isotope effect
if KIE:
    s = 0.9806   # Scott–Radom factor for zero-point energies at B3LYP/6-31G* (KIE["scale"], 0.9614, is the one for band positions)
    nH = np.mean(KIE["H"]["stretch_cm1"]) * s; nD = np.mean(KIE["D"]["stretch_cm1"]) * s
    zH, zD = 0.5 * nH * 0.0119627, 0.5 * nD * 0.0119627     # one stretch's zero-point energy, kJ/mol
    dz = zH - zD; kie = math.exp(dz / RT)
    print("kie", round(nH), round(nD), round(dz, 2), round(kie, 2))
    rows = [("C–H stretch", zH, C_B, f"{zH:.1f} kJ/mol"), ("C–D stretch", zD, C_A, f"{zD:.1f} kJ/mol")]
    svg = hbars(rows, "zero-point energy of one stretching vibration, kJ/mol", (0, np.ceil(zH / 5 + 1) * 5), xstep=5, L=130, rowh=40, signed=False)
    txt = ("Why is a C–D bond harder to break than a C–H bond? Not because the bonds differ (the two nuclei have the same charge, so the electrons see the same potential-energy curve) but because of zero-point energy: even at absolute zero a bond vibrates, "
           "and its lowest level sits ½hν above the bottom of the well. Deuterium, twice as heavy, vibrates more slowly. "
           f"Computed for the benzylic CH₂ of 1-bromo-2-phenylethane: C–H stretches average {nH:.0f} cm⁻¹, C–D stretches {nD:.0f} cm⁻¹ (scaled by {s}, the factor for zero-point energies at this level). "
           f"One stretch's zero-point energy is then {zH:.1f} kJ/mol for C–H and {zD:.1f} kJ/mol for C–D: the C–H bond starts {dz:.1f} kJ/mol higher, closer to breaking. "
           + ("That matches the textbook's “about 5 kJ/mol”. " if 3.5 < dz < 6.5 else "")
           + f"If all of that difference is lost at the transition state, the C–H compound reacts e<sup>{dz:.1f}/RT</sup> ≈ {kie:.1f} times faster at 25 °C; "
           "the measured effect for this elimination is 7.11. The simple estimate ignores bending vibrations and what the proton does at the transition state, so a match within this range is about as close as it should be.")
    views.append({"id": "kie", "kind": "plot", "tab": "Section 11.8", "sub": "isotope effect", "title": "Why C–H breaks faster than C–D", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* harmonic frequencies (analytic Hessian) of 1-bromo-2-phenylethane; D on both benzylic positions; frequencies scaled by " + str(s),
                            "head": ["", "Benzylic stretches (scaled)", "Mean", "½hν of one stretch"],
                            "rows": [["C–H", ", ".join(f"{x * s:.0f}" for x in KIE["H"]["stretch_cm1"]) + " cm⁻¹", f"{nH:.0f} cm⁻¹", f"{zH:.1f} kJ/mol"],
                                     ["C–D", ", ".join(f"{x * s:.0f}" for x in KIE["D"]["stretch_cm1"]) + " cm⁻¹", f"{nD:.0f} cm⁻¹", f"{zD:.1f} kJ/mol"],
                                     ["Predicted k<sub>H</sub>/k<sub>D</sub>", "", "", f"{kie:.1f} (measured 7.11)"]]},
                  "variants": [{"label": "Zero-point energy", "svg": svg}]})

# ---------------------------------------------------------------- view: Section 11.9, chairs
if CH:
    keys, rows = [], []
    SHORTCH = {"chlorocyclohexane": "cyclohexyl", "menthyl chloride": "menthyl", "neomenthyl chloride": "neomenthyl"}
    LAB = {"chlorocyclohexane": "chlorocyclohexane", "menthyl chloride": "menthyl chloride", "neomenthyl chloride": "neomenthyl chloride"}
    diff = {}
    for name in ("chlorocyclohexane", "menthyl chloride", "neomenthyl chloride"):
        cf = CH[name]["conformers"]
        if "Cl axial" not in cf or "Cl equatorial" not in cf: continue
        d = (cf["Cl axial"]["energy_hartree"] - cf["Cl equatorial"]["energy_hartree"]) * HART; diff[name] = d
        for kind in ("Cl equatorial", "Cl axial"):
            k = (name + " " + kind).replace(" ", "_"); keys.append(k)
            c = cf[kind]; ax = c["other_carbon_groups"]
            mols.setdefault("chairs", {})[k] = plain_entry(c["atoms"], c["bonds"], f"{SHORTCH[name]}, Cl {'ax' if kind == 'Cl axial' else 'eq'}")
        rows.append([LAB[name], kj(d), ", ".join(cf["Cl axial"]["other_carbon_groups"]) or "—", ", ".join(cf["Cl equatorial"]["other_carbon_groups"]) or "—",
                     "yes" if all(cf[x]["chair_after_opt"] and cf[x]["kept_class"] for x in cf) else "check"])
        print("chairs", name, round(d, 1), {x: cf[x]["other_carbon_groups"] for x in cf})
    rate = RT * math.log(200)
    txt = ("For an E2 reaction in a cyclohexane, the chlorine and the hydrogen must both be axial. Energy of the chair with the chlorine axial, relative to the chair with it equatorial: "
           + "; ".join(f"{n} {kj(v)}" for n, v in diff.items()) + ". "
           + (f"Neomenthyl chloride is already in the right chair (chlorine axial, methyl and isopropyl equatorial), but menthyl chloride must first flip to the chair with all three groups axial, which costs {kj(diff['menthyl chloride']).lstrip('+')}. "
              if "menthyl chloride" in diff and diff["menthyl chloride"] > 0 and "neomenthyl chloride" in diff and diff["neomenthyl chloride"] < 0 else "")
           + (f"For chlorocyclohexane alone Table 4.1 gives 2 × 1.0 kJ/mol (two 1,3-diaxial interactions); this gas-phase calculation gives {kj(diff['chlorocyclohexane']).lstrip('+')}, so read the numbers for their size and sign rather than to the last kJ. "
              if "chlorocyclohexane" in diff else "")
           + f"For comparison, the 200-fold rate difference of Section 11.9 corresponds to RT ln 200 = {rate:.0f} kJ/mol in the barrier at 25 °C. "
           + (f"The ring flip alone costs more than that, far more: by itself it would predict a rate ratio near {sci_html(math.exp((diff['menthyl chloride'] - max(0, diff.get('neomenthyl chloride', 0))) / RT))}, not 200. "
              + "Two things close the gap: gas-phase electronic energies probably overstate the cost of the crowded triaxial chair, and once there, menthyl chloride's elimination may be easier than neomenthyl's (the two lead to different alkenes, through different transition states, not computed here). "
              if "menthyl chloride" in diff and diff["menthyl chloride"] - max(0, diff.get("neomenthyl chloride", 0)) > rate else
              "The ring flip accounts for part of that; the two eliminations also lead to different alkenes, through different transition states. "))
    views.append({"id": "chairs", "kind": "3d", "tab": "Figures 11.20–11.21", "sub": "axial chlorine", "mols": keys,
                  "title": "The chlorine must be axial for E2", "text": txt,
                  "table": {"caption": "Chairs from RDKit/MMFF conformer search, B3LYP/6-31G* gas-phase geometries, B3LYP/6-31+G* electronic energies" + (" (ORCA)" if "ORCA" in CH.get("method", "") else ""),
                            "head": ["Compound", "Cl axial − Cl equatorial", "Other ring groups when Cl is axial", "… when Cl is equatorial", "Still a chair, same kind"], "rows": rows}})

BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Molecules were built from SMILES with RDKit (the lowest of 12 MMFF conformers; for the three chlorocyclohexanes, the lowest chair of each kind among 60) and optimized at B3LYP/6-31G* in PySCF (density fitting; geomeTRIC) unless marked ORCA below, "
       "in water (IEF-PCM) for the alkyl chlorides, chloride ion and carbocations of the S<sub>N</sub>1 view, in the gas phase otherwise. Energies are B3LYP/6-31+G* single points at those geometries, gas phase and water; "
       "the charge maps are the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface, and charges are intrinsic atomic orbital (IAO) charges. "
       "Chlorides rather than bromides throughout, except in the S<sub>N</sub>2 path frames and the isotope-effect molecule (B3LYP/6-31G*, which does have bromine): PySCF's 6-31+G* basis has no bromine.</p>"
       "<p><b>S<sub>N</sub>2 barriers and menthyl chairs (ORCA).</b> These were run in ORCA 6.1.1 on the author's computer, B3LYP with RIJCOSX (def2/J). "
       "For Cl⁻ + R–Cl, each transition state was started from a structure with both C–Cl distances equal and optimized as a saddle point (OptTS, exact Hessian recalculated every 10 steps); "
       "each has one imaginary frequency, the Cl···C···Cl stretch. The chloride ion and the five alkyl chlorides were optimized at the same level (6-31+G*, gas phase, no imaginary frequencies), "
       "and every structure got a water single point (CPCM). Barriers are from the separated ion and molecule, electronic energies only. "
       "The six chairs were optimized at B3LYP/6-31G* and given B3LYP/6-31+G* single points; all stayed chairs of their starting kind. "
       "The transition-state charge maps are PySCF B3LYP/6-31+G* densities at the ORCA geometries.</p>"
       "<p><b>Transition-state charge.</b> Three frames of the hydroxide + bromomethane path (from the author's Computed Mechanism Animations project, M06-2X-D3(0)/ma-def2-SVP in SMD water) with B3LYP/def2-SVPD single points in the gas phase (so the charges and maps are gas-phase densities at the solution geometries).</p>"
       "<p><b>Isotope effect.</b> B3LYP/6-31G* analytic Hessian of 1-bromo-2-phenylethane; the same Hessian with mass 2.0141 u on the two benzylic hydrogens gives the C–D frequencies; frequencies scaled by 0.9806, the Scott–Radom factor for zero-point energies at this level (Chapters 12 and 21 use 0.9614, the factor for band positions). "
       "The estimate k<sub>H</sub>/k<sub>D</sub> = exp(Δ(½hν)/RT) assumes one stretch's zero-point energy is lost entirely at the transition state.</p>"
       "<p>All energies are electronic: no zero-point, thermal or entropy terms except in the isotope-effect view.</p>")
index = {"title": "Substitution and elimination, computed", "where": "Live figure for Sections 11.3, 11.5, 11.7, 11.8 and 11.9 and Figures 11.5, 11.13, 11.20 and 11.21",
         "caption": "<b>Live figure.</b> How charge spreads at the S<sub>N</sub>2 transition state, how crowding raises the S<sub>N</sub>2 barrier, which carbocations form most easily, why Zaitsev's alkenes win, why C–H breaks faster than C–D, and why menthyl chloride must flip before E2.",
         "credit": "An original companion figure for Chapter 11 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
records(M, os.path.join(HERE, "sub11_records"))
for k, d in TS.items():
    json.dump({a: v for a, v in d.items() if not a.startswith("_") and a not in ("verts", "faces", "esp")}, open(os.path.join(HERE, "sub11_records", k + "_ts.json"), "w"), indent=0)
if KIE: json.dump(KIE, open(os.path.join(HERE, "sub11_records", "kie.json"), "w"), indent=1)
if CH: json.dump({k: ({n: {kk: vv for kk, vv in c.items() if kk not in ("atoms", "bonds")} for n, c in v["conformers"].items()} if isinstance(v, dict) else v) for k, v in CH.items()},
                 open(os.path.join(HERE, "sub11_records", "chairs.json"), "w"), indent=1)
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Substitution and Elimination")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"][:1800])
