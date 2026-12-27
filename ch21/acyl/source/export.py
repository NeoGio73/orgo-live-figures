"""Package the Chapter 21 molecules (ACYL21_OUT/<key>.json and <key>_freq.json from compute.py) for the live figure.
Writes ../data/index.js and ../data/<view>.js, acyl21_records/, and figure.template.html.
Run: ACYL21_OUT=/path python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
sys.path.insert(0, HERE)
from figexport import *  # noqa: F401,F403
from species21 import SPECIES, IR_BOOK

IN = os.environ.get("ACYL21_OUT", os.path.join(HERE, "acyl21_data"))
def load_mols(d):
    """Like figexport.load_dir, but skipping the <key>_freq.json files, which share their molecule's key."""
    M = {}
    for f in sorted(os.listdir(d)):
        if not f.endswith(".json") or f.endswith("_freq.json") or "_planar" in f: continue   # the planar Ac2O saddle point is kept only for the record
        x = json.load(open(os.path.join(d, f)))
        if "verts" in x:
            x["_v"] = unpack(x["verts"], "<f4").reshape(-1, 3); x["_f"] = unpack(x["faces"], "<u4").reshape(-1, 3); x["_e"] = unpack(x["esp"], "<f4")
        M[x["key"]] = x
    return M


M = load_mols(IN)
FQ = {os.path.basename(p)[:-10]: json.load(open(os.path.join(IN, p))) for p in os.listdir(IN) if p.endswith("_freq.json") and "_planar" not in p}
SCALE = 0.9614  # Scott and Radom (1996) factor for B3LYP/6-31G* frequencies, as in the Chapter 12 IR figure (NIST CCCBDB: 0.960 ± 0.022)

NAME = {"AcCl": "acetyl chloride", "Ac2O": "acetic anhydride", "AcSMe": "S-methyl thioacetate", "AcOMe": "methyl acetate", "AcNH2": "acetamide",
        "AcOP": "acetyl methyl phosphate (anion)", "AcOH": "acetic acid", "Me2CO": "acetone", "MeCHO": "acetaldehyde", "PhCOCl": "benzoyl chloride",
        "EtOAc": "ethyl acetate", "PhCO2Et": "ethyl benzoate", "PhCONH2": "benzamide", "NMA": "N-methylacetamide", "DMA": "N,N-dimethylacetamide"}
CLASS = {"AcCl": "acid chloride", "Ac2O": "anhydride", "AcSMe": "thioester", "AcOMe": "ester", "AcNH2": "amide", "AcOP": "acyl phosphate", "AcOH": "carboxylic acid", "Me2CO": "ketone"}
C_DER, C_BIO, C_REF = "#167a78", "#c0611a", "#7a5bb5"


def carbonyl(d):
    """(carbonyl C, carbonyl O, the heteroatom Y on that C or None): the C=O is the shortest C–O bond to an O with one heavy neighbor."""
    el = [a["el"] for a in d["atoms"]]
    heavy_nb = lambda i: [b if a == i else a for a, b, _ in d["bonds"] if i in (a, b) and el[b if a == i else a] != "H"]
    best = None
    for i, j, r in d["bonds"]:
        for o, c in ((i, j), (j, i)):
            if el[o] == "O" and el[c] == "C" and len(heavy_nb(o)) == 1 and (best is None or r < best[2]): best = (c, o, r)
    c, o, _ = best
    ys = [n for n in heavy_nb(c) if n != o and el[n] in ("Cl", "O", "S", "N")]
    return c, o, (ys[0] if ys else None)


def face(d, i, r=1.6, rad=1.9):
    """Mean surface potential (kJ/mol) near the points r Å above and below atom i, along the normal of the plane of its three neighbors (as in Chapter 19)."""
    X = np.array([a["xyz"] for a in d["atoms"]]); nb = [b if a == i else a for a, b, _ in d["bonds"] if i in (a, b)]
    n = np.cross(X[nb[1]] - X[nb[0]], X[nb[2]] - X[nb[0]]); n /= np.linalg.norm(n)
    vals = []
    for s in (1, -1):
        m = np.linalg.norm(d["_v"] - (X[i] + s * r * n), axis=1) < rad
        vals.append(float(d["_e"][m].mean()) * HART)
    return sum(vals) / 2


def pm(x): return f"{x * 100:.0f} pm"

# ---------------------------------------------------------------- view 1: maps of the five derivatives (book order: least → most reactive)
keys = ["AcNH2", "AcOMe", "AcSMe", "Ac2O", "AcCl"]
col1, sc1 = shared_scale(M, keys)
info = {}
for k in keys + ["AcOH", "Me2CO"]:
    c, o, y = carbonyl(M[k])
    info[k] = {"face": face(M[k], c), "qC": M[k]["iao_charges"][c], "CO": bond(M[k], c, o), "CY": bond(M[k], c, y) if y is not None else None,
               "Y": M[k]["atoms"][y]["el"] if y is not None else "C"}
    print(k, {a: (round(b, 3) if isinstance(b, float) else b) for a, b in info[k].items()})
face_order = sorted(keys, key=lambda k: info[k]["face"])
ties = [(a, b) for a, b in zip(keys, keys[1:]) if abs(info[a]["face"] - info[b]["face"]) < 2.0]
def order_sentence():
    if face_order == keys and not ties:
        return "That is the textbook's order exactly. "
    tied_ok = all(info[keys[i]]["face"] < info[keys[i + 1]]["face"] or (keys[i], keys[i + 1]) in ties for i in range(len(keys) - 1))
    if tied_ok and ties:
        t = "; ".join(f"{NAME[a]} and {NAME[b]} come out essentially the same" + (f" (both {kj(info[a]['face'])}, {NAME[min((a, b), key=lambda k: info[k]['face'])]} very slightly lower)" if kj(info[a]['face']) == kj(info[b]['face']) else f" ({kj(info[a]['face'])} and {kj(info[b]['face'])})") for a, b in ties)
        return f"That follows the textbook's order, except that {t}: as the textbook says, the differences in the maps are subtle. "
    return (f"From least to most positive this runs {', '.join(NAME[k] for k in face_order)}, which differs in places from the textbook's reactivity order; "
            "as the textbook says, the differences in the maps are subtle. ")
v1 = {"id": "maps", "kind": "3d", "tab": "Section 21.2", "sub": "reactivity maps", "mols": keys, "colors": col1, "scale": sc1,
      "title": "Acetamide, methyl acetate, S-methyl thioacetate, acetic anhydride, acetyl chloride",
      "text": ("The textbook's electrostatic potential maps, recomputed for the acetyl derivative of each class, in reading order from least to most reactive by the textbook's order, all on one color scale. "
               f"Over the faces of the carbonyl carbon, where a nucleophile attacks, the potential is: {', '.join(NAME[k] + ' ' + kj(info[k]['face']) for k in keys)}. "
               + order_sentence()
               + "The carbonyl carbon is least positive in the amide, where nitrogen's lone pair is shared with the C=O, and most positive in the acid chloride, where chlorine withdraws electrons. "
               + f"The C=O bond is shortest in acetyl chloride ({pm(info['AcCl']['CO'])}) and longest in acetamide ({pm(info['AcNH2']['CO'])}), and the amide's C–N bond ({pm(info['AcNH2']['CY'])}) is shorter than a C–N single bond (about 147 pm): both are signs of the resonance that makes amides unreactive. "
               + f"The carbon's own partial charge does not follow the order (acid chloride {sgn(info['AcCl']['qC'])} e, ester {sgn(info['AcOMe']['qC'])} e), because a charge count also reflects which atom the carbon is bonded to; the potential above and below the carbon is what an approaching nucleophile meets."),
      "table": {"caption": "Computed in the gas phase (B3LYP/6-31+G* at B3LYP/6-31G* geometries)", "head": ["Molecule (class)", "Potential over the carbonyl C (faces)", "Charge on the carbonyl C (e)", "C=O", "C–Y"],
                "rows": [[f"{NAME[k]} ({CLASS[k]})", kj(info[k]["face"]), sgn(info[k]["qC"]), pm(info[k]["CO"]), f"C–{info[k]['Y']} {pm(info[k]['CY'])}"] for k in keys]}}

# ---------------------------------------------------------------- view 2: energy of adding water across C=O (the tetrahedral adduct)
def dE(k, key): return (M[k + "_h"][key] - M[k][key] - M["H2O"][key]) * HART
ADD = [k for k in ["AcCl", "Ac2O", "AcOP", "AcSMe", "AcOMe", "AcOH", "AcNH2", "Me2CO"] if k + "_h" in M and k in M]
add = {k: (dE(k, "energy_water_hartree"), dE(k, "energy_hartree")) for k in ADD}
for k, (w, g) in add.items(): print("add", k, round(w, 1), round(g, 1))
BOOK_ORDER = ["AcCl", "Ac2O", "AcSMe", "AcOMe", "AcNH2"]
colr = lambda k: C_BIO if k == "AcOP" else C_REF if k in ("Me2CO", "AcOH") else C_DER
def bars(idx, ks, lab):
    vals = [add[k][idx] for k in ks]
    lo, hi = min(0, min(vals)), max(0, max(vals))
    step = 10 if hi - lo < 80 else 20
    rows = [(NAME[k] if k != "AcOP" else "acetyl methyl phosphate", add[k][idx], colr(k), kj(add[k][idx])) for k in ks]
    return hbars(rows, lab, (np.floor((lo - 5) / step) * step, np.ceil((hi + 22) / step) * step), xstep=step, L=230)
lab_ks = [k for k in ["AcCl", "Ac2O", "AcSMe", "AcOMe", "AcOH", "AcNH2", "Me2CO"] if k in add]
w_order = sorted([k for k in BOOK_ORDER if k in add], key=lambda k: add[k][0])
g_order = sorted([k for k in BOOK_ORDER if k in add], key=lambda k: add[k][1])
same_w, same_g = w_order == BOOK_ORDER, g_order == BOOK_ORDER
spread = add["AcNH2"][0] - add["AcCl"][0]
def hbond(k):
    """Shortest O–H···O distance (Å) in an adduct between an OH hydrogen and an oxygen that is not on the same carbon as that OH (None if none under 2.2 Å)."""
    d = M[k + "_h"]; el = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
    nb = lambda i: [b if a == i else a for a, b, _ in d["bonds"] if i in (a, b)]
    best = None
    for h in (i for i, e in enumerate(el) if e == "H"):
        o = nb(h)[0]
        if el[o] != "O": continue
        c = [n for n in nb(o) if n != h][0]
        for j, e in enumerate(el):
            if e == "O" and j != o and j not in nb(c):
                r = float(np.linalg.norm(X[h] - X[j]))
                if r < 2.2 and (best is None or r < best): best = r
    return best
hb = {k: hbond(k) for k in ADD}
print("H-bonds", {k: v for k, v in hb.items() if v})
rest_ok = [k for k in w_order if k not in ("AcCl", "Ac2O")] == ["AcSMe", "AcOMe", "AcNH2"]
swap = w_order[:2] == ["Ac2O", "AcCl"]
txt2 = ("Addition of the nucleophile is usually the rate-limiting step (Section 21.2), so here is the energy of that step's simplest version: adding water across each C=O to give the tetrahedral adduct, CH₃C(OH)₂–Y. "
        f"In water, most favorable first: {', '.join(NAME[k] + ' ' + kj(add[k][0]) for k in w_order)}. "
        + ("That is exactly the textbook's reactivity order, acid halide > anhydride > thioester > ester > amide. " if same_w else
           ("Thioester, ester and amide come in the textbook's order, and the acid chloride and anhydride are well ahead of them, but those two swap places. "
            + (f"The anhydride's adduct may be helped by an internal hydrogen bond, from one of its new O–H groups to the remaining C=O ({hb['Ac2O']:.2f} Å), which the computed acid-chloride adduct lacks (only one shape of each adduct was computed). "
               "And the adduct energy is not the whole story: the rate also depends on the barrier, and the acid chloride's carbonyl carbon is the most positive of all (first view). "
               if hb.get("Ac2O") else "The rate also depends on the barrier, not only on the adduct's energy, and the acid chloride's carbonyl carbon is the most positive of all (first view). ")
            if swap and rest_ok else "The textbook's order is acid chloride > anhydride > thioester > ester > amide; the computed order differs in places. "))
        + f"From the acid chloride to the amide, the adduct becomes {kj(add['AcNH2'][0] - add['AcCl'][0]).lstrip('+')} less favorable, as the textbook's picture predicts: the lone pair that O, S and above all N share with the C=O can no longer be shared once the carbon becomes tetrahedral (the calculation itself doesn't separate that effect). "
        + ((f"Acetone, which has no leaving group, comes out at {kj(add['Me2CO'][0])}, ahead of the thioester, ester and amide" + (" and even of acetyl chloride" if add["Me2CO"][0] < add["AcCl"][0] else "") + ": "
            "toward addition, a ketone is more reactive than they are. What lets an acid derivative do substitution is the leaving group, in the second step. ")
           if "Me2CO" in add and add["Me2CO"][0] < min(add[k][0] for k in ("AcSMe", "AcOMe", "AcNH2")) else
           (f"Acetone, which has no leaving group, comes out at {kj(add['Me2CO'][0])}. " if "Me2CO" in add else ""))
        + "These are electronic energies with no entropy term, so compare them with each other rather than with zero.")
vars2 = [{"label": "In water", "svg": bars(0, lab_ks, "computed ΔE of adding H₂O across C=O, in water, kJ/mol"),
          "text": txt2}]
if "AcOP" in add:
    bio_ks = [k for k in ["AcCl", "Ac2O", "AcOP", "AcSMe", "AcOMe", "AcNH2"] if k in add]
    rank = sorted(bio_ks, key=lambda k: add[k][0])
    pos = rank.index("AcOP")
    between = (rank[pos - 1] if pos > 0 else None, rank[pos + 1] if pos + 1 < len(rank) else None)
    txt_bio = ("The textbook says acyl phosphates are hard to place on the reactivity scale but appear somewhat more reactive than thioesters in biological systems. "
               f"Computed as acetyl methyl phosphate, a monoanion like the acyl adenylates in cells (acetyl phosphate itself is a dianion), with it and its adduct optimized in water and the water molecule in the gas phase, its adduct comes out at {kj(add['AcOP'][0])}: "
               + (f"between {NAME[between[0]]} ({kj(add[between[0]][0])}) and {NAME[between[1]]} ({kj(add[between[1]][0])}). " if all(between) else
                  "first of all. " if between[0] is None else "last of all. ")
               + ("That places it above the thioester, as the textbook suggests, though a charged molecule in a continuum model is the least certain value here. " if rank.index("AcOP") < rank.index("AcSMe") else
                  "By this measure it does not come out above the thioester; the textbook's placement rests on enzyme chemistry, and a charged molecule in a continuum model is the least certain value here. ")
               + (f"Like the anhydride's, its adduct may be helped by internal hydrogen bonds, here from the new O–H groups to the phosphate's oxygens ({hb['AcOP']:.2f} Å)." if hb.get("AcOP") else ""))
    vars2.append({"label": "With an acyl phosphate", "svg": bars(0, bio_ks, "computed ΔE of adding H₂O across C=O, in water, kJ/mol"), "text": txt_bio})
gas_ks = [k for k in lab_ks]
vars2.append({"label": "Gas phase", "svg": bars(1, gas_ks, "computed ΔE of adding H₂O across C=O, gas phase, kJ/mol"),
              "text": (f"Without water around: {', '.join(NAME[k] + ' ' + kj(add[k][1]) for k in g_order)}. "
                       + ("The order is the same as in water" + (", with the ester and amide nearly tied." if abs(add["AcOMe"][1] - add["AcNH2"][1]) < 3 else ".") if g_order == w_order else "The order changes in places without solvent, so the water calculation is the one to compare with the textbook."))})
v2 = {"id": "add", "kind": "plot", "tab": "Section 21.2", "sub": "the addition step", "title": "How favorable is the tetrahedral intermediate?", "text": txt2,
      "table": {"caption": "ΔE = E(adduct) − E(acid derivative) − E(H₂O); electronic energies, B3LYP/6-31+G* at B3LYP/6-31G* geometries", "head": ["Compound (class)", "ΔE in water", "ΔE gas phase"],
                "rows": [[f"{NAME[k]} ({CLASS[k]})", kj(add[k][0]), kj(add[k][1]) if k != "AcOP" else "not shown (anion; a gas-phase value isn't meaningful)"] for k in ADD]},
      "variants": vars2}

# ---------------------------------------------------------------- view 3: C=O stretching frequencies against the textbook's IR table
pts, rows3, devs = [], [], []
LBL = {"AcCl": ("acetyl chloride", 0, 24, "middle"), "Ac2O": ("acetic anhydride", 0, -14, "middle"), "PhCOCl": ("benzoyl chloride", 9, -9, "start"),
       "EtOAc": ("ethyl acetate", 11, 4, "start"), "PhCO2Et": ("ethyl benzoate", 9, 13, "start"), "AcNH2": ("acetamide", -9, -8, "end"),
       "PhCONH2": ("benzamide", 9, 16, "start"), "NMA": ("N-methylacetamide", 6, -13, "start"), "DMA": ("N,N-dimethylacetamide", 9, 4, "start"),
       "MeCHO": ("acetaldehyde", -7, -16, "start"), "Me2CO": ("acetone", 9, 15, "start"), "AcOH": ("acetic acid", -10, 4, "end")}
LBL2 = {"Ac2O": ("anhydride, 2nd band", 9, 4, "start")}   # labels for a second C=O band
GRP = {"AcCl": C_DER, "PhCOCl": C_DER, "Ac2O": C_DER, "EtOAc": C_DER, "PhCO2Et": C_DER, "AcNH2": C_BIO, "PhCONH2": C_BIO, "NMA": C_BIO, "DMA": C_BIO, "MeCHO": C_REF, "Me2CO": C_REF, "AcOH": C_REF}
xs, ys = [], []
for k, book in IR_BOOK.items():
    if k not in FQ: continue
    calc = [m["freq_cm1"] for m in FQ[k]["co_modes"]]
    for i, (b, cf) in enumerate(zip(sorted(book, reverse=True), sorted(calc, reverse=True))):
        s = cf * SCALE; devs.append(s - b); xs.append(b); ys.append(s)
        lab = LBL[k] if i == 0 else LBL2.get(k, ("", 9, -9, "start"))
        pts.append({"x": b, "y": s, "label": lab[0], "color": GRP[k], "dx": lab[1], "dy": lab[2], "anchor": lab[3], "title": f"{NAME[k]}: textbook {b}, computed {s:.0f} cm⁻¹"})
    rows3.append([NAME[k], " and ".join(str(b) for b in sorted(book, reverse=True)), " and ".join(f"{c * SCALE:.0f}" for c in sorted(calc, reverse=True)),
                  " and ".join(f"{c:.0f}" for c in sorted(calc, reverse=True)), pm(bond(M[k], *carbonyl(M[k])[:2])) if k in M else ""])
xs, ys = np.array(xs), np.array(ys)
r2 = float(np.corrcoef(xs, ys)[0, 1] ** 2) if len(xs) > 2 else float("nan")
mdev = float(np.mean(devs)) if devs else float("nan")
slope3 = float(np.polyfit(xs, ys, 1)[0])
names3 = [p["title"].split(":")[0] for p in pts]
rev = [(names3[i], names3[j]) for i in range(len(xs)) for j in range(i + 1, len(xs)) if xs[i] != xs[j] and (xs[i] - xs[j]) * (ys[i] - ys[j]) < 0]
rev_acid = [r for r in rev if "acetic acid" in r]
rev_other = [r for r in rev if "acetic acid" not in r]
print("IR: slope", round(slope3, 2), "reversed pairs", len(rev), rev)
def cf_(k): return max(m["freq_cm1"] for m in FQ[k]["co_modes"]) * SCALE
amide_order = [k for k in ["AcNH2", "NMA", "DMA"] if k in FQ]
amide_calc = {k: max(m["freq_cm1"] for m in FQ[k]["co_modes"]) * SCALE for k in amide_order}
anh = sorted([m["freq_cm1"] * SCALE for m in FQ["Ac2O"]["co_modes"]], reverse=True) if "Ac2O" in FQ else None
lo3 = np.floor((min(xs.min(), ys.min()) - 25) / 25) * 25; hi3 = np.ceil((max(xs.max(), ys.max()) + 25) / 25) * 25
svg3 = scatter(pts, "textbook C=O absorption, cm⁻¹ (Section 21.10)", "computed C=O stretch × 0.9614, cm⁻¹", (lo3, hi3), (lo3, hi3),
               line=[[lo3, lo3], [hi3, hi3], "dashed line: computed = textbook"], legend=[("acid chlorides, anhydride, esters", C_DER, False), ("amides", C_BIO, False), ("aldehyde, ketone, acid", C_REF, False)],
               xstep=25, ystep=25, signed=False)
v3 = {"id": "ir", "kind": "plot", "tab": "Section 21.10", "sub": "C=O stretches, computed",
      "title": "Every compound in the textbook's IR table",
      "text": (f"Each point is one C=O band: the textbook's value across, the computed harmonic frequency (scaled by 0.9614) up. The two follow the same broad trend (R² = {r2:.2f}, slope {slope3:.2f}); "
               f"on average the computed values sit {abs(mdev):.0f} cm⁻¹ {'above' if mdev > 0 else 'below'} the textbook's. "
               f"The offset isn't steady, though: it runs from {min(devs):.0f} to {max(devs):.0f} cm⁻¹ (the calculation is for single molecules in the gas phase, the textbook's values are typical measured ones), so bands only 5–30 cm⁻¹ apart in the textbook can come out in either order: {len(rev)} of the {len(xs) * (len(xs) - 1) // 2} pairs of bands are reversed, {len(rev_acid)} of them involving acetic acid. "
               + "The broad pattern holds: acid chlorides and the anhydride sit at the top, where the electron-withdrawing group shortens the C=O, and amides near the bottom, where nitrogen's lone pair lengthens it" + (f", though computed ethyl benzoate ({cf_('PhCO2Et'):.0f} cm⁻¹) falls among the amides. " if "PhCO2Et" in FQ and cf_("PhCO2Et") < max(cf_(k) for k in ("AcNH2", "NMA", "PhCONH2") if k in FQ) else ". ")
               + (f"Within the amides, the computed band falls as methyl groups are added to nitrogen (acetamide {amide_calc['AcNH2']:.0f}, N-methylacetamide {amide_calc['NMA']:.0f}, N,N-dimethylacetamide {amide_calc['DMA']:.0f} cm⁻¹). "
                  if amide_order == ["AcNH2", "NMA", "DMA"] and amide_calc["AcNH2"] > amide_calc["NMA"] > amide_calc["DMA"] else "")
               + ("Conjugation with a benzene ring lowers each band, as in the textbook: benzoyl chloride, ethyl benzoate and benzamide all come out below acetyl chloride, ethyl acetate and acetamide. "
                  if all(k in FQ for k in ("PhCOCl", "AcCl", "PhCO2Et", "EtOAc", "PhCONH2", "AcNH2")) and cf_("PhCOCl") < cf_("AcCl") and cf_("PhCO2Et") < cf_("EtOAc") and cf_("PhCONH2") < cf_("AcNH2") else "")
               + (("Reversed pairs not involving acetic acid: " + "; ".join(f"{a} and {b}" for a, b in rev_other) + ". ") if rev_other else "")
               + (f"Acetic anhydride gives two C=O stretches, the two carbonyls moving in and out of step, computed at {anh[0]:.0f} and {anh[1]:.0f} cm⁻¹ (textbook: 1820 and 1760 cm⁻¹). " if anh and len(anh) == 2 else "")
               + ("Acetic acid sits furthest from the line: the textbook's 1710 cm⁻¹ is for the hydrogen-bonded dimer, while a single molecule absorbs higher (1760 cm⁻¹ for a free carboxyl group, Section 20.8)." if "AcOH" in FQ else "")),
      "table": {"caption": "Harmonic frequencies, B3LYP/6-31G*; scale factor 0.9614 (Scott and Radom, 1996)", "head": ["Compound", "Textbook, cm⁻¹", "Computed × 0.9614", "Computed, unscaled", "C=O bond"], "rows": rows3},
      "variants": [{"label": "All compounds", "svg": svg3}]}

views = [v1, v2, v3]
mols = {v["id"]: {k: mol_entry(M[k], NAME[k]) for k in v["mols"]} for v in views if v["kind"] == "3d"}
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
nimag = {k: f["n_imaginary"] for k, f in FQ.items() if f["n_imaginary"]}
how = ("<p>Each molecule was built from SMILES with RDKit and optimized at B3LYP/6-31G* in PySCF (density fitting; geomeTRIC), in the gas phase except the acyl phosphate and its adduct, which are anions and were optimized in water (IEF-PCM). "
       "At each geometry, B3LYP/6-31+G* gave the gas-phase energy, the energy in water (IEF-PCM, ε = 78.4), intrinsic atomic orbital (IAO) partial charges and the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface. "
       "Acetic acid, acetone, acetaldehyde, water and acetone hydrate are the same calculations as in Chapters 19 and 20.</p>"
       "<p>The addition energy is ΔE = E(adduct) − E(acid derivative) − E(H<sub>2</sub>O), where the adduct is CH<sub>3</sub>C(OH)<sub>2</sub>–Y. These are electronic energies, with no zero-point, thermal or entropy terms; compare them with each other, not with zero. "
       "“Potential over the faces” is the mean surface potential within 1.9 Å of the two points 1.6 Å above and below the carbonyl carbon, along the normal to the plane of its three bonded neighbors, as in Chapter 19.</p>"
       "<p>C=O stretching frequencies are harmonic frequencies from the analytic B3LYP/6-31G* Hessian at the same geometries, scaled by 0.9614 (Scott and Radom, 1996), the same factor as the Chapter 12 IR figure (NIST CCCBDB gives 0.960 ± 0.022 for this method). "
       "The C=O modes were picked out as the modes between 1500 and 2100 cm<sup>−1</sup> that stretch a C=O bond most. "
       + (f"Of these, {', '.join(NAME[k] for k in nimag)} had an imaginary frequency at its optimized geometry; its C=O stretches are reported as computed. " if nimag else "Every molecule with computed frequencies is a minimum (no imaginary frequency); acetic anhydride was re-optimized from a twisted start, after the first optimization stopped at the planar saddle point. ")
       + "The textbook's IR values are typical measured values for the liquids or solutions, so an offset from single gas-phase molecules is expected.</p>")
index = {"title": "Carboxylic acid derivatives, computed", "where": "Live figure for Sections 21.2 and 21.10",
         "caption": "<b>Live figure.</b> The reactivity maps of five acid derivatives, the energy of their addition step, and their computed C=O stretches beside the textbook's IR table.",
         "credit": "An original companion figure for Chapter 21 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
records(M, os.path.join(HERE, "acyl21_records"))
for k, f in FQ.items():   # the harmonic-frequency results too
    json.dump(f, open(os.path.join(HERE, "acyl21_records", k + "_freq.json"), "w"), ensure_ascii=False)
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Carboxylic Acid Derivatives")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"][:1500])
for v in v2["variants"]: print("  var", v["label"], "|", v.get("text", "")[:900])
print("R2", r2, "mean dev", mdev, "imag", nimag)
