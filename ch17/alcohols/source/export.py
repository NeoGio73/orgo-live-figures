"""Package the computed acids, conjugate bases and chlorides (ACID_OUT/<key>.json from
compute.py) for the Chapter 17 live figure and for the Section 17.1-17.3 page.

Writes
  ../data/index.js            the views, energies and the pKa comparison (small; loads first)
  ../data/<view>.js           each 3D view's molecules with their surfaces (loaded when shown)
  ../../learn-17-properties/source/acid_summary.json   dE and pKa for every acid
  acid_records/<key>.json     results without the surfaces

dE(HA) = E(A-) - E(HA), in kJ/mol: the energy to take H+ off the acid, leaving out the
energy of the bare proton (the same for every acid). Shown relative to water's.
Run: ACID_OUT=/path/to/acid_data python3 export.py
"""
import base64, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.environ.get("ACID_OUT", os.path.join(HERE, "acid_data"))
OUT = os.path.join(HERE, "..", "data")
HART = 2625.4996
RT10 = 8.314462618e-3 * 298.15 * np.log(10)   # kJ/mol per pKa unit at 25 °C (5.71)
ORDER = ["tBuOH", "EtOH", "H2O", "MeOH", "TFE", "pNH2", "MeSH", "pMe", "PhOH", "pCl", "pNO2"]
NAME = {"tBuOH": "tert-butyl alcohol", "EtOH": "ethanol", "H2O": "water", "MeOH": "methanol", "TFE": "2,2,2-trifluoroethanol",
        "pNH2": "p-aminophenol", "MeSH": "methanethiol", "pMe": "p-methylphenol", "PhOH": "phenol", "pCl": "p-chlorophenol",
        "pNO2": "p-nitrophenol"}
SHORT = {"tBuOH": "(CH₃)₃COH", "EtOH": "CH₃CH₂OH", "H2O": "HOH", "MeOH": "CH₃OH", "TFE": "CF₃CH₂OH", "pNH2": "p-aminophenol",
         "MeSH": "CH₃SH", "pMe": "p-methylphenol", "PhOH": "phenol", "pCl": "p-chlorophenol", "pNO2": "p-nitrophenol"}
PKA = {"tBuOH": 18.00, "EtOH": 16.00, "H2O": 15.74, "MeOH": 15.54, "TFE": 12.43, "pNH2": 10.46, "MeSH": 10.3,
       "pMe": 10.17, "PhOH": 9.89, "pCl": 9.38, "pNO2": 7.15}   # Table 17.1
KIND = {"tBuOH": "alcohol", "EtOH": "alcohol", "H2O": "water", "MeOH": "alcohol", "TFE": "alcohol", "MeSH": "thiol",
        "pNH2": "phenol", "pMe": "phenol", "PhOH": "phenol", "pCl": "phenol", "pNO2": "phenol"}
BASE_NAME = {"MeOH": "methoxide", "PhOH": "phenoxide", "pNO2": "p-nitrophenoxide", "tBuOH": "tert-butoxide", "EtOH": "ethoxide"}
M = {}


def unpack(s, dt): return np.frombuffer(base64.b64decode(s), dtype=dt)
def b64(a): return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()


def load(k):
    d = json.load(open(os.path.join(IN, k + ".json")))
    if "verts" in d:
        d["_v"] = unpack(d["verts"], "<f4").reshape(-1, 3)
        d["_f"] = unpack(d["faces"], "<u4").reshape(-1, 3)
        d["_e"] = unpack(d["esp"], "<f4")
    M[k] = d


def surf(d):
    if np.abs(d["_v"]).max() > 8: raise SystemExit(f"{d['key']}: surface reaches past 8 Å from the center")
    p = np.clip(np.round(d["_v"] * 32767 / 8), -32767, 32767).astype("<i2")
    w = 2 if len(d["_v"]) < 65536 else 4
    e = np.clip(np.round(d["_e"] * 40000), -32767, 32767).astype("<i2")
    return {"p": b64(p), "i": b64(d["_f"].astype("<u2" if w == 2 else "<u4")), "w": w, "esp": b64(e)}


def r0(x): return int(np.sign(x) * np.floor(abs(x) + 0.5))
def kj(x):
    n = r0(x)
    return f"{'−' if n < 0 else '+' if n > 0 else ''}{abs(n)} kJ/mol"


def bond(d, a, b):
    """Length (Å) of the first bond between elements a and b."""
    el = [x["el"] for x in d["atoms"]]
    for i, j, r in d["bonds"]:
        if {el[i], el[j]} == {a, b}: return round(r, 3)


def mol_entry(k, name):
    d = M[k]
    return {"name": name, "charge": d["charge"], "atoms": d["atoms"], "bonds": [[i, j] for i, j, r in d["bonds"]],
            "esp_min_au": d.get("esp_min_au"), "esp_max_au": d.get("esp_max_au"), "surface": surf(d)}


def near_el(d, el, r=1.9):
    """Mean surface potential (kJ/mol) within r Å of the atoms of element el."""
    X = np.array([a["xyz"] for a in d["atoms"]]); idx = [i for i, a in enumerate(d["atoms"]) if a["el"] == el]
    m = np.zeros(len(d["_v"]), bool)
    for i in idx: m |= np.linalg.norm(d["_v"] - X[i], axis=1) < r
    return float(d["_e"][m].mean()) * HART


def main():
    for f in sorted(os.listdir(IN)):
        if f.endswith(".json"): load(f[:-5])
    have = [k for k in ORDER if k in M and k + "_base" in M]
    missing = [k for k in ORDER if k not in have]
    if missing: print("missing:", missing)
    acids = []
    for k in have:
        w = (M[k + "_base"]["energy_water_hartree"] - M[k]["energy_water_hartree"]) * HART
        g = (M[k + "_base"]["energy_hartree"] - M[k]["energy_hartree"]) * HART
        acids.append({"key": k, "name": NAME[k], "short": SHORT[k], "kind": KIND[k], "pKa": PKA[k], "w": w, "g": g})
    A = {a["key"]: a for a in acids}
    w0 = A["H2O"]
    for a in acids:
        a["dE_w"] = r0(a["w"] - w0["w"]); a["dE_g"] = r0(a["g"] - w0["g"]); a["abs_w"] = r0(a["w"]); a["abs_g"] = r0(a["g"])
    oh = [a for a in acids if a["kind"] != "thiol"]
    x = np.array([a["w"] for a in oh]); y = np.array([a["pKa"] for a in oh])
    b, a0 = np.polyfit(x, y, 1); pred = a0 + b * x; r2 = 1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    for a in acids: a["pKa_fit"] = round(float(a0 + b * a["w"]), 1)
    spread = 1 / b / RT10    # computed kJ/mol per measured pKa unit, over the ideal 5.71
    rms = float(np.sqrt(((pred - y) ** 2).mean()))
    w_ref = [t for t in acids if t["key"] == "H2O"][0]["w"]
    fit = {"slope_kj_per_pka": round(float(1 / b), 2), "ideal_kj_per_pka": round(float(RT10), 2), "spread": round(float(spread), 2), "r2": round(float(r2), 3),
           "rms_pka": round(rms, 2), "n": len(oh), "line": [[p, round(float((p - a0) / b - w_ref), 1)] for p in (6.0, 19.0)]}
    print("fit", fit)
    for a in acids: print(f"{a['key']:6s} pKa {a['pKa']:5.2f} dE_w {a['dE_w']:+5d} dE_g {a['dE_g']:+5d} fit pKa {a['pKa_fit']}")
    gas_al = sorted([a for a in acids if a["key"] in ("tBuOH", "EtOH", "MeOH", "H2O")], key=lambda a: a["g"])
    wat_al = sorted([a for a in acids if a["key"] in ("tBuOH", "EtOH", "MeOH", "H2O")], key=lambda a: a["w"])
    ms = A.get("MeSH")

    views = []
    views.append({"id": "scale", "kind": "plot", "tab": "Table 17.1", "sub": "acidity, computed",
                  "title": "How hard is it to take H⁺ off?",
                  "text": (f"Each point is one acid of Table 17.1: across, its measured pK<sub>a</sub>; up, the computed energy to remove H⁺ in water, relative to water's. "
                           f"The O–H acids fall close to one line (R² = {fit['r2']}). The five phenols come out in exactly the measured order, and the alcohols are much harder to deprotonate than the phenols, with tert-butyl alcohol the hardest of all. "
                           f"But its spread is too large. One pK<sub>a</sub> unit is {fit['ideal_kj_per_pka']} kJ/mol at 25 °C; the computed energies change by about {fit['slope_kj_per_pka']:.0f} kJ/mol per measured unit, "
                           f"about {fit['spread']:.0f} times as much. Most of the excess comes from the phenols; possible reasons include water modeled as a continuous medium, which can't form the hydrogen bonds real water gives each anion, and the use of electronic energies at single gas-phase geometries. "
                           f"The fine detail is beyond it: methanol and ethanol come out the same, and water comes out stronger than both (its 15.74 includes water's own concentration; on the other common convention it is 14.0, so the measured order of water and methanol is itself a matter of convention). "
                           + (f"Methanethiol (open circle), an S–H acid, is left out of the fit, which is for O–H acids; it would sit about as close to the line as the others (fitted pK<sub>a</sub> {round(float(a0 + b * A['MeSH']['w']), 1)} against a measured {PKA['MeSH']}). " if ms else "")
                           + "Switch to the gas phase to see the alcohols' order turn around.")})
    views.append({"id": "MeOH", "kind": "neutral", "tab": "Figure 17.2", "sub": "methanol", "mols": ["MeOH"],
                  "title": "Methanol's charge map",
                  "text": (f"The hydrogen of –OH is the most positive spot on the surface ({kj(M['MeOH']['esp_max_au'] * HART)}), and the region over oxygen's lone pairs is the most negative "
                           f"({kj(M['MeOH']['esp_min_au'] * HART)}). That pairing, a positive H next to a negative O on a neighbor, is a hydrogen bond, and it is why alcohols boil so much higher than alkanes of similar size.")})
    an = [k for k in ("MeOH", "PhOH", "pNO2") if k + "_base" in M]
    if len(an) == 3:
        o = {k: near_el(M[k + "_base"], "O") for k in an}
        # the anionic oxygen: for p-nitrophenoxide, the phenoxide O (bonded to C)
        def o_min(k):
            d = M[k + "_base"]; X = np.array([a["xyz"] for a in d["atoms"]]); el = [a["el"] for a in d["atoms"]]
            nb = {i: [] for i in range(len(el))}
            for i, j, r in d["bonds"]: nb[i].append(j); nb[j].append(i)
            oc = [i for i in range(len(el)) if el[i] == "O" and any(el[j] == "C" for j in nb[i])][0]
            m = np.linalg.norm(d["_v"] - X[oc], axis=1) < 1.9
            return float(d["_e"][m].mean()) * HART
        om = {k: o_min(k) for k in an}
        print("potential near the anion's O", {k: round(v) for k, v in om.items()})
        def qs(k, base=True):
            d = M[k + "_base"] if base else M[k]; el = [a["el"] for a in d["atoms"]]; q = d["iao_charges"]; nb = {i: [] for i in range(len(el))}
            for i, j, r in d["bonds"]: nb[i].append(j); nb[j].append(i)
            oc = [i for i in range(len(el)) if el[i] == "O" and any(el[j] == "C" for j in nb[i])][0]
            no2 = [i for i in range(len(el)) if el[i] in ("N", "O") and i != oc]
            ch = [i for i in range(len(el)) if el[i] in ("C", "H")]
            return q[oc], sum(q[i] for i in ch), sum(q[i] for i in no2)
        Q = {k: qs(k) for k in an}
        def c(x): return f"{x:+.2f}".replace("-", "−")
        views.append({"id": "PhO", "kind": "relative", "tab": "Figure 17.3", "sub": "alkoxide, phenoxides", "mols": [k + "_base" for k in an],
                      "aliases": {"MeO": "MeOH_base", "pNO2": "pNO2_base"},
                      "title": "Methoxide, phenoxide and p-nitrophenoxide",
                      "text": (f"Each anion is negative all over, so the three share a relative color scale: red is more negative than their middle value, blue less negative. "
                               f"In methoxide the charge is packed onto oxygen (partial charge {c(Q['MeOH'][0])}), and its oxygen end is the deepest red in the view. "
                               f"In phenoxide resonance spreads it over the ring: oxygen carries {c(Q['PhOH'][0])} e and the ring's carbons and hydrogens {c(Q['PhOH'][1])} e between them. "
                               f"In p-nitrophenoxide oxygen keeps only {c(Q['pNO2'][0])} e; the nitro group holds {c(Q['pNO2'][2])} e, about {c(Q['pNO2'][2] - qs('pNO2', False)[2])} e more than in neutral p-nitrophenol. "
                               f"The more the charge is spread, the more stable the anion and the stronger the acid: pK<sub>a</sub> {PKA['MeOH']}, {PKA['PhOH']} and {PKA['pNO2']}.")})
    if "TMSCl" in M and "tBuCl" in M:
        sicl, ccl = bond(M["TMSCl"], "Si", "Cl"), bond(M["tBuCl"], "C", "Cl"); sic, cc = bond(M["TMSCl"], "Si", "C"), bond(M["tBuCl"], "C", "C")
        qsi = [q for q, a in zip(M["TMSCl"]["iao_charges"], M["TMSCl"]["atoms"]) if a["el"] == "Si"][0]
        el = [a["el"] for a in M["tBuCl"]["atoms"]]; nb = {i: 0 for i in range(len(el))}
        for i, j, r in M["tBuCl"]["bonds"]:
            if el[i] == "C" and el[j] == "C": nb[i] += 1; nb[j] += 1
        qc = M["tBuCl"]["iao_charges"][max(nb, key=nb.get)]
        views.append({"id": "TMS", "kind": "neutral", "tab": "Protection", "sub": "Si vs C", "mols": ["TMSCl", "tBuCl"],
                      "bonds": {"TMSCl": {"Si–Cl": sicl, "Si–C": sic}, "tBuCl": {"C–Cl": ccl, "C–C": cc}},
                      "title": "Chlorotrimethylsilane and tert-butyl chloride",
                      "text": (f"Silicon sits below carbon in the periodic table, and its bonds are longer: computed Si–C {sic} Å against C–C {cc} Å, and Si–Cl {sicl} Å against C–Cl {ccl} Å. "
                               f"The three methyl groups are held farther from the center, so the back of the silicon is more open, and silicon also carries a larger positive charge ({qsi:+.2f} e against {qc:+.2f} e on the central carbon). "
                               "The book's reason is the first: silicon's longer bonds leave little steric hindrance, so an alkoxide can attack silicon in an S<sub>N</sub>2-like reaction to make a TMS ether (Section 17.8), while tert-butyl chloride is far too crowded for S<sub>N</sub>2.").replace("-0", "−0")})
    names = {"MeOH": "methanol", "TMSCl": "chlorotrimethylsilane", "tBuCl": "tert-butyl chloride"}
    for k in an: names[k + "_base"] = BASE_NAME[k]
    files = {}
    for v in views:
        if v["kind"] == "plot": continue
        allv = np.concatenate([M[k]["_e"] for k in v["mols"]])
        if v["kind"] == "relative":
            med = float(np.median(allv)); v["relative"] = True; v["offset"] = round(med, 5); v["range"] = round(float(np.percentile(np.abs(allv - med), 98)), 4)
        else:
            v["range"] = round(float(max(-np.percentile(allv, 2), np.percentile(allv, 98))), 4)
        files[v["id"]] = {k: mol_entry(k, names[k]) for k in v["mols"]}
        v["info"] = {k: {x: files[v["id"]][k][x] for x in ("name", "charge", "esp_min_au", "esp_max_au")} for k in v["mols"]}
    os.makedirs(OUT, exist_ok=True)
    BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
    method = M["MeOH"]["method"]
    index = {"title": "Alcohols and phenols, computed", "where": "Live figure for Sections 17.2 and 17.8",
             "caption": "<b>Live figure.</b> The acids of Table 17.1 computed in water and in the gas phase, the charge maps of Figures 17.2 and 17.3, and the silyl chloride used to protect alcohols.",
             "credit": "An original companion figure for Chapter 17 of " + BOOK,
             "acids": acids, "fit": fit, "views": views, "method": method,
             "gas_order": [a["key"] for a in gas_al], "water_order": [a["key"] for a in wat_al]}
    for a in index["acids"]:
        for x in ("w", "g"): a.pop(x)
    with open(os.path.join(OUT, "index.js"), "w") as f:
        f.write("window.AL_DATA=" + json.dumps(index, ensure_ascii=False, separators=(",", ":")) + ";\n")
    for vid, mols in files.items():
        p = os.path.join(OUT, vid + ".js")
        with open(p, "w") as f:
            f.write("(window.AL_MOLS=window.AL_MOLS||{})[" + json.dumps(vid) + "]=" + json.dumps(mols, ensure_ascii=False, separators=(",", ":")) + ";\n")
        print("wrote", os.path.relpath(p, HERE), round(os.path.getsize(p) / 1024), "KB")
    summ = {"method": method + "; electronic energies; dE = E(A⁻) − E(HA), relative to water", "fit": fit,
            "acids": {a["key"]: {x: a[x] for x in ("pKa", "dE_w", "dE_g", "pKa_fit")} for a in index["acids"]}}
    json.dump(summ, open(os.path.join(HERE, "..", "..", "learn-17-properties", "source", "acid_summary.json"), "w"), ensure_ascii=False, indent=1)
    os.makedirs(os.path.join(HERE, "acid_records"), exist_ok=True)
    for k, d in M.items():
        json.dump({x: v for x, v in d.items() if not x.startswith("_") and x not in ("verts", "faces", "esp")},
                  open(os.path.join(HERE, "acid_records", k + ".json"), "w"), indent=0)


if __name__ == "__main__":
    main()
