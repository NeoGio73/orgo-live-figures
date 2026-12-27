"""Package the computed charge maps (ESP_IN/<key>.json from compute.py) into the
two figures' data files, and measure the potentials quoted in each view's text.

Writes ../esp_data.js (Chapter 15 views) and ../../../ch14/charge-maps/esp_data.js
(Chapter 14 views), and esp_records/<key>.json (results without the surfaces).
Regional values: the mean electrostatic potential (kJ/mol for a +1 charge) of
the surface vertices within 1.9 Å of a point, such as a bond's midpoint or the
point 1.6 Å above a ring's center.  Each view's color scale is set from its own
molecules (the 2nd–98th percentile of their surface values, symmetric about 0).
Run: ESP_IN=/path/to/esp_data python3 export.py
"""
import base64, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.environ.get("ESP_IN", os.path.join(HERE, "esp_data"))
HART = 2625.4996
M = {}


def load(k):
    d = json.load(open(os.path.join(IN, k + ".json")))
    s = d["surface"]
    p = np.frombuffer(base64.b64decode(s["p"]), dtype="<i2").reshape(-1, 3) * 8.0 / 32767
    e = np.frombuffer(base64.b64decode(s["esp"]), dtype="<i2") / 40000 * HART
    d["_v"], d["_e"] = p, e
    d["_X"] = np.array([a["xyz"] for a in d["atoms"]])
    d["_el"] = [a["el"] for a in d["atoms"]]
    nb = {i: [] for i in range(len(d["atoms"]))}
    for i, j, r in d["bonds"]:
        nb[i].append(j); nb[j].append(i)
    d["_nb"] = nb
    M[k] = d
    return d


def near(d, pt, r=1.9):
    m = np.linalg.norm(d["_v"] - pt, axis=1) < r
    return float(d["_e"][m].mean()) if m.any() else float("nan")


def mid(d, i, j): return (d["_X"][i] + d["_X"][j]) / 2


def above(d, idx, h=1.6):
    c = d["_X"][idx].mean(0)
    return near(d, c + np.array([0, 0, h])), near(d, c - np.array([0, 0, h]))


def heavy(d, el=None): return [i for i, e in enumerate(d["_el"]) if e != "H" and (el is None or e == el)]
def nH(d, i): return sum(1 for j in d["_nb"][i] if d["_el"][j] == "H")
def cc(d): return [(i, j) for i, j, r in d["bonds"] if d["_el"][i] != "H" and d["_el"][j] != "H"]
def blen(d, i, j): return float(np.linalg.norm(d["_X"][i] - d["_X"][j]))
def sg(x): return f"{x:+.2f}".replace("-", "−")
def kj(x): return f"{'−' if x < 0 else '+'}{abs(round(x))} kJ/mol"


def rng(keys):
    v = np.concatenate([M[k]["_e"] for k in keys])
    lo, hi = np.percentile(v, 2), np.percentile(v, 98)
    if lo > 0: return hi / HART            # cation: all positive
    if hi < 0: return -lo / HART           # anion: all negative
    return max(-lo, hi) / HART


def where_min(d):
    i = int(np.argmin(d["_e"])); p = d["_v"][i]
    a = int(np.argmin([np.linalg.norm(p - x) if e != "H" else 99 for x, e in zip(d["_X"], d["_el"])]))
    return d["_el"][a], a, float(d["_e"][i])


def where_max(d):
    i = int(np.argmax(d["_e"])); p = d["_v"][i]
    a = int(np.argmin([np.linalg.norm(p - x) for x in d["_X"]]))
    owner = a if d["_el"][a] != "H" else d["_nb"][a][0]
    return d["_el"][a], d["_el"][owner], float(d["_e"][i])


def analyze():
    T = {}
    # 14.4 butadiene vs 1,4-pentadiene: potential over the C2–C3 bond
    b, p = M["butadiene"], M["pentadiene"]
    def chain(d):   # carbons in chain order
        cs = heavy(d, "C"); ends = [c for c in cs if sum(1 for j in d["_nb"][c] if d["_el"][j] == "C") == 1]
        order = [ends[0]]
        while len(order) < len(cs):
            nxt = [j for j in d["_nb"][order[-1]] if d["_el"][j] == "C" and j not in order]; order.append(nxt[0])
        return order
    cb, cp = chain(b), chain(p)
    T["b23"], T["b12"] = near(b, mid(b, cb[1], cb[2])), near(b, mid(b, cb[0], cb[1]))
    T["p23"], T["p12"] = near(p, mid(p, cp[1], cp[2])), near(p, mid(p, cp[0], cp[1]))
    T["b23len"], T["p23len"] = blen(b, cb[1], cb[2]) * 100, blen(p, cp[1], cp[2]) * 100
    # 14.5 allylic cation: CH2 end, middle CH, CH(CH3) end
    a = M["allylcation"]; ca = heavy(a, "C")
    ch2 = [c for c in ca if nH(a, c) == 2][0]
    me = [c for c in ca if nH(a, c) == 3][0]
    c3 = [j for j in a["_nb"][me] if a["_el"][j] == "C"][0]
    c2 = [c for c in ca if c not in (ch2, me, c3)][0]
    T["a_c1"], T["a_c2"], T["a_c3"], T["a_me"] = [near(a, a["_X"][i]) for i in (ch2, c2, c3, me)]
    T["a_q"] = {n: a["iao_charges"][i] for n, i in (("C1", ch2), ("C2", c2), ("C3", c3))}
    # 14.9 C=C of ethylene, propenal, propenenitrile
    for k in ("ethylene", "propenal", "propenenitrile"):
        d = M[k]; dbl = [(i, j) for i, j in cc(d) if d["_el"][i] == "C" and d["_el"][j] == "C" and blen(d, i, j) < 1.37][0]
        T["cc_" + k] = near(d, mid(d, *dbl))
    # 15.3 localized vs delocalized: over short vs long ring bonds
    for k in ("cyclobutadiene", "benzene", "cot"):
        d = M[k]; bs = [(i, j) for i, j in cc(d)]
        L = sorted(bs, key=lambda t: blen(d, *t))
        sh, lg = L[: len(L) // 2], L[len(L) // 2:]
        T[k + "_short"] = (np.mean([near(d, mid(d, *t)) for t in sh]), np.mean([blen(d, *t) for t in sh]) * 100)
        T[k + "_long"] = (np.mean([near(d, mid(d, *t)) for t in lg]), np.mean([blen(d, *t) for t in lg]) * 100)
    T["cot_planar"] = M["cot"]["max_out_of_plane_A"]
    # 15.4 benzene
    bz = M["benzene"]; T["bz_face"] = above(bz, heavy(bz))[0]; T["bz_max"] = float(bz["_e"].max())
    # 15.8 ions: spread over ring carbons
    for k in ("cpanion", "tropylium"):
        d = M[k]; vals = [near(d, d["_X"][i], 2.0) for i in heavy(d, "C")]
        T[k + "_spread"] = (min(vals), max(vals))
    # 15.9 / 15.10 heterocycles
    for k in ("pyridine", "pyrimidine", "pyrrole", "imidazole"):
        T[k + "_min"] = where_min(M[k]); T[k + "_max"] = where_max(M[k])
        T[k + "_face"] = above(M[k], heavy(M[k]))[0]
    # 15.11 naphthalene: each ring's face
    n = M["naphthalene"]; cs = heavy(n, "C"); X = n["_X"]
    left = [i for i in cs if X[i][0] < -0.1] + [i for i in cs if abs(X[i][0]) < 0.1]
    right = [i for i in cs if X[i][0] > 0.1] + [i for i in cs if abs(X[i][0]) < 0.1]
    T["n_left"], T["n_right"] = above(n, left)[0], above(n, right)[0]
    # [18]annulene: inner vs outer H
    if "annulene18" not in M:
        return T
    an = M["annulene18"]; Hs = [i for i, e in enumerate(an["_el"]) if e == "H"]
    r = {i: np.linalg.norm(an["_X"][i][:2]) for i in Hs}
    inner = [i for i in Hs if r[i] < 3.0]; outer = [i for i in Hs if r[i] >= 3.0]
    T["an_inner_n"], T["an_outer_n"] = len(inner), len(outer)
    T["an_face"] = above(an, heavy(an))[0]
    T["an_inner_H"] = np.mean([near(an, an["_X"][i], 1.6) for i in inner])
    T["an_outer_H"] = np.mean([near(an, an["_X"][i], 1.6) for i in outer])
    T["an_planar"] = an["max_out_of_plane_A"]
    cl = [blen(an, i, j) for i, j in cc(an)]; T["an_bonds"] = (min(cl) * 100, max(cl) * 100)
    return T


def sets(T):
    q = T["a_q"]
    ch14 = [
        {"id": "14.4", "tab": "Figure 14.4", "sub": "conjugated vs not", "mols": ["butadiene", "pentadiene"],
         "title": "1,3-Butadiene and 1,4-pentadiene",
         "text": f"The textbook's Figure 14.4 compares these two dienes to show extra electron density over the central C2–C3 bond of conjugated 1,3-butadiene. The cleanest computed sign is the bond length: butadiene's C2–C3 bond is {T['b23len']:.0f} pm, against {T['p23len']:.0f} pm for the C2–C3 single bond of 1,4-pentadiene, whose double bonds are not conjugated. The surface tells the same story more loosely: averaged over the region around the C2–C3 bond, the potential is {kj(T['b23'])} in butadiene against {kj(T['p23'])} in 1,4-pentadiene, but in butadiene that region also takes in the edges of both neighboring C=C bonds ({kj(T['b12'])} over a C=C), so the number overstates how much extra density sits on C2–C3 itself. Look at the colors over the middle bond in each molecule."},
        {"id": "14.5", "tab": "Figure 14.5", "sub": "allylic cation", "mols": ["allylcation"],
         "title": "The allylic carbocation from H⁺ and 1,3-butadiene",
         "relative": True,
         "text": f"The whole ion is positive, so here the colors show each region <i>relative to the ion's median</i> surface potential (blue: more positive than the median). Computed surface potential near each carbon: C1 (the CH₂ end) {kj(T['a_c1'])}, C2 (middle) {kj(T['a_c2'])}, C3 (the end next to CH₃) {kj(T['a_c3'])}, and the CH₃ group {kj(T['a_me'])}. The two ends, C1 and C3, are more positive than the middle carbon, C2, as the resonance forms predict. (Partial charges on the carbon atoms alone point the same way, C2 being the least positive: C1 {sg(q['C1'])}, C2 {sg(q['C2'])}, C3 {sg(q['C3'])} e. Counted with their hydrogens the order of C1 and C3 reverses, because C1 carries two H; the surface potentials above follow the book: C3 is the more positive end.)"},
        {"id": "14.9", "tab": "Figure 14.9", "sub": "dienophiles", "mols": ["ethylene", "propenal", "propenenitrile"],
         "title": "Ethylene, propenal and propenenitrile",
         "text": f"Figure 14.9 shows that an electron-withdrawing C=O or C≡N group makes the C=C carbons less electron-rich, which is what makes propenal and propenenitrile good dienophiles. Computed potential over the C=C bond: ethylene {kj(T['cc_ethylene'])}, propenal {kj(T['cc_propenal'])}, propenenitrile {kj(T['cc_propenenitrile'])}. The electron-rich (red) region in the two dienophiles has moved onto the O and the N."},
    ]
    s3 = lambda k: f"{T[k + '_short'][1]:.0f} pm bonds {kj(T[k + '_short'][0])}, {T[k + '_long'][1]:.0f} pm bonds {kj(T[k + '_long'][0])}"
    ch15 = [
        {"id": "15.4", "tab": "Figure 15.4", "sub": "benzene", "mols": ["benzene"], "title": "Benzene",
         "text": f"The six π electrons make both faces of the ring electron-rich (red), {kj(T['bz_face'])} over the center of the ring, and the hydrogens around the rim are electron-poor (blue, up to {kj(T['bz_max'])}). The color is the same over every C–C bond: all six bonds are equal."},
        {"id": "15.3", "tab": "Section 15.3", "sub": "4 · 6 · 8 π e⁻", "mols": ["cyclobutadiene", "benzene", "cot"],
         "title": "Cyclobutadiene, benzene and cyclooctatetraene",
         "text": f"The textbook shows charge maps of all three. Compare the surface over the shorter and the longer ring bonds. Cyclobutadiene: {s3('cyclobutadiene')}; its electrons sit in two double bonds. Benzene: all six bonds {T['benzene_short'][1]:.0f} pm, with {kj(T['benzene_short'][0])} and {kj(T['benzene_long'][0])} over them (the small difference is sampling noise). Cyclooctatetraene: {s3('cot')}; it is tub-shaped (atoms up to {T['cot_planar']:.2f} Å out of a flat plane), with ordinary double and single bonds."},
        {"id": "15.8", "tab": "Figure 15.8", "sub": "aromatic ions", "mols": ["cpanion", "tropylium"],
         "title": "Cyclopentadienyl anion and cycloheptatrienyl cation",
         "text": f"Each ion's charge is spread evenly around its ring: the anion's map is red over both ring faces (paler toward the hydrogens) and the cation's blue. Near each ring carbon the potential varies only from {kj(T['cpanion_spread'][0])} to {kj(T['cpanion_spread'][1])} in the anion, and from {kj(T['tropylium_spread'][0])} to {kj(T['tropylium_spread'][1])} in the cation."},
        {"id": "15.9", "tab": "Figure 15.9", "sub": "pyridine · pyrimidine", "mols": ["pyridine", "pyrimidine"],
         "title": "Pyridine and pyrimidine",
         "text": f"The most electron-rich spot is in the plane of the ring at each nitrogen ({kj(T['pyridine_min'][2])} in pyridine, {kj(T['pyrimidine_min'][2])} in pyrimidine): the lone pair in an sp² orbital that is not part of the π system. Over the center of each ring the potential is {kj(T['pyridine_face'])} in pyridine and {kj(T['pyrimidine_face'])} in pyrimidine: much less electron-rich than benzene's face (Figure 15.4 view), and in pyrimidine not electron-rich at all."},
        {"id": "15.10", "tab": "Figure 15.10", "sub": "pyrrole · imidazole", "mols": ["pyrrole", "imidazole"],
         "title": "Pyrrole and imidazole",
         "text": f"In pyrrole the nitrogen's lone pair is part of the π system, so there is no electron-rich spot in the plane at N; instead the faces of the ring are electron-rich ({kj(T['pyrrole_face'])} over the center), and the N–H hydrogen is the most electron-poor point ({kj(T['pyrrole_max'][2])}). Imidazole has both kinds of nitrogen: its most electron-rich spot ({kj(T['imidazole_min'][2])}) is at the pyridine-like N, in the plane, and its most electron-poor ({kj(T['imidazole_max'][2])}) at the N–H."},
        {"id": "15.11", "tab": "Figure 15.11", "sub": "naphthalene", "mols": ["naphthalene"], "title": "Naphthalene",
         "text": f"Both faces of both rings are electron-rich: {kj(T['n_left'])} and {kj(T['n_right'])} over the centers of the two rings. The two values are equal by symmetry, so they can't by themselves show whether the 10 π electrons are shared by the whole ring system; the book's resonance forms and equal-looking map are the argument."},
    ] + ([] if "an_face" not in T else [
        {"id": "15.7", "tab": "Section 15.7", "sub": "[18]annulene", "mols": ["annulene18"], "title": "[18]annulene",
         "text": f"An 18 π-electron ring with {T['an_inner_n']} hydrogens inside and {T['an_outer_n']} outside. Computed ring bonds range from {T['an_bonds'][0]:.0f} to {T['an_bonds'][1]:.0f} pm, and the largest out-of-plane distance is {T['an_planar']:.2f} Å. Surface potential: {kj(T['an_inner_H'])} near the inside hydrogens, {kj(T['an_outer_H'])} near the outside ones. The textbook's point about this molecule is its NMR spectrum (inside H at −3.0 δ, outside at 9.3 δ), which the ring current explains."},
    ])
    ch15 = [s for s in ch15 if all(k in M for k in s["mols"])]
    for s in ch14 + ch15:
        if s.get("relative"):
            v = M[s["mols"][0]]["_e"]; med = float(np.median(v))
            s["offset"] = round(med / HART, 5); s["range"] = round(float(np.percentile(np.abs(v - med), 98)) / HART, 4)
        else:
            s["range"] = round(rng(s["mols"]), 4)
    return ch14, ch15


def write(path, sets_, title, where, caption, credit):
    keys = sorted({k for s in sets_ for k in s["mols"]})
    mols = {}
    for k in keys:
        d = M[k]
        mols[k] = {x: d[x] for x in ("name", "charge", "atoms", "bonds", "dipole_D", "esp_min_au", "esp_max_au", "surface")}
        mols[k]["bonds"] = [[i, j] for i, j, r in d["bonds"]]
    data = {"title": title, "where": where, "caption": caption, "credit": credit, "sets": sets_, "mols": mols}
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write("window.ESP_DATA=" + json.dumps(data, ensure_ascii=False, separators=(",", ":")) + ";\n")
    print("wrote", path, round(os.path.getsize(path) / 1024), "KB")


if __name__ == "__main__":
    for f in sorted(os.listdir(IN)):
        if f.endswith(".json"): load(f[:-5])
    T = analyze()
    for k, v in T.items(): print(k, v)
    ch14, ch15 = sets(T)
    BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
    write(os.path.join(HERE, "..", "..", "..", "ch14", "charge-maps", "esp_data.js"), ch14, "Charge maps, computed: Chapter 14",
          "Live figure for Figures 14.4, 14.5 and 14.9: electrostatic potential maps",
          "<b>Live figure.</b> Computed charge maps for the molecules in the textbook's Figures 14.4, 14.5 and 14.9. Pick a figure; the molecules in it share one color scale, red for electron-rich and blue for electron-poor, so they can be compared directly.",
          "An original companion figure for Figures 14.4, 14.5 and 14.9 of " + BOOK)
    write(os.path.join(HERE, "..", "esp_data.js"), ch15, "Charge maps, computed: Chapter 15",
          "Live figure for Figures 15.4 and 15.8–15.11 and the charge maps of Section 15.3",
          "<b>Live figure.</b> Computed charge maps for the molecules in the textbook's Chapter 15 figures: benzene, cyclobutadiene and cyclooctatetraene, the aromatic ions, pyridine, pyrimidine, pyrrole, imidazole and naphthalene. The molecules in one view share one color scale, red for electron-rich and blue for electron-poor.",
          "An original companion figure for Figures 15.4 and 15.8–15.11 and the charge maps in Section 15.3 of " + BOOK)
    os.makedirs(os.path.join(HERE, "esp_records"), exist_ok=True)
    for k, d in M.items():
        rec = {x: v for x, v in d.items() if not x.startswith("_") and x != "surface"}
        json.dump(rec, open(os.path.join(HERE, "esp_records", k + ".json"), "w"), indent=0)
