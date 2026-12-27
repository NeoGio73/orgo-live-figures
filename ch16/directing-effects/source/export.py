"""Package the computed arenium ions (DIR_OUT/<key>.json from compute.py) for the
directing-effects figure and for the Section 16.4-16.5 page.

Writes
  ../data/index.js            the views, energies and charges (small; loads first)
  ../data/<view>.js           each view's molecules with their surfaces (loaded when shown)
  ../../learn-16-effects/source/dir_summary.json   dE for every group and site
  dir_records/<key>.json      results without the surfaces

dE = [E(ion) - E(C6H5Y)] - [E(C6H7+) - E(C6H6)], in kJ/mol: negative when that
site of C6H5Y takes H+ more easily than benzene does, positive when less easily.
Arenium-ion views are colored relative to the median surface potential of their
three ions (the ions are positive all over); the Figure 16.13 view uses one
symmetric scale for its four neutral molecules (2nd-98th percentile).
Run: DIR_OUT=/path/to/dir_data python3 export.py
"""
import base64, json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.environ.get("DIR_OUT", os.path.join(HERE, "dir_data"))
WATER = os.environ.get("SOLV_OUT", os.path.join(HERE, "dir_water"))
OUT = os.path.join(HERE, "..", "data")
HART = 2625.4996
ORDER = ["CH3", "OH", "Cl", "Br", "CHO", "CN", "COOH", "NO2"]
LABEL = {"H": "H", "CH3": "–CH₃", "OH": "–OH", "Cl": "–Cl", "Br": "–Br", "CHO": "–CHO", "CN": "–CN", "COOH": "–COOH", "NO2": "–NO₂"}
PARENT = {"H": "benzene", "CH3": "toluene", "OH": "phenol", "Cl": "chlorobenzene", "Br": "bromobenzene",
          "CHO": "benzaldehyde", "CN": "benzonitrile", "COOH": "benzoic acid", "NO2": "nitrobenzene"}
SITE = {"o": "ortho", "m": "meta", "p": "para"}
META = ("CHO", "CN", "COOH", "NO2")
NITRATION = {"CH3": (63, 3, 34), "OH": (50, 0, 50), "Cl": (35, 1, 64), "Br": (43, 1, 56), "CHO": (19, 72, 9),
        "CN": (17, 81, 2), "COOH": (22, 76, 2), "NO2": (7, 91, 2)}   # Table 16.1, nitration: % ortho, meta, para
M = {}


def unpack(s, dt): return np.frombuffer(base64.b64decode(s), dtype=dt)
def b64(a): return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()


def load(k):
    d = json.load(open(os.path.join(IN, k + ".json")))
    w = os.path.join(WATER, k + ".json")
    if os.path.exists(w): d["energy_water_hartree"] = json.load(open(w))["energy_water_hartree"]
    if "verts" in d:
        v = unpack(d["verts"], "<f4").reshape(-1, 3)
        d["_v"], d["_f"], d["_e"] = v, unpack(d["faces"], "<u4").reshape(-1, 3), unpack(d["esp"], "<f4")
    M[k] = d
    return d


def ring_info(d):
    """Ring atoms, the ipso carbon (bonded to the substituent) and the substituent's atoms, its H atoms included."""
    ring = d["ring"]; nb = {i: [] for i in range(len(d["atoms"]))}
    for i, j, r in d["bonds"]:
        nb[i].append(j); nb[j].append(i)
    el = [a["el"] for a in d["atoms"]]
    ipso, y = None, []
    for c in ring:
        out = [j for j in nb[c] if j not in ring and el[j] != "H"]
        if out:
            ipso = c; stack = [out[0]]; seen = set(ring)
            while stack:
                a = stack.pop()
                if a in seen: continue
                seen.add(a); y.append(a); stack += nb[a]
    return ring, ipso, y


def align(d):
    """Put the ring's center at the origin and its plane in xy, with the substituent pointing up (+y);
    for benzene and the benzenium ion, the sp3 carbon (or atom 0) points down."""
    X = np.array([a["xyz"] for a in d["atoms"]]); ring, ipso, y = ring_info(d)
    c = X[ring].mean(0); u, s_, vt = np.linalg.svd(X[ring] - c); n = vt[2]
    if ipso is not None: up = X[y[0]] - X[ipso]
    else: up = c - X[ring[0]]
    up = up - n * up.dot(n); up /= np.linalg.norm(up)
    R = np.array([np.cross(up, n), up, n])          # rows: new x, y, z axes
    if np.linalg.det(R) < 0: R[0] *= -1
    for a, p in zip(d["atoms"], (X - c) @ R.T): a["xyz"] = [round(float(t), 4) for t in p]
    if "_v" in d: d["_v"] = ((d["_v"] - c) @ R.T).astype(np.float32)


def surf(d):
    p = np.clip(np.round(d["_v"] * 32767 / 8), -32767, 32767).astype("<i2")
    w = 2 if len(d["_v"]) < 65536 else 4
    e = np.clip(np.round(d["_e"] * 40000), -32767, 32767).astype("<i2")
    return {"p": b64(p), "i": b64(d["_f"].astype("<u2" if w == 2 else "<u4")), "w": w, "esp": b64(e)}


def dE(y, site, key="energy_water_hartree"):
    """Protonation energy of that site relative to benzene's, kJ/mol; in water by default, else gas phase."""
    return ((M[f"{y}_{site}"][key] - M[y][key]) - (M["H_p"][key] - M["H"][key])) * HART


def near(d, i, r=1.9):
    """Mean surface potential (kJ/mol) of the surface points within r Å of atom i."""
    m = np.linalg.norm(d["_v"] - np.array(d["atoms"][i]["xyz"]), axis=1) < r
    return float(d["_e"][m].mean()) * HART


def ring_walk(d):
    """Ring atoms in order around the ring, starting at the sp3 carbon (ring[0])."""
    ring = d["ring"]; nb = {i: set() for i in ring}
    for i, j, r in d["bonds"]:
        if i in nb and j in nb: nb[i].add(j); nb[j].add(i)
    order = [ring[0], min(nb[ring[0]])]
    while len(order) < 6: order.append([j for j in nb[order[-1]] if j != order[-2]][0])
    return order


def r0(x):
    """Round half away from zero, as JavaScript's Math.round does for these values."""
    return int(np.sign(x) * np.floor(abs(x) + 0.5))


def kj(x):
    n = r0(x)
    return f"{'−' if n < 0 else '+' if n > 0 else ''}{abs(n)} kJ/mol"
def sg(x): return f"{x:+.2f}".replace("-", "−")


def mol_entry(k, name):
    d = M[k]; ring, ipso, y = ring_info(d)
    q = d["iao_charges"]
    e = {"name": name, "charge": d["charge"], "atoms": d["atoms"], "bonds": [[i, j] for i, j, r in d["bonds"]],
         "esp_min_au": d.get("esp_min_au"), "esp_max_au": d.get("esp_max_au"), "sp3": ring[0] if d["charge"] else None,
         "ipso": ipso, "q_ipso": None if ipso is None else round(q[ipso], 3),
         "q_y": round(sum(q[a] for a in y), 3) if y else None}
    return e


def main():
    for f in sorted(os.listdir(IN)):
        if f.endswith(".json"): align(load(f[:-5]))
    have = [y for y in ORDER if all(k in M and "energy_water_hartree" in M[k] for k in (y, y + "_o", y + "_m", y + "_p", "H", "H_p"))]
    groups = {}
    for y in have:
        groups[y] = {"label": LABEL[y], "parent": PARENT[y], "dE": {s: r0(dE(y, s)) for s in "omp"}, "dE_gas": {s: r0(dE(y, s, "energy_hartree")) for s in "omp"}}
        print(y, groups[y]["dE"])
    views, files = [], {}
    # benzene and the benzenium ion
    bp = M["H_p"]; w = ring_walk(bp)
    pot = {"sp3": near(bp, w[0]), "o": (near(bp, w[1]) + near(bp, w[5])) / 2, "m": (near(bp, w[2]) + near(bp, w[4])) / 2, "p": near(bp, w[3])}
    print("benzenium potentials", {k: round(v) for k, v in pot.items()})
    views.append({"id": "H", "tab": "Benzene", "sub": "+ H⁺", "mols": ["H", "H_p"], "kind": "pair",
                  "title": "Benzene and its arenium ion",
                  "text": f"Adding H⁺ (standing in for E⁺) to one carbon makes that carbon sp³ (marked +H⁺) and leaves a carbocation. The ion is positive all over, so its map is colored relative to its own median: bluer is more positive. The surface is more positive near the carbons ortho ({kj(pot['o'])}) and para ({kj(pot['p'])}) to the new CH₂ than near the two meta carbons ({kj(pot['m'])}), as the three resonance forms predict; the CH₂ end is the most positive of all ({kj(pot['sp3'])})."})
    # Figure 16.13: neutral charge maps
    maps = [k for k in ("CHO", "Cl", "H", "OH") if k in M and "_e" in M[k]]
    if len(maps) == 4:
        face = {}
        for k in maps:   # mean potential within 1.9 Å of the points 1.6 Å above and below the ring's center (the ring is in xy)
            d = M[k]; vals = [float(d["_e"][np.linalg.norm(d["_v"] - np.array([0, 0, z]), axis=1) < 1.9].mean()) * HART for z in (1.6, -1.6)]
            face[k] = sum(vals) / 2
        print("ring-face potentials", {k: round(v) for k, v in face.items()})
        def over(d, i, r=1.2):   # mean potential over both faces, above ring atom i
            X = np.array(d["atoms"][i]["xyz"]); v = []
            for z in (1.6, -1.6):
                m = np.linalg.norm(d["_v"] - (X + np.array([0, 0, z])), axis=1) < r; v.append(float(d["_e"][m].mean()) * HART)
            return sum(v) / 2
        def para_of(d):
            ring, ipso, y = ring_info(d); nb = {i: set() for i in ring}
            for i, j, r_ in d["bonds"]:
                if i in nb and j in nb: nb[i].add(j); nb[j].add(i)
            st = ipso if ipso is not None else ring[0]; o = [st, min(nb[st])]
            while len(o) < 6: o.append([j for j in nb[o[-1]] if j != o[-2]][0])
            return o[3]
        pH, pOH = over(M["H"], para_of(M["H"])), over(M["OH"], para_of(M["OH"]))
        print("over the para carbon: benzene", round(pH), "phenol", round(pOH))
        views.append({"id": "maps", "tab": "Figure 16.13", "sub": "charge maps", "mols": maps, "kind": "neutral",
                      "title": "Benzaldehyde, chlorobenzene, benzene and phenol",
                      "text": f"One color scale for all four. Over the center of the ring the computed potential is benzene {kj(face['H'])}, phenol {kj(face['OH'])}, chlorobenzene {kj(face['Cl'])} and benzaldehyde {kj(face['CHO'])}: –Cl and –CHO clearly make the faces of the ring less electron-rich, as Figure 16.13 shows. Phenol's ring comes out about the same as benzene's at the center. It is more negative than benzene's over the para carbon ({kj(pOH)} against {kj(pH)}), but near the ortho carbon on the O–H side the positive end of the O–H makes the potential less negative; the other ortho carbon is as electron-rich as the para carbon. A charge map shows the potential around the molecule, which is not quite the same as the extra electron density that –OH donates into the ring by resonance."})
    for y in have:
        g = groups[y]
        e = g["dE"]; ranked = sorted("omp", key=lambda s: e[s]); best = ranked[0]
        if e[ranked[1]] - e[best] <= 2:
            low = f"<b>{SITE[ranked[0]]}</b> and <b>{SITE[ranked[1]]}</b> come out about equal, and {SITE[ranked[2]]} is the hardest"
        else:
            low = f"the lowest is <b>{SITE[best]}</b>"
        if all(v > 0 for v in e.values()): overall = " In the water model all three sites are harder to attack than benzene's: the ring is deactivated."
        elif all(v < 0 for v in e.values()): overall = " All three sites are easier to attack than benzene's: the ring is activated."
        else: overall = ""
        RT = 8.314462618e-3 * 298.15
        w = {"o": 2 * math.exp(-e["o"] / RT), "m": 2 * math.exp(-e["m"] / RT), "p": math.exp(-e["p"] / RT)}   # two ortho, two meta, one para site
        tot = sum(w.values()); pr = {s_: 100 * w[s_] / tot for s_ in w}
        exp_ = dict(zip("omp", NITRATION[y])); main_m = max(pr, key=pr.get); main_x = max(exp_, key=exp_.get)
        pc = lambda x: f"{x:.0f}%" if x >= 1 else "under 1%"
        extra = (f" As a rough Boltzmann estimate (two ortho, two meta and one para site, electronic energies only), these numbers predict {pc(pr['o'])} ortho, {pc(pr['m'])} meta and {pc(pr['p'])} para"
                 + (f": the same main site as experiment." if main_m == main_x and sorted(exp_.values())[-1] > sorted(exp_.values())[-2] else
                    f": the model doesn't reproduce the experiment's even ortho/para split here, so read it for the activating or deactivating effect and the ortho/para preference rather than the exact ratio." if sorted(exp_.values())[-1] == sorted(exp_.values())[-2] else
                    f": the model doesn't reproduce the experimental preference for {SITE[main_x]} here, so read it for the activating or deactivating effect rather than the exact ratio."))
        if y in META:
            extra += " Table 16.1 also shows some ortho product but very little para; P. R. Rablen (<i>J. Org. Chem.</i> 2025) argues that such groups are better called ortho, meta directors with a preference for meta."
        views.append({"id": y, "tab": g["label"], "sub": g["parent"], "mols": [y + "_o", y + "_m", y + "_p"], "kind": "ions", "y": y,
                      "title": f"Arenium ions of {g['parent']}",
                      "text": f"H⁺ adds ortho, meta or para to {g['label']}. In the water model, compared with benzene, the energy of each ion is {kj(e['o'])} (ortho), {kj(e['m'])} (meta) and {kj(e['p'])} (para): {low}.{overall} Nitration of {g['parent']} gives {NITRATION[y][0]}% ortho, {NITRATION[y][1]}% meta and {NITRATION[y][2]}% para (Table 16.1).{extra}"})
    names = {"H": "benzene", "H_p": "benzenium ion (C₆H₇⁺)"}
    for k in maps: names[k] = PARENT[k]
    for y in have:
        for s in "omp": names[f"{y}_{s}"] = f"{SITE[s]} ion"
    for v in views:
        for k in v["mols"]:
            if "_e" not in M[k]: raise SystemExit(f"{k} has no surface: rerun compute.py for it")
        if v["kind"] == "neutral":
            allv = np.concatenate([M[k]["_e"] for k in v["mols"]])
            v["range"] = round(float(max(-np.percentile(allv, 2), np.percentile(allv, 98))), 4)
        elif v["kind"] == "ions":
            allv = np.concatenate([M[k]["_e"] for k in v["mols"]]); med = float(np.median(allv))
            v["relative"] = True; v["offset"] = round(med, 5); v["range"] = round(float(np.percentile(np.abs(allv - med), 98)), 4)
        else:   # benzene on its own scale, the ion relative to its median
            b = M["H"]["_e"]; v["range"] = round(float(max(-np.percentile(b, 2), np.percentile(b, 98))), 4)
            i = M["H_p"]["_e"]; med = float(np.median(i))
            v["ion_offset"] = round(med, 5); v["ion_range"] = round(float(np.percentile(np.abs(i - med), 98)), 4)
        files[v["id"]] = {k: dict(mol_entry(k, names[k]), surface=surf(M[k])) for k in v["mols"]}
        for k in v["mols"]:
            v.setdefault("info", {})[k] = {x: files[v["id"]][k][x] for x in ("name", "charge", "esp_min_au", "esp_max_au", "q_ipso", "q_y")}
    os.makedirs(OUT, exist_ok=True)
    BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
    index = {"title": "Arenium ions, computed", "where": "Live figure for Section 16.4 and Figures 16.13–16.17",
             "caption": "<b>Live figure.</b> Computed arenium ions for eight substituents of Table 16.1, with H⁺ standing in for the electrophile, and the charge maps of Figure 16.13. Pick a substituent, then ortho, meta or para.",
             "credit": "An original companion figure for Section 16.4 of " + BOOK,
             "groups": groups, "views": views, "method": M["H"]["method"]}
    with open(os.path.join(OUT, "index.js"), "w") as f:
        f.write("window.DE_DATA=" + json.dumps(index, ensure_ascii=False, separators=(",", ":")) + ";\n")
    for vid, mols in files.items():
        p = os.path.join(OUT, vid + ".js")
        with open(p, "w") as f:
            f.write("(window.DE_MOLS=window.DE_MOLS||{})[" + json.dumps(vid) + "]=" + json.dumps(mols, ensure_ascii=False, separators=(",", ":")) + ";\n")
        print("wrote", os.path.relpath(p, HERE), round(os.path.getsize(p) / 1024), "KB")
    summ = {"method": M["H"]["method"] + ", H⁺ as the electrophile; electronic energies", "groups": groups}
    json.dump(summ, open(os.path.join(HERE, "..", "..", "learn-16-effects", "source", "dir_summary.json"), "w"), ensure_ascii=False, indent=1)
    os.makedirs(os.path.join(HERE, "dir_records"), exist_ok=True)
    for k, d in M.items():
        json.dump({x: v for x, v in d.items() if not x.startswith("_") and x not in ("verts", "faces", "esp")},
                  open(os.path.join(HERE, "dir_records", k + ".json"), "w"), indent=0)


if __name__ == "__main__":
    main()
