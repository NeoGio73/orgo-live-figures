"""Package the computed vibrations for the figure and the IR page.

Reads IR_IN/<key>.json (from compute.py) and writes, into this folder:
  vib_data.json     every molecule with geometry, modes and labels (the figure)
  ir_spectra.json   wavenumbers, intensities and labels only (the IR page)

Each molecule is centered and turned so its longest axis runs left-right and its
flattest face points at the viewer; the mode vectors are turned the same way.
Each vibration is named from how much each bond stretches in it:
  stretch fraction f = sum(s_b^2) / sum(|d_j - d_i|^2) over bonds b = (i, j),
  where s_b is the change of the bond's length, each term weighted by the bond's
  reduced mass.  f >= 0.55 is a stretch, named by the bond type that carries at
  least 60 % of the weighted sum(s_b^2).  A motion with f >= 0.3 in which H atoms
  carry under half the kinetic energy is a stretch mixed with bending.  Otherwise
  it is a bend, named by which atoms move most.  Low-wavenumber names are rough.
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.environ.get("IR_IN", os.path.join(HERE, "ir_data"))
MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999}

GROUPS = ["Alcohols and amines", "Aldehydes and ketones", "Acids and esters", "Hydrocarbons", "Nitriles", "Aromatics"]
INFO = {
    "ethanol": ("Alcohols and amines", "alcohol"),
    "allylalc": ("Alcohols and amines", "alcohol"),
    "ethylamine": ("Alcohols and amines", "amine1"),
    "dimethylamine": ("Alcohols and amines", "amine2"),
    "acetaldehyde": ("Aldehydes and ketones", "aldehyde"),
    "benzaldehyde": ("Aldehydes and ketones", "aldehyde_conj"),
    "acetone": ("Aldehydes and ketones", "ketone"),
    "cyclohexanone": ("Aldehydes and ketones", "ketone"),
    "cyclopentanone": ("Aldehydes and ketones", "ketone5"),
    "cyclobutanone": ("Aldehydes and ketones", "ketone4"),
    "methylacetate": ("Acids and esters", "ester"),
    "aceticacid": ("Acids and esters", "acid"),
    "butane": ("Hydrocarbons", "alkane"),
    "butene": ("Hydrocarbons", "alkene"),
    "butyne": ("Hydrocarbons", "alkyne"),
    "acetonitrile": ("Nitriles", "nitrile"),
    "toluene": ("Aromatics", "arom_mono"),
    "oxylene": ("Aromatics", "arom_ortho"),
    "mxylene": ("Aromatics", "arom_meta"),
    "pxylene": ("Aromatics", "arom_para"),
}
ORDER = ["ethanol", "allylalc", "ethylamine", "dimethylamine", "acetaldehyde", "benzaldehyde", "acetone",
         "cyclohexanone", "cyclopentanone", "cyclobutanone", "methylacetate", "aceticacid",
         "butane", "butene", "butyne", "acetonitrile", "toluene", "oxylene", "mxylene", "pxylene"]
# the band each molecule opens on
FOCUS = {"alcohol": "O–H stretch", "amine1": "N–H stretch", "amine2": "N–H stretch", "alkane": "C–H stretch",
         "alkene": "C=C stretch", "alkyne": "≡C–H stretch", "nitrile": "C≡N stretch",
         "arom_mono": "aromatic C–H bend, out of plane", "arom_ortho": "aromatic C–H bend, out of plane",
         "arom_meta": "aromatic C–H bend, out of plane", "arom_para": "aromatic C–H bend, out of plane"}
# Section 15.7: out-of-plane C–H bending bands by substitution pattern
OOP_BOOK = {"arom_mono": "Textbook (Section 15.7): a monosubstituted benzene shows strong bands at 690–710 and 730–770 cm⁻¹.",
            "arom_ortho": "Textbook (Section 15.7): an ortho-disubstituted benzene shows a strong band at 735–770 cm⁻¹.",
            "arom_meta": "Textbook (Section 15.7): a meta-disubstituted benzene shows strong bands at 690–710 and 810–850 cm⁻¹.",
            "arom_para": "Textbook (Section 15.7): a para-disubstituted benzene shows a strong band at 810–840 cm⁻¹."}
OOP_RANGE = {"arom_mono": [(690, 710), (730, 770)], "arom_ortho": [(735, 770)], "arom_meta": [(690, 710), (810, 850)], "arom_para": [(810, 840)]}
CO_BOOK = {"aldehyde": "a saturated aldehyde's C=O at 1730 cm⁻¹",
           "aldehyde_conj": "a conjugated aldehyde's C=O at 1705 cm⁻¹ (25 cm⁻¹ lower than a saturated aldehyde)",
           "ketone": "a saturated or six-membered-ring ketone's C=O at 1715 cm⁻¹",
           "ketone5": "a five-membered-ring ketone's C=O at 1750 cm⁻¹ (ring strain raises it)",
           "ketone4": "a four-membered-ring ketone's C=O at 1780 cm⁻¹ (more strain, higher still)",
           "ester": "a saturated ester's C=O at 1735 cm⁻¹",
           "acid": "a carboxylic acid's C=O at 1710 cm⁻¹"}
# the book's range for each label, to keep a note off a vibration that lies far outside it
BOOK_RANGE = {"O–H stretch": (3400, 3650), "N–H stretch": (3300, 3500), "C–H stretch": (2850, 2960), "=C–H stretch": (3020, 3100),
              "aromatic C–H stretch": (3000, 3100), "≡C–H stretch": (3300, 3300), "aldehyde C–H stretch": (2750, 2850), "C=C stretch": (1640, 1680),
              "C≡C stretch": (2100, 2260), "C≡N stretch": (2210, 2260), "C–O stretch": (1000, 1300), "C–N stretch": (1030, 1230),
              "ring C–C stretch": (1450, 1600), "=C–H bend, out of plane": (700, 1000), "aromatic C–H bend, out of plane": (650, 1000)}
BOOK = {  # label -> what Table 12.1 / Section 12.8 says, for a real (usually liquid) sample
    "O–H stretch": "Textbook: alcohol O–H at 3400–3650 cm⁻¹, strong and broad. In a liquid, hydrogen bonding broadens it and moves it lower; this computed single molecule has no hydrogen bonds, so its band is sharp.",
    "N–H stretch": "Textbook: amine N–H at 3300–3500 cm⁻¹, sharper and weaker than O–H.",
    "N–H stretch, symmetric": "Textbook: a primary amine (R–NH₂) shows two N–H bands at 3300–3500 cm⁻¹, one symmetric and one antisymmetric. This is the symmetric one.",
    "N–H stretch, antisymmetric": "Textbook: a primary amine (R–NH₂) shows two N–H bands at 3300–3500 cm⁻¹, one symmetric and one antisymmetric. This is the antisymmetric one.",
    "C–H stretch": "Textbook: alkane C–H at 2850–2960 cm⁻¹. Almost every organic molecule has these.",
    "=C–H stretch": "Textbook: vinylic =C–H at 3020–3100 cm⁻¹, just above the alkane C–H bands.",
    "aromatic C–H stretch": "Textbook: aromatic C–H near 3030 cm⁻¹, weak.",
    "≡C–H stretch": "Textbook: terminal alkyne ≡C–H at 3300 cm⁻¹, strong and sharp.",
    "aldehyde C–H stretch": "Textbook: aldehyde C–H bands at 2750 and 2850 cm⁻¹, weak; the 2750 band helps tell an aldehyde from a ketone. (The pair comes from this stretch mixing with the first overtone of the aldehyde C–H bend, a Fermi resonance; a harmonic calculation like this one has no overtones, so it shows one band.)",
    "C=C stretch": "Textbook: alkene C=C at 1640–1680 cm⁻¹, medium.",
    "C≡C stretch": "Textbook: alkyne C≡C at 2100–2260 cm⁻¹, stronger for a terminal alkyne.",
    "C≡N stretch": "Textbook: nitrile C≡N at 2210–2260 cm⁻¹, medium.",
    "C–O stretch": "Textbook: alcohol C–O at 1050–1150 cm⁻¹, strong; esters show two strong C–O bands at 1000–1300 cm⁻¹.",
    "C–N stretch": "Textbook: amine C–N at 1030–1230 cm⁻¹.",
    "ring C–C stretch": "Textbook: aromatic ring bands at 1450–1600 cm⁻¹.",
    "=C–H bend, out of plane": "Textbook: alkene =C–H out-of-plane bends at 700–1000 cm⁻¹; a monosubstituted alkene such as 1-hexene shows strong bands at 910 and 990 cm⁻¹.",
    "aromatic C–H bend, out of plane": "Textbook: aromatic C–H out-of-plane bends at 650–1000 cm⁻¹ show how the ring is substituted.",
}


def kekule(bonds):
    """for drawing only: aromatic (1.5) ring bonds as alternating double and single bonds around each ring"""
    arom = [b for b in bonds if b[2] == 1.5]
    if not arom: return bonds
    nb = {}
    for i, j, _ in arom: nb.setdefault(i, []).append(j); nb.setdefault(j, []).append(i)
    order, seen = {}, set()
    for start in nb:
        if start in seen: continue
        prev, cur, k = None, start, 0
        while True:
            seen.add(cur)
            nxt = [q for q in nb[cur] if q != prev and frozenset((cur, q)) not in order]
            if not nxt: break
            q = nxt[0]; order[frozenset((cur, q))] = 2 if k % 2 == 0 else 1; k += 1
            prev, cur = cur, q
            if cur == start: break
    return [[i, j, order.get(frozenset((i, j)), o) if o == 1.5 else o] for i, j, o in bonds]


def orient(X, modes):
    c = X.mean(axis=0); Y = X - c
    w, v = np.linalg.eigh(Y.T @ Y)          # ascending variance
    R = np.stack([v[:, 2], v[:, 0], v[:, 1]], axis=1)   # x: largest, y: smallest (toward viewer), z: middle
    if np.linalg.det(R) < 0: R[:, 1] *= -1
    return Y @ R, [np.asarray(m) @ R for m in modes]


def bond_type(el, bonds, i, j, order):
    a, b = el[i], el[j]
    nb = {k: [] for k in range(len(el))}
    for p, q, o in bonds:
        nb[p].append((q, o)); nb[q].append((p, o))
    if "H" in (a, b):
        x = j if a == "H" else i
        if el[x] == "O": return "O–H"
        if el[x] == "N": return "N–H"
        orders = [o for _, o in nb[x]]
        if 3 in orders: return "≡C–H"
        if 1.5 in orders: return "aromatic C–H"
        if 2 in orders:
            if any(el[q] == "O" and o == 2 for q, o in nb[x]): return "aldehyde C–H"
            return "=C–H"
        return "C–H"
    pair = "".join(sorted([a, b], key=lambda s: "CNO".index(s)))
    sym = {1: "–", 1.5: "–", 2: "=", 3: "≡"}[order]
    name = pair[0] + sym + pair[1]
    return "ring C–C" if order == 1.5 else name


def label_modes(el, X, bonds, modes, freq):
    types = [bond_type(el, bonds, i, j, o) for i, j, o in bonds]
    H = np.array([e == "H" for e in el])
    labels = []
    for d, f in zip(modes, freq):
        s, rel, mu = [], [], []
        for (i, j, o) in bonds:
            u = X[j] - X[i]; u /= np.linalg.norm(u)
            dd = d[j] - d[i]; s.append(dd @ u); rel.append(dd @ dd)
            mu.append(MASS[el[i]] * MASS[el[j]] / (MASS[el[i]] + MASS[el[j]]))
        s = np.array(s); rel = np.array(rel); mu = np.array(mu)
        # weight each bond by its reduced mass, so light H atoms swinging sideways
        # do not hide a heavy-atom stretch
        frac = (mu * s ** 2).sum() / (mu * rel).sum()
        if frac >= 0.55:
            tot = {}
            for t, v in zip(types, mu * s ** 2): tot[t] = tot.get(t, 0) + v
            t, v = max(tot.items(), key=lambda kv: kv[1])
            if v / sum(tot.values()) >= 0.6:
                name = t + " stretch"
                if t == "N–H":
                    idx = [k for k, tt in enumerate(types) if tt == "N–H" and abs(s[k]) > 0.3 * np.abs(s).max()]
                    if len(idx) >= 2:
                        name += ", symmetric" if len({np.sign(s[k]) for k in idx}) == 1 else ", antisymmetric"
                labels.append(name); continue
            top2 = sorted(tot.items(), key=lambda kv: -kv[1])[:2]
            labels.append(" and ".join(t for t, _ in top2) + " stretch"); continue
        mv = (d ** 2).sum(axis=1)
        m_at = np.array([MASS[e] for e in el]); ke = m_at * mv
        kH = ke[H].sum() / ke.sum()          # share of the motion's kinetic energy carried by H atoms
        if frac >= 0.3 and kH < 0.5 and f >= 400:
            tot = {}
            for t, v in zip(types, mu * s ** 2): tot[t] = tot.get(t, 0) + v
            t = max(tot.items(), key=lambda kv: kv[1])[0]
            labels.append(t + " stretch, mixed with bending"); continue
        if f < 400:
            labels.append("twisting and skeleton bending"); continue
        if mv[H].sum() / mv.sum() > 0.7:
            h = int(np.argmax(np.where(H, mv, -1)))
            x = next(q if p == h else p for p, q, o in bonds if h in (p, q))
            ht = bond_type(el, bonds, h, x, 1)
            if ht in ("=C–H", "aromatic C–H", "aldehyde C–H"):
                nbrs = [q if p == x else p for p, q, o in bonds if x in (p, q) and el[q if p == x else p] != "H"]
                if len(nbrs) >= 1:
                    v1 = X[h] - X[x]; v2 = X[nbrs[0]] - X[x]
                    nrm = np.cross(v1, v2); nrm /= np.linalg.norm(nrm)
                    oop = (d[h] @ nrm) ** 2 / (d[h] @ d[h])
                    base = "aromatic C–H" if ht == "aromatic C–H" else "aldehyde C–H" if ht == "aldehyde C–H" else "=C–H"
                    labels.append(base + (" bend, out of plane" if oop > 0.6 else " bend, in plane")); continue
            labels.append({"O–H": "O–H bend", "N–H": "N–H bend"}.get(ht, "C–H bend")); continue
        labels.append("skeleton bend" if frac < 0.3 else "mixed stretch and bend")
    return labels


def main():
    mols, page = [], {}
    for key in ORDER:
        p = os.path.join(IN, key + ".json")
        if not os.path.exists(p):
            print("missing", key); continue
        r = json.load(open(p))
        keep = [k for k, f in enumerate(r["freq"]) if f > 1]   # drop the zero entry left by an imaginary mode (p-xylene: a 9i methyl twist)
        for fld in ("freq", "intensity", "modes", "freq_unscaled", "reduced_mass"):
            if fld in r: r[fld] = [r[fld][k] for k in keep]
        el = [a["el"] for a in r["atoms"]]
        X0 = np.array([a["xyz"] for a in r["atoms"]])
        X, modes = orient(X0, r["modes"])
        freq = r["freq"]
        labels = label_modes(el, X, r["bonds"], modes, freq)
        group, kind = INFO[key]
        notes = {}
        for k, lab in enumerate(labels):
            f = freq[k]; base = lab.split(",")[0] if lab not in BOOK_RANGE else lab
            rng = BOOK_RANGE.get(lab, BOOK_RANGE.get(base))
            if lab == "C=O stretch" and kind == "acid":
                notes[k] = ("Textbook: " + CO_BOOK[kind] + ", strong and sharp. The book's value is for the acid as it is in a liquid, hydrogen-bonded in pairs; "
                            "a single acid molecule like this one absorbs much higher, near 1790 cm⁻¹ when measured in the gas phase, so the gap here is larger than for the other carbonyls.")
            elif lab == "O–H stretch" and kind == "acid":
                notes[k] = ("Textbook: carboxylic acid O–H at 2500–3100 cm⁻¹, strong and very broad, because acids hydrogen-bond in pairs. "
                            "This computed single molecule has no partner, so its O–H is sharp and much higher.")
            elif lab == "C–O stretch" and kind == "acid":
                pass
            elif lab == "C–H stretch" and kind.startswith("amine") and f < 2840:
                notes[k] = ("Textbook: alkane C–H at 2850–2960 cm⁻¹. This one is lower: a C–H bond lined up opposite the nitrogen's lone pair is weakened and absorbs below "
                            "the usual range (a Bohlmann band), often strongly, as here.")
            elif rng and lab != "C=O stretch" and not lab.startswith("aromatic C–H bend") and not (rng[0] - 120 <= f <= rng[1] + 120):
                notes[k] = (f"This vibration lies outside the textbook range for its type ({rng[0]}–{rng[1]} cm⁻¹). "
                            "At low wavenumbers, vibrations mix, and the computed name is only rough." if f < 1500 else
                            f"Textbook: {rng[0]}–{rng[1]} cm⁻¹ for this type; this computed band lies outside that range.")
            elif lab == "C=O stretch":
                notes[k] = "Textbook: " + CO_BOOK[kind] + ", strong and sharp. Computed C=O bands for single molecules come out about 25–45 cm⁻¹ above values measured on liquids."
            elif lab.startswith("aromatic C–H bend, out of plane") and kind in OOP_BOOK:
                rr_ = OOP_RANGE[kind]
                notes[k] = OOP_BOOK[kind] + ("" if any(lo - 5 <= f <= hi + 5 for lo, hi in rr_) else
                                             " This computed band falls " + ("below that range" if f < min(lo for lo, _ in rr_) else "above that range" if f > max(hi for _, hi in rr_) else "between the two ranges") + ", probably because one scale factor fits stretches better than these bends.")
            elif lab in BOOK:
                notes[k] = BOOK[lab]
            elif lab.split(",")[0] in BOOK:
                notes[k] = BOOK[lab.split(",")[0]]
        want = FOCUS.get(kind, "C=O stretch")
        cand = [k for k, l in enumerate(labels) if l.startswith(want)]
        focus = max(cand, key=lambda k: r["intensity"][k]) if cand else int(np.argmax(r["intensity"]))
        m = {"key": key, "name": r["name"], "group": group, "kind": kind,
             "atoms": [{"el": e, "xyz": x.round(3).tolist()} for e, x in zip(el, X)],
             "bonds": kekule(r["bonds"]), "freq": freq, "intensity": r["intensity"], "labels": labels,
             "modes": [np.round(md, 3).tolist() for md in modes], "focus": focus,
             "modeNotes": {str(k): v for k, v in notes.items()}}
        mols.append(m)
        page[key] = {"name": r["name"], "freq": freq, "intensity": r["intensity"], "labels": labels, "focus": focus}
        if r["imaginary"]: print("IMAGINARY", key, r["imaginary"])
    json.dump({"groups": GROUPS, "method": "B3LYP/6-31G*", "scale": 0.9614, "mols": mols},
              open(os.path.join(HERE, "vib_data.json"), "w"), ensure_ascii=False, separators=(",", ":"))
    json.dump(page, open(os.path.join(HERE, "ir_spectra.json"), "w"), ensure_ascii=False, separators=(",", ":"))
    for m in mols:
        strong = sorted(range(len(m["freq"])), key=lambda k: -m["intensity"][k])[:6]
        print(f"{m['key']:15s}", "; ".join(f"{m['freq'][k]:.0f} {m['labels'][k]} ({m['intensity'][k]:.0f})" for k in sorted(strong, key=lambda k: -m['freq'][k])))


if __name__ == "__main__":
    main()
