"""Package the Chapter 31 molecules (POLY31_OUT/<key>.json from compute.py). Writes ../data/index.js and ../data/<view>.js.
Run: POLY31_OUT=dir python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("POLY31_OUT", os.path.join(HERE, "poly31_data"))
M = load_dir(IN)
views, mols = [], {}
def kjm(au): return f"{r0(au * HART):+d} kJ/mol".replace("+-", "−").replace("-", "−")
def struct(d, name):
    """a polypropylene chain, centered, its backbone's long axis along y and the zigzag plane facing the camera
    (normal along z), as Figure 31.2 draws it: the methyls point toward or away from the viewer"""
    X = np.array([a["xyz"] for a in d["atoms"]]); B = X[d["backbone"]]; c = B.mean(0)
    _, _, vt = np.linalg.svd(B - c)
    R = np.array([vt[1], vt[0], np.cross(vt[1], vt[0])])   # rows: new x, y, z
    Y = (X - c) @ R.T
    return {"name": name, "charge": 0, "atoms": [{"el": a["el"], "xyz": [round(float(v), 4) for v in y]} for a, y in zip(d["atoms"], Y)],
            "bonds": [[b[0], b[1]] for b in d["bonds"]] + bridge_bonds(d)}

def bridge_bonds(d):   # a hydrogen shared by two carbons (the bridged ethyl cation): dashed partial bonds to both, which the stored bond list lacks
    X = np.array([a["xyz"] for a in d["atoms"]]); have = {tuple(sorted(b[:2])) for b in d["bonds"]}; out = []
    for h, a in enumerate(d["atoms"]):
        if a["el"] != "H": continue
        cs = [i for i, c in enumerate(d["atoms"]) if c["el"] == "C" and np.linalg.norm(X[i] - X[h]) < 1.40]
        if len(cs) >= 2: out += [[i, h, "hb"] for i in cs if tuple(sorted((i, h))) not in have]
    return out

# ---------------------------------------------------------------- cationic polymerization: proton affinities
MEAS = {"ethylene": 680.5, "propene": 751.6, "isobutylene": 802.1}   # Hunter & Lias 1998, kJ/mol
PAIRS = [("ethylene", "ethyl_cat", "ethyl"), ("propene", "ipr_cat", "isopropyl"), ("isobutylene", "tbu_cat", "tert-butyl")]
if all(k in M for p in PAIRS for k in p[:2]):
    pa = {a: (M[a]["energy_hartree"] - M[c]["energy_hartree"]) * HART for a, c, _ in PAIRS}
    keys = [c for _, c, _ in PAIRS]
    allv = np.concatenate([M[c]["_e"] for c in keys]); lo, hi = float(np.percentile(allv, 1)), float(np.percentile(allv, 99))
    col = {c: [round((lo + hi) / 2, 5), round((hi - lo) / 2, 5)] for c in keys}   # every surface is positive: spread the colors over the range the three share
    sc = {"neg": f"+{r0(lo * HART)} kJ/mol, less positive", "pos": f"more positive, +{r0(hi * HART)} kJ/mol",
          "note": "All three cations share this color scale. Every point is positive (they are cations), so red here means only less positive."}
    qc = {c: M[c]["iao_charges"] for c in keys}
    rows = [[f"{M[a]['name']} → {n} cation", f"{r0(pa[a])} kJ/mol", f"{MEAS[a]} kJ/mol", f"+{r0(M[c]['esp_max_au'] * HART)} kJ/mol"] for a, c, n in PAIRS]
    d1, d2 = pa["propene"] - pa["ethylene"], pa["isobutylene"] - pa["propene"]
    txt = (f"Section 31.1, computed: the cations that protonation of ethylene, propene and 2-methylpropene gives, on one color scale. "
           f"The proton affinity, how much energy is released when the alkene takes a proton, grows with each methyl on the double bond: "
           f"{r0(pa['ethylene'])}, {r0(pa['propene'])} and {r0(pa['isobutylene'])} kJ/mol computed, against 680.5, 751.6 and 802.1 kJ/mol measured. "
           f"The computed values run {r0(min(pa[a] - MEAS[a] for a in MEAS))}–{r0(max(pa[a] - MEAS[a] for a in MEAS))} kJ/mol high, partly because zero-point and thermal energies aren't included. Each added methyl raises it by less than the one before, as measured, though both steps come out too large: the first {r0(d1)} kJ/mol against 71.1 kJ/mol measured, the second {r0(d2)} kJ/mol against 50.5 kJ/mol. "
           f"On the charge maps the smallest ion is the most positive overall: the ethyl cation's surface stays between +{r0(M['ethyl_cat']['esp_min_au'] * HART)} and +{r0(M['ethyl_cat']['esp_max_au'] * HART)} kJ/mol, "
           f"while the tert-butyl cation's runs from +{r0(M['tbu_cat']['esp_min_au'] * HART)} to +{r0(M['tbu_cat']['esp_max_au'] * HART)}, its methyl groups (red on this scale) taking up much of the charge and only the region over the central carbon staying blue. "
           f"Electron donation from the methyls (hyperconjugation and induction) stabilizes the cation, which is why 2-methylpropene, whose chain-carrying cation is tertiary, polymerizes rapidly under cationic conditions and ethylene doesn't. "
           f"One surprise: at this level the ethyl cation isn't a classical CH<sub>3</sub>CH<sub>2</sub><sup>+</sup> but a bridged ion, one hydrogen shared between the two carbons (C–H {np.linalg.norm(np.array(M['ethyl_cat']['atoms'][0]['xyz']) - np.array(M['ethyl_cat']['atoms'][4]['xyz'])):.2f} Å to each), a sign of how poorly a primary cation is stabilized.")
    views.append({"id": "cations", "kind": "3d", "tab": "Section 31.1", "sub": "cationic polymerization", "mols": keys, "colors": col, "scale": sc,
                  "title": "Why electron donors help cationic polymerization", "text": txt,
                  "table": {"caption": "Proton affinities: electronic energies, B3LYP/6-31+G* at B3LYP/6-31G* geometries, gas phase, no zero-point or thermal corrections. Measured: evaluated values, Hunter and Lias, <i>J. Phys. Chem. Ref. Data</i> 1998, 27, 413 (NIST Chemistry WebBook). Surface potential: the maximum of the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface.",
                            "head": ["Protonation", "Proton affinity, computed", "Measured", "Most positive surface potential"], "rows": rows}})
    mols["cations"] = {c: mol_entry(M[c], f"{n} cation") for _, c, n in PAIRS}
    for _, c, _n in PAIRS: mols["cations"][c]["bonds"] = mols["cations"][c]["bonds"] + bridge_bonds(M[c])   # the ethyl cation's shared H

# ---------------------------------------------------------------- anionic polymerization: LUMOs and charge maps
MON = [("ethylene", "ethylene"), ("acrylate", "methyl acrylate"), ("acrylonitrile", "acrylonitrile"), ("cyanoacrylate", "methyl α-cyanoacrylate (super glue)")]
if all(k in M for k, _ in MON):
    keys = [k for k, _ in MON]
    col, sc = shared_scale(M, keys)
    L = {k: M[k]["lumo_ev"] for k in keys}
    q0 = {k: M[k]["iao_charges"][0] for k in keys}    # atom 0 = the CH2 end of the double bond in every SMILES
    rows = [[n, f"{L[k]:.2f} eV".replace("-", "−"), f"{q0[k]:+.2f}".replace("-", "−")] for k, n in MON]
    ev = lambda x: f"{x:.2f}".replace("-", "−")
    q0s = {k: f"{v:+.2f}".replace("-", "−") for k, v in q0.items()}
    txt = (f"Section 31.1, computed: four vinyl monomers on one color scale, with their LUMO energies. In anionic polymerization a nucleophile, and then the growing carbanion, adds to the CH<sub>2</sub> end of the double bond, a conjugate addition into the monomer's LUMO. "
           f"Each electron-withdrawing group lowers the LUMO: ethylene {ev(L['ethylene'])} eV, methyl acrylate {ev(L['acrylate'])} eV, acrylonitrile {ev(L['acrylonitrile'])} eV, and methyl α-cyanoacrylate, with both a nitrile and an ester on the same carbon, {ev(L['cyanoacrylate'])} eV, the lowest by far. "
           f"Its CH<sub>2</sub> carbon also carries the least negative charge of the four ({q0s['cyanoacrylate']} e, against {q0s['ethylene']} e in ethylene). That is consistent with the textbook's point that its two electron-withdrawing groups make anionic addition particularly easy, so that even weak nucleophiles such as traces of water on skin or glass start the chain and super glue sets on contact (an orbital energy is only an indicator: no addition energies were computed).")
    views.append({"id": "monomers", "kind": "3d", "tab": "Section 31.1", "sub": "anionic polymerization", "mols": keys, "colors": col, "scale": sc,
                  "title": "Why super glue is so reactive", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries, gas phase. LUMO: Kohn–Sham orbital energy. IAO charge on the CH<sub>2</sub> carbon, where the nucleophile adds.",
                            "head": ["Monomer", "LUMO", "CH₂ carbon charge (e)"], "rows": rows}})
    mols["monomers"] = {k: mol_entry(M[k], n.replace(" (super glue)", "")) for k, n in MON}

# ---------------------------------------------------------------- tacticity: planar zigzags and the helix
H = lambda k: M[k]["xtb_hartree"]
n = M["iso_zigzag"]["units"]
per = lambda a, b: (H(a) - H(b)) * HART / n
def rise(d):   # the local repeat of 3 monomer units: distance between backbone atoms 6 bonds apart, averaged over the middle of the chain
    X = np.array([a["xyz"] for a in d["atoms"]])[d["backbone"]]   # (a projection on the end-to-end axis shrinks for a curved chain)
    return float(np.mean([np.linalg.norm(X[k + 6] - X[k]) for k in range(4, len(X) - 10)]))
def e2e(d):
    X = np.array([a["xyz"] for a in d["atoms"]])[d["backbone"]]; return float(np.linalg.norm(X[-1] - X[0]))
def dihedrals(d):
    X = np.array([a["xyz"] for a in d["atoms"]])[d["backbone"]]; out = []
    for k in range(len(X) - 3):
        b0, b1, b2 = X[k] - X[k + 1], X[k + 2] - X[k + 1], X[k + 3] - X[k + 2]; b1 = b1 / np.linalg.norm(b1)
        v, w = b0 - b0 @ b1 * b1, b2 - b2 @ b1 * b1
        out.append(float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w))))
    return out
tk = ["iso_zigzag", "syndio_zigzag", "atactic_zigzag"]
views.append({"id": "tacticity", "kind": "3d", "tab": "Figure 31.2", "sub": "tacticity", "mols": tk,
              "title": "Isotactic, syndiotactic and atactic polypropylene",
              "text": (f"Figure 31.2, computed: three {n}-unit polypropylene chains, each held in the planar zigzag of the figure (every backbone dihedral fixed at 180°) and otherwise optimized by GFN2-xTB, seen face-on as the figure draws them. "
                       "Turn them edge-on to the zigzag: in the isotactic chain every methyl points to the same side of the backbone plane, in the syndiotactic chain they alternate, and in the atactic chain (a random pattern) they point either way. "
                       f"Holding the zigzag costs the isotactic chain far more: {r0(per('iso_zigzag', 'syndio_zigzag'))} kJ/mol per monomer unit above the syndiotactic zigzag, because its methyls, all on one side, sit only two carbons apart and crowd each other. "
                       f"Held flat, the only relief left is to bend: its zigzag curves into an arc, {e2e(M['iso_zigzag']):.1f} Å end to end against {e2e(M['syndio_zigzag']):.1f} Å for the straight syndiotactic chain. The atactic chain is straight where its methyls alternate and curves where several in a row happen to lie on one side. The next view shows what the isotactic chain does when it is free."),
              "table": {"caption": "GFN2-xTB energies per monomer unit, relative to the syndiotactic zigzag; backbone dihedrals held at 180°.",
                        "head": ["Chain", "Methyls (side of the backbone plane, + or −; the end unit has no stereocenter)", "Energy per unit"],
                        "rows": [[t, " ".join("+" if s > 0 else "−" for s in M[k]["sides"][:-1]), f"{per(k, 'syndio_zigzag'):+.1f} kJ/mol".replace("-", "−")] for t, k in (("isotactic", "iso_zigzag"), ("syndiotactic", "syndio_zigzag"), ("atactic (one random sequence)", "atactic_zigzag"))]}})
mols["tacticity"] = {"iso_zigzag": struct(M["iso_zigzag"], "isotactic"), "syndio_zigzag": struct(M["syndio_zigzag"], "syndiotactic"), "atactic_zigzag": struct(M["atactic_zigzag"], "atactic")}
dh = dihedrals(M["iso_helix"]); mid = dh[2:-2]
tr = [abs(x) for x in mid if abs(x) > 120]; ga = [x for x in mid if abs(x) < 120]
rz = rise(M["iso_helix"])
views.append({"id": "helix", "kind": "3d", "tab": "Section 31.2", "sub": "isotactic helix", "mols": ["iso_zigzag", "iso_helix"],
              "title": "Why isotactic polypropylene is a helix",
              "text": (f"Section 31.2, computed: the isotactic chain held as a planar zigzag (left) and the same chain set free from a trans–gauche start (right), GFN2-xTB. "
                       f"Released, it coils into a helix whose backbone dihedrals alternate trans (about {r0(np.mean(tr))}°) and gauche (about {str(r0(np.mean(ga))).replace("-", "−")}°), three monomer units per turn, "
                       f"and it is {r0(per('iso_zigzag', 'iso_helix'))} kJ/mol per unit more stable than the zigzag: the methyls spiral around the axis instead of crowding along one side. "
                       f"One turn repeats every {rz:.2f} Å; X-ray diffraction of crystalline isotactic polypropylene gives a threefold helix repeating every 6.50 ± 0.05 Å (Natta and Corradini, 1960). "
                       f"The syndiotactic chain, whose methyls alternate, gains only {per('syndio_zigzag', 'syndio_free'):.1f} kJ/mol per unit by relaxing from its zigzag" + (f"; started instead as the TTGG (T₂G₂) helix of its crystalline form, it comes out {abs(per('syndio_free', 'syndio_t2g2')):.1f} kJ/mol per unit {'lower' if per('syndio_free', 'syndio_t2g2') > 0 else 'higher'} than the relaxed zigzag. " if "syndio_t2g2" in M else ". ")
                       + "Regular shapes like these let tactic chains pack into crystallites; atactic chains can't (Section 31.7 discusses crystallites, though not tacticity)."),
              "table": {"caption": "GFN2-xTB, one 12-unit chain in the gas phase; energies per monomer unit. Measured repeat: G. Natta and P. Corradini, <i>Nuovo Cimento Suppl.</i> 1960, 15, 40.",
                        "head": ["Chain", "Energy per unit (vs. isotactic helix)", "Repeat of three units"],
                        "rows": [["isotactic, planar zigzag (held)", f"+{per('iso_zigzag', 'iso_helix'):.1f} kJ/mol", f"{rise(M['iso_zigzag']):.2f} Å"],
                                 ["isotactic, relaxed (helix)", "0 kJ/mol", f"{rz:.2f} Å (measured 6.50 Å)"],
                                 ["syndiotactic, relaxed from the zigzag", f"{per('syndio_free', 'iso_helix'):+.1f} kJ/mol".replace("-", "−"), f"{rise(M['syndio_free']):.2f} Å"]]
                                 + ([["syndiotactic, relaxed from TTGG", f"{per('syndio_t2g2', 'iso_helix'):+.1f} kJ/mol".replace("-", "−"), f"{rise(M['syndio_t2g2']):.2f} Å"]] if "syndio_t2g2" in M else [])}})
mols["helix"] = {"iso_zigzag": struct(M["iso_zigzag"], "isotactic, held as a zigzag"), "iso_helix": struct(M["iso_helix"], "isotactic, relaxed: a 3₁ helix")}

ORDER = ["cations", "monomers", "tacticity", "helix"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Ethylene, propene, 2-methylpropene, their carbocations, methyl acrylate, acrylonitrile and methyl α-cyanoacrylate: lowest of 12 RDKit conformers, then B3LYP/6-31G* geometry optimization in PySCF (density fitting) with geomeTRIC, "
       "and B3LYP/6-31+G* single points: energies, Kohn–Sham orbital energies, IAO partial charges and the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface (the charge maps). Gas phase; electronic energies only.</p>"
       f"<p>Polypropylene: CH<sub>3</sub>–[CH<sub>2</sub>–CH(CH<sub>3</sub>)]<sub>{n}</sub>–H chains built in RDKit with the chosen tacticity, set to a planar zigzag, and optimized with GFN2-xTB with every backbone dihedral held at 180°; the isotactic chain was also optimized freely from trans–gauche starts (both gauche signs, lower kept), and the syndiotactic chain freely from its zigzag and from TTGG starts (both gauche signs, lower kept). The end unit carries the chain's terminal H, so it has no stereocenter.</p>")
index = {"title": "Polymers, computed", "where": "Live figure for Sections 31.1 and 31.2",
         "caption": "<b>Live figure.</b> Why electron donors suit cationic polymerization and electron acceptors anionic, why super glue sets so fast, and the shapes of isotactic, syndiotactic and atactic polypropylene.",
         "credit": "An original companion figure for Chapter 31 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
t = open(os.path.join(ROOT, "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Polymers")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"][:600], "\n")
