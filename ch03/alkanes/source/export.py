"""Package the Chapter 3 live figure (ALK3_OUT/*.json from compute.py). Writes ../data/index.js, ../data/<view>.js and figure.template.html.
Views: groups (Table 3.1 multiple-bond and C-X families), carbonyl (carbonyl families), branching (pentane and octane isomers,
surface areas), torsion (ethane and propane rotation curves), butane (butane rotation curve and Table 3.5), conformers (3D).
Run: ALK3_OUT=dir python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("ALK3_OUT", os.path.join(HERE, "alk3_data"))
M = load_dir(IN)
SC = {k[5:]: json.load(open(os.path.join(IN, k + ".json"))) for k in [f[:-5] for f in os.listdir(IN) if f.startswith("scan_")]}
views, mols = [], {}
def q(k, i): return M[k]["iao_charges"][i]
def qs(k, i): return sgn(q(k, i))
def ents(keys, names): return {k: mol_entry(M[k], n) for k, n in zip(keys, names)}
def X(d): return np.array([a["xyz"] for a in d["atoms"]])
def area(k):
    v = unpack(M[k]["verts"], np.float32).reshape(-1, 3); f = unpack(M[k]["faces"], np.uint32).reshape(-1, 3)
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    return float(0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1).sum())
def carbonyl(k):
    d = M[k]; P = X(d); e = [a["el"] for a in d["atoms"]]
    for o in range(len(e)):
        if e[o] != "O": continue
        for c in range(len(e)):
            if e[c] == "C" and np.linalg.norm(P[o] - P[c]) < 1.25: return c, o

# ---------------------------------------------------------------- Table 3.1
G1 = [("ethylene", "alkene: ethylene"), ("acetylene", "alkyne: acetylene"), ("benzene", "arene: benzene"), ("chloromethane", "alkyl halide: chloromethane"),
      ("methanol", "alcohol: methanol"), ("dimethylether", "ether: dimethyl ether"), ("methylamine", "amine: methylamine"), ("acetonitrile", "nitrile: acetonitrile"),
      ("methanethiol", "thiol: methanethiol"), ("dimethylsulfide", "sulfide: dimethyl sulfide"), ("dimethyldisulfide", "disulfide: dimethyl disulfide")]
if all(k in M for k, _ in G1):
    keys = [k for k, _ in G1]; col, sc = shared_scale(M, keys)
    GROUP_SCALE = (col[keys[0]], sc)
    het = {"chloromethane": ("Cl", 1), "methanol": ("O", 1), "dimethylether": ("O", 1), "methylamine": ("N", 1), "acetonitrile": ("N", 2), "methanethiol": ("S", 1), "dimethylsulfide": ("S", 1), "dimethyldisulfide": ("S", 1)}
    rows = [[n.split(": ")[1], n.split(": ")[0], f"{el} {qs(k, i)}", kj(M[k]["esp_min_au"] * HART)] for k, n in G1 if k in het for el, i in [het[k]]]
    mins = {k: M[k]["esp_min_au"] * HART for k in keys}
    txt = (f"Table 3.1, computed: charge maps of one example of most families with a carbon–carbon multiple bond or a carbon bonded to an electronegative atom (the alkyl phosphates are left out; the nitrile is added), on one color scale. "
           f"The hydrocarbons are nearly neutral, but their π electrons show: ethylene's and benzene's faces are mildly red, electron-rich ({kj(mins['ethylene'])} and {kj(mins['benzene'])} at their most negative). "
           f"Every molecule with a halogen, O or N puts the δ− on that atom, red on the map, and leaves the carbon side blue (sulfur is the exception: see below): oxygen {qs('methanol', 1)} e in methanol, nitrogen {qs('methylamine', 1)} e in methylamine, chlorine {qs('chloromethane', 1)} e in chloromethane. "
           f"The nitrile nitrogen and the amine and alcohol lone pairs are the most negative sites, past the red end of the scale ({kj(mins['acetonitrile'])}, {kj(mins['methylamine'])}, {kj(mins['methanol'])}); sulfur, barely more electronegative than carbon, is much less polar ({qs('methanethiol', 1)} e in methanethiol).")
    views.append({"id": "groups", "kind": "3d", "tab": "Table 3.1", "sub": "multiple bonds, C–X", "mols": keys, "colors": col, "scale": sc, "title": "Functional groups: multiple bonds and C–X single bonds", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* IAO charges and the most negative electrostatic potential on the 0.002 e/bohr<sup>3</sup> surface, at B3LYP/6-31G* geometries, gas phase.",
                            "head": ["Molecule", "Family", "Heteroatom charge (e)", "Most negative surface potential"], "rows": rows}})
    mols["groups"] = ents(keys, [n.split(": ")[1] for _, n in G1])

G2 = [("acetaldehyde", "aldehyde: acetaldehyde"), ("acetone", "ketone: acetone"), ("acetic", "carboxylic acid: acetic acid"), ("methylacetate", "ester: methyl acetate"),
      ("thioester", "thioester: S-methyl thioacetate"), ("acetamide", "amide: acetamide"), ("acetylchloride", "acid chloride: acetyl chloride")]
if all(k in M for k, _ in G2):
    keys = [k for k, _ in G2]; col, sc = shared_scale(M, keys)
    CO = {k: carbonyl(k) for k in keys}
    qc = {k: q(k, CO[k][0]) for k in keys}; qo = {k: q(k, CO[k][1]) for k in keys}; rco = {k: bond(M[k], *CO[k]) * 100 for k in keys}
    rows = [[n.split(": ")[1], n.split(": ")[0], sgn(qc[k]), sgn(qo[k]), f"{rco[k]:.1f} pm"] for k, n in G2]
    hi = max(keys, key=lambda k: qc[k]); lo = min(keys, key=lambda k: qc[k])
    nm = dict((k, n.split(": ")[1]) for k, n in G2)
    txt = (f"Table 3.1, computed: the carbonyl families on one color scale. In every one the C=O is polarized the same way: carbonyl carbon δ+ (from {sgn(min(qc.values()))} to {sgn(max(qc.values()))} e) and oxygen δ− ({sgn(min(qo.values()))} to {sgn(max(qo.values()))} e), the oxygen red on the map. "
           f"What's attached tunes it: the carbonyl carbon is most positive in {nm[hi]} ({sgn(qc[hi])} e) and least in " + " and ".join(nm[k] for k in qc if round(qc[k], 2) == round(qc[lo], 2)) + f" ({sgn(qc[lo])} e). "
           f"The amide's oxygen is the most negative ({qs('acetamide', CO['acetamide'][1])} e) and the acid chloride's the least ({qs('acetylchloride', CO['acetylchloride'][1])} e), following how strongly each attached atom donates electrons to the C=O. The carbonyl-carbon charges don't follow the reactivity order of Chapter 21 (the acid chloride's carbon is less positive than the amide's), so charge alone doesn't explain it.")
    views.append({"id": "carbonyl", "kind": "3d", "tab": "Table 3.1", "sub": "carbonyl groups", "mols": keys, "colors": col, "scale": sc, "title": "Functional groups: carbonyl families", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* IAO charges at B3LYP/6-31G* geometries, gas phase; C=O bond length from the same geometry.",
                            "head": ["Molecule", "Family", "Carbonyl C (e)", "Carbonyl O (e)", "C=O length"], "rows": rows}})
    mols["carbonyl"] = ents(keys, [n.split(": ")[1] for _, n in G2])

# ---------------------------------------------------------------- Section 3.5 branching
BR = [("pentane", "pentane", 36.1), ("isopentane", "2-methylbutane", 27.85), ("neopentane", "2,2-dimethylpropane", 9.5), ("octane", "octane", 125.7), ("isooctane", "2,2,4-trimethylpentane", 99.3)]
if all(k in M for k, _, _ in BR):
    keys = [k for k, _, _ in BR]; col = {k: list(GROUP_SCALE[0]) for k in keys}; sc = dict(GROUP_SCALE[1], note="On the same color scale as the functional-group views: alkanes are almost neutral.")
    A = {k: area(k) for k in keys}
    rows = [[n, f"{A[k]:.0f} Å²", f"{bp} °C"] for k, n, bp in BR]
    ok5 = A["pentane"] > A["isopentane"] > A["neopentane"]; ok8 = A["octane"] > A["isooctane"]
    txt = (f"Section 3.5, computed: the three C₅H₁₂ isomers and two C₈H₁₈ isomers, each in its lowest-energy conformer found (the lowest by MMFF of 12 starting shapes, then optimized), with the area of its molecular surface (where the electron density falls to 0.002 e/bohr<sup>3</sup>). "
           f"Same formula, different shapes: pentane {A['pentane']:.0f} Å², 2-methylbutane {A['isopentane']:.0f} Å², 2,2-dimethylpropane {A['neopentane']:.0f} Å²{', shrinking with each branch' if ok5 else ''}, "
           f"and octane {A['octane']:.0f} Å² against isooctane's {A['isooctane']:.0f} Å². "
           f"Less surface means less contact between neighboring molecules and weaker dispersion forces, and the boiling points fall in the same order: 36.1, 27.85 and 9.5 °C; 125.7 and 99.3 °C. "
           f"The charge maps are nearly white: alkanes have almost no polarity, which is why only dispersion holds them together.")
    views.append({"id": "branching", "kind": "3d", "tab": "Section 3.5", "sub": "branching and boiling", "mols": keys, "colors": col, "scale": sc, "title": "Branching, surface area and boiling point", "text": txt,
                  "table": {"caption": "Lowest of 12 RDKit conformers, B3LYP/6-31G* optimized; surface: the B3LYP/6-31+G* 0.002 e/bohr<sup>3</sup> density isosurface. Boiling points: Section 3.5.",
                            "head": ["Alkane", "Surface area, computed", "Boiling point"], "rows": rows}})
    mols["branching"] = ents(keys, [n for _, n, _ in BR])

# ---------------------------------------------------------------- rotation curves
def rel(sc, key):
    P = SC[sc]["points"]; a = np.array([p["angle"] for p in P]); e = np.array([p[key] for p in P]) * HART
    return a, e - e.min()
def ethane_like(a, e):   # data on 0..60 (0 eclipsed): period 120, mirror at 60
    xs = np.arange(0, 361, 5.0); m = xs % 120; m = np.where(m > 60, 120 - m, m)
    return xs, np.interp(m, a, e)
def butane_like(a, e):
    xs = np.arange(0, 361, 5.0); m = np.where(xs > 180, 360 - xs, xs)
    return xs, np.interp(m, a, e)
TEAL, ORANGE, GREY = "#2a7f84", "#c0611a", "#888"
if "ethane" in SC and "propane" in SC and len(SC["ethane"]["points"]) == 7 and len(SC["propane"]["points"]) == 7:
    B = {}; S = []
    for sc, col in (("ethane", TEAL), ("propane", ORANGE)):
        for key, lab, dash in (("e_mp2_tz", "MP2", None), ("e_b3lyp_tz", "B3LYP-D3", "6 4")):
            a, e = rel(sc, key); B[(sc, lab)] = e[0]
            xs, ys = ethane_like(a, e)
            S.append({"xs": xs, "ys": ys, "color": col, "dash": dash, "label": f"{sc}, {lab}"})
    svg = curves(S, "dihedral angle, degrees (0 = eclipsed)", "energy above staggered, kJ/mol", (0, 360), (0, 16), xstep=60, ystep=2,
                 notes=[[120, B[("propane", "MP2")], "eclipsed", "middle"], [180, 0, "staggered", "middle"]])
    hh = B[("ethane", "MP2")] / 3; hm = B[("propane", "MP2")] - 2 * hh
    txt = (f"Sections 3.6 and 3.7, computed: the energy of ethane and propane as one methyl group turns through a full circle, each point a separately optimized structure. "
           f"Ethane's barrier comes out {B[('ethane', 'MP2')]:.1f} kJ/mol (MP2; B3LYP-D3 gives {B[('ethane', 'B3LYP-D3')]:.1f}) against the measured 12 kJ/mol; propane's {B[('propane', 'MP2')]:.1f} kJ/mol ({B[('propane', 'B3LYP-D3')]:.1f}) against the textbook's 14 kJ/mol. "
           f"Three energy maxima per turn, at the eclipsed conformations, and three minima, at the staggered ones. "
           f"Doing the textbook's bookkeeping on the computed barriers: each H⟷H eclipsing interaction costs {hh:.1f} kJ/mol (textbook 4.0) and H⟷CH₃ {hm:.1f} kJ/mol (6.0).")
    views.append({"id": "torsion", "kind": "plot", "tab": "Sections 3.6–3.7", "sub": "ethane and propane", "title": "Rotation barriers of ethane and propane", "text": txt,
                  "variants": [{"label": "Energy curves", "svg": svg}],
                  "table": {"caption": "Each point: the structure optimized at B3LYP-D3(BJ)/6-31G* with the dihedral angle held fixed, then single-point energies at MP2/cc-pVTZ (frozen core, density fitting) and B3LYP-D3(BJ)/def2-TZVP. Computed every 10°; the rest of the circle follows by symmetry. Textbook: Sections 3.6 and 3.7. Electronic energies only (no zero-point or thermal corrections).",
                            "head": ["Molecule", "Barrier, MP2", "Barrier, B3LYP-D3", "Textbook"],
                            "rows": [["ethane", f"{B[('ethane', 'MP2')]:.1f} kJ/mol", f"{B[('ethane', 'B3LYP-D3')]:.1f} kJ/mol", "12 kJ/mol"], ["propane", f"{B[('propane', 'MP2')]:.1f} kJ/mol", f"{B[('propane', 'B3LYP-D3')]:.1f} kJ/mol", "14 kJ/mol"]]}})

if "butane" in SC and len(SC["butane"]["points"]) == 13:
    S = []; V = {}
    for key, lab, dash in (("e_mp2_tz", "MP2", None), ("e_b3lyp_tz", "B3LYP-D3", "6 4")):
        a, e = rel("butane", key)
        V[lab] = dict(zip(a, e))
        xs, ys = butane_like(a, e)
        S.append({"xs": xs, "ys": ys, "color": TEAL if lab == "MP2" else ORANGE, "dash": dash, "label": f"butane, {lab}"})
    m = V["MP2"]; b = V["B3LYP-D3"]
    gauche = min(m[60.0], m[75.0], m[45.0]); gang = min((60.0, 75.0, 45.0), key=lambda x: m[x])
    ecl120 = max(m[105.0], m[120.0], m[135.0]); syn = m[0.0]
    S.append({"xs": [0, 60, 120, 180, 240, 300, 360], "ys": [19, 3.8, 16, 0, 16, 3.8, 19], "color": GREY, "dash": "2 4", "label": "textbook values (connected)"})
    svg = curves(S, "C1–C2–C3–C4 dihedral angle, degrees (0 = methyls eclipsed)", "energy above anti, kJ/mol", (0, 360), (0, 24), xstep=60, ystep=4,
                 notes=[[352, syn, "syn", "end"], [360 - gang, gauche, "gauche", "middle"], [240, ecl120, "eclipsed", "middle"], [180, 0, "anti", "middle"]])
    hh = None
    if "ethane" in SC:
        a, e = rel("ethane", "e_mp2_tz"); hh = e[0] / 3
    rows = [["anti (180°)", "0 kJ/mol", "0 kJ/mol", "0 kJ/mol"], [f"gauche (lowest grid point, {gang:g}°)", f"{gauche:.1f} kJ/mol", f"{min(b[60.0], b[75.0], b[45.0]):.1f} kJ/mol", "3.8 kJ/mol"],
            ["eclipsed, CH₃⟷H (120°)", f"{m[120.0]:.1f} kJ/mol", f"{b[120.0]:.1f} kJ/mol", "16 kJ/mol"], ["eclipsed, CH₃⟷CH₃ (0°, syn)", f"{syn:.1f} kJ/mol", f"{b[0.0]:.1f} kJ/mol", "19 kJ/mol"]]
    cang = {k: angle(M[k], 0, 1, 2) for k in ("butane_anti", "butane_syn")} if all(k in M for k in ("butane_anti", "butane_syn")) else None
    txt = (f"Section 3.7, computed: butane's energy as the C2–C3 bond turns, each point a separately optimized structure, with the textbook's values joined by the dotted grey line. "
           f"The shape is the textbook's: anti (180°) lowest, gauche a second minimum near 60°, and two kinds of maxima. The lowest computed gauche point, at 60° on this 15° grid, lies {gauche:.1f} kJ/mol above anti (MP2; textbook 3.8 kJ/mol), the eclipsed conformation at 120° {m[120.0]:.1f} kJ/mol (textbook 16 kJ/mol), and syn, methyls eclipsed at 0°, {syn:.1f} kJ/mol (the textbook's estimate: 19 kJ/mol). "
           f"In relative terms the numbers differ most where the methyl groups crowd each other: the computed gauche penalty is about a third smaller and the syn barrier about a quarter larger"
           + (f", so with ethane's computed H⟷H cost of {hh:.1f} kJ/mol the CH₃⟷CH₃ eclipsing interaction comes out {syn - 2 * hh:.1f} kJ/mol against the textbook's 11. " if hh else ". ")
           + "Interaction costs like those in Table 3.5 are averages for bookkeeping, and the full calculation needn't add up to them; the molecule also eases some of the crowding by bending"
           + (f", opening its C–C–C angles from {cang['butane_anti']:.0f}° in anti to {cang['butane_syn']:.0f}° in syn." if cang else "."))
    views.append({"id": "butane", "kind": "plot", "tab": "Section 3.7", "sub": "butane", "title": "Butane: anti, gauche and eclipsed", "text": txt,
                  "variants": [{"label": "Energy curve", "svg": svg}],
                  "table": {"caption": "Constrained B3LYP-D3(BJ)/6-31G* optimizations every 15°, single points at MP2/cc-pVTZ (frozen core, density fitting) and B3LYP-D3(BJ)/def2-TZVP; energies in kJ/mol above anti. Textbook: Section 3.7 and Table 3.5.",
                            "head": ["Conformation", "MP2", "B3LYP-D3", "Textbook"], "rows": rows}})

CF = [("ethane_staggered", "ethane, staggered"), ("ethane_eclipsed", "ethane, eclipsed"), ("butane_anti", "butane, anti"), ("butane_gauche", "butane, gauche"), ("butane_syn", "butane, syn")]
if all(k in M for k, _ in CF):
    keys = [k for k, _ in CF]; col = {k: list(GROUP_SCALE[0]) for k in keys}; sc = dict(GROUP_SCALE[1], note="On the same color scale as the functional-group views: alkanes are almost neutral.")
    cc = {k: bond(M[k], 0, 3) * 100 for k in ("butane_anti", "butane_gauche", "butane_syn")}
    ca = {k: angle(M[k], 0, 1, 2) for k in cc}
    txt = (f"Sections 3.6 and 3.7 in 3D: staggered and eclipsed ethane, and anti, gauche and syn butane, as computed in the rotation curves. Turn each to look straight down the central C–C bond, the view of a Newman projection. "
           f"In butane the two methyl carbons are {cc['butane_anti']:.0f} pm apart in anti, {cc['butane_gauche']:.0f} pm in gauche and {cc['butane_syn']:.0f} pm in syn, where their hydrogens crowd each other (steric strain); "
           f"the molecule eases the crowding by opening its C–C–C angles, {ca['butane_anti']:.1f}° in anti, {ca['butane_gauche']:.1f}° in gauche, {ca['butane_syn']:.1f}° in syn.")
    views.append({"id": "conformers", "kind": "3d", "tab": "Sections 3.6–3.7", "sub": "conformers in 3D", "mols": keys, "colors": col, "scale": sc, "title": "Conformers in 3D", "text": txt,
                  "table": {"caption": "Geometries from the constrained B3LYP-D3(BJ)/6-31G* scans; charge maps B3LYP/6-31+G*.",
                            "head": ["Butane conformer", "C1···C4 distance", "C–C–C angle"], "rows": [[k.split("_")[1], f"{cc[k]:.0f} pm", f"{ca[k]:.1f}°"] for k in ("butane_anti", "butane_gauche", "butane_syn")]}})
    mols["conformers"] = ents(keys, [n for _, n in CF])

ORDER = ["groups", "carbonyl", "branching", "torsion", "butane", "conformers"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Molecules: lowest of 12 RDKit conformers, B3LYP/6-31G* geometry optimization in PySCF with geomeTRIC (gas phase), then B3LYP/6-31+G* for intrinsic-atomic-orbital (IAO) charges and the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface (charge maps); surface areas from that surface.</p>"
       "<p>Rotation curves: at each dihedral angle the structure is optimized at B3LYP-D3(BJ)/6-31G* with that angle held fixed (geomeTRIC constraints), then its energy is computed at MP2/cc-pVTZ (frozen core, density fitting) and at B3LYP-D3(BJ)/def2-TZVP. Ethane and propane every 10° from 0 to 60°, butane every 15° from 0 to 180°; the rest of the circle follows by symmetry.</p>")
index = {"title": "Alkanes and functional groups, computed", "where": "Live figure for Sections 3.1–3.7",
         "caption": "<b>Live figure.</b> Charge maps of the functional groups of Table 3.1; how branching shrinks an alkane's surface; and the rotation energy curves of ethane, propane and butane recomputed, with Table 3.5's interaction costs.",
         "credit": "An original companion figure for Chapter 3 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
t = open(os.path.join(ROOT, "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Alkanes and functional groups")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
records(M, os.path.join(HERE, "alk3_records"))
for v in views: print(v["id"], "|", v["text"], "\n")
