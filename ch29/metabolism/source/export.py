"""Package the Chapter 29 molecules (META29_OUT/<key>.json from compute.py) and the measured statin complex
(1HWK.cif) for the live figure. Writes ../data/index.js and ../data/<view>.js, meta29_records/, figure.template.html.
Run: META29_OUT=/path python3 export.py
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("META29_OUT", os.path.join(HERE, "meta29_data"))
M = load_dir(IN) if os.path.isdir(IN) else {}
for k, d in M.items(): print(k, d.get("seconds"), "s")
views, mols = [], {}
SUP = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
def res(name, num): return f"{name}{str(num).translate(SUP)}"
def e(x): return f"{x:+.2f} e".replace("-", "−")
def A(x, nd=2): return f"{x:.{nd}f} Å"
def plain_entry(d, name): return {"name": name, "charge": d["charge"], "atoms": d["atoms"], "bonds": [[i, j] for i, j, *_ in d["bonds"]]}
def nbrs(d, i): return [b if a == i else a for a, b, *_ in d["bonds"] if i in (a, b)]
def EW(k): return M[k]["energy_water_hartree"]
def EG(k): return M[k]["energy_hartree"]

# ---------------------------------------------------------------- Section 29.1: ATP's triphosphate and Mg2+
if all(k in M for k in ("tp", "mgtp")):
    t, m = M["tp"], M["mgtp"]
    def term_O(d): return [i for i, a in enumerate(d["atoms"]) if a["el"] == "O" and sum(1 for j in nbrs(d, i) if d["atoms"][j]["el"] in ("P", "C")) == 1]
    qt = sum(t["iao_charges"][i] for i in term_O(t)); qm = sum(m["iao_charges"][i] for i in term_O(m))
    mg = [i for i, a in enumerate(m["atoms"]) if a["el"] == "Mg"][0]; qmg = m["iao_charges"][mg]
    X = np.array([a["xyz"] for a in m["atoms"]]); mgo = [r for r in sorted(float(np.linalg.norm(X[mg] - X[i])) for i, a in enumerate(m["atoms"]) if a["el"] == "O") if r < 2.5]   # every bonded oxygen (three here: one β, two γ)
    def area_mean(d):
        v, f = d["_v"], d["_f"]; ar = 0.5 * np.linalg.norm(np.cross(v[f[:, 1]] - v[f[:, 0]], v[f[:, 2]] - v[f[:, 0]]), axis=1)
        return float((d["_e"][f].mean(1) * ar).sum() / ar.sum()) * HART
    col, sc = shared_scale(M, ["tp", "mgtp"])
    def kjm(x): v = r0(x * HART); return (f"+{v}" if v > 0 else f"{v}").replace("-", "−") + " kJ/mol"
    txt = ("Section 29.1, computed: the triphosphate end of ATP, modeled as methyl triphosphate, CH₃O–PO₂⁻–O–PO₂⁻–O–PO₃²⁻, alone (left) and with a Mg²⁺ ion bound to one oxygen of the β phosphate and two of the γ phosphate (right), both in water. "
           f"At pH 7 the triphosphate carries close to four negative charges, and its whole surface is deep red: the potential ranges from {kjm(t['esp_min_au'])} to {kjm(t['esp_max_au'])}, negative everywhere (this is the molecule's own potential; in water the solvent screens much of it). "
           f"With Mg²⁺ bound, the complex's charge drops from −4 to −2 and, on the same color scale, the whole surface becomes much less negative: about half as red on average ({r0(area_mean(m))} against {r0(area_mean(t))} kJ/mol, averaged over the surface), with a small blue patch at the exposed face of the Mg (from {kjm(m['esp_min_au'])} to {kjm(m['esp_max_au'])}). "
           f"The Mg²⁺ keeps most of its own charge ({e(qmg)}): it pairs with the oxygens rather than taking their charge away (their total changes only from {qt:.2f} to {qm:.2f} e). ".replace("-", "−")
           + "The textbook gives Mg²⁺ two roles, as a Lewis acid that complexes the phosphate oxygens and to neutralize negative charge; this model shows the second, without testing how either speeds the reaction. "
           "In the enzyme and in water the Mg²⁺ ion also holds water molecules and protein groups, which this small model leaves out; with them, its Mg–O bonds would be longer (about 2.0–2.1 Å) and the blue patch largely covered.")
    views.append({"id": "atp", "kind": "3d", "tab": "Section 29.1", "sub": "ATP and Mg²⁺", "mols": ["tp", "mgtp"], "colors": col, "scale": sc,
                  "title": "ATP's triphosphate, with and without Mg²⁺", "text": txt,
                  "table": {"caption": "GFN2-xTB geometries in water (ALPB); B3LYP/6-31+G* single points in water (IEF-PCM); IAO partial charges. Methyl stands in for adenosine.",
                            "head": ["", "Overall charge", "Surface potential, most negative", "Surface potential, most positive", "Mg"],
                            "rows": [["triphosphate alone", "−4", kjm(t["esp_min_au"]), kjm(t["esp_max_au"]), ""], ["triphosphate + Mg²⁺", "−2", kjm(m["esp_min_au"]), kjm(m["esp_max_au"]), f"{e(qmg)} (IAO); Mg–O " + ", ".join(A(r) for r in mgo) + f" ({len(mgo)} oxygens, no water bound)"]]}})
    mols["atp"] = {"tp": mol_entry(t, "triphosphate (4−)"), "mgtp": mol_entry(m, "with Mg²⁺ (2−)")}

# ---------------------------------------------------------------- Section 29.5, step 4: iminium against ketone
if all(k in M for k in ("acetone", "iminium")):
    a, i = M["acetone"], M["iminium"]
    def cpos(d, het): return [k for k, x in enumerate(d["atoms"]) if x["el"] == "C" and any(d["atoms"][j]["el"] == het for j in nbrs(d, k))][0]
    ca, ci = cpos(a, "O"), cpos(i, "N")
    def ev(x): return f"{x:.2f} eV".replace("-", "−")
    qa, qi = M["acetone"]["iao_charges"][ca], M["iminium"]["iao_charges"][ci]
    txt = ("Section 29.5, step 4, computed: acetone and its N-methyliminium ion, (CH₃)₂C=NH⁺CH₃, a small model of the Schiff base that class I aldolase forms between fructose 1,6-bisphosphate and a lysine of the enzyme. "
           f"An electron acceptor takes electrons into its lowest empty orbital (LUMO). In water, acetone's LUMO lies at {ev(a['lumo_water_ev'])} and the iminium ion's at {ev(i['lumo_water_ev'])}, "
           f"{a['lumo_water_ev'] - i['lumo_water_ev']:.1f} eV lower, a sign that the iminium ion accepts electrons much more readily. "
           f"Perhaps surprisingly, its C=N carbon is not the more positive one ({e(qi)}, against {e(qa)} for acetone's C=O carbon): the positive charge is spread over the N–H and the methyl hydrogens, the blue of its map. "
           "The advantage comes from the ion as a whole. When the C3–C4 bond of fructose 1,6-bisphosphate breaks, its electrons flow toward the C=N, and the product is a neutral enamine instead of a negatively charged enolate: "
           "a cation accepting electrons, not a neutral ketone being made into an anion. Each map uses its own scale, centered on its median potential.")
    col = {"acetone": own_relative(M, "acetone"), "iminium": own_relative(M, "iminium")}
    views.append({"id": "iminium", "kind": "3d", "tab": "Section 29.5", "sub": "the Schiff base", "mols": ["acetone", "iminium"], "colors": col,
                  "scale": {"neg": "more electron-rich", "pos": "more electron-poor", "note": "Each molecule has its own scale, centered on its median potential, since one is neutral and one is a cation."},
                  "title": "Why aldolase uses an iminium ion", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* gas-phase geometries; LUMO energies in water (IEF-PCM); IAO charges in the gas phase.",
                            "head": ["", "LUMO, water", "Charge on the C of C=X"],
                            "rows": [["acetone, C=O", ev(a['lumo_water_ev']), e(qa)], ["N-methyliminium ion, C=N⁺", ev(i['lumo_water_ev']), e(qi)]]}})
    mols["iminium"] = {"acetone": mol_entry(a, "acetone (C=O)"), "iminium": mol_entry(i, "iminium ion (C=N⁺)")}

# ---------------------------------------------------------------- Section 29.6: the thiamin ylide
if all(k in M for k in ("thz", "thz_ylide", "imz", "imz_ylide")):
    def iso(E): return ((E("thz_ylide") + E("imz")) - (E("thz") + E("imz_ylide"))) * HART   # thiazolium + imidazolylidene -> thiazolylidene + imidazolium
    gw, gg = iso(EW), iso(EG)
    dpk = -gw / 5.708
    def c2(d): return [k for k, x in enumerate(d["atoms"]) if x["el"] == "C" and sum(1 for j in nbrs(d, k) if d["atoms"][j]["el"] in ("N", "S")) == 2][0]
    qt, qi = M["thz_ylide"]["iao_charges"][c2(M["thz_ylide"])], M["imz_ylide"]["iao_charges"][c2(M["imz_ylide"])]
    txt = ("Section 29.6, computed: 3,4-dimethylthiazolium, a model of the ring of thiamin diphosphate (TPP), and the ylide made by removing its C2–H; beside them, for comparison, 1,3-dimethylimidazolium and its ylide (an N-heterocyclic carbene). "
           f"Removing the C2 proton leaves a lone pair on C2 ({e(qt)} on the thiazolium ylide's C2), the red lobe on its map: the nucleophile that adds to pyruvate. "
           f"How much more acidic is the thiazolium C–H? For the exchange thiazolium + imidazolium ylide → thiazolium ylide + imidazolium, the calculation gives {kj(gw)} in water, "
           f"so the thiazolium ion is the stronger acid by about {dpk:.0f} pK units (one structure each, electronic energies). Measured in water: pK<sub>a</sub> 17–19 for thiazolium ions (18.0 for thiamin itself) and 23.0 for 1,3-dimethylimidazolium, a difference of about 5. "
           f"The usual explanation is that sulfur, larger and more polarizable than nitrogen, stabilizes the ylide's lone pair better; the computed charges don't show the lone pair draining toward sulfur, though (the thiazolium ylide's C2 keeps more negative charge than the imidazolium ylide's, {e(qt)} against {e(qi)}). In the enzyme, the C–H is removed by a base within the cofactor itself.")
    col = {k: own_relative(M, k) for k in ("thz", "thz_ylide", "imz", "imz_ylide")}
    views.append({"id": "ylide", "kind": "3d", "tab": "Section 29.6", "sub": "the TPP ylide", "mols": ["thz", "thz_ylide", "imz", "imz_ylide"], "colors": col,
                  "scale": {"neg": "more electron-rich", "pos": "more electron-poor", "note": "Each molecule has its own scale, centered on its median potential (two cations and two neutral ylides)."},
                  "title": "The thiamin ylide: why that C–H is acidic", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* gas-phase geometries, electronic energies, water by IEF-PCM; ΔpK = −ΔE/(2.303RT), taking ΔE as ΔG, 5.71 kJ/mol per pK unit at 25 °C. "
                                       "Measured: Washabaugh & Jencks, <i>Biochemistry</i> 1988, 27, 5044 (thiazolium ions, thiamin 18.0); Amyes, Diver, Richard, Rivas & Toth, <i>J. Am. Chem. Soc.</i> 2004, 126, 4366 (1,3-dimethylimidazolium, 23.0).",
                            "head": ["", "Computed", "Measured"],
                            "rows": [["thiazolium + imidazolium ylide → thiazolium ylide + imidazolium, water", kj(gw), ""], ["same, gas phase", kj(gg), ""],
                                     ["pK<sub>a</sub>(imidazolium) − pK<sub>a</sub>(thiazolium)", f"{dpk:.1f}", "about 5 (23.0 vs 17–19)"], ["charge on ylide C2", f"thiazolium {e(qt)}, imidazolium {e(qi)}", ""]]}})
    names = {"thz": "thiazolium", "thz_ylide": "thiazolium ylide", "imz": "imidazolium", "imz_ylide": "imidazolium ylide"}
    mols["ylide"] = {k: mol_entry(M[k], names[k]) for k in names}

# ---------------------------------------------------------------- Chemistry Matters: atorvastatin in HMG-CoA reductase (measured)
rows, cols = [], []
for line in open(os.path.join(HERE, "1HWK.cif")):
    if line.startswith("_atom_site."): cols.append(line.split(".")[1].strip())
    elif line.startswith(("ATOM", "HETATM")): rows.append(dict(zip(cols, line.split())))
for r in rows: r["atom"] = r["label_atom_id"].strip('"'); r["x"] = np.array([float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"])])
lig = [r for r in rows if r["label_comp_id"] == "117" and r["label_asym_id"] == "H"]
L = np.array([r["x"] for r in lig])
near = {}
for r in rows:
    if r["group_PDB"] != "ATOM": continue
    if np.linalg.norm(L - r["x"], axis=1).min() < 4.0: near[(r["auth_asym_id"], int(r["auth_seq_id"]))] = r["label_comp_id"]
site = [r for r in rows if r["group_PDB"] == "ATOM" and (r["auth_asym_id"], int(r["auth_seq_id"])) in near]
c0 = L.mean(0); u = np.linalg.svd(L - c0)[2]
atoms = lig + site
P = (np.array([r["x"] for r in atoms]) - c0) @ u.T
three = {"ARG": "Arg", "SER": "Ser", "VAL": "Val", "ASN": "Asn", "ASP": "Asp", "LYS": "Lys", "GLU": "Glu", "GLY": "Gly", "CYS": "Cys", "LEU": "Leu", "ALA": "Ala", "HIS": "His"}
hat = [{"el": r["type_symbol"], "xyz": [round(float(v), 3) for v in p]} for r, p in zip(atoms, P)]
bonds = []
for a_ in range(len(atoms)):
    for b_ in range(a_ + 1, len(atoms)):
        same = (atoms[a_] in lig) == (atoms[b_] in lig) and (atoms[a_] in lig or (atoms[a_]["auth_asym_id"], atoms[a_]["auth_seq_id"]) == (atoms[b_]["auth_asym_id"], atoms[b_]["auth_seq_id"])
                                                              or atoms[a_]["atom"] in ("C", "N") and atoms[b_]["atom"] in ("C", "N"))
        if same and np.linalg.norm(P[a_] - P[b_]) < 1.9: bonds.append([a_, b_])
LIGNAME = {"O1A": "carboxylate O", "O1B": "carboxylate O", "O3": "3-OH", "O5": "5-OH", "O18": "amide C=O", "F1": "fluorine", "N2": "amide N–H"}
contacts = []
for ia, l in enumerate(lig):
    if l["type_symbol"] not in "NOF": continue
    for jb, r in enumerate(site):
        if r["type_symbol"] in "NO":
            d = float(np.linalg.norm(l["x"] - r["x"]))
            if d < 3.3: contacts.append((LIGNAME.get(l["atom"], l["atom"]), res(three[r["label_comp_id"]], r["auth_seq_id"]), r["auth_asym_id"], d)); bonds.append([ia, len(lig) + jb, "hb"])
chains = sorted(set(k[0] for k in near))
def who(part):
    w = sorted({c[1] for c in contacts if c[0] in part}, key=lambda x: int(x.translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789"))[3:]))
    return w[0] if len(w) == 1 else ", ".join(w[:-1]) + " and " + w[-1]
fd = [c[3] for c in contacts if c[0] == "fluorine"]
txt = ("Chemistry Matters, measured: atorvastatin (Lipitor) bound in the active site of human HMG-CoA reductase, from the X-ray crystal structure 1HWK (2.22 Å resolution; heavy atoms only). "
       f"Shown are the drug and the {len(near)} amino acid residues within 4 Å of it, from {'both chains' if len(chains) > 1 else 'one chain'} of the enzyme: the pocket lies where two subunits meet. Dashed lines are polar contacts under 3.3 Å. "
       f"The drug's 3,5-dihydroxy acid end, which mimics the reduced HMG unit of the substrate, does most of the gripping: the carboxylate to {who(('carboxylate O',))}, the 3-OH to {who(('3-OH',))} and the 5-OH to {who(('5-OH',))}. "
       f"Its amide C=O reaches {who(('amide C=O',))}, and the fluorine sits {min(fd):.1f}–{A(max(fd), 1)} from {who(('fluorine',))}. "
       "Its flat aromatic rings and isopropyl group pack against nonpolar side chains (leucine, valine, alanine) around the pocket. Bound this tightly in the place where HMG-CoA must sit, the drug stops the enzyme, and with it the body's main route to cholesterol.")
views.append({"id": "statin", "kind": "3d", "tab": "Chemistry Matters", "sub": "a statin in its enzyme", "mols": ["site"], "title": "Atorvastatin in HMG-CoA reductase, measured", "text": txt,
              "table": {"caption": "Measured from the crystal structure 1HWK (Istvan & Deisenhofer, <i>Science</i> 2001, 292, 1160; rcsb.org), first of its four bound drug molecules; polar contacts are N, O or F of the drug within 3.3 Å of N or O of the enzyme.",
                        "head": ["Atorvastatin group", "Enzyme residue (chain)", "Distance"],
                        "rows": [[c[0], f"{c[1]} ({c[2]})", A(c[3])] for c in sorted({(c[0], c[1]): c for c in sorted(contacts, key=lambda c: -c[3])}.values(), key=lambda c: (list(LIGNAME.values()).index(c[0]) if c[0] in LIGNAME.values() else 9, c[3]))]}})
mols["statin"] = {"site": {"name": "atorvastatin and the residues around it (1HWK)", "charge": 0, "atoms": hat, "bonds": bonds}}

ORDER = ["atp", "iminium", "ylide", "statin"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>The thiazolium and imidazolium ions and their ylides, acetone and its N-methyliminium ion were optimized at B3LYP/6-31G* with PySCF and geomeTRIC in the gas phase; B3LYP/6-31+G* single points gave energies in the gas phase and in water (IEF-PCM), "
       "IAO partial charges, orbital energies and the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface (the charge maps, from the gas-phase density). Methyl triphosphate alone and with Mg²⁺ were optimized with GFN2-xTB in water (ALPB), each from one RDKit/UFF structure (for the Mg complex, the one with its β and γ oxygens closest), and computed at B3LYP/6-31+G* in water; their charges and maps come from the water (IEF-PCM) density.</p>"
       "<p>The statin complex is not computed: it is the measured crystal structure 1HWK (Protein Data Bank), and the contacts were measured from its coordinates.</p>"
       "<p>All energies are electronic, for one structure each: no zero-point, thermal or entropy terms, and water only as a continuum. Measured values are cited where they are given.</p>")
index = {"title": "Metabolism, computed", "where": "Live figure for Sections 29.1, 29.5 and 29.6 and the chapter's Chemistry Matters",
         "caption": "<b>Live figure.</b> ATP's triphosphate with and without Mg²⁺, why aldolase works on an iminium ion, the thiamin ylide against measured pK<sub>a</sub> values, and atorvastatin bound in HMG-CoA reductase.",
         "credit": "An original companion figure for Chapter 29 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
if M: records(M, os.path.join(HERE, "meta29_records"))
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Metabolism")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"])
