"""Package the Chapter 28 molecules (NUC28_OUT/<key>.json from compute.py and counterpoise.py) and the measured
double helix (1BNA.cif) for the live figure. Writes ../data/index.js and ../data/<view>.js, nuc28_records/,
and figure.template.html.
Run: NUC28_OUT=/path python3 export.py
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
import re
from figexport import *  # noqa: F401,F403

IN = os.environ.get("NUC28_OUT", os.path.join(HERE, "nuc28_data"))
M = load_dir(IN) if os.path.isdir(IN) else {}
for k, d in M.items(): print(k, d.get("seconds"), "s")
views, mols = [], {}
def A(x, nd=2): return f"{x:.{nd}f} Å"
def kjs(x): return kj(x).lstrip("+")
def X(d): return np.array([a["xyz"] for a in d["atoms"]])
def bonds_by_distance(atoms):
    x = np.array([a["xyz"] for a in atoms]); el = [a["el"] for a in atoms]; out = []
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            cut = 1.25 if "H" in (el[i], el[j]) else 1.95 if "P" in (el[i], el[j]) else 1.80
            if np.linalg.norm(x[i] - x[j]) < cut: out.append([i, j])
    return out
def median_scale(keys, getter, note, what, **lab):
    allv = np.concatenate([getter(k) for k in keys]); c1, sc, (lo, hi) = range_scale(allv, **lab)
    sc["note"] = re.sub(r"centered on (its|their) median potential", f"from {kj(lo)} to {kj(hi)}, the 2nd to 98th percentile of the potentials", note)
    return {k: c1 for k in keys}, sc

# ---------------------------------------------------------------- Figure 28.3: the two base pairs
REF = {"gc": (28.5, 21.0), "at": (15.4, 12.1)}   # kcal/mol: CCSD(T)/CBS stabilization energy (Jurecka & Hobza 2003); gas-phase enthalpy (Yanson et al. 1979)
NAME = {"G": "guanine", "C": "cytosine", "A": "adenine", "T": "thymine"}
if all(k in M for k in ("gc", "at")):
    def pair_entry(d, name):
        e = {"name": name, "charge": 0, "atoms": d["atoms"], "bonds": bonds_by_distance(d["atoms"])}
        x = X(d)
        for h in d["hbonds"]:
            if h["h"] is None: continue
            acc = h["a"] if np.linalg.norm(x[h["a"]] - x[h["h"]]) > np.linalg.norm(x[h["b"]] - x[h["h"]]) else h["b"]
            e["bonds"].append([h["h"], acc, "hb"])
        return e
    g, a = M["gc"], M["at"]
    hb = lambda d: ", ".join(A(h["d"]) for h in d["hbonds"])
    txt = ("Figure 28.3, computed: the G·C and A·T Watson–Crick pairs, each started from the pair in a measured DNA crystal structure (1BNA), with the sugars replaced by methyl groups, and optimized with B3LYP-D3. "
           f"G·C is held by {len(g['hbonds'])} hydrogen bonds (dashed; N···O and N···N distances {hb(g)}) and A·T by {len(a['hbonds'])} ({hb(a)}). "
           f"Pulling the pair apart in the gas phase costs {kjs(-g['binding_kj'])} for G·C and {kjs(-a['binding_kj'])} for A·T: three hydrogen bonds hold about {(g['binding_kj'] / a['binding_kj']):.1f} times as tightly as two. G·C's three line up a C=O, an N–H and an N–H against an N–H, an N and a C=O (left map in the next view); not every neighboring pair of atoms helps, though (guanine's C=O sits diagonally across from cytosine's ring N, both electron-rich), and the calculation doesn't break the energy down by cause. "
           f"The best calculations (CCSD(T)) give about {r0(REF['gc'][0] * 4.184)} and {r0(REF['at'][0] * 4.184)} kJ/mol. "
           f"In water the pairs hold much less tightly, {kjs(-g['binding_water_kj'])} and {kjs(-a['binding_water_kj'])} here (not counterpoise-corrected), because the continuum model of water screens the attraction between the polar bases; in real water, hydrogen bonds to the free bases also compete, and with entropy counted, free bases hardly pair in water at all; in a double helix the stacking of the pairs on one another adds much of the rest of the stability.")
    views.append({"id": "pairs", "kind": "3d", "tab": "Figure 28.3", "sub": "the base pairs", "mols": ["gc", "at"], "title": "The G·C and A·T base pairs", "text": txt,
                  "table": {"caption": "B3LYP-D3(BJ)/6-31+G* at B3LYP-D3(BJ)/6-31G* geometries (ORCA), electronic energies, with sugars replaced by methyl groups; gas phase counterpoise-corrected (PySCF), water by CPCM. "
                                       "CCSD(T): Jurečka & Hobza, <i>J. Am. Chem. Soc.</i> 2003, 125, 15608 (complete-basis-set stabilization energies; for A·T the unmethylated pair). Measured: gas-phase enthalpies of the methylated pairs, Yanson, Teplitsky & Sukhodub, <i>Biopolymers</i> 1979, 18, 1149 "
                                       "(for methylated A·T the most stable gas-phase pair is not Watson–Crick, so that value may not be one).",
                            "head": ["Pair", "H-bonds", "To separate, gas (counterpoise)", "In water (no counterpoise)", "CCSD(T)", "Measured, gas (enthalpy)"],
                            "rows": [["G·C", str(len(g["hbonds"])), kjs(-g["binding_kj"]), kjs(-g["binding_water_kj"]), f"{r0(REF['gc'][0] * 4.184)} kJ/mol", f"{r0(REF['gc'][1] * 4.184)} kJ/mol"],
                                     ["A·T", str(len(a["hbonds"])), kjs(-a["binding_kj"]), kjs(-a["binding_water_kj"]), f"{r0(REF['at'][0] * 4.184)} kJ/mol", f"{r0(REF['at'][1] * 4.184)} kJ/mol"]]}})
    mols["pairs"] = {"gc": pair_entry(g, "G·C (three H-bonds)"), "at": pair_entry(a, "A·T (two H-bonds)")}

    # ------------------------------------------------------------ the bases' charge maps, pulled apart
    base = {}
    for d in (g, a):
        for side, b in (("base_A", d["bases"][0]), ("base_B", d["bases"][1])):
            s = d[side]["surface"]; e = {"key": b, "charge": 0, "atoms": d[side]["atoms"], "bonds": [[i, j, 0] for i, j in bonds_by_distance(d[side]["atoms"])]}
            e.update({k: s[k] for k in ("verts", "faces", "esp", "esp_min_au", "esp_max_au")})
            e["_v"] = unpack(s["verts"], "<f4").reshape(-1, 3); e["_f"] = unpack(s["faces"], "<u4").reshape(-1, 3); e["_e"] = unpack(s["esp"], "<f4"); base[b] = e
    col, sc = shared_scale(base, list(base))
    txt = ("Figure 28.3's charge maps, computed: each base of the two pairs alone, at its shape in the pair, side by side (turn them to find the pairing edges). Red is electron-rich (negative), blue electron-poor (positive). "
           "Each face is nearly neutral, as the textbook says, but the edges are not: guanine's pairing edge shows red (its C=O), then blue (two N–H), and cytosine's facing edge blue (N–H), red (its ring N) and red (its C=O), so the three contacts all match. "
           "Adenine and thymine match at two places. Turn a base around, or put A across from C, and red meets red: no pair.")
    views.append({"id": "edges", "kind": "3d", "tab": "Figure 28.3", "sub": "matching edges", "mols": ["G", "C", "A", "T"], "colors": col, "scale": sc,
                  "title": "Why G pairs with C and A with T", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* charge maps (electrostatic potential on the 0.002 e/bohr³ density surface), each base at its geometry in the B3LYP-D3 pair.",
                            "head": ["Base", "Pairs with", "Pairing-edge groups (in order)"],
                            "rows": [["guanine", "cytosine", "C=O, N–H, N–H₂"], ["cytosine", "guanine", "N–H₂, N, C=O"], ["adenine", "thymine", "N–H₂, N"], ["thymine", "adenine", "C=O, N–H"]]}})
    mols["edges"] = {b: mol_entry(base[b], f"{NAME[b]} ({b})") for b in ("G", "C", "A", "T")}

# ---------------------------------------------------------------- Figure 28.4: the measured double helix
rows, cols = [], []
for line in open(os.path.join(HERE, "1BNA.cif")):
    if line.startswith("_atom_site."): cols.append(line.split(".")[1].strip())
    elif line.startswith("ATOM"): rows.append(dict(zip(cols, line.split())))
for r in rows: r["atom"] = r["label_atom_id"].strip('"')
def xyz(r): return np.array([float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"])])
def get(ch, n, a): return xyz([r for r in rows if r["auth_asym_id"] == ch and int(r["auth_seq_id"]) == n and r["atom"] == a][0])
PAIRS = [(i, 25 - i) for i in range(1, 13)]
mid = np.array([(get("A", i, "C1'") + get("B", j, "C1'")) / 2 for i, j in PAIRS]); c0 = mid.mean(0)
u = np.linalg.svd(mid - c0)[2][0]; u = u if u @ (mid[-1] - mid[0]) > 0 else -u
rise = np.diff((mid - c0) @ u)
vec = np.array([get("B", j, "C1'") - get("A", i, "C1'") for i, j in PAIRS]); vp = vec - np.outer(vec @ u, u)
tw = np.array([np.degrees(np.arctan2(np.cross(vp[k], vp[k + 1]) @ u, vp[k] @ vp[k + 1])) for k in range(len(vp) - 1)])
allx = np.array([xyz(r) for r in rows])
def radial(p): q = p - c0; return np.linalg.norm(q - np.outer(q @ u, u), axis=1)
rP = radial(np.array([xyz(r) for r in rows if r["atom"] == "P"]))
rO = radial(np.array([xyz(r) for r in rows if r["atom"] in ("OP1", "OP2")]))
PA = {int(r["auth_seq_id"]): xyz(r) for r in rows if r["atom"] == "P" and r["auth_asym_id"] == "A"}
PB = {int(r["auth_seq_id"]): xyz(r) for r in rows if r["atom"] == "P" and r["auth_asym_id"] == "B"}
def groove(lo, hi): return min(np.linalg.norm(PA[i] - PB[j]) for i in PA for j in PB if lo <= i + j <= hi) - 5.8
minor, major = groove(28, 30), groove(21, 23)
seq = "".join({"DA": "A", "DT": "T", "DG": "G", "DC": "C"}[r["label_comp_id"]] for r in rows if r["auth_asym_id"] == "A" and r["atom"] == "C1'")
# frame: axis along x, centered; heavy atoms as in the crystal (no hydrogens)
e1 = u; e2 = np.cross(e1, [0, 0, 1.0]); e2 /= np.linalg.norm(e2); e3 = np.cross(e1, e2)
H = (allx - c0) @ np.array([e1, e2, e3]).T
hatoms = [{"el": r["type_symbol"], "xyz": [round(float(v), 3) for v in p]} for r, p in zip(rows, H)]
hb_bonds = []
base_idx = {(r["auth_asym_id"], i): r for i, r in enumerate(rows)}
for i, ri in enumerate(rows):
    if ri["auth_asym_id"] != "A" or ri["type_symbol"] not in "NO" or "'" in ri["atom"] or ri["atom"].startswith("OP"): continue
    for j, rj in enumerate(rows):
        if rj["auth_asym_id"] != "B" or rj["type_symbol"] not in "NO" or "'" in rj["atom"] or rj["atom"].startswith("OP"): continue
        if int(ri["auth_seq_id"]) + int(rj["auth_seq_id"]) == 25 and np.linalg.norm(allx[i] - allx[j]) < 3.3: hb_bonds.append([i, j, "hb"])
pitch = float(rise.mean() * 360 / tw.mean())
txt = ("Figure 28.4, measured: a little more than one turn of real B-DNA, the self-complementary 12-base-pair duplex "
       f"5′-{seq}-3′ whose crystal structure was solved in 1981 (Protein Data Bank entry 1BNA; heavy atoms only, base-pair hydrogen bonds dashed). Measured from its coordinates here: "
       f"each base pair sits {A(rise.mean())} above the last (range {rise.min():.1f}–{rise.max():.1f} Å) and is turned {tw.mean():.1f}° from it, so a full turn takes {360 / tw.mean():.1f} base pairs and {pitch:.0f} Å, "
       f"the textbook's 10 base pairs and 34 Å. The phosphorus atoms lie {A(rP.mean(), 1)} from the axis and the outer phosphate oxygens about {A(rO.mean(), 1)}, a backbone cylinder roughly {2 * rO.mean():.0f} Å across (textbook: 20 Å). "
       f"Across the grooves, the usual measure (closest phosphorus-to-phosphorus distance minus 5.8 Å for the phosphate groups) gives about {major:.0f} Å for the major groove, close to the textbook's 12 Å, but only {minor:.0f} Å for the minor groove at its narrowest, in the A·T-rich middle. "
       "That narrowing is a known feature of A·T-rich stretches; the textbook's 6 Å is a typical value for B-DNA. Rotate the model to look down a groove.")
views.append({"id": "helix", "kind": "3d", "tab": "Figure 28.4", "sub": "the double helix", "mols": ["dna"], "title": "The double helix, measured", "text": txt,
              "table": {"caption": "Measured from the crystal structure 1BNA (Drew, Wing, Takano, Broka, Tanaka, Itakura & Dickerson, <i>Proc. Natl. Acad. Sci. USA</i> 1981, 78, 2179; rcsb.org). Axis fitted through the midpoints of the C1′–C1′ lines of the 12 base pairs; rise and twist between neighboring pairs.",
                        "head": ["", "Measured here (1BNA)", "Textbook (Figure 28.4)"],
                        "rows": [["rise per base pair", A(rise.mean()), "3.4 Å (34 Å ÷ 10)"], ["twist per base pair", f"{tw.mean():.1f}°", "36° (360° ÷ 10)"], ["base pairs per turn", f"{360 / tw.mean():.1f}", "10"],
                                 ["length of one turn", f"{pitch:.0f} Å", "34 Å"], ["phosphorus to axis", A(rP.mean(), 1), ""], ["backbone width (outer phosphate O)", f"{2 * rO.mean():.0f} Å", "20 Å"],
                                 ["major groove", f"{major:.0f} Å", "12 Å"], ["minor groove, narrowest", f"{minor:.0f} Å", "6 Å"]]}})
mols["helix"] = {"dna": {"name": f"5′-{seq}-3′ duplex (1BNA)", "charge": 0, "atoms": hatoms, "bonds": bonds_by_distance(hatoms) + hb_bonds}}

# ---------------------------------------------------------------- Section 28.1: the phosphodiester backbone
if "phosphate" in M:
    p = M["phosphate"]; Pi = [i for i, a in enumerate(p["atoms"]) if a["el"] == "P"][0]
    nb = [b if a == Pi else a for a, b, *_ in p["bonds"] if Pi in (a, b)]
    xo = [i for i in nb if not any(p["atoms"][j]["el"] == "C" for a, b, *_ in p["bonds"] if i in (a, b) for j in (a, b) if j != i)]
    eo = [i for i in nb if i not in xo]
    qx, qe, qP = [p["iao_charges"][i] for i in xo], [p["iao_charges"][i] for i in eo], p["iao_charges"][Pi]
    def e(x): return f"{x:+.2f} e".replace("-", "−")
    txt = ("Section 28.1, computed: dimethyl phosphate, (CH₃O)₂PO₂⁻, the smallest model of the link between two nucleotides, RO–PO₂⁻–OR′, with its charge map. "
           f"The negative charge is not on one oxygen. The two oxygens bonded only to phosphorus come out identical, {e(qx[0])} each by this way of dividing up the electrons, with equal P–O bonds of {A(bond(p, Pi, xo[0]), 3)}, between a single and a double bond: "
           f"the charge is shared between them by resonance. The two ester oxygens, bonded to the sugars in DNA, are less negative ({e(qe[0])}) and joined to P by longer single bonds ({A(bond(p, Pi, eo[0]), 3)}), and phosphorus carries {e(qP)}. "
           "Every link in a DNA chain carries one such charge, so a strand is a long polyanion: it dissolves in water, attracts Mg²⁺ and other cations and positively charged proteins, and moves toward the positive electrode in gel electrophoresis.")
    col, sc = median_scale(["phosphate"], lambda k: M[k]["_e"], "The anion is negative everywhere; this scale is centered on its median potential, to show where the charge sits.", "more electron-rich")
    views.append({"id": "backbone", "kind": "3d", "tab": "Section 28.1", "sub": "the backbone link", "mols": ["phosphate"], "colors": col, "scale": sc,
                  "title": "The phosphodiester link: one negative charge, shared", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at the B3LYP/6-31G* gas-phase geometry (PySCF); IAO partial charges.",
                            "head": ["Atom", "Bonded to", "P–O bond", "Charge"],
                            "rows": [["O (nonbridging)", "P only", A(bond(p, Pi, xo[0]), 3), e(qx[0])], ["O (nonbridging)", "P only", A(bond(p, Pi, xo[1]), 3), e(qx[1])],
                                     ["O (ester)", "P and CH₃", A(bond(p, Pi, eo[0]), 3), e(qe[0])], ["P", "", "", e(qP)]]}})
    mols["backbone"] = {"phosphate": mol_entry(p, "dimethyl phosphate anion")}

# ---------------------------------------------------------------- Section 28.7, step 2: the DMT cation
if all(k in M for k in ("tr_cat", "dmt_cat", "tr_oh", "dmt_oh")):
    def sg(x): return f"{x:+.2f}".replace("-", "−")
    def iso(w): return ((M["dmt_cat"][w] - M["dmt_oh"][w]) - (M["tr_cat"][w] - M["tr_oh"][w])) * HART
    ew, eg = iso("energy_water_hartree"), iso("energy_hartree")
    meas = 5.708 * (6.63 - 1.24)   # 2.303RT x (pKR+ difference), 25 °C
    def central(d):
        """The trityl carbon: three carbon neighbors, no H, and each neighbor is itself a ring carbon with no H (an ipso
        carbon); a ring's own ipso carbon fails that test because its other neighbors carry H (review, Dec 2026)."""
        nb = {i: [] for i in range(len(d["atoms"]))}
        for x, y, *_ in d["bonds"]: nb[x].append(y); nb[y].append(x)
        el = [a["el"] for a in d["atoms"]]
        def bare_c3(i): return el[i] == "C" and len(nb[i]) == 3 and all(el[j] == "C" for j in nb[i])
        c = [i for i in range(len(el)) if bare_c3(i) and all(bare_c3(j) for j in nb[i])]
        assert len(c) == 1, c
        return c[0]
    qc_t, qc_d = M["tr_cat"]["iao_charges"][central(M["tr_cat"])], M["dmt_cat"]["iao_charges"][central(M["dmt_cat"])]
    oq = [M["dmt_cat"]["iao_charges"][i] for i, a in enumerate(M["dmt_cat"]["atoms"]) if a["el"] == "O"]
    oq_oh = [M["dmt_oh"]["iao_charges"][i] for i, a in enumerate(M["dmt_oh"]["atoms"]) if a["el"] == "O" and any(M["dmt_oh"]["atoms"][j]["el"] == "C" and j != i for x, y, *_ in M["dmt_oh"]["bonds"] if i in (x, y) for j in (x, y)) and sum(1 for x, y, *_ in M["dmt_oh"]["bonds"] if i in (x, y) and M["dmt_oh"]["atoms"][y if x == i else x]["el"] == "C") == 2]
    txt = ("Section 28.7, step 2, computed: the trityl (triphenylmethyl) cation and the 4,4′-dimethoxytrityl (DMT) cation that leaves when acid removes the 5′ protecting group, with charge maps. "
           "Both are flat at the central carbon (its three bond angles add up to 360°), with the rings turned 30–38° out of that plane like the blades of a propeller. "
           f"How much easier do the two methoxy groups make the cation? For the exchange Tr⁺ + DMT–OH → Tr–OH + DMT⁺, the calculation gives {kj(ew)} in water ({kj(eg)} in the gas phase): the DMT cation is that much more stable, relative to its alcohol, than trityl. "
           f"Measured, the DMT cation forms from its alcohol 10<sup>5.4</sup> times more readily (pK<sub>R+</sub> −1.24 against −6.63), worth {r0(meas)} kJ/mol. "
           f"The oxygen lone pairs push electrons into the rings, and the positive charge spreads out to them: the central carbon carries {sg(qc_t)} e in trityl but only {sg(qc_d)} e in DMT, and the two methoxy oxygens are less negative in the cation ({np.mean(oq):.2f} e) than in the alcohol ({np.mean(oq_oh):.2f} e). "
           "That stability is why DMT ethers come off with mild dichloroacetic acid, by S<sub>N</sub>1, without harming the rest of the chain, and the bright orange DMT cation lets a synthesizer measure each coupling.").replace("(-0.", "(−0.")
    col, sc = median_scale(["tr_cat", "dmt_cat"], lambda k: M[k]["_e"], "Both cations share this scale, centered on their median potential (both are cations, so the whole surface is positive).", "less positive", rich="less electron-poor", poor="more electron-poor")
    views.append({"id": "dmt", "kind": "3d", "tab": "Section 28.7", "sub": "the DMT cation", "mols": ["tr_cat", "dmt_cat"], "colors": col, "scale": sc,
                  "title": "Why the DMT group comes off so easily", "text": txt,
                  "table": {"caption": "B3LYP-D3(BJ)/6-31+G* at B3LYP-D3(BJ)/6-31G* gas-phase geometries (ORCA), electronic energies, water by CPCM; IAO charges (PySCF, B3LYP/6-31+G*). "
                                       "Measured: pK<sub>R+</sub> for R⁺ + H₂O ⇌ ROH + H⁺ in aqueous sulfuric acid, Deno, Jaruzelski & Schriesheim, <i>J. Am. Chem. Soc.</i> 1955, 77, 3044; 5.39 pK units × 5.71 kJ/mol at 25 °C.",
                            "head": ["", "Tr⁺ + DMT–OH → Tr–OH + DMT⁺", "Central carbon charge"],
                            "rows": [["trityl cation", "", f"{sg(qc_t)} e"], ["DMT cation", "", f"{sg(qc_d)} e"], ["computed, water", kj(ew), ""], ["computed, gas", kj(eg), ""], ["measured (from pK<sub>R+</sub>)", f"−{r0(meas)} kJ/mol", ""]]}})
    mols["dmt"] = {"tr_cat": mol_entry(M["tr_cat"], "trityl cation"), "dmt_cat": mol_entry(M["dmt_cat"], "DMT cation")}

ORDER = ["backbone", "pairs", "edges", "helix", "dmt"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>The base pairs were built from the bases of G4·C21 and A5·T20 in the B-DNA crystal structure 1BNA, with each C1′ made a methyl group and hydrogens added with RDKit, pre-optimized with GFN2-xTB, "
       "and then optimized with B3LYP-D3(BJ)/6-31G* in ORCA 6.1.1 (RIJCOSX), as were each base alone, the trityl and DMT cations and their alcohols (GFN2-xTB starts, lowest of 12 conformers). "
       "B3LYP-D3(BJ)/6-31+G* single points gave energies in the gas phase and in water (CPCM). The pairs' gas-phase energies are counterpoise-corrected (each base computed with and without its partner's basis functions, B3LYP/6-31+G*, PySCF), "
       "and the charge maps (electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface) and IAO partial charges come from B3LYP/6-31+G* in PySCF at the ORCA geometries. "
       "The dimethyl phosphate anion was optimized at B3LYP/6-31G* and computed at B3LYP/6-31+G* in PySCF.</p>"
       "<p>The double helix is not computed: it is the measured crystal structure 1BNA (Protein Data Bank), and the rise, twist, radii and groove widths were measured from its coordinates here.</p>"
       "<p>All energies are electronic, for one structure each: no zero-point, thermal or entropy terms, and water only as a continuum. Measured and benchmark values are cited where they are given.</p>")
index = {"title": "Nucleic acids, computed", "where": "Live figure for Sections 28.1, 28.2 and 28.7 and Figures 28.3 and 28.4",
         "caption": "<b>Live figure.</b> The G·C and A·T base pairs and the matching charge maps of their edges, the measured double helix, the phosphodiester link, and the DMT cation of DNA synthesis.",
         "credit": "An original companion figure for Chapter 28 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
if M: records(M, os.path.join(HERE, "nuc28_records"))
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Nucleic acids")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"])
