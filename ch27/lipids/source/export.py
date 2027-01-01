"""Package the Chapter 27 molecules (LIPID27_OUT/<key>.json from compute.py) for the live figure.
Writes ../data/index.js and ../data/<view>.js, lipid27_records/, and figure.template.html.
Run: LIPID27_OUT=/path python3 export.py
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("LIPID27_OUT", os.path.join(HERE, "lipid27_data"))
M = load_dir(IN)
def E(k, w=True): return M[k]["energy_water_hartree" if w else "energy_hartree"]
def dE(a, b, w=True): return (E(a, w) - E(b, w)) * HART
def dX(a, b): return (M[a]["energy_xtb_hartree"] - M[b]["energy_xtb_hartree"]) * HART
def X(d): return np.array([a["xyz"] for a in d["atoms"]])
def nbrs(d, i): return [b if a == i else a for a, b, *_ in d["bonds"] if i in (a, b)]
def group_q(d, i): return d["iao_charges"][i] + sum(d["iao_charges"][j] for j in nbrs(d, i) if d["atoms"][j]["el"] == "H")
def plain_entry(d, name): return {"name": name, "charge": d["charge"], "atoms": d["atoms"], "bonds": [[i, j] for i, j, *_ in d["bonds"]]}
def kjs(x): return kj(x).lstrip("+")
def A(x, nd=2): return f"{x:.{nd}f} Å"
def anion_scale(keys, note, **lab):   # for two ions of the same charge: one scale centered on their median potential
    allv = np.concatenate([M[k]["_e"] for k in keys]); c1, sc, (lo, hi) = range_scale(allv, **lab)
    sc["note"] = note.replace("{range}", f"from {kj(lo)} to {kj(hi)}"); return {k: c1 for k in keys}, sc
for k, d in M.items(): print(k, d.get("seconds"), "s", d.get("converged", ""))
views, mols = [], {}

# ---------------------------------------------------------------- Section 27.1: straight and kinked chains
FAK = [("stearic", "stearic", 68.8), ("oleic", "oleic (cis)", 13.4), ("elaidic", "elaidic (trans)", None), ("linolenic", "linolenic", -11)]
if all(k in M for k, *_ in FAK):
    def ends(d):   # the two chain ends: the carboxyl carbon and the methyl carbon farthest from it
        x = X(d); cs = [i for i, a in enumerate(d["atoms"]) if a["el"] == "C"]
        c1 = [i for i in cs if sum(1 for j in nbrs(d, i) if d["atoms"][j]["el"] == "O") == 2][0]
        cn = max(cs, key=lambda i: np.linalg.norm(x[i] - x[c1])); return c1, cn, float(np.linalg.norm(x[c1] - x[cn]))
    L = {k: ends(M[k])[2] for k, *_ in FAK}
    def bend(d):   # angle between the axes of the two C8 halves on either side of C9=C10 (SMILES order: C18 methyl is atom 0)
        x = X(d)
        def ax(idx):
            P = x[idx]; u = np.linalg.svd(P - P.mean(0))[2][0]; return u if np.dot(P[-1] - P[0], u) > 0 else -u
        return float(np.degrees(np.arccos(np.clip(ax(list(range(0, 8))) @ ax(list(range(10, 18))), -1, 1))))
    B = {k: bend(M[k]) for k in ("stearic", "oleic", "elaidic")}
    et = dX("elaidic", "oleic")
    txt = ("Section 27.1, computed: four C18 fatty acids, each built with its chain stretched out and then optimized (GFN2-xTB): one extended conformer each, not the lowest-energy one. "
           f"Stearic acid, with no double bond, is a straight zigzag {A(L['stearic'], 1)} from the carboxyl carbon to the far methyl carbon. "
           f"Oleic acid's single cis double bond bends the chain in the middle by about {B['oleic']:.0f}°, so its ends are only {A(L['oleic'], 1)} apart; linolenic acid's three cis double bonds give {A(L['linolenic'], 1)} in the conformer built here (a floppy chain like this takes many shapes). "
           f"Elaidic acid has the same double bond, but trans: its two halves stay nearly in line (bent {B['elaidic']:.0f}°), and its ends are {A(L['elaidic'], 1)} apart, almost like stearic acid's. "
           "Straight chains line up side by side and pack into a crystal; bent ones can't, which is why stearic acid melts at 68.8 °C and oleic acid at 13.4 °C (Table 27.1), and why a trans fat behaves more like a saturated one than like the oil it came from. "
           + (f"The trans isomer also comes out the more stable one, by {kjs(-et)} (GFN2-xTB electronic energy, one conformer each), the same direction as in simple alkenes, though twice the measured free-energy difference for trans- and cis-2-butene (2.8 kJ/mol, Section 7.6); the two numbers measure different things." if r0(et) < 0 else ""))
    views.append({"id": "fatty", "kind": "3d", "tab": "Section 27.1", "sub": "straight and kinked", "mols": [k for k, *_ in FAK], "title": "Straight chains and kinked chains", "text": txt,
                  "table": {"caption": "GFN2-xTB geometries (gas phase), xtb 6.8, started from fully extended chains. Melting points from Table 27.1.",
                            "head": ["Fatty acid", "C=C", "Bend at C9=C10", "End to end (C1 to C18)", "Melting point"],
                            "rows": [["stearic", "none", f"{B['stearic']:.0f}°", A(L["stearic"], 1), "68.8 °C"], ["oleic", "one cis", f"{B['oleic']:.0f}°", A(L["oleic"], 1), "13.4 °C"],
                                     ["elaidic", "one trans", f"{B['elaidic']:.0f}°", A(L["elaidic"], 1), ""], ["linolenic", "three cis", "", A(L["linolenic"], 1), "−11 °C"]]}})
    def upright(e):   # stand each chain on end (90° about z), so the four sit side by side like chains in a crystal
        e = dict(e); e["atoms"] = [{"el": a["el"], "xyz": [round(-a["xyz"][1], 4), round(a["xyz"][0] + 5.0, 4), a["xyz"][2]]} for a in e["atoms"]]; return e   # raised 5 Å so the labels under the longest chains stay in view
    mols["fatty"] = {k: upright(plain_entry(M[k], n)) for k, n, _ in FAK}

# ---------------------------------------------------------------- Section 27.2, Figure 27.2: soap and detergent
if all(k in M for k in ("laurate", "dbs")):
    la, db = M["laurate"], M["dbs"]
    def head(d, center):   # the charged head: the carboxyl C or sulfonate S and its oxygens
        idx = [center] + [j for j in nbrs(d, center) if d["atoms"][j]["el"] == "O"]; return idx, sum(d["iao_charges"][i] for i in idx)
    cC = [i for i, a in enumerate(la["atoms"]) if a["el"] == "C" and sum(1 for j in nbrs(la, i) if la["atoms"][j]["el"] == "O") == 2][0]
    cS = [i for i, a in enumerate(db["atoms"]) if a["el"] == "S"][0]
    _, hl = head(la, cC); _, hd = head(db, cS)
    oq_l = [la["iao_charges"][j] for j in nbrs(la, cC) if la["atoms"][j]["el"] == "O"]; oq_d = [db["iao_charges"][j] for j in nbrs(db, cS) if db["atoms"][j]["el"] == "O"]
    txt = ("Figure 27.2, computed: the anion of lauric acid (C12), a typical soap, and a dodecylbenzenesulfonate, a typical synthetic detergent, each stretched out and optimized, with charge maps. "
           "Both are long, nonpolar hydrocarbon tails with a small charged head (deep red). On the map the tails are pale, the middle of the scale: the whole ion carries the charge, so its potential is negative everywhere, but the tail carbons' own partial charges are nearly zero. "
           f"Adding up the partial charges, the soap's –CO₂⁻ group carries {abs(hl):.2f} of its one negative charge and the detergent's –SO₃⁻ group {abs(hd):.2f}; most of the rest sits on the carbons right next to the head, and the carbons of the far tail carry about a hundredth of a charge each, practically none. "
           "That split personality is why soaps clean: in water the tails cluster together inside a micelle, where grease dissolves, and the charged heads face the water. "
           "The heads differ: a sulfonate is the anion of a strong acid, with three oxygens to share the charge instead of two (in the computed charges, the benzene ring next to it also takes up part of it), and its calcium and magnesium salts, unlike a soap's, stay dissolved, so it leaves no scum in hard water.")
    col, sc = anion_scale(["laurate", "dbs"], "Both anions share this scale, {range} (the 2nd to 98th percentile of their potentials; both are anions, so the whole surface is negative). Pale is the middle of that range, not zero.")
    views.append({"id": "soap", "kind": "3d", "tab": "Figure 27.2", "sub": "soap and detergent", "mols": ["laurate", "dbs"], "colors": col, "scale": sc,
                  "title": "A soap and a detergent: charged heads, nonpolar tails", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* single points, IAO partial charges. Geometries: laurate optimized at B3LYP/6-31G* from an extended chain pre-optimized with GFN2-xTB; the detergent anion at its GFN2-xTB geometry.",
                            "head": ["Anion", "Head group", "Charge on the head", "Charge on the rest"],
                            "rows": [["laurate (soap)", "–CO₂⁻", f"{hl:.2f} e".replace("-", "−"), f"{-1 - hl:.2f} e".replace("-", "−")],
                                     ["dodecylbenzenesulfonate (detergent)", "–SO₃⁻", f"{hd:.2f} e".replace("-", "−"), f"{-1 - hd:.2f} e".replace("-", "−")]]}})
    mols["soap"] = {"laurate": mol_entry(la, "laurate (soap)"), "dbs": mol_entry(db, "dodecylbenzenesulfonate (detergent)")}

# ---------------------------------------------------------------- Section 27.5, Figure 27.10: IPP, DMAPP and their cations
if all(k in M for k in ("isoprenol", "prenol", "tert_cation", "prenyl_cation")):
    g, w = dE("prenol", "isoprenol", False), dE("prenol", "isoprenol")
    p = M["prenyl_cation"]   # 0 CH3, 1 C3, 2 CH3, 3 C2, 4 C1
    b12, b23 = bond(p, 4, 3), bond(p, 3, 1)
    pr = M["prenol"]; s12, d23 = bond(pr, 4, 3), bond(pr, 3, 1)   # prenol: 0 CH3, 1 C3, 2 CH3, 3 C2, 4 C1, 5 O
    q1, q3 = group_q(p, 4), group_q(p, 1)
    t = M["tert_cation"]; qt = group_q(t, 1)
    def _c1c2(d):   # C1 (bonded to O) and C2 (its carbon neighbor)
        o = [i for i, a in enumerate(d["atoms"]) if a["el"] == "O"][0]
        c1 = [j for j in nbrs(d, o) if d["atoms"][j]["el"] == "C"][0]
        return c1, [j for j in nbrs(d, c1) if d["atoms"][j]["el"] == "C"][0]
    tc1, tc2 = _c1c2(t); ic1, ic2 = _c1c2(M["isoprenol"])
    qm = group_q(p, 0) + group_q(p, 2)
    txt = ("Section 27.5, computed. The diphosphate group is left off here: 3-methylbut-3-en-1-ol has the carbon skeleton of IPP and 3-methylbut-2-en-1-ol that of DMAPP. "
           + (f"The DMAPP skeleton, with its more substituted (trisubstituted) double bond, is {kjs(-g)} lower in the gas phase and {kjs(-w)} lower in water, the direction in which IPP isomerase runs, though these are electronic energies of the alcohol skeletons, without the diphosphate, one conformer each and no entropy terms. " if r0(w) < 0 else
              f"The two skeletons come out within {abs(r0(w))} kJ/mol of each other in water. ")
           + f"IPP isomerase goes through the tertiary carbocation (left map): its positive carbon is stabilized by its three alkyl neighbors, whose C–H and C–C bonds share some of the charge by hyperconjugation. In this gas-phase model, with –OH in place of the diphosphate, that goes further than in the enzyme: the C1–C2 bond stretches to {A(bond(t, tc1, tc2), 2)} (from {A(bond(M['isoprenol'], ic1, ic2), 2)} in the alcohol) and the CH₂OH carbon carries as much positive charge as the cationic carbon, partway toward splitting into isobutene and CH₂=OH⁺. "
           + f"DMAPP's allylic cation (right map), which forms when its diphosphate leaves, is stabilized by resonance as well: the charge is shared by C1 (+{q1:.2f} e, with its hydrogens), C3 (+{q3:.2f} e) and the two methyls on C3 (+{qm:.2f} e together), and the bonds between them are in between single and double: compared with the alcohol, the C1–C2 single bond shortens from {A(s12, 3)} to {A(b12, 3)} and the C2=C3 double bond lengthens from {A(d23, 3)} to {A(b23, 3)}. "
           "That shared charge is why DMAPP ionizes so readily, and IPP's double bond then attacks C1, the unhindered end, to make geranyl diphosphate.")
    col, sc = anion_scale(["tert_cation", "prenyl_cation"], "Both cations share this scale, {range}, the 2nd to 98th percentile of their potentials (both are cations, so the whole surface is positive).", rich="less electron-poor", poor="more electron-poor")
    views.append({"id": "ipp", "kind": "3d", "tab": "Section 27.5", "sub": "IPP and DMAPP", "mols": ["isoprenol", "prenol", "tert_cation", "prenyl_cation"], "colors": col, "scale": sc,
                  "title": "IPP, DMAPP and their carbocations", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* gas-phase geometries; electronic energies; water by IEF-PCM; IAO charges summed over each carbon and its hydrogens.",
                            "head": ["", "Energy, gas", "Energy, water", "Note"],
                            "rows": [["IPP skeleton (3-methylbut-3-en-1-ol)", "0 kJ/mol", "0 kJ/mol", "1,1-disubstituted C=C"], ["DMAPP skeleton (3-methylbut-2-en-1-ol)", kj(g), kj(w), "trisubstituted C=C"],
                                     ["tertiary cation (IPP isomerase)", "", "", f"C⁺ +{qt:.2f} e; CH₂OH +{group_q(t, tc1):.2f} e; C1–C2 {A(bond(t, tc1, tc2), 3)}"], ["allylic cation from DMAPP", "", "", f"C1 +{q1:.2f} e, C3 +{q3:.2f} e; C1–C2 {A(b12, 3)}, C2–C3 {A(b23, 3)}"]]}})
    mols["ipp"] = {"isoprenol": plain_entry(M["isoprenol"], "IPP skeleton"), "prenol": plain_entry(M["prenol"], "DMAPP skeleton"),
                   "tert_cation": mol_entry(t, "tertiary cation"), "prenyl_cation": mol_entry(p, "allylic cation")}

# ---------------------------------------------------------------- Section 27.6: cis- and trans-decalin
if all(k in M for k in ("cisdec", "transdec")):
    g, w = dE("cisdec", "transdec", False), dE("cisdec", "transdec")
    txt = ("Section 27.6, computed: cis-decalin (left) and trans-decalin (right), both rings chairs. "
           "In trans-decalin each ring is attached to the other through two equatorial bonds, and the molecule is flat and rigid, like the trans-fused B and C rings of a steroid; in cis-decalin one of those bonds is axial, the molecule bends like a tent, and its inner, concave face is more crowded. "
           f"Computed, cis-decalin is {kjs(g)} higher in energy than trans in the gas phase ({kjs(w)} in water). Measured, the difference is about 13 kJ/mol (enthalpy, gas phase). "
           "Trans-decalin also can't ring-flip: flipping one chair would make both of the shared bonds axial, and two axial bonds on neighboring carbons point in opposite directions (180° apart), too far for the other ring to span. Cis-decalin can.")
    views.append({"id": "decalin", "kind": "3d", "tab": "Section 27.6", "sub": "cis and trans decalin", "mols": ["cisdec", "transdec"], "title": "cis- and trans-Decalin", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* gas-phase geometries; electronic energies; water by IEF-PCM. Measured: ΔH for cis → trans, −13.3 kJ/mol (gas phase), NIST Chemistry WebBook (Nuzzi, 1984).",
                            "head": ["Decalin", "Ring fusion", "Energy, gas", "Energy, water"],
                            "rows": [["trans", "two equatorial bonds", "0 kJ/mol", "0 kJ/mol"], ["cis", "one axial, one equatorial", kj(g), kj(w)], ["measured (cis − trans)", "", "+13 kJ/mol (enthalpy)", ""]]}})
    mols["decalin"] = {"cisdec": plain_entry(M["cisdec"], "cis-decalin"), "transdec": plain_entry(M["transdec"], "trans-decalin")}

# ---------------------------------------------------------------- Section 27.6: cholesterol's equatorial OH
if all(k in M for k in ("chol", "epichol")):
    g, w, x = dE("epichol", "chol", False), dE("epichol", "chol"), dX("epichol", "chol")
    small = abs(w) < 3 and abs(g) < 3
    txt = ("Section 27.6, computed: cholesterol, with its 3-OH equatorial (left), and its C3 epimer epicholesterol, with the 3-OH axial (right). Both were optimized with GFN2-xTB, the epimer made from the cholesterol structure by swapping the –OH and –H on C3, so the rest of the skeleton is the same (the O–H groups ended up pointing differently, one rotamer each). "
           + (f"The calculation finds almost no difference between them: epicholesterol is {kj(g)} relative to cholesterol in the gas phase and {kj(w)} in water (B3LYP single points), and {kj(x)} with GFN2-xTB. "
              "Part of the reason is in ring A itself. On cyclohexane an axial –OH bumps two axial hydrogens on its own face (1,3-diaxial interactions); here C5 is part of the C5=C6 double bond and has no axial hydrogen, so the axial 3-OH has only one neighbor to bump, on C1. "
              "A difference of a kilojoule or two is also smaller than the error of a calculation on one conformer of each, so the calculation can't rank them. The textbook's point is about steric preference in general (equatorial is usually more favorable); the observation that natural cholesterol has the 3β-OH equatorial doesn't by itself show that equatorial is more stable here. "
              if small else
              f"With the –OH axial the molecule is {kjs(g)} higher in energy in the gas phase and {kjs(w)} in water (B3LYP single points; GFN2-xTB gives {kj(x)}), a cost like that of an axial –OH on cyclohexane. ")
           + "Rotate the model to see the flat, rigid ring system: the B–C and C–D fusions are trans, and at the A–B junction cholesterol's C5=C6 double bond flattens the rings.")
    views.append({"id": "cholesterol", "kind": "3d", "tab": "Section 27.6", "sub": "cholesterol's OH", "mols": ["chol", "epichol"], "title": "Cholesterol: equatorial or axial –OH?", "text": txt,
                  "table": {"caption": "GFN2-xTB geometries (gas phase); B3LYP/6-31G* single points in the gas phase and in water (IEF-PCM) at those geometries; electronic energies.",
                            "head": ["", "3-OH", "B3LYP, gas", "B3LYP, water", "GFN2-xTB"],
                            "rows": [["cholesterol (3β)", "equatorial", "0 kJ/mol", "0 kJ/mol", "0 kJ/mol"], ["epicholesterol (3α)", "axial", kj(g), kj(w), kj(x)]]}})
    mols["cholesterol"] = {"chol": plain_entry(M["chol"], "cholesterol (equatorial OH)"), "epichol": plain_entry(M["epichol"], "epicholesterol (axial OH)")}

BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>The decalins, the IPP and DMAPP models and their carbocations, and the soap anion were optimized at B3LYP/6-31G* with PySCF and geomeTRIC in the gas phase (the detergent anion was left at its GFN2-xTB geometry), "
       "and B3LYP/6-31+G* single points gave energies in the gas phase and in water (IEF-PCM), IAO partial charges, and the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface (the charge maps). "
       "The two long anions were first built with their chains fully extended (all-anti) and optimized with GFN2-xTB, so that the chain stays extended.</p>"
       "<p>The four fatty acids were built extended (every chain C–C bond anti; for the skew bonds next to each C=C, the combination of ±120° that gives the most extended chain) and optimized with GFN2-xTB (xtb 6.8) alone. Cholesterol (lowest of 20 MMFF conformers) was optimized with GFN2-xTB; epicholesterol was made from it by swapping the 3-OH and 3-H and optimized the same way; "
       "B3LYP/6-31G* single points at those geometries gave their energies.</p>"
       "<p>All energies are electronic, for one conformer each: no zero-point, thermal or entropy terms, and water only as a continuum. Measured values are cited where they are given.</p>")
index = {"title": "Lipids, computed", "where": "Live figure for Sections 27.1, 27.2, 27.5 and 27.6 and Figures 27.2 and 27.10",
         "caption": "<b>Live figure.</b> Straight and kinked fatty acids, a soap and a detergent with their charged heads, IPP, DMAPP and their carbocations, cis- and trans-decalin, and cholesterol's equatorial –OH, computed.",
         "credit": "An original companion figure for Chapter 27 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
records(M, os.path.join(HERE, "lipid27_records"))
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Lipids")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"])
