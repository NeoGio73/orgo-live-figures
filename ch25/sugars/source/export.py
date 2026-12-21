"""Package the Chapter 25 molecules (SUGAR25_OUT/<key>.json from orca_import.py + surfaces.py) for the live figure.
Writes ../data/index.js and ../data/<view>.js, sugar25_records/, and figure.template.html.
Measured equilibria for comparison are the textbook's (Section 25.5): glucose 37 : 63 alpha : beta;
D-fructose in water 68% beta-pyranose and 22.4% beta-furanose.
Run: SUGAR25_OUT=/path python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("SUGAR25_OUT", os.path.join(HERE, "sugar25_data"))
M = load_dir(IN)
RT = 8.314462618e-3 * 298.15
def E(k, w=True): return M[k]["energy_water_hartree" if w else "energy_hartree"]
def dE(a, b, w=True): return (E(a, w) - E(b, w)) * HART
def plain_entry(d, name): return {"name": name, "charge": 0, "atoms": d["atoms"], "bonds": [[i, j] for i, j, *_ in d["bonds"]]}
def X(d): return np.array([a["xyz"] for a in d["atoms"]])
def kjs(x): return kj(x).lstrip("+") if r0(x) >= 0 else kj(x)
views, mols = [], {}
G_GLC = RT * np.log(63 / 37)        # measured, beta favored
G_FRU = RT * np.log(68 / 22.4)      # measured, pyranose favored
for k, d in M.items():
    print(k, "kept", d["kept_ring_form"], "imag", d["imag_cm"], "conv", d["opt_converged"])

# ---------------------------------------------------------------- Figure 25.5: anomers
if all(k in M for k in ("aGlc", "bGlc")):
    g, w = dE("aGlc", "bGlc", False), dE("aGlc", "bGlc")
    def side(x): return "the α anomer lower" if r0(x) < 0 else ("the β anomer lower" if r0(x) > 0 else "the two the same")
    txt = (f"Figure 25.5, computed. α-D-Glucopyranose (C1 –OH axial) and β-D-glucopyranose (C1 –OH equatorial), each in its normal chair. "
           f"Energy of α relative to β: {kj(g)} in the gas phase ({side(g)}), {kj(w)} in water ({side(w)}). "
           f"The measured 37 : 63 mixture corresponds to only {G_GLC:.1f} kJ/mol in favor of β, smaller than the error of this kind of calculation, "
           "and in a single molecule the answer also depends on how the –OH groups hydrogen-bond to one another, which water changes. "
           "So read these numbers for their size: the two anomers are close in energy, as the 37 : 63 mixture says, even though α has an axial –OH. "
           + ("α is favored more in the gas phase than in water, the pattern expected for the anomeric effect, which water weakens. " if g < w else "")
           + "Why an axial –OH at C1 costs so little is the anomeric effect (see that view).")
    col, sc = shared_scale(M, ["aGlc", "bGlc"])
    views.append({"id": "anomers", "kind": "3d", "tab": "Figure 25.5", "sub": "α and β anomers", "mols": ["aGlc", "bGlc"], "colors": col, "scale": sc,
                  "title": "α- and β-D-glucopyranose", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries (ORCA), electronic energies; water by CPCM. Measured: the textbook's 37 : 63 equilibrium.",
                            "head": ["Anomer", "C1 –OH", "Energy, gas", "Energy, water"],
                            "rows": [["α-D-glucopyranose", "axial", kj(g), kj(w)], ["β-D-glucopyranose", "equatorial", "0 kJ/mol", "0 kJ/mol"],
                                     ["measured (37 : 63)", "", "", f"α {G_GLC:.1f} kJ/mol higher (free energy)"]]}})
    mols["anomers"] = {k: mol_entry(M[k], n) for k, n in (("aGlc", "α-D-glucopyranose"), ("bGlc", "β-D-glucopyranose"))}

# ---------------------------------------------------------------- Section 25.5: all equatorial vs all axial
if all(k in M for k in ("bGlc", "bGlc1C4")):
    g, w = dE("bGlc1C4", "bGlc", False), dE("bGlc1C4", "bGlc")
    kept = M["bGlc1C4"]["kept_ring_form"]
    txt = (f"β-D-Glucopyranose has every substituent equatorial in its normal chair (left). Flip the ring and all five become axial (right). "
           f"The flipped chair is {kjs(g)} higher in the gas phase and {kjs(w)} higher in water"
           + (", " if kept else " (the flipped ring did not stay a perfect chair during the optimization, so take this as a lower limit), ")
           + "far more than the 37 : 63 anomer balance, which is why β-D-glucopyranose sits almost entirely in the all-equatorial chair, "
           "the least crowded of the eight D-aldohexoses.")
    views.append({"id": "flip", "kind": "3d", "tab": "Section 25.5", "sub": "all equatorial", "mols": ["bGlc", "bGlc1C4"], "title": "β-Glucose: all equatorial, or all axial", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries (ORCA), electronic energies; water by CPCM",
                            "head": ["Chair", "Substituents", "Energy, gas", "Energy, water"],
                            "rows": [["normal (⁴C₁)", "all equatorial", "0 kJ/mol", "0 kJ/mol"], ["flipped (¹C₄)", "all axial", kj(g), kj(w)]]}})
    mols["flip"] = {"bGlc": plain_entry(M["bGlc"], "β-D-glucose, all equatorial"), "bGlc1C4": plain_entry(M["bGlc1C4"], "flipped, all axial")}

# ---------------------------------------------------------------- beyond the book: the anomeric effect
AE = ["cyOMe_eq", "cyOMe_ax", "THPOMe_eq", "THPOMe_ax"]
if all(k in M for k in AE):
    cg, cw = dE("cyOMe_ax", "cyOMe_eq", False), dE("cyOMe_ax", "cyOMe_eq")
    tg, tw = dE("THPOMe_ax", "THPOMe_eq", False), dE("THPOMe_ax", "THPOMe_eq")
    def pref(x): return "axial preferred" if r0(x) < 0 else ("equatorial preferred" if r0(x) > 0 else "no preference")
    txt = ("Beyond the book. On a cyclohexane, a methoxy group prefers to be equatorial, like most groups: in methoxycyclohexane the axial chair is "
           f"{kj(cg)} in the gas phase and {kj(cw)} in water ({pref(cw)}). Put the same group on the carbon next to a ring oxygen, as at the anomeric carbon of a sugar, "
           f"and the preference changes: in 2-methoxytetrahydropyran the axial form is {kj(tg)} in the gas phase ({pref(tg)}) and {kj(tw)} in water ({pref(tw)}). "
           f"Next to the ring oxygen, the balance shifts toward axial by {kjs(cg - tg)} in the gas phase and {kjs(cw - tw)} in water. "
           "This is the <b>anomeric effect</b>. When the C–O bond is axial, a lone pair on the ring oxygen lines up with it and pushes electron density into it, and the two C–O dipoles point more nearly opposite each other. "
           "Water, which stabilizes dipoles, weakens the effect. It is why α-D-glucopyranose, with its axial C1 –OH, still makes up 37% of glucose in water.")
    views.append({"id": "anomeric", "kind": "3d", "tab": "Beyond the book", "sub": "anomeric effect", "mols": AE, "title": "The anomeric effect", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries (ORCA), electronic energies; water by CPCM. Each row: axial chair relative to equatorial chair.",
                            "head": ["Molecule", "Axial − equatorial, gas", "Axial − equatorial, water"],
                            "rows": [["methoxycyclohexane", kj(cg), kj(cw)], ["2-methoxytetrahydropyran", kj(tg), kj(tw)],
                                     ["difference (the anomeric effect)", kj(tg - cg), kj(tw - cw)]]}})
    mols["anomeric"] = {"cyOMe_eq": plain_entry(M["cyOMe_eq"], "cyclohexyl, OMe eq"), "cyOMe_ax": plain_entry(M["cyOMe_ax"], "cyclohexyl, OMe ax"),
                        "THPOMe_eq": plain_entry(M["THPOMe_eq"], "pyranyl, OMe eq"), "THPOMe_ax": plain_entry(M["THPOMe_ax"], "pyranyl, OMe ax")}

# ---------------------------------------------------------------- Figure 25.6: fructose rings
if all(k in M for k in ("bFruP", "bFruF")):
    g, w = dE("bFruF", "bFruP", False), dE("bFruF", "bFruP")
    txt = (f"Figure 25.6, computed. β-D-Fructopyranose (six-membered ring, from the C6 –OH) and β-D-fructofuranose (five-membered, from the C5 –OH). "
           f"Energy of the furanose relative to the pyranose: {kj(g)} in the gas phase, {kj(w)} in water. "
           f"In water the measured 68% β-pyranose and 22.4% β-furanose correspond to {G_FRU:.1f} kJ/mol in favor of the pyranose. "
           + ("The calculation agrees on the direction, the six-membered ring lower, though it makes the gap larger than measured. " if r0(w) > 0 else
              "The calculation does not reproduce the direction in water: the two rings are within the error of a calculation on single conformers of a flexible molecule. ")
           + "The measured gap is small, which is why fructose in water is a mixture of ring forms, not one.")
    col, sc = shared_scale(M, ["bFruP", "bFruF"])
    views.append({"id": "fructose", "kind": "3d", "tab": "Figure 25.6", "sub": "fructose rings", "mols": ["bFruP", "bFruF"], "colors": col, "scale": sc,
                  "title": "Pyranose and furanose forms of fructose", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries (ORCA), electronic energies; water by CPCM. Measured: the textbook's equilibrium percentages.",
                            "head": ["Form", "Ring", "Energy, gas", "Energy, water", "Measured in water"],
                            "rows": [["β-D-fructopyranose", "6", "0 kJ/mol", "0 kJ/mol", "68%"], ["β-D-fructofuranose", "5", kj(g), kj(w), "22.4%"]]}})
    mols["fructose"] = {k: mol_entry(M[k], n) for k, n in (("bFruP", "β-pyranose"), ("bFruF", "β-furanose"))}

# ---------------------------------------------------------------- Figure 25.4 and 25.10: glucose and its epimers
EP = [("bGlc", "β-D-glucose", "—"), ("bMan", "β-D-mannose", "C2 –OH axial"), ("bGal", "β-D-galactose", "C4 –OH axial")]
if all(k in M for k, *_ in EP):
    rel = {k: (dE(k, "bGlc", False), dE(k, "bGlc")) for k, *_ in EP}
    txt = ("Glucose and two of its epimers, each as the β-pyranose in its normal chair. β-D-Glucose has every –OH equatorial; β-D-mannose (the C2 epimer) and β-D-galactose (the C4 epimer) each have one axial –OH. "
           "Energy relative to β-D-glucose: " + "; ".join(f"{n} {kj(rel[k][0])} in the gas phase, {kj(rel[k][1])} in water" for k, n, _ in EP[1:]) + ". "
           + ("Both epimers come out higher in water, in line with the textbook's point that β-D-glucopyranose, all equatorial, is the most stable D-aldohexose. "
              if all(r0(rel[k][1]) > 0 for k, *_ in EP[1:]) else
              "The differences are only a few kJ/mol, within the error of a calculation on one conformer of each sugar, so the calculation can't rank them firmly; the textbook's point is about crowding, and only glucose has no axial –OH. ")
           + "One axial –OH costs far less than the five of the flipped glucose chair.")
    col, sc = shared_scale(M, [k for k, *_ in EP])
    views.append({"id": "epimers", "kind": "3d", "tab": "Section 25.7", "sub": "glucose and its epimers", "mols": [k for k, *_ in EP], "colors": col, "scale": sc,
                  "title": "Glucose, mannose and galactose", "text": txt,
                  "table": {"caption": "β-Pyranoses in their normal chairs; B3LYP/6-31+G* at B3LYP/6-31G* geometries (ORCA), electronic energies; water by CPCM",
                            "head": ["Sugar", "Axial –OH", "Energy, gas", "Energy, water"],
                            "rows": [[n, ax, kj(rel[k][0]) if k != "bGlc" else "0 kJ/mol", kj(rel[k][1]) if k != "bGlc" else "0 kJ/mol"] for k, n, ax in EP]}})
    mols["epimers"] = {k: mol_entry(M[k], n) for k, n, _ in EP}

# ---------------------------------------------------------------- Section 25.8: disaccharides
DI = [("maltose", "maltose", "1→4-α"), ("cellobiose", "cellobiose", "1→4-β"), ("lactose", "lactose", "1→4-β (Gal→Glc)"), ("sucrose", "sucrose", "1,2 (α-Glc, β-Fru)")]
DI = [t for t in DI if t[0] in M]
if DI:
    def glyco_angle(d):
        """C–O–C angle at the glycosidic oxygen: the C–O–C oxygen whose removal splits the molecule in two."""
        x = X(d); at = d["atoms"]; nb = {i: [] for i in range(len(at))}
        for i, j, *_ in d["bonds"]: nb[i].append(j); nb[j].append(i)
        for o in range(len(at)):
            if at[o]["el"] != "O": continue
            cs = [c for c in nb[o] if at[c]["el"] == "C"]
            if len(cs) != 2: continue
            seen, todo = {cs[0]}, [cs[0]]          # a ring oxygen's two carbons stay connected without it; the link's don't
            while todo:
                for y in nb[todo.pop()]:
                    if y != o and y not in seen: seen.add(y); todo.append(y)
            if cs[1] not in seen: return angle(d, cs[0], o, cs[1])
        return None
    ang = {k: glyco_angle(M[k]) for k, *_ in DI}
    txt = ("Section 25.8, computed: four disaccharides, each from a conformer search and a B3LYP/6-31G* optimization of one molecule. "
           "Maltose and cellobiose are both two glucoses joined C1 to C4; the only difference is the link. In maltose the C1–O bond is axial (α), so the second ring hangs below the first and the molecule is bent; "
           "in cellobiose it is equatorial (β), so the two rings can line up end to end, as in cellulose, where each glucose is turned over relative to the next. Repeated thousands of times, the bent α link coils starch, and the straight β link gives cellulose's flat chains, which hydrogen-bond side by side into fibers. "
           "Lactose has the same 1→4-β link as cellobiose, from galactose. In sucrose both anomeric carbons form the link, glucose C1 to fructose C2, so no hemiacetal is left: it is not a reducing sugar. "
           "A single conformer shows one shape of each; in water these molecules flex about their glycosidic bonds.")
    col, sc = shared_scale(M, [k for k, *_ in DI])
    views.append({"id": "disacch", "kind": "3d", "tab": "Section 25.8", "sub": "disaccharides", "mols": [k for k, *_ in DI], "colors": col, "scale": sc,
                  "title": "Maltose, cellobiose, lactose and sucrose", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* geometries (ORCA) from a force-field conformer search (lowest of 150 MMFF conformers with each six-membered ring in its normal chair)",
                            "head": ["Disaccharide", "Link", "C–O–C angle at the link"],
                            "rows": [[n, l, f"{ang[k]:.0f}°" if ang[k] else "—"] for k, n, l in DI]}})
    mols["disacch"] = {k: mol_entry(M[k], n) for k, n, _ in DI}

BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Each molecule was built from its PubChem structure with RDKit; of 150 MMFF conformers, the lowest one with the wanted ring form (the normal ⁴C₁ chair for D-pyranoses, "
       "the flipped ¹C₄ chair for the all-axial glucose, axial or equatorial –OCH₃ for the model ethers) was optimized at B3LYP/6-31G* in ORCA 6.1.1 (RIJCOSX) in the gas phase, "
       "with frequencies for the single-ring molecules to confirm minima. B3LYP/6-31+G* single points then gave the gas-phase energy and the energy in water (CPCM). "
       "This was run on the author's computer; inputs and outputs are in <code>ch25/sugars/source/orca/</code>. "
       "The charge maps are the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface from a PySCF B3LYP/6-31+G* calculation at the ORCA geometry.</p>"
       "<p>All energies are electronic, for one conformer of each molecule: no zero-point, thermal or entropy terms, and no averaging over the many ways the –OH groups can point. "
       "For flexible molecules such as sugars that makes differences of a few kJ/mol uncertain, which the view texts say where it matters. Measured values are the textbook's.</p>")
index = {"title": "Carbohydrates, computed", "where": "Live figure for Sections 25.5, 25.7 and 25.8 and Figures 25.5 and 25.6",
         "caption": "<b>Live figure.</b> The α and β anomers of glucose, the all-equatorial chair and its flip, the anomeric effect, the pyranose and furanose forms of fructose, glucose and its epimers, and four disaccharides, computed.",
         "credit": "An original companion figure for Chapter 25 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
records(M, os.path.join(HERE, "sugar25_records"))
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Carbohydrates")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"])
