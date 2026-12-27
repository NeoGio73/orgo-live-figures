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
def hasG(*ks): return all(M[k].get("g_minus_eel_hartree") is not None for k in ks)
def dG(a, b, w=True): return dE(a, b, w) + (M[a]["g_minus_eel_hartree"] - M[b]["g_minus_eel_hartree"]) * HART   # B3LYP/6-31G* thermal terms, 298 K
def kj1(x): return (f"{x:+.1f}".replace("-", "−") if round(x, 1) != 0 else "0.0") + " kJ/mol"
def plain_entry(d, name): return {"name": name, "charge": 0, "atoms": d["atoms"], "bonds": [[i, j] for i, j, *_ in d["bonds"]]}
def X(d): return np.array([a["xyz"] for a in d["atoms"]])
def kjs(x): return kj(x).lstrip("+") if r0(x) >= 0 else kj(x)

def bl(k):
    """2-methoxytetrahydropyran: (ring O–C2, exocyclic C2–OMe) bond lengths in Å; C2 is the carbon bonded to two oxygens."""
    d = M[k]; x = X(d); at = d["atoms"]; nb = {i: [] for i in range(len(at))}
    for i, j, *_ in d["bonds"]: nb[i].append(j); nb[j].append(i)
    c2 = [i for i, a in enumerate(at) if a["el"] == "C" and sum(at[j]["el"] == "O" for j in nb[i]) == 2][0]
    os_ = [j for j in nb[c2] if at[j]["el"] == "O"]
    def ring(o): return all(at[j]["el"] == "C" for j in nb[o]) and any(len([y for y in nb[j] if at[y]["el"] == "H"]) < 3 for j in nb[o] if j != c2)
    ro = [o for o in os_ if ring(o)][0]; eo = [o for o in os_ if o != ro][0]
    return float(np.linalg.norm(x[ro] - x[c2])), float(np.linalg.norm(x[eo] - x[c2]))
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
           f"The measured 37 : 63 mixture corresponds to {G_GLC:.1f} kJ/mol in favor of β, so by electronic energy alone this level gets the wrong anomer. "
           + (f"Adding the zero-point, thermal and entropy terms from the frequency calculations (the free energy, ΔG) gives {kj1(dG('aGlc', 'bGlc', False))} in the gas phase and {kj1(dG('aGlc', 'bGlc'))} in water, "
              + ("the measured direction and size in water. That close agreement may be partly luck: the harmonic terms for the floppy –OH rotors are themselves uncertain. " if dG('aGlc', 'bGlc') > 0 else "still not the measured direction. ")
              if hasG("aGlc", "bGlc") else "")
           + "In a single molecule the answer also depends on how the –OH groups hydrogen-bond to one another, which water changes. "
           "Either way the two anomers are close in energy, as the 37 : 63 mixture says, even though α has an axial –OH. "
           + ("α is favored more in the gas phase than in water, the pattern expected for the anomeric effect, which water weakens. " if g < w else "")
           + "Why an axial –OH at C1 costs so little is the anomeric effect (see that view).")
    col, sc = shared_scale(M, ["aGlc", "bGlc"])
    views.append({"id": "anomers", "kind": "3d", "tab": "Figure 25.5", "sub": "α and β anomers", "mols": ["aGlc", "bGlc"], "colors": col, "scale": sc,
                  "title": "α- and β-D-glucopyranose", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries (ORCA); ΔE electronic, ΔG adds B3LYP/6-31G* zero-point, thermal and entropy terms at 25 °C; water by CPCM. Energies of α relative to β. Measured: the textbook's 37 : 63 equilibrium.",
                            "head": ["Anomer", "C1 –OH", "ΔE, gas", "ΔE, water", "ΔG, gas", "ΔG, water"],
                            "rows": [["α-D-glucopyranose", "axial", kj1(g), kj1(w), kj1(dG("aGlc", "bGlc", False)), kj1(dG("aGlc", "bGlc"))], ["β-D-glucopyranose", "equatorial", "0", "0", "0", "0"],
                                     ["measured (37 : 63)", "", "", "", "", f"α +{G_GLC:.1f} kJ/mol (free energy)"]]}})
    mols["anomers"] = {k: mol_entry(M[k], n) for k, n in (("aGlc", "α-D-glucopyranose"), ("bGlc", "β-D-glucopyranose"))}

# ---------------------------------------------------------------- Section 25.5: all equatorial vs all axial
if all(k in M for k in ("bGlc", "bGlc1C4")):
    g, w = dE("bGlc1C4", "bGlc", False), dE("bGlc1C4", "bGlc")
    kept = M["bGlc1C4"]["kept_ring_form"]
    txt = (f"β-D-Glucopyranose has every substituent equatorial in its normal chair (left). Flip the ring and all five become axial (right). "
           f"The flipped chair is roughly {kjs(w)} higher ({kjs(g)} in the gas phase" + (f"; {kjs(dG('bGlc1C4', 'bGlc'))} in free energy in water" if hasG("bGlc1C4", "bGlc") else "") + "). The value depends on the basis set, because the flipped chair forms strong internal hydrogen bonds between its axial –OH groups (at B3LYP/6-31G*, the optimization level, the gap is only " + kjs((M['bGlc1C4']['energy_opt_basis_hartree'] - M['bGlc']['energy_opt_basis_hartree']) * HART) + ")"
           + (". " if kept else ". (The flipped ring did not stay a perfect chair during the optimization, so take this as a lower limit.) ")
           + "Either way it is far more than the 37 : 63 anomer balance, which is why β-D-glucopyranose sits almost entirely in the all-equatorial chair, "
           "the least crowded of the eight D-aldohexoses.")
    views.append({"id": "flip", "kind": "3d", "tab": "Section 25.5", "sub": "all equatorial", "mols": ["bGlc", "bGlc1C4"], "title": "β-Glucose: all equatorial, or all axial", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries (ORCA), electronic energies; water by CPCM",
                            "head": ["Chair", "Substituents", "ΔE, gas", "ΔE, water", "ΔG, water"],
                            "rows": [["normal (⁴C₁)", "all equatorial", "0", "0", "0"], ["flipped (¹C₄)", "all axial", kj(g), kj(w), kj(dG("bGlc1C4", "bGlc"))]]}})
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
           f"Next to the ring oxygen, the balance shifts toward axial by {(cg - tg):.1f} kJ/mol in the gas phase and {(cw - tw):.1f} kJ/mol in water" + (f" ({(dG('cyOMe_ax', 'cyOMe_eq') - dG('THPOMe_ax', 'THPOMe_eq')):.1f} kJ/mol in free energy in water). " if hasG(*AE) else ". ")
           + "This is the <b>anomeric effect</b>. Two explanations are usually given: when the C–O bond is axial, a lone pair on the ring oxygen lines up with it and donates electron density into its antibonding (σ*) orbital; and the two C–O dipoles point more nearly opposite each other. "
           + f"The computed geometries fit the first: with the group axial, the ring C–O bond to the anomeric carbon is shorter ({bl('THPOMe_ax')[0]:.3f} against {bl('THPOMe_eq')[0]:.3f} Å) and the exocyclic C–OCH₃ bond longer ({bl('THPOMe_ax')[1]:.3f} against {bl('THPOMe_eq')[1]:.3f} Å); the energies alone can't separate the two. "
           + "Water, which stabilizes dipoles, weakens the effect. It helps explain why α-D-glucopyranose, with its axial C1 –OH, still makes up 37% of glucose in water.")
    views.append({"id": "anomeric", "kind": "3d", "tab": "Beyond the book", "sub": "anomeric effect", "mols": AE, "title": "The anomeric effect", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries (ORCA), electronic energies; water by CPCM. Each row: axial chair relative to equatorial chair.",
                            "head": ["Molecule", "Axial − equatorial, gas", "Axial − equatorial, water"],
                            "rows": [["methoxycyclohexane", kj1(cg), kj1(cw)], ["2-methoxytetrahydropyran", kj1(tg), kj1(tw)],
                                     ["difference (the anomeric effect)", kj1(tg - cg), kj1(tw - cw)]]}})
    mols["anomeric"] = {"cyOMe_eq": plain_entry(M["cyOMe_eq"], "cyclohexyl, OMe eq"), "cyOMe_ax": plain_entry(M["cyOMe_ax"], "cyclohexyl, OMe ax"),
                        "THPOMe_eq": plain_entry(M["THPOMe_eq"], "pyranyl, OMe eq"), "THPOMe_ax": plain_entry(M["THPOMe_ax"], "pyranyl, OMe ax")}

# ---------------------------------------------------------------- Figure 25.6: fructose rings
if all(k in M for k in ("bFruP", "bFruF")):
    g, w = dE("bFruF", "bFruP", False), dE("bFruF", "bFruP")
    txt = (f"Figure 25.6, computed. β-D-Fructopyranose (six-membered ring, from the C6 –OH) and β-D-fructofuranose (five-membered, from the C5 –OH). "
           f"Energy of the furanose relative to the pyranose: {kj(g)} in the gas phase, {kj(w)} in water. "
           f"In water the measured 68% β-pyranose and 22.4% β-furanose correspond to {G_FRU:.1f} kJ/mol in favor of the pyranose. "
           + (f"In free energy the calculation gives {kj1(dG('bFruF', 'bFruP'))} in water. " if hasG("bFruF", "bFruP") else "")
           + ("The calculation agrees on the direction, the six-membered ring lower, and the gap is within a few kJ/mol of the measured one. " if r0(w) > 0 else
              "The calculation does not reproduce the direction in water: the two rings are within the error of a calculation on single conformers of a flexible molecule. ")
           + "The measured gap is small, which is why fructose in water is a mixture of ring forms, not one.")
    col, sc = shared_scale(M, ["bFruP", "bFruF"])
    views.append({"id": "fructose", "kind": "3d", "tab": "Figure 25.6", "sub": "fructose rings", "mols": ["bFruP", "bFruF"], "colors": col, "scale": sc,
                  "title": "Pyranose and furanose forms of fructose", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries (ORCA), electronic energies; water by CPCM. Measured: the textbook's equilibrium percentages.",
                            "head": ["Form", "Ring", "ΔE, gas", "ΔE, water", "ΔG, water", "Measured in water"],
                            "rows": [["β-D-fructopyranose", "six-membered", "0", "0", "0", "68%"], ["β-D-fructofuranose", "five-membered", kj(g), kj(w), kj(dG("bFruF", "bFruP")), "22.4%"]]}})
    mols["fructose"] = {k: mol_entry(M[k], n) for k, n in (("bFruP", "β-pyranose"), ("bFruF", "β-furanose"))}

# ---------------------------------------------------------------- Figure 25.4 and 25.10: glucose and its epimers
EP = [("bGlc", "β-D-glucose", "—"), ("bMan", "β-D-mannose", "C2 –OH axial"), ("bGal", "β-D-galactose", "C4 –OH axial")]
if all(k in M for k, *_ in EP):
    rel = {k: (dE(k, "bGlc", False), dE(k, "bGlc")) for k, *_ in EP}
    txt = ("Glucose and two of its epimers, each as the β-pyranose in its normal chair. β-D-Glucose has every –OH equatorial; β-D-mannose (the C2 epimer) and β-D-galactose (the C4 epimer) each have one axial –OH. "
           "Energy relative to β-D-glucose: " + "; ".join(f"{n} {kj(rel[k][0])} in the gas phase, {kj(rel[k][1])} in water" for k, n, _ in EP[1:]) + ". "
           + ("Both come out a few kJ/mol higher in water, the direction the textbook's crowding argument predicts (Section 25.5: β-D-glucopyranose, all equatorial, is the most stable D-aldohexose), though differences this small are within the uncertainty of single-conformer calculations, and the mannose value even changes sign in the gas phase with the smaller basis set. "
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
           "Maltose and cellobiose are both two glucoses joined C1 to C4; the only difference is the link. In maltose the C1–O bond is axial (α), so the second ring sits well below the plane of the first; "
           "in cellobiose it is equatorial (β), so the two rings lie nearly in line, as in cellulose, where each glucose is turned over relative to the next. Repeated α links, each leaving its ring axially, make the chains of starch coil; repeated β links give cellulose's flat chains of several thousand glucoses, which hydrogen-bond side by side into fibers. "
           "Lactose has the same 1→4-β link as cellobiose, from galactose. In sucrose both anomeric carbons form the link, glucose C1 to fructose C2, so no hemiacetal is left: it is not a reducing sugar. "
           "The reducing ends of maltose, cellobiose and lactose are drawn as the β anomers. A single conformer shows one shape of each; in water these molecules flex about their glycosidic bonds.")
    col, sc = shared_scale(M, [k for k, *_ in DI])
    views.append({"id": "disacch", "kind": "3d", "tab": "Section 25.8", "sub": "disaccharides", "mols": [k for k, *_ in DI], "colors": col, "scale": sc,
                  "title": "Maltose, cellobiose, lactose and sucrose", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* geometries (ORCA) from a force-field conformer search (lowest of 150 MMFF conformers with each six-membered ring in its normal chair)",
                            "head": ["Disaccharide", "Link", "C–O–C angle at the link"],
                            "rows": [[n, l, f"{ang[k]:.0f}°" if ang[k] else "—"] for k, n, l in DI]}})
    mols["disacch"] = {k: mol_entry(M[k], n) for k, n, _ in DI}

BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Each molecule was built from its PubChem structure with RDKit (maltose and cellobiose changed to their β reducing-end anomers); of 150 MMFF conformers, the lowest one with the wanted ring form (the normal ⁴C₁ chair for the D-glucose, mannose and galactose pyranoses, a chair for β-D-fructopyranose, whose normal chair is ²C₅, "
       "the flipped ¹C₄ chair for the all-axial glucose, axial or equatorial –OCH₃ for the model ethers) was optimized at B3LYP/6-31G* in ORCA 6.1.1 (RIJCOSX) in the gas phase, "
       "with frequencies for the single-ring molecules to confirm minima. B3LYP/6-31+G* single points then gave the gas-phase energy and the energy in water (CPCM). "
       "This was run on the author's computer; inputs and outputs are in <code>ch25/sugars/source/orca/</code>. "
       "The charge maps are the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface from a PySCF B3LYP/6-31+G* calculation at the ORCA geometry.</p>"
       "<p>ΔE values are electronic energies, for one conformer of each molecule, with no averaging over the many ways the –OH groups can point. Where frequencies were computed, ΔG adds ORCA's zero-point, thermal and entropy terms at 25 °C (harmonic, B3LYP/6-31G*), which are themselves uncertain for the floppy –OH rotors. "
       "For flexible molecules such as sugars that makes differences of a few kJ/mol uncertain, which the view texts say where it matters. Measured values are the textbook's.</p>")
index = {"title": "Carbohydrates, computed", "where": "Live figure for Sections 25.5, 25.7 and 25.8 and Figures 25.5 and 25.6",
         "caption": "<b>Live figure.</b> The α and β anomers of glucose, the all-equatorial chair and its flip, the anomeric effect, the pyranose and furanose forms of fructose, glucose and its epimers, and four disaccharides, computed.",
         "credit": "An original companion figure for Chapter 25 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
records(M, os.path.join(HERE, "sugar25_records"))
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Carbohydrates")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"])
