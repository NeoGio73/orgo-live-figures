"""Package the Chapter 26 molecules (AMINO26_OUT/<key>.json from compute.py and peptides.py) for the live figure.
Writes ../data/index.js and ../data/<view>.js, amino26_records/, and figure.template.html.
Run: AMINO26_OUT=/path python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
sys.path.insert(0, HERE)
from figexport import *  # noqa: F401,F403

IN = os.environ.get("AMINO26_OUT", os.path.join(HERE, "amino26_data"))
M = load_dir(IN)
RT10 = 8.314462618e-3 * 298.15 * np.log(10)   # kJ/mol per pKa unit at 25 °C
def E(k, w=True): return M[k]["energy_water_hartree" if w else "energy_hartree"]
def dE(a, b, w=True): return (E(a, w) - E(b, w)) * HART
def X(d): return np.array([a["xyz"] for a in d["atoms"]])
def nbrs(d, i): return [b if a == i else a for a, b, *_ in d["bonds"] if i in (a, b)]
def nH(d, i): return sum(1 for j in nbrs(d, i) if d["atoms"][j]["el"] == "H")
def plain_entry(d, name, hb=None):
    b = [[i, j] for i, j, *_ in d["bonds"]] + [[h["H"], h["O"], "hb"] for h in (hb or [])]
    return {"name": name, "charge": d["charge"], "atoms": d["atoms"], "bonds": b}
def kjs(x): return kj(x).lstrip("+")
def A(x, nd=2): return f"{x:.{nd}f} Å"
for k, d in M.items():
    print(k, d.get("seconds"), "s", d.get("converged", ""))
views, mols = [], {}

# ---------------------------------------------------------------- Section 26.1: the glycine zwitterion
if all(k in M for k in ("gly_n_w", "gly_zw_w", "gly_zw_g")):
    w, g = dE("gly_zw_w", "gly_n_w"), dE("gly_zw_w", "gly_n_w", False)
    d = M["gly_zw_g"]; n_idx = [i for i, a in enumerate(d["atoms"]) if a["el"] == "N"][0]
    kept = nH(d, n_idx) == 3
    o_h = min(np.linalg.norm(X(d)[i] - X(d)[j]) for i, a in enumerate(d["atoms"]) if a["el"] == "O" for j, b in enumerate(d["atoms"]) if b["el"] == "H")
    txt = ("Section 26.1, computed: glycine, the simplest amino acid, as a neutral molecule (H₂N–CH₂–CO₂H, left) and as a zwitterion (⁺H₃N–CH₂–CO₂⁻, right), each optimized in water. "
           f"In water the zwitterion comes out {kjs(-w) + ' lower' if r0(w) < 0 else kjs(w) + ' higher'} than the neutral form. "
           "Measured, it is about 30 kJ/mol more stable (free energy), which is why amino acids exist as zwitterions in water. "
           f"Take the same two structures out of water and the order reverses: in the gas phase the zwitterion is {kjs(g) + ' higher' if r0(g) > 0 else kjs(-g) + ' lower'}. "
           + ("And when the zwitterion is optimized in the gas phase, with no water around it, it doesn't survive: a proton moves from the –NH₃⁺ back to the –CO₂⁻ and it turns into the neutral molecule. "
              if not kept else "Optimized in the gas phase, the zwitterion stays a zwitterion here, but only as a shallow minimum. ")
           + "Water, with its large dielectric constant and its hydrogen bonds, is what stabilizes the two separated charges. The charge maps show them: deep red at the carboxylate, deep blue at the ammonium group.")
    col, sc = shared_scale(M, ["gly_n_w", "gly_zw_w"])
    views.append({"id": "zwitterion", "kind": "3d", "tab": "Section 26.1", "sub": "the zwitterion", "mols": ["gly_n_w", "gly_zw_w"], "colors": col, "scale": sc,
                  "title": "Glycine: neutral molecule or zwitterion?", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries optimized in water (IEF-PCM); electronic energies. Measured: Wada and co-workers, as cited by Leung and Rempe (2005).",
                            "head": ["Glycine", "Energy in water", "Same geometry, gas phase"],
                            "rows": [["neutral, H₂N–CH₂–CO₂H", "0 kJ/mol", "0 kJ/mol"], ["zwitterion, ⁺H₃N–CH₂–CO₂⁻", kj(w), kj(g)],
                                     ["measured in water", "zwitterion about 30 kJ/mol lower (free energy)", ""],
                                     ["zwitterion optimized in the gas phase", "", "stays a zwitterion" if kept else f"turns into the neutral form (O–H {o_h:.2f} Å)"]]}})
    mols["zwitterion"] = {"gly_n_w": mol_entry(M["gly_n_w"], "neutral glycine"), "gly_zw_w": mol_entry(M["gly_zw_w"], "zwitterion")}

# ---------------------------------------------------------------- Section 26.1: histidine's basic nitrogen
if all(k in M for k in ("mim", "mimH", "mimH_bad")):
    g, w = dE("mimH_bad", "mimH", False), dE("mimH_bad", "mimH")
    q = M["mim"]["iao_charges"]   # atoms: 0 CH3, 1 C4, 2 C5, 3 N1 (H), 4 C2, 5 N3
    txt = ("Section 26.1, computed: 4-methylimidazole, the ring at the end of histidine's side chain (left), with its charge map. "
           "The red patch on the map sits on the doubly bonded, pyridine-like nitrogen, where its lone pair points out from the ring in the ring's plane; the N–H nitrogen shows no such patch, because its lone pair is part of the aromatic π system. "
           f"Add a proton to each nitrogen in turn (right). Protonated on the pyridine-like N, the ring stays aromatic, with the + charge shared by both nitrogens; protonated on the N–H nitrogen, which becomes –NH₂⁺–, the ring loses its aromaticity, and that cation is {kjs(g)} higher in the gas phase and {kjs(w)} higher in water. "
           "So only the pyridine-like nitrogen is basic, as the textbook says. Its side-chain pKa of 6.00 means histidine is mostly unprotonated at pH 7.3, which lets it act as an acid or a base in enzymes, as His²⁷⁴ does in citrate synthase (Section 26.11).")
    col, sc = shared_scale(M, ["mim"])
    views.append({"id": "histidine", "kind": "3d", "tab": "Section 26.1", "sub": "histidine's nitrogens", "mols": ["mim", "mimH", "mimH_bad"], "colors": col, "scale": sc,
                  "title": "Which nitrogen of histidine is basic?", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* gas-phase geometries; electronic energies; water by IEF-PCM. The two cations are isomers.",
                            "head": ["Cation", "Ring", "Energy, gas", "Energy, water"],
                            "rows": [["protonated on the pyridine-like N", "aromatic", "0 kJ/mol", "0 kJ/mol"], ["protonated on the N–H nitrogen", "not aromatic", kj(g), kj(w)]]}})
    mols["histidine"] = {"mim": mol_entry(M["mim"], "histidine's ring"), "mimH": plain_entry(M["mimH"], "H⁺ on the pyridine-like N"), "mimH_bad": plain_entry(M["mimH_bad"], "H⁺ on the N–H nitrogen")}

# ---------------------------------------------------------------- Section 26.4: the planar peptide bond
if all(k in M for k in ("nma_trans", "nma_twist", "nma_cis")):
    # N-methylacetamide atoms: 0 C(acyl methyl), 1 C, 2 O, 3 N, 4 C(N-methyl)
    bar_g, bar_w = dE("nma_twist", "nma_trans", False), dE("nma_twist", "nma_trans")
    cis_g, cis_w = dE("nma_cis", "nma_trans", False), dE("nma_cis", "nma_trans")
    cn = {k: bond(M[k], 1, 3) for k in ("nma_trans", "nma_twist", "nma_cis")}
    co = {k: bond(M[k], 1, 2) for k in ("nma_trans", "nma_twist")}
    me = bond(M["MeNH2"], 0, 1) if "MeNH2" in M else None
    def asum(k): d = M[k]; nb = nbrs(d, 3); return sum(angle(d, nb[i], 3, nb[j]) for i in range(3) for j in range(i + 1, 3))
    txt = ("Section 26.4, computed: N-methylacetamide, CH₃CONHCH₃, the smallest model of a peptide bond, flat (left) and with the C–N bond twisted 90° (right). "
           f"Twisting costs {kjs(bar_g)} in the gas phase and {kjs(bar_w)} in water: that's the barrier to rotation, far more than the 12 kJ/mol or so needed to rotate an ethane C–C bond (Section 3.6), so at room temperature the peptide bond stays flat. "
           f"The twist shows why. In the flat amide the C–N bond is {A(cn['nma_trans'])}, shorter than the {A(me) if me else '1.47 Å'} single C–N bond of methylamine, because the nitrogen's lone pair is shared with the carbonyl. "
           f"Twisted 90°, the lone pair can no longer overlap with the C=O π bond: the C–N bond stretches to {A(cn['nma_twist'])}, the C=O shortens from {A(co['nma_trans'], 3)} to {A(co['nma_twist'], 3)}, "
           f"and the nitrogen becomes pyramidal like an amine's (its three bond angles add up to {asum('nma_twist'):.0f}°, against {asum('nma_trans'):.0f}° in the flat amide). "
           f"The cis amide, with the two methyls on the same side, is {kjs(cis_g)} higher in the gas phase and {kjs(cis_w)} higher in water, which is why the N–H points 180° from the C=O in nearly every peptide bond.")
    col, sc = shared_scale(M, ["nma_trans", "nma_twist"])
    views.append({"id": "amide", "kind": "3d", "tab": "Section 26.4", "sub": "the peptide bond", "mols": ["nma_trans", "nma_twist"], "colors": col, "scale": sc,
                  "title": "The peptide bond: flat, and twisted", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* gas-phase geometries; electronic energies; water by IEF-PCM. The C–C(O)–N–C dihedral is held at 180°, 90° and 0°; the twisted structure approximates the rotation transition state.",
                            "head": ["N-Methylacetamide", "C–N", "Energy, gas", "Energy, water"],
                            "rows": [["trans, flat", A(cn["nma_trans"]), "0 kJ/mol", "0 kJ/mol"], ["twisted 90°", A(cn["nma_twist"]), kj(bar_g), kj(bar_w)],
                                     ["cis, flat", A(cn["nma_cis"]), kj(cis_g), kj(cis_w)]] + ([["methylamine (single C–N)", A(me), "", ""]] if me else [])}})
    mols["amide"] = {"nma_trans": mol_entry(M["nma_trans"], "flat (trans)"), "nma_twist": mol_entry(M["nma_twist"], "twisted 90°")}

# ---------------------------------------------------------------- Section 26.9, Figure 26.6: the alpha helix
if "helix" in M:
    h = M["helix"]; hb = h["hbonds"]; no = [x["NO"] for x in hb]
    ca = X(h)[[4 + 5 * r for r in range(h["residues"])]]
    bis = [(ca[i - 1] - ca[i]) + (ca[i + 1] - ca[i]) for i in range(1, len(ca) - 1)]
    right = float(np.mean([np.dot(np.cross(bis[i], bis[i + 1]), ca[-1] - ca[0]) for i in range(len(bis) - 1)])) > 0
    print("helix right-handed:", right)
    txt = (f"Figure 26.6, computed: ten alanines in a row, capped at both ends (Ac-(Ala)₁₀-NHCH₃), started as an α helix and optimized with no restraints by a fast quantum method (GFN2-xTB) in water. It stays a helix. "
           f"Measured on the result: {h['per_turn']:.2f} residues per turn (textbook: 3.6), a rise of {h['rise_A']:.2f} Å per residue, and so {h['pitch_A']:.2f} Å per turn (textbook: 5.4 Å). "
           + f"The dashed lines are the {len(hb)} hydrogen bonds, each from an N–H to the C=O four residues back: N····O {min(no):.2f}–{max(no):.2f} Å (textbook: 2.8 Å), with H····O {min(x['HO'] for x in hb):.2f}–{max(x['HO'] for x in hb):.2f} Å. "
           + "They all point the same way along the axis, so the helix has a large dipole. The methyl side chains stick out from the coil, where in a real protein they would meet other side chains or water. "
           + ("Follow the backbone with your eye and it turns like a right-handed screw, as the textbook's α helix does." if right else "Careful: this helix came out left-handed, not the right-handed α helix of the textbook."))
    views.append({"id": "helix", "kind": "3d", "tab": "Figure 26.6", "sub": "α helix", "mols": ["helix"], "title": "An α helix, built and measured", "text": txt,
                  "table": {"caption": "GFN2-xTB geometry in water (ALPB), xtb 6.8; residues per turn and rise by Kahn's method from the α carbons of residues 2–9. Textbook values from Section 26.9.",
                            "head": ["", "Computed", "Textbook"],
                            "rows": [["residues per turn", f"{h['per_turn']:.2f}", "3.6"], ["rise per turn (pitch)", A(h["pitch_A"]), "5.4 Å"],
                                     ["N–H····O=C, N to O", f"{np.mean(no):.2f} Å (mean of {len(no)})", "2.8 Å"],
                                     ["φ, ψ (mean)", f"{np.mean([p[0] for p in h['phi_psi']]):.0f}°, {np.mean([p[1] for p in h['phi_psi']]):.0f}°", ""]]}})
    mols["helix"] = {"helix": plain_entry(h, "Ac-(Ala)₁₀-NHCH₃", hb)}

# ---------------------------------------------------------------- Section 26.9, Figure 26.7: an antiparallel beta sheet
if "sheet" in M:
    s = M["sheet"]; hb = s["hbonds"]; no = [x["NO"] for x in hb]
    txt = (f"Figure 26.7, computed: two strands of five alanines, each fully extended, laid side by side in opposite directions and optimized together with GFN2-xTB in water. "
           f"The strands hold together by {len(hb)} hydrogen bonds between them (dashed), N····O {min(no):.2f}–{max(no):.2f} Å, each nearly straight (N–H····O angles {min(x['angle'] for x in hb):.0f}–{max(x['angle'] for x in hb):.0f}°). "
           "In an α helix the hydrogen bonds run along one chain; here they run across, from one chain to its neighbor. "
           "Look along a strand and you'll see the pleat: the backbone zigzags, and the methyl side chains point alternately above and below the sheet. "
           "In the antiparallel arrangement each N–H faces a C=O squarely across the gap, one reason it is the more common and somewhat more stable kind.")
    views.append({"id": "sheet", "kind": "3d", "tab": "Figure 26.7", "sub": "β sheet", "mols": ["sheet"], "title": "An antiparallel β sheet", "text": txt,
                  "table": {"caption": "GFN2-xTB geometry in water (ALPB), xtb 6.8, of two Ac-(Ala)₅-NHCH₃ strands.",
                            "head": ["Hydrogen bond", "N····O", "H····O", "N–H····O angle"],
                            "rows": [[f"{i + 1}", A(x["NO"]), A(x["HO"]), f"{x['angle']:.0f}°"] for i, x in enumerate(hb)]}})
    mols["sheet"] = {"sheet": plain_entry(s, "two strands, antiparallel", hb)}

# ---------------------------------------------------------------- beyond the book (Section 26.11): why a thioester
TE = ["thio", "thio_en", "ester", "ester_en"]
if all(k in M for k in TE):
    dt, de = dE("thio_en", "thio"), dE("ester_en", "ester")
    dd = dt - de
    qt, qe = M["thio_en"]["iao_charges"], M["ester_en"]["iao_charges"]   # enolate atoms: 0 CH3, 1 S/O, 2 C, 3 CH2, 4 O-
    txt = ("Beyond the book, computed. Citrate synthase starts by pulling an α proton off acetyl CoA (Section 26.11), and acetyl CoA is a <b>thio</b>ester, CH₃CO–SCoA. "
           "Why a thioester? Here S-methyl thioacetate stands in for acetyl CoA and methyl acetate for an ordinary ester. Each loses an α proton to give its enolate (right of each pair). "
           f"In water, the thioester's enolate comes out {kjs(-dd)} easier to form than the ester's, about {abs(dd) / RT10:.0f} pK<sub>a</sub> units. "
           + "Measured, ethyl thioacetate (pK<sub>a</sub> about 21) is about 4.5 units more acidic at carbon than ethyl acetate (25.6). "
           "The reason is that the ester's –OCH₃ oxygen pushes its lone-pair electrons into the C=O, which competes with the enolate; sulfur's larger 3p lone pair overlaps poorly with carbon's 2p orbital and does this much less. "
           + (f"The charge maps of the two enolates show the difference: the negative charge is more concentrated on the oxygen of the ester enolate (IAO charge −{abs(qe[4]):.2f} e) than of the thioester enolate (−{abs(qt[4]):.2f} e), where more of it spreads onto carbon and sulfur. " if qe[4] < qt[4] - 0.02 else "")
           + "Thioesters are also more reactive than esters in nucleophilic acyl substitution (Section 21.8), which citrate synthase uses in its last step, the hydrolysis of citryl CoA.")
    allv = np.concatenate([M[k]["_e"] for k in ("thio_en", "ester_en")]); med = float(np.median(allv)); R = float(np.percentile(np.abs(allv - med), 98))
    col = {k: [round(med, 5), round(R, 4)] for k in ("thio_en", "ester_en")}   # both anions on one scale centered on their median, so their differences show
    sc = {"neg": f"{r0((med - R) * HART)} kJ/mol, most electron-rich", "pos": f"least, {r0((med + R) * HART)} kJ/mol".replace("-", "−"),
          "note": "Both enolates share this scale, centered on their median potential (both are anions, so the whole surface is negative)."}
    sc["neg"] = sc["neg"].replace("-", "−")
    views.append({"id": "thioester", "kind": "3d", "tab": "Beyond the book", "sub": "why a thioester", "mols": TE, "colors": col, "scale": sc,
                  "title": "Why acetyl CoA is a thioester", "text": txt,
                  "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries optimized in water (IEF-PCM); electronic energies in water. Measured pKa values: Amyes and Richard, J. Am. Chem. Soc. 1992, 114, 10297 (ethyl thioacetate, 20.4–21.5) and 1996, 118, 3129 (ethyl acetate, 25.6).",
                            "head": ["", "Energy to remove the α proton, relative", "Measured pKa (ethyl esters)"],
                            "rows": [["methyl acetate (ester)", "0 kJ/mol", "25.6"], ["S-methyl thioacetate (thioester)", kj(dd), "about 21"]]}})
    mols["thioester"] = {"thio": plain_entry(M["thio"], "thioester"), "thio_en": mol_entry(M["thio_en"], "its enolate"),
                         "ester": plain_entry(M["ester"], "ester"), "ester_en": mol_entry(M["ester_en"], "its enolate")}

BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>The small molecules (glycine, histidine's ring, N-methylacetamide, methylamine and the two esters and their enolates) were built with RDKit (lowest of 12 MMFF conformers) and optimized at B3LYP/6-31G* with PySCF and geomeTRIC, "
       "in the gas phase or, for glycine and the esters, in water (IEF-PCM); the twisted and cis amides were optimized with the C–C(O)–N–C dihedral held at 90° and 0°, and the trans amide at 180°. "
       "B3LYP/6-31+G* single points then gave energies in the gas phase and in water, IAO partial charges and the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface (the charge maps).</p>"
       "<p>The helix and sheet are too large for that method here, so they were made with GFN2-xTB (xtb 6.8) in water (ALPB): Ac-(Ala)₁₀-NHCH₃ started from ideal α-helix angles, and two Ac-(Ala)₅-NHCH₃ strands from ideal antiparallel β angles, "
       "then optimized without restraints and measured.</p>"
       "<p>All energies are electronic, for one structure each: no zero-point, thermal or entropy terms, and water only as a continuum. Measured values are cited where they are given.</p>")
index = {"title": "Amino acids, peptides and proteins, computed", "where": "Live figure for Sections 26.1, 26.4, 26.9 and 26.11 and Figures 26.6 and 26.7",
         "caption": "<b>Live figure.</b> The glycine zwitterion in water and the gas phase, histidine's basic nitrogen, the flat peptide bond and the cost of twisting it, an α helix and a β sheet built and measured, and why acetyl CoA is a thioester, computed.",
         "credit": "An original companion figure for Chapter 26 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
records(M, os.path.join(HERE, "amino26_records"))
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Amino Acids, Peptides and Proteins")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"])
