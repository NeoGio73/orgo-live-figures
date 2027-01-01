"""Package the Chapter 5 live figure (CHIR5_OUT/*.json from compute.py). Writes ../data/index.js, ../data/<view>.js and figure.template.html.
Views: mirror (lactic acid, propanoic acid and ibuprofen with their mirror images; best-fit RMSD), diast (tartaric acids and
threonines), inversion (umbrella inversion barriers at N, P and S, with Eyring half-lives).
Run: CHIR5_OUT=dir python3 export.py
"""
import json, os, sys
import numpy as np
from scipy.optimize import linear_sum_assignment
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
from figexport import *  # noqa: F401,F403


def sci(x, nd=0):   # 4 × 10⁻⁴, with a true minus, for the tiny mirror-image energy differences
    if x == 0: return "0"
    e = int(np.floor(np.log10(abs(x)))); man = x / 10 ** e
    sup = str(e).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{man:.{nd}f} × 10{sup}"



IN = os.environ.get("CHIR5_OUT", os.path.join(HERE, "chir5_data"))
M = load_dir(IN)
import symnum
SIGMA = symnum.load_table(HERE)   # symmetry numbers PySCF used; the inversion rates count each path once, so sigma = 1 at both ends
def J(name):
    p = os.path.join(IN, name + ".json")
    if not os.path.exists(p): return None
    d = json.load(open(p))
    for part in ("min", "ts"):
        if isinstance(d.get(part), dict): symnum.fix(d[part], f"{name}:{part}", SIGMA, to="one")
    return d
views, mols = [], {}
def X(d): return np.array([a["xyz"] for a in d["atoms"]])
def els(d): return [a["el"] for a in d["atoms"]]
def ents(keys, names): return {k: mol_entry(M[k], n) for k, n in zip(keys, names)}
TEAL, ORANGE, GREY = "#2a7f84", "#c0611a", "#888"
KB, HP, RGAS = 1.380649e-23, 6.62607015e-34, 8.314462618e-3

def kabsch(P, Q):
    """proper rotation (det +1) taking centered P onto centered Q; returns RMSD"""
    P = P - P.mean(0); Q = Q - Q.mean(0); U, S, Vt = np.linalg.svd(P.T @ Q); d = np.sign(np.linalg.det(U @ Vt))
    Rm = U @ np.diag([1, 1, d]) @ Vt; return float(np.sqrt(((P @ Rm - Q) ** 2).sum(1).mean())), Rm
def best_fit(a, b):
    """RMSD after the best rotation (no reflection): heavy atoms keep their labels, hydrogens are matched freely"""
    e = els(a); A, B = X(a), X(b); hv = [i for i, s in enumerate(e) if s != "H"]; hy = [i for i, s in enumerate(e) if s == "H"]
    best = (9, None)
    for _ in range(3):
        _, Rm = kabsch(A[hv], B[hv]); A0 = (A - A[hv].mean(0)) @ Rm + B[hv].mean(0)
        perm = list(range(len(e)))
        if hy:
            cst = ((A0[hy][:, None] - B[hy][None]) ** 2).sum(-1); r, c = linear_sum_assignment(cst)
            for i, j in zip(r, c): perm[hy[i]] = hy[j]
        rm, _ = kabsch(A, B[perm]); best = min(best, (rm, perm))
        B = B  # labels of b re-matched each pass
    heavy, _ = kabsch(A[hv], B[hv])
    return best[0], heavy

# ---------------------------------------------------------------- mirror images
MK = [("lactic_R", "(R)-lactic acid"), ("lactic_S", "(S)-lactic acid"), ("propanoic", "propanoic acid"), ("propanoic_mirror", "propanoic acid, mirror image"),
      ("ibuprofen_S", "(S)-ibuprofen"), ("ibuprofen_R", "(R)-ibuprofen")]
if all(k in M for k, _ in MK):
    keys = [k for k, _ in MK]; col, sc = shared_scale(M, ["lactic_R", "lactic_S", "ibuprofen_S", "ibuprofen_R"])   # the scale over the four shown (propanoic acid is in the table only)
    pairs = [("lactic_R", "lactic_S", "lactic acid"), ("propanoic", "propanoic_mirror", "propanoic acid"), ("ibuprofen_S", "ibuprofen_R", "ibuprofen")]
    rows, fit = [], {}
    for a, b, nm in pairs:
        dE = (M[b]["energy_hartree"] - M[a]["energy_hartree"]) * HART; rm, hv = best_fit(M[a], M[b]); fit[nm] = (rm, hv, dE)
        rows.append([nm, f"{sci(abs(dE), 1)} kJ/mol" if abs(dE) > 0 else "0 kJ/mol", f"{hv * 100:.0f} pm", f"{rm * 100:.0f} pm"])
    txt = (f"Sections 5.1, 5.2 and the Chemistry Matters, computed: each molecule beside its mirror image, made by reflecting the computed coordinates; "
           f"each mirror image's energy and charge map were then computed again. The energies agree to within {sci(max(abs(v[2]) for v in fit.values()))} kJ/mol, "
           "the numerical noise of the calculation: enantiomers have identical energies, and identical charges atom for atom. "
           f"Can a rotation put a molecule on its mirror image? The best rotation leaves lactic acid's heavy atoms {fit['lactic acid'][1] * 100:.0f} pm apart on average, "
           f"and ibuprofen's {fit['ibuprofen'][1] * 100:.0f} pm: they don't superimpose. (A rigid fit tests one conformer: rotating propanoic acid's CO₂H group out of its mirror plane makes it fail the same test, so the test supports, but doesn't prove, chirality.) Propanoic acid (in the table), which has a plane of symmetry in this conformer, fits its mirror image to {fit['propanoic acid'][1] * 100:.0f} pm: achiral. Each pair is shown across a vertical mirror. "
           "The charge maps show the same features on opposite hands; only a chiral partner, such as a receptor, or plane-polarized light can tell them apart.")
    views.append({"id": "mirror", "kind": "3d", "tab": "Sections 5.1–5.2", "sub": "mirror images", "mols": keys, "colors": col, "scale": sc, "title": "Mirror images, computed", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* geometries; B3LYP/6-31+G* energies and charge maps (tools/qcspecies.py). Mirror images: the coordinates reflected through a plane and every quantity computed again. Best fit: root-mean-square distance after the best rotation (no reflection), heavy atoms in the same order, hydrogens matched freely.",
                            "head": ["Molecule and its mirror image", "Energy difference", "Best fit, heavy atoms", "Best fit, all atoms"], "rows": rows}})
    for a, b, _ in pairs:   # display each mirror image as the reflection of its partner across a vertical mirror
        A = X(M[a]); T = A * np.array([-1, 1, 1]) + np.array([0.0, 0, 0]); B = X(M[b])
        cb, ct = B.mean(0), T.mean(0); _, Rm = kabsch(B, T)
        for at, p_ in zip(M[b]["atoms"], (B - cb) @ Rm + ct): at["xyz"] = [round(float(v), 5) for v in p_]
        M[b]["_v"] = ((M[b]["_v"] - cb) @ Rm + ct).astype(np.float32)
    shown = ["lactic_R", "lactic_S", "ibuprofen_S", "ibuprofen_R"]
    views[-1]["mols"] = shown; views[-1]["colors"] = {k: col[k] for k in shown}
    mols["mirror"] = ents(shown, [n for k, n in MK if k in shown])

# ---------------------------------------------------------------- diastereomers
DK = [("tartaric_RR", "(2R,3R)-tartaric acid"), ("tartaric_SS", "(2S,3S)-tartaric acid"), ("tartaric_meso", "meso-tartaric acid"),
      ("threonine_2S3R", "(2S,3R)-threonine"), ("threonine_2S3S", "(2S,3S)-allothreonine")]
if all(k in M for k, _ in DK):
    keys = [k for k, _ in DK]; col, sc = shared_scale(M, keys)
    def rel(k, ref, key="e_mp2_tz"): return (M[k][key] - M[ref][key]) * HART
    def mu(k): return float(np.linalg.norm(M[k]["dipole_D"]))
    def sg(x): return "0.0" if abs(x) < 0.05 else sgn(x, 1)
    rows = [[n, f"{sg(rel(k, 'tartaric_RR' if 'tartaric' in k else 'threonine_2S3R'))} kJ/mol", f"{sg(rel(k, 'tartaric_RR' if 'tartaric' in k else 'threonine_2S3R', 'e_b3lyp_tz'))} kJ/mol", f"{mu(k):.2f} D"] for k, n in DK]
    txt = (f"Sections 5.6 and 5.7, computed: the lowest conformer found for each stereoisomer. (2R,3R)- and (2S,3S)-tartaric acid, mirror images, come out with the same energy "
           f"(difference {sci(abs(rel('tartaric_SS', 'tartaric_RR')))} kJ/mol) and the same dipole moment ({mu('tartaric_RR'):.2f} and {mu('tartaric_SS'):.2f} D). "
           f"meso-Tartaric acid, a diastereomer, does not: its best conformer lies {abs(rel('tartaric_meso', 'tartaric_RR')):.1f} kJ/mol {'above' if rel('tartaric_meso', 'tartaric_RR') > 0 else 'below'} (R,R) and has a dipole of {mu('tartaric_meso'):.2f} D. "
           f"Likewise natural (2S,3R)-threonine and one of its diastereomers, (2S,3S)-allothreonine, differ by {abs(rel('threonine_2S3S', 'threonine_2S3R')):.1f} kJ/mol and in dipole ({mu('threonine_2S3R'):.2f} versus {mu('threonine_2S3S'):.2f} D). "
           "Diastereomers are different compounds, which is why they differ in melting point, density and solubility (Table 5.3), while enantiomers can't; these gas-phase energies and dipoles show the difference but don't by themselves set those properties. "
           "These are single isolated molecules in their best conformers; the measured properties come from crystals and solutions, so the numbers show the principle, not Table 5.3's values.")
    views.append({"id": "diast", "kind": "3d", "tab": "Sections 5.6–5.7", "sub": "diastereomers", "mols": keys, "colors": col, "scale": sc, "title": "Enantiomers versus diastereomers", "text": txt,
                  "table": {"caption": "60 conformers each (RDKit ETKDG, MMFF94), the 6 lowest re-ranked by GFN2-xTB, the 2 best optimized at B3LYP-D3(BJ)/6-31G*; energies at MP2/cc-pVTZ (frozen core, density fitting) and B3LYP-D3(BJ)/def2-TZVP, relative to (2R,3R)-tartaric acid or (2S,3R)-threonine; dipoles B3LYP-D3(BJ)/def2-TZVP. (2S,3S)-tartaric acid: the (2R,3R) geometry reflected and computed again. Charge maps B3LYP/6-31+G*.",
                            "head": ["Stereoisomer", "Energy, MP2", "B3LYP-D3", "Dipole moment"], "rows": rows}})
    A = X(M["tartaric_RR"]); T = A * np.array([-1, 1, 1]); B = X(M["tartaric_SS"]); cb, ct = B.mean(0), T.mean(0); _, Rm = kabsch(B, T)   # (S,S) shown as (R,R)'s mirror image
    for at, p_ in zip(M["tartaric_SS"]["atoms"], (B - cb) @ Rm + ct): at["xyz"] = [round(float(v), 5) for v in p_]
    M["tartaric_SS"]["_v"] = ((M["tartaric_SS"]["_v"] - cb) @ Rm + ct).astype(np.float32)
    mols["diast"] = ents(keys, [n for _, n in DK])

# ---------------------------------------------------------------- inversion at N, P, S
IK = [("NH3", "ammonia", "NH₃"), ("NHMeEt", "ethylmethylamine", "ethylmethylamine"), ("PH3", "phosphine", "PH₃"),
      ("PMePrPh", "methylpropylphenylphosphine", "methylpropylphenylphosphine"), ("SMe3", "trimethylsulfonium ion", "(CH₃)₃S⁺")]
INV = {k: J(f"inv_{k}") for k, _, _ in IK}
def htime(s):
    for lim, unit, f in ((1e-9, "ps", 1e12), (1e-6, "ns", 1e9), (1e-3, "µs", 1e6), (1, "ms", 1e3), (120, "s", 1), (7200, "min", 1 / 60), (3 * 86400, "h", 1 / 3600), (2 * 3.156e7, "days", 1 / 86400)):
        if s < lim: return f"{float(f'{s * f:.2g}'):g} {unit}"
    return f"{float(f'{s / 3.156e7:.2g}'):g} years"
IK = [t for t in IK if INV[t[0]]]   # the phosphine may still be computing
if len(IK) >= 4:
    R = {}
    for k, nm, lab in IK:
        d = INV[k]; mn, ts = d["min"], d["ts"]
        dE = (ts["e_mp2_tz"] - mn["e_mp2_tz"]) * HART; dEb = (ts["e_b3lyp_tz"] - mn["e_b3lyp_tz"]) * HART
        r = {"dE": dE, "dEb": dEb, "imag": ts["imag_cm"][0] if ts["imag_cm"] else None, "ok": mn["n_imag"] == 0 and ts["n_imag"] == 1}
        for T in (298, 373):
            dG = dE + (ts[f"g_corr_{T}"] - mn[f"g_corr_{T}"]) * HART; k_ = KB * (T + 0.15) / HP * np.exp(-dG / (RGAS * (T + 0.15)))
            r[f"dG{T}"] = dG; r[f"t{T}"] = np.log(2) / (2 * k_)   # racemization: the enantiomer excess halves at rate 2k
        R[k] = r
    rows_p = [(lab, R[k]["dE"], {"N": TEAL, "P": ORANGE, "S": "#7a5aa6"}[k[0] if k[0] in "NP" else "S"], f"{R[k]['dE']:.0f} kJ/mol") for k, _, lab in IK]
    svg = hbars(rows_p, "inversion barrier, kJ/mol (MP2)", (0, max(r[1] for r in rows_p) * 1.15), L=230, xstep=25)
    rows = [[lab, f"{R[k]['dE']:.1f} kJ/mol", f"{R[k]['dEb']:.1f} kJ/mol", f"{R[k]['dG298']:.1f} kJ/mol", f"{R[k]['imag']:.0f}i" if R[k]["imag"] else "—", htime(R[k]["t298"]), htime(R[k]["t373"])] for k, _, lab in IK]
    am, ph, su = R["NHMeEt"], R.get("PMePrPh"), R["SMe3"]
    txt = ("Section 5.10, computed: the umbrella inversion that interconverts the two hands of an amine, a phosphine and a sulfonium ion. Each pyramidal molecule and its flat transition state were optimized and their vibrations computed; "
           f"every transition state has exactly one imaginary frequency, the umbrella motion (certain by symmetry for NH₃ and PH₃){'' if all(R[k]['ok'] for k, _, _ in IK) else ' (except where the table shows otherwise)'}. "
           f"Ethylmethylamine's barrier is {am['dE']:.0f} kJ/mol (MP2; free energy of activation {am['dG298']:.0f} kJ/mol), so at 25 °C it racemizes with a half-life of about {htime(am['t298'])}: its enantiomers interconvert far too fast to separate, as the book says. "
           + (f"Methylpropylphenylphosphine's barrier is {ph['dE']:.0f} kJ/mol, so its configuration should survive for about {htime(ph['t373'])} at 100 °C and {htime(ph['t298'])} at room temperature. The book says it is stable for several hours at 100 °C, a lower bound: the calculation agrees that it holds its configuration. " if ph else
              f"Phosphine itself, PH₃, has a barrier of {R['PH3']['dE']:.0f} kJ/mol, more than five times ammonia's (methylpropylphenylphosphine, the book's example, is still being computed). ") +
           f"The trimethylsulfonium ion's barrier, {su['dE']:.0f} kJ/mol (free energy of activation {su['dG298']:.0f} kJ/mol, lowered by its three nearly free methyl rotations, treated here as vibrations), gives a half-life of about {htime(su['t298'])} at 25 °C, in line with S-adenosylmethionine staying configurationally stable for days. "
           "The rate falls exponentially with the barrier: at room temperature every 6 kJ/mol multiplies a half-life by about ten, so 100 kJ/mol separates picoseconds from months. "
           "For the same reason the half-lives are rough (a 6 kJ/mol error in a barrier shifts them tenfold); they are classical transition-state theory for isolated molecules, with no tunneling (which dominates ammonia's inversion) and no solvent.")
    views.append({"id": "inversion", "kind": "plot", "tab": "Section 5.10", "sub": "N, P and S inversion", "title": "Why amines can't be resolved but phosphines can", "text": txt,
                  "variants": [{"label": "Inversion barriers", "svg": svg}],
                  "table": {"caption": "Minima and planar transition states (the central atom held planar, everything else relaxed) at B3LYP-D3(BJ)/6-31G* with harmonic frequencies; barriers at MP2/cc-pVTZ (frozen core, density fitting) and B3LYP-D3(BJ)/def2-TZVP; ΔG‡ adds the B3LYP-D3 thermal and entropy terms to the MP2 barrier. Half-life of the enantiomer excess, ln 2/(2k), with k from the Eyring equation, gas phase. Methylpropylphenylphosphine's frequencies used a coarser DFT grid (level 2) than the others (level 4), to keep the calculation affordable.",
                            "head": ["Molecule", "Barrier, MP2 (kJ/mol)", "B3LYP-D3", "ΔG‡ 25 °C", "Imaginary frequency (cm⁻¹)", "Half-life, 25 °C", "100 °C"], "rows": rows}})

ORDER = ["mirror", "diast", "inversion"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Mirror images: B3LYP/6-31G* geometries and B3LYP/6-31+G* charge maps (PySCF); each mirror image is the computed structure reflected through a plane, with its energy and charge map computed again. Best fit: the rotation (Kabsch) that minimizes the root-mean-square distance, reflections not allowed.</p>"
       "<p>Diastereomers: conformer searches with MMFF94 (RDKit) and GFN2-xTB, the best optimized at B3LYP-D3(BJ)/6-31G* (PySCF with geomeTRIC), energies at MP2/cc-pVTZ and B3LYP-D3(BJ)/def2-TZVP.</p>"
       "<p>Inversion: pyramidal minima and planar transition states at B3LYP-D3(BJ)/6-31G* with harmonic frequencies, barriers at MP2/cc-pVTZ; half-lives from the Eyring equation.</p>")
index = {"title": "Chirality, computed", "where": "Live figure for Sections 5.1–5.12",
         "caption": "<b>Live figure.</b> Enantiomers computed side by side and tested for superposition; enantiomers versus diastereomers of tartaric acid and threonine; and the inversion barriers that make most simple chiral amines impossible to isolate but chiral phosphines and sulfonium salts stable.",
         "credit": "An original companion figure for Chapter 5 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
t = open(os.path.join(ROOT, "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Chirality")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
records({k: v for k, v in M.items() if "_e" in v}, os.path.join(HERE, "chir5_records"))
for k, _, _ in IK:
    if INV.get(k): json.dump(json.load(open(os.path.join(IN, f"inv_{k}.json"))), open(os.path.join(HERE, "chir5_records", f"inv_{k}.json"), "w"), indent=0)   # the raw record; sigma_used.json says how G is corrected
for v in views: print(v["id"], "|", v["text"], "\n")
