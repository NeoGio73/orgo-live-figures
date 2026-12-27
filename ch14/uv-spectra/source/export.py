"""UV figure data (uv_data.json) from the TD-DFT results.
  - polyenes: ch14/conjugated-pi/source/conj_data/<key>.json (TD-B3LYP/6-31+G*)
  - benzene: UV_IN/<key>.json from compute.py (kept in uv_data/benzene.json, recomputed Dec 2026, with each state's main excitations)
  - beta-carotene: orca/carotene.json (ORCA 6.1.1 on the author's computer; input and output in orca/)
Textbook values: butadiene 217 nm (Figure 14.13), hexatriene 258 nm and
octatetraene 290 nm (Table 14.2 discussion), benzene 184, 202 and 255 nm
(Section 15.7), beta-carotene 455 nm (Figure 14.14).
Run: UV_IN=/path/to/uv_data python3 export.py
     python3 export.py --carotene-only   (replace only the carotene view in uv_data.json)
"""
import json, os, sys
CAROTENE_HOW = ("β-Carotene: TD-B3LYP/6-31G* in ORCA 6.1.1 (RIJCOSX; full TDDFT, not Tamm–Dancoff), 4 singlet states, at an MMFF geometry (RDKit), "
                "run on the author's computer; input and output are in <code>ch14/uv-spectra/source/orca/</code>. ")
HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.environ.get("UV_IN", os.path.join(HERE, "uv_data"))
CONJ = os.path.join(HERE, "..", "..", "conjugated-pi", "source", "conj_data")


def conj(k):
    d = json.load(open(os.path.join(CONJ, k + ".json")))
    return [{"nm": s["nm"], "eV": s["eV"], "f": s["f"]} for s in d["tddft"]["states"]]


def strongest(st, lo=0):
    s = max([x for x in st if x["nm"] >= lo], key=lambda x: x["f"]); return s


CA_PATH = os.path.join(HERE, "orca", "carotene.json")


def carotene_view():
    ca = json.load(open(CA_PATH))
    st = ca["states"]; s = strongest(st)
    gap = 1239.84198 / 455 - s["eV"]
    return ({"id": "carotene", "tab": "Figure 14.14", "sub": "β-carotene", "title": "β-Carotene", "range": [250, 700], "visible": True,
                  "series": [{"name": "β-carotene", "states": st}], "book": [{"nm": 455, "label": "book 455 nm"}],
                  "calc": f"{s['nm']:.0f} nm", "calcsub": f"oscillator strength {s['f']:.1f}", "bookval": "455 nm", "booksub": "Figure 14.14",
                  "text": f"Eleven conjugated C=C bonds bring the strong π → π* band into the visible region (shaded): computed at {s['nm']:.0f} nm, measured at 455 nm. Absorbing blue light, β-carotene looks orange. "
                          f"The computed band is {s['nm'] - 455:.0f} nm too long, {gap:.2f} eV too low in energy: this method tends to place the bright band of long conjugated chains too low, and the calculation is for one molecule in the gas phase. "
                          "For this large molecule the geometry is also from a force field (MMFF), not optimized with DFT: its end rings are twisted about 69° out of the chain's plane, more than the 40–50° usually found, which takes part of the conjugation away; so expect the computed wavelength to be less reliable than for the smaller molecules."})


if "--carotene-only" in sys.argv:  # benzene's TD-DFT file is not kept in the repo, so update uv_data.json in place
    import re
    D = json.load(open(os.path.join(HERE, "uv_data.json")))
    D["views"] = [v for v in D["views"] if v["id"] != "carotene"] + [carotene_view()]
    D["how"] = re.sub(r"β-Carotene:.*?\. (?=Each transition)", "", D["how"]).replace("Each transition", CAROTENE_HOW + "Each transition", 1)
    D["how"] = D["how"].replace("theory in PySCF.", "theory in PySCF (β-carotene in ORCA).", 1)
    T = os.path.join(HERE, "figure.template.html"); t = open(T).read()
    t = re.sub(r"Figures 14\.13(, 14\.14)? and 15\.13", "Figures 14.13, 14.14 and 15.13", t); open(T, "w").write(t)
    json.dump(D, open(os.path.join(HERE, "uv_data.json"), "w"), ensure_ascii=False)
    print("carotene", D["views"][-1]["calc"]); sys.exit()

views = []
bd = conj("butadiene"); sb = strongest(bd)
views.append({"id": "butadiene", "tab": "Figure 14.13", "sub": "1,3-butadiene", "title": "1,3-Butadiene", "range": [160, 300],
              "series": [{"name": "1,3-butadiene", "states": bd}], "book": [{"nm": 217, "label": "book 217 nm"}],
              "calc": f"{sb['nm']:.0f} nm", "calcsub": f"oscillator strength {sb['f']:.2f}", "bookval": "217 nm", "booksub": "Figure 14.13",
              "text": f"One strong π → π* transition dominates (the HOMO → LUMO excitation of Section 14.7; the orbital makeup of the computed state isn't stored here), computed at {sb['nm']:.0f} nm against the measured 217 nm. The calculation is for one molecule in the gas phase."})
ht, ot = conj("hexatriene"), conj("octatetraene")
views.append({"id": "chain", "tab": "Section 14.8", "sub": "longer conjugation", "title": "Longer conjugation, longer wavelength", "range": [160, 380],
              "series": [{"name": "1,3-butadiene", "states": bd, "color": "#1f77b4"}, {"name": "1,3,5-hexatriene", "states": ht, "color": "#2ca02c"},
                         {"name": "1,3,5,7-octatetraene", "states": ot, "color": "#d62728"}],
              "book": [{"nm": 217, "label": "217"}, {"nm": 258, "label": "258"}, {"nm": 290, "label": "290 nm"}],
              "calc": " · ".join(f"{strongest(x)['nm']:.0f}" for x in (bd, ht, ot)) + " nm", "calcsub": "butadiene · hexatriene · octatetraene",
              "bookval": "217 · 258 · 290 nm", "booksub": "textbook",
              "text": "Each added C=C moves the strong band to longer wavelength, in the calculation as in the measured spectra. TD-B3LYP places the longer chains' bands a little too far to the red (311 against 290 nm for octatetraene), a known tendency of the method; the trend is the point."})
if os.path.exists(os.path.join(IN, "benzene.json")):
    bz = json.load(open(os.path.join(IN, "benzene.json")))["states"]
    strong = strongest(bz)
    dark = sorted([x for x in bz if x["nm"] > strong["nm"] + 10 and x["f"] < 0.001], key=lambda x: -x["nm"])
    low, mid = (dark[0], dark[1]) if len(dark) > 1 else (dark[0] if dark else None, None)
    views.append({"id": "benzene", "tab": "Figure 15.13", "sub": "benzene", "title": "Benzene", "range": [160, 300],
                  "series": [{"name": "benzene", "states": bz}], "book": [{"nm": 184, "label": "184"}, {"nm": 202, "label": "202"}, {"nm": 255, "label": "255 nm"}],
                  "calc": f"{strong['nm']:.0f} nm", "calcsub": f"oscillator strength {sum(x['f'] for x in bz if abs(x['nm'] - strong['nm']) < 1):.2f}" + (f" (two states of {strong['f']:.2f})" if sum(1 for x in bz if abs(x['nm'] - strong['nm']) < 1 and x['f'] > 0.01) == 2 else ""), "bookval": "184, 202, 255 nm", "booksub": "Section 15.7",
                  "text": f"The strong computed band, {strong['nm']:.0f} nm, corresponds to the textbook's intense 184 nm band." +
                          (f" The two weaker measured bands, near 202 and 255 nm, correspond by position to computed transitions at {mid['nm']:.0f} and {low['nm']:.0f} nm (the second is {255 - low['nm']:.0f} nm, {low['eV'] - 1239.84198 / 255:.2f} eV, off), but both have a computed oscillator strength of zero: in perfectly hexagonal benzene these transitions are symmetry-forbidden. Real benzene absorbs there, weakly, because its vibrations break the symmetry for an instant, which also gives the 255 nm band its fine structure; a calculation at one fixed geometry cannot show that, so the curve shows no band there." if low and mid else "")})
if os.path.exists(CA_PATH) and "--carotene-only" not in sys.argv:
    views.append(carotene_view())
HOW = ("<p>Excited states from time-dependent density functional theory in PySCF" + (" (β-carotene in ORCA)" if os.path.exists(CA_PATH) else "") + ". Polyenes: TD-B3LYP/6-31+G*, 10 singlet states, at B3LYP/6-31G* geometries (the same calculations as the Chapter 14 π-orbital figure). "
       "Benzene: TD-B3LYP/6-31+G*, 12 singlet states, at the B3LYP/6-31G* geometry of the Chapter 15 aromatic figure. "
       + (CAROTENE_HOW if any(v["id"] == "carotene" for v in views) else "")
       + "Each transition is drawn as a line of height equal to its oscillator strength, and the curve adds a Gaussian band of 0.20 eV standard deviation for each. These are vertical excitations of single molecules in the gas phase, without vibrational structure or solvent.</p>")
import re
FIGS = "14.13, 14.14 and 15.13" if any(v["id"] == "carotene" for v in views) else "14.13 and 15.13"
T = os.path.join(HERE, "figure.template.html"); t = open(T).read()
t = re.sub(r"Figures 14\.13(, 14\.14)? and 15\.13", "Figures " + FIGS, t); open(T, "w").write(t)
json.dump({"views": views, "how": HOW}, open(os.path.join(HERE, "uv_data.json"), "w"), ensure_ascii=False)
for v in views: print(v["id"], v["calc"], "|", v["bookval"])
