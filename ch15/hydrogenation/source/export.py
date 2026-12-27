"""Heats of hydrogenation from compute.py's results (EN_IN/<key>.json) for the
figure (hyd_data.json), and the HBr adduct free-energy difference for the
Chapter 14 dienes page.

Delta H(hydrogenation) = H(product) - H(compound) - n H(H2), each H the
B3LYP/def2-TZVP energy plus the 6-31G* thermal correction to H at 298.15 K.
"Expected" values for the dienes and benzene are built from the computed
monoene values, just as the textbook builds them from measured ones.
The records are kept in source/energy_data (the default EN_IN).
Run: python3 export.py
"""
import json, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.environ.get("EN_IN", os.path.join(HERE, "energy_data"))
HART = 2625.4996
R = {}
for f in os.listdir(IN):
    if f.endswith(".json"):
        R[f[:-5]] = json.load(open(os.path.join(IN, f)))


def dh(cpd, prod, n):
    if cpd not in R or prod not in R:
        return None
    return (R[prod]["H_tz"] - R[cpd]["H_tz"] - n * R["h2"]["H_tz"]) * HART


def f0(x): return str(round(x)).replace("-", "−")


c1 = dh("cyclohexene", "cyclohexane", 1)
c2 = dh("cyclohexadiene", "cyclohexane", 2)
c3 = dh("benzene", "cyclohexane", 3)
b1 = dh("butene1", "butane", 1)
ib = dh("isobutene", "isobutane", 1)
bd = dh("butadiene", "butane", 2)
pd = dh("pentadiene14", "pentane", 2)
ip = dh("isoprene", "isopentane", 2)
al = dh("allene", "propane", 2)
views = [
    {"id": "15.3", "tab": "Figure 15.3", "sub": "benzene's stability",
     "title": "Cyclohexene, 1,3-cyclohexadiene and benzene",
     "rows": [
         {"label": "cyclohexene", "sub": "1 C=C", "rxn": "+ H₂ → cyclohexane", "book": -118, "calc": c1, "expect": None},
         {"label": "1,3-cyclohexadiene", "sub": "2 C=C", "rxn": "+ 2 H₂ → cyclohexane", "book": -230, "calc": c2, "expect": 2 * c1},
         {"label": "benzene", "sub": "as 3 C=C", "rxn": "+ 3 H₂ → cyclohexane", "book": -206, "calc": c3, "expect": 3 * c1}],
     "text": (f"Computed: hydrogenating cyclohexene releases {f0(-c1)} kJ/mol (textbook 118 kJ/mol). Three isolated C=C bonds would then release 3 × {-c1:.1f} kJ/mol = {-3 * c1:.1f} kJ/mol, "
              f"but benzene releases only {-c3:.1f} kJ/mol: benzene is <b>{f0(c3 - 3 * c1)} kJ/mol more stable</b> than a cyclohexatriene would be (textbook: about 148 kJ/mol). "
              f"1,3-Cyclohexadiene, with ordinary conjugation, is only {f0(c2 - 2 * c1)} kJ/mol more stable than two isolated C=C (from the textbook's values, 2 × 118 kJ/mol − 230 kJ/mol = 6 kJ/mol). The red dashed lines are the expected values; the red bars show the difference.")},
    {"id": "14.1", "tab": "Table 14.1", "sub": "conjugated dienes",
     "title": "Dienes: conjugated vs not (Table 14.1 and Problem 14-1)",
     "rows": [
         {"label": "1-butene", "sub": "1 C=C", "rxn": "+ H₂ → butane", "book": -126, "calc": b1, "expect": None},
         {"label": "1,4-pentadiene", "sub": "not conjugated", "rxn": "+ 2 H₂ → pentane", "book": -253, "calc": pd, "expect": 2 * b1},
         {"label": "1,3-butadiene", "sub": "conjugated", "rxn": "+ 2 H₂ → butane", "book": -236, "calc": bd, "expect": 2 * b1},
         {"label": "isoprene", "sub": "conjugated", "rxn": "+ 2 H₂ → 2-methylbutane", "book": -229, "calc": ip, "expect": (b1 + ib) if ip is not None and ib is not None else None},
         {"label": "allene", "sub": "cumulated", "rxn": "+ 2 H₂ → propane", "book": -298, "calc": al, "expect": 2 * b1}],
     "text": (f"Computed: 1,4-pentadiene, whose double bonds are not conjugated, releases {f0(-pd)} kJ/mol, close to twice 1-butene's {f0(-b1)} kJ/mol ({f0(-2 * b1)} kJ/mol). "
              f"Conjugated 1,3-butadiene releases {f0(-bd)} kJ/mol, {f0(bd - 2 * b1)} kJ/mol less than two isolated monosubstituted C=C (textbook: 236 against 252 kJ/mol, 16 kJ/mol). "
              + (f"Isoprene: {f0(-ip)} kJ/mol against an expected {f0(-(b1 + ib))} kJ/mol (computed 1-butene plus 2-methylpropene). " if ip is not None and ib is not None else "")
              + (f"Allene, with cumulated double bonds, releases {f0(-al)} kJ/mol, more than two isolated C=C: it is less stable (Problem 14-1)." if al is not None else ""))},
]
HOW = ("Each compound and each hydrogenation product was optimized at B3LYP/6-31G* in PySCF (geomeTRIC optimizer; for flexible molecules the lower of two RDKit/MMFF starting conformers), "
       "its harmonic frequencies computed to give the enthalpy at 298.15 K and 1 atm (unscaled), and its energy recomputed at B3LYP/def2-TZVP. The heat of hydrogenation is the product's enthalpy minus the compound's and the hydrogen's. "
       "Each molecule is a single molecule in the gas phase, and the method has errors of its own: here every computed value releases less heat than measured, by 9 to 49 kJ/mol; the differences between compounds, which are what the textbook's argument rests on, are more reliable than the absolute values.")
for v in views:
    v["rows"] = [r for r in v["rows"] if r["calc"] is not None]
json.dump({"views": views, "how": HOW}, open(os.path.join(HERE, "hyd_data.json"), "w"), ensure_ascii=False)
for v in views:
    for r in v["rows"]:
        print(f"{r['label']:22s} book {r['book']:5d}  calc {r['calc']:7.1f}  expect {r['expect']}")
# HBr adducts: free energy of the 1,4 adduct minus the 1,2 adduct
if "bromo1butene" in R and "bromo3butene" in R:
    dg = (R["bromo1butene"]["G_tz"] - R["bromo3butene"]["G_tz"]) * HART
    dhh = (R["bromo1butene"]["H_tz"] - R["bromo3butene"]["H_tz"]) * HART
    book = -8.314 * 313.15 * math.log(85 / 15) / 1000
    out = {"dG_kJ": round(dg, 1), "dH_kJ": round(dhh, 1), "book_dG_kJ_from_ratio": round(book, 2)}
    json.dump(out, open(os.path.join(HERE, "hbr_adducts.json"), "w"))
    print("HBr adducts:", out)
