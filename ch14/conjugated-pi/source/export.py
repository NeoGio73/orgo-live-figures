"""Turn compute.py's results (CONJ_IN/<key>.json) into the data files the
Chapter 14 figure and pages use:
  pi_data.json                        this figure: atoms, bonds, pi MOs with isosurfaces, gaps, TD-DFT
  ../../learn-14-uv/source/uvdata.json   computed lambda max and pi orbital energies per polyene
  ../../learn-14-dienes/source/charges.json  IAO group charges on the 1-methylallyl cation
Run: CONJ_IN=/path/to/conj_data python3 export.py
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.environ.get("CONJ_IN", os.path.join(HERE, "conj_data"))
BOOK = {"butadiene": 217, "hexatriene": 258, "octatetraene": 290}
fig, uv = {"mols": []}, {}
for key in ("ethylene", "butadiene", "hexatriene", "octatetraene"):
    p = os.path.join(IN, key + ".json")
    if not os.path.exists(p):
        print("missing", key); continue
    r = json.load(open(p))
    nocc = sum(1 for m in r["pi"] if m["occ"] > 0)
    fig["mols"].append({"key": key, "name": r["name"], "atoms": r["atoms"], "bonds": r["bonds"], "gap": r["homo_lumo_eV"],
                        "nocc": nocc, "pi": [{"eV": m["eV"], "occ": m["occ"], "surf": m["surf"], "cz": m["carbon_pz"]} for m in r["pi"]],
                        "td": r["tddft"]["bright"], "book": BOOK.get(key)})
    uv[key] = {"name": r["name"], "nm": r["tddft"]["bright"]["nm"], "f": r["tddft"]["bright"]["f"], "gap": r["homo_lumo_eV"],
               "nocc": nocc, "pi": [m["eV"] for m in r["pi"]]}
    print(f"{key:13s} gap {r['homo_lumo_eV']:.2f} eV, TD {r['tddft']['bright']['nm']:.0f} nm (book {BOOK.get(key)})")
json.dump(fig, open(os.path.join(HERE, "pi_data.json"), "w"), separators=(",", ":"))
json.dump(uv, open(os.path.join(HERE, "../../learn-14-uv/source/uvdata.json"), "w"), indent=0)
p = os.path.join(IN, "methylallyl.json")
if os.path.exists(p):
    r = json.load(open(p))
    g = r["group_charge"]
    # SMILES C/C=C/[CH2+]: atom 0 CH3, 1 CH (C2 of the old diene), 2 CH (C3), 3 CH2 (C4)
    q = r["iao_charge"]
    ch = {"c3": g["1"], "c1": g["3"], "middle": g["2"], "methyl": g["0"], "atom_c2": q[1], "atom_c4": q[3]}
    json.dump(ch, open(os.path.join(HERE, "../../learn-14-dienes/source/charges.json"), "w"))
    print("cation group charges:", ch, "sum", round(sum(ch.values()), 3))
