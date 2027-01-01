"""Structures for the Chapter 17 page on Sections 17.1–17.3 (RDKit).

1. Naming (17.1): the textbook's alcohols and phenols, each with its
   classification found from the structure (the carbon bonded to –OH and how
   many carbons it carries) and highlighted, with the textbook's names.
2. Acidity (17.2): Table 17.1's acids and their conjugate bases; phenoxide
   and p-nitrophenoxide resonance forms; p-hydroxybenzaldehyde.
3. Preparation review (17.3): 1-methylcyclohexene and its four products.
Charges are drawn circled. If ../../alcohols/source/acid_summary.json exists
(acid_summary.json, written by the figure export.py), its computed values are included.
Writes structures.json.  Run: python3 structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from rdkit import Chem
from common17 import entry

# ---- 1. naming: (SMILES, old name, newer IUPAC name, common name or "") ----
NAMES = [
    ("CCCC(C)(C)O", "2-methyl-2-pentanol", "2-methylpentan-2-ol", ""),
    ("O[C@H]1CC[C@@H](O)CC1", "cis-1,4-cyclohexanediol", "cis-cyclohexane-1,4-diol", ""),
    ("CC(O)C(C)c1ccccc1", "3-phenyl-2-butanol", "3-phenylbutan-2-ol", ""),
    ("OCc1ccccc1", "phenylmethanol", "phenylmethanol", "benzyl alcohol"),
    ("OCC=C", "2-propen-1-ol", "prop-2-en-1-ol", "allyl alcohol"),
    ("CC(C)(C)O", "2-methyl-2-propanol", "2-methylpropan-2-ol", "tert-butyl alcohol"),
    ("OCCO", "1,2-ethanediol", "ethane-1,2-diol", "ethylene glycol"),
    ("OCC(O)CO", "1,2,3-propanetriol", "propane-1,2,3-triol", "glycerol"),
    ("Cc1cccc(O)c1", "m-methylphenol", "3-methylphenol", "m-cresol"),
    ("Oc1ccc(cc1[Nh])[Nh]", "2,4-dinitrophenol", "2,4-dinitrophenol", ""),
    ("CCCO", "1-propanol", "propan-1-ol", ""),
    ("CCC(C)O", "2-butanol", "butan-2-ol", ""),
    ("OC1CCCCC1", "cyclohexanol", "cyclohexanol", ""),
    ("CCC(C)CC(C)O", "4-methyl-2-hexanol", "4-methylhexan-2-ol", ""),
    ("CC(C)/C=C/CO", "trans-4-methyl-2-penten-1-ol", "(E)-4-methylpent-2-en-1-ol", ""),
    ("OC1(C)CCCCC1", "1-methylcyclohexanol", "1-methylcyclohexan-1-ol", ""),
]


def classify(smiles):
    """Kinds of each –OH: phenol, or 1°/2°/3° by the number of carbons on the carbinol carbon; and those carbons."""
    m = Chem.MolFromSmiles(smiles.replace("[Nh]", "[N+](=O)[O-]"))
    kinds, hl = [], []
    for a in m.GetAtoms():
        if a.GetSymbol() == "O" and a.GetTotalNumHs() == 1 and a.GetDegree() == 1:
            c = a.GetNeighbors()[0]
            if c.GetSymbol() != "C": continue
            if c.GetIsAromatic(): kinds.append("phenol")
            else: kinds.append(["methanol", "1°", "2°", "3°"][sum(1 for n in c.GetNeighbors() if n.GetSymbol() == "C")])
            hl.append(c.GetIdx())
    return kinds, hl


OUT = {"names": []}
for smi, old, new, common in NAMES:
    kinds, hl = classify(smi)
    e = entry(smi, common or old, hl=hl)
    e.update({"old": old, "new": new, "common": common, "kinds": kinds})
    OUT["names"].append(e)
    print(f"{old:32s} {e['formula']:10s} {kinds}")

# ---- 2. acidity ----
ACIDS = [  # key, acid SMILES, base SMILES, name, base name, pKa (Table 17.1)
    ("tBuOH", "CC(C)(C)O", "CC(C)(C)[O-]", "tert-butyl alcohol", "tert-butoxide", 18.00),
    ("EtOH", "CCO", "CC[O-]", "ethanol", "ethoxide", 16.00),
    ("H2O", "O", "[OH-]", "water", "hydroxide", 15.74),
    ("MeOH", "CO", "C[O-]", "methanol", "methoxide", 15.54),
    ("TFE", "OCC(F)(F)F", "[O-]CC(F)(F)F", "2,2,2-trifluoroethanol", "2,2,2-trifluoroethoxide", 12.43),
    ("pNH2", "Nc1ccc(O)cc1", "Nc1ccc([O-])cc1", "p-aminophenol", "p-aminophenoxide", 10.46),
    ("MeSH", "CS", "C[S-]", "methanethiol", "methanethiolate", 10.3),
    ("pMe", "Cc1ccc(O)cc1", "Cc1ccc([O-])cc1", "p-methylphenol", "p-methylphenoxide", 10.17),
    ("PhOH", "Oc1ccccc1", "[O-]c1ccccc1", "phenol", "phenoxide", 9.89),
    ("pCl", "Clc1ccc(O)cc1", "Clc1ccc([O-])cc1", "p-chlorophenol", "p-chlorophenoxide", 9.38),
    ("pNO2", "Oc1ccc(cc1)[Nh]", "[O-]c1ccc(cc1)[Nh]", "p-nitrophenol", "p-nitrophenoxide", 7.15),
]
OUT["acids"] = []
for key, a, b, n, bn, pka in ACIDS:
    OUT["acids"].append({"key": key, "pKa": pka, "acid": entry(a, n), "base": entry(b, bn)})
OUT["extra"] = {   # mentioned in the text, not in Table 17.1
    "pfTBuOH": dict(entry("OC(C(F)(F)F)(C(F)(F)F)C(F)(F)F", "nonafluoro-tert-butyl alcohol"), pKa=5.4),
    "pHBA": dict(entry("O=Cc1ccc(O)cc1", "p-hydroxybenzaldehyde"), pKa=7.9),
}
# resonance forms of phenoxide and p-nitrophenoxide (charges circled)
OUT["res"] = {
    "phenoxide": [entry(s, "phenoxide, resonance form %d" % (i + 1)) for i, s in enumerate(
        ["[O-]c1ccccc1", "O=C1C=CC=C[CH-]1", "O=C1C=C[CH-]C=C1", "O=C1[CH-]C=CC=C1"])],
    "methoxide": [entry("C[O-]", "methoxide")],
    "pnp": [entry(s, "p-nitrophenoxide, resonance form %d" % (i + 1)) for i, s in enumerate(
        ["[O-]c1ccc(cc1)[N+](=O)[O-]", "O=C1C=CC([N+](=O)[O-])=C[CH-]1", "O=C1[CH-]C=C([N+](=O)[O-])C=C1", "O=C1C=C[C-]([N+](=O)[O-])C=C1", "O=C1C=CC(=[N+]([O-])[O-])C=C1"])],
}

# ---- 3. preparation review (Section 17.3); cis/trans of each ring checked on a 3D model ----
OUT["prep"] = {
    "alkene": entry("CC1=CCCCC1", "1-methylcyclohexene"),
    "hb": entry("C[C@@H]1CCCC[C@H]1O", "trans-2-methylcyclohexanol"),
    "om": entry("CC1(O)CCCCC1", "1-methylcyclohexanol"),
    "cisdiol": entry("C[C@@]1(O)CCCC[C@@H]1O", "cis-1-methylcyclohexane-1,2-diol"),
    "transdiol": entry("C[C@]1(O)CCCC[C@@H]1O", "trans-1-methylcyclohexane-1,2-diol"),
}
for k, e in OUT["prep"].items(): print(k, e["formula"])

summ = os.path.join(HERE, "acid_summary.json")   # written by ../../alcohols/source/export.py
if os.path.exists(summ):
    OUT["computed"] = json.load(open(summ)); print("computed values included")
json.dump(OUT, open(os.path.join(HERE, "structures.json"), "w"), ensure_ascii=False)
print("written")
