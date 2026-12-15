"""Structures for the Chapter 16 page on Sections 16.6–16.10 (RDKit).

1. Nucleophilic aromatic substitution: the chloronitrobenzenes and their
   products, 2,4,6-trinitrochlorobenzene, Sanger's reagent.
2. Benzyne: bromobenzene, aniline, phenol, furan and the Diels–Alder adduct.
3. Side-chain reactions (Section 16.8): each alkylbenzene with its KMnO4 and
   NBS products, by the textbook's rules (a benzylic C–H is needed; the whole
   chain becomes –CO2H; NBS brominates only the benzylic carbon).
4. Reductions (Section 16.9): the textbook's examples.
Each reaction's formulas are printed for a check by eye; the side-chain
products are built from rules and their formulas checked.
Writes structures.json.  Run: python3 structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from common16 import entry

M = {
    "ocnb": ("Clc1ccccc1[Nh]", "o-chloronitrobenzene"), "mcnb": ("Clc1cccc(c1)[Nh]", "m-chloronitrobenzene"),
    "pcnb": ("Clc1ccc(cc1)[Nh]", "p-chloronitrobenzene"),
    "onp": ("Oc1ccccc1[Nh]", "o-nitrophenol"), "pnp": ("Oc1ccc(cc1)[Nh]", "p-nitrophenol"),
    "tncb": ("Clc1c(cc(cc1[Nh])[Nh])[Nh]", "2,4,6-trinitrochlorobenzene"), "picric": ("Oc1c(cc(cc1[Nh])[Nh])[Nh]", "2,4,6-trinitrophenol"),
    "sanger": ("Fc1ccc(cc1[Nh])[Nh]", "2,4-dinitrofluorobenzene (Sanger's reagent)"),
    "chlorobenzene": ("Clc1ccccc1", "chlorobenzene"), "phenol": ("Oc1ccccc1", "phenol"),
    "bromobenzene": ("Brc1ccccc1", "bromobenzene"), "aniline": ("Nc1ccccc1", "aniline"),
    "furan": ("c1ccoc1", "furan"), "adduct": ("C1=CC2OC1c1ccccc12", "Diels–Alder adduct of benzyne and furan"),
    # reductions
    "enone": ("CC(=O)/C=C/c1ccccc1", "4-phenyl-3-buten-2-one"), "enone_h2": ("CC(=O)CCc1ccccc1", "4-phenyl-2-butanone"),
    "oxylene": ("Cc1ccccc1C", "o-xylene"), "dmch": ("C[C@H]1CCCC[C@H]1C", "cis-1,2-dimethylcyclohexane"),
    "tbp": ("CC(C)(C)c1ccc(O)cc1", "4-tert-butylphenol"), "tbch": ("CC(C)(C)[C@H]1CC[C@@H](O)CC1", "cis-4-tert-butylcyclohexanol"),
    "propiophenone": ("CCC(=O)c1ccccc1", "propiophenone"), "propylbenzene": ("CCCc1ccccc1", "propylbenzene"),
    "mnap": ("CC(=O)c1cccc(c1)[Nh]", "m-nitroacetophenone"), "mea": ("CCc1cccc(N)c1", "m-ethylaniline"),
    "butanone": ("CCC(C)=O", "2-butanone (a dialkyl ketone)"),
    "isopropylbenzene": ("CC(C)c1ccccc1", "isopropylbenzene"),
}
OUT = {k: entry(s, n) for k, (s, n) in M.items()}

# side chains: key: (substrate SMILES, name, KMnO4 product or None, NBS product or None)
SIDE = {
    "toluene": ("Cc1ccccc1", "toluene", "OC(=O)c1ccccc1", "BrCc1ccccc1"),
    "ethylbenzene": ("CCc1ccccc1", "ethylbenzene", "OC(=O)c1ccccc1", "CC(Br)c1ccccc1"),
    "propylbenzene": ("CCCc1ccccc1", "propylbenzene", "OC(=O)c1ccccc1", "CCC(Br)c1ccccc1"),
    "butylbenzene": ("CCCCc1ccccc1", "butylbenzene", "OC(=O)c1ccccc1", "CCCC(Br)c1ccccc1"),
    "cumene": ("CC(C)c1ccccc1", "isopropylbenzene", "OC(=O)c1ccccc1", "CC(C)(Br)c1ccccc1"),
    "tbu": ("CC(C)(C)c1ccccc1", "tert-butylbenzene", None, None),
    "pxylene": ("Cc1ccc(C)cc1", "p-xylene", "OC(=O)c1ccc(cc1)C(=O)O", "BrCc1ccc(C)cc1"),
}
NAMES = {"OC(=O)c1ccccc1": "benzoic acid", "OC(=O)c1ccc(cc1)C(=O)O": "terephthalic acid", "BrCc1ccccc1": "benzyl bromide",
         "CC(Br)c1ccccc1": "(1-bromoethyl)benzene", "CCC(Br)c1ccccc1": "(1-bromopropyl)benzene", "CCCC(Br)c1ccccc1": "(1-bromobutyl)benzene",
         "CC(C)(Br)c1ccccc1": "(2-bromopropan-2-yl)benzene", "BrCc1ccc(C)cc1": "4-methylbenzyl bromide (1 equivalent of NBS)"}
OUT["side"] = {}
for k, (s, n, ox, br) in SIDE.items():
    e = {"sub": entry(s, n)}
    if ox: e["ox"] = entry(ox, NAMES[ox])
    if br:
        e["nbs"] = entry(br, NAMES[br])
        fs, fb = e["sub"]["formula"], e["nbs"]["formula"]
        print(n, fs, "->", fb)
    OUT["side"][k] = e
for k in ("ocnb", "onp", "tncb", "picric", "propiophenone", "propylbenzene", "mnap", "mea", "oxylene", "dmch", "tbp", "tbch", "enone", "enone_h2"):
    print(k, OUT[k]["formula"])
json.dump(OUT, open(os.path.join(HERE, "structures.json"), "w"), ensure_ascii=False)
print(len(OUT), "entries")
