"""Structures for the Chapter 17 page on Sections 17.9–17.11 (RDKit).

1. The cumene process (Figure 17.11): every intermediate, charges circled.
2. Phenols in use: the textbook's examples.
3. Quinones: phenol, benzoquinone, hydroquinone, a ubiquinone (n = 1 drawn).
4. Spectroscopy: 1-propanol, cyclohexanol and 1-butanol, and 1-butanol's two
   mass-spectrum fragments (as cations, charges circled).
Writes structures.json.  Run: python3 structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from common17 import entry

OUT = {}
OUT["cumene"] = {k: entry(s, n) for k, s, n in [
    ("cumene", "CC(C)c1ccccc1", "cumene (isopropylbenzene)"), ("hp", "CC(C)(OO)c1ccccc1", "cumene hydroperoxide"),
    ("hpH", "CC(C)(O[OH2+])c1ccccc1", "protonated hydroperoxide"), ("oxo", "CC(C)=[O+]c1ccccc1", "after the phenyl shift (an oxocarbenium ion)"),
    ("add", "CC(C)([OH2+])Oc1ccccc1", "water added"), ("hemi", "CC(C)(O)Oc1ccccc1", "a hemiacetal"),
    ("hemiH", "CC(C)(O)[OH+]c1ccccc1", "protonated on the phenyl oxygen"), ("phenol", "Oc1ccccc1", "phenol"), ("acetoneH", "CC(C)=[OH+]", "protonated acetone"), ("acetone", "CC(C)=O", "acetone")]}
OUT["uses"] = {k: entry(s, n) for k, s, n in [
    ("picric", "Oc1c(cc(cc1[Nh])[Nh])[Nh]", "picric acid (2,4,6-trinitrophenol)"),
    ("pcp", "Oc1c(Cl)c(Cl)c(Cl)c(Cl)c1Cl", "pentachlorophenol"),
    ("d24", "OC(=O)COc1ccc(Cl)cc1Cl", "2,4-D (2,4-dichlorophenoxyacetic acid)"),
    ("hcp", "Oc1c(Cl)cc(Cl)c(Cl)c1Cc1c(O)c(Cl)cc(Cl)c1Cl", "hexachlorophene"),
    ("bht", "Cc1cc(C(C)(C)C)c(O)c(C(C)(C)C)c1", "BHT (butylated hydroxytoluene)"),
    ("bha", "COc1ccc(O)c(C(C)(C)C)c1", "BHA (butylated hydroxyanisole)"),
    ("pcresol", "Cc1ccc(O)cc1", "p-cresol (p-methylphenol)"), ("resv", "Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1", "resveratrol"),
    ("msal", "COC(=O)c1ccccc1O", "methyl salicylate")]}
OUT["quin"] = {k: entry(s, n) for k, s, n in [
    ("phenol", "Oc1ccccc1", "phenol"), ("bq", "O=C1C=CC(=O)C=C1", "benzoquinone"), ("hq", "Oc1ccc(O)cc1", "hydroquinone"),
    ("ubq", "COC1=C(OC)C(=O)C(C/C=C(\\C)C)=C(C)C1=O", "a ubiquinone (n = 1)"), ("ubqh", "COc1c(OC)c(O)c(C/C=C(\\C)C)c(C)c1O", "its reduced form, a ubiquinol"),
    ("ophenol", "Oc1ccccc1", "phenol"), ("ophenolp", "Oc1ccc(cc1)[Nh]", "p-nitrophenol"), ("obr", "Oc1c(Br)cc(Br)cc1Br", "2,4,6-tribromophenol")]}
OUT["spec"] = {k: entry(s, n) for k, s, n in [
    ("propanol", "CCCO", "1-propanol"), ("chx", "OC1CCCCC1", "cyclohexanol"), ("butanol", "CCCCO", "1-butanol"),
    ("m31", "C=[OH+]", "CH₂=OH⁺, m/z 31 (alpha cleavage)"), ("m56", "C=CCC", "C₄H₈ radical cation, m/z 56 (loss of H₂O)"),
    ("prop_d", "CCCO[2H]", "1-propanol-OD")]}
for g in OUT.values():
    for k, e in g.items(): print(f"{k:10s} {e['formula']}")
json.dump(OUT, open(os.path.join(HERE, "structures.json"), "w"), ensure_ascii=False)
print("written")
