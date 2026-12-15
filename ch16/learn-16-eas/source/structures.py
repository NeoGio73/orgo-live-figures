"""Structures for the Chapter 16 page on Sections 16.1–16.3 (RDKit).

1. The compounds named in the sections (products of halogenation, nitration,
   sulfonation, hydroxylation and the Friedel–Crafts reactions).
2. The Friedel–Crafts checker: every substrate × reagent pair, with the
   textbook's outcome rules (Section 16.3):
   - aryl and vinylic halides do not react (their cations are too unstable);
   - a ring with a strongly electron-withdrawing group or a basic amino group
     does not react (the textbook's figure of Friedel–Crafts limitations);
   - 2-chloro-2-methylpropane polyalkylates (p-di-tert-butylbenzene is the
     main product with 1 equivalent);
   - 1-chlorobutane gives about 2 : 1 sec-butyl : butyl product (hydride shift);
   - 1-chloro-2,2-dimethylpropane gives the (1,1-dimethylpropyl) product (methyl shift);
   - acylation never rearranges and stops after one substitution.
   On a substituted ring (toluene, anisole, chlorobenzene) the new group goes
   ortho and para; the para product is drawn.
Every product's formula is checked against substrate + reagent − HCl.
Writes structures.json.  Run: python3 structures.py
"""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from common16 import entry, real
from rdkit.Chem import rdMolDescriptors
from collections import Counter
import re

M = {
    "benzene": ("c1ccccc1", "benzene"),
    "bromobenzene": ("Brc1ccccc1", "bromobenzene"),
    "chlorobenzene": ("Clc1ccccc1", "chlorobenzene"),
    "fluorobenzene": ("Fc1ccccc1", "fluorobenzene"),
    "iodobenzene": ("Ic1ccccc1", "iodobenzene"),
    "nitrobenzene": ("[Nh]c1ccccc1", "nitrobenzene"),
    "aniline": ("Nc1ccccc1", "aniline"),
    "sulfonic": ("[Sh]c1ccccc1", "benzenesulfonic acid"),
    "toluene": ("Cc1ccccc1", "toluene"),
    "ofluorotoluene": ("Cc1ccccc1F", "o-fluorotoluene"),
    "pfluorotoluene": ("Cc1ccc(F)cc1", "p-fluorotoluene"),
    "hpa": ("OC(=O)Cc1ccc(O)cc1", "p-hydroxyphenylacetic acid"),
    "dhpa": ("OC(=O)Cc1ccc(O)c(O)c1", "3,4-dihydroxyphenylacetic acid"),
    "cumene": ("CC(C)c1ccccc1", "isopropylbenzene (cumene)"),
    "tbu": ("CC(C)(C)c1ccccc1", "tert-butylbenzene"),
    "ditbu": ("CC(C)(C)c1ccc(cc1)C(C)(C)C", "p-di-tert-butylbenzene"),
    "butyl": ("CCCCc1ccccc1", "butylbenzene"),
    "secbutyl": ("CCC(C)c1ccccc1", "sec-butylbenzene"),
    "tamyl": ("CCC(C)(C)c1ccccc1", "(1,1-dimethylpropyl)benzene"),
    "acetophenone": ("CC(=O)c1ccccc1", "acetophenone"),
    "propiophenone": ("CCC(=O)c1ccccc1", "propiophenone"),
    "ex_rx": ("CC(C)C(C)Cl", "2-chloro-3-methylbutane"),
    "sulfanilamide": ("Nc1ccc(cc1)S(N)(=O)=O", "sulfanilamide"),
}
OUT = {k: entry(s, n) for k, (s, n) in M.items()}

# ---------- Friedel–Crafts checker ----------
SUBSTRATES = {  # key: (ring group SMILES or None, name, verdict)
    "benzene": (None, "benzene", "ok"),
    "toluene": ("C", "toluene", "ok"),
    "anisole": ("O(C)", "anisole", "ok"),
    "chlorobenzene": ("Cl", "chlorobenzene", "ok"),
    "nitrobenzene": ("[Nh]", "nitrobenzene", "ewg"),
    "benzaldehyde": ("C(=O)", "benzaldehyde", "ewg"),
    "acetophenone": ("C(C)(=O)", "acetophenone", "ewg"),
    "benzonitrile": ("C(#N)", "benzonitrile", "ewg"),
    "sulfonic": ("[Sh]", "benzenesulfonic acid", "ewg"),
    "aniline": ("N", "aniline", "amine"),
    "dimethylaniline": ("N(C)C", "N,N-dimethylaniline", "amine"),
}
REAGENTS = {  # key: (SMILES, name, attached group SMILES (as written onto the ring), kind)
    "MeCl": ("CCl", "chloromethane", "C", "alkyl"),
    "EtCl": ("CCCl", "chloroethane", "C(C)", "alkyl"),
    "iPrCl": ("CC(C)Cl", "2-chloropropane", "C(C)(C)", "alkyl"),
    "tBuCl": ("CC(C)(C)Cl", "2-chloro-2-methylpropane", "C(C)(C)(C)", "poly"),
    "nBuCl": ("CCCCCl", "1-chlorobutane", "C(CCC)", "hydride"),
    "neoCl": ("CC(C)(C)CCl", "1-chloro-2,2-dimethylpropane", "C(C)(C)(CC)", "methyl"),
    "PhCl": ("Clc1ccccc1", "chlorobenzene (an aryl halide)", None, "aryl"),
    "vinylCl": ("C=CCl", "chloroethene (a vinylic halide)", None, "vinyl"),
    "AcCl": ("CC(=O)Cl", "acetyl chloride", "C(C)(=O)", "acyl"),
    "PrCOCl": ("CCC(=O)Cl", "propanoyl chloride", "C(CC)(=O)", "acyl"),
}
SECBU = "C(C)(CC)"


def on_ring(y, r):
    """Para-disubstituted (or mono) benzene SMILES with group y and new group r."""
    if y is None:
        return f"c1ccccc1{r}" if not r.startswith("C") else f"{r}c1ccccc1".replace(f"{r}c1", f"{r}c1")
    return f"{y}c1ccc({r})cc1"


def check(prod, sub, rea):
    """formula(product) = formula(substrate) + formula(reagent) − HCl"""
    def cnt(s):
        f = rdMolDescriptors.CalcMolFormula(real(s))
        return Counter({e: int(n or 1) for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", f)})
    a = cnt(sub) + cnt(rea); a.subtract({"H": 1, "Cl": 1})
    assert +a == cnt(prod), (prod, sub, rea)


FC = {}
for sk, (y, sname, verdict) in SUBSTRATES.items():
    ssmi = "c1ccccc1" if y is None else f"{y}c1ccccc1"
    for rk, (rsmi, rname, grp, kind) in REAGENTS.items():
        key = sk + "|" + rk
        if kind in ("aryl", "vinyl"):
            FC[key] = {"out": "none", "why": kind}; continue
        if verdict != "ok":
            FC[key] = {"out": "none", "why": verdict}; continue
        g = grp if kind != "hydride" else SECBU
        def make(gg):
            s = f"{gg}c1ccccc1" if y is None else f"{y}c1ccc({gg})cc1"
            check(s, ssmi, rsmi)
            return s
        main = make(g)
        e = {"out": "ok", "kind": kind, "main": entry(main, "")}
        if kind == "hydride":
            e["minor"] = entry(make("C(CCC)"), "")
        if kind == "poly" and y is None:
            e["poly"] = entry("CC(C)(C)c1ccc(cc1)C(C)(C)C", "p-di-tert-butylbenzene")
        if y is not None:
            e["ortho"] = True
        FC[key] = e
OUT["fc"] = {"substrates": {k: {"name": v[1], "verdict": v[2], "svg": entry("c1ccccc1" if v[0] is None else f"{v[0]}c1ccccc1", v[1])["svg"]} for k, v in SUBSTRATES.items()},
             "reagents": {k: {"name": v[1], "kind": v[3], "svg": entry(v[0], v[1])["svg"]} for k, v in REAGENTS.items()},
             "table": FC}

json.dump(OUT, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "structures.json"), "w"), ensure_ascii=False)
print(len(M), "compounds,", len(FC), "Friedel–Crafts pairs")
