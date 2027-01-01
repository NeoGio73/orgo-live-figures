"""Structures for the Chapter 17 page on Sections 17.6–17.8 (RDKit).

1. Alcohols to alkyl halides and tosylates: Figure 17.6's (R)-2-octanol series.
   Each S_N2 step inverts the carbon (written by flipping its chiral tag with the
   new group in the old group's place); R/S labels are then computed by RDKit's
   CIP labeler and checked against the textbook's.
2. Dehydration: every alkene that loses an H from a carbon next to the alcohol
   carbon, ranked by the number of carbons on the double bond (Zaitsev).
3. Oxidation: the textbook's examples by alcohol class.
4. Protection: Figure 17.10's steps.
Charges are drawn circled. Writes structures.json.  Run: python3 structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
from common17 import entry

def canon(s): return Chem.MolToSmiles(Chem.MolFromSmiles(s))
def cip(s):
    m = Chem.MolFromSmiles(s.replace("[Ts]", "OS(=O)(=O)c1ccc(C)cc1")); rdCIPLabeler.AssignCIPLabels(m)
    return [a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")]

OUT = {}
# ---- 1. Figure 17.6 ----
OCT = {"alc": ("CCCCCC[C@@H](C)O", "(R)-2-octanol", "R"),
       "br": ("CCCCCC[C@H](C)Br", "(S)-2-bromooctane", "S"),                       # PBr3: SN2, inversion
       "ether1": ("CCCCCC[C@@H](C)OCC", "ethyl (R)-1-methylheptyl ether", "R"),   # EtO-: SN2, inversion again
       "ots": ("CCCCCC[C@@H](C)[Ts]", "(R)-1-methylheptyl tosylate", "R"),        # TsCl: O–H broken, C–O kept: retention
       "ether2": ("CCCCCC[C@H](C)OCC", "ethyl (S)-1-methylheptyl ether", "S")}     # EtO-: SN2, inversion
OUT["oct"] = {}
for k, (s, n, want) in OCT.items():
    got = cip(s); assert got == [want], (k, got)
    OUT["oct"][k] = entry(s, n); OUT["oct"][k]["cip"] = want
print("Figure 17.6 R/S labels check:", {k: v[2] for k, v in OCT.items()})

HAL = {  # textbook-type examples for the halide tool
    "tbu": ("CC(C)(C)O", "tert-butyl alcohol", "3°"), "tbucl": ("CC(C)(C)Cl", "2-chloro-2-methylpropane"), "tbubr": ("CC(C)(C)Br", "2-bromo-2-methylpropane"),
    "tbuoh2": ("CC(C)(C)[Ox]", "the protonated alcohol (an oxonium ion)"), "tbucat": ("C[C+](C)C", "tert-butyl carbocation"),
    "prim": ("CCCCO", "1-butanol", "1°"), "primcl": ("CCCCCl", "1-chlorobutane"), "primbr": ("CCCCBr", "1-bromobutane"), "primts": ("CCCC[Ts]", "butyl tosylate"),
    "sec": ("CCC(C)O", "2-butanol", "2°"), "seccl": ("CCC(C)Cl", "2-chlorobutane"), "secbr": ("CCC(C)Br", "2-bromobutane"), "sects": ("CCC(C)[Ts]", "sec-butyl tosylate"),
    "tbuts": ("CC(C)(C)[Ts]", "tert-butyl tosylate"),
}
OUT["hal"] = {k: entry(v[0], v[1]) for k, v in HAL.items()}

# ---- 2. dehydration ----
def alkenes(smi):
    """Every alkene from removing OH and an H from a neighboring carbon; with the count of carbons on the C=C."""
    m = Chem.MolFromSmiles(smi); res = {}
    o = next(a for a in m.GetAtoms() if a.GetSymbol() == "O" and a.GetTotalNumHs() == 1)
    c = o.GetNeighbors()[0]
    for nb in c.GetNeighbors():
        if nb.GetSymbol() != "C" or nb.GetTotalNumHs() == 0: continue
        em = Chem.RWMol(m)
        em.RemoveBond(c.GetIdx(), o.GetIdx())
        em.GetBondBetweenAtoms(c.GetIdx(), nb.GetIdx()).SetBondType(Chem.BondType.DOUBLE)
        for a in em.GetAtoms(): a.SetNoImplicit(False); a.SetNumExplicitHs(0)
        em.RemoveAtom(o.GetIdx())
        p = em.GetMol(); Chem.SanitizeMol(p)
        s = canon(Chem.MolToSmiles(p))
        pm = Chem.MolFromSmiles(s)
        db = [b for b in pm.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE and b.GetBeginAtom().GetSymbol() == "C" and b.GetEndAtom().GetSymbol() == "C" and not b.GetIsAromatic()][0]
        nsub = sum(1 for x in (db.GetBeginAtom(), db.GetEndAtom()) for y in x.GetNeighbors() if y.GetSymbol() == "C" and y.GetIdx() not in (db.GetBeginAtomIdx(), db.GetEndAtomIdx()))
        res[s] = nsub
    return res
DEH = [("1-methylcyclohexanol", "CC1(O)CCCCC1", "3°"), ("2-methyl-2-butanol", "CCC(C)(C)O", "3°"), ("cyclohexanol", "OC1CCCCC1", "2°"),
       ("2-methyl-2-pentanol", "CCCC(C)(C)O", "3°"), ("2-butanol", "CCC(C)O", "2°")]
ANAME = {canon(s): n for s, n in [("CC1=CCCCC1", "1-methylcyclohexene"), ("C=C1CCCCC1", "methylenecyclohexane"), ("CC=C(C)C", "2-methyl-2-butene"),
         ("C=C(C)CC", "2-methyl-1-butene"), ("C1=CCCCC1", "cyclohexene"), ("CCC=C(C)C", "2-methyl-2-pentene"), ("C=C(C)CCC", "2-methyl-1-pentene"),
         ("CC=C1CCCCC1", "ethylidenecyclohexane"), ("CCC1=CCCCC1", "1-ethylcyclohexene"), ("CC=CC", "2-butene"), ("C=CCC", "1-butene")]}
OUT["deh"] = []
for n, s, k in DEH:
    al = alkenes(s)
    best = max(al.values())
    e = entry(s, n); e["kind"] = k
    e["products"] = [dict(entry(p, ANAME.get(p, p)), nsub=v, major=(v == best)) for p, v in sorted(al.items(), key=lambda x: -x[1])]
    OUT["deh"].append(e)
    print(n, [(x["name"], x["nsub"], x["major"]) for x in e["products"]])
# E1 mechanism drawings for 1-methylcyclohexanol (Figure 17.7) and the POCl3 path (Figure 17.8)
OUT["e1"] = {"alc": entry("CC1(O)CCCCC1", "1-methylcyclohexanol"), "oxon": entry("CC1([OH2+])CCCCC1", "protonated alcohol"),
             "cat": entry("C[C+]1CCCCC1", "tertiary carbocation"), "alk": entry("CC1=CCCCC1", "1-methylcyclohexene")}
OUT["e2"] = {"alc": entry("OC1CCCCC1", "cyclohexanol"), "dcp": entry("O=P(Cl)(Cl)OC1CCCCC1", "the dichlorophosphate"), "alk": entry("C1=CCCCC1", "cyclohexene")}

# ---- 3. oxidation ----
OX = [  # key, substrate, name, class, reagent key -> product
    ("geraniol", "CC(C)=CCC/C(C)=C/CO", "geraniol", "1°"), ("decanol", "CCCCCCCCCCO", "1-decanol", "1°"),
    ("tbch", "CC(C)(C)C1CCC(O)CC1", "4-tert-butylcyclohexanol", "2°"), ("chx", "OC1CCCCC1", "cyclohexanol", "2°"),
    ("tbu", "CC(C)(C)O", "tert-butyl alcohol", "3°"), ("mch", "CC1(O)CCCCC1", "1-methylcyclohexanol", "3°")]
PROD = {"geraniol": {"ald": ("CC(C)=CCC/C(C)=C/C=O", "geranial"), "acid": ("CC(C)=CCC/C(C)=C/C(=O)O", "geranic acid")},
        "decanol": {"ald": ("CCCCCCCCCC=O", "decanal"), "acid": ("CCCCCCCCCC(=O)O", "decanoic acid")},
        "tbch": {"ket": ("CC(C)(C)C1CCC(=O)CC1", "4-tert-butylcyclohexanone")}, "chx": {"ket": ("O=C1CCCCC1", "cyclohexanone")}}
OUT["ox"] = {}
for k, s, n, c in OX:
    e = {"sub": entry(s, n), "cls": c}
    for kk, (ps, pn) in PROD.get(k, {}).items(): e[kk] = entry(ps, pn)
    OUT["ox"][k] = e
OUT["dmp"] = entry("CC(=O)OI1(OC(C)=O)(OC(C)=O)OC(=O)c2ccccc21", "Dess–Martin periodinane")

# ---- 4. protection (Figure 17.10) ----
OUT["prot"] = {k: entry(s, n) for k, s, n in [
    ("start", "OCCCBr", "3-bromo-1-propanol"), ("tms", "C[Si](C)(C)OCCCBr", "the TMS ether"), ("grig", "C[Si](C)(C)OCCC[Mb]", "its Grignard reagent"),
    ("ald", "CC=O", "acetaldehyde"), ("add", "C[Si](C)(C)OCCCC(C)O", "the addition product (after H₃O⁺ workup of the alkoxide)"),
    ("diol", "OCCCC(C)O", "pentane-1,4-diol"), ("tmscl", "C[Si](C)(C)Cl", "chlorotrimethylsilane"), ("tbucl", "CC(C)(C)Cl", "tert-butyl chloride"),
    ("chxtms", "C[Si](C)(C)OC1CCCCC1", "cyclohexyl trimethylsilyl ether")]}
json.dump(OUT, open(os.path.join(HERE, "structures.json"), "w"), ensure_ascii=False)
print("written")
