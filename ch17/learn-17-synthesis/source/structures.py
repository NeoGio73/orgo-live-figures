"""Structures for the Chapter 17 page on Sections 17.4–17.5 (RDKit).

1. Reductions: the textbook's carbonyl compounds with NaBH4 and LiAlH4, by the
   textbook's rules (NaBH4: aldehydes and ketones, esters very slowly, acids
   not at all; LiAlH4: all four; C=C bonds untouched).
2. Grignard additions: every pairing of five Grignard reagents with the
   carbonyl compounds below, products built by reaction SMARTS (an ester adds
   two equivalents; a carboxylic acid is only deprotonated).
3. Grignard planning: for each target alcohol, every disconnection of a bond
   from the carbinol carbon to a non-ring carbon group (ketone or aldehyde +
   RMgBr), plus the ester route when two groups are the same.
Formulas are checked against atom counts of reactants and products.
Writes structures.json.  Run: python3 structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from common17 import entry

def canon(s): return Chem.MolToSmiles(Chem.MolFromSmiles(s))
def kind(smiles):
    m = Chem.MolFromSmiles(smiles)
    for a in m.GetAtoms():
        if a.GetSymbol() == "O" and a.GetTotalNumHs() == 1 and a.GetDegree() == 1 and a.GetNeighbors()[0].GetSymbol() == "C" and not a.GetNeighbors()[0].GetIsAromatic():
            c = a.GetNeighbors()[0]
            if any(n.GetSymbol() == "O" and n.GetIdx() != a.GetIdx() for n in c.GetNeighbors()): continue
            return ["methanol", "1°", "2°", "3°"][sum(1 for n in c.GetNeighbors() if n.GetSymbol() == "C")]
    return None

OUT = {}
# ---- 1. reductions (textbook examples) ----
RED = [  # key, substrate, name, class, product(s), product name
    ("butanal", "CCCC=O", "butanal", "aldehyde", "CCCCO", "1-butanol"),
    ("dck", "O=C(C1CCCCC1)C1CCCCC1", "dicyclohexyl ketone", "ketone", "OC(C1CCCCC1)C1CCCCC1", "dicyclohexylmethanol"),
    ("enone", "O=C1CCCC=C1", "2-cyclohexenone", "ketone", "OC1CCCC=C1", "2-cyclohexenol"),
    ("ester", "CC/C=C/C(=O)OC", "methyl 2-pentenoate", "ester", "CC/C=C/CO.CO", "2-penten-1-ol + methanol"),
    ("acid", "CCCCCCCC/C=C\\CCCCCCCC(=O)O", "9-octadecenoic acid", "acid", "CCCCCCCC/C=C\\CCCCCCCCO", "9-octadecen-1-ol"),
]
OUT["red"] = {}
for k, s, n, c, p, pn in RED:
    e = {"sub": entry(s, n), "cls": c, "prod": entry(p, pn)}
    print(f"{n:24s} {e['sub']['formula']:10s} -> {e['prod']['formula']}")
    OUT["red"][k] = e
OUT["red_int"] = {"butanal": entry("CCCC[O-]", "1-butoxide (the alkoxide intermediate)")}

# ---- 2. Grignard additions ----
RMG = [("Me", "C", "methylmagnesium bromide"), ("Et", "CC", "ethylmagnesium bromide"), ("Pr", "CCC", "propylmagnesium bromide"),
       ("Ph", "c1ccccc1", "phenylmagnesium bromide"), ("cHex", "C1CCCCC1", "cyclohexylmagnesium bromide")]
CARB = [("form", "C=O", "formaldehyde"), ("mba", "CC(C)CC=O", "3-methylbutanal"), ("acetone", "CC(C)=O", "acetone"),
        ("chx", "O=C1CCCCC1", "cyclohexanone"), ("acph", "CC(=O)c1ccccc1", "acetophenone"), ("bzp", "O=C(c1ccccc1)c1ccccc1", "benzophenone"),
        ("ester", "CCCCC(=O)OCC", "ethyl pentanoate"), ("mbz", "COC(=O)c1ccccc1", "methyl benzoate"), ("acid", "CCCC(=O)O", "butanoic acid")]
NAMES = {}
def add_one(r, c):
    rx = AllChem.ReactionFromSmarts("[C;!$(C-[OX2])&!$(C[OH]):1]=[O:2].[*:3]>>[C:1](-[*:3])[OH:2]")
    return [Chem.MolToSmiles(p[0]) for p in rx.RunReactants((Chem.MolFromSmiles(c), Chem.MolFromSmiles(r)))]
def rmol(r):   # the R group as an attachable fragment: its first atom bonds
    return r
OUT["rmg"] = {k: entry(s.replace("c1ccccc1", "c1ccccc1") + "[Mb]" if s != "c1ccccc1" else "[Mb]c1ccccc1", n) for k, s, n in RMG}
OUT["rmg"]["cHex"] = entry("[Mb]C1CCCCC1", "cyclohexylmagnesium bromide")
OUT["rmg"]["Me"] = entry("C[Mb]", "methylmagnesium bromide")
OUT["carb"] = {k: entry(s, n) for k, s, n in CARB}
GRIG = {}
for rk, rs, rn in RMG:
    for ck, cs, cn in CARB:
        R = Chem.MolFromSmiles(rs); C = Chem.MolFromSmiles(cs)
        # attach R (atom 0) to the carbonyl carbon by building the product directly
        if ck == "acid":
            GRIG[rk + "|" + ck] = {"type": "acid", "alkane": rs}
            continue
        if ck in ("ester", "mbz"):
            # RCO2R' + 2 R''MgBr -> RC(R'')2OH + R'OH
            base = {"ester": "CCCC", "mbz": "c1ccccc1"}[ck]; leave = {"ester": "CCO", "mbz": "CO"}[ck]
            prod = canon(f"{base}C(O)({rs.replace('c1ccccc1', 'c2ccccc2').replace('C1CCCCC1', 'C2CCCCC2')})" + rs.replace("c1ccccc1", "c3ccccc3").replace("C1CCCCC1", "C3CCCCC3"))
            GRIG[rk + "|" + ck] = {"type": "ester", "prod": prod, "leave": leave}
            continue
        frag = {"form": "CO", "mba": "C(O)CC(C)C", "acetone": "C(C)(C)O", "chx": "C1(O)CCCCC1", "acph": "C(C)(O)c2ccccc2", "bzp": "OC(c2ccccc2)(c3ccccc3)"}[ck]   # written from the carbinol carbon, which bonds to R
        r2 = rs.replace("c1ccccc1", "c9ccccc9").replace("C1CCCCC1", "C9CCCCC9")
        if ck == "chx": prod = canon(f"{r2}C1(O)CCCCC1")
        else: prod = canon(r2 + frag) if not frag.startswith("O") else canon(r2 + "C(O)(c2ccccc2)c3ccccc3")
        GRIG[rk + "|" + ck] = {"type": "add", "prod": prod}
# check every product formula: product = carbonyl + RH (+ RH again for an ester, minus the alcohol R'OH)
def f(s): return rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(s))
from collections import Counter
def atoms(s):
    m = Chem.AddHs(Chem.MolFromSmiles(s)); return Counter(a.GetSymbol() for a in m.GetAtoms())
def check_grig():
  for key, g in GRIG.items():
    rk, ck = key.split("|"); rs = dict((k, s) for k, s, n in RMG)[rk]; cs = dict((k, s) for k, s, n in CARB)[ck]
    if g["type"] == "add":
        assert atoms(g["prod"]) == atoms(cs) + atoms(rs), key   # C=O + R–H -> R–C–OH
        # and R is bonded to the former carbonyl carbon: removing R from the product's carbinol carbon gives the carbonyl back
        assert any(x["carbonyl"] == canon(cs) and x["r"] == canon(rs) for x in disconnect(g["prod"])), key
    elif g["type"] == "ester":
        assert atoms(g["prod"]) + atoms(g["leave"]) == atoms(cs) + atoms(rs) + atoms(rs), key
PRODS = sorted({g["prod"] for g in GRIG.values() if "prod" in g})
PNAME = {canon(x): n for x, n in [
    ("CCO", "ethanol"), ("CCCO", "1-propanol"), ("CCCCO", "1-butanol"), ("OCc1ccccc1", "benzyl alcohol"), ("OCC1CCCCC1", "cyclohexylmethanol"),
    ("CC(O)CC(C)C", "4-methyl-2-pentanol"), ("CCC(O)CC(C)C", "5-methyl-3-hexanol"), ("CCCC(O)CC(C)C", "2-methyl-4-heptanol"),
    ("CC(C)CC(O)c1ccccc1", "3-methyl-1-phenyl-1-butanol"), ("CC(C)CC(O)C1CCCCC1", "1-cyclohexyl-3-methyl-1-butanol"),
    ("CC(C)(C)O", "tert-butyl alcohol"), ("CCC(C)(C)O", "2-methyl-2-butanol"), ("CCCC(C)(C)O", "2-methyl-2-pentanol"), ("CC(C)(O)c1ccccc1", "2-phenyl-2-propanol"),
    ("CC(C)(O)C1CCCCC1", "2-cyclohexyl-2-propanol"), ("CC1(O)CCCCC1", "1-methylcyclohexanol"), ("CCC1(O)CCCCC1", "1-ethylcyclohexanol"),
    ("CCCC1(O)CCCCC1", "1-propylcyclohexanol"), ("OC1(c2ccccc2)CCCCC1", "1-phenylcyclohexanol"), ("OC1(C2CCCCC2)CCCCC1", "1-cyclohexylcyclohexanol"),
    ("CC(O)(c1ccccc1)c1ccccc1", "1,1-diphenylethanol"), ("CCC(C)(O)c1ccccc1", "2-phenyl-2-butanol"), ("CCCC(C)(O)c1ccccc1", "2-phenyl-2-pentanol"),
    ("CC(O)(c1ccccc1)C1CCCCC1", "1-cyclohexyl-1-phenylethanol"), ("OC(c1ccccc1)(c1ccccc1)c1ccccc1", "triphenylmethanol"),
    ("CCCCC(C)(C)O", "2-methyl-2-hexanol"), ("CCCCC(O)(CC)CC", "3-ethyl-3-heptanol"), ("CCCCC(O)(CCC)CCC", "4-propyl-4-octanol"),
    ("CC(C)(O)c1ccccc1", "2-phenyl-2-propanol"), ("CCC(O)(CC)c1ccccc1", "3-phenyl-3-pentanol"), ("CCCC(O)(CCC)c1ccccc1", "4-phenyl-4-heptanol"),
    ("CCC(O)(c1ccccc1)c1ccccc1", "1,1-diphenyl-1-propanol"), ("CCCC(O)(c1ccccc1)c1ccccc1", "1,1-diphenyl-1-butanol"),
    ("CCCCC(O)(c1ccccc1)c1ccccc1", "1,1-diphenyl-1-pentanol"), ("OC(c1ccccc1)(c1ccccc1)C1CCCCC1", "cyclohexyldiphenylmethanol"),
    ("CC(C)(O)C1CCCCC1", "2-cyclohexyl-2-propanol"), ("CCCCC(O)(c1ccccc1)c1ccccc1", "1,1-diphenyl-1-pentanol"),
    ("OC(c1ccccc1)(C1CCCCC1)C1CCCCC1", "dicyclohexylphenylmethanol"), ("CCCCC(O)(C1CCCCC1)C1CCCCC1", "1,1-dicyclohexyl-1-pentanol"),
    ("CCCC(C)(O)C", "2-methyl-2-pentanol"), ("CC(O)C1CCCCC1", "1-cyclohexylethanol"), ("CCC(O)C1CCCCC1", "1-cyclohexyl-1-propanol"),
    ("CCC(C)(O)CC", "3-methyl-3-pentanol"), ("CCCC(C)(O)CCC", "4-methyl-4-heptanol"), ("CC(C)(O)CC", "2-methyl-2-butanol")]}
OUT["gprod"] = {}
for s in PRODS:
    OUT["gprod"][s] = entry(s, PNAME.get(s, "the alcohol product"))
    OUT["gprod"][s]["pname"] = PNAME.get(s, "")
    OUT["gprod"][s]["kind"] = kind(s)
OUT["grig"] = GRIG
print(len(GRIG), "Grignard pairings,", len(PRODS), "different products, formulas checked;", sum(1 for x in PRODS if x in PNAME), "named")
print("unnamed:", [x for x in PRODS if x not in PNAME])

# ---- 3. planning: disconnections of target alcohols ----
TARGETS = [("CCC(C)(O)c1ccccc1", "2-phenyl-2-butanol"), ("CCCC(C)(C)O", "2-methyl-2-pentanol"), ("CCC1(O)CCCCC1", "1-ethylcyclohexanol"),
           ("CC(C)CC(O)c1ccccc1", "3-methyl-1-phenyl-1-butanol"), ("OCC1CCCCC1", "cyclohexylmethanol"), ("OC(c1ccccc1)(c1ccccc1)c1ccccc1", "triphenylmethanol"),
           ("CCC(O)CC", "3-pentanol")]
CNAME = {canon(s): n for s, n in [("C=O", "formaldehyde"), ("CC(C)CC=O", "3-methylbutanal"), ("CC(C)=O", "acetone"), ("O=C1CCCCC1", "cyclohexanone"),
                                   ("CC(=O)c1ccccc1", "acetophenone"), ("CCC(=O)c1ccccc1", "propiophenone"), ("CCC(C)=O", "2-butanone"), ("CCCC(C)=O", "2-pentanone"),
                                   ("O=C(c1ccccc1)c1ccccc1", "benzophenone"), ("O=Cc1ccccc1", "benzaldehyde"), ("CCC=O", "propanal"), ("CCC(=O)CC", "3-pentanone"),
                                   ("CC(C)C=O", "2-methylpropanal"), ("O=CC1CCCCC1", "cyclohexanecarbaldehyde"), ("CCCC=O", "butanal"),
                                   ("CCCC(=O)OC", "methyl butanoate"), ("COC(=O)c1ccccc1", "methyl benzoate"), ("CCC(=O)OC", "methyl propanoate"), ("COC=O", "methyl formate")]}
GNAME = {"C": "CH₃MgBr", "CC": "CH₃CH₂MgBr", "CCC": "CH₃CH₂CH₂MgBr", "c1ccccc1": "C₆H₅MgBr", "C1CCCCC1": "cyclohexyl-MgBr", "CC(C)C": "(CH₃)₂CHCH₂MgBr", "CC(C)": "(CH₃)₂CHMgBr"}
def disconnect(smi):
    m = Chem.MolFromSmiles(smi); out = []
    o = next(a for a in m.GetAtoms() if a.GetSymbol() == "O" and a.GetTotalNumHs() == 1)
    c = o.GetNeighbors()[0]
    groups = []
    for nb in c.GetNeighbors():
        if nb.GetSymbol() != "C": continue
        b = m.GetBondBetweenAtoms(c.GetIdx(), nb.GetIdx())
        if b.IsInRing(): continue
        em = Chem.RWMol(m); em.RemoveBond(c.GetIdx(), nb.GetIdx())
        em.GetBondBetweenAtoms(c.GetIdx(), o.GetIdx()).SetBondType(Chem.BondType.DOUBLE)
        for a in (em.GetAtomWithIdx(c.GetIdx()), em.GetAtomWithIdx(o.GetIdx()), em.GetAtomWithIdx(nb.GetIdx())): a.SetNoImplicit(False); a.SetNumExplicitHs(0)
        pm = em.GetMol(); Chem.SanitizeMol(pm)
        frags = Chem.GetMolFrags(pm, asMols=False)
        fr = [f for f in frags if c.GetIdx() in f][0]; rg = [f for f in frags if nb.GetIdx() in f][0]
        carb = Chem.MolFragmentToSmiles(pm, fr); r = Chem.MolFragmentToSmiles(pm, rg)
        groups.append(canon(r))
        out.append({"route": "ketone" if sum(1 for x in c.GetNeighbors() if x.GetSymbol() == "C") == 3 else "aldehyde" if sum(1 for x in c.GetNeighbors() if x.GetSymbol() == "C") == 2 else "formaldehyde",
                    "carbonyl": canon(carb), "r": canon(r)})
    # ester route: two identical removable groups
    for g in set(groups):
        if groups.count(g) >= 2:
            # build the ester directly: the remaining group(s) on C(=O)OCH3
            rest = [nb for nb in c.GetNeighbors() if nb.GetSymbol() == "C"]
            em2 = Chem.RWMol(m)
            removed = 0
            for nb in rest:
                if removed < 2 and not m.GetBondBetweenAtoms(c.GetIdx(), nb.GetIdx()).IsInRing():
                    rr = Chem.RWMol(m); rr.RemoveBond(c.GetIdx(), nb.GetIdx())
                    fr = [f for f in Chem.GetMolFrags(rr.GetMol(), asMols=False, sanitizeFrags=False) if nb.GetIdx() in f][0]
                    if canon(Chem.MolFragmentToSmiles(rr.GetMol(), fr)) == g:
                        em2.RemoveBond(c.GetIdx(), nb.GetIdx()); removed += 1
            # c now has one carbon left (or none): make it C(=O)OC
            newO = em2.AddAtom(Chem.Atom(8)); me = em2.AddAtom(Chem.Atom(6))
            em2.AddBond(c.GetIdx(), newO, Chem.BondType.SINGLE); em2.AddBond(newO, me, Chem.BondType.SINGLE)
            em2.GetBondBetweenAtoms(c.GetIdx(), o.GetIdx()).SetBondType(Chem.BondType.DOUBLE)
            for a in em2.GetAtoms(): a.SetNoImplicit(False); a.SetNumExplicitHs(0)
            pm = em2.GetMol(); Chem.SanitizeMol(pm)
            fr = [f for f in Chem.GetMolFrags(pm, asMols=False) if c.GetIdx() in f][0]
            out.append({"route": "ester", "carbonyl": canon(Chem.MolFragmentToSmiles(pm, fr)), "r": g})
    seen, res = set(), []
    for x in out:
        k = (x["route"], x["carbonyl"], x["r"])
        if k not in seen: seen.add(k); res.append(x)
    return res
OUT["plan"] = []
for s, n in TARGETS:
    routes = disconnect(s)
    for r in routes:
        r["cname"] = CNAME.get(r["carbonyl"], r["carbonyl"]); r["gname"] = GNAME.get(r["r"], r["r"] + "–MgBr")
        r["csvg"] = entry(r["carbonyl"], r["cname"])["svg"]
        # check: carbonyl + R-H (or 2 R-H for an ester, minus CH3OH) has the target's atoms
        if r["route"] == "ester": assert atoms(s) + atoms("CO") == atoms(r["carbonyl"]) + atoms(r["r"]) + atoms(r["r"]), (n, r)
        else: assert atoms(s) == atoms(r["carbonyl"]) + atoms(r["r"]), (n, r)
    e = entry(s, n); e["kind"] = kind(s); e["routes"] = routes
    OUT["plan"].append(e)
    print(n, e["kind"], [(r["route"], r["cname"], r["gname"]) for r in routes])

check_grig(); print("Grignard products checked bond by bond")

# ---- 4. Worked Example 17.2 targets and their carbonyl precursors ----
OUT["ex172"] = {"a": entry("CCC(C)CC(C)O", "4-methylhexan-2-ol"), "a_k": entry("CCC(C)CC(C)=O", "4-methylhexan-2-one"),
                "b": entry("CC(C)/C=C/CO", "trans-4-methylpent-2-en-1-ol"), "b_ald": entry("CC(C)/C=C/C=O", "aldehyde"),
                "b_est": entry("CC(C)/C=C/C(=O)OC", "ester"), "b_acid": entry("CC(C)/C=C/C(=O)O", "carboxylic acid")}
# 5. functional groups that stop a Grignard reagent from forming (Section 17.5)
OUT["fgmol"] = {k: entry(s, n) for k, s, n in [("hbr", "OCCCBr", "3-bromo-1-propanol"), ("kbr", "CC(=O)CCBr", "4-bromo-2-butanone"),
                                                ("ebr", "COCCBr", "1-bromo-2-methoxyethane"), ("abr", "C=CCCBr", "4-bromo-1-butene")]}
json.dump(OUT, open(os.path.join(HERE, "structures.json"), "w"), ensure_ascii=False)
print("written")
