"""Species for the Chapter 15 aromaticity page (RDKit 2026.03.6).

Each species is written as a Kekulé SMILES whose atoms run around the ring in
order (atom i is bonded to atom i + 1). From that SMILES the script reads:
  - the ring atoms, their elements, hydrogens, charges and unpaired electrons;
  - which ring bonds are double (bond i joins ring atoms i and i + 1);
  - each atom's π-electron contribution, counted from bonding alone:
      in a ring C=X double bond ........................ 1
      carbanion (C with a − charge, no double bond) ...... 2 (lone pair in p)
      carbocation (C with a + charge, no double bond) .... 0 (empty p)
      carbon radical ..................................... 1
      N, O or S with no double bond ...................... 2 (one lone pair in p)
      sp3 CH2 ............................................ none: ring not conjugated
  - where each heteroatom's lone pairs sit (in the p orbital or in the ring plane).
It then checks the count against the hand-entered value from the textbook,
checks the verdict against the Hückel rule (and, for every species called
aromatic, that RDKit's own aromaticity model agrees), and writes structures.json
for the page, which draws the rings itself.
Run: python3 structures.py
"""
import json
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

# key, name, Kekulé SMILES in ring order, π electrons (textbook), verdict, planar?, note
SPECIES = [
    ("cyclobutadiene", "cyclobutadiene", "C1=CC=C1", 4, "antiaromatic", True,
     "Planar with 4 π electrons (4n, n = 1): antiaromatic. It dimerizes even at −78 °C."),
    ("benzene", "benzene", "C1=CC=CC=C1", 6, "aromatic", True,
     "6 π electrons (4n + 2, n = 1) in a planar, fully conjugated ring."),
    ("cot", "cyclooctatetraene", "C1=CC=CC=CC=C1", 8, "nonaromatic", False,
     "8 π electrons would be antiaromatic, but the molecule is tub-shaped: its p orbitals don't line up around the ring, so it acts like an ordinary polyene."),
    ("cot2", "cyclooctatetraene dianion", "[CH-]1C=CC=C[CH-]C=C1", 10, "aromatic", True,
     "10 π electrons (n = 2): aromatic and planar. Cyclooctatetraene takes up two electrons from potassium easily (Problem 15-7)."),
    ("cpd", "1,3-cyclopentadiene", "C1C=CC=C1", 4, "nonaromatic", True,
     "The CH₂ carbon is sp³ and has no p orbital, so the ring isn't fully conjugated."),
    ("cpanion", "cyclopentadienyl anion", "[CH-]1C=CC=C1", 6, "aromatic", True,
     "6 π electrons in 5 p orbitals: aromatic. This is why cyclopentadiene (pKa 16) is so acidic for a hydrocarbon."),
    ("cpcation", "cyclopentadienyl cation", "[CH+]1C=CC=C1", 4, "antiaromatic", True,
     "Only 4 π electrons (4n): highly reactive and difficult to prepare."),
    ("cpradical", "cyclopentadienyl radical", "[CH]1C=CC=C1", 5, "radical", True,
     "5 π electrons, an odd number, can't fill the orbitals: highly reactive."),
    ("cht", "1,3,5-cycloheptatriene", "C1C=CC=CC=C1", 6, "nonaromatic", True,
     "6 π electrons, but the CH₂ carbon is sp³ and breaks the ring of p orbitals."),
    ("tropylium", "cycloheptatrienyl cation", "[CH+]1C=CC=CC=C1", 6, "aromatic", True,
     "6 π electrons in 7 p orbitals: aromatic and extraordinarily stable."),
    ("chtradical", "cycloheptatrienyl radical", "[CH]1C=CC=CC=C1", 7, "radical", True,
     "7 π electrons, an odd number: reactive and difficult to prepare."),
    ("chtanion", "cycloheptatrienyl anion", "[CH-]1C=CC=CC=C1", 8, "notaromatic", True,
     "8 π electrons (4n): it would be antiaromatic if it were flat, so it isn't aromatic; the book calls it reactive and difficult to prepare."),
    ("pyridine", "pyridine", "N1=CC=CC=C1", 6, "aromatic", True,
     "N is in a double bond: it gives 1 π electron, and its lone pair lies in the ring plane."),
    ("pyrimidine", "pyrimidine", "N1=CN=CC=C1", 6, "aromatic", True,
     "Two pyridine-like N atoms, 1 π electron each. Parent ring of cytosine, thymine and uracil."),
    ("pyrrole", "pyrrole", "N1C=CC=C1", 6, "aromatic", True,
     "The N–H nitrogen gives its lone pair, 2 π electrons: 4 + 2 = 6."),
    ("imidazole", "imidazole", "N1C=NC=C1", 6, "aromatic", True,
     "One pyrrole-like N (2 π electrons) and one pyridine-like N (1 π electron). Part of histidine."),
    ("furan", "furan", "O1C=CC=C1", 6, "aromatic", True,
     "One O lone pair is in a p orbital (2 π electrons); the other lies in the ring plane."),
    ("thiophene", "thiophene", "S1C=CC=C1", 6, "aromatic", True,
     "One S lone pair is in a p orbital (2 π electrons); the other lies in the ring plane (Worked Example 15.1)."),
]
VALENCE_E = {"C": 4, "N": 5, "O": 6, "S": 6}


def ring_info(smi):
    m = Chem.MolFromSmiles(smi, sanitize=False)
    Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_SETAROMATICITY)
    n = m.GetNumAtoms()
    ring = m.GetRingInfo().AtomRings()
    assert len(ring) == 1 and sorted(ring[0]) == list(range(n)), smi
    for i in range(n):  # atoms run around the ring in order
        assert m.GetBondBetweenAtoms(i, (i + 1) % n) is not None, (smi, i)
    doubles = [i for i in range(n) if m.GetBondBetweenAtoms(i, (i + 1) % n).GetBondType() == Chem.BondType.DOUBLE]
    atoms, conj = [], True
    for a in m.GetAtoms():
        i, el, h, q, rad = a.GetIdx(), a.GetSymbol(), a.GetTotalNumHs(), a.GetFormalCharge(), a.GetNumRadicalElectrons()
        dbl = i in doubles or (i - 1) % n in doubles
        nonbond = VALENCE_E[el] - q - a.GetTotalValence()          # electrons not in bonds
        lp = (nonbond - rad) // 2                                  # lone pairs
        if dbl:
            pi, p_lp, plane_lp, kind = 1, 0, lp, "double"
        elif el == "C" and q == -1:
            pi, p_lp, plane_lp, kind = 2, 1, 0, "carbanion"
        elif el == "C" and q == 1:
            pi, p_lp, plane_lp, kind = 0, 0, 0, "carbocation"
        elif el == "C" and rad == 1:
            pi, p_lp, plane_lp, kind = 1, 0, 0, "radical"
        elif el in ("N", "O", "S"):
            pi, p_lp, plane_lp, kind = 2, 1, lp - 1, "lonepair"
        else:
            assert el == "C" and h == 2, smi
            pi, p_lp, plane_lp, kind, conj = None, 0, 0, "sp3", False
        atoms.append({"el": el, "h": h, "q": q, "rad": rad, "pi": pi, "plp": p_lp, "ilp": plane_lp, "kind": kind})
    return m, n, doubles, atoms, conj


out = {}
for key, name, smi, pi_book, verdict, planar, note in SPECIES:
    m, n, doubles, atoms, conj = ring_info(smi)
    total = sum(a["pi"] or 0 for a in atoms)
    assert total == pi_book, (key, total, pi_book)
    hueckel = total % 4 == 2
    if not conj:
        assert verdict == "nonaromatic", key
    elif not planar:
        assert verdict == "nonaromatic", key
    elif total % 2:
        assert verdict == "radical", key
    elif hueckel:
        assert verdict == "aromatic", key
    else:
        assert verdict in ("antiaromatic", "notaromatic"), key
    rd = Chem.MolFromSmiles(smi)  # RDKit's own aromaticity model
    rd_arom = all(at.GetIsAromatic() for at in rd.GetAtoms())
    if verdict == "aromatic":
        assert rd_arom, (key, "RDKit disagrees")
    out[key] = {"name": name, "n": n, "doubles": doubles, "atoms": atoms, "pi": total, "verdict": verdict,
                "planar": planar, "conj": conj, "note": note,
                "formula": rdMolDescriptors.CalcMolFormula(rd), "smiles": Chem.MolToSmiles(rd), "rdkitAromatic": rd_arom}
    print(f"{key:15s} {out[key]['formula']:10s} n={n} π={total:2d} {verdict:13s} RDKit aromatic={rd_arom}")

json.dump(out, open("structures.json", "w"), ensure_ascii=False, separators=(",", ":"))
print("wrote structures.json", len(out), "species")
