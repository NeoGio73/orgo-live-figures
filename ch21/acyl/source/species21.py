"""Molecules computed for the Chapter 21 figure: key -> (SMILES, name, ESP surface wanted, optimize in water, harmonic frequencies wanted).

The acetyl derivatives of Section 21.2 (same acyl group, so only the -Y group changes), the
tetrahedral adducts formed by adding water across their C=O bonds, and the compounds of the
book's carbonyl IR table (Section 21.10). The acyl phosphate is an anion, so it is optimized
in water (IEF-PCM) and kept off the shared potential scale.
"""
SPECIES = {
    # Section 21.2: the reactivity series, as acetyl compounds
    "AcCl":   ("CC(Cl)=O", "acetyl chloride", True, False, True),
    "Ac2O":   ("CC(=O)OC(C)=O", "acetic anhydride", True, False, True),
    "AcSMe":  ("CC(=O)SC", "S-methyl thioacetate", True, False, False),
    "AcOMe":  ("CC(=O)OC", "methyl acetate", True, False, False),
    "AcNH2":  ("CC(N)=O", "acetamide", True, False, True),
    "AcOP":   ("CC(=O)OP(=O)([O-])OC", "acetyl methyl phosphate (anion)", False, True, False),
    "AcOH":   ("CC(=O)O", "acetic acid", True, False, True),
    # tetrahedral adducts: water added across C=O
    "AcCl_h":  ("CC(O)(O)Cl", "tetrahedral adduct of acetyl chloride", False, False, False),
    "Ac2O_h":  ("CC(O)(O)OC(C)=O", "tetrahedral adduct of acetic anhydride", False, False, False),
    "AcSMe_h": ("CC(O)(O)SC", "tetrahedral adduct of S-methyl thioacetate", False, False, False),
    "AcOMe_h": ("CC(O)(O)OC", "tetrahedral adduct of methyl acetate", False, False, False),
    "AcNH2_h": ("CC(N)(O)O", "tetrahedral adduct of acetamide", False, False, False),
    "AcOP_h":  ("CC(O)(O)OP(=O)([O-])OC", "tetrahedral adduct of acetyl methyl phosphate", False, True, False),
    "AcOH_h":  ("CC(O)(O)O", "tetrahedral adduct of acetic acid", False, False, False),
    # Section 21.10 IR table (and the aldehyde/ketone rows)
    "PhCOCl":  ("O=C(Cl)c1ccccc1", "benzoyl chloride", False, False, True),
    "EtOAc":   ("CCOC(C)=O", "ethyl acetate", False, False, True),
    "PhCO2Et": ("CCOC(=O)c1ccccc1", "ethyl benzoate", False, False, True),
    "PhCONH2": ("NC(=O)c1ccccc1", "benzamide", False, False, True),
    "NMA":     ("CNC(C)=O", "N-methylacetamide", False, False, True),
    "DMA":     ("CN(C)C(C)=O", "N,N-dimethylacetamide", False, False, True),
    "MeCHO":   ("CC=O", "acetaldehyde", False, False, True),
    "Me2CO":   ("CC(C)=O", "acetone", True, False, True),
    "H2O":     ("O", "water", False, False, False),
    "Me2CO_h": ("CC(C)(O)O", "acetone hydrate", False, False, False),
}
# Book values (Section 21.10 IR table, cm^-1); the anhydride has two bands.
IR_BOOK = {"AcCl": [1810], "PhCOCl": [1770], "Ac2O": [1820, 1760], "EtOAc": [1735], "PhCO2Et": [1720],
           "AcNH2": [1690], "PhCONH2": [1675], "NMA": [1680], "DMA": [1650], "MeCHO": [1730],
           "Me2CO": [1715], "AcOH": [1710]}
