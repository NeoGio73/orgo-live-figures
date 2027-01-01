"""Molecules computed for the Chapter 22 figure: key -> (SMILES, name, ESP surface wanted).

ACIDS: Table 22.1 (Section 22.5), one example per row: key -> (acid key, conjugate-base key, row name, pKa).
The textbook draws its examples as pictures; ethyl esters are used for the 3-keto ester and the 1,3-diester
(the esters of Section 22.7), S-methyl thioacetate, ethyl acetate and N,N-dimethylacetamide for their rows.
Ethane (pKa about 60) is from the start of Section 22.5. Keys shared with Chapters 19-21 (Me2CO, MeCHO, AcCl,
AcSMe, EtOAc, DMA, AcOH, AcOH_base, H2O) reuse those calculations, which used the same method.
ENOLS: Section 22.1 keto-enol pairs. Enol percentages from the textbook.
"""
SPECIES = {
    # Table 22.1 acids and their conjugate bases
    "acac":        ("CC(=O)CC(C)=O", "2,4-pentanedione", False),
    "acac_base":   ("CC(=O)[CH-]C(C)=O", "2,4-pentanedione enolate", False),
    "EAA":         ("CCOC(=O)CC(C)=O", "ethyl acetoacetate", False),
    "EAA_base":    ("CCOC(=O)[CH-]C(C)=O", "ethyl acetoacetate enolate", False),
    "DEM":         ("CCOC(=O)CC(=O)OCC", "diethyl malonate", False),
    "DEM_base":    ("CCOC(=O)[CH-]C(=O)OCC", "diethyl malonate enolate", False),
    "MeOH":        ("CO", "methanol", False),
    "MeOH_base":   ("C[O-]", "methoxide", False),
    "AcCl_base":   ("[CH2-]C(Cl)=O", "acetyl chloride enolate", False),
    "MeCHO_base":  ("[CH2-]C=O", "acetaldehyde enolate", False),
    "Me2CO_base":  ("[CH2-]C(C)=O", "acetone enolate", True),
    "AcSMe_base":  ("[CH2-]C(=O)SC", "S-methyl thioacetate enolate", False),
    "EtOAc_base":  ("[CH2-]C(=O)OCC", "ethyl acetate enolate", False),
    "MeCN":        ("CC#N", "acetonitrile", False),
    "MeCN_base":   ("[CH2-]C#N", "acetonitrile anion", False),
    "DMA_base":    ("[CH2-]C(=O)N(C)C", "N,N-dimethylacetamide enolate", False),
    "iPr2NH":      ("CC(C)NC(C)C", "diisopropylamine", False),
    "iPr2NH_base": ("CC(C)[N-]C(C)C", "diisopropylamide", False),
    "C2H6":        ("CC", "ethane", False),
    "C2H6_base":   ("[CH2-]C", "ethyl anion", False),
    # Section 22.1: enols
    "Me2CO_enol":  ("C=C(C)O", "propen-2-ol (acetone enol)", False),
    "chx":         ("O=C1CCCCC1", "cyclohexanone", False),
    "chx_enol":    ("OC1=CCCCC1", "1-cyclohexenol", False),
    "acac_enol":   ("C/C(O)=C/C(C)=O", "(Z)-4-hydroxy-3-penten-2-one (2,4-pentanedione enol)", False),
    "EtOAc_enol":  ("C=C(O)OCC", "1-ethoxyethenol (ethyl acetate enol)", False),
    # Section 22.2: an enol beside an alkene
    "MeCHO_enol":  ("C=CO", "ethenol (vinyl alcohol)", True),
    "propene":     ("C=CC", "propene", True),
}
ACIDS = {  # key: (acid, base, Table 22.1 row, pKa)
    "acac": ("acac", "acac_base", "1,3-diketone", 9), "EAA": ("EAA", "EAA_base", "3-keto ester", 11),
    "DEM": ("DEM", "DEM_base", "1,3-diester", 13), "MeOH": ("MeOH", "MeOH_base", "alcohol", 16),
    "AcCl": ("AcCl", "AcCl_base", "acid chloride", 16), "MeCHO": ("MeCHO", "MeCHO_base", "aldehyde", 17),
    "Me2CO": ("Me2CO", "Me2CO_base", "ketone", 19), "AcSMe": ("AcSMe", "AcSMe_base", "thioester", 21),
    "EtOAc": ("EtOAc", "EtOAc_base", "ester", 25), "MeCN": ("MeCN", "MeCN_base", "nitrile", 25),
    "DMA": ("DMA", "DMA_base", "N,N-dialkylamide", 30), "iPr2NH": ("iPr2NH", "iPr2NH_base", "dialkylamine", 36),
    "AcOH": ("AcOH", "AcOH_base", "carboxylic acid", 5), "C2H6": ("C2H6", "C2H6_base", "alkane (ethane)", 60)}
ENOLS = {  # keto key: (enol key, name, textbook % enol)
    "Me2CO": ("Me2CO_enol", "acetone", 0.0000001), "chx": ("chx_enol", "cyclohexanone", 0.0001),
    "acac": ("acac_enol", "2,4-pentanedione", 76.0), "EtOAc": ("EtOAc_enol", "ethyl acetate", None)}
