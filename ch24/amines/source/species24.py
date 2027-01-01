"""Molecules computed for the Chapter 24 figure: key -> (SMILES, name, ESP surface wanted).

Bases and their conjugate acids for Table 24.1 (ammonium-ion pKa) and Table 24.2 (p-substituted
anilines; p-bromo is left out because the 6-31+G* basis set in PySCF has no bromine), the pyrrole
and pyridine sigma complexes of Section 24.9 (H+ standing in for the electrophile), two pentenes for
the Hofmann elimination of Section 24.7, and, in PLANAR, the planar-nitrogen transition states for
pyramidal inversion (Section 24.2, Figure 24.2).
"""
SPECIES = {
    # Table 24.1
    "NH3": ("N", "ammonia", False), "NH4": ("[NH4+]", "ammonium ion", False),
    "MeNH2": ("CN", "methylamine", True), "MeNH3": ("C[NH3+]", "methylammonium ion", True),
    "EtNH2": ("CCN", "ethylamine", False), "EtNH3": ("CC[NH3+]", "ethylammonium ion", False),
    "Et2NH": ("CCNCC", "diethylamine", False), "Et2NH2": ("CC[NH2+]CC", "diethylammonium ion", False),
    "pyrrolidine": ("C1CCNC1", "pyrrolidine", False), "pyrrolidineH": ("C1CC[NH2+]C1", "pyrrolidinium ion", False),
    "Et3N": ("CCN(CC)CC", "triethylamine", False), "Et3NH": ("CC[NH+](CC)CC", "triethylammonium ion", False),
    "aniline": ("Nc1ccccc1", "aniline", True), "anilineH": ("[NH3+]c1ccccc1", "anilinium ion", True),
    "pyridine": ("c1ccncc1", "pyridine", True), "pyridineH": ("c1cc[nH+]cc1", "pyridinium ion", False),
    "pyrimidine": ("c1cncnc1", "pyrimidine", True), "pyrimidineH": ("c1cnc[nH+]c1", "pyrimidinium ion", False),
    "pyrrole": ("c1cc[nH]c1", "pyrrole", True),
    "pyrroleC2H": ("C1C=CC=[NH+]1", "pyrrole protonated at C2", False),
    "pyrroleC3H": ("C1C=[NH+]C=C1", "pyrrole protonated at C3", False),
    "pyrroleNH": ("C1=CC=C[NH2+]1", "pyrrole protonated at N", False),
    "imidazole": ("c1c[nH]cn1", "imidazole", True), "imidazoleH": ("c1c[nH]c[nH+]1", "imidazolium ion", False),
    # Section 24.2 and 24.3 maps
    "NMe3": ("CN(C)C", "trimethylamine", True),
    "AcNH2": ("CC(N)=O", "acetamide", True),
    # Table 24.2: p-Y-anilines and their anilinium ions
    "pNH2": ("Nc1ccc(N)cc1", "p-phenylenediamine", False), "pNH2H": ("Nc1ccc([NH3+])cc1", "4-aminoanilinium ion", False),
    "pOMe": ("COc1ccc(N)cc1", "p-methoxyaniline", False), "pOMeH": ("COc1ccc([NH3+])cc1", "4-methoxyanilinium ion", False),
    "pMe": ("Cc1ccc(N)cc1", "p-methylaniline", False), "pMeH": ("Cc1ccc([NH3+])cc1", "4-methylanilinium ion", False),
    "pCl": ("Clc1ccc(N)cc1", "p-chloroaniline", False), "pClH": ("Clc1ccc([NH3+])cc1", "4-chloroanilinium ion", False),
    "pCN": ("N#Cc1ccc(N)cc1", "p-aminobenzonitrile", False), "pCNH": ("N#Cc1ccc([NH3+])cc1", "4-cyanoanilinium ion", False),
    "pNO2": ("Nc1ccc(cc1)[N+](=O)[O-]", "p-nitroaniline", False), "pNO2H": ("[NH3+]c1ccc(cc1)[N+](=O)[O-]", "4-nitroanilinium ion", False),
    # Section 24.9: pyridine sigma complexes (H+ added at C2, C3 or C4; nitrogen not protonated)
    "pyC2": ("[CH+]1C=CC=NC1", "pyridine + H+ at C2", False),
    "pyC3": ("[CH+]1CC=CC=N1", "pyridine + H+ at C3", False),
    "pyC4": ("[CH+]1C=NC=CC1", "pyridine + H+ at C4", False),
    # Section 24.7: Hofmann vs Zaitsev alkenes
    "1-pentene": ("C=CCCC", "1-pentene", False), "E2-pentene": ("C/C=C/CC", "(E)-2-pentene", False),
}
# planar-nitrogen transition states for inversion: key -> (minimum's key, SMILES); the nitrogen and its three
# neighbors are held in one plane (dihedral constraint), which for these amines is the inversion transition state
PLANAR = {"NH3_pl": "NH3", "MeNH2_pl": "MeNH2", "NMe3_pl": "NMe3", "aniline_pl": "aniline"}
