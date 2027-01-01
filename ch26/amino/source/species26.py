"""Molecules computed for the Chapter 26 figure: key -> (SMILES, name, ESP surface wanted, options).

options: "water" optimizes the geometry in water (IEF-PCM) instead of the gas phase, which the glycine
zwitterion needs (it is not a minimum in the gas phase); "dihedral" = (i, j, k, l, degrees) holds that
dihedral (RDKit heavy-atom indices of the SMILES) fixed during the optimization.

Section 26.1: glycine, neutral and zwitterion, in water and the gas phase.
Section 26.1 (histidine): 4-methylimidazole, the side chain of histidine, and its two possible cations.
Section 26.4: N-methylacetamide (the peptide bond) trans, cis and twisted 90 degrees; methylamine for an
ordinary C-N single bond.
Section 26.11: S-methyl thioacetate (a model of acetyl CoA) and methyl acetate, and their enolates.
"""
NMA = "CC(=O)NC"   # 0 C(acyl methyl), 1 C, 2 O, 3 N, 4 C(N-methyl)
SPECIES = {
    # glycine
    "gly_n_w": ("NCC(=O)O", "glycine, neutral form", True, {"water": True}),
    "gly_zw_w": ("[NH3+]CC(=O)[O-]", "glycine zwitterion", True, {"water": True}),
    "gly_n_g": ("NCC(=O)O", "glycine, neutral form (gas phase)", False, {}),
    "gly_zw_g": ("[NH3+]CC(=O)[O-]", "glycine zwitterion, optimized in the gas phase", False, {}),
    # histidine's side chain
    "mim": ("Cc1c[nH]cn1", "4-methylimidazole (histidine's side chain)", True, {}),
    "mimH": ("Cc1c[nH]c[nH+]1", "protonated on the pyridine-like N", True, {}),
    "mimH_bad": ("CC1=C[NH2+]C=N1", "protonated on the pyrrole-like N", True, {}),
    # the peptide bond
    "nma_trans": (NMA, "N-methylacetamide, trans", True, {"dihedral": (0, 1, 3, 4, 180.0)}),
    "nma_cis": (NMA, "N-methylacetamide, cis", False, {"dihedral": (0, 1, 3, 4, 0.0)}),
    "nma_twist": (NMA, "N-methylacetamide, twisted 90°", True, {"dihedral": (0, 1, 3, 4, 90.0)}),
    "MeNH2": ("CN", "methylamine", False, {}),
    # acetyl CoA model
    "thio": ("CSC(C)=O", "S-methyl thioacetate", True, {"water": True}),
    "thio_en": ("CSC(=C)[O-]", "its enolate", True, {"water": True}),
    "ester": ("COC(C)=O", "methyl acetate", True, {"water": True}),
    "ester_en": ("COC(=C)[O-]", "its enolate", True, {"water": True}),
}
