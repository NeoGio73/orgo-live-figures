"""The acids computed for the Chapter 20 figure: key -> (acid SMILES, carboxylate SMILES, name, pKa from Tables 20.3 and 20.4; ethanol from Section 20.2)."""
ACIDS = {  # key: (acid SMILES, carboxylate SMILES, name, pKa from Tables 20.3 and 20.4 (ethanol: 16))
    "HCOOH": ("OC=O", "[O-]C=O", "formic acid", 3.75),
    "AcOH": ("CC(=O)O", "CC(=O)[O-]", "acetic acid", 4.76),
    "EtCOOH": ("CCC(=O)O", "CCC(=O)[O-]", "propanoic acid", 4.87),
    "TFA": ("OC(=O)C(F)(F)F", "[O-]C(=O)C(F)(F)F", "trifluoroacetic acid", 0.23),
    "glyc": ("OCC(=O)O", "OCC(=O)[O-]", "glycolic acid", 3.84),
    "acryl": ("C=CC(=O)O", "C=CC(=O)[O-]", "acrylic acid", 4.25),
    "EtOH": ("CCO", "CC[O-]", "ethanol", 16.0),
    "PhCOOH": ("OC(=O)c1ccccc1", "[O-]C(=O)c1ccccc1", "benzoic acid", 4.19),
    "pNO2": ("OC(=O)c1ccc(cc1)[N+](=O)[O-]", "[O-]C(=O)c1ccc(cc1)[N+](=O)[O-]", "p-nitrobenzoic acid", 3.41),
    "pCN": ("OC(=O)c1ccc(C#N)cc1", "[O-]C(=O)c1ccc(C#N)cc1", "p-cyanobenzoic acid", 3.55),
    "pCl": ("OC(=O)c1ccc(Cl)cc1", "[O-]C(=O)c1ccc(Cl)cc1", "p-chlorobenzoic acid", 4.0),
    "pMe": ("OC(=O)c1ccc(C)cc1", "[O-]C(=O)c1ccc(C)cc1", "p-methylbenzoic acid", 4.34),
    "pOMe": ("OC(=O)c1ccc(OC)cc1", "[O-]C(=O)c1ccc(OC)cc1", "p-methoxybenzoic acid", 4.46),
}
