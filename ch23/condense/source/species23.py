"""Molecules computed for the Chapter 23 figure: key -> (SMILES, name, ESP surface wanted).

Keys shared with Chapters 19-22 (MeCHO, Me2CO, chx, H2O, EtOAc, EAA, EAA_base, EtOH, EtOH_base,
MeCHO_enol, propene) reuse those calculations, which used the same method. The phenylacetaldehyde
aldol has two stereocenters; one diastereomer, (2S*,3S*), is computed.
"""
SPECIES = {
    # Section 23.1 and 23.3: aldol addition and dehydration
    "PhAcH":     ("O=CCc1ccccc1", "phenylacetaldehyde", False),
    "PhAcH_ald": ("O=C[C@@H](c1ccccc1)[C@@H](O)Cc1ccccc1", "3-hydroxy-2,4-diphenylbutanal", False),
    "MeCHO_ald": ("CC(O)CC=O", "3-hydroxybutanal (aldol)", False),
    "crotonal":  ("C/C=C/C=O", "(E)-2-butenal", False),
    "Me2CO_ald": ("CC(=O)CC(C)(C)O", "4-hydroxy-4-methyl-2-pentanone", False),
    "mesityl":   ("CC(=O)C=C(C)C", "4-methyl-3-penten-2-one", False),
    "chx_ald":   ("O=C1CCCCC1C1(O)CCCCC1", "2-(1-hydroxycyclohexyl)cyclohexanone", False),
    "chx_enone": ("O=C1CCCCC1=C1CCCCC1", "cyclohexylidenecyclohexanone", False),
    # Section 23.6, Figure 23.4: intramolecular aldol, ring size
    "hexd":      ("CC(=O)CCC(C)=O", "2,5-hexanedione", False),
    "mcpone":    ("CC1=CC(=O)CC1", "3-methyl-2-cyclopentenone", False),
    "cpe":       ("CC(=O)C1=C(C)C1", "1-(2-methylcycloprop-1-en-1-yl)ethanone", False),   # the ring C=C conjugated with the C=O (review, Dec 2026)
    "heptd":     ("CC(=O)CCCC(C)=O", "2,6-heptanedione", False),
    "mchone":    ("CC1=CC(=O)CCC1", "3-methyl-2-cyclohexenone", False),
    "cbe":       ("CC(=O)C1=C(C)CC1", "1-(2-methylcyclobutenyl)ethanone", False),
    # Sections 23.10 and 23.11: a Michael acceptor and an enamine donor
    "MVK":       ("C=CC(C)=O", "3-buten-2-one", True),
    "enamine":   ("C=CN(C)C", "N,N-dimethylaminoethylene", True),
}
