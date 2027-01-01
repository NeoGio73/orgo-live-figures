"""Chapter 25 molecules: key -> (SMILES from PubChem, name, which chair/conformer to start from).
Reducing ends of maltose and cellobiose set to beta, as in PubChem's lactose."""
SP = {
 "aGlc": ("C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O", "α-D-glucopyranose", "4C1"),
 "bGlc": ("C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O", "β-D-glucopyranose", "4C1"),
 "bGlc1C4": ("C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O", "β-D-glucopyranose, flipped chair (all axial)", "1C4"),
 "bMan": ("C([C@@H]1[C@H]([C@@H]([C@@H]([C@@H](O1)O)O)O)O)O", "β-D-mannopyranose", "4C1"),
 "bGal": ("C([C@@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O", "β-D-galactopyranose", "4C1"),
 "bFruP": ("C1[C@H]([C@H]([C@@H]([C@](O1)(CO)O)O)O)O", "β-D-fructopyranose", "chair"),
 "bFruF": ("C([C@@H]1[C@H]([C@@H]([C@](O1)(CO)O)O)O)O", "β-D-fructofuranose", "any"),
 "THPOMe_ax": ("COC1CCCCO1", "2-methoxytetrahydropyran, OCH3 axial", "ax"),
 "THPOMe_eq": ("COC1CCCCO1", "2-methoxytetrahydropyran, OCH3 equatorial", "eq"),
 "cyOMe_ax": ("COC1CCCCC1", "methoxycyclohexane, OCH3 axial", "ax"),
 "cyOMe_eq": ("COC1CCCCC1", "methoxycyclohexane, OCH3 equatorial", "eq"),
 "maltose": ("C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@@H]2[C@H](O[C@H]([C@@H]([C@H]2O)O)O)CO)O)O)O)O", "β-maltose", "4C1"),
 "cellobiose": ("C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O[C@@H]2[C@H](O[C@H]([C@@H]([C@H]2O)O)O)CO)O)O)O)O", "β-cellobiose", "4C1"),
 "lactose": ("C([C@@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)O[C@@H]2[C@H](O[C@H]([C@@H]([C@H]2O)O)O)CO)O)O)O)O", "β-lactose", "4C1"),
 "sucrose": ("C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CO)O)O)CO)O)O)O)O", "sucrose", "4C1"),
}
