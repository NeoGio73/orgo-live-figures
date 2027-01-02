# Organic Chemistry Live Figures

Interactive 3D figures for organic chemistry, built with three.js. Each one is a
companion to a specific figure in John McMurry, *Organic Chemistry: A Tenth
Edition* (OpenStax), which is free at
<https://openstax.org/details/books/organic-chemistry>.

The figures are computed, not drawn. Atom positions, orbital shapes, and other
surfaces come from quantum-chemical calculations, and the scripts that produced
them are kept beside each figure.

Maintained by John Picione, Daytona State College.

## Figures

| Chapter | Figure | Replaces | Open |
|---|---|---|---|
| 1 Structure and Bonding | Structure and bonding, computed: Table 1.2's bond lengths and bond strengths recalculated (CCSD(T)), the hybrid bond orbitals of methane, ethane, ethylene and acetylene, H₂ and ethylene bonding and antibonding MOs, and bond angles and charge maps of N, O, S and P compounds | Table 1.2 and Sections 1.6–1.11 | [ch01/bonding](ch01/bonding/) |
| 2 Polar Covalent Bonds; Acids and Bases | Polarity, resonance, acids and bases, computed: Table 2.1's dipole moments recalculated, charge maps of methanol, methyllithium and DMSO, resonance hybrids (acetate, carbonate, benzene, enolates), conjugate bases of organic acids, the BF₃–dimethyl ether complex, and hydrogen-bond and dispersion energies | Table 2.1; Figures 2.2, 2.4–2.6; Sections 2.3–2.12 | [ch02/polarity](ch02/polarity/) |
| 3 Organic Compounds: Alkanes and Their Stereochemistry | Alkanes and functional groups, computed: charge maps of the Table 3.1 families, surface areas of branched and straight-chain alkanes, and the rotation energy curves of ethane, propane and butane recomputed (MP2 and B3LYP-D3) with Table 3.5's interaction costs | Table 3.1; Sections 3.5–3.7; Table 3.5 | [ch03/alkanes](ch03/alkanes/) |
| 4 Organic Compounds: Cycloalkanes and Their Stereochemistry | Cycloalkanes, computed: cyclopropane's bent bonds as computed bond orbitals, the puckered shapes of small rings, the chair and the twist-boat, and norbornane and camphor; ring strain (Figure 4.4) and the axial–equatorial free energies of Table 4.1 and Section 4.8 recomputed at DLPNO-CCSD(T)/cc-pVTZ, with molecular mechanics beside them | Sections 4.3–4.9; Figure 4.4; Table 4.1 | [ch04/rings](ch04/rings/) |
| 5 Stereochemistry at Tetrahedral Centers | Chirality, computed: enantiomers of lactic acid and ibuprofen beside their mirror images, with the best possible superposition; enantiomers versus diastereomers of tartaric acid and threonine; and the umbrella inversion barriers of amines, phosphines and a sulfonium ion, turned into half-lives | Sections 5.1–5.2, 5.6–5.7, 5.10; Table 5.3 | [ch05/chirality](ch05/chirality/) |
| 6 An Overview of Organic Reactions | Organic reactions, computed: charge maps of nucleophiles and electrophiles; ΔH°, ΔS°, ΔG° and K for ethylene + HBr from first principles; the bond strengths of Table 6.3 recomputed (ωB97M-V and CCSD(T)); and a real energy diagram, with transition states, for the chlorination of methane | Sections 6.3, 6.6–6.10; Table 6.3 | [ch06/reactions](ch06/reactions/) |
| 7 Alkenes: Structure and Reactivity | Alkenes, computed: what it costs to turn ethylene's double bond (CASSCF and NEVPT2); the heats of hydrogenation of Table 7.2 recomputed; the gas-phase energy to make methyl, primary, secondary and tertiary carbocations; and charge maps of the four cations | Sections 7.4, 7.6, 7.9; Table 7.2 | [ch07/alkenes](ch07/alkenes/) |
| 8 Alkenes: Reactions and Synthesis | Alkene additions, computed: how evenly bromine bridges in bromonium ions; ethylene hydration versus temperature; hydroboration's two transition states for propene; the energy each addition to ethylene releases; dichlorocarbene beside the methyl cation; and the energy of one polymerization step | Sections 8.2–8.10 | [ch08/additions](ch08/additions/) |
| 9 Alkynes: An Introduction to Organic Synthesis | Alkynes, computed: acetylene's negative belt and a vinylic cation's charge map; the energy to make vinylic cations beside alkyl ones; alkyne hydrogenation in two steps; gas-phase acidity of methane, ethylene, ammonia and acetylene; and the alkyl, vinylic and acetylide anions | Sections 9.3, 9.5, 9.7; Table 9.1 | [ch09/alkynes](ch09/alkynes/) |
| 10 Organohalides | The carbon–halogen bond: CH₃F, CH₃Cl, CH₃Br, and CH₃I with charge maps, bond lengths to scale, and dipoles | The C–X polarity figure and Table 10.1 (Section 10.1) | [ch10/halomethanes](ch10/halomethanes/) |
| 10 Organohalides | The allyl radical: resonance forms, p orbitals, π orbitals, spin density | Figures 10.4 and 10.5 (Section 10.4) | [ch10/allyl-radical](ch10/allyl-radical/) |
| 10 Organohalides | From electrophile to nucleophile: CH₃I beside CH₃MgI on one charge-map scale | The methylmagnesium iodide charge map (Section 10.6) | [ch10/grignard-polarity](ch10/grignard-polarity/) |
| 11 Substitutions and Eliminations | S<sub>N</sub>2 and E2 paths, computed: hydroxide + bromomethane and ethoxide + 2-bromopropane frame by frame (backside attack and the umbrella flip; anti periplanar elimination), with coupled-cluster energy curves, from the author's Computed Mechanism Animations project | Figures 11.4, 11.5, 11.18 and 11.19 | [ch11/paths](ch11/paths/) |
| 11 Substitutions and Eliminations | Substitution and elimination, computed: charge at the S<sub>N</sub>2 transition state, S<sub>N</sub>2 barriers from methyl to tert-butyl and neopentyl, carbocation stability, Zaitsev alkene energies, the deuterium isotope effect from zero-point energies, and the chairs of menthyl and neomenthyl chlorides | Figures 11.5, 11.13, 11.20 and 11.21; Sections 11.3, 11.7 and 11.8 | [ch11/substitution](ch11/substitution/) |
| 12 Structure Determination | Molecular vibrations and IR spectra, computed: 16 small molecules with every vibration animated and a clickable computed spectrum, covering the functional groups of Table 12.1, ring strain in cyclic ketones, and conjugation, plus toluene and o-, m- and p-xylene for the aromatic substitution patterns of Section 15.7 (Figure 15.12) | New figure for Sections 12.6–12.8 | [ch12/ir-vibrations](ch12/ir-vibrations/) |
| 13 NMR Spectroscopy | The cyclohexane ring flip, computed: chair → half-chair transition state → twist-boat, with the energy along the path and the barrier (46 kJ/mol computed, 45 kJ/mol in the book) | New figure for Section 13.2 | [ch13/ring-flip](ch13/ring-flip/) |
| 14 Conjugated Compounds | Conjugated π systems, computed: the π orbitals of ethylene, 1,3-butadiene, 1,3,5-hexatriene and 1,3,5,7-octatetraene, with orbital energies, HOMO–LUMO gaps and TD-DFT UV wavelengths beside the textbook's | New figure for Sections 14.1 and 14.7–14.8 | [ch14/conjugated-pi](ch14/conjugated-pi/) |
| 14 Conjugated Compounds | Charge maps, computed: 1,3-butadiene and 1,4-pentadiene, the allylic carbocation, and ethylene, propenal and propenenitrile, each set on one color scale | Figures 14.4, 14.5 and 14.9 | [ch14/charge-maps](ch14/charge-maps/) |
| 14 Conjugated Compounds | Reaction paths, computed: 1,3-butadiene + ethylene through the Diels–Alder transition state (both new bonds 227 pm, ΔH‡ 98 kJ/mol), and the s-trans → s-cis rotation of butadiene, each with the energy along the path | Figure 14.8 and Section 14.5 | [ch14/diels-alder-ts](ch14/diels-alder-ts/) |
| 14 and 15 | UV spectra, computed: 1,3-butadiene, the polyene series, benzene (its symmetry-forbidden bands included) and β-carotene, from TD-DFT | Figures 14.13, 14.14 and 15.13 | [ch14/uv-spectra](ch14/uv-spectra/) |
| 15 Benzene and Aromaticity | Aromatic π orbitals, computed: benzene, pyridine (with its in-plane nitrogen lone pair), pyrrole, the cyclopentadienyl anion, the cycloheptatrienyl cation, cyclobutadiene (a rectangle, with alternating bonds) and naphthalene, with nodal planes, degenerate pairs and bond lengths | New figure for Sections 15.2–15.6 | [ch15/aromatic-pi](ch15/aromatic-pi/) |
| 15 Benzene and Aromaticity | Charge maps, computed: benzene; cyclobutadiene, benzene and cyclooctatetraene; the aromatic ions; pyridine and pyrimidine; pyrrole and imidazole; naphthalene | Figures 15.4 and 15.8–15.11 and the Section 15.3 maps | [ch15/charge-maps](ch15/charge-maps/) |
| 14 and 15 | Heats of hydrogenation, computed: cyclohexene, 1,3-cyclohexadiene and benzene, and the dienes of Table 14.1, beside the book's values | Figure 15.3 and Table 14.1 | [ch15/hydrogenation](ch15/hydrogenation/) |
| 16 Chemistry of Benzene | Arenium ions, computed: benzene and eight substituted benzenes from Table 16.2 (–CH₃, –OH, –Cl, –Br, –CHO, –CN, –COOH, –NO₂), each with its ortho, meta and para arenium ion, how much easier or harder each site takes H⁺ than benzene does, and charge maps; plus the four charge maps of Figure 16.13 on one scale | Figure 16.13 and the arenium-ion figures of Section 16.4 (Figures 16.14–16.17) | [ch16/directing-effects](ch16/directing-effects/) |
| 17 Alcohols and Phenols | Alcohols and phenols, computed: the energy to remove H⁺ from each acid of Table 17.1, in water and in the gas phase, plotted against the measured pKa (the alcohols' order turns around without solvent); the charge maps of methanol, methoxide, phenoxide and p-nitrophenoxide; and chlorotrimethylsilane beside tert-butyl chloride | Table 17.1, Figures 17.2 and 17.3, and Section 17.8 | [ch17/alcohols](ch17/alcohols/) |
| 18 Ethers and Epoxides; Thiols and Sulfides | Ethers, epoxides and sulfides, computed: dimethyl ether beside dimethyl sulfide (bond angles, charge maps), 2,2-dimethyloxirane before and after protonation in water (which C–O bond stretches), and the trimethylsulfonium ion | Sections 18.1, 18.5 and 18.7 | [ch18/ethers](ch18/ethers/) |
| 19 Aldehydes and Ketones | Aldehydes and ketones, computed: charge maps of formaldehyde, acetaldehyde, acetone and benzaldehyde with the potential over each carbonyl carbon, their hydration energies in water and the gas phase beside the textbook's equilibria, and propenal's α and β carbons | Sections 19.4, 19.5 and 19.13 | [ch19/carbonyls](ch19/carbonyls/) |
| 20 Carboxylic Acids and Nitriles | Carboxylic acids, computed: the acids of Tables 20.3 and 20.4 (and ethanol) in water and the gas phase against their measured pKa values, formic acid and formate's two equal C–O bonds, and ethoxide beside acetate | Sections 20.2 and 20.4 | [ch20/acids](ch20/acids/) |
| 21 Carboxylic Acid Derivatives | Carboxylic acid derivatives, computed: charge maps of acetamide, methyl acetate, S-methyl thioacetate, acetic anhydride and acetyl chloride with the potential over each carbonyl carbon, the energy of adding water across each C=O (an acyl phosphate included), and harmonic C=O stretches for every compound of the textbook's IR table | Section 21.2 maps and Table 21.3 | [ch21/acyl](ch21/acyl/) |
| 22 Carbonyl Alpha-Substitution Reactions | α Hydrogens, enols and enolates, computed: enol energies of acetone, cyclohexanone, ethyl acetate and 2,4-pentanedione beside the textbook's enol contents; ethenol beside propene (HOMO energy and its share on the CH₂ carbon); the deprotonation energy of one example of each row of Table 22.1 against its pKa; the acetone enolate's charge map | Sections 22.1, 22.2 and 22.6 and Table 22.1 | [ch22/alpha](ch22/alpha/) |
| 23 Carbonyl Condensation Reactions | Carbonyl condensations, computed: the aldol step and the dehydration for two aldehydes and two ketones beside the textbook's equilibrium yields; the two ring closures of Figure 23.4 for 2,5-hexanedione and 2,6-heptanedione; the Claisen condensation of ethyl acetate and the deprotonation that drives it; where 3-buten-2-one's LUMO sits; an enamine beside an enol and propene (HOMO energy and its share on the CH₂ carbon) | Sections 23.1, 23.3, 23.6, 23.7, 23.10 and 23.11 and Figure 23.4 | [ch23/condense](ch23/condense/) |
| 24 Amines and Heterocycles | Amines and heterocycles, computed: the pyramidal-inversion barrier of ammonia, methylamine, trimethylamine and aniline (planar-nitrogen transition states); the lone-pair potential of trimethylamine and methylamine against acetamide; the protonation energies of the Table 24.1 bases and the Table 24.2 anilines against their measured pKa values, in water and the gas phase; aniline against methylamine (Figure 24.5); potential maps of pyrrole, imidazole, pyridine and pyrimidine; the σ complexes of pyrrole and pyridine (Figure 24.8); 1-pentene against (E)-2-pentene for the Hofmann elimination | Sections 24.2–24.4, 24.7 and 24.9, Tables 24.1 and 24.2, Figures 24.2, 24.5 and 24.8 | [ch24/amines](ch24/amines/) |
| 25 Biomolecules: Carbohydrates | Carbohydrates, computed: α- and β-D-glucopyranose with charge maps; β-glucose in its all-equatorial chair against the flipped all-axial chair; the anomeric effect (axial against equatorial –OCH₃ in 2-methoxytetrahydropyran and methoxycyclohexane); the pyranose and furanose forms of fructose against the measured 68 : 22.4; glucose, mannose and galactose; maltose, cellobiose, lactose and sucrose in 3D | Figures 25.5 and 25.6; Sections 25.5, 25.7 and 25.8 | [ch25/sugars](ch25/sugars/) |
| 26 Biomolecules: Amino Acids, Peptides, and Proteins | Amino acids, peptides and proteins, computed: glycine as a neutral molecule and as a zwitterion, in water and in the gas phase, with charge maps; histidine's side chain and its two possible cations; the peptide bond in N-methylacetamide, flat, twisted 90° and cis; an α helix of ten alanines and a two-strand antiparallel β sheet, built and measured against the textbook; and why acetyl CoA is a thioester (enolization of a thioester against an ester) | Figures 26.6 and 26.7; Sections 26.1, 26.4, 26.9 and 26.11 | [ch26/amino](ch26/amino/) |
| 27 Biomolecules: Lipids | Lipids, computed: stearic, oleic, elaidic and linolenic acids in 3D (straight chains and cis kinks); a soap anion (laurate) and a detergent anion (dodecylbenzenesulfonate) with charge maps; IPP and DMAPP, the tertiary carbocation of IPP isomerase and DMAPP's allylic cation; cis- and trans-decalin against the measured difference; cholesterol and epicholesterol (equatorial against axial –OH) | Figures 27.2 and 27.10; Sections 27.1, 27.2, 27.5 and 27.6 | [ch27/lipids](ch27/lipids/) |
| 28 Biomolecules: Nucleic Acids | Nucleic acids, computed: the G·C and A·T Watson–Crick pairs (from the 1BNA crystal structure, B3LYP-D3 in ORCA) with hydrogen bonds, counterpoise-corrected pairing energies against CCSD(T) and measured values, and the charge maps of the bases' matching edges; the measured B-DNA double helix (1BNA) with rise, twist, width and grooves; the dimethyl phosphate anion as the backbone link; the trityl and DMT cations of DNA synthesis against measured pK<sub>R+</sub> values | Figures 28.3 and 28.4; Sections 28.1, 28.2 and 28.7 | [ch28/nucleic](ch28/nucleic/) |
| 29 The Organic Chemistry of Metabolic Pathways | Metabolism, computed: ATP's triphosphate (methyl triphosphate) with and without Mg²⁺, with charge maps; acetone against its N-methyliminium ion (why class I aldolase uses a Schiff base), with LUMO energies; the thiazolium ring of thiamin diphosphate and its ylide against 1,3-dimethylimidazolium, compared with measured pK<sub>a</sub> values; atorvastatin bound in HMG-CoA reductase, measured from the crystal structure 1HWK | Sections 29.1, 29.5 and 29.6; Chemistry Matters | [ch29/metabolism](ch29/metabolism/) |
| 30 Orbitals and Organic Chemistry: Pericyclic Reactions | Pericyclic reactions, computed: the π molecular orbitals of 1,3-butadiene and 1,3,5-hexatriene, whose end lobes decide conrotatory or disrotatory; computed transition states of the conrotatory openings of cyclobutene and cis-3,4-dimethylcyclobutene, the chair and boat Cope rearrangement and the Claisen rearrangement, with their IRC energy profiles | Sections 30.1–30.3, 30.8 | [ch30/pericyclic](ch30/pericyclic/) |
| 31 Synthetic Polymers | Polymers, computed: the carbocations of cationic polymerization (ethyl, isopropyl, tert-butyl) with charge maps and proton affinities against measured values; ethylene, methyl acrylate, acrylonitrile and super glue's methyl α-cyanoacrylate with LUMO energies and charge maps; isotactic, syndiotactic and atactic polypropylene chains in the planar zigzag, and the isotactic chain relaxed into a helix (GFN2-xTB) | Sections 31.1 and 31.2 | [ch31/polymers](ch31/polymers/) |

## Adapted section pages

These pages contain text adapted from the book, so they carry the book's
license (see "License" below).

Each page's slides and professor–student conversation can be read aloud. Pages
with recorded narration (Chapters 12 to 31 so far) play the recordings; the
others use the browser's built-in voice. The recordings are not covered by the
Creative Commons license (see "License"). They were made with Fish Audio
(model s2.1-pro). The professor and the slides use the Wise Professor voice,
and the student uses Luminous Expressive Female by Cheryl Gardner Coppe.

| Section | What it is | Open |
|---|---|---|
| 1.1–1.5 Atoms, Orbitals and the Covalent Bond | Electron configurations and Lewis structures step by step, a bonds-per-atom chart, a naming drill, computed orbitals, and new-every-time practice | [ch01/learn-1-1](ch01/learn-1-1/) |
| 1.6–1.9 Hybrid Orbitals: Methane, Ethane, Ethylene and Acetylene | The four hydrocarbons step by step, Table 1.2 as charts, computed bond orbitals and bond strengths, and new-every-time practice | [ch01/learn-1-6](ch01/learn-1-6/) |
| 1.10–1.12 Hybridization Beyond Carbon, Molecular Orbitals and Drawing Structures | N, O, P and S compounds and skeletal structures step by step, a skeletal naming drill, LD₅₀ values as a chart, computed bond angles, charge maps and molecular orbitals, and new-every-time practice | [ch01/learn-1-10](ch01/learn-1-10/) |
| 2.1–2.3 Polar Covalent Bonds, Dipole Moments and Formal Charges | Electronegativity and Table 2.1 as charts, polarity and formal charges step by step, computed charge maps and dipole moments, and new-every-time practice | [ch02/learn-2-1](ch02/learn-2-1/) |
| 2.4–2.6 Resonance | Resonance forms and the five rules step by step, the three-atom pattern for drawing forms, computed resonance hybrids, and new-every-time practice | [ch02/learn-2-4](ch02/learn-2-4/) |
| 2.7–2.12 Acids and Bases, and Noncovalent Interactions | Table 2.3 as a chart, acid–base reactions step by step, computed conjugate bases, a Lewis acid–base complex and hydrogen-bond energies, an alkaloid naming drill, and new-every-time practice | [ch02/learn-2-7](ch02/learn-2-7/) |
| 3.1 Functional Groups | The families of Table 3.1 step by step, a functional-group naming drill, computed charge maps, and new-every-time practice | [ch03/learn-3-1](ch03/learn-3-1/) |
| 3.2–3.5 Alkanes: Isomers, Alkyl Groups, Names and Properties | Isomers, alkyl groups and the five naming steps step by step, an alkane naming drill, isomer counts and boiling points as charts, computed surface areas, and new-every-time practice | [ch03/learn-3-2](ch03/learn-3-2/) |
| 3.6–3.7 Conformations of Alkanes | Newman projections step by step, Table 3.5 and octane numbers as charts, computed rotation curves and conformers, and new-every-time practice | [ch03/learn-3-6](ch03/learn-3-6/) |
| 4.1–4.3 Cycloalkanes: Names, Cis–Trans Isomers and Ring Strain | Naming and cis–trans isomers step by step, strain energies as a chart, and new-every-time practice | [ch04/learn-4-1](ch04/learn-4-1/) |
| 4.4–4.6 Conformations of Cycloalkanes and the Cyclohexane Chair | Small rings and chair drawings step by step, bond strengths as a chart, computed ring shapes and bent bonds, and new-every-time practice | [ch04/learn-4-4](ch04/learn-4-4/) |
| 4.7–4.9 Substituted Cyclohexanes and Polycyclic Molecules | Chair conformations step by step, Table 4.1 as a chart, a ring naming drill, computed polycyclic molecules, and new-every-time practice | [ch04/learn-4-7](ch04/learn-4-7/) |
| 5.1–5.4 Enantiomers, Chirality and Optical Activity | Chirality and optical activity step by step (with the specific-rotation worked example in full), Table 5.1 as a chart, computed mirror images, and new-every-time practice | [ch05/learn-5-1](ch05/learn-5-1/) |
| 5.5–5.7 R and S, Diastereomers and Meso Compounds | The sequence rules, diastereomers and meso compounds step by step, an R/S drill with every structure in both configurations, Table 5.3 as a chart, computed diastereomers, and new-every-time practice | [ch05/learn-5-5](ch05/learn-5-5/) |
| 5.8–5.12 Racemates, Chirality at N, P and S, Prochirality and Chiral Drugs | Resolution, isomers, prochirality and chiral drugs step by step, a stereoisomer naming drill, computed inversion barriers and ibuprofen enantiomers, and new-every-time practice | [ch05/learn-5-8](ch05/learn-5-8/) |
| 6.1–6.3 Kinds of Reactions, Mechanisms and Polar Reactions | The kinds of reactions, mechanisms and nucleophiles and electrophiles step by step, computed charge maps, and new-every-time practice | [ch06/learn-6-1](ch06/learn-6-1/) |
| 6.4–6.6 HBr Addition, Curved Arrows and Radical Reactions | HBr addition, the four curved-arrow rules and radical chain reactions step by step, a computed energy diagram, and new-every-time practice | [ch06/learn-6-4](ch06/learn-6-4/) |
| 6.7–6.11 Equilibria, Bond Strengths, Energy Diagrams and Biological Reactions | ΔG° = −RT ln K worked with full units, Table 6.3 and drug sources as charts, energy diagrams step by step, computed thermodynamics and bond strengths, and new-every-time practice | [ch06/learn-6-7](ch06/learn-6-7/) |
| 7.1–7.5 Alkenes: Industry, Unsaturation, Names and Stereochemistry | Cracking, degree of unsaturation, naming, cis–trans isomers and E,Z step by step, naming and E/Z drills, the computed twist of ethylene, and new-every-time practice | [ch07/learn-7-1](ch07/learn-7-1/) |
| 7.6–7.8 Alkene Stability, Electrophilic Addition and Markovnikov's Rule | Stability, electrophilic addition and Markovnikov's rule step by step, Table 7.2 as a chart, computed heats of hydrogenation, and new-every-time practice | [ch07/learn-7-6](ch07/learn-7-6/) |
| 7.9–7.11 Carbocations, the Hammond Postulate and Rearrangements | Carbocation stability, the Hammond postulate, hydride and alkyl shifts and bioprospecting step by step, computed carbocation energies and charge maps, and new-every-time practice | [ch07/learn-7-9](ch07/learn-7-9/) |
| 8.1–8.5 Preparing Alkenes, Halogenation, Halohydrins and Hydration | Eliminations, halogenation, halohydrins, oxymercuration and hydroboration step by step, computed bromonium ions, hydration equilibria and hydroboration transition states, and new-every-time practice | [ch08/learn-8-1](ch08/learn-8-1/) |
| 8.6–8.9 Hydrogenation, Epoxidation, Hydroxylation, Cleavage and Carbenes | Hydrogenation, epoxides and diols, ozonolysis and carbenes step by step, computed addition energies and carbene charge maps, and new-every-time practice | [ch08/learn-8-6](ch08/learn-8-6/) |
| 8.10–8.13 Polymers, Biological Radicals, Reaction Stereochemistry and Terpenes | Chain-growth polymers, prostaglandin radicals, the stereochemistry of additions and terpenes step by step, a computed polymerization energy, and new-every-time practice | [ch08/learn-8-10](ch08/learn-8-10/) |
| 9.1–9.4 Alkynes: Names, Preparation, Additions and Hydration | Naming, double elimination, HX and X₂ addition and hydration step by step, a naming drill, computed charge maps and vinylic-cation energies, and new-every-time practice | [ch09/learn-9-1](ch09/learn-9-1/) |
| 9.5–9.8 Reduction, Cleavage, Acidity and Alkylation of Alkynes | Lindlar and Li/NH₃ reductions, cleavage, acidity and alkylation step by step, Table 9.1 as a chart, computed hydrogenation steps, acidities and anion maps, and new-every-time practice | [ch09/learn-9-5](ch09/learn-9-5/) |
| 9.9 An Introduction to Organic Synthesis | Retrosynthesis and three worked syntheses step by step, the art of synthesis, and new-every-time practice | [ch09/learn-9-9](ch09/learn-9-9/) |
| 10.1–10.3 Alkyl Halides: Names, Radical Halogenation and Allylic Bromination | A naming drill, Table 10.1 and C–H bond strengths as charts, radical chlorination and NBS bromination step by step, a halogenation explorer, the computed halomethanes and allyl radical, and new-every-time practice | [ch10/learn-10-1](ch10/learn-10-1/) |
| 10.4 Stability of the Allyl Radical | The section as one page students can tailor: two reading styles (textbook or plain language), examples matched to an interest (sports, music, food, gaming, health and medicine, cars and racing), the allyl radical live figure in place, check-yourself questions, a step-through worked example, fill-in slides, a narrated professor–student conversation, a mind map, and a quiz | [ch10/learn-10-4](ch10/learn-10-4/) |
| 10.5–10.8 From Alcohols to Organometallics, Oxidation and Reduction | Alcohol conversions, Grignard and Gilman reagents, Suzuki–Miyaura coupling and oxidation levels step by step, a reaction explorer, natural organohalides, the computed methylmagnesium iodide, and new-every-time practice | [ch10/learn-10-5](ch10/learn-10-5/) |
| 11.1–11.3 Nucleophilic Substitution and the S<sub>N</sub>2 Reaction | Walden's discovery, Figure 11.4 step by step, the computed S<sub>N</sub>2 path, transition-state charge maps and steric barriers, Table 11.1, an S<sub>N</sub>2 explorer, a will-it-work planner, and new-every-time practice | [ch11/learn-11-sn2](ch11/learn-11-sn2/) |
| 11.4–11.6 The S<sub>N</sub>1 Reaction and Biological Substitutions | Figures 11.9 and 11.14 step by step, computed carbocation energies and charge maps, an S<sub>N</sub>1 explorer, an S<sub>N</sub>1-or-S<sub>N</sub>2 planner (Worked Example 11.3), and new-every-time practice | [ch11/learn-11-sn1](ch11/learn-11-sn1/) |
| 11.7–11.12 Elimination Reactions: Zaitsev's Rule, E2, E1 and E1cB | Figures 11.18 and 11.22 step by step, the computed E2 path, alkene energies, the isotope effect from computed frequencies, menthyl chloride chairs, an elimination explorer, a which-reaction planner, and new-every-time practice | [ch11/learn-11-elim](ch11/learn-11-elim/) |
| 12.1–12.4 Mass Spectrometry | The same format for the four mass spectrometry sections, with a magnetic-sector instrument students run (pick a compound, turn the magnet or scan, and watch the spectrum build), an exact-mass and isotope-pattern calculator computed from isotope masses and abundances, simplified spectra of the textbook's examples, two step-through worked examples, and new-every-time practice (fragment losses, carbons from M+1, exact-mass formulas, the nitrogen rule, Cl and Br patterns). Slides and conversation have recorded narration | [ch12/learn-12-ms](ch12/learn-12-ms/) |
| 12.5–12.8 Infrared Spectroscopy | The IR sections in the same format, with a photon-energy calculator worked in full units, a ball-and-spring model of bond strength and atom mass, an IR region map, an interactive Table 12.1, computed spectra of the textbook's examples, the live vibrations figure in place, a worked example telling two isomers apart, and new-every-time practice. Slides and conversation have recorded narration | [ch12/learn-12-ir](ch12/learn-12-ir/) |
| 13.1–13.3 NMR Basics | Why nuclei absorb radio waves, with a magnet-and-radio-frequency simulator that shows the energy gap (with full unit work) and the Boltzmann excess, an equivalence explorer that colors each kind of H and C, a cyclohexane ring-flip simulation from slow to fast exchange, a field-strength waterfall (60 to 1000 MHz), a Hz ↔ δ converter, and new-every-time practice. Slides and conversation have recorded narration | [ch13/learn-13-basics](ch13/learn-13-basics/) |
| 13.4–13.9 ¹H NMR | Proton NMR in one page: an interactive Table 13.3 shift chart, first-order simulated spectra with integrals and splitting at 60, 200 or 500 MHz, an n + 1 splitting builder, a tree-diagram builder, a computed replacement test (homotopic, enantiotopic, diastereotopic), a product-identification example, a step-through worked example, and new-every-time practice. Slides and conversation have recorded narration | [ch13/learn-13-1h](ch13/learn-13-1h/) |
| 13.10–13.13 ¹³C NMR | Carbon NMR: a signal-averaging simulator with a decoupler switch, an FID and Fourier-transform demonstration computed in the page, a chart of carbon shift ranges, line-assignment and DEPT exercises on the textbook's examples, the E2 product question from Section 13.13, and new-every-time practice. Slides and conversation have recorded narration | [ch13/learn-13-13c](ch13/learn-13-13c/) |
| 14.1–14.3 Conjugated Dienes | Stability of conjugated dienes from Table 14.1 with the extra stability worked out in full units, a π molecular orbital builder, the computed π-orbital figure in place, an allylic-carbocation explorer with computed charges, a kinetic-versus-thermodynamic simulation built on the textbook's product ratios, Worked Example 14.1 step by step, and new-every-time practice. Slides and conversation have recorded narration | [ch14/learn-14-dienes](ch14/learn-14-dienes/) |
| 14.4–14.6 Diels–Alder Reaction | The Diels–Alder reaction and diene polymers: a step-through of the bonds made and broken, a product builder (5 dienes × 11 dienophiles, stereochemistry checked in 3D), a computed s-cis/s-trans conformation scan, rotatable endo and exo adducts, polymer segments with checked Z/E geometry, and new-every-time practice. Slides and conversation have recorded narration | [ch14/learn-14-diels-alder](ch14/learn-14-diels-alder/) |
| 14.7–14.9 UV Spectroscopy and Color | Photon energies across the UV worked in full units, a molar-absorptivity calculator, λmax against conjugation with computed TD-DFT values, computed π orbital energies, a color explorer, 11-cis- and all-trans-retinal, and new-every-time practice. Slides and conversation have recorded narration | [ch14/learn-14-uv](ch14/learn-14-uv/) |
| 15.1–15.2 Naming and Stability of Benzene | Table 15.1 as clickable structures, a name builder for 96 disubstituted benzenes (IUPAC and o/m/p), benzene's stabilization from heats of hydrogenation worked out in full units, resonance forms against the measured bond length, the computed π-orbital figure in place, and new-every-time practice. Slides and conversation have recorded narration | [ch15/learn-15-benzene](ch15/learn-15-benzene/) |
| 15.3–15.5 Aromaticity, Aromatic Ions and Heterocycles | A Hückel ring-orbital (Frost circle) tool for rings of 3 to 8 atoms, an ion builder with every resonance form drawn, a heterocycle π-electron counter with lone pairs placed in the p orbital or the ring plane, Worked Example 15.1 step by step, the computed figure in place, and new-every-time practice. Slides and conversation have recorded narration | [ch15/learn-15-aromaticity](ch15/learn-15-aromaticity/) |
| 15.6–15.7 Polycyclic Aromatics and Spectroscopy | Fused aromatics with naphthalene's three resonance forms enumerated by RDKit, a nitrogen counter for quinoline, isoquinoline, indole and purine with the biomolecules that contain them, schematic IR (substitution pattern) and UV spectra with photon energies in full units, a ring-current explorer, a simulated ¹H spectrum of p-bromotoluene, and new-every-time practice. Slides and conversation have recorded narration | [ch15/learn-15-polycyclic](ch15/learn-15-polycyclic/) |
| 16.1–16.3 Electrophilic Aromatic Substitution | Bromination step by step with every arrow and resonance form, schematic energy diagrams for addition and substitution, the halogenation, nitration and sulfonation electrophiles, a Friedel–Crafts outcome finder (11 rings × 10 reagents, with each limitation and rearrangement explained), and new-every-time practice. Slides and conversation have recorded narration | [ch16/learn-16-eas](ch16/learn-16-eas/) |
| 16.4–16.5 Substituent Effects and Trisubstituted Benzenes | An interactive Table 16.2 with the relative rates of nitration on a log scale, an interactive Table 16.3, an arenium-ion explorer that draws every resonance form for any substituent and site, the computed arenium-ion figure and Figure 16.13 charge maps in place, a predictor for a third substituent with the additivity rules, and new-every-time practice. Slides and conversation have recorded narration | [ch16/learn-16-effects](ch16/learn-16-effects/) |
| 16.6–16.10 Nucleophilic Substitution, Benzyne, Oxidation, Reduction and Synthesis | A Meisenheimer-complex explorer for o-, m- and p-chloronitrobenzene, the ¹⁴C benzyne experiment step by step, side-chain oxidation and NBS bromination, reductions, a synthesis planner that applies the directing rules and Friedel–Crafts limits to six textbook targets, two worked examples, and new-every-time practice. Slides and conversation have recorded narration | [ch16/learn-16-more](ch16/learn-16-more/) |
| 17.1–17.3 Naming, Properties and Preparation | A naming and classifying tool for 16 alcohols, boiling points against size, an acidity scale for Table 17.1, a base chooser (which bases deprotonate which alcohols and phenols), the resonance forms of phenoxide and p-nitrophenoxide beside the computed charge maps, a hub of Figure 17.4's routes to alcohols, a worked example, and new-every-time practice. Slides and conversation have recorded narration | [ch17/learn-17-properties](ch17/learn-17-properties/) |
| 17.4–17.5 Alcohols from Carbonyl Compounds: Reduction and Grignard Reaction | A reduction chooser (NaBH₄, LiAlH₄, H₂/Pd), the hydride mechanism step by step, a Grignard explorer for 45 reagent–carbonyl pairs with every product named, a retrosynthesis planner that finds every Grignard route to seven targets, a functional-group compatibility check, three worked examples, and new-every-time practice. Slides and conversation have recorded narration | [ch17/learn-17-synthesis](ch17/learn-17-synthesis/) |
| 17.6–17.8 Reactions of Alcohols: Substitution, Dehydration, Oxidation and Protection | A reagent chooser for alkyl halides and tosylates, an interactive Figure 17.6 with computed R/S labels, a dehydration predictor that ranks every alkene by Zaitsev's rule, Figures 17.7, 17.8 and 17.10 step by step, an oxidation explorer, the computed silyl chloride, and new-every-time practice. Slides and conversation have recorded narration | [ch17/learn-17-reactions](ch17/learn-17-reactions/) |
| 17.9–17.11 Phenols: Uses, Reactions and the Spectroscopy of Alcohols and Phenols | The cumene process (Figure 17.11) step by step, a gallery of phenols in use, a quinone–hydroquinone redox explorer with ubiquinone, schematic IR, ¹H NMR (with a D₂O shake) and mass spectra drawn from the textbook's values, the computed phenol arenium ions and ethanol IR spectrum from earlier chapters, and new-every-time practice. Slides and conversation have recorded narration | [ch17/learn-17-phenols](ch17/learn-17-phenols/) |
| 18.1–18.3 Ethers: Names, Properties, Preparation and Acidic Cleavage | A naming tool, an interactive Table 18.1, acid-catalyzed ether formation step by step, a synthesis planner that judges every Williamson and alkoxymercuration route to six targets, an acidic-cleavage predictor, and new-every-time practice. Slides and conversation have recorded narration | [ch18/learn-18-ethers](ch18/learn-18-ethers/) |
| 18.4–18.6 Epoxides, Ring-Opening Reactions and Crown Ethers | Three routes to epoxides, a ring-opening predictor for nine acid and base cases (trans products checked in 3D), Figure 18.4 step by step beside the computed protonated epoxide, a crown-ether card, and new-every-time practice. Slides and conversation have recorded narration | [ch18/learn-18-epoxides](ch18/learn-18-epoxides/) |
| 18.7–18.8 Thiols and Sulfides, and the Spectroscopy of Ethers | A naming tool, a reaction explorer for thiols and sulfides (thiourea, disulfides, sulfonium ions, sulfoxides and sulfones), schematic IR and ¹H NMR spectra from the textbook's values, epoxy resins step by step, and new-every-time practice. Slides and conversation have recorded narration | [ch18/learn-18-sulfur](ch18/learn-18-sulfur/) |
| 19.1–19.3 Aldehydes and Ketones: Naming, Preparation and Oxidation | A naming tool, a preparation explorer (Dess–Martin, DIBAH, ozonolysis, Friedel–Crafts, Gilman reagents), an oxidation explorer, the computed charge maps, and new-every-time practice. Slides and conversation have recorded narration | [ch19/learn-19-basics](ch19/learn-19-basics/) |
| 19.4–19.7 Nucleophilic Addition: Water, HCN, Hydride and Grignard Reagents | Figure 19.6 step by step (base and acid), computed hydration energies beside the textbook's equilibria, an addition explorer for ten cases, and new-every-time practice. Slides and conversation have recorded narration | [ch19/learn-19-addition](ch19/learn-19-addition/) |
| 19.8–19.10 Imines, Enamines, the Wolff–Kishner Reaction and Acetals | Figure 19.9 step by step, a schematic pH–rate explorer for Figure 19.10, a reaction explorer for N and O nucleophiles, a protecting-group planner, and new-every-time practice. Slides and conversation have recorded narration | [ch19/learn-19-nitrogen](ch19/learn-19-nitrogen/) |
| 19.11–19.14 The Wittig Reaction, Biological Reductions, Conjugate Addition and Spectroscopy | A Wittig explorer and planner, conjugate addition and NADH reduction, the computed propenal, schematic IR and ¹H NMR spectra from Table 19.2 and Figure 19.15, the Sharpless epoxidation, and new-every-time practice. Slides and conversation have recorded narration | [ch19/learn-19-more](ch19/learn-19-more/) |
| 20.1–20.3 Carboxylic Acids: Naming, Structure, Acidity and the Henderson–Hasselbalch Equation | A naming tool for acids and nitriles, the dimer boiling-point gap, the computed formate and acetate, a Henderson–Hasselbalch calculator, and new-every-time practice. Slides and conversation have recorded narration | [ch20/learn-20-acids](ch20/learn-20-acids/) |
| 20.4–20.5 Substituent Effects on Acidity and Preparing Carboxylic Acids | pKa charts for the chlorobutanoic acids and Table 20.4, the computed acidity plot, a preparation explorer, a cyanide-or-Grignard planner, and new-every-time practice. Slides and conversation have recorded narration | [ch20/learn-20-effects](ch20/learn-20-effects/) |
| 20.6–20.8 Reactions of Carboxylic Acids, Chemistry of Nitriles and Spectroscopy | A nitrile reaction explorer, Figure 20.5 step by step, a ketone-from-nitrile planner, schematic IR and ¹H NMR spectra from the textbook's values, vitamin C, and new-every-time practice. Slides and conversation have recorded narration | [ch20/learn-20-nitriles](ch20/learn-20-nitriles/) |
| 21.1–21.2 Naming Acid Derivatives and Nucleophilic Acyl Substitution | A naming tool, the mechanism step by step (Worked Example 21.1), the computed reactivity maps and addition energies, a downhill-conversion planner, a product predictor, and new-every-time practice. Slides and conversation have recorded narration | [ch21/learn-21-basics](ch21/learn-21-basics/) |
| 21.3–21.5 Reactions of Carboxylic Acids, Acid Halides and Anhydrides | Reaction explorers for acids, acid chlorides and anhydrides, Fischer esterification step by step (Figure 21.5), an ester and amide planner, and new-every-time practice. Slides and conversation have recorded narration | [ch21/learn-21-acids](ch21/learn-21-acids/) |
| 21.6–21.7 Chemistry of Esters and Amides | Reaction explorers for esters and amides, saponification step by step (Figure 21.8), an amine-from-amide planner, the computed maps, and new-every-time practice. Slides and conversation have recorded narration | [ch21/learn-21-esters](ch21/learn-21-esters/) |
| 21.8–21.10 Thioesters, Polymers, Spectroscopy and β-Lactams | Biological acyl transfers, step-growth polymers, schematic IR and ¹H NMR spectra and ¹³C shifts from the textbook's values, the computed C=O stretches, the β-lactam antibiotics, and new-every-time practice. Slides and conversation have recorded narration | [ch21/learn-21-more](ch21/learn-21-more/) |
| 22.1–22.4 Keto–Enol Tautomerism, Enols and α Halogenation | Figure 22.2, Figure 22.4 and the HVZ reaction step by step, the computed enol energies and enol-versus-alkene maps, a halogenation explorer, and new-every-time practice. Slides and conversation have recorded narration | [ch22/learn-22-enols](ch22/learn-22-enols/) |
| 22.5–22.6 Acidity of α Hydrogens and Reactivity of Enolate Ions | A Table 22.1 chart, the computed acidity plot and enolate map, Figure 22.5 step by step, an enolate explorer (LDA, base-promoted halogenation, the haloform reaction), and new-every-time practice. Slides and conversation have recorded narration | [ch22/learn-22-enolates](ch22/learn-22-enolates/) |
| 22.7 Alkylation of Enolate Ions | Decarboxylation step by step, an explorer for malonic ester, acetoacetic ester and LDA alkylations, an alkylation planner (Worked Examples 22.2–22.4), barbiturates, and new-every-time practice. Slides and conversation have recorded narration | [ch22/learn-22-alkylation](ch22/learn-22-alkylation/) |
| 23.1–23.4 The Aldol Reaction, Condensation and Synthesis | Figure 23.2 and the dehydration step by step, the computed aldol and dehydration energies, an aldol explorer, a work-backward planner (Worked Examples 23.1–23.3), and new-every-time practice. Slides and conversation have recorded narration | [ch23/learn-23-aldol](ch23/learn-23-aldol/) |
| 23.5–23.9 Mixed and Intramolecular Aldols, the Claisen and Dieckmann Reactions | The computed ring closures of Figure 23.4 and Claisen energies, Figure 23.5 step by step, a mixed aldol and Claisen explorer, a will-it-work planner for mixed reactions, and new-every-time practice. Slides and conversation have recorded narration | [ch23/learn-23-claisen](ch23/learn-23-claisen/) |
| 23.10–23.13 Michael, Stork, Robinson and Biological Condensations | Table 23.1 donors and acceptors, the computed LUMO of 3-buten-2-one and enamine HOMO, Figure 23.7 step by step, a Michael and Stork explorer, biological condensations, and new-every-time practice. Slides and conversation have recorded narration | [ch23/learn-23-michael](ch23/learn-23-michael/) |
| 24.1–24.5 Naming, Structure and Basicity of Amines | Naming drills for amines and heterocycles, Tables 24.1 and 24.2 as charts, Figure 24.4 and the Henderson–Hasselbalch example step by step, the computed inversion barriers, lone-pair maps and protonation energies, an acid–base explorer, and new-every-time practice. Slides and conversation have recorded narration | [ch24/learn-24-basicity](ch24/learn-24-basicity/) |
| 24.6–24.8 Synthesis and Reactions of Amines | An amine-synthesis explorer, Figures 24.6 and 24.7 step by step, an explorer for Hofmann eliminations, arylamine substitutions and diazonium reactions, the computed Hofmann alkenes, a benzene-ring synthesis planner (Worked Example 24.4), and new-every-time practice. Slides and conversation have recorded narration | [ch24/learn-24-synthesis](ch24/learn-24-synthesis/) |
| 24.9–24.10 Heterocyclic Amines and Spectroscopy of Amines | The computed heterocycle potential maps and σ complexes, Figure 24.8 and the α cleavage of Figure 24.11 step by step, a heterocycle reaction explorer, schematic IR spectra, Chapter 12's computed N–H vibrations, and new-every-time practice. Slides and conversation have recorded narration | [ch24/learn-24-hetero](ch24/learn-24-hetero/) |
| 25.1–25.4 Classification and Stereochemistry of Carbohydrates | Classification and D-aldose naming drills with Fischer projections drawn from each sugar's structure, Fischer-projection rules, D and L sugars and Fieser's procedure step by step, and new-every-time practice. Slides and conversation have recorded narration | [ch25/learn-25-stereo](ch25/learn-25-stereo/) |
| 25.5–25.6 Cyclic Structures and Reactions of Monosaccharides | Ring closure to the α and β anomers and the fructose rings in Haworth projections, the mutarotation and fructose data as charts, a reaction explorer (esters, ethers, glycosides, Koenigs–Knorr, reduction, oxidation, Kiliani–Fischer, Wohl), Figures 25.7 and 25.9 step by step, a route planner, the computed anomers, chair flip, anomeric effect and fructose rings, and new-every-time practice. Slides and conversation have recorded narration | [ch25/learn-25-rings](ch25/learn-25-rings/) |
| 25.7–25.10 Essential Monosaccharides, Disaccharides and Polysaccharides | A naming drill for the eight essential monosaccharides, a disaccharide explorer, the invert-sugar and starch data as charts, the glycal assembly method and 2-deoxyribose step by step, the computed glucose epimers and disaccharides, and new-every-time practice. Slides and conversation have recorded narration | [ch25/learn-25-di](ch25/learn-25-di/) |
| 26.1–26.3 Amino Acids: Structures, Isoelectric Points and Synthesis | Alanine in acid, at neutral pH and in base, a naming drill for the 20 amino acids, L amino acids in Fischer projections, histidine's basic nitrogen and the Henderson–Hasselbalch and pI calculations step by step, the pI values as a chart, a synthesis explorer and route planner, the computed glycine zwitterion and histidine side chain, and new-every-time practice. Slides and conversation have recorded narration | [ch26/learn-26-amino](ch26/learn-26-amino/) |
| 26.4–26.8 Peptides: Structure, Analysis, Sequencing and Synthesis | Peptide bonds and disulfides, amino acid analysis, the Edman degradation, five steps to Ala-Leu and the Merrifield method step by step, an enzyme-cleavage explorer (trypsin and chymotrypsin), a protecting-group explorer, a route planner, the computed peptide bond, and new-every-time practice. Slides and conversation have recorded narration | [ch26/learn-26-peptides](ch26/learn-26-peptides/) |
| 26.9–26.11 Proteins and Enzymes | The four levels of protein structure and the citrate synthase mechanism step by step, turnover numbers as a chart, the computed α helix, β sheet and thioester, and new-every-time practice. Slides and conversation have recorded narration | [ch26/learn-26-proteins](ch26/learn-26-proteins/) |
| 27.1–27.3 Fats, Oils, Soaps and Phospholipids | A fatty-acid naming drill, melting points and fat and oil compositions as charts, triacylglycerols, soap and phospholipids step by step, a reaction explorer (hydrogenation, trans fats, saponification), the computed fatty acids and soap and detergent anions, and new-every-time practice. Slides and conversation have recorded narration | [ch27/learn-27-fats](ch27/learn-27-fats/) |
| 27.4–27.5 Eicosanoids and Terpenoids | The eicosanoids, PGH₂ to PGE₂, the mevalonate pathway, IPP to GPP and FPP, and limonene and α-terpineol step by step, a terpenoid naming drill, the terpenoid classes as a chart, the computed IPP, DMAPP and their carbocations, and new-every-time practice. Slides and conversation have recorded narration | [ch27/learn-27-terpenoids](ch27/learn-27-terpenoids/) |
| 27.6–27.7 Steroids | Ring fusion and the squalene-to-lanosterol cascade step by step, a steroid-hormone naming drill, the lipoproteins as a chart (Chemistry Matters), the computed decalins, cholesterol and epicholesterol, and new-every-time practice. Slides and conversation have recorded narration | [ch27/learn-27-steroids](ch27/learn-27-steroids/) |
| 28.1–28.2 Nucleotides and Base Pairing | Base and nucleotide naming drills, DNA's pieces, the sugars and the phosphodiester chain step by step, base compositions as a chart, base pairing, the computed base pairs, charge maps and backbone, the measured double helix, and new-every-time practice. Slides and conversation have recorded narration | [ch28/learn-28-nucleotides](ch28/learn-28-nucleotides/) |
| 28.3–28.5 Replication, Transcription and Translation | Replication, transcription and translation step by step, the codon counts of Table 28.1 as a chart, a DNA-to-protein explorer, and new-every-time practice. Slides and conversation have recorded narration | [ch28/learn-28-replication](ch28/learn-28-replication/) |
| 28.6–28.8 DNA Sequencing, Synthesis and PCR | The Sanger method, automated DNA synthesis, PCR and DNA fingerprinting step by step, PCR amplification as a chart, the computed trityl and DMT cations, and new-every-time practice. Slides and conversation have recorded narration | [ch28/learn-28-sequencing](ch28/learn-28-sequencing/) |
| 29.1–29.4 Metabolism, ATP and Fatty Acids | ATP and coupled reactions, lipase, the fate of glycerol, β-oxidation and fatty-acid biosynthesis step by step, coupled free energies and β-oxidation yields as charts, a fatty-acid reaction explorer, the computed ATP triphosphate with and without Mg²⁺, and new-every-time practice. Slides and conversation have recorded narration | [ch29/learn-29-fats](ch29/learn-29-fats/) |
| 29.5–29.6 Glycolysis and Pyruvate | All ten glycolysis steps and the pyruvate dehydrogenase sequence step by step, the ATP ledger as a chart, a pathway explorer, the computed iminium ion and thiamin ylide, and new-every-time practice. Slides and conversation have recorded narration | [ch29/learn-29-glycolysis](ch29/learn-29-glycolysis/) |
| 29.7–29.10 The Citric Acid Cycle, Gluconeogenesis and Deamination | The citric acid cycle, gluconeogenesis and PLP transamination step by step, the cycle's yield as a chart, a statin naming drill, atorvastatin in its enzyme from the crystal structure, and new-every-time practice. Slides and conversation have recorded narration | [ch29/learn-29-cycle](ch29/learn-29-cycle/) |
| 30.1–30.4 Molecular Orbitals and Electrocyclic Reactions | Electrocyclic reactions of the octatrienes, hexadienes and dimethylcyclobutenes step by step, an electrocyclic product explorer, the computed π molecular orbitals of butadiene and hexatriene, the computed conrotatory opening of cis-3,4-dimethylcyclobutene, and new-every-time practice. Slides and conversation have recorded narration | [ch30/learn-30-orbitals](ch30/learn-30-orbitals/) |
| 30.5–30.6 Cycloaddition Reactions | Diels–Alder and [2 + 2] cycloadditions step by step, a cycloaddition product explorer, and new-every-time practice. Slides and conversation have recorded narration | [ch30/learn-30-cycloadditions](ch30/learn-30-cycloadditions/) |
| 30.7–30.9 Sigmatropic Rearrangements and the Rules | [1,5] hydrogen shifts, the Claisen, Cope and oxy-Cope rearrangements, phenylalanine and vitamin D biosynthesis step by step, a sigmatropic product explorer, the computed Cope (chair and boat) and Claisen transition states, the TECA rules, and new-every-time practice. Slides and conversation have recorded narration | [ch30/learn-30-sigmatropic](ch30/learn-30-sigmatropic/) |
| 31.1–31.3 Chain-Growth Polymers, Tacticity and Copolymers | Radical, cationic, anionic and Ziegler–Natta polymerization step by step, proton affinities and polyethylene grades as charts, tacticity and copolymer naming drills, a polymerization explorer, computed carbocations, monomers and polypropylene chains, and new-every-time practice. Slides and conversation have recorded narration | [ch31/learn-31-chain](ch31/learn-31-chain/) |
| 31.4–31.6 Step-Growth Polymers and Olefin Metathesis | Nylons, polycarbonates, polyurethanes and olefin metathesis (ROMP, ADMET, RCM) step by step, a step-growth and metathesis explorer, and new-every-time practice. Slides and conversation have recorded narration | [ch31/learn-31-step](ch31/learn-31-step/) |
| 31.7 Polymer Structure, Properties and Degradable Polymers | Crystallinity, the four kinds of polymers, rubber against gutta-percha and Bakelite step by step, a recycling-code naming drill, degradable polyesters, and new-every-time practice. Slides and conversation have recorded narration | [ch31/learn-31-properties](ch31/learn-31-properties/) |

The figures and pages are published with GitHub Pages. The Contents page,
<https://neogio73.github.io/orgo-live-figures/>, lists every chapter's adapted
sections and live figures, and each adapted section page has Contents,
Previous and Next links at its top and bottom. Each figure and page also has its
own address, for example:

```
https://neogio73.github.io/orgo-live-figures/ch10/allyl-radical/
```

## Using a figure in a course

Each figure's `index.html` is a single self-contained page. A page that embeds a
figure can open it on a chosen view, for example
`ch10/allyl-radical/?view=spin` (views: `res`, `p`, `mo`, `spin`; add `&mo=1` to
pick an orbital), or switch views later with
`postMessage({ type: "live-figure-view", view: "mo", mo: 2 })`.

The address bar follows along: as a student picks a view, the figure writes it
into the address (`?view=…`, and `?tab=…` for the Slides, Listen, Mind map and
Quiz tabs of a section page). A refresh keeps their place, and the simplest way
to get a link to any view is to open it and copy the address. To place one in D2L, Canvas,
LibreTexts, or any web page, embed its address in an iframe:

```html
<iframe src="https://neogio73.github.io/orgo-live-figures/ch10/allyl-radical/"
        width="100%" height="760" style="border:0"
        title="Live figure: the allyl radical"></iframe>
```

The figures need a browser with WebGL. They load three.js from public CDNs
(cdnjs and jsDelivr) and fonts from Google Fonts.

## How a figure is organized

```
shared/
  base.css                    styles used by every figure
  viewer.js                   three.js helpers used by the charge-map figures
  embed.js                    tells a page that embeds a figure its height, and when it has loaded
  book.json                   the contents: chapters, adapted section pages and figures, in order
  book.js                     the Contents / Previous / Next links added to every page
tools/
  build.py                    builds every figure's and page's index.html, and the Contents page
  contents.template.html      the Contents page without its chapter list
  narrate.py                  records an adapted page's narration with Fish Audio
  pronunciation.md            how tricky words are read aloud in the narration
  esp_surface.py              shared charge-map calculation (PySCF)
ch10/<figure>/
  index.html                  the figure (this is what you embed)
  source/
    figure.template.html      the page without its shared parts and data
    *_data.json               computed surfaces and values used by the page
    compute.py or opt.py + surf.py   the calculation that produced the data
ch12/<adapted page>/
  index.html                  the page
  audio/                      recorded narration: s01.mp3, ... for the slides, d01.mp3, ... for the conversation
  source/
    content.json              the page's text, slides, conversation and questions
    narration.json            what each recording says, its voice, and its speech-to-text check
```

To add a new page or figure to the Contents and the Previous/Next order, add it
to `shared/book.json`. To rebuild every figure after editing a template or a
shared file:

```
python3 tools/build.py
```

To rerun a calculation from scratch (needs `pyscf`, `geometric`,
`scikit-image`, and `numpy`), then rebuild:

```
python3 ch10/halomethanes/source/compute.py
python3 ch10/grignard-polarity/source/compute.py
(cd ch10/allyl-radical/source && python3 opt.py && python3 surf.py)
python3 tools/build.py
```

To record a page's narration, or record again the lines whose text changed
(needs `ffmpeg` and a Fish Audio API key in `FISH_API_KEY`), then rebuild. If
a word is read aloud wrong, add it to the table in
[`tools/pronunciation.md`](tools/pronunciation.md) first; every line that uses
it, on any page, is then recorded again with the new spelling.

```
python3 tools/narrate.py ch12/learn-12-ms ch12/learn-12-ir
python3 tools/build.py
```

## Method summary

| Figure | Level of theory | Software |
|---|---|---|
| Structure and bonding | Bond strengths: CCSD(T)/cc-pVTZ (frozen core; ROHF orbitals for open shells) and (U)B3LYP/def2-TZVP single points at (U)B3LYP/6-31G* geometries, 298 K enthalpies from B3LYP/6-31G* harmonic frequencies scaled by 0.9806; intrinsic bond orbitals and canonical MOs of the B3LYP/6-31G* wave function; Section 1.10 molecules B3LYP/6-31G* geometries (methyl phosphate in IEF-PCM water) with B3LYP/6-31+G* charge maps | PySCF, geomeTRIC, RDKit |
| Polarity, resonance, acids and bases | B3LYP/6-31+G* IAO charges and charge maps at B3LYP/6-31G* geometries (gas phase); dipole moments at B3LYP/aug-cc-pVTZ; water, ammonia and methane dimers at B3LYP-D3(BJ)/def2-TZVP, counterpoise-corrected, compared with the S22 benchmark | PySCF, geomeTRIC, RDKit |
| Alkanes and functional groups | B3LYP/6-31+G* IAO charges, charge maps and surface areas at B3LYP/6-31G* geometries; rotation curves from constrained B3LYP-D3(BJ)/6-31G* optimizations with MP2/cc-pVTZ and B3LYP-D3(BJ)/def2-TZVP single points | PySCF, geomeTRIC, RDKit |
| Cycloalkanes | Charge maps: B3LYP/6-31+G* at B3LYP/6-31G* geometries; bent bonds: intrinsic bond orbitals of the B3LYP/6-31G* wave function; ring strain and axial–equatorial energies: B3LYP-D3(BJ)/6-31G* geometries and frequencies with DLPNO-CCSD(T)/cc-pVTZ energies (ORCA), starts from MMFF94 and GFN2-xTB conformer searches | PySCF, ORCA, RDKit, xtb |
| Chirality | Mirror images: B3LYP/6-31+G* at B3LYP/6-31G* geometries, reflected and recomputed; diastereomers and inversion barriers: B3LYP-D3(BJ)/6-31G* geometries (and frequencies) with MP2/cc-pVTZ and B3LYP-D3(BJ)/def2-TZVP single points | PySCF, geomeTRIC, RDKit, xtb |
| Organic reactions | Charge maps: B3LYP/6-31+G* at B3LYP/6-31G* geometries; reaction energies, bond strengths and transition states: M06-2X/def2-SVP geometries and frequencies with ωB97M-V/def2-TZVP and CCSD(T)/cc-pVTZ energies | PySCF, geomeTRIC, RDKit |
| Alkenes | Heats of hydrogenation and carbocation formation: ωB97M-V/def2-TZVP (def2-TZVPD for ions and chlorides) at B3LYP-D3(BJ)/6-31G* geometries with analytic frequencies; twist of ethylene: CASSCF(2,2) and SC-NEVPT2/cc-pVTZ; cation charge maps B3LYP/6-31+G* at B3LYP/6-31G* geometries | PySCF, geomeTRIC, RDKit |
| Alkene additions | ωB97M-V/def2-TZVP at B3LYP-D3(BJ)/6-31G* geometries (def2-SVP for bromine) with analytic frequencies; hydroboration transition states located with geomeTRIC; bromonium ions B3LYP-D3(BJ)/def2-SVP; charge maps B3LYP/6-31+G* at B3LYP/6-31G* | PySCF, geomeTRIC, RDKit |
| Alkynes | Hydrogenation steps and vinylic cations: ωB97M-V/def2-TZVP (def2-TZVPD for ions and chlorides) at B3LYP-D3(BJ)/6-31G* geometries with analytic frequencies; acidities: ωB97M-V/def2-TZVPD at B3LYP-D3(BJ)/6-31+G*; charge maps B3LYP/6-31+G* at B3LYP/6-31G* | PySCF, geomeTRIC, RDKit |
| Halomethanes | B3LYP/def2-TZVP, def2 effective core potential on iodine | PySCF |
| Allyl radical | Unrestricted B3LYP/def2-TZVP | PySCF |
| Grignard polarity | B3LYP/def2-TZVP, def2 effective core potential on iodine, isolated molecules | PySCF |
| S<sub>N</sub>2 and E2 paths | From the Computed Mechanism Animations project (ORCA 6.1.1, pysisyphus): M06-2X-D3(0)/ma-def2-SVP true IRC paths in SMD water (S<sub>N</sub>2) and SMD ethanol (E2); DLPNO-CCSD(T)/ma-def2-TZVP energies along the paths; Zenodo 10.5281/zenodo.24798890 | ORCA |
| Substitution and elimination | B3LYP/6-31+G* single points at B3LYP/6-31G* geometries (alkyl chlorides, chloride and carbocations for the S<sub>N</sub>1 view optimized in water by IEF-PCM; alkenes in the gas phase); identity S<sub>N</sub>2 transition states Cl⁻ + R–Cl as true saddle points (OptTS, one imaginary frequency each) with their reactants, B3LYP/6-31+G* gas phase plus CPCM water single points, and the chlorocyclohexane and menthyl/neomenthyl chloride chairs (B3LYP/6-31G* geometries, 6-31+G* energies), both in ORCA 6.1.1 (inputs and outputs in `ch11/substitution/source/orca/`); PySCF charge maps at the ORCA transition states; B3LYP/def2-SVPD charge maps on S<sub>N</sub>2 path frames; B3LYP/6-31G* analytic Hessian for the isotope effect, scaled by 0.9614 | PySCF, geomeTRIC, RDKit, ORCA 6.1.1 |
| IR vibrations | B3LYP/6-31G*, analytic Hessian, frequencies scaled by 0.9614 (Scott and Radom, 1996), intensities from finite differences of the dipole along each normal mode | PySCF |
| Conjugated π systems | B3LYP/6-31G* geometries and orbitals; TD-B3LYP/6-31+G* excitations; IAO charges for the allylic cation | PySCF |
| Aromatic π orbitals | B3LYP/6-31G* geometries (all flat; cyclobutadiene as the closed-shell singlet) and orbitals; π orbitals ≥95 % out-of-plane; nodal planes from pz-coefficient sign changes around the ring | PySCF |
| Charge maps | B3LYP/6-31G* geometries (geomeTRIC) and electrostatic potential on the 0.002 e/bohr³ density surface | PySCF |
| Heats of hydrogenation, HBr adducts | B3LYP/def2-TZVP energies at B3LYP/6-31G* geometries, with 6-31G* thermal corrections at 298 K | PySCF, geomeTRIC |
| Ring flip, Diels–Alder | Transition states at B3LYP/6-31G* (geomeTRIC, analytic Hessian), followed downhill both ways; barriers with def2-TZVP energies | PySCF, geomeTRIC |
| UV spectra | TD-B3LYP/6-31+G* (polyenes, benzene); TD-B3LYP/6-31G* at an MMFF geometry (β-carotene, ORCA 6.1.1; input and output in `ch14/uv-spectra/source/orca/`) | PySCF, ORCA 6.1.1 |
| Arenium ions | B3LYP/6-31G* with density fitting (geomeTRIC); H⁺ as the electrophile; electronic energies in water (IEF-PCM single points at the gas-phase geometries), gas-phase values alongside; IAO charges; electrostatic potential on the 0.002 e/bohr³ density surface | PySCF, geomeTRIC, RDKit |
| Alcohols and phenols | B3LYP/6-31+G* with density fitting (geomeTRIC) for the acids of Table 17.1, their conjugate bases, chlorotrimethylsilane and tert-butyl chloride; deprotonation energies E(A⁻) − E(HA) in water (IEF-PCM single points at the gas-phase geometries) and in the gas phase, relative to water's, with a straight-line fit to the measured pKa values; IAO charges; electrostatic potential on the 0.002 e/bohr³ density surface | PySCF, geomeTRIC, RDKit |
| Ethers, epoxides, sulfides | B3LYP/6-31+G* single points at B3LYP/6-31G* geometries (density fitting, geomeTRIC); the 2,2-dimethyloxirane pair optimized in water (IEF-PCM); IAO charges; electrostatic potential on the 0.002 e/bohr³ density surface | PySCF, geomeTRIC, RDKit |
| Aldehydes and ketones | B3LYP/6-31+G* single points at B3LYP/6-31G* geometries; hydration energies E(hydrate) − E(carbonyl) − E(H₂O) in water (IEF-PCM) and the gas phase, electronic only; IAO charges; electrostatic potential on the 0.002 e/bohr³ density surface | PySCF, geomeTRIC, RDKit |
| Carboxylic acids | B3LYP/6-31+G* single points at B3LYP/6-31G* geometries; deprotonation energies E(A⁻) − E(HA) in water (IEF-PCM) and the gas phase, relative to acetic acid, with a straight-line fit to the measured pKa values; IAO charges; electrostatic potential on the 0.002 e/bohr³ density surface | PySCF, geomeTRIC, RDKit |
| Carboxylic acid derivatives | B3LYP/6-31+G* single points at B3LYP/6-31G* geometries (the acyl phosphate anion and its adduct optimized in water, IEF-PCM); addition energies E(adduct) − E(derivative) − E(H₂O) in water and the gas phase, electronic only; IAO charges; electrostatic potential on the 0.002 e/bohr³ surface; C=O stretches from the analytic B3LYP/6-31G* Hessian, scaled by 0.9614 | PySCF, geomeTRIC |
| α Hydrogens, enols, enolates | B3LYP/6-31+G* single points at B3LYP/6-31G* geometries (gas-phase optimization); deprotonation energies E(base) − E(acid) relative to acetone and enol energies E(enol) − E(keto) in water (IEF-PCM) and the gas phase, electronic only; IAO charges; HOMO energies and IAO shares for ethenol and propene; electrostatic potential on the 0.002 e/bohr³ surface | PySCF, geomeTRIC |
| Carbonyl condensations | B3LYP/6-31+G* single points at B3LYP/6-31G* geometries (gas-phase optimization); reaction energies (aldol step, dehydration, ring closure, Claisen condensation and the deprotonation of its product) in water (IEF-PCM) and the gas phase, electronic only; IAO charges; HOMO and LUMO energies and their IAO shares; electrostatic potential on the 0.002 e/bohr³ density surface | PySCF, geomeTRIC, RDKit |
| Amines and heterocycles | B3LYP/6-31+G* single points at B3LYP/6-31G* geometries (gas-phase optimization); inversion transition states optimized with the nitrogen held planar (a geomeTRIC dihedral constraint); protonation energies E(BH⁺) − E(B) in water (IEF-PCM) and the gas phase, relative to ammonia or aniline, electronic only; σ complexes with H⁺ on one ring position; IAO charges; electrostatic potential on the 0.002 e/bohr³ density surface | PySCF, geomeTRIC, RDKit |
| Carbohydrates | B3LYP/6-31G* geometries (gas phase; frequencies for the single-ring molecules) and B3LYP/6-31+G* single points, gas phase and water (CPCM), in ORCA 6.1.1 (inputs and outputs in `ch25/sugars/source/orca/`); starting conformers the lowest of 150 MMFF conformers with the wanted ring form; PySCF B3LYP/6-31+G* charge maps at the ORCA geometries; Fischer and Haworth projections drawn from 3D structures (`tools/sugarsvg.py`) | ORCA 6.1.1, PySCF, RDKit |
| Amino acids, peptides and proteins | Small molecules: B3LYP/6-31G* geometries in PySCF with geomeTRIC (gas phase, or water by IEF-PCM for glycine and the esters; amide dihedrals held at 180°, 90° and 0°) and B3LYP/6-31+G* single points in gas and water, with IAO charges and charge maps (`tools/qcspecies.py`). Helix and sheet: GFN2-xTB in water (ALPB), xtb 6.8, from ideal backbone angles, unrestrained (`ch26/amino/source/peptides.py`) | PySCF, geomeTRIC, xtb, RDKit |
| Lipids | B3LYP/6-31G* geometries in PySCF with geomeTRIC and B3LYP/6-31+G* single points in gas and water (IEF-PCM), IAO charges and charge maps, for the decalins, the IPP/DMAPP models and cations and the soap anion (started all-anti, pre-optimized with GFN2-xTB); B3LYP/6-31+G* single points for the detergent anion at its GFN2-xTB geometry; the fatty acids by GFN2-xTB alone; cholesterol and epicholesterol at GFN2-xTB geometries with B3LYP/6-31G* single points (`ch27/lipids/source/compute.py`) | PySCF, geomeTRIC, xtb, RDKit |
| Nucleic acids | Base pairs built from the 1BNA crystal structure (sugars as methyl groups), pre-optimized with GFN2-xTB; B3LYP-D3(BJ)/6-31G* geometries and B3LYP-D3(BJ)/6-31+G* energies in gas and water (CPCM) in ORCA 6.1.1 for the pairs, the bases, and the trityl and DMT cations and alcohols (`ch28/nucleic/source/orca_starts.py`, `make_orca.py`); counterpoise corrections, IAO charges and charge maps at B3LYP/6-31+G* in PySCF (`counterpoise.py`); the dimethyl phosphate anion by B3LYP/6-31G* and 6-31+G* in PySCF (`compute.py`); the double helix measured from 1BNA (`export.py`) | ORCA, PySCF, xtb, RDKit |
| Metabolism | Thiazolium and imidazolium ions and their ylides, acetone and its iminium ion: B3LYP/6-31G* geometries in PySCF with geomeTRIC, B3LYP/6-31+G* energies in gas and water (IEF-PCM), IAO charges, LUMO energies and charge maps; methyl triphosphate with and without Mg²⁺ at GFN2-xTB geometries in water (ALPB) with B3LYP/6-31+G* single points in water (`ch29/metabolism/source/compute.py`); the statin complex measured from 1HWK (`export.py`) | PySCF, geomeTRIC, xtb, RDKit |
| Pericyclic | π molecular orbitals of butadiene and hexatriene reused from Chapter 14 (B3LYP/6-31G*, PySCF); transition-state guesses by constrained GFN2-xTB (`ch30/pericyclic/source/ts_guesses.py`) for ORCA OptTS, frequencies and IRC at B3LYP-D3(BJ)/6-31G* with def2-TZVP energies (`make_orca.py`, run on the author's computer); results read by `orca_import.py`, with charge maps at B3LYP/6-31+G* | PySCF, xtb, ORCA |
| Polymers | Ethylene, propene, 2-methylpropene and their carbocations, and ethylene, methyl acrylate, acrylonitrile and methyl α-cyanoacrylate: B3LYP/6-31G* geometries in PySCF with geomeTRIC, B3LYP/6-31+G* energies, IAO charges, LUMO energies and charge maps; 12-unit polypropylene chains in GFN2-xTB, the planar zigzag held by dihedral constraints and the isotactic helix relaxed from a trans-gauche start (`ch31/polymers/source/compute.py`) | PySCF, geomeTRIC, xtb, RDKit |

Details for each figure, including the surface values used, are in the
"How this was computed" note on the figure itself.

## Review notes

Outside reviews and what became of each point are in [REVIEW.md](REVIEW.md).

## Relationship to the textbook

The figures are original. They do not copy artwork or text from the book.
The adapted section pages are different: their text is adapted from the book
under its license, as described below. This project is not affiliated with or
endorsed by OpenStax.

## License

Copyright 2026 John Picione.

- **Code** (the JavaScript, HTML, and CSS of each figure, and the Python
  scripts) is released under the [MIT License](LICENSE).
- **Content** (the figures as shown, their text and captions, the computed
  data files, and this README) is released under the
  [Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International License](LICENSE-CC-BY-NC-SA-4.0)
  (CC BY-NC-SA 4.0), the same license as the textbook the figures accompany.
  You may copy, share, and adapt it for noncommercial purposes, with credit,
  and adapted versions must be shared under the same license. Until
  December 4, 2026, the content was released under CC BY 4.0; copies obtained
  before then keep that license.

- **Adapted section pages** (`ch10/learn-10-4/` and any later ones) contain text
  adapted from John McMurry, *Organic Chemistry: A Tenth Edition*, © OpenStax
  (Rice University), which is licensed under
  [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). The
  adapted text, examples, questions, slides, conversation, and mind map on
  these pages (the content files in each page's `source` folder, such as
  `content.js` or `content.json`) are shared under the same license, as it
  requires. Each page carries the OpenStax attribution and a note of the
  changes made. The adapted text was written with the help of generative AI.
  The recorded narration (each page's `audio` folder) is **not** covered by
  this license. It reads the adapted text in synthetic voices made with Fish
  Audio and is used under [Fish Audio's Terms of Use](https://fish.audio/terms).
  The recordings are not shared for reuse outside these pages.

For a use the license does not cover, such as including a figure in a
commercial product, please ask the author through GitHub.

To reuse a figure, credit it like this:

> "The allyl radical, computed" by John Picione, from Organic Chemistry Live
> Figures (https://github.com/NeoGio73/orgo-live-figures), CC BY-NC-SA 4.0.

three.js, which the figures load from a CDN and which is not included in this
repository, is separately licensed under the MIT License by its authors.
