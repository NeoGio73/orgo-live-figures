# Pronunciation guide for the recorded narration

The recordings on the adapted pages are made by `tools/narrate.py`. Before a
line is sent to the voice, the script changes each word in the first column
below to the spelling in the second, so the voice says it correctly. The text
students read on the page is not changed.

To fix a word that is read wrong, add a row (or change one), then record the
page again. The script records again only the lines whose spoken text
changed; see "To record a page's narration" in the README.

How the table is used:

- A word matches only as a whole word, exactly as written here, or with a
  capital first letter at the start of a sentence: *carbocation* also fixes
  *Carbocation*.
- A plural with *s* is covered too: *carbocation* also fixes *carbocations*.
- When two rows could apply to the same words, the longer one wins.
- Bond names such as C–H are written with an en dash, as on the pages.
- A spelling that starts a sentence is given a capital letter.
- To put a "|" in a cell, write it as "\|".
- The Note column is for people; the script ignores it.

| On the page | Read aloud as | Note |
|---|---|---|
| anion | an-ion | AN-eye-on, matching carbocation; chosen by ear over "an-eye-on" and "AN-eye-un" (January 2027). Also covers anions. |
| carbocation | carbo-cat-ion | CAR-bo-CAT-eye-on. Chosen by ear over "carbo-cation" and "car-bo-cat-eye-on" (December 2026). |
| butanal | butan-al | Otherwise it can sound like butanol. |
| butanol | bute-a-nol | BYOOT-uh-nol. Chosen by ear (December 2026); "butte-a-nol" was close, and "byoo-tuh-nol", "byoo-tuh-nawl" and "beauty-nol" were wrong. Also fixes 2-butanol. |
| methylcyclohexene | methyl-cyclo-hexene | Said in parts so the -ene ending is clear (also fixes 1-methylcyclohexene). |
| methylenecyclohexane | methylene-cyclo-hexane | Said in parts so the -ane ending is clear. |
| MALDI | maldy | Said as a word, not spelled out. |
| C–H | C H | Bond names are read letter by letter. |
| O–H | O H | |
| N–H | N H | |
| S–H | S H | |
| the OH | the O H | The hydroxyl group, read letter by letter. |
| NH two | N H two | |
| HBr | H B R | Read letter by letter. |
| HCl | H C L | Formulas and element symbols are read letter by letter, as chemists say them. |
| Br | B R | As in "one H swapped for one Br". |
| Cl | C L | As in "Cl plus"; written "Cl" the voice can say "ClO". |
| SO3 | S O three | |
| HSO3 | H S O three | |
| KMnO4 | K M N O four | |
| OH | O H | The hydroxyl group on its own (see also "the OH"). |
| CHO | C H O | The aldehyde group. |
| ortho/para | ortho-para | The slash is not read. |
| NaOH | N A O H | |
| kJ/mol | kilojoules per mole | |
| –NH3 | N H three | As in –NH₃⁺, read "N H three plus". |
| NH3 | N H three | |
| NH2 | N H two | |
| H2/Pt | H two and platinum | |
| Pd/C | palladium on carbon | |
| Pd | palladium | |
| CaCO3 | calcium carbonate | |
| B12 | B twelve | As in vitamin B12. |
| PtO2 | platinum oxide | |
| 50% s. | 50 percent S. | A slide ending "50% s." (s character). |
| k[RX][Nu] | k times R X times nucleophile | The SN2 rate law. |
| SnCl2 | S N C L two | |
| Br2 | B R two | |
| sp2 | S P two | Written without a space. |
| sp3 | S P three | |
| 33% s | 33 percent S | As in "33% s character". |
| s character | S character | |
| 3500 | thirty-five hundred | |
| PBr3 | P B R three | |
| D2O | D two O | |
| HX | H X | |
| pKa | P K A | |
| p-Nitrophenol | Para-nitrophenol | The p- prefix is said "para". |
| HI | H I | Hydrogen iodide, so it is not read as "hi". |
| E1 | E one | |
| E2 | E two | |
| E1cB | E one C B | |
| vs | versus | |
| SN1 | S N one | |
| SN2 | S N two | |
| C=O | C double bond O | |
| C=C | C double bond C | |
| CO2H | C O two H | The carboxyl group. |
| CO2 | C O two | |
| minusCX3 | C X three minus | The anion ⁻CX₃, written with the charge in front. |
| CX3 | C X three | |
| LDA | L D A | Lithium diisopropylamide, by its letters. |
| σ | sigma | |
| 1710 | seventeen ten | Wavenumbers, as chemists say them. |
| 2250 | twenty-two fifty | |
| 2500 | twenty-five hundred | |
| 3300 | thirty-three hundred | |
| 3400 | thirty-four hundred | |
| 1050 | ten fifty | |
| RC=O–Y | R C double bond O Y | The general acyl derivative. |
| R–C=O | R C double bond O | |
| C–OH | C O H | |
| –OH | O H | A dash before a group is not read as "minus". |
| C–OR′ | C O R prime | |
| OR | O R | The alkoxy group, so it is not read as the word "or". |
| O–C | O C | |
| C–N | C N | |
| HF | H F | |
| PITC | P I T C | Phenyl isothiocyanate (Edman degradation). |
| DCC | D C C | |
| Rh | rhodium | The metal, as in a chiral Rh catalyst. |
| Ala | alanine | Three-letter amino-acid codes are read as the full names, chosen by ear over "al-uh", "sir", "loo" (January 2027). |
| Ser | serine | |
| Leu | leucine | |
| Thr | threonine | |
| Gly | glycine | |
| Pro | proline | |
| ↔ | pairs with | As in a codon and its anticodon, UUC ↔ GAA. |
| UUC | U U C | Codons are read letter by letter. |
| GAA | G A A | |
| AAG | A A G | |
| AluI | Alu one | The restriction enzyme. |
| AG\|CT | A G, cut, C T | The bar marks where the enzyme cuts. |
| Ca2 | C A two | As in Ca²⁺. |
| Na plus/K plus | N A plus and K plus | Written Na⁺/K⁺. |
| C20 | C twenty | |
| C–C | C C | |
| A–B | A B | Steroid ring junctions. |
| B–C | B C | |
| C–D | C D | |
| IPP | I P P | |
| DMAPP | D M A P P | |
| FPP | F P P | |
| GPP | G P P | |
| LDL | L D L | |
| ATP | A T P | |
| ADP | A D P | |
| GTP | G T P | |
| NADPH | N A D P H | |
| FADH2 | F A D H two | |
| FAD | F A D | |
| ACP | A C P | |
| PLP | P L P | |
| PFK | P F K | |
| HMG | H M G | |
| O2 | O two | |
| C16 | C sixteen | |
| B6 | B six | As in vitamin B6. |
| C=N | C double bond N | |
| −CH=O | C H O | The aldehyde group in a priority ranking. |
| C(O,O,H) | C with O, O, H | Cahn–Ingold–Prelog substituent sets. |
| R/S | R and S | |
| [α]D | alpha D | Specific rotation. |
| (±) | plus-minus | The racemic label. |
| HDL | H D L | |
| CoA | co-A | As in acetyl CoA. |
| 1928–1945 | 1928 to 1945 | A range of years. |
| 1650 | sixteen fifty | Wavenumbers, as chemists say them. |
| 1690 | sixteen ninety | |
| 1735 | seventeen thirty-five | |
| 1760 | seventeen sixty | |
| 1820 | eighteen twenty | |
| R–C | R C | |
| R–Mg–X | R M G X | A Grignard reagent. |
| R–X | R X | An alkyl halide. |
| NBS | N B S | N-bromosuccinimide. |
| CH2 | C H two | Written CH₂ on the pages; subscripts are read as plain digits. |
| N2 | N two | |
| Mg2 | M G two | As in Mg²⁺, read "M G two plus". |
| POCl3 | P O C L three | |
| NADH | N A D H | |
| pH | P H | |
| π | pi | Greek letters are read by name. |
| δ+ | delta plus | Partial charges. |
| ΔG‡ | delta G double-dagger | The free energy of activation. |
| ‡ | double-dagger | |
| ΔE | delta E | Energy and free-energy changes. |
| ΔG | delta G | |
| ΔH | delta H | |
| ΔS | delta S | |
| −RT | minus R T | |
| ln K | natural log of K | |
| δ− | delta minus | |
| −log | minus log | |
| Ka | K A | |
| DMSO | D M S O | |
| DMF | D M F | |
| ψ2* | psi two star | Orbital labels. |
| ψ2 | psi two | |
| ψ3 | psi three | |
| MO | M O | Molecular orbital. |
| KH | K H | Potassium hydride. |
| BF3 | B F three | |
| SBR | S B R | Polymer abbreviations, letter by letter. |
| ABS | A B S | |
| PMMA | P M M A | |
| RCM | R C M | Ring-closing metathesis. |
| ROMP | romp | Said as a word, like ADMET. |
| ADMET | ad-met | |
| α,β | alpha, beta | |
| α | alpha | |
| β | beta | |
| 1,2 | one-two | As in 1,2 versus 1,4 addition. |
| 1,4 | one-four | |
| 1730 | seventeen thirty | Wavenumbers, as chemists say them. |
| 2720 | twenty-seven twenty | |
| 2820 | twenty-eight twenty | |
| -al | al | The aldehyde suffix. |
| difunctional | die-functional | Two reactive groups; otherwise it can sound like "dysfunctional". |
| di | die | The prefix said on its own, as in "mono, sesqui, di, tri". |
| tri | try | |
| pentanedione | pentane-dye-own | A dione is said DYE-own. |
| -oic | oh-ick | As in -oic acid. |
| sec | seck | As in sec-butyl, not "second". |
| -one | own | The ketone suffix, so it is not read as the number one. Confirmed by ear (January 2027). |
| C–O | C O | |
| NaBH4 | sodium borohydride | Common reagents are read by name, as chemists usually say them. |
| LiAlH4 | lithium aluminum hydride | |
| Hg(OAc)2 | mercuric acetate | |
| OsO4 | osmium tetroxide | |
| O3 | ozone | |
| BH3 | B H three | |
| H2O2 | H two O two | |
| C10 | C ten | |
| C15 | C fifteen | |
| SOCl2 | thionyl chloride | |
| -ol | oll | The alcohol suffix; otherwise it can sound like "-al", the aldehyde suffix. |
| basicity | bay-sis-ity | bay-SIS-ih-tee; plural basicities ("bay-sis-ities"). |
| basicities | bay-sis-ities | |
| vinylic | vy-nil-ic | vy-NIL-ic; otherwise heard as "vanillic". |
| ylide | yeelide | YEE-lide, chosen by ear over "ill-ide" and "ylide" as written (January 2027). |
| ligase | lie-gase | LIE-gace, the enzyme. Confirmed by ear (January 2027). |
| glycal | gly-kal | GLY-kal, so it is not heard as glycol. Confirmed by ear (January 2027). |
| solvation | sol-vay-shun | Otherwise heard as "salvation" or "salivation". |
| silyl | sigh-lil | SIGH-lil, as in silyl ether. Chosen by ear over "sill-ill", "sil-il", "silil" and "sill-ul" (January 2027). |
| imine | eemine | EE-meen, as chosen by ear (January 2027); as written the voice said "I mean". Also covers imines. |
| enol | ee-nol | EE-nol. Also covers enols. Confirmed by ear (January 2027). |
| enolate | ee-nol-ate | |
| enolize | ee-nol-ize | Also covers enolizes. |
| enolized | ee-nol-ized | |
| enolization | ee-nol-ization | |
| octene | ock-teen | OCK-teen, so it is not heard as octane. |
| cumene | kyoo-meen | KYOO-meen; otherwise heard as "cumin". |
| tert-butoxide | tert butoxide | Without the hyphen the voice says "tert" cleanly. |
| tert-butyl | tert butyl | |
| tert-Butyl | tert butyl | Written with a capital B. |
| cis | sis | Said "sis"; the voice otherwise sometimes spells it out, C-I-S. Also fixes eleven-cis. |
| s-cis | ess-sis | The s-cis conformation. Written "s cis", the voice can ramble; check s-cis lines by ear. The student's short question "And s-cis?" (14.4–14.6, conversation line 11) uses a take chosen by ear, spelled "And S, sis?" for that line only (kept in its narration.json). |
| CH | C H | As in CH, CH two and CH three: read letter by letter, not as "ch". |
| sp two | S P two | Hybridization, read letter by letter. |
| sp | S P | As in sp hybrids. |
| H2 | H two | |
| pm | picometers | |
| VB | V B | Valence bond theory. |
| sp three | S P three | |
| DEPT | Depped | The NMR method, said as a word that rhymes with "kept", not spelled out or read as "department". |
| benzyne | ben-zyne | BEN-zine, rhyming with "wine", so it is not heard as benzene. Chosen by ear over "benz-eyen" and "benzyne" as written (January 2027). |
| Kekulé | Keck-yoo-lay | August Kekulé; the accented name otherwise comes out garbled. Confirmed by ear over "Kay-koo-lay" and "Kek-uh-lay" (January 2027). |
| [18]annulene | Eighteen-an-yoo-leen | The brackets are not read; "annulene" otherwise can sound like aniline. Confirmed by ear over "Eighteen-annulene" and "Eighteen ANN-you-lean" (January 2027). |
| 3030 | thirty thirty | Wavenumbers are said the way chemists say them (aromatic C–H stretch). |
| 1500 | fifteen hundred | |
| 1600 | sixteen hundred | |
| 3D | three D | |
| m/z | m over z | Mass-to-charge ratio. |
| 72.0939 | seventy-two point oh nine three nine | Exact mass of pentane (Section 12.3). |
| 72.0575 | seventy-two point oh five seven five | Exact mass of butanal (Section 12.3). |
