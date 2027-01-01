# How FindMechanism works

[한국어](HOW_IT_WORKS_ko.md)

You give the reactant and the product. The program does three things:

1. It recommends a **mechanism**: a list of possible ones, the most likely one first and then the others by their estimated barriers.
2. It recommends a **collective variable** (CV) for this mechanism, with umbrella windows and walls.
3. It writes the **input files**, if you want them: Gaussian and ORCA for the single states (reactant, transition state, product), Amber and PLUMED for the free energy along the CV.

## Which algorithm and which data, step by step

| Step | Algorithm | Data behind it |
|---|---|---|
| Read the molecules | SMILES with RDKit; bonds, bond orders and charges of structure files from elements and distances | none |
| Which bonds change? | Search for the smallest number of bonds that have to be broken and made (principle of minimum chemical distance), with atom labels refined over the neighbours as in the Morgan algorithm | none; tested on 1,000 reactions of Reaction-QM and 965 of RDB7 |
| Which mechanisms are possible? | All orders of the bond changes, alone or several at once, without help and with water, a carboxylate, a carboxylic acid or imidazole as carrier of protons | M-CSA showed which side chains carry protons in enzymes |
| Energy of every state | Without ions: the average of three graph networks. Otherwise the sum of the values of bonds and groups (additivity, as by Benson), and pKa values for charges | 328,251 reactions of six collections; the 144 values were fitted to 292,957 reactions of RGD1 and Reaction-QM |
| Barrier of every step | Without ions: the average of three graph networks. Negative ions in water: measured rate constants. Otherwise the equation of Marcus, moved toward the known reactions with the same bond changes | the same 328,251 reactions; 40 rate constants; 335,199 reactions in 103,242 patterns |
| Which mechanism is recommended? | The lowest barrier, where an intermediate that may fall apart counts against its mechanism, and so does every bond that changes beyond the fewest | 10,401 intermediates of training reactions, optimised with GFN2-xTB in water |
| Model of the transition state | Distance geometry from 24 starting structures; the changing bonds get the length that the network expects, and where it does not apply their usual length in transition states | the network; median lengths of the same reactions |
| Collective variable | Sum of the changing distances, plus for bonds that break, minus for bonds that form; the four that change most if there are more | rule chosen on 19,662 reaction paths of Reaction-QM, tested on 1,500 paths of Transition1x |
| Input files | Templates that follow the manuals | manuals of Gaussian, ORCA, Amber and PLUMED; transition state searches in ioChem-BD for the Gaussian keywords |
| Papers | Fixed list of papers for each kind of reaction | Crossref for every DOI, PLUMED-NEST for published input |

## What "learned" means here

Three things were learned: a graph network for neutral reactions, statistics that can be followed by hand for everything else, and which intermediates hold. Nothing was learned from ions: there the barriers come from measured rate constants.

**Graph network.** It reads the reaction as a graph: atoms with element, charge, neighbours and ring size before and after, bonds with their order before and after. Each atom collects messages from its neighbours over six layers.
- The reaction energy is the sum over the products minus the sum over the reactants, each molecule read alone. The energies of several steps therefore add up to the energy of the whole reaction.
- Every reaction is read forward and backward, and the two answers are averaged. Forward barrier minus backward barrier is always the reaction energy.
- The collections were calculated at two levels of theory. The network is told which one a reaction comes from, and learns both. The program asks for the better one, CCSD(T)-F12 with zero-point energy.
- It also gives the lengths of the changing bonds in the transition state.
- It is used up to fifty atoms other than hydrogen. Of a larger reaction it reads the part around the changing bonds; only single bonds outside of rings are cut. Saturated chains are left out from the fourth bond on.
- It is used for H, C, N, O, F, Si, P, S and Cl, and for bromine that takes no part in the reaction. The molecules may be radicals, and dipoles whose charges are joined by double bonds, such as azides. Ions, other elements and the rest get their numbers from the rules.
- Its numbers are in `findmechanism_network.npz` (9.4 MB) and need only NumPy; [`network.py`](../findmechanism/data/network.py) makes them again from the original files (PyTorch and a graphics card).

| Part | Reactions | Used for |
|---|---:|---|
| Training | 328,251 | the numbers of the network |
| Validation | 20,413 | choosing between networks: size, training, how many to average, largest molecule |
| Test | 39,686 | the result |

| Collection | Training | Validation | Test | Level of theory |
|---|---:|---:|---:|---|
| RGD1 | 147,671 | 8,994 | 17,550 | B3LYP-D3/TZVP |
| Reaction-QM | 163,036 | 9,834 | 19,489 | B3LYP-D3/TZVP |
| RGD1 with substituents | 2,896 | 298 | 244 | B3LYP-D3/TZVP |
| RDB7 | 10,091 | 657 | 1,178 | CCSD(T)-F12 |
| Dipolar cycloadditions | 3,744 | 527 | 998 | B3LYP-D3 in water, free energies turned into energies |
| RDB7-Rad | 813 | 103 | 227 | CCSD(T)-F12 |

A number made from the molecules of a reaction decides its part, so copies always stay together. A second comparison of the reactions as graphs, forward and backward, found none in two parts. The test of RGD1 and Reaction-QM was scored a second time for this version; the first time was for 1.3.0. The other four parts were scored once, at the end.

Which model? These numbers are the median error for the small molecules of RGD1 and Reaction-QM. "Hard" are test reactions of which no molecule is in training or validation: 5,873 until 1.3.0 and 5,896 now.

| Barrier, kcal/mol | Validation | Test | Hard |
|---|---:|---:|---:|
| Rules and statistics (1.2.0) | 7.5 | 8.4 | 10.3 |
| Linear model on bonds and bond changes | 8.3 | 8.3 | 9.8 |
| Small network on the same input | 5.6 | 5.7 | 7.1 |
| Graph network (1.3.0) | 2.9 | 2.9 | 3.6 |
| **Graph network (1.4.0)** | **2.9** | **2.9** | **3.7** |

| Reaction energy, kcal/mol | Validation | Test | Hard |
|---|---:|---:|---:|
| Rules and statistics (1.2.0) | 5.7 | 5.9 | 6.5 |
| Linear model on bonds and bond changes | 2.4 | 2.4 | 3.6 |
| Small network on the same input | 2.8 | 2.9 | 4.3 |
| Graph network (1.3.0) | 1.1 | 1.1 | 1.8 |
| **Graph network (1.4.0)** | **1.1** | **1.1** | **1.8** |

What did 1.4.0 change? Both versions were given every reaction of the test, and answered as they answer a user.

| Test | Reactions | Answered, 1.3.0 | Answered, 1.4.0 | Barrier, median (mean), 1.3.0 | Barrier, median (mean), 1.4.0 |
|---|---:|---:|---:|---:|---:|
| Small molecules | 37,039 | 35,051 | 35,565 | 2.9 (4.8) | 2.9 (4.8) |
| RDB7 | 1,178 | 1,049 | 1,138 | 4.5 (7.1) | 1.6 (3.3) |
| Dipolar cycloadditions | 998 | 73 | 950 | 6.8 (7.5) | 2.4 (2.9) |
| Radicals | 227 | 218 | 223 | 13.9 (17.4) | 4.7 (8.2) |
| RGD1 with substituents | 244 | 244 | 244 | 5.2 (6.8) | 4.5 (7.3) |

- The test reactions of RDB7 and of the radicals share molecules with those that were learned. For a molecule that is new to the network expect more, as in the column "Hard".
- The mean error for the reactions with substituents became larger. Their barriers differ from those of the reactions they were made from by 7 to 9 kcal/mol, which a graph of the bonds does not explain.
- Energies, median: RDB7 2.9 → 1.0, dipoles 6.7 → 1.9, radicals 9.6 → 2.0, substituents 2.8 → 2.3, small molecules 1.0 → 1.1.
- Distances in the transition state, 28,100 changing bonds of test reactions: 0.14 Å by the statistics, 0.09 Å by the network (median).

**BH9, never learned.** The 143 neutral reactions of BH9 are mostly large, 39 atoms in the median. The mean error of the barrier is 7.2 kcal/mol (1.3.0: 9.5), that of the energy 10.5 (11.5). 118 of them were looked at while this version was made. On the 25 others, mostly with boron, for which the rules answer, it stayed at 10.1 (10.5). By kind: Diels–Alder 9.7 → 5.4, [3+2] 11.7 → 5.7, but [3,3] rearrangements 4.5 → 6.9 and electrocyclic reactions 7.4 → 8.6.

**Hydrogen atoms between two molecules.** A radical that takes a hydrogen atom from another molecule does not occur in the collections. Its barrier follows the equation of Marcus with numbers fitted to 13 reactions of BH76 ([GMTKN55](https://github.com/grimme-lab/GMTKN55)). On 72 such reactions of BH9 that were not looked at before, the mean error fell from 12.9 to 7.4 kcal/mol.

**A mistake on the way.** The collection of dipoles writes its hydrogens as counts, and they were not read at first. Every molecule of it was wrong, and the network still learned something from them, with an error of 4.7 kcal/mol on the validation. Writing the molecules out again showed the fault; with the hydrogens the error was 3.0.

**Negative ions in water.** What neutral molecules in the gas phase teach does not hold here, because an ion has to give up its water first. The barriers start from measured rate constants at 25 °C: methyl halides, epoxide, esters, amides, carbamates and phosphates with hydroxide ([Mabey and Mill 1978](https://doi.org/10.1063/1.555572)), 2,4-dinitrofluorobenzene with hydroxide ([Anal. Sci. 1998, 14, 121](https://doi.org/10.2116/analsci.14.121)), and the constants of Swain and Scott for other ions. The program adds the effect of leaving group, branching and neighbouring groups. 

| Measured barriers | Reactions | Mean error, 1.2.0 | Mean error since 1.3.0 | Largest |
|---|---:|---:|---:|---:|
| Seen while the rule was made | 39 | | 0.2 kcal/mol | 0.8 |
| First test, written down before the first prediction | 43 | 5.0 kcal/mol | 2.1 kcal/mol | 22.6 |
| Second test, written down before the repairs | 13 | 5.8 kcal/mol | 0.9 kcal/mol | 2.7 |

The first test showed a real fault: hydroxide at the far end of an allyl group had almost no barrier. This and smaller faults were repaired, so the 43 reactions (now 0.8) are no test any more; the second list is the test of the repaired rule. Still wrong by about 6 kcal/mol: carbamates of phenols with N–H, which react through an isocyanate. Aromatic rings other than the one measured are rough. H2 from 1,4-cyclohexadiene also has its measured barrier, 43 kcal/mol, because the collections hold no reaction of this kind. All values: [`checks/measured.tsv`](../checks/measured.tsv).

The rest of this section is the statistics.

**Patterns.** Every reaction is written as a pattern of its bond changes, at four levels. For the Claisen rearrangement:

| Level | Pattern | What it holds |
|---|---|---|
| ring or chain with neighbours | `C3+C3vC3^C4xO2^C3v` | elements, number of neighbours, + forms, x breaks, ^ becomes stronger, v becomes weaker |
| ring or chain | `C+CvC^CxO^Cv` | the same without the neighbours |
| shape and elements of the changing bonds | `+v^x^v: C-O > C-C` | |
| changing bonds only | `C-O > C-C` | |

For every pattern with at least three reactions the program keeps the number of reactions, the spread of the barriers, the line of the barrier against the reaction energy, and the median length of each changing bond in the transition state.

**Bond energies.** The values of 144 bonds and groups start from textbook values and are fitted to the calculated reaction energies by robust regression (iteratively reweighted least squares, 15 rounds, each reaction weighted by 1/max(error, 4 kcal/mol), with a term that holds a value at the textbook unless the data ask for more).

**Intermediates.** A mechanism with an intermediate that does not exist is wrong, even if its estimated barrier is low. So 10,401 intermediates that the program proposed for 3,705 training reactions were optimised with GFN2-xTB ([Bannwarth et al. 2019](https://doi.org/10.1021/acs.jctc.8b01176)) in water ([ALPB](https://doi.org/10.1021/acs.jctc.1c00471)). 28 % kept their bonds. From these a logistic regression learned how likely an intermediate is to hold, from its charged, open and unusual atoms and the distance between opposite charges. For the order of the mechanisms an intermediate that surely falls apart counts as 30 kcal/mol, one that holds as nothing, and each bond that changes beyond the fewest as 16. Both numbers were chosen on training reactions. The network learned in the gas phase, where one step is easier than in water. So for the order a substitution at C=O or at a benzene ring in one step counts 5 more, and the neutral tetrahedral intermediate of textbooks counts as one that holds. The barriers that are shown do not contain any of this. Reactions that start from ions are left out of this, because all training reactions are neutral.

**Test.** One reaction in ten, 37,039 in all, was kept aside by a number made from its molecules. It was never learned from. The errors of the statistics in the README are the errors on these.

## One reaction from start to end

Allyl vinyl ether to 4-pentenal, `C=COCC=C>>C=CCCC=O`. You can follow every number.

1. **Bonds.** O3–C4 breaks, C1–C6 forms.
2. **Reaction energy by the rules.** Gained: 2 C–C (−90.6 each), 1 C=O (−181.9), 1 hydrogen on C=O (+3.7). Lost: 2 C–O (−91.8 each), 1 C=C (−161.9), 1 oxygen on C=C (+0.8). Together **−14.7 kcal/mol**.
3. **Rule.** For six electrons that move around a ring, the rule is a barrier of 38 kcal/mol without gain or loss of energy. The equation of Marcus gives 38 × (1 − 14.7/(4 × 38))² = **31.0**.
4. **Known reactions.** The closest pattern in the collection, `+v^x^v: C-O > C-C`, has 5 reactions. Their line gives **21.7** at −14.7 kcal/mol.
5. **Both together.** (5 × 21.7 + 1 × 31.0)/6 = **23.2**. This is what the rules say, and what 1.2.0 showed. They still give the number where the network does not apply.
6. **Network.** All atoms are neutral and of elements that it knows, so the network gives the numbers: barrier **27.1**, energy −19.0 kcal/mol, with an expected error of 1.7. The window shows 27. The two other mechanisms come out at 45 and 61, so this one is recommended. A calculation with ωB97X-D in water gave 29.1 (free energy, see the [README](../README.md#test-runs)).
7. **Transition state.** The network expects the breaking C–O bond at 1.99 Å and the forming C–C bond at 2.33 Å. The model is built with these lengths. In the same 5 reactions they are 2.02 and 2.36 Å (medians); this is what is used where the network does not apply.
8. **CV.** ξ = d(O3–C4) − d(C1–C6), from −1.82 Å in the reactant over −0.34 Å to 1.58 Å in the product, 39 windows.

`findmechanism "C=COCC=C>>C=CCCC=O"` prints the result. In the window, "Show them" lists the 5 reactions with their numbers in the original collection.

## Input for the single states

| File | Gaussian | ORCA |
|---|---|---|
| Reactant and product, optimised, with frequencies | `1_reactant`, `1_product` | `1_reactant`, `1_product` |
| Way to the transition state | `2_scan`, `3_ts_relax` | `2_neb_ts` |
| Transition state with frequencies | `4_ts` | `2_neb_ts` |
| Does it join both sides? | `5_irc_forward`, `5_irc_reverse` | `3_irc` |
| Single point energy of the three states at a better level | `6_energy_*` | `4_energy_*` |
| Barrier and reaction energy from the outputs | `python3 barrier.py` | `python3 barrier.py` |

`barrier.py` takes the energy of the single point, adds the thermal correction of the frequencies, and complains if a transition state does not have exactly one imaginary frequency. These inputs follow the manuals; Gaussian and ORCA themselves were not run here. The steps of the Gaussian input were followed with PySCF for one example, see the test runs in the [README](../README.md#test-runs). `barrier.py` was tried on published outputs of both programs.

## Where the papers come from

The papers and the data do different things. The numbers were learned from collections of calculated reactions, starting from textbook values. The papers are for reading; nothing was learned from them.

- **Source.** A list of 45 papers in the program (`PAPERS` in [`__init__.py`](../findmechanism/__init__.py)): 26 on kinds of reactions and 19 on methods. The kind of the step decides which ones are shown. The program never makes up a reference, and says so if no paper fits.
- **Are they real?** Each entry was compared with the record of its DOI at Crossref: authors, title, journal, year, volume, pages. The records are in [`findmechanism_papers.json`](../findmechanism/findmechanism_papers.json). The unit tests compare the list with them, so that a wrong entry stops the tests.
- **Retracted?** None is marked so at Crossref or OpenAlex (29 December 2026).
- **Do they fit?** The sentence beside a paper was compared with its abstract where one was at hand (14 papers, for one of them also with its published input), and otherwise with the title (12) (`note_from` in the same file).
- **Look again:** `findmechanism --check-papers` asks Crossref for all of them, in about a minute. It sends only the DOIs.

## The collections that were looked at

| Collection | What it was used for |
|---|---|
| RGD1, Reaction-QM | learning, and testing on the part kept aside |
| RDB7, RDB7-Rad, dipolar cycloadditions, RGD1 with substituents | learning of the network, and testing on the part kept aside |
| Transition1x, QMrxn20, BH9 | tests only |
| GMTKN55 | 13 reactions of its part BH76, for hydrogen atoms that go from one molecule to another |
| ioChem-BD, PLUMED-NEST, M-CSA, RxnSolvKSE, GROMACS–CP2K QM/MM dataset, the manuals | comparison, keywords, links |
| Grambow and co-workers | not used: the same reactions as in Transition1x and RDB7 |
| OMol25 | not used: opens only with an account, and holds single structures instead of reactions |
| SPICE, tmQM, FreeSolv, CombiSolv, SolProp, EMLE data, BioExcel benchmark | not used: no reactions |
| OC20NEB | not used: metal surfaces |
| Open Reaction Database, ReactZyme, BioLiP2 | not used: no mechanisms or barriers |
| mech-USPTO-31k | not used yet: the product side lacks the molecules that leave |
| PMechDB | not used: no licence on its page |

Provider, version, licence and address of each are in [`findmechanism_sources.json`](../findmechanism/findmechanism_sources.json) and on the page "Data" of the window. `findmechanism --check` makes all learned numbers again from the list of reactions and compares them to the last digit.
