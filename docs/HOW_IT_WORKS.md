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
| Energy of every state | Neutral molecules: the average of three graph networks. Otherwise the sum of the values of bonds and groups (additivity, as by Benson), and pKa values for charges | 316,371 reactions of RGD1 and Reaction-QM; 144 values fitted to 292,957 of them |
| Barrier of every step | Neutral molecules: the average of three graph networks. Negative ions in water: measured rate constants. Otherwise the equation of Marcus, moved toward the known reactions with the same bond changes | 316,371 reactions; 40 rate constants; 335,199 reactions in 103,242 patterns |
| Which mechanism is recommended? | The lowest barrier, where an intermediate that may fall apart counts against its mechanism, and so does every bond that changes beyond the fewest | 10,401 intermediates of training reactions, optimised with GFN2-xTB in water |
| Model of the transition state | Distance geometry from 24 starting structures; the changing bonds get their usual length in transition states | the same reactions, median lengths |
| Collective variable | Sum of the changing distances, plus for bonds that break, minus for bonds that form; the four that change most if there are more | rule chosen on 19,662 reaction paths of Reaction-QM, tested on 1,500 paths of Transition1x |
| Input files | Templates that follow the manuals | manuals of Gaussian, ORCA, Amber and PLUMED; transition state searches in ioChem-BD for the Gaussian keywords |
| Papers | Fixed list of papers for each kind of reaction | Crossref for every DOI, PLUMED-NEST for published input |

## What "learned" means here

Three things were learned: a graph network for neutral reactions, statistics that can be followed by hand for everything else, and which intermediates hold. Nothing was learned from ions: there the barriers come from measured rate constants.

**Graph network.** It reads the reaction as a graph: atoms with element, charge, neighbours and ring size before and after, bonds with their order before and after. Each atom collects messages from its neighbours over six layers.
- The reaction energy is the sum over the products minus the sum over the reactants, each molecule read alone. The energies of several steps therefore add up to the energy of the whole reaction.
- Every reaction is read forward and backward, and the two answers are averaged. Forward barrier minus backward barrier is always the reaction energy.
- It is used up to ten atoms other than hydrogen, the largest reactions it learned from. Of a larger reaction it reads the part around the changing bonds; only single bonds outside of rings are cut. If more than ten atoms still remain, the rules give all numbers.
- It is used for uncharged molecules of H, C, N, O, F, Si, P, S and Cl without radicals. Its numbers are in `findmechanism_network.npz` (8.5 MB) and need only NumPy; [`network.py`](../findmechanism/data/network.py) makes them again from the original files (PyTorch and a graphics card).

| Part | Reactions | Used for |
|---|---:|---|
| Training | 316,371 | the numbers of the network |
| Validation | 18,828 | choosing between networks: size, training, how many to average |
| Test | 37,039 | the result, looked at once, after the choice |
| of these, hard | 5,873 | no molecule of the reaction is in training or validation |
| RDB7 | 11,447 | second test: another collection, higher level of theory; 479 reactions that also occur in the other parts were left out |

A number made from the molecules of a reaction decides its part, so copies always stay together. A second comparison of the reactions as graphs, forward and backward, found none in two parts. Two simpler models were trained and scored on the same parts.

| Barrier, median error in kcal/mol | Validation | Test | Hard | RDB7 |
|---|---:|---:|---:|---:|
| Rules and statistics (1.2.0) | 7.5 | 8.4 | 10.3 | 8.6 |
| Linear model on bonds and bond changes | 8.3 | 8.3 | 9.8 | 12.2 |
| Small network on the same input | 5.6 | 5.7 | 7.1 | 12.0 |
| **Graph network (1.3.0)** | **2.9** | **2.9** | **3.6** | **4.9** |

| Reaction energy, median error in kcal/mol | Validation | Test | Hard | RDB7 |
|---|---:|---:|---:|---:|
| Rules and statistics (1.2.0) | 5.7 | 5.9 | 6.5 | 6.8 |
| Linear model on bonds and bond changes | 2.4 | 2.4 | 3.6 | 4.8 |
| Small network on the same input | 2.8 | 2.9 | 4.3 | 5.6 |
| **Graph network (1.3.0)** | **1.1** | **1.1** | **1.8** | **3.1** |

Mean errors of the barrier are larger, 4.9 on the test and 6.9 on RDB7: 3 % and 6 % of the barriers are wrong by more than 20 kcal/mol. The rules of 1.2.0 give no number for 5 % of the test reactions and 10 % of RDB7; these are missing from their row.

**Large molecules did not become better.** The 143 reactions of BH9 have 39 atoms in the median, those of the training 17. There the mean error of the barrier is 9.5 kcal/mol (9.3 before) and of the energy 11.5 (11.5). Without the limit of ten atoms the network was worse than the rules, 15.6 for the barrier. The limit comes from the size of the training reactions, but it was set after looking at BH9.

**Negative ions in water.** What neutral molecules in the gas phase teach does not hold here, because an ion has to give up its water first. The barriers start from measured rate constants at 25 °C: methyl halides, epoxide, esters, amides, carbamates and phosphates with hydroxide ([Mabey and Mill 1978](https://doi.org/10.1063/1.555572)), 2,4-dinitrofluorobenzene with hydroxide ([Anal. Sci. 1998, 14, 121](https://doi.org/10.2116/analsci.14.121)), and the constants of Swain and Scott for other ions. The program adds the effect of leaving group, branching and neighbouring groups. 

| Measured barriers | Reactions | Mean error, 1.2.0 | Mean error, 1.3.0 | Largest |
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

**Test.** One reaction in ten, 37,039 in all, was kept aside by a number made from its molecules. It was never learned from. The errors of the distances in the README are the errors on these.

## One reaction from start to end

Allyl vinyl ether to 4-pentenal, `C=COCC=C>>C=CCCC=O`. You can follow every number.

1. **Bonds.** O3–C4 breaks, C1–C6 forms.
2. **Reaction energy by the rules.** Gained: 2 C–C (−90.6 each), 1 C=O (−181.9), 1 hydrogen on C=O (+3.7). Lost: 2 C–O (−91.8 each), 1 C=C (−161.9), 1 oxygen on C=C (+0.8). Together **−14.7 kcal/mol**.
3. **Rule.** For six electrons that move around a ring, the rule is a barrier of 38 kcal/mol without gain or loss of energy. The equation of Marcus gives 38 × (1 − 14.7/(4 × 38))² = **31.0**.
4. **Known reactions.** The closest pattern in the collection, `+v^x^v: C-O > C-C`, has 5 reactions. Their line gives **21.7** at −14.7 kcal/mol.
5. **Both together.** (5 × 21.7 + 1 × 31.0)/6 = **23.2**. This is what the rules say, and what 1.2.0 showed. They still give the number where the network does not apply.
6. **Network.** All atoms are neutral and there are fewer than ten heavy ones, so the network gives the numbers: barrier **28.0**, energy −18.4 kcal/mol, with an expected error of 2.6. The window shows 28. The two other mechanisms come out at 45 and 65, so this one is recommended. A calculation with ωB97X-D in water gave 29.1 (free energy, see the [README](../README.md#test-runs)).
7. **Transition state.** In the same 5 reactions the breaking C–O bond is 2.02 Å long and the forming C–C bond 2.36 Å (medians). The model is built with these lengths.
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

The papers and the data do different things. The numbers were learned from the two collections of calculated reactions, starting from textbook values. The papers are for reading; nothing was learned from them.

- **Source.** A list of 45 papers in the program (`PAPERS` in [`__init__.py`](../findmechanism/__init__.py)): 26 on kinds of reactions and 19 on methods. The kind of the step decides which ones are shown. The program never makes up a reference, and says so if no paper fits.
- **Are they real?** Each entry was compared with the record of its DOI at Crossref: authors, title, journal, year, volume, pages. The records are in [`findmechanism_papers.json`](../findmechanism/findmechanism_papers.json). The unit tests compare the list with them, so that a wrong entry stops the tests.
- **Retracted?** None is marked so at Crossref or OpenAlex (29 December 2026).
- **Do they fit?** The sentence beside a paper was compared with its abstract where one was at hand (14 papers, for one of them also with its published input), and otherwise with the title (12) (`note_from` in the same file).
- **Look again:** `findmechanism --check-papers` asks Crossref for all of them, in about a minute. It sends only the DOIs.

## The collections that were looked at

| Collection | What it was used for |
|---|---|
| RGD1, Reaction-QM | learning, and testing on the part kept aside |
| Transition1x, RDB7, QMrxn20, BH9 | tests only |
| ioChem-BD, PLUMED-NEST, M-CSA, RxnSolvKSE, GROMACS–CP2K QM/MM dataset, the manuals | comparison, keywords, links |
| Grambow and co-workers | the same reactions as in Transition1x and RDB7, which are used for the tests |
| OMol25 | not used: opens only with an account, and holds single structures instead of reactions |
| SPICE, tmQM, FreeSolv, CombiSolv, SolProp, EMLE data, BioExcel benchmark | not used: no reactions |
| OC20NEB | not used: metal surfaces |
| Open Reaction Database, ReactZyme, BioLiP2 | not used: no mechanisms or barriers |
| mech-USPTO-31k | not used yet: the product side lacks the molecules that leave |
| PMechDB | not used: no licence on its page |
| RDB7-Rad | not used: radicals |
| GMTKN55 | not used: RDB7 answers the same question with more reactions |

Provider, version, licence and address of each are in [`findmechanism_sources.json`](../findmechanism/findmechanism_sources.json) and on the page "Data" of the window. `findmechanism --check` makes all learned numbers again from the list of reactions and compares them to the last digit.
