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
| Energy of every state | Sum of the values of bonds and groups (additivity, as by Benson); pKa values for charges | 144 values fitted to 292,957 reactions of RGD1 and Reaction-QM |
| Barrier of every step | Equation of Marcus, then moved toward the known reactions with the same bond changes | 335,199 reactions of RGD1 and Reaction-QM, in 103,242 patterns |
| Which mechanism is recommended? | The lowest barrier, where an intermediate that may fall apart counts against its mechanism, and so does every bond that changes beyond the fewest | 10,401 intermediates of training reactions, optimised with GFN2-xTB in water |
| Model of the transition state | Distance geometry from 24 starting structures; the changing bonds get their usual length in transition states | the same reactions, median lengths |
| Collective variable | Sum of the changing distances, plus for bonds that break, minus for bonds that form; the four that change most if there are more | rule chosen on 19,662 reaction paths of Reaction-QM, tested on 1,500 paths of Transition1x |
| Input files | Templates that follow the manuals | manuals of Gaussian, ORCA, Amber and PLUMED; transition state searches in ioChem-BD for the Gaussian keywords |
| Papers | Fixed list of papers for each kind of reaction | Crossref for every DOI, PLUMED-NEST for published input |

## What "learned" means here

There is no neural network. The learning is statistics that can be followed by hand.

**Patterns.** Every reaction is written as a pattern of its bond changes, at four levels. For the Claisen rearrangement:

| Level | Pattern | What it holds |
|---|---|---|
| ring or chain with neighbours | `C3+C3vC3^C4xO2^C3v` | elements, number of neighbours, + forms, x breaks, ^ becomes stronger, v becomes weaker |
| ring or chain | `C+CvC^CxO^Cv` | the same without the neighbours |
| shape and elements of the changing bonds | `+v^x^v: C-O > C-C` | |
| changing bonds only | `C-O > C-C` | |

For every pattern with at least three reactions the program keeps the number of reactions, the spread of the barriers, the line of the barrier against the reaction energy, and the median length of each changing bond in the transition state.

**Bond energies.** The values of 144 bonds and groups start from textbook values and are fitted to the calculated reaction energies by robust regression (iteratively reweighted least squares, 15 rounds, each reaction weighted by 1/max(error, 4 kcal/mol), with a term that holds a value at the textbook unless the data ask for more).

**Intermediates.** A mechanism with an intermediate that does not exist is wrong, even if its estimated barrier is low. So 10,401 intermediates that the program proposed for 3,705 training reactions were optimised with GFN2-xTB ([Bannwarth et al. 2019](https://doi.org/10.1021/acs.jctc.8b01176)) in water ([ALPB](https://doi.org/10.1021/acs.jctc.1c00471)). 28 % kept their bonds. From these a logistic regression learned how likely an intermediate is to hold, from its charged, open and unusual atoms and the distance between opposite charges. For the order of the mechanisms an intermediate that surely falls apart counts as 30 kcal/mol, one that holds as nothing, and each bond that changes beyond the fewest as 16. Both numbers were chosen on training reactions. The barriers that are shown do not contain them. Reactions that start from ions are left out of this, because all training reactions are neutral.

**Test.** One reaction in ten, 37,039 in all, was kept aside by a number made from its molecules. It was never learned from. The errors in the README are the errors on these.

## One reaction from start to end

Allyl vinyl ether to 4-pentenal, `C=COCC=C>>C=CCCC=O`. You can follow every number.

1. **Bonds.** O3–C4 breaks, C1–C6 forms.
2. **Reaction energy.** Gained: 2 C–C (−90.6 each), 1 C=O (−181.9), 1 hydrogen on C=O (+3.7). Lost: 2 C–O (−91.8 each), 1 C=C (−161.9), 1 oxygen on C=C (+0.8). Together **−14.7 kcal/mol**.
3. **Rule.** For six electrons that move around a ring, the rule is a barrier of 38 kcal/mol without gain or loss of energy. The equation of Marcus gives 38 × (1 − 14.7/(4 × 38))² = **31.0**.
4. **Known reactions.** The closest pattern in the collection, `+v^x^v: C-O > C-C`, has 5 reactions. Their line gives **21.7** at −14.7 kcal/mol.
5. **Both together.** (5 × 21.7 + 1 × 31.0)/6 = **23.2**. The window shows 23. The two other mechanisms come out at 45 and 59, so this one is recommended.
6. **Transition state.** In the same 5 reactions the breaking C–O bond is 2.02 Å long and the forming C–C bond 2.36 Å (medians). The model is built with these lengths.
7. **CV.** ξ = d(O3–C4) − d(C1–C6), from −1.82 Å in the reactant over −0.34 Å to 1.58 Å in the product, 39 windows.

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
