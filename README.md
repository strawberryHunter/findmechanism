# FindMechanism

**Reaction mechanisms and ready QM/MM and DFT input from reactant and product**

Give it the reactant and the product of a reaction.

1. It recommends the **mechanism**: the possible ones, the most likely first, with papers on such reactions.
2. It recommends the **collective variable** to follow it with, with umbrella windows and walls.
3. If you want them, it writes the **input files**: **Gaussian** and **ORCA** for the single states (reactant, transition state, product, and their energies), **Amber** (QM/MM umbrella sampling) and **PLUMED** for the free energy.

Which algorithm and which data stand behind each step, with one reaction worked out by hand: [How it works](docs/HOW_IT_WORKS.md) ([한국어](docs/HOW_IT_WORKS_ko.md)).

**[See it in the browser](https://strawberryhunter.github.io/findmechanism/)**: four worked examples that can be turned and played, nothing to install.

[<img src="docs/video.png" width="360" alt="Play the video: a hiker in front of three mountains, one for each mechanism, 23, 45 and 59 kcal/mol high">](https://strawberryhunter.github.io/findmechanism/FindMechanism_video.mp4)

[Watch the video](https://strawberryhunter.github.io/findmechanism/FindMechanism_video.mp4) (30 seconds, no sound).

![FindMechanism in the browser](docs/window.png)

[한국어](#한국어) | Manual in Korean: [PDF](docs/FindMechanism_manual_ko.pdf), [slides](docs/FindMechanism_slides_ko.pptx)

## Install

```bash
pip install https://github.com/strawberryHunter/findmechanism/archive/refs/heads/main.zip
```

Python 3.8 or later. numpy and RDKit come with it. The download is about 47 MB, because the list of all reactions behind the numbers is included. Without installing, download the repository and write `python3 -m findmechanism` in its folder instead of `findmechanism`.

If pip stops with `externally-managed-environment` (Python from Homebrew on a Mac, or from a recent Linux system), give the program a folder of its own. The last line opens the window, also the next time.

```bash
python3 -m venv ~/findmechanism
~/findmechanism/bin/pip install --upgrade pip
~/findmechanism/bin/pip install https://github.com/strawberryHunter/findmechanism/archive/refs/heads/main.zip
~/findmechanism/bin/findmechanism
```

## Use

```bash
findmechanism                                        # the window in the browser
findmechanism "C=COCC=C>>C=CCCC=O" -o claisen        # a reaction as SMILES
findmechanism reactant.pdb product.sdf -o out        # structure files, one for a side or one for a molecule
findmechanism reaction.rxn -o out                    # one file with both sides
```

In the window, drop the files on the left, look at the mechanisms and press "Download input files". Nothing leaves the computer.

Files: pdb, sdf, mol, mol2, xyz, gro, cdxml, rxn, smi, input and output of Gaussian and ORCA. The atoms may be in any order. Missing hydrogens are added. A small molecule that was left out on one side (water, HCl, CO2 and the like) is added and mentioned. Atom map numbers in SMILES are used if both sides have them.

`-m 2` takes the second mechanism of the list, `--json` prints the result for other programs, `--help` shows all options.

## An example

```bash
findmechanism "C=COCC=C>>C=CCCC=O" -o claisen
```

```text
Mechanisms (highest point in kcal/mol, rough estimate)
  > 1  [3,3]-sigmatropic shift (Claisen)                                                           28
    2  Bond cleavage, then capture of the cation                                                   45   an intermediate may fall apart
    3  [1,3]-sigmatropic shift                                                                     65

Step 1: [3,3]-sigmatropic shift (Claisen)
  O3–C4 breaks, C1–C6 forms
  xi = d(O3–C4) − d(C1–C6)
  reactant -1.82, transition state about -0.34, product 1.58 Å
  39 windows from -2.00 to 1.80, K = 100
  5 known reactions with the same bonds on the same kind of ring or chain: 12 to 20 kcal/mol
  paper: Vance, Rondan, Houk et al., J. Am. Chem. Soc. 1988, 110, 2314–2315, doi:10.1021/ja00215a059
  paper: Wiest, Black, Houk, J. Am. Chem. Soc. 1994, 116, 10336–10337, doi:10.1021/ja00101a078
  paper: Raucci, Rizzi, Parrinello, J. Phys. Chem. Lett. 2022, 13, 1424–1430, doi:10.1021/acs.jpclett.1c03993
  paper: Chandrasekhar, Smith, Jorgensen, J. Am. Chem. Soc. 1985, 107, 154–163, doi:10.1021/ja00287a028
  wall: d(O3–C4) + d(C1–C6) <= 5.10
  wall: d(C1–H7) <= 1.25
  wall: d(C1–H8) <= 1.25
  wall: d(C4–H10) <= 1.25
  wall: d(C4–H11) <= 1.25
  wall: d(C6–H13) <= 1.25
  wall: d(C6–H14) <= 1.25
  wall: d(C2–H9) <= 1.25
  wall: d(C5–H12) <= 1.25

132 files in examples/claisen
```

Everything it wrote is in [`examples/claisen`](examples/claisen). Its [README](examples/claisen/README.md) says in which order to run the calculations and lists the papers.

| Folder | Content |
|---|---|
| [`amber`](examples/claisen/amber) | building of the system, equilibration, pull, 39 windows, free energy with error; `bash run_all.sh` does it all |
| [`gaussian`](examples/claisen/gaussian) | minima, scan, transition state, reaction path, energies of the three states, `barrier.py` |
| [`orca`](examples/claisen/orca) | minima, NEB-TS, reaction path, energies of the three states, `barrier.py` |
| [`plumed`](examples/claisen/plumed) | the same variable and walls for umbrella sampling and metadynamics |
| [`structures`](examples/claisen/structures) | the model of the path from reactant to product |

Structure files to try are in [`examples/files`](examples/files): `findmechanism examples/files/diels-alder_reactant.pdb examples/files/diels-alder_product.sdf`.

## What it does

1. Finds which bonds break and form.
2. Tries the orders in which this can happen: at once, in steps, with a water molecule or a side chain that carries protons. The recommended one comes first: the lowest estimated barrier, unless an intermediate of it may fall apart or more bonds change than necessary. The others follow by their highest points.
3. Builds reactant, transition state and product for every step.
4. Chooses a collective variable, the range and spacing of the umbrella windows, and walls against side reactions.
5. Gives papers on this kind of reaction with DOI, and calculated reactions with the same bond changes, with their numbers and barriers. If the collection has nothing, it says so.
6. Writes the files. The Amber calculation puts the model of the transition state into the water and pulls from there to both ends, so the shape that was chosen (chair or boat) is the one that is calculated. `README.md` in the output gives the order of the calculations.

Settings for the programs on your computer can be kept in `~/.config/findmechanism/settings.sh`; the file is copied into every output.

## An enzyme or another system of your own

With `--atoms` the restraints use the numbers of the atoms in your topology, and no new system is built:

    findmechanism active_R.xyz active_P.xyz --atoms 4101,4117,... --mask ":35,78,210" --qmcharge -1 -o out

Put `sys.parm7` and `start.rst7` into `out/amber/`. The two structures hold the reacting molecules and side chains only, 300 atoms at most.

## Where the numbers come from

| Data set | Provided by | Licence | Learned | Kept aside | Left out |
|---|---|---|---:|---:|---:|
| [RGD1](https://doi.org/10.6084/m9.figshare.21066901) | figshare, Savoie group, Purdue University | CC BY 4.0 | 159,239 | 17,550 | 109 |
| [Reaction-QM](https://doi.org/10.5281/zenodo.18551029) | Zenodo, Lee, Kang, Kang and co-workers | CC BY 4.0 | 175,960 | 19,489 | 4,441 |

Both hold reactions of neutral molecules in the gas phase at B3LYP-D3/TZVP. Learning means counting and averaging by the kind of bond change, at four levels from the whole ring or chain down to the pairs of elements, and a fit of bond energies that starts from textbook values. Which intermediates hold was learned from 10,401 of them, proposed by the program for training reactions and optimised with GFN2-xTB in water. One reaction in ten, chosen by a number made from its molecules, was kept aside and served only as a test; copies of a reaction are therefore never on both sides.

A graph network gives the energies and barriers of reactions without ions, and the lengths of the changing bonds in the transition state. It learned from 310,707 of these reactions and from seven smaller collections:

| Data set, for the network only | Provided by | Licence | What it adds | Learned | Validation | Test |
|---|---|---|---|---:|---:|---:|
| [RDB7](https://doi.org/10.5281/zenodo.6618262) | Zenodo, Green group, MIT | CC BY 4.0 | CCSD(T)-F12, a better level of theory | 10,091 | 657 | 1,178 |
| [Dipolar cycloadditions](https://doi.org/10.6084/m9.figshare.21707888) | figshare, Coley group, MIT | CC BY 4.0 | dipoles, up to 50 atoms other than hydrogen | 3,744 | 527 | 998 |
| [RGD1 with substituents](https://doi.org/10.6084/m9.figshare.32903798) | figshare, Savoie group, Purdue University | CC BY 4.0 | up to 23 atoms other than hydrogen | 2,896 | 298 | 244 |
| [RDB7-Rad](https://doi.org/10.5281/zenodo.8199849) | Zenodo, Green group, MIT | CC BY 4.0 | radicals | 813 | 103 | 227 |
| [RDB19-Rad](https://doi.org/10.5281/zenodo.11493786) | Zenodo, Green group, MIT | CC BY 4.0 | larger radicals, two molecules that react | 4,774 | 291 | 535 |
| [Diels–Alder reactions](https://doi.org/10.6084/m9.figshare.29118509) | figshare, Ferrer, Stuyver and co-workers | CC BY 4.0 | dienes with substituents, natural products | 17,292 | 2,698 | 4,918 |
| [BorylXAT-DB](https://doi.org/10.5281/zenodo.21348836) | Zenodo, BorylXAT-DB contributors | CC BY 4.0 | radicals that take chlorine from carbon | 7,612 | 445 | 923 |

For the energies it also learned 573,462 molecules and radicals ([G4(MP2) energies of GDB-9](https://doi.org/10.5281/zenodo.17202891), and [BDE-db and QMugs as prepared by Deng and Stuyver](https://doi.org/10.6084/m9.figshare.27262947)) and the strength of 109,589 bonds ([BDE-db2](https://doi.org/10.6084/m9.figshare.19367051)), all CC BY 4.0. Molecules that occur in a validation or test reaction were left out.

Four more collections served only as tests: Transition1x (MIT), QMrxn20 and BH9 (licences that do not allow more), and 282 transfers of a hydrogen atom ([Isegawa](https://doi.org/10.5281/zenodo.21290742), CC BY 4.0). The papers of all of them are under [References](#references). The page "Data" in the window lists every source with licence and result, and those that were looked at and not used, with the reason.

### How to check it

- [`findmechanism_records.csv.gz`](findmechanism/findmechanism_records.csv.gz) names all 376,788 reactions with their numbers in the original files, what each was used for, and why some were left out. In the window, "Show them" lists the reactions behind the numbers of a step.
- `findmechanism --check` makes the numbers of the tool again from this list, compares them to the last digit, and repeats the test. The button "Check now" on the page "Data" does the same. Half a minute.
- `findmechanism --check FOLDER` with the original files also compares their MD5 sums with those of the providers and calculates 600 reactions chosen by chance again. It needs h5py and four minutes. `python3 findmechanism/data/training.py` tells where the files belong.
- `python3 findmechanism/data/intermediates.py` (needs [tblite](https://tblite.readthedocs.io)) repeats the optimisation of the intermediates; the results are in [`findmechanism_intermediates.csv.gz`](findmechanism/findmechanism_intermediates.csv.gz).
- `python3 findmechanism/data/outside.py` (in the repository) repeats the tests on the other collections, and `network.py` in the same folder makes the network again and scores it (its first lines tell how).

## How far to trust it

The ranking is an estimate. It is there to choose what to calculate, and does not replace the calculation.

| Median error on reactions that were not learned | Rules and textbook values | 1.2.0 | 1.3.0 | 1.4.0 | 1.5.0 |
|---|---:|---:|---:|---:|---:|
| Distance in the transition state | 0.26 Å | 0.14 Å | 0.14 Å | 0.09 Å | 0.09 Å |
| Reaction energy, small molecules (37,039), kcal/mol | 14.1 | 5.9 | 1.0 | 1.1 | 1.0 |
| Barrier, small molecules (37,039) | 21.3 | 8.4 | 2.9 | 2.9 | 2.9 |
| Barrier, no molecule of the reaction was learned from (5,891) | | 10.3 | 3.6 | 3.7 | 3.8 |
| Barrier at a better level of theory, RDB7 (1,178) | | | 4.5 | 1.6 | 1.5 |
| Barrier, cycloadditions of dipoles (998) | | | 6.8, only 73 answered | 2.4 | 2.3 |
| Barrier, small radicals (227) | | | 13.9 | 4.7 | 3.8 |
| Barrier, small reactions with substituents (244) | | | 5.2 | 4.5 | 4.2 |
| Barrier, larger radicals (535) | | | | 4.4 | 0.6 |
| Barrier, Diels–Alder reactions (313) | | | | 6.9 | 4.8 |

[How the accuracy was raised, what it cost, and what is still weak](https://strawberryhunter.github.io/findmechanism/accuracy.html).

- The network learned from 357,929 reactions, was chosen on 23,847 others, and was scored on 46,062. The small molecules in the test were scored for the third time, the parts that came with 1.4.0 for the second, the new ones for the first, except the larger radicals: they were scored again after the level of theory for them was changed (2.6, then 0.6). [The split, and what was tried](docs/HOW_IT_WORKS.md#what-learned-means-here).
- The gain of 1.5.0 is in radicals and in reaction energies. Small molecules, dipoles and RDB7 stayed almost where they were.
- BH9 was never learned. On its 153 reactions of radicals the mean error of the barrier fell from 6.9 to 4.3 kcal/mol. On the 143 neutral ones it stayed at 7.2, while the energies improved from 10.5 to 8.2: Diels–Alder reactions and Claisen and Cope rearrangements are better, ring openings are worse (8.6 → 11.1). Most of BH9 was looked at while the versions were made.
- On 282 transfers of a hydrogen atom from another source, never learned, the mean error fell from 7.6 to 6.1 kcal/mol with the new network, and was 6.6 after the level of theory for larger radicals was changed.
- The barriers of the larger radicals and of the chlorine transfers come from density functionals, those of RDB7 and the small radicals from CCSD(T)-F12. The test reactions share molecules with the learned ones, so for a new kind of molecule expect more.
- The mean error is larger than the median: 4.8 kcal/mol for small molecules, 3.3 for RDB7, 7.3 for small radicals.
- Bond changes from the bare molecules: right at the first place for 90.1 % of 1,000 reactions kept aside and for 94.9 % of 965 reactions of RDB7. The misses have five or six bond changes, where a way with fewer exists.
- Collective variable: along the paths of 3,000 reactions kept aside it rises to the end in 99.3 %, and in 2.8 % a reacting bond moves by more than 0.5 Å while the variable stands still. With a single distance that happens in 82.0 %.
- The learned values belong to the gas phase. Water changes the barriers of neutral reactions by 2.7 kcal/mol (median of 26,438 reactions, [Chung and Green 2024](https://doi.org/10.1039/D3SC05353A)), as much as the error of the estimate. The calculation that follows contains the water.
- Steps of negative ions in water (SN2, E2, hydroxide with esters, amides, phosphates and activated rings) start from measured rate constants. On 13 measured barriers that were kept away from the rule the mean error is 0.9 kcal/mol, the largest 2.7 ([how it was tested](docs/HOW_IT_WORKS.md#what-learned-means-here)). Other charged steps use pKa values and textbook barriers. What was learned from neutral molecules is not used for ions.
- Metals are not handled as reacting atoms. Barriers of strained cages can be far off.

### Are the states possible structures?

Reactions that were not learned go through the whole program, from plain SMILES to the last structure. [How it was checked, and all results](https://strawberryhunter.github.io/findmechanism/verification.html).

| | 1.1.0 | 1.2.0 |
|---|---:|---:|
| No 3D structure, or the program stopped | 9.2 % | 0.1 % |
| A state with an impossible number of electrons | 3.0 % | 0.1 % |
| Any fault in a structure, its electrons or its handedness | 19.3 % | 0.8 % |
| The recommended mechanism is the one step of the data | 13 % | 39 % |

Counted over 9,216 reactions for 1.1.0 and 37,038 for 1.2.0, all that were kept aside but one without SMILES in the original. Later versions estimate other energies, so another mechanism can come first; 4,015 of the same reactions were checked again with each of them. 0.8 % have a fault with 1.5.0 (0.9 % with 1.2.0), and the recommended mechanism is the one step of the data in 38 % (38 %).

- A possible structure may still fall apart. In GFN2-xTB, 95 % of the states without charges keep their bonds, and 44 % of those with charged atoms, mostly intermediates. The program warns when it expects this.
- From the model of the transition state, a search reached a real one in 83 % of the cases for the step of the data, and in 64 % for the recommended mechanism (1.2.0). It joined the right two sides for the step of the data in 53 % of the cases with 1.3.0, in 56 % with 1.4.0 and in 58 % with 1.5.0, about 560 searches each. Check with an IRC what it joins.
- The scripts are in [`checks`](checks).

### Test runs

The Amber input was run with short windows, in water, with DFTB3. The input for ORCA and PLUMED was not run, and neither was Gaussian itself. The Gaussian input of one example was checked with another program, as shown below the table.

| Reaction | Free energy barrier, kcal/mol | To compare |
|---|---:|---|
| Chorismate to prephenate, chair | 16.8 ± 0.3 (20 ps) | 17.6 and 17.8 with windows of 60 ps |
| The same, boat | 22.2 ± 0.4 (10 ps) | 21.7 with windows of 60 ps |
| Chloride + bromomethane | 27.2 ± 0.4 (10 ps) | 26.7 ± 0.4 with a pull from the reactant |
| Methyl acetate + hydroxide | 26.5 ± 0.4 (20 ps) | 18.5 measured ([Mabey and Mill 1978](https://doi.org/10.1063/1.555572)). DFTB3 is too high for a free hydroxide; the tool says so |

Allyl vinyl ether to 4-pentenal ([`examples/claisen/gaussian`](examples/claisen/gaussian)): the steps of the Gaussian input were followed with PySCF 2.15 and geomeTRIC, with the same structures, ωB97X-D/6-31+G(d,p), SMD water, and def2-TZVPP single points.

- The guess of version 1.2.0 with the reacting bonds held (O–C 2.03, C–C 2.36 Å) led to a transition state at 1.92 and 2.31 Å with one imaginary frequency, 526i cm⁻¹.
- From there the structure ran down to the reactant on one side and to the product on the other. These were plain optimisations in place of the IRC.
- Free energy barrier 29.1 kcal/mol, reaction free energy −22.0 kcal/mol (298 K). The quick estimate of the tool is 27 (28 in 1.3.0, 23 before).
- The scan (`2_scan`) and the QST3 alternative were not tried. Whether Gaussian accepts every line can only be seen by running Gaussian. The keywords were compared with its manual, and as a result `4_ts.gjf` now builds new coordinates, so that the bonds held in the step before cannot stay held.
- The product first stopped at a point with one imaginary frequency (99i cm⁻¹). A small push along that motion and a second optimisation removed it. Check the frequencies of your own minima; `barrier.py` complains about this too.

A pull that starts at the reactant lost the chair in water and gave the barrier of the boat, 23.4. The default is therefore a pull from the transition state to both ends, with 30 ps for a window.

## Are the papers real?

The program recommends papers only from a [fixed list of 45](findmechanism/findmechanism_papers.json) that is part of the program. It chooses by the kind of step and never makes up a reference. Each entry (authors, title, journal, year, volume, pages) was compared with the record of its DOI at Crossref, where publishers register their papers, and none is marked as retracted at Crossref or OpenAlex (29 December 2026). Look them all up again with

    findmechanism --check-papers

It sends only the DOIs. That a paper is real does not mean that it fits your case. The list says whether the sentence beside a paper was compared with its abstract or only with its title.

## Tests

    python3 -m unittest discover -s tests

## References

Please cite the data sets together with the program if you use its numbers. The authors, titles and pages below were taken from the records of Crossref and DataCite.

**Learned: reactions**

- **RGD1.** Zhao, Q.; Vaddadi, S. M.; Woulfe, M.; Ogunfowora, L. A.; Garimella, S. S.; Isayev, O.; Savoie, B. M. Comprehensive exploration of graphically defined reaction spaces. *Sci. Data* **2023**, 10, 145. [10.1038/s41597-023-02043-z](https://doi.org/10.1038/s41597-023-02043-z)
- **Reaction-QM.** Lee, K.; Kang, S.; Kang, B.; Son, W.-J.; Lee, S.; Kim, D. S.; Kim, W. Y. A Comprehensive Dataset of Chemical Reactions Covering Second and Third Row Elements with Million-Scale Quantum Chemical Calculations. *Sci. Data* **2026**, 13, 983. [10.1038/s41597-026-07325-w](https://doi.org/10.1038/s41597-026-07325-w)
- **RGD1 with substituents.** Singla, V.; Sterbis, E. G.; Kapuscinski, K. L.; Savoie, B. M. Systematic Expansion of Chemical Reaction Space from Graph-Based Model Reactions. ChemRxiv **2026**. [10.26434/chemrxiv.15005787/v2](https://doi.org/10.26434/chemrxiv.15005787/v2)
- **Dipolar cycloadditions.** Stuyver, T.; Jorner, K.; Coley, C. W. Reaction profiles for quantum chemistry-computed [3 + 2] cycloaddition reactions. *Sci. Data* **2023**, 10, 66. [10.1038/s41597-023-01977-8](https://doi.org/10.1038/s41597-023-01977-8)
- **RDB7.** Spiekermann, K.; Pattanaik, L.; Green, W. H. High accuracy barrier heights, enthalpies, and rate coefficients for chemical reactions. *Sci. Data* **2022**, 9, 417. [10.1038/s41597-022-01529-6](https://doi.org/10.1038/s41597-022-01529-6)
- **RDB7-Rad.** Spiekermann, K. RDB7-Rad. Zenodo **2023**. [10.5281/zenodo.8199849](https://doi.org/10.5281/zenodo.8199849)
- **RDB19-Rad.** Spiekermann, K. A.; Dong, X.; Menon, A.; Green, W. H.; Pfeifle, M.; Sandfort, F.; Welz, O.; Bergeler, M. Accurately Predicting Barrier Heights for Radical Reactions in Solution Using Deep Graph Networks. *J. Phys. Chem. A* **2024**, 128, 8384–8403. [10.1021/acs.jpca.4c04121](https://doi.org/10.1021/acs.jpca.4c04121)
- **Diels–Alder reactions.** Ferrer, M.; Deng, B.; Alfonso-Ramos, J. E.; Stuyver, T. Screening Diels–Alder reaction space to identify candidate reactions for self-healing polymer applications. *Digital Discovery* **2025**, 4, 3400–3410. [10.1039/d5dd00340g](https://doi.org/10.1039/d5dd00340g)
- **BorylXAT-DB.** Li, J.-Q.; Zhang, S.-Q.; Zhao, Q.; Liu, D.-G.; Lu, X.; Wang, Y.-F.; Fu, Y.; Hong, X. BorylXAT-DB: a transition-state database for boryl-radical-mediated chlorine atom transfer. *Digital Discovery* **2026**, 5, 3863–3870. [10.1039/d6dd00330c](https://doi.org/10.1039/d6dd00330c)

**Learned: energies of molecules and strengths of bonds**

- **GDB-9 at G4(MP2).** Narayanan, B.; Redfern, P. C.; Assary, R. S.; Curtiss, L. A. Accurate quantum chemical energies for 133 000 organic molecules. *Chem. Sci.* **2019**, 10, 7449–7455. [10.1039/c9sc02834j](https://doi.org/10.1039/c9sc02834j) Files used: Lee, S.; Dieng, A. B. GDB-9-G4(MP2) and VQM24 Data and Models. Zenodo **2025**. [10.5281/zenodo.17202891](https://doi.org/10.5281/zenodo.17202891)
- **BDE-db.** St. John, P. C.; Guan, Y.; Kim, Y.; Etz, B. D.; Kim, S.; Paton, R. S. Quantum chemical calculations for over 200,000 organic radical species and 40,000 associated closed-shell molecules. *Sci. Data* **2020**, 7, 244. [10.1038/s41597-020-00588-x](https://doi.org/10.1038/s41597-020-00588-x)
- **QMugs.** Isert, C.; Atz, K.; Jiménez-Luna, J.; Schneider, G. QMugs, quantum mechanical properties of drug-like molecules. *Sci. Data* **2022**, 9, 273. [10.1038/s41597-022-01390-7](https://doi.org/10.1038/s41597-022-01390-7)
- **BDE-db and QMugs as formation energies.** Deng, B.; Stuyver, T. Graph-Based Deep Learning Models for Thermodynamic Property Prediction: The Interplay between Target Definition, Data Distribution, Featurization, and Model Architecture. *J. Chem. Inf. Model.* **2025**, 65, 649–659. [10.1021/acs.jcim.4c02014](https://doi.org/10.1021/acs.jcim.4c02014)
- **BDE-db2.** S. V., S. S.; Kim, Y.; Kim, S.; St. John, P. C.; Paton, R. S. Expansion of bond dissociation prediction with machine learning to medicinally and environmentally relevant chemical space. *Digital Discovery* **2023**, 2, 1900–1910. [10.1039/d3dd00169e](https://doi.org/10.1039/d3dd00169e)

**Tests only, never learned**

- **Transition1x.** Schreiner, M.; Bhowmik, A.; Vegge, T.; Busk, J.; Winther, O. Transition1x – a dataset for building generalizable reactive machine learning potentials. *Sci. Data* **2022**, 9, 779. [10.1038/s41597-022-01870-w](https://doi.org/10.1038/s41597-022-01870-w)
- **QMrxn20.** von Rudorff, G. F.; Heinen, S. N.; Bragato, M.; von Lilienfeld, O. A. Thousands of reactants and transition states for competing E2 and SN2 reactions. *Mach. Learn.: Sci. Technol.* **2020**, 1, 045026. [10.1088/2632-2153/aba822](https://doi.org/10.1088/2632-2153/aba822)
- **BH9.** Prasad, V. K.; Pei, Z.; Edelmann, S.; Otero-de-la-Roza, A.; DiLabio, G. A. BH9, a New Comprehensive Benchmark Data Set for Barrier Heights and Reaction Energies: Assessment of Density Functional Approximations and Basis Set Incompleteness Potentials. *J. Chem. Theory Comput.* **2022**, 18, 151–166. [10.1021/acs.jctc.1c00694](https://doi.org/10.1021/acs.jctc.1c00694)
- **Hydrogen atom transfers.** Isegawa, M. Dataset for Hydrogen Atom Transfer Activation Barrier Prediction. Zenodo **2026**. [10.5281/zenodo.21290742](https://doi.org/10.5281/zenodo.21290742)

**Measured values and small benchmarks behind the rules**

- **Rate constants of hydrolysis.** Mabey, W.; Mill, T. Critical review of hydrolysis of organic compounds in water under environmental conditions. *J. Phys. Chem. Ref. Data* **1978**, 7, 383–415. [10.1063/1.555572](https://doi.org/10.1063/1.555572)
- **2,4-Dinitrofluorobenzene with hydroxide.** Kong, Y.-T.; Imabayashi, S.-i.; Kakiuchi, T. Electrochemical Study of the SN2 Reaction of 1-p-Toluenesulfonyl-2,4-dinitronaphthalene with Hydroxide Ions at the Nitrobenzene-Water Interface. *Anal. Sci.* **1998**, 14, 121–125. [10.2116/analsci.14.121](https://doi.org/10.2116/analsci.14.121) (its abstract gives the value for 2,4-dinitrofluorobenzene)
- **Nucleophiles.** Swain, C. G.; Scott, C. B. Quantitative Correlation of Relative Rates. Comparison of Hydroxide Ion with Other Nucleophilic Reagents toward Alkyl Halides, Esters, Epoxides and Acyl Halides. *J. Am. Chem. Soc.* **1953**, 75, 141–147. [10.1021/ja01097a041](https://doi.org/10.1021/ja01097a041)
- **BH76, from GMTKN55.** Goerigk, L.; Hansen, A.; Bauer, C.; Ehrlich, S.; Najibi, A.; Grimme, S. A look at the density functional theory zoo with the advanced GMTKN55 database for general main group thermochemistry, kinetics and noncovalent interactions. *Phys. Chem. Chem. Phys.* **2017**, 19, 32184–32215. [10.1039/c7cp04913g](https://doi.org/10.1039/c7cp04913g)
- **Effect of water on barriers.** Chung, Y.; Green, W. H. Machine learning from quantum chemistry to predict experimental solvent effects on reaction rates. *Chem. Sci.* **2024**, 15, 2410–2424. [10.1039/d3sc05353a](https://doi.org/10.1039/d3sc05353a)

**Methods**

- **Molecules as text.** Weininger, D. SMILES, a chemical language and information system. 1. Introduction to methodology and encoding rules. *J. Chem. Inf. Comput. Sci.* **1988**, 28, 31–36. [10.1021/ci00057a005](https://doi.org/10.1021/ci00057a005)
- **Numbering of atoms.** Morgan, H. L. The Generation of a Unique Machine Description for Chemical Structures—A Technique Developed at Chemical Abstracts Service. *J. Chem. Doc.* **1965**, 5, 107–113. [10.1021/c160017a018](https://doi.org/10.1021/c160017a018)
- **Smallest number of bond changes.** Jochum, C.; Gasteiger, J.; Ugi, I. The Principle of Minimum Chemical Distance (PMCD). *Angew. Chem. Int. Ed. Engl.* **1980**, 19, 495–505. [10.1002/anie.198004953](https://doi.org/10.1002/anie.198004953)
- **Additivity of energies.** Benson, S. W.; Cruickshank, F. R.; Golden, D. M.; Haugen, G. R.; O'Neal, H. E.; Rodgers, A. S.; Shaw, R.; Walsh, R. Additivity rules for the estimation of thermochemical properties. *Chem. Rev.* **1969**, 69, 279–324. [10.1021/cr60259a002](https://doi.org/10.1021/cr60259a002)
- **Equation of Marcus.** Cohen, A. O.; Marcus, R. A. Slope of free energy plots in chemical kinetics. *J. Phys. Chem.* **1968**, 72, 4249–4256. [10.1021/j100858a052](https://doi.org/10.1021/j100858a052)
- **Networks that pass messages.** Gilmer, J.; Schoenholz, S. S.; Riley, P. F.; Vinyals, O.; Dahl, G. E. Neural Message Passing for Quantum Chemistry. arXiv **2017**. [10.48550/arxiv.1704.01212](https://doi.org/10.48550/arxiv.1704.01212)
- **Reaction as one graph, before and after.** Heid, E.; Green, W. H. Machine Learning of Reaction Properties via Learned Representations of the Condensed Graph of Reaction. *J. Chem. Inf. Model.* **2022**, 62, 2101–2110. [10.1021/acs.jcim.1c00975](https://doi.org/10.1021/acs.jcim.1c00975)
- **GFN2-xTB.** Bannwarth, C.; Ehlert, S.; Grimme, S. GFN2-xTB—An Accurate and Broadly Parametrized Self-Consistent Tight-Binding Quantum Chemical Method with Multipole Electrostatics and Density-Dependent Dispersion Contributions. *J. Chem. Theory Comput.* **2019**, 15, 1652–1671. [10.1021/acs.jctc.8b01176](https://doi.org/10.1021/acs.jctc.8b01176)
- **ALPB water.** Ehlert, S.; Stahn, M.; Spicher, S.; Grimme, S. Robust and Efficient Implicit Solvation Model for Fast Semiempirical Methods. *J. Chem. Theory Comput.* **2021**, 17, 4250–4261. [10.1021/acs.jctc.1c00471](https://doi.org/10.1021/acs.jctc.1c00471)
- **PySCF.** Sun, Q.; Zhang, X.; Banerjee, S.; Bao, P.; Barbry, M.; Blunt, N. S.; Bogdanov, N. A.; Booth, G. H.; Chen, J.; Cui, Z.-H.; et al. Recent developments in the PySCF program package. *J. Chem. Phys.* **2020**, 153, 024109. [10.1063/5.0006074](https://doi.org/10.1063/5.0006074)
- **geomeTRIC.** Wang, L.-P.; Song, C. Geometry optimization made simple with translation and rotation coordinates. *J. Chem. Phys.* **2016**, 144, 214108. [10.1063/1.4952956](https://doi.org/10.1063/1.4952956)

## Licence

The code is under the [MIT licence](LICENSE). The learned numbers (`findmechanism_library.json`, `findmechanism_network.npz`) and the list of reactions (`findmechanism_records.csv.gz`) were made from the data sets named as learned under [References](#references). All of these are CC BY 4.0, and so are the three files made from them.

## 한국어

설치하지 않고 예제 네 개를 먼저 볼 수 있다: [데모](https://strawberryhunter.github.io/findmechanism/ko.html), [30초 영상](https://strawberryhunter.github.io/findmechanism/FindMechanism_video.mp4)

반응물과 생성물을 넣으면 반응 mechanism과 collective variable을 추천하고, 관련 논문(DOI)을 보여 준다. 필요하면 상태 하나하나를 계산할 Gaussian, ORCA input과 free energy를 구할 Amber, PLUMED input까지 만들어 준다. 어떤 알고리즘이 어떤 데이터를 써서 이런 답을 내는지는 [작동 원리](docs/HOW_IT_WORKS_ko.md)에, 그 데이터와 방법의 원논문은 [References](#references)에 있다.

1. 설치: `pip install https://github.com/strawberryHunter/findmechanism/archive/refs/heads/main.zip`
2. 실행: 터미널에서 `findmechanism` 을 치면 브라우저에 창이 열린다.
3. 반응물과 생성물 파일(pdb, sdf, mol2, xyz, SMILES 등)을 끌어다 놓는다.
4. 추천된 메커니즘과 변수를 보고 "Download input files" 를 누른다.

설치부터 barrier를 읽기까지 예제 하나를 따라 하는 [사용 설명서(PDF, 12쪽)](docs/FindMechanism_manual_ko.pdf)와 [발표용 슬라이드(PPTX, 14장)](docs/FindMechanism_slides_ko.pptx)가 있다.

추천된 상태들이 실제로 가능한 구조인지 학습하지 않은 반응으로 검사했다. 방법과 결과는 [검증 페이지](https://strawberryhunter.github.io/findmechanism/verification_ko.html)에 있다. 버전마다 정확도를 어떻게 올렸고 아직 어디가 약한지는 [정확도 페이지](https://strawberryhunter.github.io/findmechanism/accuracy_ko.html)에 정리했다.

순위와 에너지는 무엇을 계산할지 고르기 위한 추정값이다. 실제 값은 받은 입력 파일로 계산해서 얻는다.
