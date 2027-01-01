# [3,3]-sigmatropic shift (Claisen)

Made by FindMechanism 1.3.0. The ranking and all barriers here are estimates that serve to choose; the calculations below give the numbers.

## Mechanisms

| | Mechanism | Highest point, kcal/mol (estimate) |
|---|---|---|
| **chosen** | [3,3]-sigmatropic shift (Claisen) | 28 |
|  | Bond cleavage, then capture of the cation (an intermediate may fall apart) | 45 |
|  | [1,3]-sigmatropic shift | 65 |

## Step 1: [3,3]-sigmatropic shift (Claisen)

O3–C4 breaks, C1–C6 forms.

- Variable: ξ = d(O3–C4) − d(C1–C6). It rises steadily while one bond breaks and the other forms, whichever goes first.
- ξ goes from -1.82 (reactant) over about -0.34 (transition state) to 1.58 Å (product).
- 39 windows from -2.00 to 1.80, force constant 100 kcal/mol per Å², energy = K(ξ − ξ0)².
- 5 known reactions with the same bonds on the same kind of ring or chain have barriers of 12 to 20 kcal/mol (middle half, gas phase, RGD1 and Reaction-QM).
- For two dimensions: d(O3–C4) and d(C1–C6).
- Walls:
  - d(O3–C4) + d(C1–C6) ≤ 5.10 Å. A difference of distances stays the same when both grow. Without this wall the molecule can fall apart unseen.
  - d(C1–H7) ≤ 1.25 Å. H7 should stay on C1; it does not take part in this step.
  - d(C1–H8) ≤ 1.25 Å. H8 should stay on C1; it does not take part in this step.
  - d(C4–H10) ≤ 1.25 Å. H10 should stay on C4; it does not take part in this step.
  - d(C4–H11) ≤ 1.25 Å. H11 should stay on C4; it does not take part in this step.
  - d(C6–H13) ≤ 1.25 Å. H13 should stay on C6; it does not take part in this step.
  - d(C6–H14) ≤ 1.25 Å. H14 should stay on C6; it does not take part in this step.
  - d(C2–H9) ≤ 1.25 Å. H9 should stay on C2; it does not take part in this step.
  - d(C5–H12) ≤ 1.25 Å. H12 should stay on C5; it does not take part in this step.

### References for this step

- Vance, Rondan, Houk et al. Transition structures for the Claisen rearrangement. *J. Am. Chem. Soc.* 1988, 110, 2314–2315. [10.1021/ja00215a059](https://doi.org/10.1021/ja00215a059) Transition structure of this rearrangement.
- Wiest, Black, Houk. Density functional theory isotope effects and activation energies for the Cope and Claisen rearrangements. *J. Am. Chem. Soc.* 1994, 116, 10336–10337. [10.1021/ja00101a078](https://doi.org/10.1021/ja00101a078) Barriers of the Claisen and Cope rearrangements.
- Raucci, Rizzi, Parrinello. Discover, sample, and refine: exploring chemistry with enhanced sampling techniques. *J. Phys. Chem. Lett.* 2022, 13, 1424–1430. [10.1021/acs.jpclett.1c03993](https://doi.org/10.1021/acs.jpclett.1c03993) Free energy of a Claisen rearrangement with another variable, built from contacts between the atoms. Input at plumed-nest.org, plumID:22.004.
- Chandrasekhar, Smith, Jorgensen. Theoretical examination of the SN2 reaction involving chloride ion and methyl chloride in the gas phase and aqueous solution. *J. Am. Chem. Soc.* 1985, 107, 154–163. [10.1021/ja00287a028](https://doi.org/10.1021/ja00287a028) For the form of the variable: an early free energy profile along a difference of two distances (an SN2 reaction).

## Order of the calculations

**Amber** (`amber/`): set the programs in `settings.sh`, then `bash run_all.sh`, or the scripts one by one. `order.txt` shows which atom is which in the topology.
`run_pull.sh` puts the model of the transition state into the water and pulls from there to both ends, so the shape that was chosen (chair or boat, endo or exo) is the one that is calculated. `seeds.py` stops if a bond is wrong at an end. Do everything a second time: the velocities are random, and the two profiles should agree.

**Gaussian** (`gaussian/`): run the files in the order of their numbers. The transition state needs exactly one imaginary frequency, along the reacting bonds, and the reaction path must reach both sides. `6_energy_*` then gives the energy of the reactant, the transition state and the product at a better level on the structures found, and `python3 barrier.py` prints the barrier and the reaction energy.

**ORCA** (`orca/`): optimise both ends, then NEB-TS, then IRC, then `4_energy_*` for the energy of the three states at a better level, and `python3 barrier.py`. Keep the outputs as `NAME.out`.

**PLUMED** (`plumed/`): the same variable and walls for other programs.

The structures come from a simple model with usual bond lengths. They are starting points and not results.

## References for the methods

**Amber**

- Torrie, Valleau. Nonphysical sampling distributions in Monte Carlo free-energy estimation: umbrella sampling. *J. Comput. Phys.* 1977, 23, 187–199. [10.1016/0021-9991(77)90121-8](https://doi.org/10.1016/0021-9991(77)90121-8)
- Kumar, Rosenberg, Bouzida et al. The weighted histogram analysis method for free-energy calculations on biomolecules. I. The method. *J. Comput. Chem.* 1992, 13, 1011–1021. [10.1002/jcc.540130812](https://doi.org/10.1002/jcc.540130812)
- Senn, Thiel. QM/MM methods for biomolecular systems. *Angew. Chem. Int. Ed.* 2009, 48, 1198–1229. [10.1002/anie.200802019](https://doi.org/10.1002/anie.200802019)
- Walker, Crowley, Case. The implementation of a fast and accurate QM/MM potential method in Amber. *J. Comput. Chem.* 2008, 29, 1019–1031. [10.1002/jcc.20857](https://doi.org/10.1002/jcc.20857)
- Gaus, Cui, Elstner. DFTB3: extension of the self-consistent-charge density-functional tight-binding method (SCC-DFTB). *J. Chem. Theory Comput.* 2011, 7, 931–948. [10.1021/ct100684s](https://doi.org/10.1021/ct100684s)
- Gaus, Goez, Elstner. Parametrization and benchmark of DFTB3 for organic molecules. *J. Chem. Theory Comput.* 2013, 9, 338–354. [10.1021/ct300849w](https://doi.org/10.1021/ct300849w)
- Wang, Wolf, Caldwell et al. Development and testing of a general amber force field. *J. Comput. Chem.* 2004, 25, 1157–1174. [10.1002/jcc.20035](https://doi.org/10.1002/jcc.20035)
- Jakalian, Jack, Bayly. Fast, efficient generation of high-quality atomic charges. AM1-BCC model: II. Parameterization and validation. *J. Comput. Chem.* 2002, 23, 1623–1641. [10.1002/jcc.10128](https://doi.org/10.1002/jcc.10128)
- Jorgensen, Chandrasekhar, Madura et al. Comparison of simple potential functions for simulating liquid water. *J. Chem. Phys.* 1983, 79, 926–935. [10.1063/1.445869](https://doi.org/10.1063/1.445869)

**Gaussian**

- Chai, Head-Gordon. Long-range corrected hybrid density functionals with damped atom–atom dispersion corrections. *Phys. Chem. Chem. Phys.* 2008, 10, 6615. [10.1039/b810189b](https://doi.org/10.1039/b810189b)
- Marenich, Cramer, Truhlar. Universal solvation model based on solute electron density and on a continuum model of the solvent defined by the bulk dielectric constant and atomic surface tensions. *J. Phys. Chem. B* 2009, 113, 6378–6396. [10.1021/jp810292n](https://doi.org/10.1021/jp810292n)
- Peng, Ayala, Schlegel, Frisch. Using redundant internal coordinates to optimize equilibrium geometries and transition states. *J. Comput. Chem.* 1996, 17, 49–56. [10.1002/(sici)1096-987x(19960115)17:1<49::aid-jcc5>3.0.co;2-0](https://doi.org/10.1002/(sici)1096-987x(19960115)17:1%3C49::aid-jcc5%3E3.0.co;2-0)
- Fukui. The path of chemical reactions: the IRC approach. *Acc. Chem. Res.* 1981, 14, 363–368. [10.1021/ar00072a001](https://doi.org/10.1021/ar00072a001)

**ORCA**

- Ásgeirsson, Birgisson, Bjornsson et al. Nudged elastic band method for molecular reactions using energy-weighted springs combined with eigenvector following. *J. Chem. Theory Comput.* 2021, 17, 4929–4945. [10.1021/acs.jctc.1c00462](https://doi.org/10.1021/acs.jctc.1c00462)
- Marenich, Cramer, Truhlar. Universal solvation model based on solute electron density and on a continuum model of the solvent defined by the bulk dielectric constant and atomic surface tensions. *J. Phys. Chem. B* 2009, 113, 6378–6396. [10.1021/jp810292n](https://doi.org/10.1021/jp810292n)

**PLUMED**

- Tribello, Bonomi, Branduardi et al. PLUMED 2: new feathers for an old bird. *Comput. Phys. Commun.* 2014, 185, 604–613. [10.1016/j.cpc.2013.09.018](https://doi.org/10.1016/j.cpc.2013.09.018)
- The PLUMED consortium. Promoting transparency and reproducibility in enhanced molecular simulations. *Nat. Methods* 2019, 16, 670–673. [10.1038/s41592-019-0506-8](https://doi.org/10.1038/s41592-019-0506-8)
- Barducci, Bussi, Parrinello. Well-tempered metadynamics: a smoothly converging and tunable free-energy method. *Phys. Rev. Lett.* 2008, 100, 020603. [10.1103/PhysRevLett.100.020603](https://doi.org/10.1103/PhysRevLett.100.020603)

**Ranking of the mechanisms**

- Cohen, Marcus. Slope of free energy plots in chemical kinetics. *J. Phys. Chem.* 1968, 72, 4249–4256. [10.1021/j100858a052](https://doi.org/10.1021/j100858a052)
- Zhao, Vaddadi, Woulfe et al. Comprehensive exploration of graphically defined reaction spaces. *Sci. Data* 2023, 10, 145. [10.1038/s41597-023-02043-z](https://doi.org/10.1038/s41597-023-02043-z)
