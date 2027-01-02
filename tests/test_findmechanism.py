"""python -m unittest discover tests      (RDKit is needed for the reactions given as SMILES)"""
import io, json, os, re, subprocess, sys, tempfile, threading, unittest, urllib.error, urllib.request, zipfile
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import findmechanism as x

TEXTBOOK = {                                                    # reaction: (words of the name, variable or None)
    '[Cl-].CBr>>CCl.[Br-]': ('SN2', 'd(C2–Br3) − d(Cl1–C2)'),
    'C=CC=C.C=C>>C1CCC=CC1': ('Diels–Alder', None),
    'C=COCC=C>>C=CCCC=O': ('[3,3]', 'd(O3–C4) − d(C1–C6)'),
    'C=CC(C)CC=C>>CC=CCCC=C': ('Cope', None),
    'COC(C)=O.[OH-]>>CC(=O)[O-].CO': ('tetrahedral', 'd(C3–O12)'),
    'COC(C)=O.O>>CC(=O)O.CO': ('tetrahedral', None),
    'COC(=O)OC.[OH-]>>COC(=O)[O-].CO': ('tetrahedral', None),
    'COC(N)=O.[OH-]>>NC(=O)[O-].CO': ('tetrahedral', None),
    'CSSC.CC[S-]>>CSSCC.C[S-]': ('Substitution at S', None),
    '[SH-].CBr>>CS.[Br-]': ('SN2', None),
    'COS(C)(=O)=O.[OH-]>>CS(=O)(=O)[O-].CO': ('SN2', None),
    'CC(C)(C)Br.O>>CC(C)(C)O.Br': ('SN1', None),
    'CCBr.[OH-]>>C=C.O.[Br-]': ('E2', None),
    'C=C[O-].C=O>>O=CCC[O-]': ('Addition to C=O', 'd(C1–C7)'),
    'CC(=O)CC(=O)O>>CC(O)=C.O=C=O': ('oss of CO2', None),
    'CC(=O)O.N>>CC(=O)[O-].[NH4+]': ('Proton transfer', None),
    'CN1C=CCC(C(N)=O)=C1.CC=O>>C[n+]1cccc(C(N)=O)c1.CC[O-]': ('Hydride', None),
    'CN=[N+]=[N-].C#C>>Cn1ccnn1': ('1,3-dipolar', None),
    'C=CC.C=C>>C=CCCC': ('Ene', None),
    'O=[N+]([O-])c1ccc(F)cc1.C[O-]>>COc1ccc([N+](=O)[O-])cc1.[F-]': ('Addition–elimination', None),
    'C/C=C/C>>C/C=C\\C': ('Rotation', None),
    'C[C@H](O)C=O>>C[C@@H](O)C=O': ('base and an acid', None),
}


def plan(s, which=0):
    a, b = s.split('>>')
    return x.Plan(x.read_smiles(a, 3), x.read_smiles(b, 3)).build(which)



MEASURED = {                                                    # free energies of activation at 25 C in water, 1 M, from measured rate constants
    'CF.[OH-]>>CO.[F-]': 25.9, 'CCl.[OH-]>>CO.[Cl-]': 24.6, 'CBr.[OH-]>>CO.[Br-]': 22.7, 'CI.[OH-]>>CO.[I-]': 23.2,                                     # Mabey and Mill, table 5.1
    'C1CO1.[OH-]>>OCC[O-]': 22.9, 'CC1CO1.[OH-]>>CC([O-])CO': 23.0,                                                                                # the same, table 4.7
    'CBr.[Cl-]>>CCl.[Br-]': 24.4, 'CBr.[I-]>>CI.[Br-]': 21.7, 'CBr.[F-]>>CF.[Br-]': 25.8, 'CBr.CC(=O)[O-]>>COC(C)=O.[Br-]': 24.9,                  # constants of Swain and Scott
    'CBr.[C-]#N>>CC#N.[Br-]': 21.6, 'CBr.[SH-]>>CS.[Br-]': 21.6, 'CBr.[N-]=[N+]=[N-]>>CN=[N+]=[N-].[Br-]': 23.1}


HYDROLYSIS = {                                                  # the same with hydroxide at C=O and P=O (Mabey and Mill, tables 4.8, 5.6 to 5.11)
    'CC(=O)OC.[OH-]>>CC(=O)[O-].CO': 18.5, 'CC(=O)OCC.[OH-]>>CC(=O)[O-].CCO': 18.8, 'CC(=O)OC(C)C.[OH-]>>CC(=O)[O-].CC(C)O': 19.6,
    'CC(=O)OC(C)(C)C.[OH-]>>CC(=O)[O-].CC(C)(C)O': 21.3, 'CC(=O)Oc1ccccc1.[OH-]>>CC(=O)[O-].Oc1ccccc1': 17.3, 'C(=O)OC.[OH-]>>C(=O)[O-].CO': 15.3,
    'ClCC(=O)OC.[OH-]>>ClCC(=O)[O-].CO': 14.5, 'O=C(OCC)c1ccccc1.[OH-]>>[O-]C(=O)c1ccccc1.CCO': 19.5, 'CC(=O)N.[OH-]>>CC(=O)[O-].N': 23.4,
    'CC(=O)NC.[OH-]>>CC(=O)[O-].CN': 24.6, 'COC(=O)Nc1ccccc1.[OH-]>>CO.O=C([O-])Nc1ccccc1': 23.3, 'COP(=O)(OC)OC.[OH-]>>COP(=O)([O-])OC.CO': 22.8,
    'CP(=O)(OC)OC.[OH-]>>CP(=O)([O-])OC.CO': 21.0,
    # not used when the rule was made
    'CC(=O)OCc1ccccc1.[OH-]>>CC(=O)[O-].OCc1ccccc1': 18.4, 'CC(=O)OC=C.[OH-]>>CC(=O)[O-].OC=C': 16.1, 'ClC(Cl)C(=O)OC.[OH-]>>ClC(Cl)C(=O)[O-].CO': 12.7, 'CCC(=O)OCC.[OH-]>>CCC(=O)[O-].CCO': 18.9,
    'CC(=O)Oc1ccc(cc1[N+](=O)[O-])[N+](=O)[O-].[OH-]>>CC(=O)[O-].Oc1ccc(cc1[N+](=O)[O-])[N+](=O)[O-]': 14.8, 'CC(C)C(=O)OCC.[OH-]>>CC(C)C(=O)[O-].CCO': 19.7,
    'C=CC(=O)OCC.[OH-]>>C=CC(=O)[O-].CCO': 18.9, 'CC(C)C(=O)N.[OH-]>>CC(C)C(=O)[O-].N': 23.8, 'CC(=O)NCC.[OH-]>>CC(=O)[O-].CCN': 25.0, 'ClCC(=O)N.[OH-]>>ClCC(=O)[O-].N': 18.6,
    'CCOP(=O)(OCC)OCC.[OH-]>>CCOP(=O)([O-])OCC.CCO': 24.4, 'O=P(Oc1ccccc1)(Oc1ccccc1)Oc1ccccc1.[OH-]>>[O-]P(=O)(Oc1ccccc1)Oc1ccccc1.Oc1ccccc1': 19.9}


class AllylSubstitution(unittest.TestCase):
    def test_the_double_bond_does_not_make_it_free(self):
        """Hydroxide that comes to the far end of the double bond once had a barrier of 0.6 and came first."""
        for words, true in {'C=CCCl.[OH-]>>C=CCO.[Cl-]': 23.2, 'CC(=O)OCC=C.[OH-]>>CC(=O)[O-].OCC=C': 18.4}.items():
            plan = x.Plan(*x.reaction([words]))
            with self.subTest(words):
                self.assertLess(abs(plan.mechanisms[0].height - true), 1.5)
                self.assertGreater(min(m.height for m in plan.mechanisms if len(m.steps) == 1), true - 1.5)


class WithoutHelpFirst(unittest.TestCase):
    def test_equal_barriers(self):
        """The measured rate is the same with and without a water molecule that carries the proton: the simpler way comes first."""
        self.assertEqual(plan('COC(C)=O.[OH-]>>CC(=O)[O-].CO').mechanisms[0].name, 'Addition–elimination through a tetrahedral intermediate')


class RingsThatLookAlike(unittest.TestCase):
    """Two reactions of the collections that stopped the program: one ring of six and two rings of three looked the same."""

    def test_an_answer_and_no_error(self):
        for text in ('CC1(C2(C)C=N2)C=N1>>CC12C=NC1(C)C=N2', 'CC1(O)COC(C)(O)CO1>>C[C@]1(O)CO1.C[C@]1(O)CO1'):
            with self.subTest(text):
                self.assertTrue(x.Plan(*x.reaction([text])).mechanisms)


class ThroughTheIntermediate(unittest.TestCase):
    def test_textbook_way_at_double_oxygen(self):
        """The network learned in the gas phase, where one step is easier. In water the way through the tetrahedral intermediate comes first."""
        for s in ('CSC(C)=O.CN>>CC(=O)NC.CS', 'CC(=O)OC(=O)C.CN>>CC(=O)NC.CC(=O)O', 'CC(=O)Cl.CN>>CC(=O)NC.Cl', 'NC(=O)N.[OH-]>>NC(=O)[O-].N', 'CC(=O)OP(=O)(O)O.O>>CC(=O)O.OP(=O)(O)O'):
            self.assertTrue(plan(s).mechanisms[0].name.startswith('Addition–elimination through a tetrahedral intermediate'), s)


class AromaticSubstitution(unittest.TestCase):
    def height(self, r):
        return x.Plan(*x.reaction([r])).mechanisms[0].height

    def test_hydroxide(self):
        two = self.height('Fc1ccc(cc1[N+](=O)[O-])[N+](=O)[O-].[OH-]>>Oc1ccc(cc1[N+](=O)[O-])[N+](=O)[O-].[F-]')
        one, none = self.height('Clc1ccc(cc1)[N+](=O)[O-].[OH-]>>Oc1ccc(cc1)[N+](=O)[O-].[Cl-]'), self.height('Clc1ccccc1.[OH-]>>Oc1ccccc1.[Cl-]')
        self.assertLess(abs(two - 18.8), 1.5, two)               # 0.101 per M and s
        self.assertLess(two + 5, one)
        self.assertLess(one + 5, none)


class Hydrolysis(unittest.TestCase):
    def test_barriers_in_water(self):
        for words, true in HYDROLYSIS.items():
            m = x.Plan(*x.reaction([words])).mechanisms[0]
            with self.subTest(words):
                self.assertTrue(m.name.startswith(('Addition', 'Substitution at P')), m.name)
                self.assertLess(abs(m.height - true), 1.5, '%.1f instead of %.1f' % (m.height, true))


class SubstitutionByIons(unittest.TestCase):
    def test_barriers_in_water(self):
        for words, true in MEASURED.items():
            m = x.Plan(*x.reaction([words])).mechanisms[0]
            with self.subTest(words):
                self.assertTrue(m.name.startswith('SN2'), m.name)
                self.assertLess(abs(m.height - true), 1.2)

    def test_elimination_is_not_far_below_substitution(self):
        """Ethyl bromide and hydroxide give 1 % ethylene, isopropyl bromide 80 % propene (Hughes and Ingold)."""
        height = lambda words, name: next(m.height for m in x.Plan(*x.reaction([words])).mechanisms if m.name.startswith(name))
        self.assertLess(height('CCBr.[OH-]>>CCO.[Br-]', 'SN2'), height('CCBr.[OH-]>>C=C.O.[Br-]', 'E2'))
        self.assertGreater(height('CC(C)Br.[OH-]>>CC(C)O.[Br-]', 'SN2'), height('CC(C)Br.[OH-]>>C=CC.O.[Br-]', 'E2'))

class Reactions(unittest.TestCase):
    def test_textbook(self):
        for s, (name, variable) in TEXTBOOK.items():
            with self.subTest(s):
                p = plan(s)
                self.assertIn(name, p.mechanism.name)
                if variable:
                    self.assertEqual(p.parts[0].cv.formula(p.parts[0].step), variable)
                for q in p.parts:
                    self.assertEqual(q.cv.steady, 1.)
                    self.assertTrue(np.isfinite(q.path).all())
                    d = x.distances(q.path[-1]) + 9 * np.eye(len(q.path[-1]))
                    self.assertGreater(d.min(), .8)
                    lo, hi = sorted(q.windows[::len(q.windows) - 1])
                    self.assertTrue(lo <= q.cv.ends[1] <= hi)

    def test_loss_of_hydrogen(self):
        """H2 leaves in one step from two atoms side by side, which the orbitals forbid (about 118 kcal/mol for ethane, so 85 for H2 and ethylene), or across a ring
        with two double bonds (measured: 43 for 1,4-cyclohexadiene). 10,839 of the reactions in the data make or break H2."""
        for s, low, high in (('CCO>>CC=O.[H][H]', 60, 105), ('C=C.[H][H]>>CC', 65, 100), ('C1=CCC=CC1>>c1ccccc1.[H][H]', 30, 60)):
            p = plan(s)
            self.assertEqual(len(p.mechanism.steps), 1, s)
            self.assertTrue(low < p.mechanism.heights[0] < high, (s, p.mechanism.heights))
            self.assertIn('H2', p.parts[0].name)

    def test_a_hydrogen_alone_on_one_side(self):
        for s, name in (('[H-].CC(C)=O>>CC(C)[O-]', 'Addition to C=O'), ('CC(=O)C(=O)[O-].[H+]>>CC=O.O=C=O', ''), ('C=CC(C)=O.C[S-].[H+]>>CSCCC(C)=O', '')):
            with self.subTest(s):
                self.assertIn(name, plan(s).mechanism.name)

    def test_same_molecule_twice(self):
        for s in ('CCO>>OCC', 'C=CC>>CC=C', 'C1=CCC=C1>>C1=CC=CC1'):
            with self.subTest(s), self.assertRaisesRegex(x.InputError, 'same molecule'):
                plan(s)

    def test_numbers_of_atoms_decide(self):
        """With atom map numbers the user says which atom becomes which: here the methyl group goes to the oxygen of the water."""
        for s, word in (('C[C:1](=[O:2])[O:3][CH3:4].[OH2:5]>>C[C:1](=[O:2])[OH:5].[CH3:4][OH:3]', 'C1-O3'), ('C[C:1](=[O:2])[O:3][CH3:4].[OH2:5]>>C[C:1](=[O:2])[OH:3].[CH3:4][OH:5]', 'O3-C4')):
            R, P = (x.read_smiles(w, 1) for w in s.split('>>'))
            step = x.Plan(R, P).candidates[0]
            heavy = [b for b in step.broken if 'H' not in (step.el[b[0]], step.el[b[1]])]
            self.assertEqual([sorted((R.maps[i], R.maps[j])) for i, j in heavy], [sorted(int(k[1:]) for k in word.split('-'))], s)

    def test_both_sides_need_the_same_atoms(self):
        with self.assertRaisesRegex(x.InputError, 'same atoms'):
            plan('CC=O>>CCO')

    def test_order_of_atoms_does_not_matter(self):
        p = plan('C=COCC=C>>C=CCCC=O').parts[0]
        R, P = x.Mol(p.step.el, p.path[0]), x.Mol(p.step.el, p.path[-1])
        order = np.random.default_rng(4).permutation(P.n)
        q = x.Plan(x.read(x.xyz_text(R.el, R.xyz), 'r.xyz'), x.read(x.xyz_text([P.el[k] for k in order], P.xyz[order]), 'p.xyz')).build().parts[0]
        self.assertEqual(q.cv.formula(q.step), 'd(O3–C4) − d(C1–C6)')


def pucker(x):
    """Angle of Cremer and Pople (degrees) for a ring of six atoms: near 0 or 180 for a chair, near 90 for a boat."""
    x, j = x - x.mean(0), np.arange(6)
    a, b = ((x * f(2 * np.pi * j / 6)[:, None]).sum(0) for f in (np.sin, np.cos))
    z = x @ (np.cross(a, b) / np.linalg.norm(np.cross(a, b)))
    return np.degrees(np.arctan2(np.hypot((z * np.cos(4 * np.pi * j / 6)).sum(), (z * np.sin(4 * np.pi * j / 6)).sum()) * 2 ** .5, (z * (-1.) ** j).sum()))


class Shape(unittest.TestCase):
    def test_a_shift_goes_through_a_chair(self):
        """[3,3] shifts prefer the chair by about 4 to 6 kcal/mol; for chorismate the boat was 4 kcal/mol higher in a run with Amber."""
        for s in ('C=COCC=C>>C=CCCC=O', 'C=CC(C)CC=C>>CC=CCCC=C', 'C=C(C(=O)[O-])O[C@@H]1C=C(C=C[C@H]1O)C(=O)[O-]>>O=C([O-])C(=O)CC1(C(=O)[O-])C=CC(O)C=C1'):
            q = plan(s).parts[0]
            t = pucker(q.path[len(q.path) // 2][q.step.ring()])
            self.assertLess(min(t, 180 - t), 40, s)

    def test_far_atoms_are_left_out_without_a_difference(self):
        """A large molecule has thousands of pairs of atoms that never meet. Leaving them out must not change energies and forces."""
        rng = np.random.default_rng(5)
        m = x.read_smiles('CCCCCCCCCCCC(=O)OC', 1)
        f = x.Field(m.n)
        x.floors(f, m.el, x.keep_shape(f, m, [m]))
        f = f.arrays()
        at = m.xyz + rng.normal(size=(3, m.n, 3)) * .3
        few = f.near(at, 1.5)
        self.assertLess(len(few.i), .75 * len(f.i))
        for y in (at, at + rng.uniform(-.4, .4, size=at.shape)):
            for a, b in zip(f.energy(y), few.energy(y)):
                np.testing.assert_allclose(a, b, atol=1e-8)
        e, force = f.energy(at)
        for k in ((0, 3, 1), (1, 20, 0), (2, m.n - 1, 2)):      # the force is the slope of the energy
            up, down = at.copy(), at.copy()
            up[k] += 1e-5
            down[k] -= 1e-5
            self.assertAlmostEqual((f.energy(down)[0][k[0]] - f.energy(up)[0][k[0]]) / 2e-5, force[k], delta=1e-3 * max(1, abs(force[k])))

    def test_idle_hydrogens_stay_where_they_are(self):
        """The wall for a hydrogen that takes no part lies above the usual length of its bond, but below a proton that is shared by two atoms (1.2 for O, 1.3 for C)."""
        for s, h, low, high in (('COC(C)=O.[OH-]>>CC(=O)[O-].CO', 'O', 1.1, 1.2), ('C=COCC=C>>C=CCCC=O', 'C', 1.2, 1.3)):
            q = plan(s).parts[0]
            limits = [w[2] for w in q.walls if w[4].endswith('step.') and q.step.el[w[1][0][1]] == h or w[4].endswith('step.') and q.step.el[w[1][0][2]] == h]
            self.assertTrue(limits, s)
            self.assertTrue(all(low < v < high for v in limits), (s, limits))

    def test_the_variable_holds_the_distances_that_change_most(self):
        """Amber takes four distances at most. On 5,198 real paths with five or six changing bonds a bond moved by more than 0.5 Å behind the variable in 34 % of
        the paths when the heavy atoms were taken first, and in about 5 % with the four distances that change most."""
        found = 0
        for s in ('COC(C)=O.O>>CC(=O)O.CO', 'OC1CCCO1>>O=CCCCO', 'CC=O.CN>>CC=NC.O'):
            for q in plan(s).parts:
                bonds = q.step.changed
                if len(bonds) > 4:
                    found += 1
                    moves = {b: np.ptp(np.linalg.norm(q.path[:, b[0]] - q.path[:, b[1]], axis=1)) for b in bonds}
                    held = {x.pair(i, j) for _, i, j in q.cv.terms}
                    self.assertEqual(len(held), 4)
                    self.assertGreaterEqual(min(moves[b] for b in held) + 1e-6, max(moves[b] for b in bonds if b not in held), s)
        self.assertGreater(found, 1)


class Electrons(unittest.TestCase):
    def test_a_negative_phosphorus_with_a_double_bond(self):
        R, P = x.reaction(['[P-]=C[C@@H]1C=[S+]P(Cl)O1>>C#P.ClP1#SC=CO1'])
        self.assertEqual((R.odd, sorted(q for q in R.q if q)), (False, [-1, 1]))
        self.assertEqual(sorted(R.order.values())[-2:], [2, 2])
        self.assertFalse(any('No usual bonds' in n for n in x.Plan(R, P).notes))

    def test_a_charge_that_no_bonds_explain_is_reported(self):
        R, P = x.reaction(['C[C-2]C>>C[CH-][CH2-]'])
        notes = [n for n in x.Plan(R, P).build(0).notes if 'No usual bonds' in n]
        self.assertEqual(len(notes), 1)
        self.assertIn('reactant', notes[0])

    def test_which_reactions_go_round(self):
        for s, yes in (('C=CC=C.C=C>>C1CCC=CC1', True), ('C=COCC=C>>C=CCCC=O', True), ('C=CC.C=C>>C=CCCC', True), ('CN=[N+]=[N-].C#C>>Cn1ccnn1', True), ('C=CC=CCC>>CC=CC=CC', True),
                       ('C=C.C=C>>C1CCC1', False), ('CBr.CO>>COC.Br', False), ('C=C.[H][H]>>CC', False),
                       ('C1=CCC=C1.C=C>>C1=CC2CC1CC2', True), ('c1ccoc1.C=C>>C1=CC2CCC1O2', True), ('C1=CCC=CC1>>c1ccccc1.[H][H]', True), ('C1=CC=CC=CC1>>C1=CC2CC2C=C1', True)):
            a, b = (x.read_smiles(w, 1) for w in s.split('>>'))
            self.assertEqual(any(x.circle(q) for q in x.possible_steps(a, b)), yes, s)

    def test_the_electrons_choose_the_ring(self):
        """Cyclopentadiene holds the new bonds in a ring of five atoms over its CH2 group and in one of six along the double bonds. The electrons go along the second."""
        for s, name in (('C1=CCC=C1.C=C>>C1=CC2CC1CC2', 'Diels–Alder'), ('c1ccoc1.C=C>>C1=CC2CCC1O2', 'Diels–Alder'), ('C1=CC=CC=CC1>>C1=CC2CC2C=C1', 'Electrocyclic')):
            self.assertIn(name, plan(s).mechanism.name)

    def test_a_pattern_does_not_depend_on_the_numbers_of_the_atoms(self):
        rng = np.random.default_rng(6)
        for s in ('C1=CCC=C1.C=C>>C1=CC2CC1CC2', 'C1=CCC=CC1>>c1ccccc1.[H][H]', 'C1=CC=CC=CC1>>C1=CC2CC2C=C1', 'OC1CCCO1>>O=CCCCO', 'CC(=O)CC(=O)O>>CC(O)=C.O=C=O'):
            q = x.possible_steps(*(x.read_smiles(w, 1) for w in s.split('>>')))[0]
            for _ in range(6):
                to = rng.permutation(q.n)                       # the new number of every atom
                el = [q.el[k] for k in np.argsort(to)]
                bonds = [[x.pair(int(to[i]), int(to[j])) for i, j in some] for some in (q.R.sigma, q.P.sigma, q.broken, q.made)]
                t = x.Step(x.Mol(el, None, bonds[0], q.R.charge), x.Mol(el, None, bonds[1], q.P.charge), *bonds[2:])
                self.assertEqual(x.patterns(t), x.patterns(q), s)

    def test_known_barriers(self):
        """Measured or well established barriers (kcal/mol) come out within the error that the tool states."""
        for s, true in (('C=COCC=C>>C=CCCC=O', 30.6), ('C=CC(C)CC=C>>CC=CCCC=C', 34.), ('C=CC=C.C=C>>C1CCC=CC1', 27.5), ('C1=CCC1>>C=CC=C', 32.9), ('C=CC.C=C>>C=CCCC', 35.),
                        ('C1=CCC=C1.C=C>>C1=CC2CC1CC2', 23.7)):
            self.assertLess(abs(max(plan(s).mechanism.heights) - true), 11, s)

    def test_a_large_gain_does_not_remove_the_barrier(self):
        """Azides add to alkynes and to alkenes with nearly the same barrier (18 to 20 kcal/mol in the known reactions) although alkynes gain 35 kcal/mol more."""
        self.assertLess(abs(max(plan('CN=[N+]=[N-].C#C>>Cn1ccnn1').mechanism.heights) - 19), 6)

    def test_bromine_goes_with_chlorine(self):
        """No learned reaction holds Br or I: their bonds move by as much as those of Cl, so that Cl- + CH3Br keeps its energy (about -1 kcal/mol in water)."""
        for a, b in (('Br-C', 'C-Cl'), ('C-I', 'C-Cl'), ('Br-H', 'Cl-H')):
            self.assertAlmostEqual(x.value_of(a) - x.value_of(b), x.textbook(a) - x.textbook(b), 6)

    def test_unknown_kinds_are_not_cheap(self):
        """A step that no known reaction shows starts from the barriers of other rare steps, not from the rule for simple ones."""
        for changes, kind in ((4, 'chain'), (5, 'ring')):
            self.assertGreater(x.library()['rare']['%d %s' % (changes, kind)][1], 40)

def flaws(p):
    """What cannot be true in the structures of a plan: atoms in one place, bonds too short or torn, electrons that are not there."""
    out = []
    for m in p.mechanisms:
        out += ['electrons of state %d' % k for k, s in enumerate(m.states) if s.odd]
    for k, part in enumerate(p.parts):
        s, half = part.step, len(part.path) // 2
        for name, xyz, bonds, loose in (('reactant', part.path[0], s.R.sigma, ()), ('transition state', part.path[half], sorted(set(s.R.sigma) | set(s.P.sigma)), s.changed), ('product', part.path[-1], s.P.sigma, ())):
            near = x.neighbours(s.n, bonds)
            for i in range(s.n):
                for j in range(i + 1, s.n):
                    d, r = np.linalg.norm(xyz[i] - xyz[j]), x.SINGLE.get(s.el[i], 1.3) + x.SINGLE.get(s.el[j], 1.3)
                    if (i, j) in bonds:
                        if (i, j) not in loose and not .7 * r < d < 1.3 * r:
                            out.append('step %d, %s: bond %s%d-%s%d of %.2f' % (k + 1, name, s.el[i], i + 1, s.el[j], j + 1, d))
                    elif d < (1.05 if set(near[i]) & set(near[j]) else 1.2) * r:
                        out.append('step %d, %s: %s%d and %s%d at %.2f' % (k + 1, name, s.el[i], i + 1, s.el[j], j + 1, d))
    return out


def drawn(m, xyz):
    """A structure as SMILES with its handedness and its double bonds as they are in the coordinates."""
    Chem, _ = x.rdkit()
    w = Chem.RWMol()
    for e, q, o in zip(m.el, m.q, m.open):
        a = Chem.Atom(e)
        a.SetFormalCharge(int(q))
        a.SetNumRadicalElectrons(int(o))
        a.SetNoImplicit(True)
        w.AddAtom(a)
    for (i, j), o in m.order.items():
        w.AddBond(i, j, (None, Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)[o])
    c = Chem.Conformer(m.n)
    for i, p in enumerate(xyz):
        c.SetAtomPosition(i, [float(k) for k in p])
    w = w.GetMol()
    w.AddConformer(c)
    Chem.SanitizeMol(w)
    Chem.AssignStereochemistryFrom3D(w)
    w = Chem.RemoveHs(w)
    w.RemoveAllConformers()
    return Chem.CanonSmiles(Chem.MolToSmiles(w))


ELECTRONS = ('C[C@H]1P(F)[C@]1(O)Cl>>CF.OC1=P(Cl)=C1',
          'NC[C@@H](Cl)O[SiH2]C[SiH3]>>NCC=O.[SiH3][SiH2]CCl')
CROWDED = ('CP(Cl)(Cl)(Cl)S[C@H](Cl)C=O>>CP(=S)(Cl)Cl.Cl[C@@H]1O[C@H]1Cl', 'C=P.O=PC=S>>C=[P@H]1OP1C=S',
           'NC[C@@H](Cl)O[SiH2]C[SiH3]>>NCC=O.[SiH3][SiH2]CCl',
          'CNC[C@H](CO)C[SiH2]CF>>CN[C@@H]([SiH3])[C@H](CO)CCF',
          'C/C=C/[Si@@H](Cl)CC.C=[SiH]O>>[CH2-][SiH](Cl)[OH+][SiH](C=CC)CC',
          'COCF.[SiH3]C#P>>COCC#P.F[SiH3]',
          'C=COO[SiH2][SiH3]>>[O-][SiH]([SiH3])[O+]1CC1',
          'C=CC.[H]/P=C\\O[Si](Cl)(Cl)Cl>>C1OP1.C=CC[Si](Cl)(Cl)Cl')
OPENED = ('CC(C)(C=O)[C@@H]1PC[C@H]1P>>CC(C)(C=O)P[C@@H]1C[C@H]1P', '[SH]#S/N=c1\\onc2n1C=N2>>C1=NC=NN=1.O=C=NS#[SH]',
          'O[C]OCC1(O)NO1>>O=C=O.OC1(O)CN1',
          'CC1=P(F)=C1.O=C1CN1>>[H]/N=C(/CF)OP1=CC=1C',
          'C=NC(C)(C)C(=O)O>>C=NC(=O)C(C)(C)O',
          'C=[SH][Si](COC)(OC)OC>>CO[Si](CCS)(OC)OC',
          'CCl.N=S1=CC=1>>C=CC=S=N.Cl')
HANDED = ('C=CC[C@@H](C)C(=C)C>>C=C[C@@H](C)CC(=C)C', 'C=[Si]1C[C@@H](Cl)O[C@H](Cl)C1>>C=[Si]=C.Cl[C@H]1C[C@H](Cl)O1',
          'NF.OCC1CCC1>>F.OC[C@@H]1CCCN1',
          'CC(CN)=[N+]=[N-]>>C=C(C)/N=N\\N')


class Possible(unittest.TestCase):
    """Every state has to be a structure that can exist. The reactions are from the part of the data that nothing was learned from."""

    def test_handedness_stays_as_written(self):
        # the force field of RDKit turns these
        for s in ('CC(C)/N=N\\N', 'F/C=P/[SiH]=C\\[SiH3]', 'CN[Si@@]1(O)CP1', 'CN[Si@]1(O)CP1', 'CC(C)/N=N\\C(C)C', 'C/C=C\\C', 'C[C@H](O)C(=O)O', 'C[S@](=O)CC'):
            m = x.read_smiles(s)
            self.assertEqual(drawn(m, m.xyz), x.rdkit()[0].CanonSmiles(s))

    def test_rare_molecules_get_a_structure(self):
        for s in ('CSCSP=S=O', 'CN=S(CN)#SO', 'PC[PH]#[SH]', 'CP(N)#SO', 'PC1[C@H]2S[C@@H]12', 'C1P2[PH]#P12'):
            m = x.read_smiles(s)
            d = np.linalg.norm(m.xyz[:, None] - m.xyz[None], axis=-1) + 9 * np.eye(m.n)
            self.assertGreater(d.min(), .9, s)
            self.assertEqual(x.perceive(m.el, m.xyz), m.sigma, s)

    def test_a_force_field_that_stops_does_not_matter(self):
        _, AllChem = x.rdkit()
        def stops(*_, **__):
            raise ValueError("Can't kekulize mol.")
        keep = AllChem.MMFFOptimizeMoleculeConfs
        AllChem.MMFFOptimizeMoleculeConfs = stops
        try:
            self.assertEqual(x.read_smiles('C/C=C\\C').n, 12)
        finally:
            AllChem.MMFFOptimizeMoleculeConfs = keep
        self.assertEqual(x.read_smiles('N#CC1=[Si]=N1').n, 5)

    def test_states_without_their_electrons_are_left_out(self):
        for s in ELECTRONS:
            self.assertEqual([m.name for m in x.Plan(*x.reaction([s])).mechanisms if any(k.odd for k in m.states)], [])

    def test_no_two_atoms_in_one_place(self):
        for s in CROWDED:
            self.assertEqual(flaws(x.Plan(*x.reaction([s])).build()), [], s)

    def test_a_ring_that_opens_lets_go(self):
        for s in OPENED:
            self.assertEqual(flaws(x.Plan(*x.reaction([s])).build()), [], s)

    def test_the_product_has_the_handedness_that_was_asked_for(self):
        for s in HANDED:
            part = x.Plan(*x.reaction([s])).build().parts
            for side, m, xyz in ((0, part[0].step.R, part[0].path[0]), (1, part[-1].step.P, part[-1].path[-1])):
                self.assertLessEqual(set(x.rdkit()[0].CanonSmiles(s.split('>>')[side]).split('.')), set(drawn(m, xyz).split('.')), s)               # a helper may be there too

    def test_intermediates_that_fall_apart_are_told(self):
        p = plan('CC=O.CC=O>>CC(O)CC=O')
        weak = [m for m in p.mechanisms if any(h is not None and h < .3 for h in m.holds)]
        self.assertTrue(weak and p.mechanism not in weak)
        p.build(p.mechanisms.index(weak[0]))
        self.assertTrue(any(n.startswith(x.SHAKY) for n in p.notes))
        p.build(0)
        self.assertFalse(any(n.startswith(x.SHAKY) for n in p.notes))

    def test_ions_that_were_there_before_are_not_judged(self):
        self.assertTrue(all(h is None for h in plan('COC(C)=O.[OH-]>>CC(=O)[O-].CO').mechanism.holds))

    def test_two_double_bonds_that_turn_are_told(self):
        p = x.Plan(*x.reaction(['[H]\\N=C/C(N)=C(C)/C=N/[H]>>[H]\\N=C/C(C)=C(N)/C=N/[H]']))
        self.assertTrue(any('More than one double bond' in n for n in p.notes), p.notes)


class Formats(unittest.TestCase):
    """The Claisen rearrangement, whatever the two molecules come in, gives the same mechanism and the same variable."""
    REACTANT, PRODUCT = 'C=COCC=C', 'C=CCCC=O'

    @classmethod
    def setUpClass(cls):
        from rdkit import Chem
        from rdkit.Chem import AllChem
        cls.Chem, cls.flat, cls.full = Chem, [], []
        for s in (cls.REACTANT, cls.PRODUCT):
            m = Chem.MolFromSmiles(s)
            AllChem.Compute2DCoords(m)
            cls.flat.append(m)
            h = Chem.AddHs(m)
            AllChem.EmbedMolecule(h, randomSeed=3)
            AllChem.MMFFOptimizeMolecule(h)
            cls.full.append(h)

    def same(self, R, P):
        p = x.Plan(R, P).build()
        self.assertIn('[3,3]', p.mechanism.name)
        self.assertEqual(p.parts[0].cv.kind, 'distance')
        kinds = sorted(('x' if w > 0 else '+') + '-'.join(sorted((p.parts[0].step.el[i], p.parts[0].step.el[j]))) for w, i, j in p.parts[0].cv.terms)
        self.assertEqual(kinds, ['+C-C', 'xC-O'])

    def both(self, write, name, mols):
        self.same(*(x.read(write(m), name) for m in mols))

    def test_molecules_as_drawn(self):
        self.both(self.Chem.MolToMolBlock, 'drawn.mol', self.flat)
        self.both(lambda m: self.Chem.MolToMolBlock(m) + '$$$$\n', 'drawn.sdf', self.flat)
        self.both(self.Chem.MolToV3KMolBlock, 'drawn3000.mol', self.flat)

    def test_molecules_in_three_dimensions(self):
        C = self.Chem
        self.both(C.MolToMolBlock, 'full.sdf', self.full)
        self.both(C.MolToPDBBlock, 'full.pdb', self.full)
        self.both(C.MolToXYZBlock, 'full.xyz', self.full)
        self.both(C.MolToV3KMolBlock, 'full3000.sdf', self.full)

    def test_hydrogens_are_added_when_they_are_missing(self):
        C, bare = self.Chem, [self.Chem.RemoveHs(m) for m in self.full]
        self.both(C.MolToPDBBlock, 'crystal.pdb', bare)
        self.both(C.MolToXYZBlock, 'crystal.xyz', bare)
        self.both(C.MolToMolBlock, 'crystal.sdf', bare)
        m = x.read(C.MolToPDBBlock(bare[0]), 'crystal.pdb')
        self.assertEqual(m.formula, 'C5H8O')
        self.assertLess(abs(m.xyz[:6] - bare[0].GetConformer().GetPositions()).max(), 2e-3)          # the atoms that were there stay where they are

    def test_words(self):
        for a, b in ((self.Chem.MolToInchi(self.flat[0]), self.Chem.MolToInchi(self.flat[1])), (self.REACTANT, self.PRODUCT)):
            self.same(x.read(a), x.read(b))
        self.same(x.read(self.REACTANT + ' allyl vinyl ether\n', 'a.smi'), x.read(self.PRODUCT + '\n', 'b.smi'))

    def test_mixed(self):
        self.same(x.read(self.Chem.MolToPDBBlock(self.full[0]), 'r.pdb'), x.read(self.Chem.MolToMolBlock(self.flat[1]), 'p.sdf'))
        self.same(x.read(self.REACTANT), x.read(self.Chem.MolToXYZBlock(self.full[1]), 'p.xyz'))

    def test_one_file_with_both(self):
        from rdkit.Chem import AllChem
        C, r = self.Chem, AllChem.ChemicalReaction()
        r.AddReactantTemplate(self.flat[0])
        r.AddProductTemplate(self.flat[1])
        xyz = ''.join(C.MolToXYZBlock(m) for m in self.full)
        sdf = ''.join(C.MolToMolBlock(m) + '$$$$\n' for m in self.flat)
        for text, name in ((AllChem.ReactionToRxnBlock(r), 'claisen.rxn'), (AllChem.ReactionToV3KRxnBlock(r), 'claisen3000.rxn'), (self.REACTANT + '>>' + self.PRODUCT, 'claisen.smi'),
                           (xyz, 'ends.xyz'), (sdf, 'ends.sdf')):
            with self.subTest(name):
                self.same(*x.read_both(text, name))
        self.assertIsNone(x.read_both(C.MolToMolBlock(self.flat[0]), 'one.mol'))
        self.assertIsNone(x.read_both(self.REACTANT, 'one.smi'))

    def test_orca_output(self):
        text = """Total Charge           Charge          ....   -1
 Multiplicity           Mult            ....    1
---------------------------------
CARTESIAN COORDINATES (ANGSTROEM)
---------------------------------
  O      0.000000    0.000000    0.000000
  H      0.000000    0.000000    0.970000

"""
        m = x.read(text, 'hydroxide.out')
        self.assertEqual((m.formula, m.charge), ('HO', -1))

    def test_gromacs_file_and_orca_input(self):
        m = x.read('water\n    3\n    1SOL     OW    1   0.230   0.628   0.113\n    1SOL    HW1    2   0.137   0.626   0.150\n    1SOL    HW2    3   0.231   0.589   0.021\n   1.0   1.0   1.0\n', 'water.gro')
        self.assertEqual(m.formula, 'H2O')
        self.assertAlmostEqual(np.linalg.norm(m.xyz[1] - m.xyz[0]), 1.0, delta=.02)
        m = x.read('! wB97X-D3 def2-TZVP\n%pal nprocs 4 end\n* xyz -1 1\n  O   0.0   0.0   0.0\n  H   0.0   0.0   0.97\n*\n', 'hydroxide.inp')
        self.assertEqual((m.formula, m.charge), ('HO', -1))

    def test_what_cannot_be_read_is_said_plainly(self):
        for name in ('scheme.pdf', 'scheme.cdx', 'scheme.png'):
            with self.assertRaisesRegex(x.InputError, 'cannot be read'):
                x.read('%PDF', name)

    def test_a_whole_protein_is_refused_at_once(self):
        atoms = ''.join('C %.1f %.1f %.1f\n' % (4 * (k % 10), 4 * (k // 10 % 10), 4 * (k // 100)) for k in range(900))
        with self.assertRaisesRegex(x.InputError, 'has 900 atoms.*only the molecules that react'):
            x.read('900\n\n' + atoms, 'enzyme.xyz')


class References(unittest.TestCase):
    def test_papers_fit_the_reaction(self):
        for s, key in (('[Cl-].CBr>>CCl.[Br-]', 'chandrasekhar1985'), ('C=COCC=C>>C=CCCC=O', 'vance1988'), ('COC(C)=O.[OH-]>>CC(=O)[O-].CO', 'zhan2000'),
                       ('C=CC=C.C=C>>C1CCC=CC1', 'goldstein1996'), ('C=C[O-].C=O>>O=CCC[O-]', 'li1990')):
            self.assertEqual(plan(s).parts[0].papers[0][0], key, s)

    def test_every_paper_is_complete(self):
        for k in x.PAPERS:
            c = x.cite(k)
            self.assertTrue(c['doi'].startswith('10.') and c['authors'] and c['title'] and 1900 < c['year'] < 2030, k)
        for v in x.METHODS.values():
            self.assertTrue(set(v) <= set(x.PAPERS))

    def test_every_paper_agrees_with_the_record_of_its_doi(self):
        """findmechanism_papers.json holds what Crossref says about each DOI. A paper that does not exist has no record there."""
        have = x.paper_records()['papers']
        self.assertEqual(set(have), set(x.PAPERS))
        for k in x.PAPERS:
            self.assertEqual(x.paper_faults(k, have[k]['crossref']), [], k)
            self.assertIs(have[k]['retracted'], False, k)
            self.assertIn(have[k]['note_from'], ('abstract', 'title', 'abstract and published input', 'title and a later paper', 'method'), k)

    def test_the_readme_cites_every_collection(self):
        """Every data set that was learned or tested on, and the originals of the prepared ones, stand in the list of references."""
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        with open(os.path.join(root, 'README.md'), encoding='utf-8') as f:
            part = f.read().split('\n## References\n')[1].split('\n## ')[0].lower()
        with open(x.__file__.replace('__init__.py', 'findmechanism_sources.json'), encoding='utf-8') as f:
            used = [s for s in json.load(f)['sets'] if s['role'] in ('training', 'network', 'energies', 'test')]
        self.assertEqual(len(used), 16)
        for s in used:
            self.assertIn('https://doi.org/' + (s.get('paper') or s['url'].replace('https://doi.org/', '')).lower(), part, s['name'])
            for doi in re.findall(r'10\.\d{4,5}/[\w./-]*\w', s['what']):
                self.assertIn(doi.lower(), part, s['name'])

    def test_a_wrong_or_retracted_paper_is_noticed(self):
        good = x.paper_records()['papers']['vance1988']['crossref']
        self.assertEqual(x.paper_faults('vance1988', None), ['no record of this DOI'])
        for change, word in ((dict(title='Another paper'), 'title'), (dict(years=[1999]), 'year'), (dict(authors=['Smith']), 'authors'), (dict(pages='1-2'), 'pages'), (dict(volume='1'), 'volume'),
                             (dict(journal=['Nature']), 'journal'), (dict(notices=['retraction 10.1/x']), 'retraction')):
            found = x.paper_faults('vance1988', dict(good, **change))
            self.assertEqual(len(found), 1, change)
            self.assertIn(word, found[0])

    def test_check_of_the_papers(self):
        have = x.paper_records()['papers']
        by = {v['crossref']['doi'].lower(): v['crossref'] for v in have.values()}
        self.assertTrue(all(good for good, _ in x.check_papers(lambda doi: by[doi.lower()])))
        lost = [words for good, words in x.check_papers(lambda doi: None if doi == x.PAPERS['vance1988'][5] else by[doi.lower()]) if not good]
        self.assertEqual(len(lost), 1)
        self.assertIn('no record of this DOI', lost[0])

        def silent(doi):
            raise OSError('no network')
        self.assertTrue(all(good is None for good, _ in x.check_papers(silent)))

    def test_real_reactions_only_for_neutral_steps(self):
        self.assertIsNone(plan('C=C[O-].C=O>>O=CCC[O-]').parts[0].known)
        self.assertRegex(plan('C=CC=C.C=C>>C1CCC=CC1').parts[0].known['rows'][0]['id'], r'^(MR_\d+_\d+|RXN_\d+)$')


class Files(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plan = plan('COC(C)=O.[OH-]>>CC(=O)[O-].CO')
        cls.files = x.make(cls.plan)

    def test_restraints_count_the_right_atoms(self):
        text = self.files['amber/step1/w05/w.rst']
        i, j = (int(a) for a in re.search(r'iat=(\d+),(\d+)', text).groups())
        rows = [l.split() for l in self.files['amber/order.txt'].splitlines()[1:]]
        at = {int(r[2]): (int(r[0]), r[1]) for r in rows}
        self.assertEqual([at[i][1], at[j][1]], ['C', 'O'])
        self.assertEqual({at[i][0], at[j][0]}, {a + 1 for a in self.plan.parts[0].step.made[0]})

    def test_no_restraint_of_more_than_four_distances(self):
        for s in ('COC(C)=O.O>>CC(=O)O.CO', 'CC=O.CN>>CC=NC.O'):
            for n, t in x.make(plan(s)).items():
                if n.endswith('.rst'):
                    for ids in re.findall(r'iat=([\d,]+?),?\s', t):
                        self.assertLessEqual(len(ids.split(',')), 8, n)

    def test_gaussian(self):
        for n, t in self.files.items():
            if n.endswith('.gjf'):
                self.assertTrue(t.isascii(), n)
                self.assertTrue(t.endswith('\n\n'), n)
                self.assertRegex(t, r'\n-1 1\n')
        three = self.files['gaussian_step1/alternative_qst3.gjf']
        blocks = [re.findall(r'^ ([A-Z][a-z]?) ', b, re.M) for b in three.split('\n\n') if re.match(r'-1 1', b)]
        self.assertEqual(len(blocks), 3)
        self.assertTrue(blocks[0] == blocks[1] == blocks[2])

    def test_search_for_the_transition_state_drops_the_held_bonds(self):
        """The bonds held in 3_ts_relax are in its checkpoint; the search has to start with new coordinates, or they stay held."""
        t = x.make(plan('C=COCC=C>>C=CCCC=O'))
        self.assertIn('\nB 3 4 F\n', t['gaussian/3_ts_relax.gjf'])
        self.assertIn('%oldchk=3_ts_relax.chk\n', t['gaussian/4_ts.gjf'])
        self.assertIn(' opt=(ts,calcfc,noeigentest,nofreeze) freq geom=(check,newdefinition) ', t['gaussian/4_ts.gjf'])

    def test_energy_of_every_state(self):
        """A single point at a better level for the reactant, the transition state and the product, on the optimised structures."""
        f = x.make(plan('C=COCC=C>>C=CCCC=O'))
        for state, old in (('reactant', '1_reactant'), ('ts', '4_ts'), ('product', '1_product')):
            t = f['gaussian/6_energy_%s.gjf' % state]
            self.assertIn('%%oldchk=%s.chk\n%%chk=6_energy_%s.chk\n#p wB97XD/def2TZVPP geom=check guess=read scrf=' % (old, state), t)
            self.assertNotRegex(t, r'(?m)^#.*\b(opt|freq)')
            self.assertTrue(t.endswith('\n\n0 1\n\n'))
        for state, xyz in (('reactant', '1_reactant.xyz'), ('ts', '2_neb_ts_NEB-TS_converged.xyz'), ('product', '1_product.xyz')):
            t = f['orca/4_energy_%s.inp' % state]
            self.assertIn('! DLPNO-CCSD(T) def2-TZVPP', t)
            self.assertIn('* xyzfile 0 1 %s\n' % xyz, t)
        self.assertRegex(f['orca/1_reactant.inp'], r'(?m)^!.* Opt Freq$')
        f = x.make(plan('C=COCC=C>>C=CCCC=O'), method='M062X', energy_basis='cc-pVTZ', orca_energy='PWPB95 D3BJ def2-QZVPP')
        self.assertIn('#p M062X/cc-pVTZ geom=check', f['gaussian/6_energy_ts.gjf'])
        self.assertIn('! PWPB95 D3BJ def2-QZVPP\n', f['orca/4_energy_ts.inp'])
        self.assertNotIn('gaussian/6_energy_ts.gjf', x.make(plan('C/C=C/C>>C/C=C\\C')))

    def test_barrier_from_the_outputs(self):
        f = x.make(plan('C=COCC=C>>C=CCCC=O'))
        with tempfile.TemporaryDirectory() as d:
            x.write({k: v for k, v in f.items() if k.endswith('barrier.py')}, d + '/out')
            g, o = d + '/out/gaussian/', d + '/out/orca/'
            for name, e, c, low in (('1_reactant', -270.0, .10, 50.), ('4_ts', -269.9, .09, -450.), ('1_product', -270.03, .11, 60.)):
                with open(g + name + '.log', 'w') as h:
                    h.write(' SCF Done:  E(RwB97XD) =  -1.00000000     A.U. after   10 cycles\n SCF Done:  E(RwB97XD) =  %.8f     A.U. after    1 cycles\n Harmonic frequencies (cm**-1)\n Frequencies --  -999.0000\n Harmonic frequencies (cm**-1)\n Frequencies --   %.4f   100.0000   200.0000\n'
                            ' Thermal correction to Gibbs Free Energy=         %.6f\n Normal termination of Gaussian 16\n' % (e, low, c))
            def run(folder):
                return subprocess.run([sys.executable, 'barrier.py'], cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
            r = run(g)
            self.assertNotEqual(r.returncode, 0)
            self.assertIn('6_energy_reactant.log', r.stdout)
            for name, e in (('reactant', -271.0), ('ts', -270.95), ('product', -271.02)):
                with open(g + '6_energy_%s.log' % name, 'w') as h:
                    h.write(' SCF Done:  E(RwB97XD) =  %.8f     A.U. after   10 cycles\n Normal termination of Gaussian 16\n' % e)
            r = run(g)
            self.assertEqual(r.returncode, 0, r.stdout)
            self.assertRegex(r.stdout, r'transition state +31\.4 +25\.1\n')         # .05 and .05 - .01 hartree
            self.assertRegex(r.stdout, r'product +-12\.6 +-6\.3\n')
            self.assertNotIn('imaginary', r.stdout)
            with open(g + '4_ts.log') as h:
                t = h.read().replace('-450.0000', '450.0000')
            with open(g + '4_ts.log', 'w') as h:
                h.write(t)
            self.assertIn('4_ts.log has 0 imaginary frequencies, a transition state has 1', run(g).stdout)
            with open(g + '6_energy_ts.log', 'w') as h:
                h.write(' SCF Done:  E(RwB97XD) =  -270.95     A.U. after   10 cycles\n')
            r = run(g)
            self.assertNotEqual(r.returncode, 0)
            self.assertIn('6_energy_ts.log did not end normally', r.stdout)
            for name, c, mode in (('1_reactant', .10, ''), ('2_neb_ts', .09, '   6:    -450.00 cm**-1   ***imaginary mode***\n'), ('1_product', .11, '')):
                with open(o + name + '.out', 'w') as h:
                    h.write('FINAL SINGLE POINT ENERGY      -270.000000000000\nVIBRATIONAL FREQUENCIES\n   6:    -999.00 cm**-1   ***imaginary mode***\nVIBRATIONAL FREQUENCIES\n' + mode + 'G-E(el)                           ...      %.8f Eh     62.75 kcal/mol\n                             ****ORCA TERMINATED NORMALLY****\n' % c)
            for name, e in (('reactant', -271.0), ('ts', -270.95), ('product', -271.02)):
                with open(o + '4_energy_%s.out' % name, 'w') as h:
                    h.write('FINAL SINGLE POINT ENERGY      %.12f\n                             ****ORCA TERMINATED NORMALLY****\n' % e)
            r = run(o)
            self.assertEqual(r.returncode, 0, r.stdout)
            self.assertRegex(r.stdout, r'transition state +31\.4 +25\.1\n')
            self.assertNotIn('imaginary', r.stdout)

    def test_steps_join(self):
        a, b = self.plan.parts[:2]
        i, j = np.triu_indices(a.step.n, 1)
        heavy = [k for k in range(len(i)) if pair_in(a.step.P, i[k], j[k])]
        self.assertLess(abs(x.distances(a.path[-1])[i, j] - x.distances(b.path[0])[i, j])[heavy].max(), .12)

    def test_own_topology(self):
        s = 'C=COCC=C>>C=CCCC=O'
        own = dict(enumerate(range(501, 515)))
        f = x.make(plan(s), atoms=own, mask=':35,210', qmcharge=-3)
        self.assertIn("qmmask=':35,210', qmcharge=-3", f['amber/step1/w00/w.in'])
        self.assertIn('iat=503,504,501,506,', f['amber/step1/w00/w.rst'])
        self.assertNotIn('amber/1_build/build.sh', f)

    def test_hydroxide_comes_with_a_warning(self):
        """DFTB3 with a free hydroxide in water gave 26.5 kcal/mol where 18.5 were measured."""
        self.assertTrue(re.search(r'free hydroxide .* 18\.5 were measured .*10\.1063/1\.555572', self.files['README.md']))
        self.plan.build(0)
        self.assertEqual(sum('free hydroxide' in n for n in self.plan.notes), 1)
        self.assertNotIn('hydroxide', x.make(plan('C=COCC=C>>C=CCCC=O'))['README.md'])

    def test_readme_tells_where_the_pull_starts(self):
        self.assertTrue('puts the model of the transition state into the water' in self.files['README.md'])
        f = x.make(plan('C=COCC=C>>C=CCCC=O'), atoms=dict(enumerate(range(501, 515))), mask=':35,210')['README.md']
        self.assertFalse('puts the model' in f)
        self.assertTrue('Repeat with a pull from the product back' in f)

    def test_never_writes_into_a_full_folder(self):
        with tempfile.TemporaryDirectory() as d:
            open(os.path.join(d, 'mine'), 'w').close()
            with self.assertRaises(x.InputError):
                x.write(self.files, d)


def pair_in(m, i, j):
    return x.pair(int(i), int(j)) in m.order


class Terminal(unittest.TestCase):
    def test_a_terminal_without_unicode(self):
        """The terminal of Windows may not know a sign such as the long minus. The answer then has a question mark there and no error."""
        import subprocess
        out = subprocess.run([sys.executable, '-m', 'findmechanism', 'C=COCC=C>>C=CCCC=O'], cwd=os.path.dirname(os.path.dirname(os.path.abspath(x.__file__))), env=dict(os.environ, PYTHONIOENCODING='cp1252'), stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        self.assertEqual(out.returncode, 0, out.stdout[-600:])
        self.assertIn(b'Claisen', out.stdout)


class Names(unittest.TestCase):
    def test_no_name_is_set_twice(self):
        import ast
        seen, twice = set(), []
        with open(x.__file__, encoding='utf-8') as f:
            for node in ast.parse(f.read()).body:
                names = [node.name] if isinstance(node, (ast.FunctionDef, ast.ClassDef)) else [n.id for t in getattr(node, 'targets', []) for n in ast.walk(t) if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)]
                twice += [n for n in names if n in seen]
                seen.update(names)
        self.assertEqual(twice, [])


@unittest.skipUnless(os.name == 'posix', 'the stand-in for cpptraj is a script with #!')
class Pull(unittest.TestCase):
    """The windows start from the transition state, so that the shape of the model survives (chair or boat, endo or exo)."""
    @classmethod
    def setUpClass(cls):
        cls.plan = plan('C=COCC=C>>C=CCCC=O')
        cls.files = x.make(cls.plan)
        cls.info = json.loads(cls.files['amber/step1/windows.json'])

    def put(self, name, text):
        with open(name, 'w') as f:
            f.write(text)

    def folder(self, d):
        """The files of the first step, and a stand-in for cpptraj that takes frame N of NAME.nc from NAME.npy."""
        for name, text in self.files.items():
            if name.startswith('amber/step1/'):
                path = os.path.join(d, name[6:])
                os.makedirs(os.path.dirname(path), exist_ok=True)
                self.put(path, text)
        os.mkdir(d + '/bin')
        self.put(d + '/bin/cpptraj', '#!%s\n' % sys.executable + '''import re, sys, os, numpy as np
sys.path.insert(0, %r)
from restart import write
text = open(sys.argv[2]).read()
source = re.search(r'trajin (\\S+)', text).group(1)
frames = np.load(re.sub(r'\\.\\w+$', '.npy', source))
for name, rest in re.findall(r'trajout (\\S+) restart(.*)', text):
    n = re.search(r'onlyframes (\\d+)', rest)
    write(name, frames[int(n.group(1)) - 1 if n else 0])
''' % (d + '/bin'))
        os.chmod(d + '/bin/cpptraj', 0o755)
        self.put(d + '/bin/restart.py', '''import numpy as np
def write(name, x):
    v = ['%12.7f' % c for c in np.ravel(x)]
    open(name, 'w').write('title\\n%5d\\n' % len(x) + ''.join(''.join(v[k:k + 6]) + '\\n' for k in range(0, len(v), 6)) + ''.join('%12.7f' % c for c in (30, 30, 30, 90, 90, 90)) + '\\n')
def read(name):
    with open(name) as f: rows = f.read().split('\\n')
    n = int(rows[1].split()[0])
    return np.array([float(l[k:k + 12]) for l in rows[2:2 + (n + 1) // 2] for k in range(0, len(l), 12)]).reshape(n, 3)
''')
        return dict(os.environ, PATH=d + '/bin:' + os.environ['PATH'])

    def in_topology(self, frame):
        """A frame of the model with the atoms in the order of the topology."""
        order = {int(r.split()[2]): int(r.split()[0]) - 1 for r in self.files['amber/order.txt'].splitlines()[1:]}
        return np.array([frame[order[k]] for k in sorted(order)])

    def run_script(self, d, *words):
        import subprocess
        return subprocess.run([sys.executable, *words], cwd=d + '/step1', env=self.env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)

    def test_from_the_middle_to_both_ends(self):
        run, w = self.files['amber/step1/run_pull.sh'], self.info['centres']
        self.assertEqual(re.findall(r'^(?:python3|sander -i) (\w+)', run, re.M), ['middle', 'water_min', 'water_md', 'near', 'back', 'pull', 'seeds'])
        at = lambda name: [float(v) for v in re.findall(r'r2a?=(-?[\d.]+)', self.files['amber/step1/%s.rst' % name].split('/')[0])]
        middle = min(w, key=lambda c: abs(c - self.info['ts']))
        self.assertEqual([at('near'), at('back'), at('pull')], [[middle], [middle, w[0]], [middle, w[-1]]])
        for name in ('water_min', 'water_md'):
            self.assertIn("ibelly=1, bellymask='!:1'", self.files['amber/step1/%s.in' % name])

    def test_the_model_takes_the_place_of_the_solute(self):
        with tempfile.TemporaryDirectory() as d:
            self.env = self.folder(d)
            path, rng = self.plan.parts[0].path, np.random.default_rng(4)
            turn = np.linalg.qr(rng.normal(size=(3, 3)))[0]
            turn *= np.sign(np.linalg.det(turn))
            here = self.in_topology(path[0]) @ turn + [11, 12, 13]
            water = rng.uniform(0, 30, (31, 3))
            np.save(d + '/start.npy', [np.r_[here, water]])
            out = self.run_script(d, 'middle.py', '../start.rst7')
            self.assertEqual(out.returncode, 0, out.stdout)
            sys.path.insert(0, d + '/bin')
            try:
                import restart
                got = restart.read(d + '/step1/middle.rst7')
            finally:
                sys.path.pop(0); sys.modules.pop('restart', None)
            n = len(here)
            np.testing.assert_allclose(got[n:], water, atol=1e-6)
            model = self.in_topology(path[len(path) // 2])
            np.testing.assert_allclose(x.distances(got[:n]), x.distances(model), atol=2e-4)     # the file has four decimals
            self.assertGreater(np.linalg.det(np.linalg.lstsq(model - model.mean(0), got[:n] - got[:n].mean(0), rcond=None)[0]), 0)     # turned, not mirrored
            self.assertLess(np.linalg.norm(got[:n] - here, axis=1).max(), 1.5)

    def pulled(self, d, last=None):
        """Both pulls along the model path, 40 frames each, and the seeds from them."""
        self.env = self.folder(d)
        path = np.array([self.in_topology(f) for f in self.plan.parts[0].path])
        half, cv = len(path) // 2, self.plan.parts[0].cv.values(self.plan.parts[0].path)
        w = self.info['centres']
        for name, part, v, end in (('back', path[half::-1], cv[half::-1], w[0]), ('pull', path[half:], cv[half:], w[-1])):
            t = np.linspace(0, len(part) - 1, 200)
            frames = np.array([part[int(k)] + (k - int(k)) * (part[min(int(k) + 1, len(part) - 1)] - part[int(k)]) for k in t])
            if name == 'pull' and last is not None:
                frames[-60:] = last
            np.save('%s/step1/%s.npy' % (d, name), frames)
            xi = np.interp(t, np.arange(len(part)), v)
            xi[-60:] = np.linspace(xi[-60], end, 60)
            self.put('%s/step1/%s.xi' % (d, name), ''.join('%8d %8.3f\n' % (100 * k, c) for k, c in enumerate([xi[0], *xi])))
        return self.run_script(d, 'seeds.py')

    def test_every_window_starts_from_its_side(self):
        with tempfile.TemporaryDirectory() as d:
            out = self.pulled(d)
            self.assertEqual(out.returncode, 0, out.stdout)
            self.assertNotIn('far from', out.stdout)
            sides = re.findall(r'^w\d\d .* (back|pull) ', out.stdout, re.M)
            w, ts = self.info['centres'], self.info['ts']
            for c, side in zip(w, sides):
                if abs(c - ts) > .1:
                    self.assertEqual(side, 'back' if (c - ts) * (w[0] - ts) > 0 else 'pull', c)
            self.assertEqual(len(sides), len(w))
            self.assertIn('First window: the bonds of the reactant.', out.stdout)
            self.assertIn('Last window: the bonds of the product.', out.stdout)

    def test_a_wrong_end_is_told(self):
        with tempfile.TemporaryDirectory() as d:
            out = self.pulled(d, last=self.in_topology(self.plan.parts[0].path[0]))
            self.assertNotEqual(out.returncode, 0)
            self.assertRegex(out.stdout, r'Last window: .*C1.C6 is missing')

    def test_own_system_starts_from_its_own_structure(self):
        f = x.make(plan('C=COCC=C>>C=CCCC=O'), atoms=dict(enumerate(range(501, 515))), mask=':35,210', qmcharge=-3)
        self.assertEqual(re.findall(r'^(?:python3|sander -i) (\w+)', f['amber/step1/run_pull.sh'], re.M), ['near', 'pull', 'seeds'])
        self.assertNotIn('amber/step1/middle.py', f)

    def test_steps_follow_each_other(self):
        f = x.make(plan('COC(C)=O.[OH-]>>CC(=O)[O-].CO'))
        self.assertIn('python3 middle.py ../start.rst7', f['amber/step1/run_pull.sh'])
        self.assertIn('python3 middle.py ../step1/pull.rst7', f['amber/step2/run_pull.sh'])


class Profile(unittest.TestCase):
    def test_pmf_script_gives_back_a_known_barrier(self):
        """Samples from a known profile in every window must give its barrier."""
        import subprocess
        with tempfile.TemporaryDirectory() as d:
            g, kT, rng = np.linspace(-3, 3, 6001), .0019872 * 300, np.random.default_rng(2)
            F = 15 * np.exp(-(g / .6) ** 2) - 2.5 * (g + 2)
            centres = [round(-2 + .1 * k, 2) for k in range(41)]
            F += 3 * (np.maximum(abs(g) - 1.8, 0) * 5) ** 2
            for k, c in enumerate(centres):
                p = np.exp(-(F + 100 * (g - c) ** 2) / kT); p /= p.sum()
                v = rng.choice(g, 2500, p=p)
                os.mkdir('%s/w%02d' % (d, k)); np.savetxt('%s/w%02d/w.xi' % (d, k), np.c_[np.arange(1, 2501) * 10, v], fmt='%.4f')
            x.write({'windows.json': json.dumps(dict(centres=centres, force=100., torsion=False, skip=2., dump_ps=.01, reactant=-1.8, ts=0., product=1.8, walls=[])), 'pmf.py': x.PMF}, d + '/x')
            for f in os.listdir(d + '/x'):
                os.rename(d + '/x/' + f, d + '/' + f)
            out = subprocess.run([sys.executable, d + '/pmf.py'], stdout=subprocess.PIPE, universal_newlines=True, check=True).stdout
            ok = abs(g) < 2.2; true = F[abs(g) < .7].max() - F[ok & (g < -1)].min()
            self.assertAlmostEqual(float(re.search(r'barrier ([\d.]+)', out).group(1)), true, delta=.4)


class OneClick(unittest.TestCase):
    """Two files, or one file with both sides, in any order and any format."""
    @classmethod
    def setUpClass(cls):
        from rdkit import Chem
        from rdkit.Chem import AllChem
        cls.block = {}
        for k, s in (('R', 'C=COCC=C'), ('P', 'C=CCCC=O')):
            m = Chem.AddHs(Chem.MolFromSmiles(s))
            AllChem.EmbedMolecule(m, randomSeed=3)
            cls.block[k] = Chem.MolToMolBlock(m)
            cls.block[k + 'pdb'] = Chem.MolToPDBBlock(Chem.RemoveHs(m))

    def names(self, *files):
        R, P = x.sides_of([dict(name=n, text=t) for n, t in files])
        return [sum(o == 2 for o in m.order.values() if o) and ('C=O' if any(o == 2 and 'O' in (m.el[i], m.el[j]) for (i, j), o in m.order.items()) else 'C=C') for m in (R, P)], x.Plan(R, P).notes

    def test_names_tell_the_sides(self):
        for a, b in (('product.mol', 'reactant.mol'), ('claisen_P.mol', 'claisen_R.mol'), ('prod.mol', 'react.mol'), ('end.mol', 'start.mol')):
            sides, _ = self.names((a, self.block['P']), (b, self.block['R']))
            self.assertEqual(sides, ['C=C', 'C=O'], a)

    def test_without_names_the_order_counts(self):
        sides, _ = self.names(('a.mol', self.block['R']), ('b.mol', self.block['P']))
        self.assertEqual(sides, ['C=C', 'C=O'])

    def test_added_hydrogens_are_told(self):
        _, said = self.names(('r.pdb', self.block['Rpdb']), ('p.mol', self.block['P']))
        self.assertIn('8 hydrogens were added to r.pdb', ' '.join(said))

    def test_one_file(self):
        sides, _ = self.names(('claisen.smi', 'C=COCC=C>>C=CCCC=O'))
        self.assertEqual(sides, ['C=C', 'C=O'])
        with self.assertRaisesRegex(x.InputError, 'only one side'):
            self.names(('r.mol', self.block['R']))

    def test_unclear_files(self):
        with self.assertRaisesRegex(x.InputError, 'belong to the product'):
            self.names(*[('%d.mol' % k, self.block['R']) for k in range(3)])

    def blocks(self, *smiles):
        """Every molecule around the same point, as RDKit and Open Babel build them."""
        from rdkit import Chem
        from rdkit.Chem import AllChem
        out = []
        for s in smiles:
            m = Chem.AddHs(Chem.MolFromSmiles(s))
            AllChem.EmbedMolecule(m, randomSeed=3)
            out.append(m)
        return out

    def test_every_molecule_in_its_own_file(self):
        from rdkit.Chem import MolToMolBlock as block
        diene, alkene, ring = self.blocks('C1=CCC=C1', 'C=C', 'C1=CC2CC1CC2')
        for names, order in ((('a.mol', 'b.mol', 'c.mol'), (diene, alkene, ring)), (('a.mol', 'b.mol', 'c.mol'), (diene, ring, alkene)), (('product.mol', 'r1.mol', 'r2.mol'), (ring, diene, alkene))):
            R, P = x.sides_of([dict(name=n, text=block(m)) for n, m in zip(names, order)])
            self.assertEqual((len(R.parts), len(P.parts)), (2, 1), names)
            self.assertGreater((x.distances(R.xyz) + 9 * np.eye(R.n)).min(), .9)
        self.assertIn('Diels–Alder', x.Plan(R, P).mechanisms[0].name)

    def test_two_molecules_in_one_file(self):
        from rdkit.Chem import CombineMols, MolToMolBlock, MolToPDBBlock
        diene, alkene, ring = self.blocks('C1=CCC=C1', 'C=C', 'C1=CC2CC1CC2')
        both = CombineMols(diene, alkene)
        for name, text in (('r.sdf', ''.join(MolToMolBlock(m) + '$$$$\n' for m in (diene, alkene))), ('r.sdf', MolToMolBlock(both) + '$$$$\n'), ('r.pdb', MolToPDBBlock(both))):
            R, P = x.sides_of([dict(name=name, text=text), dict(name='p.mol', text=MolToMolBlock(ring))])
            self.assertEqual(x.formula(R.el), 'C7H10')
            self.assertIn('Diels–Alder', x.Plan(R, P).mechanisms[0].name, name)

    def test_atoms_on_top_of_each_other(self):
        from rdkit.Chem import CombineMols
        both = CombineMols(*self.blocks('C1=CCC=C1', 'C=C'))
        text = x.xyz_text([a.GetSymbol() for a in both.GetAtoms()], both.GetConformer().GetPositions())
        with self.assertRaisesRegex(x.InputError, 'on top of each other'):
            x.read(text, 'r.xyz')

    def test_what_often_goes_unsaid(self):
        for s, word in (('COC(C)=O>>CC(=O)O.CO', 'water was added to the reactant'), ('CC(=O)Cl.CN>>CC(=O)NC', 'HCl was added to the product'), ('CBr.[OH-]>>CO', 'Br− was added to the product'),
                        ('CC(=O)CC(=O)O>>CC(C)=O', 'CO2 was added to the product')):
            p = x.Plan(*(x.read_smiles(w, 2) for w in s.split('>>')))
            self.assertIn(word, ' '.join(p.notes), s)
            self.assertEqual(sorted(p.R.el), sorted(p.P.el))
        with self.assertRaisesRegex(x.InputError, 'lacks H2'):
            x.Plan(x.read_smiles('CCO', 1), x.read_smiles('CC=O', 1))


class Network(unittest.TestCase):
    @staticmethod
    def whole(s):
        m = plan(s).mechanisms[0]
        return x.change_between(m.states[0], m.states[-1])

    def test_forward_and_backward_fit_together(self):
        a, b = 'C=COCC=C', 'C=CCCC=O'
        there, back = x.learned(self.whole(a + '>>' + b)), x.learned(self.whole(b + '>>' + a))
        self.assertAlmostEqual(there[1], -back[1], delta=.01)
        self.assertAlmostEqual(there[0] - back[0], there[1], delta=.01)

    def test_a_long_chain_far_away_changes_little(self):
        """Of a large molecule the network reads what lies around the changing bonds."""
        short, long = (x.learned(self.whole('C=COCC=C%s>>C=CC(%s)CC=O' % (c, c))) for c in ('CC', 'CCCCCCCCCCCC'))
        self.assertAlmostEqual(short[0], long[0], delta=2.)
        self.assertAlmostEqual(short[1], long[1], delta=2.)

    def test_lengths_in_the_transition_state(self):
        """The changing bonds lie between a bond and no bond, and the same from both sides."""
        a, b = 'C=COCC=C', 'C=CCCC=O'
        there, back = (self.whole(v) for v in (a + '>>' + b, b + '>>' + a))
        long = x.learned(there)[3]
        self.assertEqual(sorted(long), sorted(there.broken + there.made))
        for v in long.values():
            self.assertTrue(1.2 < v < 1.8, v)
        self.assertTrue(np.allclose(sorted(long.values()), sorted(x.learned(back)[3].values()), atol=.01))

    def test_radicals_that_add_or_open(self):
        """Barriers of CCSD(T) quality without zero-point energy: methyl and ethene 6.4, a hydrogen atom and ethene 2.0 (BH76)."""
        for s, known, energy in (('[CH3].C=C>>CC[CH2]', 6.4, -27), ('[H].C=C>>C[CH2]', 2.0, -40)):
            v = x.learned(self.whole(s))
            self.assertAlmostEqual(v[0], known, delta=6, msg=s)
            self.assertAlmostEqual(v[1], energy, delta=6, msg=s)

    def test_a_radical_takes_a_hydrogen_atom(self):
        """The collection holds such steps within a molecule only, where the ring costs 15 to 20 kcal/mol more. Between molecules one number per element counts (BH76)."""
        for s, known in (('[OH].C>>O.[CH3]', 6.3), ('O.[CH3]>>[OH].C', 19.5), ('[NH2].C>>N.[CH3]', 13.9), ('[OH].CC>>O.C[CH2]', 3.5), ('[H].C>>[H][H].[CH3]', 15.0), ('[NH2].CC>>N.C[CH2]', 11.3)):
            m = plan(s).mechanisms[0]
            self.assertAlmostEqual(m.height, known, delta=5, msg=s)
        self.assertLess(plan('[CH3].CC>>C.C[CH2]').mechanisms[0].height, 20)

    def test_level_of_theory_for_radicals(self):
        """Larger radicals are asked for at the level of RDB19-Rad, everything else at coupled cluster, and every step of a reaction at the same level."""
        for s, level in (('[CH3].C=C>>CC[CH2]', x.LEVEL), ('[CH3].C=CCCCCCC>>CC[CH]CCCCCC', 3), ('C=COCC=CCCCCC>>O=CCC(CCCCC)C=C', x.LEVEL)):
            self.assertEqual({x.level_for(t) for m in plan(s).mechanisms for t in map(x.change_between, m.states, m.states[1:])}, {level}, s)

    def test_a_large_radical_takes_a_hydrogen_atom(self):
        """Here the mean of the rule and of the network counts."""
        t = self.whole('[CH3].CCCCCCCC>>C.CCCCCC[CH]C'); v, net = x.learned(t), x.both_ways(*x.in_numbers(t), 3)
        rule = max(x.marcus(x.taken(t), net[1]), net[1], 0.)
        self.assertAlmostEqual(v[0], (rule + net[0]) / 2, delta=.01)
        self.assertEqual(v[1], net[1])

    def test_used_up_to_the_size_it_learned_from(self):
        """Rings and double bonds stay whole. If more atoms remain than it learned from, the rules give all numbers of the reaction."""
        s = 'c1ccc2cc3ccccc3cc2c1.O=C1C=CC(=O)O1>>O=C1OC(=O)C2C1C1c3ccccc3C2c2ccccc12'
        self.assertIsNotNone(x.learned(self.whole(s)))
        keep = x.around_the_centre.__defaults__
        try:
            x.around_the_centre.__defaults__ = (10,)
            self.assertIsNone(x.learned(self.whole(s)))
            self.assertTrue(x.too_large(self.whole(s)))
            self.assertEqual([v for v in plan(s).mechanisms[0].sure if v], [])
        finally:
            x.around_the_centre.__defaults__ = keep

    def test_a_ring_of_eight_is_not_a_chain(self):
        """Seven- and eight-membered rings are marked; the smallest ring of an atom counts, and a benzene ring stays aromatic."""
        m = x.read_smiles('O=C1CCCCCc2ccccc12', 1)
        near, order, ring, atoms = x.side_of(m)
        self.assertEqual({5, 6}, {atoms[a] for a in range(m.n) if m.el[a] == 'C'})
        self.assertEqual(sum(v == 5 for v in ring.values()), 7)


class MechanismNames(unittest.TestCase):
    def test_a_group_that_leaves_and_comes_back(self):
        names = [m.name for m in plan('C=COCC=C>>C=CCCC=O').mechanisms]
        self.assertIn('Bond cleavage, then capture of the cation', names)
        self.assertNotIn('E1 elimination', ' '.join(names))

    def test_sn1_and_e1_keep_their_names(self):
        self.assertIn('SN1 substitution', ' '.join(m.name for m in plan('CC(C)(C)Br.[Cl-]>>CC(C)(C)Cl.[Br-]').mechanisms))
        self.assertIn('E1 elimination', ' '.join(m.name for m in plan('CC(C)(C)Br.O>>C=C(C)C.[Br-].[OH3+]').mechanisms))


class Evidence(unittest.TestCase):
    def test_learned_values_only_where_they_apply(self):
        """No reaction in the library moves a charge, so such a step must not use it."""
        self.assertIsNone(plan('[Cl-].CBr>>CCl.[Br-]').parts[0].fact)
        self.assertIsNotNone(plan('C=CC=C.C=C>>C1CCC=CC1').parts[0].fact)

    def test_every_number_leads_to_its_reactions(self):
        """The count that is shown is the number of lines in the list, and their median is the barrier that is shown."""
        p = plan('C=CC=C.C=C>>C1CCC=CC1').parts[0]
        n, rows = x.behind(p.step)
        self.assertEqual((n, len(rows)), (p.fact['count'], p.fact['count']))
        self.assertAlmostEqual(float(np.median([r['barrier'] for r in rows])), p.fact['barrier'][2], delta=.06)
        self.assertTrue(all(r['id'].startswith(('MR_', 'RXN_')) for r in rows))

    def test_the_count_is_the_same_everywhere(self):
        """Also where only rougher groups are known, as for the Claisen rearrangement."""
        for s in ('C=COCC=C>>C=CCCC=O', 'C=CC=C.C=C>>C1CCC=CC1', 'C=C.C=C>>C1CCC1'):
            p = plan(s)
            q = json.loads(x.make(p)['summary.json'])['steps'][0]
            self.assertEqual(q['known']['count'], p.parts[0].fact['count'])
            self.assertEqual(q['distances_from'], 'the graph network')

    def test_lengths_of_known_reactions_where_the_network_does_not_answer(self):
        """A reaction of ions: the distances name the same count."""
        p = plan('[Cl-].CBr>>CCl.[Br-]')
        q = json.loads(x.make(p)['summary.json'])['steps'][0]
        self.assertNotEqual(q['distances_from'], 'the graph network')


class Window(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.server = x.Server(0)
        threading.Thread(target=cls.server.serve_forever, daemon=True).start()

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown(); cls.server.server_close()

    def post(self, a, body, token=None):
        q = urllib.request.Request('http://127.0.0.1:%d/api/%s' % (self.server.server_address[1], a), json.dumps(body).encode(), {'X-Token': token or self.server.token})
        return urllib.request.urlopen(q).read()

    def test_answers_only_with_the_token(self):
        body = {'reactant': {'text': 'C=COCC=C'}, 'product': {'text': 'C=CCCC=O'}}
        with self.assertRaises(urllib.error.HTTPError) as e:
            self.post('plan', body, 'wrong')
        self.assertEqual(e.exception.code, 403); e.exception.close()
        r = json.loads(self.post('plan', body))
        z = zipfile.ZipFile(io.BytesIO(self.post('zip', {'id': r['id']})))
        self.assertIn('findmechanism/README.md', z.namelist())

    def test_files_at_once(self):
        r = json.loads(self.post('plan', {'files': [{'name': 'rxn.smi', 'text': 'C=COCC=C>>C=CCCC=O'}]}))
        self.assertIn('[3,3]', r['summary']['mechanisms'][r['summary']['chosen']]['name'])
        turned = json.loads(self.post('plan', {'files': [{'name': 'rxn.smi', 'text': 'C=COCC=C>>C=CCCC=O'}], 'turn': True}))
        self.assertGreater(turned['summary']['steps'][0]['estimated_energy'], r['summary']['steps'][0]['estimated_energy'])

    def test_a_word_in_the_place_of_a_number(self):
        for k in ('ps', 'cores', 'spacing'):
            with self.assertRaises(urllib.error.HTTPError) as e:
                self.post('plan', {'reactant': {'text': 'C=COCC=C'}, 'product': {'text': 'C=CCCC=O'}, 'options': {k: '20 ps'}})
            self.assertEqual(e.exception.code, 400); self.assertIn('20 ps', json.loads(e.exception.read())['error']); e.exception.close()

    def test_the_list_is_in_the_order_of_its_numbers(self):
        for s in ('COC(C)=O.O>>CC(=O)O.CO', 'CC(C)=O>>C=C(C)O'):
            a, b = s.split('>>')
            v = [m['estimated_barrier'] for m in json.loads(self.post('plan', {'reactant': {'text': a}, 'product': {'text': b}}))['summary']['mechanisms']]
            self.assertEqual(v, sorted(v))

    def test_data_page_and_list(self):
        d = json.loads(self.post('data', {}))
        self.assertEqual({s['name'] for s in d['sets'] if s['role'] == 'training'}, {'RGD1', 'Reaction-QM'})
        self.assertGreater(d['counts']['RGD1']['training'], 100000)
        r = json.loads(self.post('plan', {'reactant': {'text': 'C=CC=C.C=C'}, 'product': {'text': 'C1CCC=CC1'}}))
        b = json.loads(self.post('behind', {'id': r['id'], 'step': 0}))
        self.assertEqual(b['count'], r['summary']['steps'][0]['known']['count'])
        self.assertIn('set,id,', self.post('behind', {'id': r['id'], 'step': 0, 'csv': True}).decode())


if __name__ == '__main__':
    unittest.main()
