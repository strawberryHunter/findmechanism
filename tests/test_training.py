"""Is what the tool says about its data true? (python -m unittest tests.test_training; no downloads)"""
import collections, json, os, re, sys, unittest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'findmechanism', 'data'))
import training as t
import findmechanism as x


class Small(unittest.TestCase):
    """The rules, on a few lines made by hand."""
    LINE = dict(set='RGD1', use='training', close='C4xC4.', exact='CxC.', shape='x.: C-C > 0', types='C-C > 0', own_forward='30.0', own_backward='30.0', heat='20', pieces='C-C:-1', smiles='')

    def rows(self, barriers, **more):
        return [dict(self.LINE, id='MR_%d_0' % k, reaction='%010x' % (10 * k), forward='%.2f' % f, backward='%.2f' % b, lengths='xC-C:%.3f' % d, **more) for k, (f, b, d) in enumerate(barriers)]

    def test_count_is_the_number_of_reactions(self):
        """A pattern that reads the same backward counts every reaction once, not twice."""
        same = dict(close='', exact='C+CxC+Cx', shape='+x+x: C-C C-C > C-C C-C', types='C-C C-C > C-C C-C')
        rows = [dict(r, **same) for r in self.rows([(100., 100., 2.4)] * 9)]
        self.assertEqual(t.turned('exact', 'C+CxC+Cx'), 'C+CxC+Cx')
        self.assertEqual(t.learn_patterns(rows)['exact']['C+CxC+Cx'][0], 9)

    def test_names_of_the_reaction_backward(self):
        """The name of the pattern of the reversed step is the turned name, on every level and for rings, chains and neither."""
        for lines in (('C=COCC=C', 'C=CCCC=O'), ('C=CC=C.C=C', 'C1CCC=CC1'), ('CO.C=O', 'COCO'), ('CC(=O)OC.O', 'CC(=O)O.OC'), ('C1CO1', 'CC=O'), ('CC.C=C', 'CCCC')):
            a, b = (x.read_smiles(s, 1) for s in lines)
            for s in x.possible_steps(a, b)[:4]:
                back = x.Step(s.P, s.R, s.made, s.broken)
                self.assertEqual(x.patterns(s, True), x.patterns(back), lines)
                self.assertEqual(tuple(x.name_backward(l, x.name_backward(l, n)) for l, n in zip(x.LEVELS, x.patterns(s))), x.patterns(s), lines)

    def test_medians(self):
        rows = self.rows([(20., 5., 2.0), (25., 8., 2.05), (30., 10., 2.1), (35., 12., 2.15), (40., 15., 2.2)])
        row = t.learn_patterns(rows)['types']['C-C > 0']
        self.assertEqual((row[0], row[3], row[6]['xC-C'][0]), (5, 30., 2.1))
        self.assertEqual(row[7][:2], [20., 30.])                # at the median energy, 20, the barrier is 30

    def test_slope_of_the_barrier(self):
        """Barriers that do not follow the energy give a flat line, barriers that follow it one for one a steep line, and few reactions stay near one half."""
        for rise, few in ((0., False), (1., False), (0., True)):
            some = [(-40., .1), (0., .2)] if few else [(e, .1) for e in range(-60, 61, 4)]
            row = t.learn_patterns(self.rows([(70 + rise * e, 70 + rise * e - e, 2.) for e, _ in some] * (2 if few else 1)))['types']['C-C > 0']
            slope = row[7][2]
            self.assertTrue(abs(slope - rise) < .07 if not few else .15 < slope < .5, (rise, few, slope))

    def test_kinds_that_are_rare(self):
        """Steps of a kind that hardly ever occurs are remembered together, by the number of bonds that change."""
        odd = [dict(r, types='C-%s > 0' % e, close='', exact='', shape='x.: C-%s > 0' % e) for e, r in zip('CNOSP', self.rows([(50., 50., 2.)] * 5))]
        self.assertEqual(t.learn_patterns(odd)['rare'], {'1 chain': [5, 50.]})

    def test_intrinsic_barrier_gives_both_directions(self):
        for f, b in ((30., 10.), (60., 90.), (12.5, 50.)):
            i = t.intrinsic_of(f, b)
            self.assertAlmostEqual(x.marcus(i, f - b), f, 6)
            self.assertAlmostEqual(x.marcus(i, b - f), b, 6)

    def test_which_intermediates_hold(self):
        """A sign of those that fall apart gets a negative weight, one that is rare gets none, and the share that holds is met."""
        line = dict(id='MR_0_0', use='training', elements='C O H H H', bonds='0-1 0-2 0-3 1-4', charges='', open='', became='')
        rows = [dict(line, charges='0:1 1:-1', held='1' if k % 10 == 0 else '0') for k in range(200)] + [dict(line, held='1' if k % 10 else '0') for k in range(200)] + [dict(line, open='0', held='1')] * 5
        w = t.learn_holds(rows)
        self.assertEqual(w['all'][1], 405)
        self.assertLess(w['1+ 1-'][0], 0)
        self.assertFalse([k for k, v in w.items() if v[1] < 20])
        test = t.holds_test([dict(r, use='test') for r in rows[:400]], w)
        self.assertEqual((test['intermediates'], test['held']), (400, 200))
        self.assertGreater(test['order_right'], .85)

    def test_role_comes_from_the_reaction_alone(self):
        self.assertTrue(t.is_test('000000000a'))
        self.assertFalse(t.is_test('000000000b'))


class Shipped(unittest.TestCase):
    """The files that come with the tool."""
    @classmethod
    def setUpClass(cls):
        cls.said = list(t.check())

    def test_check_finds_nothing_wrong(self):
        for good, words in self.said:
            self.assertTrue(good, words)
        self.assertGreaterEqual(len(self.said), 5)

    def test_check_notices_a_change(self):
        """One number changed in the library, or one reaction moved from the test to the training."""
        rows = t.read([t.RECORDS])
        with open(t.LIBRARY, encoding='utf-8') as f:
            library = json.load(f)
        library['pieces']['C-C'] += .1
        self.assertIn(False, [good for good, _ in t.check(rows, library)])
        k = next(k for k, r in enumerate(rows) if r['use'] == 'test')
        rows[k] = dict(rows[k], use='training')
        self.assertIn(False, [good for good, _ in t.check(rows)])

    def test_every_source_is_complete(self):
        with open(t.SOURCES, encoding='utf-8') as f:
            sets = json.load(f)['sets']
        self.assertEqual({s['name'] for s in sets if s['role'] == 'training'}, set(t.SETS))
        for s in sets:
            for word in ('name', 'role', 'provider', 'url', 'licence', 'what', 'why'):
                self.assertTrue(s.get(word), (s['name'], word))
            for f in s.get('files', ()):
                self.assertRegex(f['md5'], r'^[0-9a-f]{32}$', f['name'])
                self.assertTrue(f['published'] in (None, f['md5']), f['name'])


class Command(unittest.TestCase):
    def test_check_from_the_command_line(self):
        """findmechanism --check goes through every line of the list and answers with 0 when nothing is wrong."""
        import contextlib, io
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = x.main(['--check'])
        self.assertEqual(code, 0, out.getvalue())
        self.assertIn('Nothing wrong found', out.getvalue())
        self.assertNotIn('WRONG', out.getvalue())


if __name__ == '__main__':
    unittest.main()
