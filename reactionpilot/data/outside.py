#!/usr/bin/env python3
"""Tests of ReactionPilot on collections that it did not learn from.

    outside.py FOLDER TEST [PART PARTS]     one of the tests below, or one part of it (writes FOLDER/outside/TEST_PART.json)
    outside.py FOLDER write                 put the parts together, print the results and write them into reactionpilot_sources.json

bonds           which bonds change? 1,000 reactions of RDB7 and 1,000 kept-aside ones of Reaction-QM, given as molecules with their atoms in any order
paths           does the recommended variable rise along real reaction paths (3,000 kept-aside reactions of Reaction-QM), and does anything move behind it?
transition1x    the same for 1,500 paths of Transition1x, and the distances in its transition states
rdb7            energies and barriers against CCSD(T)-F12
bh9             energies and barriers against BH9, from the structures of reactants and products as the authors give them
qmrxn20         distances in the transition states of SN2 and E2 reactions, in which a charge moves
functionals     the default functional of the Gaussian and ORCA input against CCSD(T)-F12 (RDB7)

FOLDER holds the provider's files in reactionqm, t1x, rdb7, bh9 and qmrxn20 (names and addresses: reactionpilot_sources.json). Reactions that occur among the
learned ones, in either direction, are left out of `bonds`, `rdb7` and the distances of `transition1x`; in `bh9` two of the 143 occur among them.
`paths` and `transition1x` need h5py.
"""
import collections
import csv
import glob
import hashlib
import json
import os
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import training as t                                            # noqa: E402

x = t.x


def by_chance(names, most):
    """The same choice in every run: the names in the order of their hashes."""
    return sorted(names, key=lambda n: hashlib.sha1(n.encode()).hexdigest())[:most]


def learned():
    return {r['reaction'] for r in t.read([t.RECORDS]) if r['use'] == 'training'}


def changes(R, P):
    return sorted(set(R.sigma) - set(P.sigma)), sorted(set(P.sigma) - set(R.sigma))


def graphs(a, b):
    """Both sides from SMILES in which every atom has a number."""
    (ea, ba), (eb, bb) = t.mapped(a), t.mapped(b)
    if ea != eb:
        raise ValueError('not the same atoms: %s %s' % (a, b))
    order = sorted(ea)
    at, el = {n: i for i, n in enumerate(order)}, [ea[n] for n in order]
    return [x.Mol(el, None, [(at[i], at[j]) for i, j in bonds], 0) for bonds in (ba, bb)]


def joined(parts):
    """Several molecules side by side as one structure."""
    el, xyz, at = [], [], 0.
    for m in parts:
        el += m.el
        xyz.append(m.xyz - m.xyz.min(0) + [at, 0, 0])
        at = float(xyz[-1][:, 0].max()) + 8
    return x.Mol(el, np.concatenate(xyz), charge=0)


def recommended(step):
    """The first variable that the tool offers. With more than four changing bonds the choice depends on the path that the tool draws itself."""
    path = None
    if len(step.changed) > 4:
        if step.R.xyz is None:
            sides = [x.Mol(m.el, x.build(m.el, m.sigma, 0), m.sigma, 0) for m in (step.R, step.P)]
            step = x.Step(*sides, step.broken, step.made)
        path = x.way(step, x.middles(step, x.middle_lengths(step)[0], 8)[0][0], 21)
    return x.variables(step, None, path)[0][0]


def lengths(path, bonds):
    return np.array([np.linalg.norm(path[:, i] - path[:, j], axis=1) for i, j in bonds])


def way_back(v):
    """The longest way that a variable goes back along a path, as a share of its range."""
    v = v if v[-1] > v[0] else -v
    return round(float((np.maximum.accumulate(v) - v).max() / max(v[-1] - v[0], 1e-3)), 4)


def behind(v, B, same=.1):
    """The largest change of a reacting bond (Å) between two points of the path at which the variable is the same within 0.1 Å."""
    move = abs(B[:, :, None] - B[:, None, :]).max(0)
    return round(float(move[abs(v[:, None] - v[None]) < same].max()), 3)


# ---------------------------------------------------------------- the tests: each gives a list of rows

def bonds(folder, mine, most=1000):
    """The molecules as somebody gives them who does not know the answer: no numbers, the atoms of the product in another order. Right means the same bonds
    as in the data set, where atoms that are alike count as the same."""
    known, cases = learned(), []
    with open(os.path.join(folder, 'rdb7', 'ccsdtf12_dz.csv'), encoding='utf-8') as table:
        for r in csv.DictReader(table):
            cases.append(('RDB7 ' + r['idx'], r['rsmi'], r['psmi']))
    kept = {r['id'] for r in t.read([t.RECORDS]) if r['set'] == 'Reaction-QM' and r['use'] == 'test'}
    chosen = set(by_chance([c[0] for c in cases], most)) | {'Reaction-QM ' + i for i in by_chance(sorted(kept), most)}
    with open(os.path.join(folder, 'reactionqm', 'B3LYPD3_TZVP_reaction_info.csv'), encoding='utf-8') as table:
        cases += [('Reaction-QM ' + r['reaction_id'], *r['reaction_smiles'].split('>>')) for r in csv.DictReader(table) if r['reaction_id'] in kept]
    for name, a, b in mine([c for c in cases if c[0] in chosen]):
        R, P = graphs(a, b)
        broken, made = changes(R, P)
        if not 0 < len(broken) + len(made) < 7 or t.reaction_number(R, P) in known:
            continue
        to = np.random.default_rng(int(hashlib.sha1(name.encode()).hexdigest()[:8], 16)).permutation(P.n).tolist()          # atom i becomes atom to[i]
        back = {j: i for i, j in enumerate(to)}
        mixed = x.Mol([P.el[back[j]] for j in range(P.n)], None, [(to[i], to[j]) for i, j in P.sigma], 0)
        kind = x.Graph(R.el, R.sigma).colours([()])[0].tolist()
        alike = lambda lost, new: tuple(sorted(tuple(sorted((kind[i], kind[j]))) for i, j in some) for some in (lost, new))
        start, true = time.time(), alike(broken, made)
        try:
            plan = x.Plan(x.Mol(R.el, None, R.sigma, 0), mixed)
        except x.InputError as e:
            yield [name.split()[0], len(broken) + len(made), 0, 0, 0, str(e)[:80]]
            continue
        first, every = plan.mechanisms[0].base, [alike(s.broken, s.made) for s in plan.candidates]
        yield [name.split()[0], len(broken) + len(made), int(alike(first.broken[:], first.made[:]) == true), int(true in every), len(first.changed), round(time.time() - start, 2)]


def paths(folder, mine, most=3000):
    import h5py
    f = h5py.File(os.path.join(folder, 'reactionqm', 'B3LYPD3_TZVP_IRC.h5'), 'r')
    some = set(mine(by_chance([r['id'] for r in t.read([t.RECORDS]) if r['set'] == 'Reaction-QM' and r['use'] == 'test'], most)))
    with open(os.path.join(folder, 'reactionqm', 'B3LYPD3_TZVP_reaction_info.csv'), encoding='utf-8') as table:
        for r in csv.DictReader(table):
            if r['reaction_id'] in some:
                R, P = graphs(*r['reaction_smiles'].split('>>'))
                broken, made = changes(R, P)
                X = np.array(f[r['reaction_id']]['coordinates'], float)
                jump = int(np.argmax(((X[1:] - X[:-1]) ** 2).sum((1, 2)))) + 1          # the file begins at the top: one way down, then the other
                X = X[[*range(len(X) - 1, jump - 1, -1), *range(jump)]]
                B = lengths(X, broken + made)
                one = B[int(np.argmax(np.ptp(B, axis=1)))]
                v = recommended(x.Step(R, P, broken, made)).values(X)
                yield [len(broken) + len(made), way_back(v), behind(v, B), way_back(one), behind(one, B)]


def transition1x(folder, mine, most=1500):
    import h5py
    f = h5py.File(os.path.join(folder, 't1x', 'Transition1x.h5'), 'r')['data']
    known = learned()
    for name in mine(by_chance(['%s/%s' % (form, r) for form in f for r in f[form]], most)):
        g = f[name]
        el = [x.ELEMENTS[int(e)] for e in g['atomic_numbers'][()]]
        a, b, ts = (np.array(g[w]['positions'][()], float).reshape(-1, 3) for w in ('reactant', 'product', 'transition_state'))
        R, P = (x.Mol(el, q, charge=0) for q in (a, b))
        broken, made = changes(R, P)
        if not 0 < len(broken) + len(made) < 7:
            continue
        step = x.Step(R, P, broken, made)
        X = np.concatenate([[a], g['positions'][()][-8:], [b]])                          # the last band of the search
        B, at, D = lengths(X, broken + made), x.middle_lengths(step)[0], x.distances(ts)
        v, one = recommended(step).values(X), B[int(np.argmax(np.ptp(B, axis=1)))]
        new = t.reaction_number(R, P) not in known
        yield [len(broken) + len(made), way_back(v), way_back(one), int(new), [[round(float(abs(q - D[p])), 3) for q in (x.usual_middle((el[p[0]], el[p[1]])), at[p])] for p in broken + made]]


def guesses(step):
    """Energy and barrier of a step, from rules and textbook alone and as the tool gives them; None if there are charges."""
    gain = t.heat_pieces(step.R, step.P)
    if gain is None or not x.plain_step(step):
        return None
    old, new = (sum(v * value(q) for q, v in gain.items() if q != 'molecules') for value in (x.textbook, x.value_of))
    return [round(float(q), 2) for q in (old, new, x.barrier_from(x.intrinsic(step), old, bool(step.hops())), x.barrier(step, new))]


def rdb7(folder, mine):
    known = learned()
    with open(os.path.join(folder, 'rdb7', 'ccsdtf12_dz.csv'), encoding='utf-8') as table:
        for r in mine(list(csv.DictReader(table))):
            R, P = graphs(r['rsmi'], r['psmi'])
            broken, made = changes(R, P)
            if 0 < len(broken) + len(made) < 7 and t.reaction_number(R, P) not in known:
                g = guesses(x.Step(R, P, broken, made))
                if g:
                    yield g + [float(r['dHrxn298']), float(r['dE0'])]


def bh9(folder, mine):
    place = os.path.join(folder, 'bh9', 'x', 'BH9_SI')
    with open(os.path.join(place, 'Reference.org'), encoding='utf-8') as table:
        rows = [[w.strip() for w in line.split('|')[1:-1]] for line in table if re.match(r'\|\s*\d', line)]
    for _, _, kind, name, barrier, _, energy in mine(rows):
        sides, plain = [], True
        for side in 'RP':
            parts = []
            for f in sorted(glob.glob(os.path.join(place, 'XYZ_files', name + side + '*.xyz'))):
                with open(f, encoding='utf-8') as text:
                    parts.append(x.read_xyz(text.read(), os.path.basename(f)))
                    plain &= parts[-1].title is not None and open(f, encoding='utf-8').read().split('\n')[1].split() == ['0', '1']
            sides.append(parts)
        if not plain:
            continue                                            # radicals and ions: nothing was learned for them
        try:
            plan = x.Plan(*map(joined, sides))
        except x.InputError as e:
            yield [kind, name, str(e)]
            continue
        m = plan.mechanisms[0]
        steps = [s for s in plan.candidates[:12] if s.changed and x.plain_step(s)]
        g = min((q for q in map(guesses, steps) if q), key=lambda q: q[3], default=None)
        yield [kind, name, len(m.steps), round(m.energies[-1], 1), round(max(m.heights), 1), float(energy), float(barrier), g]


def qmrxn20(folder, mine):
    """The bonds of the reaction are found from the elements in the file name and the shape: nucleophile and leaving group in line at one carbon (SN2), or base,
    hydrogen, two carbons and leaving group (E2)."""
    leaving, coming = dict(A='F', B='Cl', C='Br'), dict(A='H', B='F', C='Cl', D='Br')
    for f in mine(sorted(glob.glob(os.path.join(folder, 'qmrxn20', 'x', 'transition-states', '*', '*.xyz')))):
        kind, label = f.split(os.sep)[-2], os.path.basename(f)[:-4].split('_')
        with open(f, encoding='utf-8') as text:
            L = text.read().split('\n')
        el, xyz = zip(*[(w[0], [float(v) for v in w[1:4]]) for w in (line.split() for line in L[2:2 + int(L[0])])])
        xyz, X, Y = np.array(xyz), leaving[label[4]], coming[label[5]]
        d, n, C, best = x.distances(xyz), len(el), [i for i, e in enumerate(el) if e == 'C'], None
        if kind == 'sn2':
            for c in C:
                for i in (k for k in range(n) if el[k] == X and d[c, k] < 3.6):
                    for j in (k for k in range(n) if el[k] == Y and k != i and d[c, k] < 3.6):
                        a, b = xyz[i] - xyz[c], xyz[j] - xyz[c]
                        if a @ b / np.linalg.norm(a) / np.linalg.norm(b) < -.866:
                            best = min(best or (99,), (d[c, i] + d[c, j], ('x', 'C-' + X, d[c, i]), ('+', 'C-' + Y, d[c, j])))
        else:
            for h in (k for k in range(n) if el[k] == 'H'):
                cb = min(C, key=lambda c: d[c, h])
                for j in (k for k in range(n) if el[k] == Y and k != h and d[h, k] < 2.3 and d[cb, h] < 2.):
                    for i in (k for k in range(n) if el[k] == X and k != j):
                        ca = min(C, key=lambda c: d[c, i])
                        if ca != cb and d[ca, cb] < 1.6:
                            best = min(best or (99,), (d[h, j] + d[cb, h], ('x', 'C-' + X, d[ca, i]), ('x', 'C-H', d[cb, h]), ('+', 'H-' + Y, d[h, j])))
        for _, pair, true in (best or ())[1:]:
            key = '-'.join(sorted(pair.split('-')))
            other = x.library()['bonds'].get(key)
            if other:                                           # the pairs of elements for which something was learned
                yield [kind, key, round(abs(x.usual_middle(tuple(key.split('-'))) - true), 3), round(abs(other[1] - true), 3)]


def functionals(folder, mine):
    tables = []
    for name in ('ccsdtf12_dz', 'wb97xd3', 'b97d3'):
        with open(os.path.join(folder, 'rdb7', name + '.csv'), encoding='utf-8') as table:
            tables.append({(r['rsmi'], r['psmi']): (float(r['dE0']), float(r['dHrxn298'])) for r in csv.DictReader(table)})
    for k in mine(sorted(tables[0])):
        yield [[round(q[k][w] - tables[0][k][w], 3) for w in (0, 1)] if k in q else None for q in tables[1:]]


TESTS = dict(bonds=bonds, paths=paths, transition1x=transition1x, rdb7=rdb7, bh9=bh9, qmrxn20=qmrxn20, functionals=functionals)


# ---------------------------------------------------------------- from the rows to numbers and words

def percent(v):
    return round(100 * float(np.mean(v)), 1)


def numbers(name, rows):
    if name == 'paths':
        a = np.array(rows, float)
        return dict(paths=len(a), back=dict(recommended=percent(a[:, 1] > .05), one_distance=percent(a[:, 3] > .05)), behind=dict(recommended=percent(a[:, 2] > .5), one_distance=percent(a[:, 4] > .5)),
                    steady=percent(a[:, 1] <= .1), many=dict(paths=int((a[:, 0] > 4).sum()), behind=percent(a[a[:, 0] > 4, 2] > .5)))
    if name == 'transition1x':
        a, e = np.array([r[:3] for r in rows], float), np.array([q for r in rows if r[3] for q in r[4]])
        return dict(paths=len(a), back=dict(recommended=percent(a[:, 1] > .05), one_distance=percent(a[:, 2] > .05)), steady=percent(a[:, 1] <= .1),
                    new=sum(r[3] for r in rows), distances=dict(before=t.size(e[:, 0]), after=t.size(e[:, 1])))
    if name == 'bonds':
        out = {}
        for word in ('RDB7', 'Reaction-QM'):
            a = np.array([r[1:5] for r in rows if r[0] == word], int)
            out[word] = dict(reactions=len(a), first=percent(a[:, 1]), among=percent(a[:, 2]), shorter=percent((a[:, 1] == 0) & (a[:, 3] < a[:, 0])))
        return out
    if name == 'rdb7':
        a = np.array([r[:6] for r in rows], float)
        return dict(reactions=len(a), energies=dict(before=t.size(a[:, 0] - a[:, 4]), after=t.size(a[:, 1] - a[:, 4])), barriers=dict(before=t.size(a[:, 2] - a[:, 5]), after=t.size(a[:, 3] - a[:, 5])))
    if name == 'bh9':
        good = [r for r in rows if len(r) > 3]
        a = np.array([r[3:7] for r in good], float)
        return dict(reactions=len(good), not_read=[r[:3] for r in rows if len(r) == 3], energy=t.size(a[:, 0] - a[:, 2]), barrier=t.size(a[:, 1] - a[:, 3]), bias=round(float(np.median(a[:, 1] - a[:, 3])), 1),
                    kinds={k: [len(v), round(float(np.mean(np.abs(v))), 1)] for k in dict.fromkeys(r[0] for r in good) for v in [[r[4] - r[6] for r in good if r[0] == k]]})
    if name == 'qmrxn20':
        by = collections.defaultdict(list)
        for kind, key, old, new in rows:
            by[kind + ' ' + key].append((old, new))
        return {k: dict(n=len(v), table=round(float(np.mean([q[0] for q in v])), 2), learned=round(float(np.mean([q[1] for q in v])), 2)) for k, v in sorted(by.items())}
    out = {}
    for k, word in enumerate(('wB97X-D3', 'B97-D3')):
        a = np.array([r[k] for r in rows if r[k]])
        out[word] = dict(reactions=len(a), barrier=t.size(a[:, 0]), bias=round(float(a[:, 0].mean()), 1), enthalpy=t.size(a[:, 1]))
    return out


def words(n):
    """One sentence for every set, made from the numbers."""
    pair = lambda q: '%.2f → %.2f' % (q['before']['mean'], q['after']['mean'])
    m, p, u, r, b, q, f = (n.get(k) for k in TESTS)
    out = {}
    if p:
        out['Reaction-QM'] = ('Paths of %s kept-aside reactions: the recommended variable rises to the end in %.1f %% of them (never back by more than a tenth of its range). In %.1f %% a reacting bond moves by more '
                              'than 0.5 Å while the variable stands still; with a single distance as the variable that happens in %.1f %%.' % (
                                  format(p['paths'], ','), p['steady'], p['behind']['recommended'], p['behind']['one_distance']))
    if u:
        out['Transition1x'] = '%s paths: the recommended variable rises to the end in %.1f %%. Mean error of the distances in the transition state, from the table and as learned: %s Å (%s new reactions).' % (
            format(u['paths'], ','), u['steady'], pair(u['distances']), format(u['new'], ','))
    if r:
        out['RDB7'] = '%s new reactions, mean error without and with what was learned: energy %s, barrier %s kcal/mol.' % (format(r['reactions'], ','), pair(r['energies']), pair(r['barriers']))
        if f:
            w, o = f['wB97X-D3'], f['B97-D3']
            out['RDB7'] += ' For the choice of the functional: wB97X-D3, the default of the ORCA input, misses the barriers of CCSD(T)-F12 by %.1f kcal/mol on average (B97-D3: %.1f; %s reactions).' % (
                w['barrier']['mean'], o['barrier']['mean'], format(w['reactions'], ','))
    if b:
        out['BH9'] = '%s reactions without charges and radicals, from the files as they are: mean error of the energy %.1f and of the barrier %.1f kcal/mol.' % (b['reactions'], b['energy']['mean'], b['barrier']['mean'])
    if m:
        for word, about in (('Reaction-QM', 'kept-aside'), ('RDB7', 'new')):
            out[word] = ('Which bonds change was found from the bare molecules for %.1f %% of %s %s reactions. ' % (m[word]['first'], format(m[word]['reactions'], ','), about)) + out.get(word, '')
    if q:
        s, e = q.get('sn2 C-Cl'), q.get('e2 C-Cl')
        out['QMrxn20'] = 'Distance C–Cl in the transition state, mean error of the usual value and of the learned one: SN2 %.2f and %.2f Å, E2 %.2f and %.2f Å. So what was learned from neutral molecules is not used for steps in which a charge moves.' % (
            s['table'], s['learned'], e['table'], e['learned'])
    return out


def write(folder):
    out = {}
    for name in TESTS:
        rows = []
        for f in sorted(glob.glob(os.path.join(folder, 'outside', name + '_*.json'))):
            with open(f, encoding='utf-8') as part:
                rows += json.load(part)
        if rows:
            out[name] = numbers(name, rows)
    print(json.dumps(out, indent=1))
    with open(t.SOURCES, encoding='utf-8') as f:
        sources = json.load(f)
    sources['results']['outside'] = out
    said = words(out)
    for s in sources['sets']:
        if s['name'] in said:
            s['result'] = said[s['name']]
            print(s['name'] + ':', s['result'])
    with open(t.SOURCES, 'w', encoding='utf-8') as f:
        json.dump(sources, f, indent=1, ensure_ascii=False)


def main(folder='', name='', part=0, parts=1):
    if name == 'write':
        return write(folder)
    if name not in TESTS:
        return print(__doc__)
    start, part, parts = time.time(), int(part), int(parts)
    rows = list(TESTS[name](folder, lambda items: items[part::parts]))
    os.makedirs(os.path.join(folder, 'outside'), exist_ok=True)
    with open(os.path.join(folder, 'outside', '%s_%03d.json' % (name, part)), 'w') as f:
        json.dump(rows, f)
    print(name, part, len(rows), 'rows, %.0f s' % (time.time() - start))
    if parts == 1:
        print(json.dumps(numbers(name, rows), indent=1))


if __name__ == '__main__':
    main(*sys.argv[1:])
