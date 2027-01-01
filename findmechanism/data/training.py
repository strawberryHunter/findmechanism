#!/usr/bin/env python3
"""What FindMechanism learned from public data, and how anybody can do it again.

    training.py check [FOLDER]                         is all this true? Without FOLDER from the lines that come with the tool (half a minute),
                                                       with FOLDER also from the provider's files in FOLDER/rgd1 and FOLDER/reactionqm (needs h5py)
    training.py records SET FOLDER OUT [PART PARTS]    one line for every reaction in the provider's files (needs h5py)
    training.py smiles SET FOLDER RECORDS              fill in the SMILES of these lines (needs RDKit)
    training.py library RECORDS ...                    from the lines to the numbers that the tool uses, and the test on reactions kept aside
    training.py intermediates OUT ...                  take over the lines of intermediates.py, and learn from them which intermediates hold

A reaction belongs to the test if the number made from its molecules (elements and bonds, both directions alike) can be divided by 10, which is
one reaction in ten. Copies of a reaction therefore always stay on one side, also when two sets contain the same one.
"""
import collections
import csv
import gzip
import hashlib
import io
import json
import math
import os
import random
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import findmechanism as x                                      # noqa: E402

LIBRARY, RECORDS, SOURCES, STATES = (os.path.join(os.path.dirname(HERE), n) for n in ('findmechanism_library.json', 'findmechanism_records.csv.gz', 'findmechanism_sources.json', 'findmechanism_intermediates.csv.gz'))
FIELDS = ['set', 'id', 'reaction', 'use', *x.LEVELS, 'forward', 'backward', 'own_forward', 'own_backward', 'lengths', 'heat', 'pieces', 'smiles']
OTHER_ENDS = os.path.join(HERE, 'other_ends.txt')                 # reactions whose path was found to end at other molecules than the ones listed
LEAST = {'close': 3, 'exact': 3, 'shape': 3, 'types': 3}         # reactions that a pattern needs before it counts


# ---------------------------------------------------------------- from the provider's files to one line for every reaction

def mapped(smiles):
    """Elements and bonds of a SMILES in which every atom, also hydrogen, has a number: {number: element}, {(number, number)}."""
    el, bonds, at, stack, open_ = {}, set(), None, [], {}
    for word in re.findall(r'\[[^\]]*\]|%\d\d|\d|[().]', smiles):
        if word[0] == '[':
            m = re.fullmatch(r'\[\d*([A-Za-z][a-z]?)[^:\]]*:(\d+)\]', word)
            name = m.group(1) if m.group(1).capitalize() in x.NUMBER and m.group(1) not in ('cn', 'nc') else m.group(1)[0]
            k = int(m.group(2))
            el[k] = name.capitalize()
            if at is not None:
                bonds.add(x.pair(at, k))
            at = k
        elif word == '(':
            stack.append(at)
        elif word == ')':
            at = stack.pop()
        elif word == '.':
            at = None
        elif word in open_:
            bonds.add(x.pair(open_.pop(word), at))
        else:
            open_[word] = at
    return el, bonds


def rgd1(folder, wanted):
    """RGD1: geometries of reactant, product and transition state, energies at B3LYP-D3/TZVP."""
    import h5py
    f = h5py.File(os.path.join(folder, 'RGD1_CHNO.h5'), 'r')
    with open(os.path.join(folder, 'RGD1CHNO_AMsmiles.csv'), encoding='utf-8') as table:
        for k, r in enumerate(csv.DictReader(table)):
            if wanted(k, r['reaction']):
                g = f.get(r['reaction'])
                if g is None:
                    yield r['reaction'], None
                    continue
                el = [x.ELEMENTS[int(e)] for e in g['elements'][()]]
                R, P = (x.Mol(el, np.array(g[q]), charge=0) for q in ('RG', 'PG'))
                yield r['reaction'], (R, P, np.array(g['TSG']), float(r['DE_F']), float(r['DE_B']), float(r['DH']))


def reactionqm(folder, wanted):
    """Reaction-QM, its B3LYP-D3/TZVP part: the bonds from the numbered SMILES, the transition state from the h5 file."""
    import h5py
    f = h5py.File(os.path.join(folder, 'B3LYPD3_TZVP.h5'), 'r')
    with open(os.path.join(folder, 'B3LYPD3_TZVP_reaction_info.csv'), encoding='utf-8') as table:
        for k, r in enumerate(csv.DictReader(table)):
            if wanted(k, r['reaction_id']):
                a, b = r['reaction_smiles'].split('>>')
                (ea, ba), (eb, bb) = mapped(a), mapped(b)
                order = sorted(ea)
                at = {n: i for i, n in enumerate(order)}
                el = [ea[n] for n in order]
                ts = transition_state(f, r['reaction_id'], el) if ea == eb else None
                if ts is None:
                    yield r['reaction_id'], None
                    continue
                R, P = (x.Mol(el, None, [(at[i], at[j]) for i, j in bonds], 0) for bonds in (ba, bb))
                e, d = float(r['dE_dagger']), float(r['dE'])
                yield r['reaction_id'], (R, P, ts, e, e - d, float(r['dH']))


def transition_state(f, name, el):
    """Coordinates from the h5 file of Reaction-QM, whose groups are called RXN_first_to_RXN_last or the like."""
    if not hasattr(f, 'rows'):
        f.rows = sorted((min(map(int, re.findall(r'\d+', k))), k) for k in f)
    number = int(re.search(r'\d+', name).group())
    for first, k in reversed(f.rows):
        if first <= number and name in f[k]:
            g = f[k][name].get('TS')
            if g is None or [x.ELEMENTS[int(e)] for e in g['atomic_numbers'][()]] != el:
                return None
            return np.array(g['coordinates'])
    return None


SETS = {'RGD1': rgd1, 'Reaction-QM': reactionqm}


def reaction_number(R, P):
    """The same number for every copy of a reaction, in both directions: from elements and bonds alone."""
    a, b = sorted(int(x.Graph(m.el, m.sigma).hashes([()])[0]) for m in (R, P))
    return hashlib.sha1(b'%d %d' % (a, b)).hexdigest()[:10]


def is_test(number):
    return int(number, 16) % 10 == 0


def heat_pieces(R, P):
    """What the product has more or less than the reactant, for the energy; None if there are charges that the pieces do not cover."""
    a, b = x.Stability(R), x.Stability(P)
    if a.charges or b.charges:
        return None
    gain = {q: b.pieces.get(q, 0) - a.pieces.get(q, 0) for q in set(a.pieces) | set(b.pieces)}
    gain['molecules'] = len(P.parts) - len(R.parts)
    return {q: v for q, v in sorted(gain.items()) if v}


def other_ends(found=[]):
    if not found:
        with open(OTHER_ENDS, encoding='utf-8') as f:
            found.append({line.strip() for line in f if line[0] != '#'})
    return found[0]


def record(name, number, data):
    row = dict.fromkeys(FIELDS, '')
    row.update(set=name, id=number)
    if data is None:
        return {**row, 'use': 'left out: no transition state in the file'}
    R, P, ts, forward, backward, heat = data
    row['reaction'] = key = reaction_number(R, P)
    broken, made = sorted(set(R.sigma) - set(P.sigma)), sorted(set(P.sigma) - set(R.sigma))
    row.update(forward='%.2f' % forward, backward='%.2f' % backward, heat='%.2f' % heat)
    if number in other_ends():
        return {**row, 'use': 'left out: the path ends at other molecules'}
    if not broken and not made:
        return {**row, 'use': 'left out: no bond changes'}
    if len(broken) + len(made) > 6:
        return {**row, 'use': 'left out: more than six bond changes'}
    if not (0 < forward < 250 and 0 < backward < 250):
        return {**row, 'use': 'left out: no barrier'}
    step = x.Step(R, P, broken, made)
    back = x.Step(P, R, made, broken)
    D = x.distances(ts)
    row.update(zip(x.LEVELS, x.patterns(step)))
    row['lengths'] = ' '.join('%s%s:%.3f' % (m, '-'.join(sorted((R.el[i], R.el[j]))), D[i, j]) for m, bonds in (('x', broken), ('+', made)) for i, j in bonds)
    for word, s in (('own_forward', step), ('own_backward', back)):
        own = x.intrinsic(s)
        row[word] = 'ring' if own is None else '%.1f' % own
        if s.hops() and own is None:
            row[word] = 'ring H'
    gain = heat_pieces(R, P)
    row['pieces'] = 'charges' if gain is None else ' '.join('%s:%d' % (q.replace(' ', '_'), v) for q, v in gain.items())
    return {**row, 'use': 'test' if is_test(key) else 'training'}


def text(rows):
    out = io.StringIO()
    w = csv.DictWriter(out, FIELDS, lineterminator='\n')
    w.writerows(rows)
    return out.getvalue()


def make_records(name, folder, out, part=0, parts=1):
    t, rows = time.time(), [record(name, i, d) for i, d in SETS[name](folder, lambda k, i: k % parts == part)]
    with open(out, 'w', encoding='utf-8') as f:
        f.write(text(rows))
    print(name, part, len(rows), dict(collections.Counter(r['use'] for r in rows)), '%.0f s' % (time.time() - t))



def plain(smiles):
    """The SMILES without numbers and without the hydrogens that go without saying."""
    from rdkit import Chem
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return ''
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    return Chem.MolToSmiles(Chem.RemoveHs(m))


def add_smiles(name, folder, path):
    """Fill in the last column (needs RDKit)."""
    from rdkit import RDLogger
    RDLogger.DisableLog('rdApp.*')
    rows, t = read([path]), time.time()
    wanted, found = {r['id'] for r in rows}, {}
    table, number, pick = {'RGD1': ('RGD1CHNO_AMsmiles.csv', 'reaction', lambda r: (r['reactant'], r['product'])),
                           'Reaction-QM': ('B3LYPD3_TZVP_reaction_info.csv', 'reaction_id', lambda r: r['reaction_smiles'].split('>>'))}[name]
    with open(os.path.join(folder, table), encoding='utf-8') as f:
        for r in csv.DictReader(f):
            if r[number] in wanted:
                a, b = map(plain, pick(r))
                found[r[number]] = a + '>>' + b if a and b else ''
    for r in rows:
        r['smiles'] = found.get(r['id'], '')
    with open(path, 'w', encoding='utf-8') as f:
        f.write(text(rows))
    print(path, sum(bool(r['smiles']) for r in rows), 'of', len(rows), '%.0f s' % (time.time() - t))


def read(paths):
    rows = []
    for p in paths:
        with (gzip.open(p, 'rt', newline='') if p.endswith('.gz') else open(p, newline='')) as f:
            rows += [r for r in csv.DictReader(f, FIELDS) if r['set'] != 'set']
    return rows


# ---------------------------------------------------------------- from the lines to the numbers of the tool

TURNED = {}


def turned(level, name):
    """The name of a pattern when the reaction runs backward."""
    if (level, name) not in TURNED:
        TURNED[level, name] = x.name_backward(level, name)
    return TURNED[level, name]


def lengths_of(row):
    """The changing bonds with their lengths in the transition state: x broken, + made."""
    return [(kind, float(value)) for kind, value in (word.split(':') for word in row['lengths'].split())]


def intrinsic_of(forward, backward):
    """The barrier that the reaction would have without gain or loss of energy (Marcus), from the barriers of both directions."""
    return ((math.sqrt(forward) + math.sqrt(backward)) / 2) ** 2


def rounded(v, digits):
    """Halves always up, also when the computer holds them a little too small: the same digits on every computer."""
    return round(v + 1e-7, digits)


def percentiles(group, values, *percent):
    """Percentiles of the values in every group (the groups have the numbers 0, 1, 2 ...), with straight lines between the values."""
    values, size = values[np.lexsort((values, group))], np.bincount(group)
    first, out = np.cumsum(size) - size, []
    for p in percent:
        k = (size - 1) * p / 100
        i = k.astype(int)
        low, high = values[first + i], values[first + np.minimum(i + 1, size - 1)]
        out.append(low + (k - i) * (high - low))
    return out


def lines(group, barrier, energy, weight):
    """The barrier against the energy of the reaction in every group: median energy, barrier there, slope, spread around the line. With few reactions, or with
    reactions that all have the same energy, the slope stays near 1/2 as in the equation of Marcus."""
    def total(v):
        return np.bincount(group, weight * v)

    def off(v):
        return v - (total(v) / total(1.))[group]
    middle, = percentiles(group, energy, 50)
    slope = (total(off(energy) * off(barrier)) + 450.) / (total(off(energy) ** 2) + 900.)
    low, there, high = percentiles(group, barrier - slope[group] * (energy - middle[group]), 25, 50, 75)
    return middle, there, slope, (high - low) / 1.35


def rarity(row):
    """As `rarity` in the tool, from a line."""
    return '%d %s' % (len(row['lengths'].split()), 'apart' if row['shape'].startswith('apart') else 'ring' if row['own_forward'].startswith('ring') else 'chain')


def learn_patterns(rows):
    """For every pattern of bond changes: number of reactions, barrier (10, 25, 50, 75 and 90 %), distances in the transition state (median, spread),
    and the line of the barrier against the energy. Every reaction counts in both directions. Under `bonds` the distances for every pair of elements, over
    all reactions; under `rare` the barrier without gain or loss of energy for the kinds of steps that occur too seldom."""
    f, b = (np.array([float(r[w]) for r in rows]) for w in ('forward', 'backward'))
    ahead = [lengths_of(r) for r in rows]
    of = np.repeat(np.arange(len(rows)), [len(a) for a in ahead])                       # the reaction to which a length belongs
    words = sorted({m + k[1:] for a in ahead for k, _ in a for m in 'x+'})
    kinds, turn, out = {k: n for n, k in enumerate(words)}, {'x': '+', '+': 'x'}, {}
    kind, length = np.array([kinds[k] for a in ahead for k, _ in a], int), np.array([v for a in ahead for _, v in a])
    other = np.array([kinds[turn[k[0]] + k[1:]] for k in words], int)[kind]
    for level, least in LEAST.items():
        names = {}
        one, two = (np.array([names.setdefault(n, len(names)) for n in side], int) for side in ([r[level] for r in rows], [turned(level, r[level]) for r in rows]))
        group, half = np.concatenate([one, two]), np.where(one == two, .5, 1.)          # a pattern that reads the same backward has every reaction twice
        barrier, energy, weight = np.concatenate([f, b]), np.concatenate([f - b, b - f]), np.concatenate([half, half])
        count, D = np.rint(np.bincount(group, weight)).astype(int).tolist(), collections.defaultdict(dict)
        numbers = np.array(percentiles(group, barrier, 10, 25, 50, 75, 90)).T.tolist(), np.array(lines(group, barrier, energy, weight)).T.tolist()
        which, place = np.unique(np.concatenate([one[of], two[of]]) * len(words) + np.concatenate([kind, other]), return_inverse=True)
        for w, low, middle, high in zip(which.tolist(), *(q.tolist() for q in percentiles(place, np.concatenate([length, length]), 25, 50, 75))):
            D[w // len(words)][words[w % len(words)]] = [rounded(middle, 2), rounded(high - low, 2)]
        out[level] = {name: [count[k]] + [rounded(v, 1) for v in numbers[0][k]] + [D[k], [rounded(v, d) for v, d in zip(numbers[1][k], (1, 1, 2, 1))]]
                      for name, k in sorted(names.items(), key=lambda q: (-count[q[1]], q[0])) if name and count[k] >= least}
    bonds, rare = collections.defaultdict(list), collections.defaultdict(list)
    for a in ahead:
        for k, v in a:
            bonds[k[1:]].append(v)
    for r in rows:
        if r['types'] not in out['types']:
            rare[rarity(r)].append(intrinsic_of(float(r['forward']), float(r['backward'])))
    out['bonds'] = {k: [len(v), rounded(float(np.median(v)), 2), rounded(float(np.subtract(*np.percentile(v, [75, 25]))), 2)] for k, v in sorted(bonds.items()) if len(v) >= 25}
    out['rare'] = {k: [len(v), rounded(float(np.median(v)), 1)] for k, v in sorted(rare.items()) if len(v) >= LEAST['types']}
    return out


def gains(rows):
    """The gain of every piece in every reaction, and the energy of the reaction."""
    use = [r for r in rows if r['pieces'] not in ('charges', '')]
    return [{q.replace('_', ' '): int(v) for q, v in (w.rsplit(':', 1) for w in r['pieces'].split())} for r in use], np.array([float(r['heat']) for r in use])


def table(gain, names):
    at, M, known = {q: i for i, q in enumerate(names)}, np.zeros((len(gain), len(names))), np.ones(len(gain), bool)
    for i, g in enumerate(gain):
        for q, v in g.items():
            if q in at:
                M[i, at[q]] = v
            else:
                known[i] = False
    return M, known


def learn_pieces(rows, least=25):
    """The values of the pieces that give the reaction energies with the smallest absolute errors, starting from the textbook."""
    gain, heat = gains(rows)
    count = collections.Counter(q for g in gain for q in g)
    names = sorted(q for q, n in count.items() if n >= least and q != 'molecules')
    kinds = {}                                                                          # every kind of gain once, for speed
    of = np.array([kinds.setdefault(tuple((q, v) for q, v in g.items() if q != 'molecules'), len(kinds)) for g in gain], int)
    M, known = table([dict(k) for k in kinds], names)
    of, y, start = of[known[of]], heat[known[of]], np.array([x.textbook(q) for q in names])
    v = start
    if len(y):
        w = np.ones(len(y))
        for _ in range(15):
            many = np.bincount(of, w, len(M))
            v = start + np.linalg.solve((M * many[:, None]).T @ M + 3 * np.eye(len(names)), M.T @ (np.bincount(of, w * y, len(M)) - many * (M @ start)))
            w = 1 / np.maximum(abs((M @ v)[of] - y), 4.)
    return {q: round(float(k), 1) for q, k in zip(names, v)}, len(y)


# ---------------------------------------------------------------- the test on reactions kept aside

def table_length(kind):
    return x.usual_middle(tuple(kind[1:].split('-')))


def distances_test(rows, learned):
    """Errors of the distances in the transition state: from the table in the tool, and from what was learned."""
    before, after, level = [], [], collections.Counter()
    for r in rows:
        name, row = next(((n, learned[n][r[n]]) for n in x.LEVELS if r[n] and r[n] in learned[n]), ('none', None))
        level[name] += 1
        for kind, true in lengths_of(r):
            usual = table_length(kind)
            pair = learned['bonds'].get(kind[1:])
            before.append(abs(usual - true))
            after.append(abs((row[6][kind][0] if row and kind in row[6] else pair[1] if pair else usual) - true))
    return np.array(before), np.array(after), level


def energies_of(gain, values):
    """The energy of every reaction from its pieces, once from the textbook and once from what was learned."""
    return [np.array([sum(v * value(q) for q, v in g.items() if q != 'molecules') for g in gain]) for value in (x.textbook, lambda q: values.get(q, x.textbook(q)))]


def heats_test(rows, values):
    gain, heat = gains(rows)
    return [e - heat for e in energies_of(gain, values)]


def barriers_test(rows, learned, values):
    """Errors of the barrier: from rules and textbook energies, and with what was learned."""
    use = [r for r in rows if r['pieces'] not in ('charges', '')]
    before, after = [], []
    for r, old, new in zip(use, *energies_of(gains(use)[0], values)):
        ring, true = r['own_forward'].startswith('ring'), float(r['forward'])
        own = None if ring else float(r['own_forward'])
        known = [learned[n].get(r[n]) if r[n] else None for n in x.LEVELS]
        start = None if any(known) else learned['rare'].get(rarity(r))
        before.append(x.barrier_from(own, old, r['own_forward'].endswith('H')) - true)
        after.append(x.barrier_from(own, new, r['own_forward'].endswith('H'), known, start and start[1]) - true)
    return np.array(before), np.array(after)


def size(e):
    e = abs(np.asarray(e))
    return dict(mean=round(float(e.mean()), 3), median=round(float(np.median(e)), 3), n=len(e)) if len(e) else dict(mean=None, median=None, n=0)


def test(rows, learned, values):
    out = {}
    for name in ['all'] + sorted({r['set'] for r in rows}):
        some = [r for r in rows if name in ('all', r['set'])]
        b, a, level = distances_test(some, learned)
        (hb, ha), (bb, ba) = heats_test(some, values), barriers_test(some, learned, values)
        out[name] = dict(reactions=len(some), distances=dict(before=size(b), after=size(a), level=dict(sorted(level.items()))), energies=dict(before=size(hb), after=size(ha)), barriers=dict(before=size(bb), after=size(ba)))
    return out


def curve(training, kept):
    """The errors on the reactions kept aside when only a part is learned."""
    out = []
    for share in (.0003, .001, .003, .01, .03, .1, .3, 1.):
        some = [r for r in training if int(r['reaction'][:8], 16) // 10 % 10000 < share * 10000]
        learned, (values, _) = learn_patterns(some), learn_pieces(some, 5)
        out.append(dict(reactions=len(some), distance=round(float(distances_test(kept, learned)[1].mean()), 4), energy=round(float(abs(heats_test(kept, values)[1]).mean()), 2),
                        barrier=round(float(abs(barriers_test(kept, learned, values)[1]).mean()), 2)))
    return out


# ---------------------------------------------------------------- the files that come with the tool

ODD = re.compile(r'[+-]|\[C\d*\]|\[C@*\]|\[(?:N|O|S|P|CH2?|NH|PH|SiH?2?|SH)\]')      # charges, radicals and carbenes: not for an example
AZIDE = re.compile(r'N=\[N\+\]=\[N-\]|\[N-\]=\[N\+\]=N')


def examples(rows, patterns, most=3):
    """Up to three small reactions for every exact pattern, to show."""
    by = collections.defaultdict(list)
    for r in rows:
        if r['exact'] in patterns['exact'] and r['smiles'] and not ODD.search(AZIDE.sub('', r['smiles'])):
            a, b = r['smiles'].split('>>')
            if a != b:
                by[r['exact']].append((len(a), float(r['forward']), r['id'], a + '>>' + b))
                by[turned('exact', r['exact'])].append((len(a), float(r['backward']), r['id'], b + '>>' + a))
    out = {}
    for name in patterns['exact']:
        some, seen = [], set()
        for _, e, i, s in sorted(by.get(name, ())):
            if s not in seen and len(some) < most:
                seen.add(s)
                some.append([i, s, round(e, 1)])
        if some:
            out[name] = some
    return out


def count(rows):
    """How many reactions of every set were used for what."""
    out = {}
    for r in rows:
        c = out.setdefault(r['set'], {})
        c[r['use']] = c.get(r['use'], 0) + 1
    return {s: dict(sorted(c.items())) for s, c in sorted(out.items())}


# ---------------------------------------------------------------- which intermediates hold (the lines are made by intermediates.py)

def state_of(r):
    """The intermediate of a line: atoms, bonds and charges, without coordinates."""
    el, order, q, open_ = r['elements'].split(), {}, [0] * len(r['elements'].split()), [0] * len(r['elements'].split())
    for b in r['bonds'].split():
        i, sign, j = re.fullmatch(r'(\d+)([-=#])(\d+)', b).groups()
        order[int(i), int(j)] = '-=#'.index(sign) + 1
    for c in r['charges'].split():
        a, v = c.split(':')
        q[int(a)] = int(v)
    for a in r['open'].split():
        open_[int(a)] = 1
    m = x.Mol(el, None, list(order), sum(q))
    m.order, m.q, m.open = order, q, open_
    return m


def read_states(path=None):
    with gzip.open(path or STATES, 'rt', encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def learn_holds(states, least=20):
    """A weight for every sign (see `signs`) that occurs often enough: logistic regression, held small by a term of 1 for every weight."""
    use = [r for r in states if r['use'] == 'training']
    seen, held = [x.signs(state_of(r)) for r in use], np.array([float(r['held']) for r in use])
    count = collections.Counter(t for s in seen for t in s)
    names = sorted(t for t, n in count.items() if n >= least)
    at, M = {t: k + 1 for k, t in enumerate(names)}, np.zeros((len(use), len(names) + 1))
    M[:, 0] = 1
    for k, s in enumerate(seen):
        for t in s:
            if t in at:
                M[k, at[t]] = 1
    w, small = np.zeros(len(names) + 1), np.array([1e-3] + [1.] * len(names))
    for _ in range(100):
        p = 1 / (1 + np.exp(-M @ w))
        step = np.linalg.solve((M * (p * (1 - p))[:, None]).T @ M + np.diag(small), M.T @ (p - held) + small * w)
        w -= step
        if abs(step).max() < 1e-10:
            break
    return {'all': [rounded(w[0], 3), len(use)], **{t: [rounded(w[at[t]], 3), count[t]] for t in names}}


def holds_test(states, weights):
    """How well it is known for intermediates of reactions kept aside: how often one that holds gets a higher value than one that does not (.5 is chance),
    and for every range of values how many there are and the share that holds."""
    use = [r for r in states if r['use'] == 'test']
    said = np.array([1 / (1 + math.exp(-weights['all'][0] - sum(weights[t][0] for t in x.signs(state_of(r)) if t in weights))) for r in use])
    held = np.array([r['held'] == '1' for r in use])
    higher = (said[held][:, None] > said[~held][None]).mean() + .5 * (said[held][:, None] == said[~held][None]).mean()
    ranges = [[a, b, int(k.sum()), rounded(held[k].mean(), 2)] for a, b in ((0, .1), (.1, .2), (.2, .4), (.4, .6), (.6, .8), (.8, 1)) for k in [(said >= a) & (said < b)] if k.any()]
    return dict(intermediates=len(use), held=int(held.sum()), order_right=rounded(higher, 3), ranges=ranges)


def save_states(paths):
    """Put the lines of intermediates.py together, learn from them, and write the numbers into the library."""
    states = []
    for p in paths:
        with open(p, encoding='utf-8', newline='') as f:
            states += list(csv.DictReader(f))
    states.sort(key=lambda r: (r['use'], r['id'], r['bonds']))
    with open(STATES, 'wb') as raw, gzip.GzipFile('', 'wb', 9, raw, 0) as f:
        out = io.StringIO()
        w = csv.DictWriter(out, list(states[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(states)
        f.write(out.getvalue().encode())
    with open(LIBRARY, encoding='utf-8') as f:
        library = json.load(f)
    library['holds'] = learn_holds(states)
    with open(LIBRARY, 'w', encoding='utf-8') as f:
        f.write(written(library))
    with open(SOURCES, encoding='utf-8') as f:
        sources = json.load(f)
    sources['results']['intermediates'] = holds_test(states, library['holds'])
    with open(SOURCES, 'w', encoding='utf-8') as f:
        json.dump(sources, f, indent=1, ensure_ascii=False)
    print(len(states), 'intermediates', json.dumps(sources['results']['intermediates']))


def learn(rows, states=None):
    training = [r for r in rows if r['use'] == 'training']
    patterns, (values, used) = learn_patterns(training), learn_pieces(training)
    return dict(about=dict(reactions=len(training), energies_from=used, sets=count(rows)), pieces=values, **patterns, examples=examples(training, patterns), holds=learn_holds(states if states is not None else read_states()))


def written(library):
    return json.dumps(library, separators=(',', ':'), ensure_ascii=False)


def fingerprint(library):
    return hashlib.md5(written(library).encode()).hexdigest()


def save(paths):
    t, rows = time.time(), read(paths)
    rows.sort(key=lambda r: (r['set'], r['id']))
    library = learn(rows)
    kept = [r for r in rows if r['use'] == 'test']
    results = dict(kept_aside=test(kept, library, library['pieces']), intermediates=holds_test(read_states(), library['holds']), curve=curve([r for r in rows if r['use'] == 'training'], kept))
    with open(LIBRARY, 'w', encoding='utf-8') as f:
        f.write(written(library))
    with open(RECORDS, 'wb') as raw, gzip.GzipFile('', 'wb', 9, raw, 0) as f:
        f.write((','.join(FIELDS) + '\n' + text(rows)).encode())
    with open(SOURCES, encoding='utf-8') as f:
        sources = json.load(f)
    sources['results'] = {**sources.get('results', {}), **results}
    with open(SOURCES, 'w', encoding='utf-8') as f:
        json.dump(sources, f, indent=1, ensure_ascii=False)
    print(json.dumps(library['about'], indent=1), json.dumps(results, indent=1), '%.0f s' % (time.time() - t))


# ---------------------------------------------------------------- is it true?

def check(rows=None, library=None, folder=None, lines=300, seed=None):
    """Look for a lie in what the tool says about its data. Yields (right or not, words)."""
    with open(SOURCES, encoding='utf-8') as f:
        sources = json.load(f)
    if library is None:
        with open(LIBRARY, encoding='utf-8') as f:
            library = json.load(f)
    rows = rows if rows is not None else read([RECORDS])
    many = collections.Counter((r['set'], r['id']) for r in rows)
    yield len(many) == len(rows), '%s reactions listed, %s, none of them twice' % (format(len(rows), ','), ' and '.join('%s from %s' % (format(sum(c.values()), ','), s) for s, c in count(rows).items()))
    for s in sources['sets']:
        if s['role'] == 'training':
            n = sum(r['set'] == s['name'] for r in rows)
            yield n == s['reactions'], '%s: all %s reactions of the provider are listed, also the ones left out and why' % (s['name'], format(s['reactions'], ','))
    used = [r for r in rows if r['use'] in ('training', 'test')]
    side = collections.defaultdict(set)
    for r in used:
        side[r['reaction']].add(r['use'])
    yield all((r['use'] == 'test') == is_test(r['reaction']) for r in used) and all(len(s) == 1 for s in side.values()), \
        'the number of a reaction alone decides between training (%s) and test (%s); no reaction is in both' % tuple(format(sum(r['use'] == w for r in rows), ',') for w in ('training', 'test'))
    again = learn(rows)
    yield written(again) == written(library), 'the numbers of the tool, made again from the training reactions, are the same to the last digit (MD5 %s)' % fingerprint(again)
    kept = [r for r in rows if r['use'] == 'test']
    yield test(kept, library, library['pieces']) == sources['results']['kept_aside'], 'the errors on the %s test reactions are the ones that the tool shows' % format(len(kept), ',')
    states, place = read_states(), {(r['id'], r['use']) for r in rows}
    yield all((r['id'], r['use']) in place for r in states), '%s intermediates, each from a reaction of the list and on its side of training and test' % format(len(states), ',')
    yield holds_test(states, library['holds']) == sources['results']['intermediates'], 'which intermediates hold: the result on those of the test reactions is the one that the tool shows'
    if folder:
        yield from check_files(rows, sources, folder, lines, seed)


def check_files(rows, sources, folder, lines, seed):
    """The provider's files: are they the ones that he offers, and do they give the lines in the list?"""
    for s in sources['sets']:
        for f in s.get('files', ()):
            path = os.path.join(folder, f['name'])
            if os.path.exists(path):
                h = hashlib.md5()
                with open(path, 'rb') as data:
                    for block in iter(lambda: data.read(1 << 24), b''):
                        h.update(block)
                yield h.hexdigest() == (f['published'] or f['md5']), '%s is the file that %s offers (MD5 %s)' % (f['name'], s['provider'], h.hexdigest())
    chance = random.Random(seed)
    for name, sub in (('RGD1', 'rgd1'), ('Reaction-QM', 'reactionqm')):
        mine = {r['id']: r for r in rows if r['set'] == name}
        some = set(chance.sample(sorted(mine), min(lines, len(mine))))
        good = [all(new[k] == mine[i][k] for k in FIELDS if k != 'smiles') for i, d in SETS[name](os.path.join(folder, sub), lambda k, i: i in some) for new in [record(name, i, d)]]
        yield len(good) == len(some) and all(good), '%s: %d reactions chosen by chance, made again from the provider\'s files, give the same lines (%d of %d)' % (name, len(some), sum(good), len(some))


def main(word='help', *more):
    if word == 'records':
        make_records(more[0], more[1], more[2], *map(int, more[3:5]))
    elif word == 'smiles':
        add_smiles(*more)
    elif word == 'library':
        save(more)
    elif word == 'intermediates':
        save_states(more)
    elif word == 'check':
        t, bad = time.time(), 0
        for good, words in check(folder=more[0] if more else None):
            bad += not good
            print('ok     ' if good else 'WRONG  ', words, flush=True)
        print('%s (%.0f s)' % ('%d of these are wrong' % bad if bad else 'Nothing wrong found', time.time() - t))
        return bad
    else:
        print(__doc__)
    return 0


if __name__ == '__main__':
    sys.exit(main(*sys.argv[1:]))
