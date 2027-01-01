#!/usr/bin/env python3
"""Counts the results of states.py.

    summary.py 'results/*.jsonl' [OUT.json [OUT.csv.gz]]     numbers as JSON, and one line for every reaction as CSV
"""
import collections
import csv
import glob
import gzip
import io
import json
import sys


def rows_of(pattern):
    rows = {}
    for name in sorted(glob.glob(pattern)):
        with open(name, encoding='utf-8') as f:
            for line in f:
                try:
                    r = json.loads(line)
                except ValueError:                              # a line that is being written
                    continue
                rows[r['id']] = r
    return rows


def short(text):
    """An error without the place in the code."""
    return text.split('^^^')[0].split('\n')[0][:90]


def real(bad):
    """Faults of a structure. A bond that is hardly begun in the model of the transition state (`changing`) is no fault: published transition states look like that."""
    return [b for b in bad if not b.startswith('changing')]


def turned(hand):
    return isinstance(hand, list)


def count(rows):
    """What the page says: every entry is [how many, of how many]."""
    c = collections.OrderedDict()
    good = [r for r in rows.values() if 'fail' not in r]
    same = sum('same molecule' in r.get('fail', '') for r in rows.values())
    asked = len(rows) - same
    steps = [(r, m, k, d) for r in good for m in r['mech'] if m['k'] == 0 for k, d in enumerate(m.get('steps', ()))]
    c['reactions'] = len(rows)
    c['same_molecule'] = same
    c['stopped'] = [asked - len(good), asked]
    c['crashed'] = [sum('CRASH' in r.get('fail', '') or any('CRASH' in m.get('fail', '') for m in r.get('mech', ())) for r in rows.values()), asked]
    c['states'] = sum(r['states'] for r in good)
    c['electrons'] = [sum(bool(r['states_bad']) for r in good), len(good)]
    c['steps'] = len(steps)
    for w, name in (('R', 'start'), ('TS', 'transition_state'), ('P', 'end')):
        c[name] = [sum(bool(real(d[w]['bad'])) for _, _, _, d in steps), len(steps)]
    hands = [d[w]['hand'] for _, _, _, d in steps for w in 'RP' if d[w].get('hand')]
    c['hand'] = [sum(map(turned, hands)), len(hands)]
    c['rises'] = [sum(d['steady'] > .99 for _, _, _, d in steps), len(steps)]
    c['any_fault'] = [sum(faulty(r) for r in rows.values()) - same, asked]
    c['first_is_the_step_of_the_data'] = [sum('fail' not in r and 0 in r.get('truth', ()) and len(r['mech'][0].get('steps', ())) == 1 for r in rows.values()), len(rows)]
    ends = {'neutral': [], 'charged': []}
    for r, m, k, d in steps:
        for w in 'RP':
            if 'opt' in d[w]:
                ends['charged' if d[w]['charged'] else 'neutral'].append(d[w]['opt']['keeps'])
    for name, x in ends.items():
        c['holds_' + name] = [sum(x), len(x)]
    for name, some in (('data', lambda r, m: m.get('truth') and len(m['steps']) == 1), ('first', lambda r, m: m['k'] == 0)):
        found = [d['TS']['xtb'] for r in good for m in r['mech'] if m.get('steps') and some(r, m) for d in m['steps'] if 'xtb' in d['TS']]
        c['saddle_' + name] = [sum(q['found'] for q in found), len(found)]
        c['joins_' + name] = [sum(q.get('joins') == 'both' for q in found), len(found)]
    dft = [r['dft'] for r in good if 'found' in r.get('dft', {})]
    c['saddle_published'] = [sum(bool(q['found']) for q in dft), len(dft)]
    c['joins_published'] = [sum(q.get('joins') == 'both' for q in dft), len(dft)]
    return c


def faulty(r):
    return 'fail' in r or bool(r['states_bad']) or any('fail' in m or any(real(d[w]['bad']) or turned(d[w].get('hand')) for d in m['steps'] for w in ('R', 'TS', 'P')) for m in r['mech'] if m['k'] == 0)


def table(rows):
    out = io.StringIO()
    w = csv.writer(out, lineterminator='\n')
    w.writerow(['set', 'id', 'problem', 'first mechanism', 'steps', 'same bonds as the data', 'ends that hold in GFN2-xTB', 'ends calculated', 'transition states found', 'transition states looked for'])
    for r in sorted(rows.values(), key=lambda r: (r['set'], r['id'])):
        if 'fail' in r:
            w.writerow([r['set'], r['id'], short(r['fail']), '', '', '', '', '', '', ''])
            continue
        m = r['mech'][0]
        steps = m.get('steps', [])
        ends = [d[s]['opt']['keeps'] for d in steps for s in 'RP' if 'opt' in d[s]]
        tops = [d['TS']['xtb']['found'] for d in steps if 'xtb' in d['TS']]
        bad = ['electrons'] * bool(r['states_bad']) + [b for d in steps for s in ('R', 'TS', 'P') for b in real(d[s]['bad']) + ['handedness'] * turned(d[s].get('hand'))]
        w.writerow([r['set'], r['id'], '; '.join(bad[:3]), m.get('name', short(m.get('fail', ''))), len(steps), 'yes' if 0 in r['truth'] else 'no', sum(ends), len(ends), sum(tops), len(tops)])
    return out.getvalue()


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    rows = rows_of(sys.argv[1])
    numbers = count(rows)
    for k, v in numbers.items():
        print('%-32s %s' % (k, '%d of %d = %.1f %%' % (v[0], v[1], 100 * v[0] / max(v[1], 1)) if isinstance(v, list) else v))
    if len(sys.argv) > 2:
        with open(sys.argv[2], 'w', encoding='utf-8') as f:
            json.dump(numbers, f, indent=1)
    if len(sys.argv) > 3:
        with open(sys.argv[3], 'wb') as raw, gzip.GzipFile('', 'wb', 9, raw, 0) as f:
            f.write(table(rows).encode())
