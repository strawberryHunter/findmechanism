"""Barriers of negative ions in water against measured ones: python3 measured.py [PART PARTS]

measured.tsv says what each value was used for:
  rule          used to set the rule, or seen while it was made
  first test    43 values, written down before the first prediction; what they showed was then repaired, so they are no test any more
  second test   13 values, written down before that repair and predicted once after it
"""
import csv, os, statistics, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import findmechanism as x

part, parts = map(int, sys.argv[1:3] or (0, 1))
with open(os.path.join(HERE, 'measured.tsv'), encoding='utf-8') as f:
    rows = list(csv.DictReader(f, delimiter='\t'))[part::parts]
off = {}
for r in rows:
    m = x.Plan(*x.reaction([r['reaction']])).mechanisms[0]
    off.setdefault(r['use'], []).append(abs(m.height - float(r['measured'])))
    print('%-12s %5s %6.1f  %-45s %s' % (r['use'], r['measured'], m.height, m.name[:45], r['reaction']))
for use, e in off.items():
    print('%-12s %3d reactions: mean error %.1f, median %.1f, largest %.1f kcal/mol' % (use, len(e), statistics.mean(e), statistics.median(e), max(e)))
