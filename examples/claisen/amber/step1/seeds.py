"""For every window the frame of the pull whose variable is nearest, and a look at the bonds at both ends."""
import json, os, subprocess, sys
info = json.load(open('windows.json'))
wrap = (lambda d: (d + 180) % 360 - 180) if info['torsion'] else (lambda d: d)
rows = []
for name in info['pulls']:
    r = [[float(x) for x in l.split()] for l in open(name + '.xi') if l.strip() and l.split()[0][0].isdigit()]
    r = r[1:] if r and r[0][0] == 0 else r                      # step 0 has no frame
    rows += [(name, n + 1, x[1]) for n, x in enumerate(r)]
wanted = {}
for k, c in enumerate(info['centres']):
    name, frame, at = min(rows, key=lambda r: abs(wrap(r[2] - c)))
    print('w%02d  centre %8.3f  %s frame %5d  variable %8.3f' % (k, c, name, frame, at))
    if abs(wrap(at - c)) > (10 if info['torsion'] else .15):
        print('     far from its centre: check the pull before running this window')
    wanted.setdefault(name, []).append('trajout w%02d/seed.rst7 restart onlyframes %d' % (k, frame))
for name, lines in wanted.items():
    open('seeds_%s.cpptraj' % name, 'w').write('\n'.join(['parm ../sys.parm7', 'trajin %s.nc' % name] + lines + ['run', '']))
    subprocess.run(['cpptraj', '-i', 'seeds_%s.cpptraj' % name, '-o', 'seeds_%s.log' % name], check=True)
missing = [k for k in range(len(info['centres'])) if not os.path.exists('w%02d/seed.rst7' % k)]
if missing:
    sys.exit('No start for windows %s, see seeds_*.log' % missing)

def bonds(name):
    lines = open(name).read().split('\n')
    n = int(lines[1].split()[0])
    v = [float(l[i:i + 12]) for l in lines[2:2 + (n + 1) // 2] for i in range(0, len(l.rstrip()), 12)]
    at, found = [(v[3 * a - 3:3 * a], r) for _, a, r in info['atoms']], {}
    for j, (p, a) in enumerate(at):
        for i, (q, b) in enumerate(at[:j]):
            d = sum((x - y) ** 2 for x, y in zip(p, q)) ** .5
            if d < 1.25 * (a + b): found[i + 1, j + 1] = d
    for h, (_, r) in enumerate(at, 1):                          # a hydrogen has one partner, the nearest
        for b in sorted((b for b in found if h in b), key=found.get)[1:] if r < .35 else []: del found[b]
    return set(found)
bad = 0
for word, k, side in (('First', 0, 'reactant'), ('Last', len(info['centres']) - 1, 'product')):
    have, want = bonds('w%02d/seed.rst7' % k), {tuple(b) for b in info['bonds'][side]}
    text = lambda bs, what: ['%s-%s is %s' % (info['atoms'][i - 1][0], info['atoms'][j - 1][0], what) for i, j in sorted(bs)]
    wrong = text(want - have, 'missing') + text(have - want, 'new')
    bad += bool(wrong)
    print('%s window: %s.' % (word, ', '.join(wrong) if wrong else 'the bonds of the ' + side))
if bad:
    sys.exit('The pull did not end where it should. Run run_pull.sh once more; if it happens again, look at the pull before the windows run.')
