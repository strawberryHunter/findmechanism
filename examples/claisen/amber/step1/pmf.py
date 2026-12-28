"""Free energy along the variable from the windows (WHAM), with errors from blocks of 2 ps, overlap of neighbours and hits on the walls."""
import json, os, sys
import numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))
info, kT = json.load(open('windows.json')), .0019872 * 300
K, skip = info['force'], int(info['skip'] / info['dump_ps'])
unit = np.pi / 180 if info['torsion'] else 1.
wrap = (lambda d: (d + 180) % 360 - 180) if info['torsion'] else (lambda d: d)
xs, cs = [], []
for k, c in enumerate(info['centres']):
    try:
        a = np.genfromtxt('w%02d/w.xi' % k, invalid_raise=False)
        a = a[a[:, 0] > 0][skip:]
        if len(a) < 100: raise ValueError('only %d values' % len(a))
    except Exception as e:
        print('w%02d left out: %s' % (k, e)); continue
    for col, limit in info['walls']:
        share = (a[:, col] > limit).mean()
        if share > .05: print('w%02d (%.2f) is on the wall of column %d (%.2f) in %.0f %% of the time: look at this window' % (k, c, col + 1, limit, 100 * share))
    xs.append(c + wrap(a[:, 1] - c)); cs.append(c)
if len(xs) < 2: sys.exit('Not enough windows.')
cs = np.array(cs)
lo, hi, n = min(x.min() for x in xs), max(x.max() for x in xs), 0
wide = 2. if info['torsion'] else .025
edges = np.arange(lo, hi + wide, wide); mid = (edges[1:] + edges[:-1]) / 2
bias = np.exp(-K * ((mid[None] - cs[:, None]) * unit) ** 2 / kT)
def wham(data, f=None):
    h, N = sum(np.histogram(x, edges)[0] for x in data), np.array([len(x) for x in data], float)
    f = np.zeros(len(data)) if f is None else f.copy()
    for turn in range(50000):
        p = h / np.maximum((N * np.exp(f / kT)) @ bias, 1e-300)
        new = -kT * np.log(np.maximum(bias @ p, 1e-300)); new -= new[0]
        if abs(new - f).max() < 1e-5: break
        f = new
    with np.errstate(divide='ignore'): return -kT * np.log(p), f
F, f = wham(xs)
def numbers(F):
    ok, ts = np.isfinite(F), info['ts']
    way = np.sign(info['product'] - info['reactant'])
    span = abs(info['product'] - info['reactant'])
    left, right = ok & (way * (mid - ts) < -.12 * span), ok & (way * (mid - ts) > .12 * span)
    r, p = F[left].min(), F[right].min()
    inner = ok & (way * (mid - mid[left][F[left].argmin()]) > 0) & (way * (mid - mid[right][F[right].argmin()]) < 0)
    top = np.where(inner, F, -np.inf).argmax()
    return F[top] - r, p - r, mid[top], r
size, rng = int(2 / info['dump_ps']), np.random.default_rng(1)
rows, again = [], []
for _ in range(30):
    pick = []
    for x in xs:
        b = [x[i:i + size] for i in range(0, len(x) - size // 2, size)]
        pick.append(np.concatenate([b[i] for i in rng.integers(len(b), size=len(b))]))
    G, _ = wham(pick, f); again.append(G)
    rows.append(numbers(G)[:3])
barrier, change, at, zero = numbers(F)
err = np.nanstd(np.array(again) - np.array([numbers(G)[3] for G in again])[:, None], axis=0) if np.isfinite(again).all() else np.zeros(len(F))
s = np.std(rows, axis=0)
print('barrier %.1f +- %.1f kcal/mol at %.2f; product - reactant %.1f +- %.1f kcal/mol' % (barrier, s[0], at, change, s[1]))
half = []
for part in (0, 1):
    G, _ = wham([x[part * len(x) // 2:(part + 1) * len(x) // 2] for x in xs], f); half.append(numbers(G)[0])
print('barrier from the first and second half of every window: %.1f and %.1f' % tuple(half))
over = [np.minimum(*(np.histogram(x, edges)[0] / len(x) for x in xs[k:k + 2])).sum() for k in range(len(xs) - 1)]
for k, o in enumerate(over):
    if o < .1: print('windows at %.2f and %.2f overlap by only %.2f: add one between them' % (cs[k], cs[k + 1], o))
print('smallest overlap %.2f' % min(over))
with open('pmf.csv', 'w') as g:
    g.write('variable,free energy (kcal/mol),error (kcal/mol)\n')
    for a, b, c in zip(mid, F - zero, err):
        if np.isfinite(b): g.write('%.4f,%.3f,%.3f\n' % (a, b, c))
