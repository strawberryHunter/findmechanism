#!/usr/bin/env python3
"""Which intermediates are rest positions at all? GFN2-xTB in water (ALPB) decides, on the intermediates that the program proposes.

    intermediates.py USE OUT [PART PARTS MOST]         USE is `training` or `test`: propose intermediates for these reactions of the list, optimise
                                                       each one, and write a line for it (needs RDKit and tblite; about ten seconds for a reaction)

Before the ranking knew anything about rest positions it proposed every intermediate that the valences allow, so that is what is done here (FALLS = 0).
An intermediate holds if after the optimisation every bond is still there and no new one has formed. training.py learns from these lines.
"""
import csv
import hashlib
import os
import signal
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import findmechanism as x                                      # noqa: E402

FIELDS = ['use', 'id', 'elements', 'bonds', 'charges', 'open', 'held', 'became']
BOHR = 0.529177210903


def bonded(el, xyz, bonds):
    """No bond of the list longer than 1.45 times the sum of the radii, no other pair nearer than 1.2 times (H–H 1.45)."""
    r = np.array([x.RADII[e] for e in el])
    q, listed = x.distances(xyz) / (r[:, None] + r[None]), np.zeros((len(el), len(el)), bool)
    for i, j in bonds:
        listed[i, j] = listed[j, i] = True
    h = np.array([e == 'H' for e in el])
    low = np.where(h[:, None] & h[None], 1.45, 1.2)
    other = ~listed & ~np.eye(len(el), dtype=bool)
    return bool((q[listed] <= 1.45).all() and (q[other] >= low[other]).all())


def surface(m):
    """Energy (Hartree) and gradient (Hartree/Å) of GFN2-xTB for a state, in water if it has charges."""
    from tblite.interface import Calculator
    number, kept = np.array([x.NUMBER[e] for e in m.el]), {}

    def at(y):
        p = y.reshape(-1, 3) / BOHR
        if 'c' not in kept:
            kept['c'] = c = Calculator('GFN2-xTB', number, p, charge=m.charge, uhf=int(number.sum() - m.charge) % 2)
            c.set('verbosity', 0)
            c.set('accuracy', .1)
            c.set('max-iter', 150)
            if any(m.q):
                c.add('alpb-solvation', 'water')
        else:
            kept['c'].update(p)
        try:
            kept['r'] = kept['c'].singlepoint(kept['r']) if kept.get('r') is not None else kept['c'].singlepoint()
        except Exception:
            kept['r'] = None
            kept['r'] = kept['c'].singlepoint()
        return float(kept['r'].get('energy')), np.array(kept['r'].get('gradient')).ravel() / BOHR
    return at


def still(y):
    """Orthonormal vectors of the translations and rotations."""
    y = y.reshape(-1, 3)
    c, v = y - y.mean(0), []
    for e in np.eye(3):
        v += [np.tile(e, (len(y), 1)).ravel(), np.cross(e, c).ravel()]
    u, s, _ = np.linalg.svd(np.array(v).T, full_matrices=False)
    return u[:, s > 1e-6 * s[0]]


def springs(el, y):
    """A first guess of the second derivatives: every pair a spring that gets weaker with the distance."""
    y, r = y.reshape(-1, 3), [x.RADII[e] for e in el]
    H = np.eye(y.size) * .02
    for i in range(len(el)):
        for j in range(i):
            d = y[i] - y[j]
            length = np.linalg.norm(d)
            k = 1.3 * np.exp(-2.6 * (length / (r[i] + r[j]) - 1))
            if k > 1e-3:
                t, a, b = np.outer(d, d) / length ** 2 * min(k, 2.), slice(3 * i, 3 * i + 3), slice(3 * j, 3 * j + 3)
                H[a, a] += t
                H[b, b] += t
                H[a, b] -= t
                H[b, a] -= t
    return H


def minimum(el, at, y, steps=300, small=1e-3):
    """The nearest rest position (BFGS with a limit on the step)."""
    y = np.array(y, float).ravel()
    H, (e, g), far = springs(el, y), at(y), .3
    for _ in range(steps):
        v = still(y)
        g = g - v @ (v.T @ g)
        if abs(g).max() < small:
            break
        w, u = np.linalg.eigh(H)
        p = -u @ ((u.T @ g) / np.maximum(np.abs(w), .02))
        p *= min(1, far / np.linalg.norm(p))
        e2, g2 = at(y + p)
        good = e2 <= e + 1e-5
        far = min(far * 1.3, .6) if good else max(far * .35, 1e-3)
        v = still(y + p)
        d = g2 - g
        d = d - v @ (v.T @ d)
        if d @ p > 1e-8:
            h = H @ p
            H = H + np.outer(d, d) / (d @ p) - np.outer(h, h) / (p @ h)
        if good:
            y, e, g = y + p, e2, g2
        elif far <= 1e-3:
            H, far = springs(el, y), .05
    return y.reshape(-1, 3)


def line(use, number, m, held, became):
    return dict(use=use, id=number, elements=' '.join(m.el), bonds=' '.join('%d%s%d' % (i, x.SIGN[o], j) for (i, j), o in sorted(m.order.items())), charges=' '.join('%d:%d' % (a, q) for a, q in enumerate(m.q) if q),
                open=' '.join(str(a) for a, k in enumerate(m.open) if k), held=int(held), became=became)


def intermediates(use, number, smiles):
    """The intermediates of all mechanisms of a reaction, optimised."""
    plan, seen = x.Plan(*x.reaction([smiles])), set()
    for k, mechanism in enumerate(plan.mechanisms):
        if len(mechanism.steps) > 1:
            plan.build(k)
            for part, after in zip(plan.parts, plan.parts[1:]):
                m = part.step.P
                if tuple(m.sigma) in seen:
                    continue
                seen.add(tuple(m.sigma))
                try:
                    y = minimum(m.el, surface(m), part.path[-1])
                except RuntimeError:                            # no converged density
                    continue
                held = bonded(m.el, y, m.sigma)
                yield line(use, number, m, held, '' if held else 'the structure before it' if bonded(m.el, y, part.step.R.sigma) else 'the next one' if bonded(m.el, y, after.step.P.sigma) else 'another molecule')


def late(*_):
    raise TimeoutError


def main(use, out, part=0, parts=1, most=10 ** 9):
    import training
    x.FALLS = 0.
    rows = [r for r in training.read([training.RECORDS]) if r['use'] == use and r['smiles']]
    rows.sort(key=lambda r: hashlib.sha1(('i' + r['id']).encode()).hexdigest())
    signal.signal(signal.SIGALRM, late)
    with open(out, 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, FIELDS, lineterminator='\n')
        w.writeheader()
        for r in rows[int(part)::int(parts)][:int(most)]:
            signal.alarm(100)
            try:
                for q in intermediates(use, r['id'], r['smiles']):
                    w.writerow(q)
            except (x.InputError, TimeoutError):
                pass
            finally:
                signal.alarm(0)
            f.flush()


if __name__ == '__main__':
    main(*sys.argv[1:]) if len(sys.argv) > 2 else print(__doc__)
