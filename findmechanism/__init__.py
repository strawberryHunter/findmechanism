#!/usr/bin/env python3
"""FindMechanism: put in reactant and product, get the mechanism, the collective variable and ready-to-run input.

    findmechanism                                       the window in the browser
    findmechanism "C=CC=C.C=C>>C1CCC=CC1" -o out        a reaction as SMILES
    findmechanism reactant.pdb product.sdf -o out       structure files, one for a side or one for a molecule; atoms in any order
    findmechanism reaction.rxn -o out                   one file with both sides

Needs numpy. SMILES, drawings and missing hydrogens need RDKit as well.
"""
import argparse
import copy
import csv
import functools
import gzip
import html
import http.server
import importlib.util
import io
import itertools
import json
import math
import os
import re
import secrets
import sys
import threading
import time
import traceback
import unicodedata
import urllib.error
import urllib.parse
import urllib.request
import webbrowser
import zipfile
from collections import Counter, defaultdict

import numpy as np

__version__ = '1.5.0'


class InputError(Exception):
    """Something the user can put right."""


# ---------------------------------------------------------------- elements

ELEMENTS = '''X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe
Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn'''.split()
NUMBER = {e: k for k, e in enumerate(ELEMENTS)}
# covalent radii (Cordero 2008), to tell which atoms are bonded
RADII = dict(H=.31, He=.28, Li=1.28, Be=.96, B=.84, C=.76, N=.71, O=.66, F=.57, Ne=.58, Na=1.66, Mg=1.41, Al=1.21, Si=1.11, P=1.07, S=1.05, Cl=1.02, Ar=1.06, K=2.03, Ca=1.76,
             Mn=1.39, Fe=1.32, Co=1.26, Ni=1.24, Cu=1.32, Zn=1.22, Ge=1.2, As=1.19, Se=1.2, Br=1.2, Pd=1.39, Ag=1.45, Sn=1.39, Te=1.38, I=1.39, Pt=1.36, Au=1.36, Hg=1.32)
# single, double and triple bond radii (Pyykko 2009), for bond lengths of a structure that was not given
SINGLE = dict(H=.33, B=.85, C=.765, N=.71, O=.665, F=.64, Si=1.16, P=1.07, S=1.03, Cl=1.02, Ge=1.21, As=1.21, Se=1.16, Br=1.17, Te=1.36, I=1.36)
DOUBLE = dict(B=.78, C=.67, N=.60, O=.55, Si=1.07, P=.94, S=.94, Se=1.07, As=1.14)
TRIPLE = dict(B=.73, C=.60, N=.55, O=.53, Si=1.02, P=.94, S=.95)
VDW = dict(H=1.2, C=1.7, N=1.55, O=1.52, F=1.47, Si=2.1, P=1.8, S=1.8, Cl=1.75, Br=1.85, I=1.98, Se=1.9, B=1.92)
MASS = dict(H=1.008, He=4.003, Li=6.94, Be=9.012, B=10.81, C=12.011, N=14.007, O=15.999, F=18.998, Na=22.99, Mg=24.305, Al=26.982, Si=28.085, P=30.974, S=32.06, Cl=35.45, K=39.098,
            Ca=40.078, Mn=54.938, Fe=55.845, Co=58.933, Ni=58.693, Cu=63.546, Zn=65.38, As=74.922, Se=78.971, Br=79.904, I=126.904)
IONS = dict(Li=1, Na=1, K=1, Rb=1, Cs=1, Be=2, Mg=2, Ca=2, Sr=2, Ba=2, Mn=2, Fe=2, Co=2, Ni=2, Cu=2, Zn=2, Cd=2, Hg=2, Al=3, Ag=1)       # usual charge
METALS = set('Li Na K Rb Cs Be Mg Ca Sr Ba Al Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn La Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi'.split())

# What an atom can be, by element and number of neighbours: (pi bonds, charge, unpaired electrons, penalty)
OPTIONS = {
    'H': {1: [(0, 0, 0, 0)], 0: [(0, 1, 0, 3), (0, -1, 0, 4), (0, 0, 1, 3.5)], 2: [(0, 0, 0, 3)]},
    'C': {4: [(0, 0, 0, 0)], 3: [(1, 0, 0, 0), (0, -1, 0, 2), (0, 1, 0, 2.2), (0, 0, 1, 3)], 2: [(2, 0, 0, 0), (1, -1, 0, 2), (1, 1, 0, 2.6), (1, 0, 1, 3.1), (0, 0, 0, 4)],
          1: [(3, 0, 0, 0), (2, -1, 0, 1), (2, 0, 1, 3), (1, 0, 0, 5)], 0: [(0, 0, 0, 9)], 5: [(0, 1, 0, 5)]},
    'N': {4: [(0, 1, 0, .3)], 3: [(0, 0, 0, 0), (1, 1, 0, .6)], 2: [(1, 0, 0, 0), (0, -1, 0, 1.2), (2, 1, 0, .8), (0, 0, 1, 2.6)],
          1: [(2, 0, 0, 0), (1, -1, 0, .9), (0, -2, 0, 4), (1, 0, 1, 3), (0, 0, 0, 5)], 0: [(0, -3, 0, 9)], 5: [(0, 0, 0, 6)]},
    'O': {3: [(0, 1, 0, .8)], 2: [(0, 0, 0, 0), (1, 1, 0, 1.2)], 1: [(1, 0, 0, 0), (0, -1, 0, .5), (2, 1, 0, 1.5), (0, 0, 1, 2.6)], 0: [(0, -2, 0, 5), (0, 0, 0, 6)], 4: [(0, 2, 0, 6)]},
    'S': {2: [(0, 0, 0, 0), (2, 0, 0, .1), (1, 1, 0, 1.2)], 1: [(1, 0, 0, .1), (0, -1, 0, .4), (0, 0, 1, 2.4)], 3: [(0, 1, 0, .6), (1, 0, 0, .1), (3, 0, 0, .1)],
          4: [(2, 0, 0, .1), (0, 0, 0, .8), (1, 1, 0, 2)], 5: [(1, 0, 0, .8), (0, 1, 0, 1)], 6: [(0, 0, 0, .1)], 0: [(0, -2, 0, 3)]},
    'P': {3: [(0, 0, 0, 0), (2, 0, 0, .2), (1, 1, 0, 2)], 4: [(1, 0, 0, .1), (0, 1, 0, .4)], 5: [(0, 0, 0, .1)], 6: [(0, -1, 0, .3)], 2: [(1, 0, 0, .1), (0, -1, 0, 1)], 1: [(2, 0, 0, .2), (1, -1, 0, 1.2)],
          0: [(0, -3, 0, 9)]},
    'F': {1: [(0, 0, 0, 0)], 0: [(0, -1, 0, .3), (0, 0, 1, 3)], 2: [(0, 1, 0, 4)]},
    'Cl': {1: [(0, 0, 0, 0)], 0: [(0, -1, 0, .3), (0, 0, 1, 3)], 2: [(0, 1, 0, 3), (1, 0, 0, .2)], 3: [(2, 0, 0, .1)], 4: [(3, 0, 0, .1)]},
    'B': {3: [(0, 0, 0, 0)], 4: [(0, -1, 0, .2)], 2: [(1, 0, 0, .5), (0, 1, 0, 3)], 1: [(2, 0, 0, 1)], 0: [(0, 3, 0, 9)]},
    'Si': {4: [(0, 0, 0, 0)], 5: [(0, -1, 0, .8)], 3: [(1, 0, 0, .5), (0, 1, 0, 2), (0, -1, 0, 2)], 2: [(2, 0, 0, 1), (0, 0, 0, 3)], 6: [(0, -2, 0, 1)], 1: [(3, 0, 0, 2)], 0: [(0, 0, 0, 9)]}}
for _new, _old in (('Br', 'Cl'), ('I', 'Cl'), ('Se', 'S'), ('Te', 'S'), ('As', 'P'), ('Ge', 'Si')):
    OPTIONS[_new] = OPTIONS[_old]


def options(e, degree):
    """The ways an atom of this element can bind this number of neighbours."""
    if e in METALS:
        return [(0, IONS.get(e, 2), 0, 0)]
    if e in OPTIONS:
        return OPTIONS[e].get(degree) or [(0, 0, 0, 8)]
    return [(0, 0, 0, 0)]


# ---------------------------------------------------------------- molecules

def pair(i, j):
    return (i, j) if i < j else (j, i)


def neighbours(n, bonds):
    out = [[] for _ in range(n)]
    for i, j in bonds:
        out[i].append(j)
        out[j].append(i)
    return out


def components(n, bonds):
    """The separate molecules: lists of atoms, in the order of their first atom."""
    near, seen, out = neighbours(n, bonds), set(), []
    for a in range(n):
        if a not in seen:
            seen.add(a)
            part = [a]
            for x in part:
                for y in near[x]:
                    if y not in seen:
                        seen.add(y)
                        part.append(y)
            out.append(sorted(part))
    return out


def distances(xyz):
    d = xyz[:, None] - xyz[None]
    return np.sqrt((d * d).sum(-1))


def perceive(el, xyz, slack=1.25):
    """Which atoms are bonded, from the distances. Metals count as ions, and a hydrogen has one partner."""
    n, D = len(el), distances(np.asarray(xyz, float))
    r = np.array([RADII.get(e, 1.5) for e in el])
    most = slack * (r[:, None] + r[None])
    bonds = {}
    for i in range(n):
        for j in np.nonzero(D[i, :i] < most[i, :i] + .2)[0]:
            j = int(j)
            if {el[i], el[j]} & METALS or D[i, j] >= (.95 if el[i] == el[j] == 'H' else most[i, j]):
                continue
            bonds[pair(i, j)] = D[i, j] / (r[i] + r[j])
    near = neighbours(n, bonds)
    for i in range(n):
        limit = {'H': 1, 'C': 4, 'N': 4, 'O': 3, 'F': 1, 'B': 4}.get(el[i], 6)
        for j in sorted(near[i], key=lambda j: bonds.get(pair(i, j), 9))[limit:]:
            bonds.pop(pair(i, j), None)
    return sorted(bonds)


def on_top(el, xyz):
    """Whether two atoms lie closer together than any bond is long: molecules that a program has drawn around the same point."""
    heavy = np.array([e != 'H' for e in el])
    return bool((distances(np.asarray(xyz, float)) + 9 * np.eye(len(el)) < np.where(heavy[:, None] & heavy[None], .95, .6)).any())


def in_a_row(shapes, gap=3.5):
    """The coordinates of several molecules, side by side."""
    out, at = [], 0.
    for x in shapes:
        out.append(x - [x[:, 0].min() - at, *x[:, 1:].mean(0)])
        at = out[-1][:, 0].max() + gap
    return np.concatenate(out)


def apart(el, xyz, bonds):
    """The coordinates of a file with bonds. RDKit and Open Babel build all molecules of a file around the same point; these go side by side."""
    xyz, parts = np.array(xyz, float), components(len(el), bonds)
    if len(parts) > 1 and on_top(el, xyz):
        xyz[np.concatenate(parts)] = in_a_row([xyz[p] for p in parts])
    return xyz


@functools.lru_cache(None)
def splits(total, k, most=2):
    """Ways to give a number of pi bonds to k neighbours, no more than two each."""
    if k == 0:
        return [()] if total == 0 else []
    return [(a,) + rest for a in range(min(total, most) + 1) for rest in splits(total - a, k - 1, most)]


def lewis(el, bonds, charge=None, like=None, radicals=None, choice=None, cost_of=None):
    """The best Lewis structure of a set of bonded atoms: bond orders, formal charges, unpaired electrons and penalty.

    An exact search, atom by atom. `like` = (orders, charges) of a related structure: among equal ones the most similar is taken, so that a
    benzene ring that takes no part in the reaction keeps its double bonds where they are. `choice` and `cost_of` replace what an atom may do
    and what a bond costs, see `bond_orders`.
    """
    n = len(el)
    near = neighbours(n, bonds)
    choice = choice or [options(e, len(near[i])) for i, e in enumerate(el)]
    most = [max(o[0] for o in c) for c in choice]
    orders, charges = like or ({}, None)

    def search(bound=math.inf, keep=None):
        whole = {(0, 0): (0., None)}                            # (charge, unpaired electrons) -> penalty, and the choices that led there
        for part in components(n, bonds):
            start = min(part, key=lambda a: len(near[a]))
            order, seen = [start], {start}
            for a in order:
                for b in sorted(near[a], key=lambda x: len(near[x])):
                    if b not in seen:
                        seen.add(b)
                        order.append(b)
            rank = {a: k for k, a in enumerate(order)}
            states = {((), 0, 0): (0., None)}
            for a in order:
                later = [b for b in near[a] if rank[b] > rank[a] and most[b]]
                new = {}
                for (given, q, r), (w, trail) in states.items():
                    have = dict(given)
                    got = have.pop(a, 0)
                    for pi, dq, dr, dw in choice[a]:
                        if pi < got:
                            continue
                        cost = w + dw + (.004 * abs(dq - charges[a]) if charges is not None else 0)
                        for share in splits(pi - got, len(later)):
                            now, extra, fits = dict(have), 0., True
                            for b, x in zip(later, share):
                                if x:
                                    now[b] = now.get(b, 0) + x
                                    fits = fits and now[b] <= most[b]
                                if orders:
                                    extra += .01 * abs(1 + x - orders.get(pair(a, b), 1 + x))
                                if cost_of:
                                    extra += cost_of(a, b, 1 + x)
                            if fits and cost + extra <= bound:
                                key = tuple(sorted(now.items())), q + dq, r + dr
                                if key not in new or cost + extra < new[key][0] - 1e-12:
                                    new[key] = cost + extra, (trail, a, dq, dr, tuple(zip(later, share)))
                states = new
                if len(states) > 200:
                    if not keep and bound == math.inf:
                        return None
                    if len(states) > (keep or 8000):            # the best of them; without a limit some molecules of 50 atoms would take hours
                        states = dict(sorted(states.items(), key=lambda x: x[1][0])[:keep or 8000])
            merged = {}
            for (q, r), (w, trail) in whole.items():
                for (given, dq, dr), (dw, more) in states.items():
                    key = q + dq, r + dr
                    if not given and (key not in merged or w + dw < merged[key][0] - 1e-12):
                        merged[key] = w + dw, (trail, more)
            whole = merged
            if len(whole) > 200:
                whole = dict(sorted(whole.items(), key=lambda x: x[1][0])[:200])
        return {k: v for k, v in whole.items() if (charge is None or k[0] == charge) and (radicals is None or k[1] == radicals)}

    fit = search()
    if fit is None:                                             # many atoms with many choices: a quick search first, and nothing that costs more than what it found
        fit = search(keep=100)
        fit = search(min(v[0] for v in fit.values()) + 1e-9) if fit else search(1e9)
    if not fit:
        return None
    (q, r), (penalty, trail) = min(fit.items(), key=lambda x: (x[1][0], abs(x[0][0])))
    order, formal, open_ = {b: 1 for b in bonds}, [0] * n, [0] * n
    stack = [trail]
    while stack:
        t = stack.pop()
        if t is None:
            continue
        if len(t) == 2:
            stack += t
        else:
            before, a, dq, dr, share = t
            formal[a], open_[a] = dq, dr
            for b, x in share:
                order[pair(a, b)] += x
            stack.append(before)
    return order, formal, open_, penalty


LARGEST = 300                                                   # atoms in one side


def not_too_large(n, title):
    if n > LARGEST:
        raise InputError('%s has %d atoms. Give only the molecules that react, %d atoms at most. For an enzyme these are the substrate and the side chains that take part.'
                         % ((title if len(title) < 60 else title[:50] + ' …') or 'This input', n, LARGEST))


class Mol:
    """Atoms with bonds, formal charges and, mostly, coordinates. It may hold several molecules."""

    def __init__(self, el, xyz=None, bonds=None, charge=None, mult=None, title='', free=(), given=True):
        self.el, self.n = list(el), len(el)
        self.xyz = None if xyz is None else np.asarray(xyz, float).reshape(-1, 3)
        self.title, self.free, self.given = title, set(free), given and xyz is not None      # free: centres and double bonds whose handedness was left open; given: coordinates of the user
        self.hand, self.side = {}, {}                           # handedness to build where no structure shows it: centre -> (three neighbours, volume); double bond -> (neighbour of the first, of the second, 1 on one side or -1)
        self.frames, self.maps, self.added = [], [], 0          # more structures of the file; atom map numbers; hydrogens that were added
        not_too_large(self.n, title)
        unknown = sorted({e for e in self.el if e not in NUMBER})
        if unknown or not self.el:
            raise InputError('Unknown element: %s' % ', '.join(unknown) if unknown else 'There are no atoms in %s.' % (title or 'this input'))
        if bonds is None and on_top(self.el, self.xyz):
            raise InputError('In %s two atoms lie closer together than any bond is long. Perhaps two molecules lie on top of each other: move them apart, or give a file that names the bonds (mol, sdf, mol2).' % (title or 'this input'))
        self.sigma = sorted(pair(*b) for b in (bonds if bonds is not None else perceive(self.el, self.xyz)))
        self.mult = mult
        self.asked = charge
        self.settle(charge)

    def settle(self, charge=None, like=None):
        """Work out bond orders and formal charges."""
        found = lewis(self.el, self.sigma, charge, like)
        self.odd = found is None
        if found is None:                                       # a charge that no Lewis structure gives
            found = lewis(self.el, self.sigma, None, like) or ({b: 1 for b in self.sigma}, [0] * self.n, [0] * self.n, 99.)
        self.order, self.q, self.open, self.penalty = found
        self.charge = sum(self.q) if charge is None else charge
        electrons = sum(NUMBER[e] for e in self.el) - self.charge
        if self.mult is None:
            self.spin = 1 + electrons % 2
        else:
            self.spin = self.mult
            if (electrons + self.spin) % 2 == 0:
                raise InputError('Charge %d and multiplicity %d do not go together: %s has %d electrons.' % (self.charge, self.spin, self.title or 'the structure', electrons))
        return self

    def take(self, order):
        """The same atoms in another order."""
        back = {a: k for k, a in enumerate(order)}
        m = Mol([self.el[a] for a in order], None if self.xyz is None else self.xyz[order], [pair(back[i], back[j]) for i, j in self.sigma], self.asked, self.mult, self.title,
                {pair(*(back[i] for i in a)) if isinstance(a, tuple) else back[a] for a in self.free}, self.given)
        return m.settle(self.charge, ({pair(back[i], back[j]): o for (i, j), o in self.order.items()}, [self.q[a] for a in order]))

    @property
    def parts(self):
        return components(self.n, self.sigma)

    @property
    def formula(self):
        return formula(self.el)


def formula(el):
    """Hill order."""
    c = Counter(el)
    keys = (['C', 'H'] if 'C' in c else []) + sorted(k for k in c if 'C' not in c or k not in ('C', 'H'))
    return ''.join(k + (str(c[k]) if c[k] > 1 else '') for k in keys if c[k])


# ---------------------------------------------------------------- reading

SUFFIXES = ('.pdb', '.sdf', '.mol', '.mol2', '.xyz', '.gro', '.cdxml', '.rxn', '.smi', '.gjf', '.com', '.log', '.out', '.inp')


def element_of(word, atom_name=False):
    """The element of a symbol or number, or of an atom name such as C12, CA or HO5'."""
    word = word.strip()
    if word.isdigit():
        return ELEMENTS[int(word)] if int(word) < len(ELEMENTS) else word
    if word in NUMBER and not atom_name:
        return word
    letters = re.sub(r'[^A-Za-z]', '', word)
    two = letters[:2].capitalize()
    if len(letters) >= 2 and two in (('Cl', 'Br', 'Mg', 'Zn', 'Mn', 'Fe') if atom_name else NUMBER):
        return two
    return letters[:1].upper()


def read_xyz(text, name):
    """The last structure of an xyz file, and all of them if there are several."""
    lines, frames, k = text.splitlines(), [], 0
    while k < len(lines):
        if not lines[k].strip():
            k += 1
            continue
        try:
            n = int(lines[k].split()[0])
            rows = [x.split() for x in lines[k + 2:k + 2 + n]]
            frames.append(([element_of(r[0]) for r in rows], [[float(x) for x in r[1:4]] for r in rows], lines[k + 1]))
        except (ValueError, IndexError):
            if frames:
                break
            raise InputError('%s is not a proper xyz file (line %d).' % (name, k + 1))
        if len(rows) != n:
            raise InputError('%s says %d atoms but has %d.' % (name, n, len(rows)))
        k += n + 2
    if not frames:
        raise InputError('%s is empty.' % name)
    el, xyz, note = frames[-1]
    m = re.search(r'charge\s*[=:]?\s*([+-]?\d+)', note, re.I)
    s = re.search(r'mult\w*\s*[=:]?\s*(\d+)', note, re.I)
    out = Mol(el, xyz, None, int(m.group(1)) if m else None, int(s.group(1)) if s else None, name)
    full = completed(out)
    if full is out:
        out.frames = [np.array(f[1]) for f in frames if f[0] == el]
    return full


def read_gjf(text, name):
    """A Gaussian input with Cartesian coordinates."""
    blocks = re.split(r'\n\s*\n', text.replace('\r', '').strip() + '\n')
    for block in blocks:
        rows = block.strip().splitlines()
        if rows and re.fullmatch(r'\s*[+-]?\d+[\s,]+\d+([\s,]+[+-]?\d+[\s,]+\d+)*\s*', rows[0]):
            q, s = [int(x) for x in re.findall(r'[+-]?\d+', rows[0])[:2]]
            el, xyz = [], []
            for r in rows[1:]:
                w = re.sub(r'\([^)]*\)', '', r).replace(',', ' ').split()
                if len(w) >= 5 and w[1] in ('0', '-1'):
                    del w[1]
                try:
                    xyz.append([float(x) for x in w[1:4]])
                    el.append(element_of(re.split(r'-', w[0])[0]))
                except ValueError:
                    raise InputError('%s has a Z-matrix; Cartesian coordinates are needed.' % name)
                if len(xyz[-1]) < 3:
                    raise InputError('%s has a Z-matrix; Cartesian coordinates are needed.' % name)
            return Mol(el, xyz, None, q, s, name)
    raise InputError('No structure was found in %s.' % name)


def read_log(text, name):
    """The last structure in the output of Gaussian or ORCA."""
    m = re.search(r'Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)', text)
    found = list(re.finditer(r'(?:Standard|Input) orientation:\s*\n\s*-+\n.*\n.*\n\s*-+\n((?:\s*\d+\s+\d+\s+\d+(?:\s+-?\d+\.\d+){3}\s*\n)+)', text))
    if found and m:
        rows = [r.split() for r in found[-1].group(1).splitlines() if r.strip()]
        return Mol([ELEMENTS[int(r[1])] for r in rows], [[float(x) for x in r[3:6]] for r in rows], None, int(m.group(1)), int(m.group(2)), name)
    found = list(re.finditer(r'CARTESIAN COORDINATES \(ANGSTROEM\)\s*\n-+\n((?:\s*[A-Z][a-z]?(?:\s+-?\d+\.\d+){3}\s*\n)+)', text))
    q, s = re.search(r'Total Charge\s+Charge\s*\.+\s*(-?\d+)', text), re.search(r'Multiplicity\s+Mult\s*\.+\s*(\d+)', text)
    if found:
        rows = [r.split() for r in found[-1].group(1).splitlines() if r.strip()]
        return Mol([r[0] for r in rows], [[float(x) for x in r[1:4]] for r in rows], None, q and int(q.group(1)), s and int(s.group(1)), name)
    raise InputError('No structure was found in %s (output of Gaussian and ORCA is read).' % name)


def read_mol(text, name):
    """A mol or sdf file, drawn or in three dimensions."""
    lines = text.splitlines()
    plain = len(lines) > 3 and 'V3000' not in lines[3]
    if plain:
        try:
            n, b = int(lines[3][:3]), int(lines[3][3:6])
            rows = [x.split() for x in lines[4:4 + n]]
            el, xyz = [r[3] for r in rows], [[float(x) for x in r[:3]] for r in rows]
            bonds = [(int(x[:3]) - 1, int(x[3:6]) - 1, int(x[6:9])) for x in lines[4 + n:4 + n + b]]
        except (ValueError, IndexError):
            raise InputError('%s is not a proper mol file.' % name)
        charged = {int(w): int(q) for x in lines if x.startswith('M  CHG') for w, q in zip(x.split()[3::2], x.split()[4::2])}
        flat = not any(abs(r[2]) > 1e-3 for r in xyz)
        open_ = [k for k, e in enumerate(el) if e == 'C' and (k + 1) not in charged and sum(1.5 if o == 4 else o for i, j, o in bonds if k in (i, j)) < 4]
        if not open_ and (not flat or n < 5) and not ('H' not in el and set(el) & set('NOS')):
            return Mol(el, apart(el, xyz, [b[:2] for b in bonds]), [b[:2] for b in bonds], sum(charged.values()), None, name)
    Chem, _ = rdkit('A drawing, or a structure without hydrogens,')
    m = Chem.MolFromMolBlock(text, removeHs=False)
    if m is None or not m.GetNumAtoms():
        raise InputError('%s is not a proper mol file.' % name)
    return finished(m, name)


def read_mol2(text, name):
    atoms = re.search(r'@<TRIPOS>ATOM\s*\n(.*?)(?=@<TRIPOS>|\Z)', text, re.S)
    if not atoms:
        raise InputError('No atoms were found in %s.' % name)
    rows = [r.split() for r in atoms.group(1).splitlines() if r.strip()]
    el = []
    for r in rows:                                              # Tripos types name the element; gaff types are small letters
        kind = r[5].split('.')[0]
        if kind not in NUMBER:
            kind = kind.capitalize() if kind.lower() in ('cl', 'br') else kind[:1].upper()
        el.append(kind if kind in NUMBER else element_of(r[1], True))
    total = sum(float(r[8]) for r in rows if len(r) > 8)
    bonds = re.search(r'@<TRIPOS>BOND\s*\n(.*?)(?=@<TRIPOS>|\Z)', text, re.S)
    number = {r[0]: k for k, r in enumerate(rows)}
    pairs = [(number[w[1]], number[w[2]]) for w in (x.split() for x in bonds.group(1).splitlines()) if len(w) >= 4] if bonds else None
    xyz = [[float(x) for x in r[2:5]] for r in rows]
    return Mol(el, apart(el, xyz, pairs) if pairs else xyz, pairs, round(total) if abs(total - round(total)) < .05 and any(len(r) > 8 for r in rows) else None, None, name)


def read_pdb(text, name):
    """The bonds come from the distances. The CONECT lines, which are often incomplete, count only where molecules lie on top of each other."""
    el, xyz, number, links = [], [], {}, set()
    for x in text.splitlines():
        if x.startswith(('ATOM', 'HETATM')):
            e = x[76:78].strip().capitalize()
            el.append(e if e in NUMBER else element_of(x[12:16], True))
            xyz.append([float(x[30:38]), float(x[38:46]), float(x[46:54])])
            number[x[6:11].strip()] = len(el) - 1
        elif x.startswith('CONECT'):
            a, *others = (number.get(x[k:k + 5].strip()) for k in range(6, 31, 5))
            links |= {pair(a, b) for b in others if None not in (a, b)}
        elif x.startswith('ENDMDL') and not links:
            break
    if not el:
        raise InputError('No atoms were found in %s.' % name)
    if links and len({a for b in links for a in b}) == len(el) and on_top(el, xyz):
        return Mol(el, apart(el, xyz, links), links, None, None, name)
    return completed(Mol(el, xyz, None, None, None, name))


def read_gro(text, name):
    """The last frame of a GROMACS file, in nm there."""
    lines, k, rows = text.splitlines(), 0, []
    while k + 2 < len(lines) and lines[k + 1].strip().isdigit():
        n = int(lines[k + 1])
        rows, k = lines[k + 2:k + 2 + n], k + n + 3
    try:
        dots = [m.start() for m in re.finditer(r'\.', rows[0])]
        wide = dots[1] - dots[0]                                # more digits than usual are allowed
        return completed(Mol([element_of(r[10:15], True) for r in rows], [[10 * float(r[20 + wide * i:20 + wide * (i + 1)]) for i in range(3)] for r in rows], None, None, None, name))
    except (IndexError, ValueError):
        raise InputError('%s is not a proper gro file.' % name)


def read_inp(text, name):
    """The structure in an ORCA input."""
    m = re.search(r'^\s*\*\s*xyz\s+([+-]?\d+)\s+(\d+)\s*\n(.*?)^\s*\*', text, re.M | re.S | re.I)
    if not m:
        raise InputError('%s has no coordinates between "* xyz" and "*".' % name)
    rows = [x.split() for x in m.group(3).splitlines() if len(x.split()) >= 4]
    return completed(Mol([element_of(r[0]) for r in rows], [[float(v) for v in r[1:4]] for r in rows], None, int(m.group(1)), int(m.group(2)), name))


def bond_orders(el, xyz, sigma):
    """Bond orders and charges for a structure without hydrogens, from the lengths of its bonds and from the angles."""
    near, D, choice = neighbours(len(el), sigma), distances(xyz), []
    ends = [[b for b in near[a] if len(near[b]) == 1 and el[b] in ('O', 'N')] for a in range(len(el))]

    def angle(a):
        u = [(xyz[b] - xyz[a]) / D[a, b] for b in near[a]]
        return np.mean([math.degrees(math.acos(min(max(float(p @ q), -1), 1))) for p, q in itertools.combinations(u, 2)]) if len(u) > 1 else 0.

    def kind(a):
        """Nitrogen that carries a plus with a minus beside it."""
        k = len(near[a])
        if el[a] == 'N':
            oxygens = [b for b in ends[a] if el[b] == 'O']
            if k == 3 and len(oxygens) == 2:
                return 'nitro'
            if k == 3 and len(oxygens) == 1 and D[a, oxygens[0]] < 1.34 or k == 4 and len(oxygens) == 1:
                return 'oxide'
            if k == 2 and angle(a) > 155 and any(el[b] == 'N' for b in ends[a]):
                return 'azide'
    special = {a: kind(a) for a in range(len(el))}
    for a, e in enumerate(el):
        k, turn, beside = len(near[a]), angle(a), special[near[a][0]] if len(near[a]) == 1 else None
        if special[a]:
            choice.append([({'nitro': 1, 'oxide': 4 - k, 'azide': 2}[special[a]], 1, 0, 0.)])
        elif beside == 'nitro' and e == 'O':
            choice.append([(1, 0, 0, 0.), (0, -1, 0, 0.)])
        elif beside == 'oxide' and e == 'O':
            choice.append([(0, -1, 0, 0.)])
        elif beside == 'azide' and e == 'N':
            choice.append([(1, -1, 0, 0.)])
        elif e in ('S', 'Se', 'P'):
            choice.append([(pi, 0, 0, 0.) for pi in ({4: (2,), 3: (1,), 2: (0,)}.get(k, (0, 1)) if e != 'P' else {4: (1,), 3: (0, 1)}.get(k, (0, 1)))])
        elif e == 'N' and k == 4:
            choice.append([(0, 1, 0, 0.)])
        else:
            most, line = {'C': 4, 'N': 3, 'O': 2, 'B': 3}.get(e, 1) - k, k == 2 and turn > 155
            flat = 0. if e not in 'CN' or k == 2 and turn < 100 else {2: (turn - 114.) / 6., 3: (turn - 117.5) / 2.}.get(k, 0.)          # below zero: tetrahedral; small rings tell nothing
            choice.append([(pi, 0, 0, (.004 * min(max(flat, 0.), 3.) if not pi and e == 'C' else .008 * min(max(-flat, 0.), 3.) if pi else 0.) + (.03 if line and pi < 2 else 0.))
                           for pi in range(max(most, 0) + 1) if pi < 2 or pi == 2 and (k < 2 or line)])

    def cost(a, b, order):
        r = [t.get(el[a], 9) + t.get(el[b], 9) for t in (SINGLE, DOUBLE, TRIPLE)][order - 1]
        return min((D[a, b] - r) ** 2, 4.)
    return lewis(el, sigma, choice=choice, cost_of=cost)


def completed(m):
    """The same structure with hydrogens if it has none, or none on carbon. The atoms that are there stay where they are."""
    near = neighbours(m.n, m.sigma)
    if any(m.el[i] == 'H' and m.el[j] == 'C' or m.el[j] == 'H' and m.el[i] == 'C' for i, j in m.sigma) or not set(m.el) & set('CNOSP') or m.n > 400:
        return m
    keep = [k for k in range(m.n) if m.el[k] != 'H']
    if not any(m.el[k] == 'C' for k in keep) and 'H' in m.el:   # water, ammonia, phosphate: complete
        return m
    at = {k: n for n, k in enumerate(keep)}
    el, xyz, sigma = [m.el[k] for k in keep], m.xyz[keep], [pair(at[i], at[j]) for i, j in m.sigma if i in at and j in at]
    found = bond_orders(el, xyz, sigma)
    unsure = InputError('Hydrogens are missing in %s and it is not clear where they belong. Add them, or give a SMILES.' % (m.title or 'the structure'))
    if found is None:
        raise unsure
    order, q, _, _ = found
    Chem, _ = rdkit('A structure without hydrogens')
    from rdkit.Geometry import Point3D
    w, shape = Chem.RWMol(), Chem.Conformer(len(el))
    for k, e in enumerate(el):
        a = Chem.Atom(e)
        a.SetFormalCharge(q[k])
        w.AddAtom(a)
        shape.SetAtomPosition(k, Point3D(*map(float, xyz[k])))
    for (i, j), o in order.items():
        w.AddBond(i, j, {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}[min(o, 3)])
    shape.Set3D(True)
    w.AddConformer(shape)
    try:
        Chem.SanitizeMol(w)
    except Exception:
        raise unsure
    return finished(w.GetMol(), m.title, real=True)


def read_words(text, name):
    """A file with a SMILES or an InChI on its first line."""
    lines = [x for x in text.splitlines() if x.strip() and not x.startswith('#')]
    if not lines:
        raise InputError('%s is empty.' % name)
    return read_smiles(lines[0].split()[0], title=name)


def read_drawing(text, name):
    """A ChemDraw file in the CDXML format, or a RXN file, with the molecules of one side."""
    Chem, _ = rdkit('A drawing')
    found = [] if name.lower().endswith('.rxn') else [m for m in Chem.MolsFromCDXML(text, True, False) if m is not None and m.GetNumAtoms()]
    if not found:
        raise InputError('No molecule was found in %s.' % name)
    return finished(joined(found), name)


READERS = {'.xyz': read_xyz, '.gjf': read_gjf, '.com': read_gjf, '.log': read_log, '.out': read_log, '.mol': read_mol, '.sdf': read_mol, '.mol2': read_mol2, '.pdb': read_pdb, '.ent': read_pdb, '.gro': read_gro, '.inp': read_inp,
           '.smi': read_words, '.smiles': read_words, '.txt': read_words, '.inchi': read_words, '.cdxml': read_drawing, '.rxn': read_drawing}
UNREAD = re.compile(r'\.(pdf|cdx|png|jpe?g|gif|tiff?|svg|docx?|pptx?|cif|mmcif|skc|mrv|zip)$', re.I)


def read_both(text, name):
    """Reactant and product from one file (rxn, cdxml, or two structures one after the other), or None if it holds only one side."""
    name = os.path.basename(name)
    kind, sides = os.path.splitext(name)[1].lower(), None
    if kind in ('.rxn', '.cdxml'):
        Chem, AllChem = rdkit('A drawing')
        try:
            found = [AllChem.ReactionFromRxnBlock(text)] if kind == '.rxn' else list(AllChem.ReactionsFromCDXMLBlock(text))
        except Exception:
            raise InputError('%s is not a proper %s file.' % (name, kind[1:]))
        found = [r for r in found if r is not None and r.GetNumReactantTemplates() and r.GetNumProductTemplates()]
        if not found:
            if kind == '.rxn':
                raise InputError('No reaction was found in %s.' % name)
            return None
        return tuple(finished(joined([Chem.Mol(m) for m in side]), name) for side in (found[0].GetReactants(), found[0].GetProducts()))
    if kind in ('.smi', '.smiles', '.txt', '.inchi'):
        words = next((x.split()[0] for x in text.splitlines() if x.strip()), '')
        return reaction([words]) if words.count('>') == 2 else None
    if kind == '.sdf':
        sides = [b for b in re.split(r'^\$\$\$\$[ \t\r]*\n', text, flags=re.M) if b.strip()]
    elif kind in ('.pdb', '.ent'):
        sides = [b for b in re.split(r'^ENDMDL.*\n', text, flags=re.M) if re.search(r'^(ATOM|HETATM)', b, re.M)]
    elif kind == '.xyz':
        m = read_xyz(text, name)
        if len(m.frames) > 1:
            sides = [Mol(m.el, f, None, m.asked, None, name) for f in (m.frames[0], m.frames[-1])]
        else:                                                   # two structures with their atoms in another order
            lines = text.splitlines()
            n = int(lines[0].split()[0]) + 2 if lines and lines[0].split() and lines[0].split()[0].isdigit() else len(lines)
            sides = ['\n'.join(lines[:n]), '\n'.join(lines[n:])] if '\n'.join(lines[n:]).strip() else None
    elif kind in ('.gjf', '.com'):
        blocks = re.split(r'\n\s*\n', text.replace('\r', '').strip() + '\n')
        sides = [b for b in blocks if re.match(r'\s*[+-]?\d+[\s,]+\d+\s*\n', b)]
    if not sides or len(sides) < 2:
        return None
    R, P = (b if isinstance(b, Mol) else READERS[kind](b + '\n', name) for b in (sides[0], sides[-1]))
    return (R, P) if Counter(R.el) == Counter(P.el) and (R.el != P.el or R.sigma != P.sigma) else None


IS_PRODUCT = re.compile(r'(?:^|[^a-z])(?:p|pro|prod|products?|end|final)(?:[^a-z]|$)', re.I)
IS_REACTANT = re.compile(r'(?:^|[^a-z])(?:r|re|reac|react|reactants?|educts?|start|initial|substrate|sm)(?:[^a-z]|$)', re.I)


SMALL = (('water', 'OHH', ((0, 1), (0, 2)), 0), ('HCl', ('Cl', 'H'), ((0, 1),), 0), ('HBr', ('Br', 'H'), ((0, 1),), 0), ('HI', 'IH', ((0, 1),), 0), ('HF', 'FH', ((0, 1),), 0),
         ('CO2', 'COO', ((0, 1), (0, 2)), 0), ('N2', 'NN', ((0, 1),), 0), ('ammonia', 'NHHH', ((0, 1), (0, 2), (0, 3)), 0), ('SO2', 'SOO', ((0, 1), (0, 2)), 0),
         ('Cl−', ('Cl',), (), -1), ('Br−', ('Br',), (), -1), ('I−', 'I', (), -1), ('F−', 'F', (), -1))            # what often goes unsaid: name, elements, bonds, charge


def beside(mols, title=''):
    """Several molecules as one side. They stay where they are if they come from one frame, as the parts of a complex do; otherwise they go side by side."""
    if len(mols) == 1:
        return mols[0]
    el, at, given = [e for m in mols for e in m.el], [sum(m.n for m in mols[:k]) for k in range(len(mols))], all(m.given for m in mols)
    xyz = None
    if all(m.xyz is not None for m in mols):
        xyz = np.concatenate([m.xyz for m in mols])
        if not given or on_top(el, xyz):
            xyz = in_a_row([m.xyz for m in mols])
    spins = [m.mult for m in mols if m.mult]
    out = Mol(el, xyz, [(i + k, j + k) for m, k in zip(mols, at) for i, j in m.sigma], sum(m.charge for m in mols), max(spins) if spins and sum(v > 1 for v in spins) < 2 else None,
              title or ' + '.join(m.title for m in mols), {a + k for m, k in zip(mols, at) for a in m.free}, given)
    out.added = sum(m.added for m in mols)
    if any(any(m.maps) for m in mols):
        out.maps = [a for m in mols for a in m.maps or [0] * m.n]
    return out


def unsaid(have, need, charge):
    """The small molecule that `have` lacks to have the atoms of `need`, or None."""
    gap = Counter(need) - Counter(have)
    return next((m for m in SMALL if Counter(m[1]) == gap and m[3] == charge), None) if not Counter(have) - Counter(need) else None


def gap(R, P):
    """How well two sides go together: 0 the same atoms, 1 a small molecule is missing, 2 not at all."""
    return 0 if Counter(R.el) == Counter(P.el) else 1 if unsaid(R.el, P.el, P.charge - R.charge) or unsaid(P.el, R.el, R.charge - P.charge) else 2


def balanced(R, P):
    """Both sides with the small molecule that one of them lacks, and a note about it."""
    sides, notes = [R, P], []
    for k, word in enumerate(('reactant', 'product')):
        here, there = sides[k], sides[1 - k]
        found = unsaid(here.el, there.el, there.charge - here.charge)
        if found:
            name, el, bonds, q = found
            more = Mol(el, build(list(el), bonds, q) if here.xyz is not None else None, bonds, q)
            sides[k] = beside([here, more], here.title)
            sides[k].given = here.given
            notes.append('%s was added to the %s, because both sides need the same atoms.' % (name, word))
    return (*sides, notes)


def versions(text, name):
    """What a file with several molecules may mean: the first one, or all of them as one side."""
    kind = os.path.splitext(name)[1].lower()
    cut = {'.sdf': r'^\$\$\$\$[ \t\r]*\n', '.mol2': r'^(?=@<TRIPOS>MOLECULE)', '.smi': r'\n', '.smiles': r'\n', '.txt': r'\n', '.inchi': r'\n'}.get(kind)
    blocks = [b for b in re.split(cut, text, flags=re.M) if b.strip() and b[0] != '#'] if cut else []
    yield read(text, name)
    if 1 < len(blocks) < 7:
        yield beside([read(b, name) for b in blocks], name)


def sides_of(files):
    """(reactant, product) from the files that somebody drops: one with both sides, one for every side, or one for every molecule. Their names tell which is
    which, else the atoms: both sides need the same. Else the first files are the reactant."""
    files = [(str(f.get('name') or 'file'), str(f.get('text') or '')) for f in files]
    if len(files) == 1:
        name, text = files[0]
        both = read_both(text, name)
        if both is None:
            read(text, name)                                    # says what is wrong with the file, if anything is
            raise InputError('%s has only one side of the reaction. Give the other one as well.' % name)
        return both
    if len(files) > 8:
        raise InputError('Give eight files at most: the molecules that react and the ones that form.')
    says = [bool(IS_PRODUCT.search(n)) - bool(IS_REACTANT.search(n)) for n in (os.path.splitext(os.path.basename(n))[0] for n, _ in files)]
    if len(files) == 2:
        if says[0] > says[1]:
            files = files[::-1]
        first, last = (list(versions(text, name)) if name.lower().endswith(('.sdf', '.mol2', '.smi', '.smiles', '.txt', '.inchi')) else [read(text, name)] for name, text in files)
        return min(((a, b) for a in first for b in last), key=lambda k: gap(*k))
    mols, ways = [read(text, name) for name, text in files], []
    for n in range(1, len(mols)):
        for k in itertools.combinations(range(len(mols)), n):   # the files that belong to the product
            if all((v <= 0 or i in k) and (v >= 0 or i not in k) for i, v in enumerate(says)) and (any(says) or 0 not in k):
                ways.append((gap(*(beside([m for i, m in enumerate(mols) if (i in k) == side]) for side in (False, True))), k[0] + n != len(mols), k))
    ways.sort()
    if not ways or ways[0][0] == 2 and not all(says):
        raise InputError('Which of these files belong to the product? No division gives both sides the same atoms. Put "reactant" or "product" into their names.')
    return tuple(beside([m for i, m in enumerate(mols) if (i in ways[0][2]) == side]) for side in (False, True))


def read(source, name=''):
    """A structure file, the text of one, or a SMILES."""
    if isinstance(source, Mol):
        return source
    source = str(source)
    kind = os.path.splitext(name or source)[1].lower()
    bad = UNREAD.search(name or source) if '\n' not in (name or source) else None
    if bad:
        raise InputError('A %s file cannot be read. Give %s; from ChemDraw: "Copy as SMILES", or save as cdxml.' % (bad.group(1).lower(), ', '.join(k[1:] for k in SUFFIXES[:8])))
    if name and kind in READERS:                                # the text of a file, from the window
        return READERS[kind](source, os.path.basename(name))
    if '\n' not in source and kind in READERS and (os.path.exists(source) or os.sep in source or not re.search(r'[()=#\[\]]', source)):
        try:
            with open(os.path.expanduser(source), encoding='utf-8', errors='replace') as f:
                return READERS[kind](f.read(), os.path.basename(source))
        except OSError:
            raise InputError('Not found: %s' % source)
    return read_smiles(source.strip())


def rdkit(what='SMILES'):
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem
    except ImportError:
        raise InputError('%s cannot be read without RDKit (pip install rdkit). Without it, give structures with hydrogens: pdb, xyz, sdf, mol2, gjf, log.' % what)
    RDLogger.DisableLog('rdApp.*')
    return Chem, AllChem


def joined(mols):
    """Several molecules of RDKit as one."""
    Chem, _ = rdkit()
    out = mols[0]
    for m in mols[1:]:
        out = Chem.CombineMols(out, m)
    try:
        Chem.SanitizeMol(out)
    except Exception:
        raise InputError('The drawing has an atom with an impossible number of bonds.')
    return out


def read_smiles(s, conformers=12, title=None):
    """A SMILES or an InChI, with hydrogens and coordinates from RDKit."""
    Chem, _ = rdkit()
    m = Chem.MolFromInchi(s) if s.startswith('InChI=') else Chem.MolFromSmiles(s)
    if m is None or not s:
        raise InputError('This is neither a file that exists nor a SMILES: %s' % s[:80])
    return finished(m, title or s, conformers)


def sound(el, xyz, bonds):
    """Whether every bond has a possible length and no two other atoms lie as close as if they were bonded."""
    r = np.array([SINGLE.get(e, 1.3) for e in el])
    q, near = distances(np.asarray(xyz, float)) / (r[:, None] + r[None]), np.zeros((len(el), len(el)))
    for i, j in bonds:
        near[i, j] = near[j, i] = 1
    low = np.where(near > 0, .7, np.choose(np.minimum(near @ near, 2).astype(int), [1.2, 1.12, 1.02]))             # across a ring of four atoms it is less
    np.fill_diagonal(low, -1)
    return bool((q > low).all() and (q[near > 0] < 1.35).all())


def marks(h, xyz=None):
    """The centres and double bonds of a molecule of RDKit that have a handedness, as written or as in these coordinates: (kind, place) -> what it is, seen from which atoms, known or not."""
    Chem, _ = rdkit()
    if xyz is not None:
        c, h = Chem.Conformer(h.GetNumAtoms()), Chem.Mol(h)
        for i, p in enumerate(xyz):
            c.SetAtomPosition(i, [float(k) for k in p])
        h.RemoveAllConformers()
        h.AddConformer(c)
        Chem.AssignStereochemistryFrom3D(h)
    return {(str(s.type), s.centeredOn): (str(s.descriptor), tuple(s.controllingAtoms), s.specified == Chem.StereoSpecified.Specified) for s in Chem.FindPotentialStereo(h)}


def drawn_shape(h, count):
    """Coordinates for a molecule of RDKit that was only drawn, with the handedness that is written in it; None if there are none."""
    _, AllChem = rdkit()
    ids = []
    for how in ({}, dict(useRandomCoords=True)):                # one quick try before many: RDKit looks half a minute for a cage that it cannot build
        if not ids and len(AllChem.EmbedMultipleConfs(h, 1, randomSeed=11, maxAttempts=30, **how)):
            ids = list(AllChem.EmbedMultipleConfs(h, count, randomSeed=11, **how))
    raw, energy = [h.GetConformer(k).GetPositions() for k in ids], [0.] * len(ids)
    try:
        if ids and AllChem.MMFFHasAllMoleculeParams(h):
            energy = [e if ok == 0 else 1e3 + e for ok, e in AllChem.MMFFOptimizeMoleculeConfs(h, maxIters=1000 if h.GetNumAtoms() < 60 else 200)]
    except (ValueError, RuntimeError):                          # some versions of RDKit stop at rare rings (KekulizeException): the structures before the force field serve
        pass
    best = np.argsort(energy, kind='stable')
    found = [h.GetConformer(ids[k]).GetPositions() for k in best] + [raw[k] for k in best]                # the force field turns some double bonds and centres: then the structure before it counts
    asked = {k: v[:2] for k, v in marks(h).items() if v[2]}
    el, sigma = [a.GetSymbol() for a in h.GetAtoms()], [pair(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in h.GetBonds()]
    found = [x for x in found if sound(el, x, sigma)] or [None]
    for flat_too in (False, True):                              # a centre that is written with a handedness but nearly flat is the second choice
        def right(xyz):
            if xyz is None or not sound(el, xyz, sigma):
                return False
            seen = marks(h, xyz) if asked else {}
            return all(seen[k][:2] == v if k in seen and seen[k][2] else flat_too for k, v in asked.items())
        shape = next((x for x in found if right(x)), None)
        for seed in range(1, 9):                                # RDKit has no structure for some rare molecules
            if shape is None:
                shape = build(el, sigma, sum(a.GetFormalCharge() for a in h.GetAtoms()), seed, right)
        if shape is not None:
            return shape


def finished(m, title, conformers=12, real=False):
    """A molecule of RDKit with all its hydrogens and with coordinates: its own, or new ones if it was only drawn. New ones have the heavy atoms of every molecule first."""
    Chem, AllChem = rdkit()
    if m.GetNumConformers() and (real or np.ptp(m.GetConformer().GetPositions()[:, 2]) > 1e-3):
        h = Chem.AddHs(m, addCoords=True)
        out = Mol([a.GetSymbol() for a in h.GetAtoms()], h.GetConformer().GetPositions(), [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in h.GetBonds()], sum(a.GetFormalCharge() for a in h.GetAtoms()), None, title)
        out.maps, out.added = [a.GetAtomMapNum() for a in h.GetAtoms()], h.GetNumAtoms() - m.GetNumAtoms()
        return out
    m = Chem.Mol(m)
    m.RemoveAllConformers()
    not_too_large(m.GetNumAtoms() + sum(a.GetTotalNumHs() for a in m.GetAtoms()), title)
    maps, el, xyz, bonds, free, charge = [], [], [], [], set(), 0
    for piece in Chem.GetMolFrags(m, asMols=True):
        h = Chem.AddHs(piece)
        shape = np.zeros((1, 3)) if h.GetNumAtoms() == 1 else drawn_shape(h, min(conformers, max(3, 600 // h.GetNumAtoms())))               # fewer for a large molecule
        if shape is None:
            raise InputError('No three-dimensional structure was found for %s.' % Chem.MolToSmiles(piece))
        first = len(el)
        shift = np.array([(max(x[0] for x in xyz) if xyz else 0.) + 3.5 - shape[:, 0].min() if xyz else 0., 0., 0.])
        xyz += [list(r) for r in shape - shape.mean(0) * [0, 1, 1] + shift]
        for a in h.GetAtoms():
            el.append(a.GetSymbol())
            maps.append(a.GetAtomMapNum())
            charge += a.GetFormalCharge()
        for b in h.GetBonds():
            bonds.append((first + b.GetBeginAtomIdx(), first + b.GetEndAtomIdx()))
        for centre in Chem.FindPotentialStereo(h):
            if centre.specified == Chem.StereoSpecified.Unspecified and centre.type == Chem.StereoType.Atom_Tetrahedral:
                free.add(first + centre.centeredOn)
            elif centre.specified != Chem.StereoSpecified.Specified and centre.type == Chem.StereoType.Bond_Double:
                b = h.GetBondWithIdx(centre.centeredOn)
                free.add(pair(first + b.GetBeginAtomIdx(), first + b.GetEndAtomIdx()))
    out = Mol(el, xyz, bonds, charge, None, title, free, given=False)
    out.maps = maps
    return out


# ---------------------------------------------------------------- which atom becomes which

def mix(x):
    """A well-mixed 64-bit number for every number."""
    x = x + np.uint64(0x9E3779B97F4A7C15)
    x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return x ^ (x >> np.uint64(31))


class Graph:
    """Elements and bonds. Many variants with some bonds taken out are compared at once by their colours (Weisfeiler and Leman)."""
    ROUNDS = 10

    def __init__(self, el, bonds, labels=None):
        self.n, self.bonds = len(el), list(bonds)
        near = [[] for _ in el]
        for k, (i, j) in enumerate(self.bonds):
            near[i].append((j, k))
            near[j].append((i, k))
        width = max([len(x) for x in near] + [1])
        self.nb, self.eb = np.full((self.n, width), self.n), np.full((self.n, width), len(self.bonds))
        for i, x in enumerate(near):
            for c, (j, k) in enumerate(x):
                self.nb[i, c], self.eb[i, c] = j, k
        self.first = mix(np.array([NUMBER[e] + 1000 * (labels[i] if labels else 0) for i, e in enumerate(el)], np.uint64))

    def colours(self, gone):
        """One row of colours for every set of missing bonds."""
        keep = np.ones((len(gone), len(self.bonds) + 1), bool)
        keep[:, -1] = False
        for v, g in enumerate(gone):
            keep[v, list(g)] = False
        keep, c = keep[:, self.eb], np.tile(self.first, (len(gone), 1))
        for _ in range(self.ROUNDS):
            wide = np.concatenate([c, np.zeros((len(c), 1), np.uint64)], 1)
            c = mix(c * np.uint64(3) + (mix(wide[:, self.nb]) * keep).sum(2, dtype=np.uint64))
        return c

    def hashes(self, gone, piece=8000):
        return np.concatenate([mix(self.colours(gone[k:k + piece])).sum(1, dtype=np.uint64) for k in range(0, len(gone), piece)]) if gone else np.zeros(0, np.uint64)


def kinds(el, bonds):
    """Bonds sorted by their elements; bonds to equal end atoms of one centre (the hydrogens of a methyl group) form one group."""
    near = neighbours(len(el), bonds)
    out = defaultdict(lambda: defaultdict(list))
    for k, (i, j) in enumerate(bonds):
        leaf, centre = (i, j) if len(near[i]) == 1 else (j, i)
        out[tuple(sorted((el[i], el[j])))][(centre, el[leaf]) if len(near[leaf]) == 1 and len(near[centre]) > 1 else (-1, k)].append(k)
    return {t: list(g.values()) for t, g in out.items()}


def choices(groups, k):
    """Ways to choose k bonds, equal ones only once."""
    if k == 0:
        yield ()
    elif groups:
        for c in range(min(k, len(groups[0])) + 1):
            for rest in choices(groups[1:], k - c):
                yield tuple(groups[0][:c]) + rest


def count_choices(sizes, k):
    ways = [1] + [0] * k
    for s in sizes:
        ways = [sum(ways[m - c] for c in range(min(m, s) + 1)) for m in range(k + 1)]
    return ways[k]


MOST = 120000                                                   # variants that are compared


def bond_changes(R, P, labels=(None, None), extra_most=3):
    """The smallest sets of bonds to break in R and to make for P: a list of (broken, made, colours of R, colours of P)."""
    a, b = Graph(R.el, R.sigma, labels[0]), Graph(P.el, P.sigma, labels[1])
    ka, kb = kinds(R.el, R.sigma), kinds(P.el, P.sigma)
    types = sorted(set(ka) | set(kb))
    many = {t: (sum(map(len, ka.get(t, ()))), sum(map(len, kb.get(t, ())))) for t in types}
    both, skipped = [t for t in types if t in ka and t in kb], False
    for extra in range(extra_most + 1):
        found = []
        for more in itertools.combinations_with_replacement(both, extra):
            c = Counter(more)
            out, in_ = {t: max(m - k, 0) + c[t] for t, (m, k) in many.items()}, {t: max(k - m, 0) + c[t] for t, (m, k) in many.items()}
            if any(out[t] > many[t][0] or in_[t] > many[t][1] for t in types):
                continue
            size = [math.prod(count_choices([len(g) for g in groups.get(t, ())], want[t]) for t in types) for groups, want in ((ka, out), (kb, in_))]
            if max(size) > MOST:
                skipped = True
                continue
            sets = [[sum(x, ()) for x in itertools.product(*(list(choices(groups.get(t, ()), want[t])) for t in types))] for groups, want in ((ka, out), (kb, in_))]
            ha, hb = a.hashes(sets[0]), b.hashes(sets[1])
            for h in np.intersect1d(ha, hb):
                found.append(([sets[0][k] for k in np.nonzero(ha == h)[0]], [sets[1][k] for k in np.nonzero(hb == h)[0]]))
        if any(alike(a, b, ga, gb) for x, y in found for ga in x[:12] for gb in y[:12]):
            return a, b, found, skipped
    return a, b, [], skipped


def alike(a, b, ga, gb):
    """Are the two sides really the same once these bonds are gone? Colours alone cannot tell one ring of six from two rings of three."""
    na, nb = (neighbours(g.n, [x for k, x in enumerate(g.bonds) if k not in gone]) for g, gone in ((a, ga), (b, gb)))
    return bool(matchings(na, nb, a.colours([ga])[0].tolist(), b.colours([gb])[0].tolist(), 1))


def matchings(a, b, ca, cb, limit=600):
    """Ways to lay graph a (neighbour lists) on graph b so that atoms of the same colour meet. End atoms that are alike are taken in one order only."""
    n = len(a)
    by, sets = defaultdict(list), [set(x) for x in b]
    for j in range(n):
        by[cb[j]].append(j)
    if Counter(ca) != Counter(cb):
        return []
    order, seen = [], set()
    while len(order) < n:                                       # along the bonds, from the most special atom on
        start = min((i for i in range(n) if i not in seen), key=lambda i: (len(by[ca[i]]), -len(a[i])))
        seen.add(start)
        queue = [start]
        for i in queue:
            order.append(i)
            for j in sorted(a[i], key=lambda j: (len(by[ca[j]]), -len(a[j]))):
                if j not in seen:
                    seen.add(j)
                    queue.append(j)
    out, to, used = [], {}, set()

    def go(k):
        if len(out) >= limit:
            return
        if k == n:
            out.append([to[i] for i in range(n)])
            return
        i = order[k]
        fixed = [to[x] for x in a[i] if x in to]
        pool = [j for j in (b[fixed[0]] if fixed else by[ca[i]]) if j not in used and cb[j] == ca[i] and all(j in sets[f] for f in fixed)]
        if len(a[i]) == 1 and fixed:                            # an end atom: its equals differ only in place, see `place_ends`
            pool = pool[:1]
        for j in pool:
            to[i] = j
            used.add(j)
            go(k + 1)
            used.discard(j)
            del to[i]
    go(0)
    return out


def volume(x, c, near):
    """Six times the signed volume of the tetrahedron of three neighbours seen from the centre."""
    a, b, d = (x[k] - x[c] for k in near[:3])
    return float(np.dot(a, np.cross(b, d)))


def handedness(x, c, near):
    """+1 or -1 for a centre with four neighbours, or three that are not in one plane; 0 if it is flat."""
    if len(near) == 4:
        p = [(x[k] - x[c]) / np.linalg.norm(x[k] - x[c]) for k in near]
        v = float(np.dot(p[0] - p[3], np.cross(p[1] - p[3], p[2] - p[3])))
        return 0 if abs(v) < .4 else int(np.sign(v))
    if len(near) == 3:
        p = [(x[k] - x[c]) / np.linalg.norm(x[k] - x[c]) for k in near]
        v = float(np.dot(p[0], np.cross(p[1], p[2])))
        return 0 if abs(v) < .25 else int(np.sign(v))
    return 0


def one_side(x, a, i, j, b):
    """Near 1 if a and b lie on the same side of the bond i-j, near -1 if on opposite sides; 0 if one of them is in line with the bond, as in an allene."""
    u = x[j] - x[i]
    u = u / (np.linalg.norm(u) + 1e-9)
    p, q = (v - (v @ u) * u for v in (x[a] - x[i], x[b] - x[j]))
    size = np.linalg.norm(p) * np.linalg.norm(q)
    return float(p @ q / size) if min(np.linalg.norm(p), np.linalg.norm(q)) > .4 else 0.


def shown(m):
    """The handedness that a structure shows, where it matters: centre -> (its neighbours, volume of the first three), and double bond -> (neighbour of
    the first atom, of the second, 1 if both are on one side or -1). Without coordinates it is what was written down for it."""
    if m.xyz is None:
        return m.hand, m.side
    near, colour = neighbours(m.n, m.sigma), Graph(m.el, m.sigma).colours([()])[0]
    differ = lambda atoms: len({colour[a] for a in atoms}) == len(atoms)
    hand, side = {}, {}
    for c in range(m.n):
        if c not in m.free and (len(near[c]) == 4 or len(near[c]) == 3 and m.el[c] in ('S', 'P', 'Se')) and differ(near[c]):
            v = volume(m.xyz, c, near[c])
            if abs(v) > .5:
                hand[c] = tuple(near[c]), v
    for (i, j), order in m.order.items():
        a, b = ([y for y in near[p] if y != q] for p, q in ((i, j), (j, i)))
        if order == 2 and (i, j) not in m.free and 0 < len(a) < 3 and 0 < len(b) < 3 and differ(a) and differ(b) and not ring_through(near, a[0], i, j, 7):
            v = one_side(m.xyz, a[0], i, j, b[0])
            flat = all(one_side(m.xyz, a_, i, j, b_) * (1 if (a_ == a[0]) == (b_ == b[0]) else -1) * v > .25 for a_ in a for b_ in b)           # not so at a pyramid, as the sulfur of an ylide
            if flat:
                side[i, j] = a[0], b[0], 1 if v > 0 else -1
    return hand, side


def learn_sides(m, before, last):
    """Write down for an intermediate the handedness that it has in common with the structure before it, or with the product."""
    near = neighbours(m.n, m.sigma)
    for s in (before, last):
        if s.xyz is None or s.n > m.n:
            continue
        hand, side = shown(s)
        for c, (atoms, v) in hand.items():
            if set(atoms) == set(near[c]) and len(atoms) == 4 and not (s is last and not s.given and c in before.free):
                m.hand.setdefault(c, (atoms, v))
        for b, (i, j, v) in side.items():
            if m.order.get(b) == 2 and i in near[b[0]] and j in near[b[1]]:
                m.side.setdefault(b, (i, j, v))


def volume_of(hand, c, three):
    """The volume of three neighbours of a centre from what is known of its handedness, or None."""
    if c not in hand:
        return None
    atoms, v = hand[c]
    if len(atoms) != 4 or not set(three) <= set(atoms):
        return None
    x = dict(zip(atoms, np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) * (1, 1, math.copysign(1, v))))           # the first three of these have a positive volume
    a, b, d = (x[k] for k in three)
    return float(np.sign(np.dot(a, np.cross(b, d)))) * abs(v)


def wrong_sides(step, x, only_for=None):
    """How many centres and double bonds of reactant and product have the wrong handedness in a structure of this step."""
    wrong = 0
    for m in (step.R, step.P):
        if only_for is not None and m is not only_for:
            continue
        hand, side = shown(m)
        open_ = step.R.free if m is step.P and not m.given else ()
        for c, (atoms, v) in hand.items():
            if c not in open_:
                moving = [k for k in atoms if pair(c, k) in step.changed] if only_for is None else []
                if len(moving) < 2:
                    three = tuple((moving + [k for k in atoms if k not in moving])[:3])
                    every = [three] if only_for is None or len(atoms) < 4 else list(itertools.combinations(atoms, 3))
                    want = [volume_of(hand, c, t) if len(atoms) == 4 else v if t == tuple(atoms) else None for t in every]
                    wrong += any(w is not None and volume(x, c, t) * w < 0 for t, w in zip(every, want))
        for (i, j), (a, b, v) in side.items():
            wrong += (i, j) not in open_ and one_side(x, a, i, j, b) * v < 0
    return wrong


def superpose(a, b, weight=None):
    """Turn b onto a: the moved copy."""
    w = np.ones(len(a)) if weight is None else np.asarray(weight, float)
    ca, cb = (w[:, None] * a).sum(0) / w.sum(), (w[:, None] * b).sum(0) / w.sum()
    u, _, vt = np.linalg.svd(((b - cb) * w[:, None]).T @ (a - ca))
    d = np.sign(np.linalg.det(u @ vt))
    return (b - cb) @ (u * [1, 1, d]) @ vt + ca


def place_ends(R, P, to, touched):
    """Give end atoms that are alike (methyl hydrogens, the oxygens of a phosphate) to the ones they are nearest to, without turning a centre inside out."""
    near = neighbours(R.n, R.sigma)
    groups = defaultdict(list)
    for i in range(R.n):
        if len(near[i]) == 1 and i not in touched:
            groups[near[i][0], R.el[i]].append(i)
    groups = {k: v for k, v in groups.items() if len(v) > 1 and len(near[k[0]]) > 1}
    to = list(to)
    if R.xyz is None or P.xyz is None or not groups:
        return to
    fixed = [i for i in range(R.n) if all(i not in v for v in groups.values())]
    for (c, _), ends in groups.items():
        around = [i for i in near[c] if i not in ends]
        local = [i for i in dict.fromkeys([c] + around + [x for i in around for x in near[i]] + (fixed if len(around) < 1 else [])) if i in fixed]
        moved = superpose(R.xyz[local], P.xyz[[to[i] for i in local]]) if len(local) > 2 else None
        if moved is None:
            continue
        # the turn that brings the surroundings together, applied to the end atoms as well
        all_ = local + ends
        w = [1.] * len(local) + [1e-6] * len(ends)
        best, keep = None, [to[i] for i in ends]
        for perm in itertools.permutations(keep) if len(ends) < 5 else ():
            y = superpose(R.xyz[all_], P.xyz[[to[i] for i in local] + list(perm)], w)
            trial = list(to)
            for i, j in zip(ends, perm):
                trial[i] = j
            inside_out = c not in touched and handedness(R.xyz, c, near[c]) * handedness(P.xyz[trial], c, near[c]) < 0
            cost = (inside_out, float(((y - R.xyz[all_])[len(local):] ** 2).sum()))
            if best is None or cost < best[0]:
                best = cost, trial
        if best:
            to = best[1]
    return to


class Step:
    """One conversion of a structure into another with the same atoms: what breaks, what forms, and what moves."""

    def __init__(self, R, P, broken, made, skipped=False):
        self.R, self.P, self.skipped = R, P, skipped
        self.broken, self.made = sorted(broken), sorted(made)
        P.settle(P.charge, ({**R.order, **{b: 1 for b in made}}, R.q))
        R.settle(R.charge, ({**P.order, **{b: 1 for b in broken}}, P.q))
        P.settle(P.charge, ({**R.order, **{b: 1 for b in made}}, R.q))
        self.el, self.n = R.el, R.n
        self.shifts = {b: (R.order[b], P.order[b]) for b in R.sigma if b in P.order and P.order[b] != R.order[b]}      # bonds that change from single to double and so on
        self.near, self.after = neighbours(R.n, R.sigma), neighbours(P.n, P.sigma)
        self.changed = self.broken + self.made
        self.touched, self.found = {a for b in self.changed for a in b}, {}

    def key(self):
        return tuple(self.broken), tuple(self.made)

    def hops(self):
        """Hydrogens that go from one atom to another: (donor, hydrogen, acceptor)."""
        out = []
        for h in range(self.n):
            if self.el[h] == 'H':
                lost = [x for b in self.broken if h in b for x in b if x != h]
                got = [x for b in self.made if h in b for x in b if x != h]
                if len(lost) == len(got) == 1 and self.el[lost[0]] != 'H' != self.el[got[0]]:                # in H2 no hydrogen moves by itself
                    out.append((lost[0], h, got[0]))
        return out

    def way(self, closed, most):
        """The ring, or the open chain, of bonded atoms that holds all changed bonds. The electrons go where bonds change: the way with the fewest idle bonds comes
        first, then the shortest one, then the first in the alphabet. Its atoms in order, or None."""
        if not self.changed or (closed, most) in self.found:
            return self.found.get((closed, most))
        near, need, best, name = neighbours(self.n, set(self.R.sigma) | set(self.P.sigma)), set(self.changed), None, None
        for start in [self.changed[0]] if closed else [(a,) for a in sorted(self.touched)]:
            stack = [(start, need - {start}, 0)]
            while stack:
                path, left, idle = stack.pop()
                rank = idle, len(path)
                if best and rank > best[0]:
                    continue
                end = pair(path[-1], path[0]) if closed else None
                if closed and len(path) > 2 and path[-1] in near[path[0]] and left <= {end} or not closed and not left and path[-1] in self.touched:
                    rank = idle + (closed and end not in need and end not in self.shifts), len(path)
                    if not best or rank <= best[0]:
                        here = self.read(path, closed)
                        if not best or rank < best[0] or here < name:
                            best, name = (rank, path), here
                    if not closed:
                        continue
                if len(path) < most and len(left) <= most - len(path) + closed:
                    for a in near[path[-1]]:
                        if a not in path:
                            b = pair(path[-1], a)
                            stack.append((path + (a,), left - {b}, idle + (b not in need and b not in self.shifts)))
        self.found[closed, most] = best and list(best[1])
        return self.found[closed, most]

    def ring(self, most=10):
        return self.way(True, most)

    def chain(self, most=9):
        return self.way(False, most)

    def marks(self, at, closed):
        """For every atom of a ring or a chain the mark of the bond to the next: x broken, + made, v and ^ one bond order less and more, - unchanged. A chain ends with a dot."""
        out = []
        for b in map(pair, at, [*at[1:], *at[:1]] if closed else at[1:]):
            a, z = self.shifts.get(b, (0, 0))
            out.append('x' if b in self.broken else '+' if b in self.made else 'v' if z < a else '^' if z > a else '-')
        return out if closed else out + ['.']

    def read(self, at, closed):
        """A ring or a chain in letters, every atom with the number of its neighbours before the step."""
        return read_along([(self.el[a] if self.el[a] == 'H' else self.el[a] + str(len(self.near[a])), m) for a, m in zip(at, self.marks(at, closed))], closed)


def along(step):
    """The ring or, if there is none, the chain that holds all changed bonds: its atoms, the marks of its bonds, closed or not."""
    for closed, at in ((True, step.ring()), (False, step.chain())):
        if at:
            return at, step.marks(at, closed), closed


def read_along(rows, closed):
    """The first in the alphabet of the ways to read a ring or a chain of (name of the atom, mark of the bond to the next)."""
    names, marks = [r[0] for r in rows], [r[1] for r in rows]
    if not closed:
        return min(''.join(a + b for a, b in w) for w in (rows, zip(names[::-1], marks[-2::-1] + ['.'])))
    back = marks[::-1]                                          # the mark of a bond goes to the atom that now comes before it
    ways = [a + b for a, b in rows], [a + b for a, b in zip(names[::-1], back[1:] + back[:1])]
    return min(''.join(w[k:] + w[:k]) for w in ways for k in range(len(w)))


LEVELS = ('close', 'exact', 'shape', 'types')
OF = dict(close='of this kind', exact='of this kind', shape='with the same bonds on the same kind of ring or chain', types='in which the same kinds of bonds change')
BACKWARD = str.maketrans('x+v^', '+x^v')


def patterns(step, backward=False):
    """Four names for what a step does, from close to rough. The first goes along the ring or the chain of the changed bonds, every atom with the number of
    its neighbours before the step. The second has no numbers: C+CvC^CxO^Cv is the Claisen rearrangement. The third keeps the marks and names only the
    elements of the bonds that break or form, and these bonds are all that the last one has."""
    way = along(step)
    kinds_ = [' '.join(sorted('-'.join(sorted((step.el[i], step.el[j]))) for i, j in bonds)) or '0' for bonds in (step.broken, step.made)]
    rough = '%s > %s' % tuple(kinds_)
    if way:
        at, marks, closed = way
        el = [step.el[a] for a in at]
        out = [read_along(list(zip(names, marks)), closed) for names in ([e if e == 'H' else e + str(len(step.near[a])) for e, a in zip(el, at)], el, [''] * len(at))]
        out = out[0], out[1], out[2] + ': ' + rough, rough
    else:
        out = '', '', 'apart: ' + rough, rough
    return tuple(name_backward(level, name) for level, name in zip(LEVELS, out)) if backward else out


def name_backward(level, name):
    """The name of a pattern when the reaction runs the other way."""
    if not name:
        return ''
    if level in ('close', 'exact'):
        rows, out = re.findall(r'([A-Z][a-z]?)(\d*)([-x+v^.])', name), []
        closed = rows[-1][2] != '.'
        for k, (e, count, m) in enumerate(rows):
            if count:
                here = m + (rows[k - 1][2] if k or closed else '')
                count = str(int(count) + here.count('+') - here.count('x'))
            out.append((e + count, m.translate(BACKWARD)))
        return read_along(out, closed)
    first, _, last = name.rpartition(': ')
    a, b = last.split(' > ')
    if first and first != 'apart':
        first = read_along([('', m) for m in first.translate(BACKWARD)], first[-1] != '.')
    return (first + ': ' if first else '') + b + ' > ' + a


def circle(step):
    """Whether electrons go round in a ring in a way that the orbitals allow (Woodward and Hoffmann): bonds win and lose in turn, with three or five pairs."""
    way = along(step)
    if not way or not way[2] or len(way[0]) < 5:
        return False
    signs = [1 if m in '+^' else -1 if m in 'xv' else 0 for m in way[1]]
    faults = sum(a == b or not a for a, b in zip(signs, signs[1:] + signs[:1]))
    return faults <= len(signs) % 2 and (len(signs) + 1) // 2 % 2 == 1               # a ring of odd size holds a lone pair as well


def turned_by(sides, to):
    """How many centres and double bonds that keep their neighbours would change their handedness if atom i became atom to[i]."""
    if sides is None:
        return 0
    hand, side, other, across = sides
    wrong = 0
    for c, (atoms, v) in hand.items():
        w = volume_of(other, to[c], [to[k] for k in atoms[:3]]) if len(atoms) == 4 and to[c] in other and {to[k] for k in atoms} == set(other[to[c]][0]) else None
        wrong += w is not None and v * w < 0
    for (i, j), (a, b, v) in side.items():
        p, q = to[i], to[j]
        if pair(p, q) in across:
            x, y, w = across[pair(p, q)]
            x, y = (x, y) if p < q else (y, x)
            wrong += x == to[a] and y == to[b] and v * w < 0
    return wrong


def possible_steps(R, P, labels=(None, None), most=24):
    """The ways to get from R to P with the fewest changes of bonds, P in the order of the atoms of R."""
    if Counter(R.el) != Counter(P.el):
        raise InputError(difference(R, P))
    same = R.el == P.el
    direct = (sorted(set(R.sigma) - set(P.sigma)), sorted(set(P.sigma) - set(R.sigma))) if same else None
    a, b, found, skipped = bond_changes(R, P, labels)
    fewest = min((len(x[0][0]) + len(x[1][0]) for x in found), default=None)
    if same and R.given and P.given and (fewest is None or sum(map(len, direct)) <= fewest):
        return [Step(R, P.take(range(P.n)), *direct, skipped=skipped)]                                      # the user numbered both alike
    if fewest is None:
        if same and sum(map(len, direct)) <= 12:
            return [Step(R, P.take(range(P.n)), *direct, skipped=skipped)]
        raise InputError('Reactant and product differ by too many bonds to tell which atom becomes which. Give them with the same order of the atoms, or add an intermediate.')
    out, sides = {}, shown(R) + shown(P) if R.xyz is not None and P.xyz is not None else None
    for sets_a, sets_b in found:
        for ga in sets_a[:12]:
            for gb in sets_b[:12]:
                na, nb = ([x for k, x in enumerate(g.bonds) if k not in gone] for g, gone in ((a, set(ga)), (b, set(gb))))
                ca, cb = a.colours([ga])[0].tolist(), b.colours([gb])[0].tolist()
                lost = [a.bonds[k] for k in ga]
                ways = matchings(neighbours(R.n, na), neighbours(P.n, nb), ca, cb, 200 if R.given and P.given else 60)
                for to in ways:
                    back = {j: i for i, j in enumerate(to)}
                    made = [pair(back[i], back[j]) for i, j in (b.bonds[k] for k in gb)]
                    key = only(lost, made)
                    cost = strain(R, P, to) if R.given and P.given else turned_by(sides, to)
                    if key not in out or cost < out[key][0] - 1e-9:
                        out[key] = cost, to
            if len(out) > 400:
                break
    for key, value in mobile(R, P, labels, fewest).items():
        out.setdefault(key, value)
    if not out:
        raise InputError('It could not be told which atom becomes which. Give both sides with the same order of the atoms, or add an intermediate.')
    steps = []
    for (lost, made), (cost, to) in sorted(out.items(), key=lambda x: (x[1][0] if R.given and P.given else 0, len(x[0][0]) + len(x[0][1])))[:most * 4]:
        touched = {x for y in lost + made for x in y}
        steps.append(Step(R, P.take(place_ends(R, P, to, touched)), lost, made, skipped))
    return steps


def only(lost, made):
    """The bonds that really change: one that breaks and forms again does not count."""
    return tuple(sorted(set(lost) - set(made))), tuple(sorted(set(made) - set(lost)))


def mobile(R, P, labels, fewest):
    """More ways, for which hydrogens on O, N and S do not count: they move by themselves. Without them the hydrolysis of an ester by
    hydroxide would always break the bond to the alkyl group, which saves one proton transfer."""
    sides = []
    for m, lab in ((R, labels[0]), (P, labels[1])):
        near = neighbours(m.n, m.sigma)
        loose = {h for h in range(m.n) if m.el[h] == 'H' and (not near[h] or len(near[h]) == 1 and m.el[near[h][0]] in ('O', 'N', 'S', 'F', 'Cl', 'Br', 'I'))}
        keep = [a for a in range(m.n) if a not in loose]
        at = {a: k for k, a in enumerate(keep)}
        small = Mol([m.el[a] for a in keep], None, [(at[i], at[j]) for i, j in m.sigma if i in at and j in at], 0)
        sides.append((small, keep, {a: sorted(h for h in near[a] if h in loose) for a in keep}, [h for h in loose if not near[h]], [lab[a] for a in keep] if lab else None))
    (a, ka, ha, fa, la), (b, kb, hb, fb, lb) = sides
    if Counter(a.el) != Counter(b.el) or fa or fb or len(ka) == R.n:
        return {}
    ga, gb, found, _ = bond_changes(a, b, (la, lb), 2)
    out = {}
    for sets_a, sets_b in found:
        for x, y in itertools.product(sets_a[:12], sets_b[:12]):
            na, nb = ([e for k, e in enumerate(g.bonds) if k not in gone] for g, gone in ((ga, set(x)), (gb, set(y))))
            for way_ in matchings(neighbours(a.n, na), neighbours(b.n, nb), ga.colours([x])[0].tolist(), gb.colours([y])[0].tolist(), 60):
                to, give, take = [None] * R.n, [], []
                for i, j in enumerate(way_):
                    to[ka[i]] = kb[j]
                    one, two = ha[ka[i]], hb[kb[j]]
                    for h, g in zip(one, two):
                        to[h] = g
                    give += [(ka[i], h) for h in one[len(two):]]
                    take += [(ka[i], g) for g in two[len(one):]]
                if len(give) != len(take) or len(give) > 3:
                    continue
                back = {j: i for i, j in enumerate(way_)}
                lost = [pair(ka[i], ka[j]) for i, j in (ga.bonds[k] for k in x)]
                made = [pair(ka[back[i]], ka[back[j]]) for i, j in (gb.bonds[k] for k in y)]
                if len(lost) + len(made) > fewest + 2:
                    continue
                for order in itertools.permutations(take):
                    full = list(to)
                    for (_, h), (_, g) in zip(give, order):
                        full[h] = g
                    key = only(lost + [pair(d, h) for d, h in give], made + [pair(h, t) for (_, h), (t, _) in zip(give, order)])
                    if key not in out:
                        out[key] = (strain(R, P, full) if R.given and P.given else 0.), full
        if len(out) > 200:
            break
    return out


def strain(R, P, to):
    """How differently two structures place their atoms, by the distances between them."""
    heavy = [i for i in range(R.n) if R.el[i] != 'H'] or list(range(R.n))
    x, y = distances(R.xyz[heavy]), distances(P.xyz[[to[i] for i in heavy]])
    return float((((x - y) / (1 + np.minimum(x, y))) ** 2).sum())




def difference(R, P):
    """What to say when the two sides do not have the same atoms."""
    a, b = Counter(R.el), Counter(P.el)
    more, less = formula(list((a - b).elements())), formula(list((b - a).elements()))
    side = ['the product side lacks ' + more] if more else []
    side += ['the reactant side lacks ' + less] if less else []
    return 'Both sides need the same atoms: %s.' % ' and '.join(side)


# ---------------------------------------------------------------- shapes
# Structures for the start of a calculation come from a simple field of distances: bonds and angles as in the given structures, a floor
# under all other distances, and volumes that keep centres flat or keep their handedness. Quantum chemistry does the rest.

LENGTH = {('C', 'H'): (1.09,), ('H', 'O'): (.965,), ('H', 'N'): (1.015,), ('H', 'S'): (1.345,), ('H', 'P'): (1.42,), ('H', 'H'): (.742,), ('C', 'C'): (1.53, 1.335, 1.205),
          ('C', 'N'): (1.46, 1.285, 1.155), ('C', 'O'): (1.425, 1.215, 1.13), ('O', 'P'): (1.61, 1.49), ('O', 'S'): (1.60, 1.45), ('C', 'S'): (1.81, 1.63), ('N', 'N'): (1.42, 1.25, 1.1),
          ('N', 'O'): (1.40, 1.215), ('O', 'O'): (1.45, 1.21), ('C', 'F'): (1.36,), ('C', 'Cl'): (1.78,), ('Br', 'C'): (1.94,), ('C', 'I'): (2.14,), ('S', 'S'): (2.05,), ('C', 'P'): (1.84,),
          ('C', 'Si'): (1.87,), ('H', 'Si'): (1.48,), ('B', 'H'): (1.2,), ('B', 'C'): (1.57,), ('B', 'O'): (1.38,), ('Cl', 'H'): (1.28,), ('Br', 'H'): (1.42,), ('F', 'H'): (.92,), ('H', 'I'): (1.61,)}


def usual_length(m, i, j, near):
    """The bond length to expect in a structure without coordinates."""
    a, b = sorted((m.el[i], m.el[j]))
    order = min(m.order.get(pair(i, j), 1), 3)
    table = LENGTH.get((a, b), ())
    if order <= len(table):
        d = table[order - 1]
    else:
        d = sum((SINGLE, DOUBLE, TRIPLE)[order - 1].get(e, SINGLE.get(e, 1.5)) for e in (a, b))
    if order == 1 and 'H' not in (a, b):
        flat = {k: any(m.order[pair(k, x)] > 1 for x in near[k]) for k in (i, j)}
        if flat[i] and flat[j]:
            d -= .06                                            # between two double bonds
        elif any(m.q[k] < 0 and not flat[k] and flat[x] for k, x in ((i, j), (j, i))):
            d -= .09                                            # a charge that is spread out, as in a carboxylate
    return d


def ring_through(near, a, c, b, most=7):
    """Size of the smallest ring that contains the angle a-c-b, or 0."""
    level, seen, size = {a}, {a, c}, 2
    while level and size < most:
        size += 1
        if any(b in near[x] for x in level):
            return size
        level = {y for x in level for y in near[x] if y not in seen}
        seen |= level
    return 0


def usual_angle(m, a, c, b, near):
    """The angle to expect at c, in degrees."""
    e, k = m.el[c], len(near[c])
    pi = sum(m.order[pair(c, x)] - 1 for x in near[c])
    beside = any(m.order[pair(x, y)] > 1 for x in near[c] for y in near[x] if y != c)
    size = ring_through(near, a, c, b)
    if size == 3:
        return 60.
    if size == 4:
        return 89.
    flat = pi == 1 or m.q[c] > 0 and k == 3 and e in 'CB' or e == 'B' and k == 3 or e == 'N' and k == 3 and beside
    if k > 4:
        return 0.
    if pi >= 2 and e in 'CN' and k == 2:
        return 180.
    if size == 5:
        return 108. if flat else 104.
    if flat:
        return 120. if k == 3 else 117.
    if e in ('S', 'Se', 'P') and k < 4 and not pi:
        return 100.
    if e == 'O' and k == 2:
        return 104.5 if m.el[a] == m.el[b] == 'H' else 116. if beside and 'H' not in (m.el[a], m.el[b]) else 109.
    small = any(ring_through(near, x, c, y) == 3 for x in near[c] for y in near[c] if x < y)
    return 117. if small else 109.5


def third_side(a, b, angle):
    return math.sqrt(a * a + b * b - 2 * a * b * math.cos(math.radians(angle)))


class Field:
    """Distances to hold, floors and ceilings, and volumes. E = k (lo - d)^2 below lo and k (d - hi)^2 above hi."""

    def __init__(self, n):
        self.n, self.held, self.more, self.volumes = n, {}, [], []

    def hold(self, i, j, d, k):
        self.held[pair(i, j)] = d, d, k

    def between(self, i, j, lo, hi, k):
        self.more.append((i, j, lo, hi, k))

    def volume(self, c, a, b, d, lo, hi, k):
        self.volumes.append((c, a, b, d, lo, hi, k))

    def arrays(self):
        rows = [(i, j) + v for (i, j), v in self.held.items()] + self.more
        r = np.array(rows, float).reshape(-1, 5)
        self.i, self.j, self.lo, self.hi, self.k = r[:, 0].astype(int), r[:, 1].astype(int), r[:, 2], r[:, 3], r[:, 4]
        v = np.array(self.volumes, float).reshape(-1, 7)
        self.v, self.vlo, self.vhi, self.vk = v[:, :4].astype(int), v[:, 4], v[:, 5], v[:, 6]
        return self.some(np.arange(len(r)))

    def some(self, rows):
        """The same field with these distances alone. `sums` says how to add up their forces for every atom."""
        f = copy.copy(self)
        f.i, f.j, f.lo, f.hi, f.k = self.i[rows], self.j[rows], self.lo[..., rows], self.hi[..., rows], self.k[..., rows]
        f.sums = [(o, *np.unique(at[o], return_index=True), sign) for at, sign in ((f.i, 1), (f.j, -1)) for o in (np.argsort(at, kind='stable'),)]
        return f

    def near(self, x, room):
        """The same field without the floors that no pair can touch as long as no distance changes by more than `room`."""
        e = x[:, self.i] - x[:, self.j]
        return self.some(np.flatnonzero((np.atleast_2d(self.hi).min(0) < 99) | (np.sqrt((e * e).sum(-1).min(0)) < np.atleast_2d(self.lo).max(0) + room)))

    def energy(self, x):
        """Energies and forces for a stack of structures, shape (structures, atoms, 3)."""
        e = x[:, self.i] - x[:, self.j]
        d = np.sqrt((e * e).sum(-1)) + 1e-9
        off = np.minimum(d - self.lo, 0) + np.maximum(d - self.hi, 0)
        total = (self.k * off * off).sum(-1)
        pull, force = (-2 * self.k * off / d)[..., None] * e, np.zeros_like(x)
        for order, atoms, first, sign in self.sums:
            force[:, atoms] += sign * np.add.reduceat(pull[:, order], first, axis=1)
        if len(self.v):
            c = x[:, self.v[:, 0]]
            a, b, g = (x[:, self.v[:, m]] - c for m in (1, 2, 3))
            fa, fb, fg = np.cross(b, g), np.cross(g, a), np.cross(a, b)
            v = (a * fa).sum(-1)
            off = np.minimum(v - self.vlo, 0) + np.maximum(v - self.vhi, 0)
            total = total + (self.vk * off * off).sum(-1)
            pull = (-2 * self.vk * off)[..., None]
            for m, f in ((1, fa), (2, fb), (3, fg), (0, -(fa + fb + fg))):
                np.add.at(force, (slice(None), self.v[:, m]), pull * f)
        return total, force


def relax(x, field, steps=500, soft=.02):
    """Follow the forces to the nearest rest position (FIRE), many structures at once. Gives structures and energies."""
    x = np.array(x, float)
    v, dt, a, good = np.zeros_like(x), np.full(len(x), .008), np.full(len(x), .1), np.zeros(len(x), int)
    room, at, some = 1.5, x, field.near(x, 1.5)
    e, f = some.energy(x)
    for _ in range(steps):
        power = (f * v).sum((1, 2))
        up = power > 0
        good = np.where(up, good + 1, 0)
        fast = good > 5
        dt = np.where(up, np.where(fast, np.minimum(dt * 1.1, .035), dt), dt * .5)
        fn, vn = np.sqrt((f * f).sum((1, 2))) + 1e-12, np.sqrt((v * v).sum((1, 2)))
        v = np.where(up[:, None, None], (1 - a[:, None, None]) * v + (a * vn / fn)[:, None, None] * f, 0.)
        a = np.where(up, np.where(fast, a * .99, a), .1)
        v = v + dt[:, None, None] * f
        move = dt[:, None, None] * v
        size = np.sqrt((move * move).sum(-1)).max(1)
        x = x + move * np.minimum(1, .15 / (size + 1e-12))[:, None, None]
        if np.abs(x - at).max() > room / 4:                     # two atoms have come closer by less than room
            at, some = x, field.near(x, room)
        e, f = some.energy(x)
        if np.sqrt((f * f).sum(-1)).max() < soft * 50:
            break
    return x, e


def floors(field, el, near, skip=(), acceptors=None):
    """Keep all atoms that are not held at a distance."""
    n = len(el)
    first = [set(x) for x in near]
    second = [{z for y in near[a] for z in near[y]} - first[a] - {a} for a in range(n)]
    third = [{z for y in second[a] for z in near[y]} - first[a] - second[a] - {a} for a in range(n)]
    polar = {h for h in range(n) if el[h] == 'H' and any(el[x] in ('O', 'N', 'F') for x in near[h])}
    for i in range(n):
        for j in range(i + 1, n):
            if j in first[i] or (i, j) in field.held or (i, j) in skip:
                continue
            if j in second[i]:                                  # no usual angle, as in PF5: at least 70 degrees
                sides = [[field.held[pair(c, k)][0] for k in (i, j)] for c in first[i] & first[j] if pair(c, i) in field.held and pair(c, j) in field.held]
                if sides:
                    field.between(i, j, min(third_side(a, b, 70.) for a, b in sides), 99, 60)
                continue
            r = VDW.get(el[i], 1.9) + VDW.get(el[j], 1.9)
            bridge = i in polar and el[j] in ('O', 'N', 'F', 'Cl', 'Br', 'S') or j in polar and el[i] in ('O', 'N', 'F', 'Cl', 'Br', 'S')
            if j in third[i]:
                field.between(i, j, .72 * r, 99, 60)
                field.between(i, j, .87 * r, 99, 3)
            else:
                field.between(i, j, (.64 if bridge else .8) * r, 99, 40)
                field.between(i, j, (.68 if bridge else .97) * r, 99, 2)


def length_in(m, i, j, near, sources):
    b = pair(i, j)
    found = [float(np.linalg.norm(s.xyz[i] - s.xyz[j])) for s in sources if s.order.get(b) == m.order[b]]
    return sum(found) / len(found) if found else usual_length(m, i, j, near)


def around(m, c, near):
    """What a centre is bonded to, to find the same centre in another structure."""
    return tuple(sorted((x, m.order[pair(c, x)]) for x in near[c]))


def side_in(m, a, c, b, near, sources):
    """The distance between two neighbours of c, or None if any distance will do."""
    ring = ring_through(near, a, c, b, 4)
    found = [float(np.linalg.norm(s.xyz[a] - s.xyz[b])) for s, sn in sources if around(s, c, sn) == around(m, c, near) and ring_through(sn, a, c, b, 4) == ring]
    if found:
        return sum(found) / len(found)
    angle = usual_angle(m, a, c, b, near)
    only = [s for s, _ in sources]
    return third_side(length_in(m, a, c, near, only), length_in(m, c, b, near, only), angle) if angle else None


def keep_shape(field, m, sources, x0=None):
    """Bonds, angles, double bonds and handedness of a structure, as in the sources where they have the same piece, otherwise usual values."""
    near = neighbours(m.n, m.sigma)
    sources = [(s, neighbours(s.n, s.sigma)) for s in sources if s.xyz is not None]
    only = [s for s, _ in sources]
    for i, j in m.sigma:
        field.hold(i, j, length_in(m, i, j, near, only), 300)
    for c in range(m.n):
        for a, b in itertools.combinations(sorted(near[c]), 2):
            if pair(a, b) not in field.held:
                d = side_in(m, a, c, b, near, sources)
                if d:
                    field.hold(a, b, d, 60)
        same = [s for s, sn in sources if around(s, c, sn) == around(m, c, near)]
        if len(near[c]) == 3:
            pi = sum(m.order[pair(c, x)] - 1 for x in near[c])
            v = volume(same[0].xyz, c, near[c]) if same else 0. if pi or m.q[c] > 0 and m.el[c] == 'C' else None
            if v is not None:
                field.volume(c, *near[c], v, v, 3)
        elif len(near[c]) == 4:
            bonded = [s for s, sn in sources if set(sn[c]) == set(near[c]) and c not in s.free] or same
            if bonded:
                v = volume(bonded[0].xyz, c, near[c])
                field.volume(c, *near[c][:3], *sorted((.75 * v, 1.25 * v)), 3)
    for c, (three, v) in m.hand.items():
        three = three[:3]
        if set(three) <= set(near[c]) and len(near[c]) == 4:
            field.volume(c, *three, *sorted((.75 * v, 1.25 * v)), 5)
    for (i, j), order in m.order.items():
        a, b = [x for x in near[i] if x != j], [x for x in near[j] if x != i]
        if order == 2 and 0 < len(a) < 3 and 0 < len(b) < 3 and not set(a) & set(b):
            every = list(itertools.product(a, b))
            pairs = [x for x in every if pair(*x) not in field.held]
            same = next((s for s, sn in sources if around(s, i, sn) == around(m, i, near) and around(s, j, sn) == around(m, j, near) and not any(pair(*x) in s.order for x in pairs)), None)
            if same:
                flat = [float(np.linalg.norm(same.xyz[p] - same.xyz[q])) for p, q in pairs]
            elif x0 is not None or (i, j) in m.side:            # the nearer of the two flat arrangements, or the one that is known
                both = [{(p, q): flat_distance(field, x0, p, i, j, q, side * (1 if p == a[0] else -1) * (1 if q == b[0] else -1)) for p, q in every} for side in (1, -1)]
                if (i, j) in m.side:
                    p, q, side = m.side[i, j]
                    flat = both[0 if side * (1 if p == a[0] else -1) * (1 if q == b[0] else -1) > 0 else 1]
                else:                                           # in a small ring the bonded pair says which
                    flat = min(both, key=lambda d: sum(9 * abs(v - field.held[pair(*x)][0]) if pair(*x) in field.held else abs(v - float(np.linalg.norm(x0[x[0]] - x0[x[1]]))) for x, v in d.items()))
                flat = [flat[x] for x in pairs]
            else:
                flat = []
            for (p, q), d in zip(pairs, flat):
                if d:
                    field.hold(p, q, d, 60)
    return near


def flat_distance(field, x, a, i, j, b, side):
    """The distance a-b in the flat arrangement a-i=j-b with both on one side (1) or on opposite sides (-1); None if the other distances are not known."""
    near = [(a, i), (i, j), (j, b), (a, j), (i, b)]
    if x is None and any(pair(*p) not in field.held for p in near):
        return None
    ai, ij, jb, aj, ib = (field.held[pair(p, q)][0] if pair(p, q) in field.held else float(np.linalg.norm(x[p] - x[q])) for p, q in near)
    ca, cb = (ai ** 2 + ij ** 2 - aj ** 2) / (2 * ai * ij), (jb ** 2 + ij ** 2 - ib ** 2) / (2 * jb * ij)
    ca, cb = max(-1, min(1, ca)), max(-1, min(1, cb))
    pa, pb = np.array([ai * ca, ai * math.sqrt(1 - ca * ca)]), np.array([ij - jb * cb, jb * math.sqrt(1 - cb * cb)])
    return float(np.linalg.norm(pa - pb * [1, side]))


def contact(m, i, j):
    """How near two atoms come that are about to bond."""
    if 'H' in (m.el[i], m.el[j]):
        h, x = (i, j) if m.el[i] == 'H' else (j, i)
        donor = next((b[0] if b[1] == h else b[1] for b in m.sigma if h in b), None)
        return 1.95 if donor is not None and m.el[donor] in ('O', 'N', 'F', 'Cl', 'Br', 'S') and m.el[x] in ('O', 'N', 'F', 'S', 'Cl', 'Br') else 2.5
    return .95 * (VDW.get(m.el[i], 1.9) + VDW.get(m.el[j], 1.9))


def end_field(step, which, x=None):
    """The field of the reactant ('R') or product ('P') with the reacting atoms near each other."""
    m, pairs = (step.R, step.made) if which == 'R' else (step.P, step.broken)
    f = Field(m.n)
    near = keep_shape(f, m, [m] if m.xyz is not None else [s for s in (step.R, step.P) if s.xyz is not None], x)
    for i, j in pairs:
        f.between(i, j, 0, contact(m, i, j), 6)
    floors(f, m.el, near)
    return f.arrays()


HOP = {4: 112., 5: 138., 6: 155.}                               # angle at a hydrogen on its way, by the size of the ring it closes


def middle_field(step, at):
    """The field of the transition state: what stays lies between reactant and product, and the changing bonds have the lengths in `at`."""
    R, P, el, n = step.R, step.P, step.el, step.n
    f, ends = Field(n), [m for m in (R, P) if m.xyz is not None]
    nr, np_ = step.near, step.after
    both = [b for b in R.sigma if b in P.order]
    joint = neighbours(n, both + step.changed)
    rs, ps = [(m, k) for m, k in ((R, nr), (P, np_)) if m.xyz is not None], None
    size = {b: length_in(m, *b, k, ends) for m, k in ((R, nr), (P, np_)) for b in m.sigma}
    for b in both:
        f.hold(*b, (length_in(R, *b, nr, [m for m in ends if m is R]) + length_in(P, *b, np_, [m for m in ends if m is P])) / 2, 300)
    for b in step.changed:
        f.hold(*b, at[b], 300)
    broken, made = set(step.broken), set(step.made)
    angle = lambda m, near, a, c, b: math.degrees(math.acos(max(-1, min(1, (size[pair(a, c)] ** 2 + size[pair(c, b)] ** 2 - (side_in(m, a, c, b, near, rs) or 0) ** 2)
                                                                     / (2 * size[pair(a, c)] * size[pair(c, b)])))))
    for c in range(n):
        for a, b in itertools.combinations(sorted(joint[c]), 2):
            if pair(a, b) in f.held:
                continue
            ca, cb = pair(a, c), pair(c, b)
            la, lb = f.held[ca][0], f.held[cb][0]
            moving = [x for x in (ca, cb) if x in broken or x in made]
            if not moving:
                x, y = side_in(R, a, c, b, nr, rs), side_in(P, a, c, b, np_, rs)
                if x and y:
                    f.hold(a, b, (x + y) / 2, 60)
            elif len(moving) == 1:                              # an arriving or a leaving atom against one that stays
                m, near = (R, nr) if moving[0] in broken else (P, np_)
                other = P if m is R else R
                t = angle(m, near, a, c, b)
                if len(neighbours(n, other.sigma)[c]) < len(near[c]):
                    t = (t + 95) / 2                            # it comes from above the plane
                f.hold(a, b, third_side(la, lb, t), 12)
            elif el[c] == 'H':
                loop = step.ring() if a in step.touched and b in step.touched else None
                f.hold(a, b, third_side(la, lb, HOP.get(len(loop), 172.) if loop else 172.), 10)
            elif len({x in broken for x in moving}) == 2:       # one leaves while the other arrives
                four = len(nr[c]) > 3 or el[c] in ('P', 'S', 'Si')
                small = ring_through(joint, a, c, b)
                f.hold(a, b, third_side(la, lb, {3: 75., 4: 95., 5: 120., 6: 145.}.get(small, 172.) if four else 100.), 14 if four else 5)
            else:
                m, near = (R, nr) if moving[0] in broken else (P, np_)
                f.hold(a, b, third_side(la, lb, angle(m, near, a, c, b)), 8)
        stay = [x for x in joint[c] if pair(x, c) not in broken and pair(x, c) not in made]
        moving = [x for x in joint[c] if x not in stay]
        if len(stay) == 3 and (rs or True):
            vs = [volume(m.xyz, c, stay) for m, _ in rs]
            if len(vs) == 2 and c not in R.free | P.free:
                f.volume(c, *stay, sum(vs) / 2, sum(vs) / 2, 3)
            elif vs and not moving:
                f.volume(c, *stay, *sorted((.7 * vs[0], 1.3 * vs[0])), 3)
        if len(stay) == 4 and rs:                               # the side with these four neighbours alone says how they stand
            alone = next((m for m, near in ((R, nr), (P, np_)) if len(near[c]) == 4 and c not in m.free and (m.xyz is not None or c in m.hand) and not (m is P and not P.given and c in R.free)), None)
            m = next((m for m, _ in rs if c not in m.free), rs[0][0])
            v = volume_of(alone.hand, c, stay[:3]) or 0 if alone is not None and alone.xyz is None else volume((alone or m).xyz, c, stay)
            if v:
                f.volume(c, *stay[:3], *sorted((.75 * v, 1.25 * v)), 3)
        if len(stay) >= 2:                                      # the side from which an atom comes or goes
            for x in moving:
                m, near = (R, nr) if pair(x, c) in broken else (P, np_)
                if m.xyz is not None and len(near[c]) == 4 and c not in m.free and not (m is P and not P.given and c in R.free):
                    v = volume(m.xyz, c, (x,) + tuple(stay[:2]))
                elif m.xyz is None and len(near[c]) == 4:
                    v = volume_of(m.hand, c, (x,) + tuple(stay[:2])) or 0
                else:
                    continue
                if abs(v) > .5:
                    f.volume(c, x, *stay[:2], *((.4 * v, 9e9) if v > 0 else (-9e9, .4 * v)), 3)
    for i, j in both:
        if R.order[i, j] + P.order[i, j] >= 3 and len(joint[i]) < 5 and len(joint[j]) < 5:
            m, near = (R, nr) if R.order[i, j] >= P.order[i, j] else (P, np_)
            if m.xyz is not None:
                for a, b in itertools.product([x for x in near[i] if x != j], [x for x in near[j] if x != i]):
                    if a != b and pair(a, b) not in f.held and pair(a, i) in f.held and pair(j, b) in f.held:
                        f.hold(a, b, float(np.linalg.norm(m.xyz[a] - m.xyz[b])), 12 if R.order[i, j] == P.order[i, j] else 5)
    floors(f, el, joint)
    return f.arrays()


def turned(rng):
    """A random rotation."""
    q = rng.normal(size=4)
    w, x, y, z = q / np.linalg.norm(q)
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)], [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
                     [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]])


def kicked(x, m, rng):
    """The same molecules with other turns around their single bonds."""
    near, x = neighbours(m.n, m.sigma), x.copy()
    for (i, j), order in m.order.items():
        if order == 1 and len(near[i]) > 1 and len(near[j]) > 1 and not any(ring_through(near, a, i, j, 99) for a in near[i] if a != j):
            side, seen = [j], {i, j}
            for a in side:
                for b in near[a]:
                    if b not in seen:
                        seen.add(b)
                        side.append(b)
            u = x[j] - x[i]
            u /= np.linalg.norm(u)
            t = rng.uniform(-np.pi, np.pi)
            p = x[side] - x[i]
            x[side] = x[i] + p * math.cos(t) + np.cross(u, p) * math.sin(t) + np.outer(p @ u, u) * (1 - math.cos(t))
    return x


def starts(step, count, rng):
    """Structures to begin the search for the transition state with: the given ones, and others with turned bonds and molecules."""
    out = []
    ends = [(m, pairs) for m, pairs in ((step.R, step.made), (step.P, step.broken)) if m.xyz is not None]
    for m, pairs in ends:
        if len(m.parts) == 1 or m.given:
            out.append(m.xyz)
    while len(out) < count:
        m, pairs = ends[len(out) % len(ends)]
        x = kicked(m.xyz, m, rng) if rng.random() < .8 else m.xyz.copy()
        parts = sorted(m.parts, key=lambda p: -len(p))
        done = set(parts[0])
        x[parts[0]] -= x[parts[0]].mean(0)
        left = parts[1:]
        while left:                                             # bring the others next to the atoms they react with
            part = next((p for p in left if any((i in p) != (j in p) and (i in done or j in done) for i, j in pairs)), left[0])
            left.remove(part)
            link = [(i, j) if i in done else (j, i) for i, j in pairs if (i in done) != (j in done) and (i in part or j in part)]
            y = (x[part] - x[part].mean(0)) @ turned(rng).T
            if link:
                a, b = link[int(rng.integers(len(link)))]
                away = rng.normal(size=3)
                away /= np.linalg.norm(away)
                y += x[a] + 3. * away - y[part.index(b)]
            else:
                y += rng.normal(size=3) * 4
            x[part] = y
            done |= set(part)
        out.append(x)
    return np.array(out)


def boat(step, x):
    """What a [3,3] shift pays for a boat instead of a chair in every structure (kcal/mol); 0 for other steps."""
    loop = step.ring() if len(step.broken) == len(step.made) == 1 and not step.hops() else None
    if not loop or len(loop) != 6 or set(step.broken[0]) & set(step.made[0]):
        return np.zeros(len(x))
    y, j = x[:, loop] - x[:, loop].mean(1, keepdims=True), np.arange(6) * np.pi / 3                             # Cremer and Pople
    up = np.cross(*((y * f(j)[:, None]).sum(1) for f in (np.sin, np.cos)))
    z = np.einsum('kad,kd->ka', y, up / np.linalg.norm(up, axis=1)[:, None])
    chair, other = (z * (-1.) ** np.arange(6)).sum(1) ** 2, 2 * ((z * np.cos(2 * j)).sum(1) ** 2 + (z * np.sin(2 * j)).sum(1) ** 2)
    return 5. * other / (chair + other)


WRONG_SIDE = 12.                                                # kcal/mol for a guess with the wrong handedness, so that one with the right handedness goes first


def middles(step, at, count=24, seed=3, keep=3):
    """Guesses for the transition state, the least strained first: structures and strain energies (kcal/mol, rough)."""
    rng, field = np.random.default_rng(seed), middle_field(step, at)
    x, e = relax(starts(step, count, rng), field, 350)
    e = e + boat(step, x) + [WRONG_SIDE * wrong_sides(step, y) for y in x]
    order = np.argsort(e, kind='stable')
    given = [k for k in range(sum(m.xyz is not None and (len(m.parts) == 1 or m.given) for m in (step.R, step.P))) if (step.R, step.P)[k].given] if step.R.given else []
    near = [k for k in given if e[k] < e[order[0]] + 4]         # the arrangement of the user goes first if it is as good
    order = near + [k for k in order if k not in near]
    out = []
    for k in order[:10]:
        if len(out) < keep and all(np.sqrt(((superpose(y, x[k]) - y) ** 2).sum(-1).mean()) > .35 for y, _ in out):
            out.append((x[k], float(e[k])))
    y, e = relax(np.array([x for x, _ in out]), field, 500, .004)
    e = e + boat(step, y) + [WRONG_SIDE * wrong_sides(step, z) for z in y]
    first = [0] if near else []
    return [(y[k], float(e[k])) for k in first + [k for k in np.argsort(e, kind='stable') if k not in first]]


def relabelled(step):
    """The same step with the two hydrogens of a reacting CH2 exchanged in the product. If no structure of the user says which is which, any choice is
    right, but it decides between chair and boat and on which side a bond forms."""
    m = step.P
    if m.xyz is None or m.given:
        return
    twins = [t for t in ([h for h in step.after[c] if m.el[h] == 'H' and h not in step.touched] for c in sorted(step.touched)) if len(t) == 2][:3]
    for k in range(1, len(twins) + 1):
        for some in itertools.combinations(twins, k):
            xyz = m.xyz.copy()
            for a, b in some:
                xyz[[a, b]] = xyz[[b, a]]
            yield Step(step.R, Mol(m.el, xyz, m.sigma, m.charge, None, m.title, m.free, False), step.broken, step.made)


def way(step, x, images=21):
    """Reactant, transition state and product that go into each other smoothly, and structures between them."""
    ends, half = [], images // 2
    for which in 'RP':
        m, pairs = (step.R, step.made) if which == 'R' else (step.P, step.broken)
        close = m.xyz is not None and m.given and all(np.linalg.norm(m.xyz[i] - m.xyz[j]) < 4.2 for i, j in pairs)
        y = m.xyz if close else relax(x[None], end_field(step, which, x), 600, .004)[0][0]
        if not close and m.xyz is not None and wrong_sides(step, y, m):            # it does not find its handedness by itself: start from the structure that has it
            z = relax(superpose(x, m.xyz)[None], end_field(step, which, m.xyz), 600, .004)[0][0]
            y = z if wrong_sides(step, z, m) < wrong_sides(step, y, m) else y
        ends.append(superpose(x, y))
    i, j = np.triu_indices(step.n, 1)
    dist = [np.linalg.norm(y[i] - y[j], axis=1) for y in (ends[0], x, ends[1])]
    s = np.linspace(0, 1, half + 1)[:, None]
    want = np.concatenate([dist[0] * (1 - s) + dist[1] * s, (dist[1] * (1 - s) + dist[2] * s)[1:]])
    start = np.concatenate([ends[0] * (1 - s[..., None]) + x * s[..., None], (x * (1 - s[..., None]) + ends[1] * s[..., None])[1:]])
    f = Field(step.n)
    for a, b in zip(i, j):
        f.hold(a, b, 0, 0)
    f = f.arrays()
    f.lo = f.hi = want
    f.k = 60 / np.minimum(want, 6) ** 3
    y, _ = relax(start, f, 160)
    y[0], y[half], y[-1] = ends[0], x, ends[1]
    for k in range(1, len(y)):
        y[k] = superpose(y[k - 1], y[k])
    return y


# ---------------------------------------------------------------- how stable a structure is, roughly
# Only to rank mechanisms. The neutral molecule is a sum of pieces (bonds, rings, groups); every charge counts with the pKa of its acid (water, pH 7).

BOND = {'C-C': (83, 146, 200), 'C-H': (99,), 'C-O': (85.5, 178, 256), 'H-O': (111,), 'C-N': (73, 147, 213), 'H-N': (93,), 'N-N': (39, 100, 226), 'N-O': (50, 145), 'O-O': (35, 119),
        'H-H': (104,), 'C-S': (66, 130), 'H-S': (87,), 'S-S': (60,), 'O-S': (80, 125), 'O-P': (92, 130), 'H-P': (77,), 'C-P': (65,), 'C-F': (116,), 'C-Cl': (91,), 'Br-C': (77,), 'C-I': (62,),
        'F-H': (136,), 'Cl-H': (103,), 'Br-H': (87.5,), 'H-I': (71,), 'O-Si': (108,), 'C-Si': (76,), 'H-Si': (76,), 'B-O': (125,), 'B-C': (89,), 'B-H': (93,), 'N-P': (69,), 'F-Si': (135,),
        'Cl-P': (78,), 'Cl-S': (61,), 'N-S': (60, 100), 'F-P': (117,), 'B-N': (90,), 'Cl-O': (50,), 'Br-Br': (46,), 'Cl-Cl': (58,), 'I-I': (36,), 'F-F': (38,)}
PK = 1.364                                                      # kcal/mol for one unit of pKa at 298 K
SIGN = {1: '-', 2: '=', 3: '#'}
TEXTBOOK = {'molecules': -7., 'ring3': 27.5, 'ring4': 26.5, 'ring5': 6., 'arene6': -36., 'arene5': -20., 'conjugated': -4., 'carbene': 30.}


def textbook(piece):
    """The value of a piece before anything was learned: average bond energies, strain of small rings, aromaticity."""
    m = re.fullmatch(r'([A-Z][a-z]?)([-=#])([A-Z][a-z]?)', piece)
    if not m:
        return TEXTBOOK.get(piece, 0.)
    row, order = BOND.get(m[1] + '-' + m[3], (70, 120, 170)), '-=#'.index(m[2]) + 1
    return -float(row[min(order, len(row)) - 1] + (45 * (order - len(row)) if order > len(row) else 0))


def value_of(piece):
    """The value of a piece as learned from the energies of real reactions (data/training.py), else the one from the textbook. Bonds of Br and I, which no
    learned reaction holds, move by as much as those of Cl."""
    known_ = library()['pieces']
    v = known_.get(piece)
    if v is None and re.search('Br|I(?![a-z])', piece) and re.fullmatch('[A-Z][a-z]?-[A-Z][a-z]?', piece):
        like = '-'.join(sorted(re.sub('Br|I(?![a-z])', 'Cl', piece).split('-')))
        if like in known_:
            return textbook(piece) + known_[like] - textbook(like)
    return textbook(piece) if v is None else v


def bond_energy(a, b, order):
    a, b = sorted((a, b))
    return -value_of(a + SIGN.get(order, '#') + b)


def dipoles(m, near):
    """Neighbours with opposite charges that belong together, as in nitro groups, azides and ylides: (minus, plus)."""
    out, used = [], set()
    for a in range(m.n):
        if m.q[a] > 0 and m.el[a] not in METALS:
            for x in sorted(near[a], key=lambda x: ('ONSC'.find(m.el[x]) % 9, x)):
                if m.q[x] < 0 and x not in used and a not in used and m.el[x] not in METALS:
                    out.append((x, a))
                    used |= {a, x}
    return out


def pieces(m, near, found, circles, pairs):
    """What a molecule is made of, for the sum."""
    out, in_ring = Counter(), set().union(*circles) if circles else set()
    pi = [sum(m.order[pair(a, x)] - 1 for x in near[a]) for a in range(m.n)]
    for (i, j), o in m.order.items():
        out[min(m.el[i], m.el[j]) + SIGN.get(o, '#') + max(m.el[i], m.el[j])] += 1
        if o == 1 and pi[i] and pi[j] and not any(i in r and j in r for r in circles):
            out['conjugated'] += 1
    for r in found:
        if len(r) < 6 and r not in circles:
            out['ring%d' % len(r)] += 1
    for r in circles:
        out['arene%d' % len(r)] += 1
    for a in range(m.n):
        if m.el[a] == 'C':
            double = [x for x in near[a] if m.order[pair(a, x)] == 2]
            if len(double) == 2:
                out['=C= ' + ''.join(sorted(m.el[x] for x in double))] += 1
            elif len(double) == 1 and a not in in_ring:
                y = m.el[double[0]]
                for x in near[a]:
                    if m.el[x] in ('N', 'O', 'S') and not pi[x] and m.q[x] <= 0:
                        out['%s on C=%s' % (m.el[x], 'O' if y == 'S' else y)] += 1
                    elif m.el[x] == 'H' and y in ('O', 'N'):
                        out['H on C=' + y] += 1
            if len(near[a]) == 2 and not pi[a] and not m.q[a] and not m.open[a]:
                out['carbene'] += 1
                for x in near[a]:
                    if m.el[x] in ('N', 'O') and not pi[x]:
                        out['carbene ' + m.el[x]] += 1
        if m.open[a]:
            out['radical ' + m.el[a]] += m.open[a]
    for x, a in pairs:
        out['%s(-)%s%s(+)' % (m.el[x], SIGN.get(m.order[pair(x, a)], '#'), m.el[a])] += 1
    return out


def rings(n, near, most=6):
    """All rings of three to six atoms."""
    out = set()
    for a in range(n):
        stack = [[a]]
        while stack:
            path = stack.pop()
            for x in near[path[-1]]:
                if x == a and len(path) > 2:
                    out.add(frozenset(path))
                elif x > a and x not in path and len(path) < most:
                    stack.append(path + [x])
    small = []
    for r in sorted(out, key=len):                              # no ring that is only the rim of two others
        if not any(len(r & s) > 2 and len(s) < len(r) and s != r for s in small):
            small.append(r)
    return small


def aromatic(m, near, found=None):
    """The rings with a closed circle of double bonds and lone pairs."""
    out = []
    for r in found if found is not None else rings(m.n, near):
        if len(r) in (5, 6):
            pi, pairs, flat = 0, 0, True
            for a in r:
                inside = sum(m.order[pair(a, x)] - 1 for x in near[a] if x in r)
                outside = sum(m.order[pair(a, x)] - 1 for x in near[a] if x not in r)
                if inside == 1:
                    pi += 1
                elif inside == 0 and outside == 0 and m.el[a] in ('N', 'O', 'S') and m.q[a] <= 0 or m.q[a] < 0 and not outside:
                    pairs += 1
                elif inside == 0 and outside == 1 and any(len([s for s in near[a] if s in q]) == 2 for q in (r,)) and any(
                        m.order[pair(a, x)] == 2 and any(x in q for q in out) for x in near[a] if x not in r):
                    pi += 1                                     # fused to a ring that is aromatic already
                else:
                    flat = False
            if flat and (len(r) == 6 and pi == 6 or len(r) == 5 and pi == 4 and pairs == 1):
                out.append(r)
    return out


def charges_of(m, near, circles, pairs):
    """Every charge that is not part of such a pair: (atom, sign, pKa, name). For a cation without a proton the pKa is that of its reaction with
    water, or of the loss of an alkyl group."""
    out, in_ring, paired = [], set().union(*circles) if circles else set(), {a for p in pairs for a in p}
    for a in range(m.n):
        q, e, nb = m.q[a], m.el[a], near[a]
        if not q or e in METALS or a in paired:
            continue
        H = [x for x in nb if m.el[x] == 'H']
        heavy = [x for x in nb if m.el[x] != 'H']
        multiple = {x: m.order[pair(a, x)] for x in nb}
        hetero = lambda c: sum(m.el[x] in ('O', 'N', 'S', 'F', 'Cl') for x in near[c])
        carbonyl = lambda c: any(m.el[x] in ('O', 'S') and m.order[pair(c, x)] == 2 for x in near[c])
        if q < 0:
            if e == 'O':
                x = heavy[0] if heavy else None
                if x is None:
                    p, name = (15.7, 'hydroxide') if H else (40, 'oxide')
                elif m.el[x] == 'C':
                    if carbonyl(x):
                        p, name = 4.6 if hetero(x) < 3 else 7., 'carboxylate'
                    elif x in in_ring:
                        p, name = 10., 'phenolate'
                    elif any(m.order[pair(x, y)] == 2 for y in near[x]):
                        y = next(y for y in near[x] if m.order[pair(x, y)] == 2)
                        spread = any(carbonyl(z) or m.el[z] == 'N' and m.q[z] > 0 for z in near[y] if z != x)
                        p, name = (5.5 if spread else 10.8) + (2.5 if hetero(x) > 1 else 0), 'enolate'          # of the enol, not of the ketone
                    else:
                        p, name = 16. - 2.2 * (hetero(x) - 1), 'alkoxide'
                elif m.el[x] == 'P':
                    minus = sorted(y for y in near[x] if m.q[y] < 0)
                    p, name = ((11., 14., 17.) if len(near[x]) == 5 else (1.6, 6.8, 12.2))[min(minus.index(a), 2)], 'phosphate'
                elif m.el[x] in ('S', 'Se'):
                    p, name = -2. if sum(m.el[y] == 'O' for y in near[x]) > 2 else 2., 'sulfonate'
                else:
                    p, name = {'N': 12., 'O': 11.6, 'Si': 13., 'B': 9.}.get(m.el[x], 10.), 'oxyanion'
            elif e in ('S', 'Se'):
                p, name = (6.6 if heavy and heavy[0] in in_ring else 3.4 if heavy and carbonyl(heavy[0]) else 10.3 if heavy else 7.), 'thiolate'
            elif e == 'N' and any(x in paired for x in heavy):
                p, name = 4.7, 'azide'
            elif e == 'N':
                acyl = sum(carbonyl(x) or m.el[x] == 'S' and len(near[x]) == 4 for x in heavy)
                p, name = (14.4 if a in in_ring else 36. if not acyl else 17. if acyl == 1 else 9.6), 'amide anion' if not acyl else 'deprotonated amide'
            elif e == 'C':
                triple = [x for x, o in multiple.items() if o == 3]
                near_plus = any(m.q[x] > 0 for x in heavy)
                p, name = (9.2, 'cyanide') if triple and m.el[triple[0]] == 'N' else (25., 'acetylide') if triple else (20., 'ylide') if near_plus else \
                    (44., 'vinyl anion') if any(o == 2 for o in multiple.values()) else (50., 'carbanion')
            elif e in ('F', 'Cl', 'Br', 'I'):
                p, name = {'F': 3.2, 'Cl': -7., 'Br': -9., 'I': -10.}[e], {'F': 'fluoride', 'Cl': 'chloride', 'Br': 'bromide', 'I': 'iodide'}[e]
            else:
                p, name = {'H': 36., 'P': 25., 'B': 0., 'Si': 30.}.get(e, 20.), {'H': 'hydride', 'B': 'borate'}.get(e, 'anion')
        else:
            double = [x for x, o in multiple.items() if o == 2]
            if e == 'O':
                if double:
                    c = double[0]
                    others = [x for x in near[c] if x != a and m.el[x] in ('O', 'N', 'S')]
                    if H:
                        p, name = (-.5 if any(m.el[x] == 'N' for x in others) else -6.5), 'protonated carbonyl'
                    else:
                        p, name = -12. + 7 * len(others), 'oxocarbenium ion'
                elif any(o == 3 for o in multiple.values()):
                    p, name = -20., 'acylium ion'
                else:
                    p, name = -1.7 if len(H) == 3 else -2.2 if len(H) == 2 else -3.5 if H else -6., 'oxonium ion'
            elif e == 'N':
                if a in in_ring:
                    p, name = (6.5 if H else 14.) if any(len(r) == 5 for r in circles if a in r) else (5.2 if H else 12.), 'aromatic cation'
                elif double:
                    c = double[0]
                    more = sum(m.el[x] == 'N' for x in near[c] if x != a)
                    p, name = ((7. + 3.2 * more if H else 6. + 4 * more), 'iminium ion') if m.el[c] == 'C' else (-3. if H else -12., 'diazenium ion')
                elif any(o == 3 for o in multiple.values()):
                    p, name = -10., 'nitrilium ion'
                else:
                    acyl, aryl = any(carbonyl(x) for x in heavy), any(x in in_ring for x in heavy)
                    p, name = (-8. if acyl else 4.6 if aryl else 9.2 if len(H) == 4 else 10.5) if H else 8., 'ammonium ion'
            elif e == 'C':
                k = sum(m.el[x] == 'C' for x in heavy)
                soft = sum(x in in_ring or any(m.order[pair(x, y)] == 2 for y in near[x] if y != a) for x in heavy)
                p, name = (-90., 'vinyl or aryl cation') if double else (min(-8., (-43., -37., -28., -15.5)[min(k, 3)] + 15. * min(soft, 1) + 6. * max(soft - 1, 0)), 'carbocation')
            elif e in ('S', 'Se', 'P'):
                p, name = (-7. if H else 4., 'sulfonium ion') if e != 'P' else (0. if H else 14., 'phosphonium ion')
            elif e == 'H':
                p, name = -60., 'bare proton'
            else:
                p, name = -30., 'cation'
        out.append((a, q, p, name))
    return out


class Stability:
    """The rough free energy of a set of molecules in water, on a scale that only serves differences between structures with the same atoms."""

    def __init__(self, m):
        near = neighbours(m.n, m.sigma)
        found, pairs = rings(m.n, near), dipoles(m, near)
        circles = aromatic(m, near, found)
        self.pieces = pieces(m, near, found, circles, pairs)
        self.charges = charges_of(m, near, circles, pairs)
        total = 0.
        for k, v in self.pieces.items():
            total += v * value_of(k)
        for a, q, p, name in self.charges:
            e = m.el[a]
            H = [x for x in near[a] if m.el[x] == 'H']
            if q < 0:
                total += PK * (p - 7) - bond_energy(e, 'H', 1)
            elif H and e != 'C':
                total += PK * (7 - p) + bond_energy(e, 'H', 1)
            else:                                               # water takes the charge: R+ + H2O = ROH + H+
                total += PK * (7 - p) + 2 * bond_energy('H', 'O', 1) + 7 - bond_energy('H', 'O', 1) - bond_energy('C', 'O', 1)
                c = next((x for x in near[a] if m.order[pair(a, x)] > 1), None)
                if e == 'C':
                    pass
                elif c is not None:
                    o = m.order[pair(a, c)]
                    total += bond_energy(e, m.el[c], o) - bond_energy(e, m.el[c], o - 1)
                else:
                    c = next((x for x in near[a] if m.el[x] == 'C'), near[a][0] if near[a] else None)
                    total += bond_energy(e, m.el[c], 1) if c is not None else 0
            if q > 0 and name == 'aromatic cation' and not H:   # the ring with a water on it is no longer aromatic
                total += 36. if any(len(r) == 6 for r in circles if a in r) else 24.
        total += 60. * sum(m.el[a] == 'P' and len(near[a]) == 5 for a in range(m.n))               # set by the hydrolysis of phosphate diesters
        self.energy = total - 7. * len(m.parts)


def stability(m):
    return Stability(m).energy


def signs(m):
    """What decides whether an intermediate is a rest position at all: its charged, open or unusual atoms, and how far apart opposite charges are."""
    near, out = neighbours(m.n, m.sigma), set()
    usual = {'H': 1, 'C': 4, 'N': 3, 'O': 2, 'F': 1, 'Cl': 1, 'Br': 1, 'I': 1, 'S': 2, 'P': 3, 'Si': 4, 'B': 3}
    kind = lambda a: m.el[a] + str(len(near[a])) + '=' * sum(m.order[pair(a, b)] - 1 for b in near[a]) + ('+' if m.q[a] > 0 else '-' if m.q[a] < 0 else '.' if m.open[a] else '')
    plus, minus = [a for a in range(m.n) if m.q[a] > 0], [a for a in range(m.n) if m.q[a] < 0]
    for a in range(m.n):
        count = sum(m.order[pair(a, b)] for b in near[a])
        if m.q[a] or m.open[a] or count != usual.get(m.el[a], count):
            out.add(kind(a))
            if m.q[a] and any(ring_through(near, b, a, c, 4) for b, c in itertools.combinations(near[a], 2)):
                out.add('%s in a small ring' % m.el[a])
            if m.q[a] < 0:                                      # is the charge spread out?
                out.update('%s next to %s' % (kind(a), kind(b)) for b in near[a] if any(m.order[pair(b, c)] > 1 for c in near[b] if c != a))
            if m.q[a] > 0 and any(m.q[b] == 0 and m.el[b] in ('N', 'O', 'S') for b in near[a]):
                out.add('%s with a donor' % kind(a))
    out.add('%d+ %d-' % (min(len(plus), 3), min(len(minus), 3)))
    if plus and minus:
        group = {a: k for k, part in enumerate(m.parts) for a in part}
        away = []
        for a in plus:
            level, seen, d = {a}, {a}, 0
            while level and not level & set(minus):
                level, d = {y for x in level for y in near[x]} - seen, d + 1
                seen |= level
            away.append(d if level else 0)
        out.add('charges %s apart' % min(away) if any(away) and min(x for x in away if x) < 5 else 'charges far apart' if any(away) else 'charges in two molecules')
    return sorted(out)


def holds(m, start=None):
    """How likely an intermediate is a rest position, between 0 and 1, learned from intermediates of training reactions that were optimised with
    GFN2-xTB in water (data/training.py); None without the learned values, and if the
    reaction starts from ions and the intermediate has no more of them: the training reactions are neutral and say nothing about those."""
    w, ions = library().get('holds'), lambda s: sum(q != 0 for q in s.q)
    if not w or start is not None and 0 < ions(m) <= ions(start):
        return None
    return 1 / (1 + math.exp(-w['all'][0] - sum(w[t][0] for t in signs(m) if t in w)))


ONE_STEP = 5.                                                   # kcal/mol, for the order only: a substitution at C=O or a benzene ring without an intermediate. The reactions that were learned are in the gas phase, which favours it
FALLS = 30.                                                     # kcal/mol for an intermediate that surely falls apart; less if it may hold

MORE = 16.                                                      # kcal/mol for every bond that changes beyond the fewest, without charges; both chosen on training reactions


# ---------------------------------------------------------------- mechanisms
# A mechanism is an order of moves: a hydrogen hops, a bond forms, a bond breaks; alone or several at once. All orders are tried, without help
# and with a molecule that carries protons. Every step costs what Marcus' equation gives for it.

HELPERS = {                                                     # elements, bonds, charge, (atom that takes a proton, atom that gives one, its hydrogen)
    'water': ('OHH', [(0, 1), (0, 2)], 0, (0, 0, 1)),
    'carboxylic acid': ('CCOOHHHH', [(0, 1), (1, 2), (1, 3), (3, 4), (0, 5), (0, 6), (0, 7)], 0, (2, 3, 4)),
    'carboxylate': ('CCOOHHH', [(0, 1), (1, 2), (1, 3), (0, 4), (0, 5), (0, 6)], -1, (2, None, None)),
    'imidazole': ('CNCNCHHHH', [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (2, 6), (3, 7), (4, 8)], 0, (1, None, None))}
MODEL = {'carboxylate': 'acetate, as Asp or Glu', 'carboxylic acid': 'acetic acid, as Asp or Glu', 'imidazole': 'imidazole, as His', 'water': 'a water molecule'}
STRAIN = {3: 40., 4: 33., 5: 12., 6: 0., 7: 0., 8: 2.}          # of a hydrogen that hops within a ring of this size
HIGHEST = {'H': 1, 'C': 4, 'N': 4, 'O': 3, 'F': 1, 'Cl': 1, 'Br': 1, 'I': 1, 'B': 4}


def build(el, bonds, charge, seed=1, right=None):
    """Coordinates for a small molecule from its bonds alone; the best that is `right`, or None."""
    m = Mol(el, None, bonds, charge)
    rng, f = np.random.default_rng(seed), Field(m.n)
    x = rng.normal(size=(12, m.n, 3)) * 1.5
    near = keep_shape(f, m, [], x[0])
    x, e = relax(x, f.arrays(), 300)
    g = Field(m.n)
    keep_shape(g, m, [], x[int(np.argmin(e))])
    floors(g, m.el, near)
    x, e = relax(x, g.arrays(), 600, .004)
    if right is None:
        return x[int(np.argmin(e))]
    return next((y for k in np.argsort(e, kind='stable') for y in (x[k], x[k] * [1, 1, -1]) if right(y)), None)                    # or its mirror image


def with_helper(step, *kinds_):
    """The same step with more molecules in it. Gives the step and, for every helper, the atoms (takes, gives, hydrogen) in its numbers."""
    el, R, P, places = list(step.el), step.R, step.P, []
    more = [(R.xyz, list(R.sigma), R.charge), (P.xyz, list(P.sigma), P.charge)]
    for kind in kinds_:
        word, bonds, q, at = HELPERS[kind]
        n, x = len(el), build(list(word), bonds, q)
        for k, (xyz, sigma, charge) in enumerate(more):
            far = None if xyz is None else np.concatenate([xyz, x - x.mean(0) + xyz.mean(0) + [0, 0, np.ptp(xyz[:, 2]) / 2 + 4.5 * (1 + len(places))]])
            more[k] = far, sigma + [(i + n, j + n) for i, j in bonds], charge + q
        places.append(tuple(None if a is None else a + n for a in at))
        el += list(word)
    A, B = (Mol(el, x, b, q, None, m.title, m.free, m.given) for (x, b, q), m in zip(more, (R, P)))
    out = Step(A, B, step.broken, step.made)
    out.free_from = step.n
    return out, places


class Move:
    """Bonds that change together. `hop` = (donor, hydrogen or None for the one that arrived last, acceptor, helper atoms or None)."""

    def __init__(self, broken=(), made=(), hops=(), text=''):
        self.broken, self.made, self.hops, self.text = tuple(broken), tuple(made), tuple(hops), text

    def apply(self, bonds, el, last):
        """The bonds after the move, or None if it cannot be made."""
        bonds, last = set(bonds), dict(last)
        gone, new = list(self.broken), list(self.made)
        for d, h, a, helper in self.hops:
            if h is None or pair(d, h) not in bonds:
                h = last.get(d)
            if h is None or pair(d, h) not in bonds:
                return None
            if helper:                                          # donor to helper, and at the same time another one from the helper to the acceptor
                takes, gives, g = helper
                g = g if pair(gives, g) in bonds else next((x for b in bonds if gives in b for x in b if x != gives and el[x] == 'H'), None)
                if g is None:
                    return None
                gone += [pair(d, h), pair(gives, g)]
                new += [pair(h, takes), pair(g, a)]
                last[takes], last[a] = h, g
            else:
                gone.append(pair(d, h))
                new.append(pair(h, a))
                last[a] = h
        if any(b not in bonds for b in gone) or any(b in bonds for b in new):
            return None
        return (bonds - set(gone)) | set(new), last


def moves_of(step):
    hops = step.hops()
    used = {pair(d, h) for d, h, _ in hops} | {pair(h, a) for _, h, a in hops}
    out = [Move(hops=[(d, h, a, None)]) for d, h, a in hops]
    out += [Move(broken=[b]) for b in step.broken if b not in used] + [Move(made=[b]) for b in step.made if b not in used]
    return out


def is_carbonyl(m, c, near):
    """The doubly bonded oxygen of a carbon, or None."""
    return next((x for x in near[c] if m.el[c] == 'C' and m.el[x] == 'O' and m.order[pair(c, x)] == 2), None)


def ionic(step):
    """Whether a charge moves in the step. Two opposite charges side by side, as in an azide, do not count."""
    for m, near in ((step.R, step.near), (step.P, step.after)):
        for a in range(step.n):
            if m.q[a] and step.R.q[a] != step.P.q[a] and not any(m.q[a] * m.q[x] < 0 for x in near[a]):
                return True
    return False


def within_dipoles(step):
    """Whether all charges belong to dipoles such as azides, nitrones and ylides: every molecule is neutral, and from each charged atom the double bonds lead to one
    of the other sign. An amino acid is none, its charges are kept apart by a carbon without a double bond."""
    for m, near in ((step.R, step.near), (step.P, step.after)):
        if any(sum(m.q[a] for a in p) for p in m.parts):
            return False
        pi = [any(m.order[pair(a, x)] > 1 for x in near[a]) for a in range(m.n)]
        for a in range(m.n):
            if not m.q[a]:
                continue
            seen, more, found = {a}, [a], False
            while more and not found:
                b = more.pop()
                for x in near[b]:
                    if x not in seen:
                        seen.add(x)
                        plus = a if m.q[a] > 0 else x
                        found = found or m.q[a] * m.q[x] < 0 and (b == a or pi[plus])
                        if pi[x]:
                            more.append(x)
            if not found:
                return False
    return True


def intrinsic(step):
    """The barrier of a step that neither wins nor loses energy (kcal/mol), by what happens in it."""
    el, R, near = step.el, step.R, step.near
    hops = step.hops()
    used = {pair(d, h) for d, h, _ in hops} | {pair(h, a) for _, h, a in hops}
    out, inn = [b for b in step.broken if b not in used], [b for b in step.made if b not in used]
    joint = neighbours(step.n, [b for b in set(R.sigma) | set(step.P.sigma) if not any(el[x] == 'H' for x in b)] + [p for p in used])
    whole = {a: k for k, part in enumerate(components(step.n, R.sigma)) for a in part}

    def ion(a, b):                                              # `a` belongs to a negative ion and `b` to another molecule; a neutral molecule with two charges is no ion
        return whole[a] != whole[b] and sum(q for x, q in enumerate(R.q) if whole[x] == whole[a]) < 0

    costs, extra = [], 0.
    for d, h, a in hops:
        costs.append(3. if 'C' not in (el[d], el[a]) else 15. if el[d] == el[a] else 11.)
        size = ring_through(joint, d, h, a, 9)
        extra = max(extra, STRAIN.get(size, 4.) if size else 0.)
    for b in out:
        costs.append(5.)
    for i, j in inn:
        full = any(el[a] == 'S' and len(near[a]) > 3 and R.q[b] < 0 and ion(b, a) for a, b in ((i, j), (j, i)))               # a fifth group at a sulfonyl sulfur, next to its oxygens
        costs.append(22. if full else 8. if R.q[i] * R.q[j] < 0 or R.q[i] or R.q[j] else 11.)
    if any(el[i] == el[j] == 'H' for i, j in out + inn):
        costs.append(55.)                                       # H2 leaves or comes; the median of 9,803 known reactions
    for c in {x for b in out for x in b} & {x for b in inn for x in b}:           # one leaves while the other comes
        if el[c] == 'C':
            carbons = sum(el[x] == 'C' for x in near[c]) - sum(el[x] == 'C' for b in out if c in b for x in b if x != c)
            poor = not any(R.q[x] < 0 for b in inn if c in b for x in b) and any(el[x] in 'OC' for b in inn if c in b for x in b if x != c)
            slow = any(el[x] in ('O', 'N', 'C') for b in out if c in b for x in b if x != c)              # a poor leaving group
            ester = any(R.q[x] < 0 and ion(x, c) for b in inn if c in b for x in b) and any(el[x] == 'O' and any(el[y] == 'C' and y != c and any(el[z] == 'O' and R.order[pair(y, z)] == 2 for z in near[y])
                                                                                                  for y in near[x]) for b in out if c in b for x in b if x != c)
            costs.append((7. if poor else 0.) + (5. if slow else 0.) + (6. if ester else 0.) +              # an ester gives its alkyl group to an anion only slowly
                         16. + {0: 0., 1: 1., 2: 5.}.get(carbons, 20.) if len(near[c]) == 4 else 24. if len(near[c]) == 3 else 60.)
        elif el[c] in ('P', 'S', 'Si', 'Se'):
            costs.append(15. if el[c] != 'O' else 20.)
        elif el[c] in ('N', 'O'):
            costs.append(24.)
    count = len(hops) + len(out) + len(inn)
    if any(el[d] == 'C' and any(el[c] == 'C' and c in b for b in out for c in near[d]) for d, h, a in hops):
        costs.append(20.)                                       # elimination
    loop = step.ring()
    if loop and not hops and len(loop) == 4:
        extra += 22.                                            # four electrons in a ring: not allowed by heat
    if circle(step) and count > 1 and not ionic(step) and (not hops or sum(el[a] == 'C' for a in loop) > 2):
        return None                                             # see `barrier_from`
    return max(costs) + 3. * (count - 1) + extra


def rarity(step):
    """Where a step belongs that is like no other: the number of bonds that change, and whether they lie on a ring that the orbitals allow, on a chain or apart."""
    way = along(step)
    return '%d %s' % (len(step.changed), 'apart' if not way else 'ring' if intrinsic(step) is None else 'chain')


# Reactions of negative ions in water, from measured rate constants at 25 C. COMES: constants n of Swain and Scott, log k(ion) / k(water) with methyl bromide.
# LEAVES: what the leaving group adds to the free energy of activation of methyl bromide (Mabey and Mill 1978: methyl halides and ethylene oxide with hydroxide).
COMES = {'F': 2., 'Cl': 3., 'Br': 3.9, 'I': 5., 'S': 5.1, 'Se': 5.1, 'N': 4., 'C': 5.1}
LEAVES = {'F': 3.2, 'Cl': 1.9, 'Br': 0., 'I': .5}
WATER_ON_METHYL_BROMIDE, LOG10 = 28.5, 1.364                    # kcal/mol: 4.1e-7 per second in 55.5 M water; RT ln 10


def acidity(m, near, o, without):
    """The pKa of the acid that an oxygen belongs to once it has left `without`."""
    y = next((a for a in near[o] if a != without), None)
    if y is None or m.el[y] == 'H':
        return 15.7
    oxygens = sum(m.el[a] == 'O' for a in near[y])
    if m.el[y] in ('S', 'Se'):
        return (-3.5 if oxygens > 3 else -2.) if len(near[y]) > 3 else 2.
    if m.el[y] == 'P':
        return 1.3 + 5.5 * sum(m.q[a] < 0 for a in near[y])
    if m.el[y] != 'C':
        return 12.
    double = [a for a in near[y] if m.order[pair(y, a)] == 2]
    if any(m.el[a] in ('O', 'S') for a in double):
        return 4.6
    ring = next((r for r in aromatic(m, near) if y in r), None)
    if ring:
        nitro = sum(m.el[b] == 'N' and sum(m.el[c] == 'O' for c in near[b]) > 1 for a in ring for b in near[a] if b not in ring)
        return 10. - 2.9 * nitro
    return 10.8 if double else 15.5 - 2.2 * sum(m.el[a] in ('O', 'N', 'S', 'F', 'Cl') for a in near[y] if a != o)


def branches(m, near, a, without):
    return sum(m.el[b] == 'C' for b in near[a] if b != without)


def at_double_oxygen(m, near, c, n_acid, leaves):
    """An oxygen anion comes to C=O or P=O: the free energy of activation of the whole hydrolysis, from methyl acetate, acetamide and trimethyl phosphate with hydroxide
    and the effects of the groups on them. None where nothing was measured: aldehydes, ketones, acid halides, anhydrides, ions."""
    doubles = [a for a in near[c] if m.el[a] == 'O' and m.order[pair(c, a)] == 2]
    others = [a for a in near[c] if a not in doubles]
    if len(doubles) != 1 or any(m.q[a] for a in near[c]) or m.q[c]:
        return None
    groups = [a for a in others if m.el[a] in ('O', 'S')]
    acids = [acidity(m, near, a, c) if m.el[a] == 'O' else 10.5 if m.el[c] == 'P' else 15.5 for a in groups]                  # an ethyl thioester reacts about as fast as an ester
    slow = max(0., .4 * (15.7 - n_acid))
    if m.el[c] == 'P':
        if len(others) != 3 or not groups or any(m.el[a] not in ('O', 'S', 'C') for a in others):
            return None
        bulk = sum((0., .6, 2.6, 2.6)[min(branches(m, near, b, a), 3)] for a in groups if m.el[a] == 'O' for b in near[a] if b != c and m.el[b] == 'C' and len(near[b]) == 4)
        return 22.8 - 1.8 * (len(groups) < 3) - .4 * (15.5 - min(acids)) + bulk + slow
    if len(others) != 2 or any(m.el[a] not in ('O', 'S', 'N', 'C', 'H') for a in others):
        return None
    if any(m.el[b] not in ('C', 'H') or any(m.el[x] in ('O', 'S') and m.order[pair(b, x)] == 2 for x in near[b]) for a in groups for b in near[a] if b != c):
        return None                                             # anhydrides and their like
    amines = [a for a in others if m.el[a] == 'N']
    if not groups and not amines:
        return None
    v = 18.5 + slow - (.33 * (15.5 - min(acids)) if groups else 0.)
    if amines:
        v += 4.9 + (1.2 if not groups and branches(m, near, amines[0], c) else 0.)
    elif m.el[groups[0]] == 'O':
        v += max({0: 0., 1: .3, 2: 1.1, 3: 2.8}[min(branches(m, near, b, groups[0]), 3)] if len(near[b]) == 4 else 0. for b in near[groups[0]] if b != c)
    for a in others:
        if m.el[a] == 'H':
            v -= 3.2
        elif m.el[a] == 'C':
            pull = sum(m.el[b] in ('F', 'Cl', 'Br') for b in near[a])
            if pull:
                v -= 4. + 1.8 * (pull - 1)
            elif len(near[a]) < 4:
                v += -1.6 if len(near[a]) == 2 else .8          # a triple bond, a double bond or ring
            else:
                v += {0: 0., 1: .1, 2: .9}.get(branches(m, near, a, c), 2.) - 1.3 * any(m.el[b] in ('O', 'S') for b in near[a])
    return v


def at_benzene(m, near, c, n_acid):
    """An oxygen anion comes to a carbon of a benzene ring. Measured: 0.101 per M and s for hydroxide with 2,4-dinitrofluorobenzene at 25 C (Anal. Sci. 1998, 14, 121).
    Every nitro group in ortho or para position that is missing costs about 8 (chlorobenzene needs 350 C, 4-nitrochlorobenzene 160 C)."""
    ring = next((r for r in aromatic(m, near) if c in r and len(r) == 6 and all(m.el[a] == 'C' for a in r)), None)
    if ring is None:
        return None
    beside = [a for a in near[c] if a in ring]
    across = [a for a in ring if a != c and a not in beside and not any(b in beside for b in near[a])]
    nitro = sum(m.el[b] == 'N' and sum(m.el[o] == 'O' for o in near[b]) > 1 for a in beside + across for b in near[a] if b not in ring)
    return 18.8 + 8. * (2 - nitro) + max(0., .4 * (15.7 - n_acid))


def by_measure(step):
    """The barrier (kcal/mol) in water when an ion from another molecule takes the place of a leaving group at a carbon with four neighbours, takes a hydrogen beside
    it (E2), or comes to C=O, P=O or a benzene ring; also H2 from cyclohexadienes. Barriers of ions depend little on the energy that is won: an ion has to give up its water first. None for all other steps."""
    if not hasattr(step, 'by_measure_'):
        step.by_measure_ = measured_kind(step)
    return step.by_measure_


def across_a_ring(step):
    """H2 from the opposite carbons of a six-membered ring that becomes aromatic, or the way back. Measured: 43 kcal/mol for 1,4-cyclohexadiene. The collections have no
    such reaction, only chains, where the barrier is above 60."""
    lost, gone, back = (step.R, step.P), step.broken, False
    if len(step.made) == 2:
        lost, gone, back = lost[::-1], step.made, True
    hydrogens = step.broken if back else step.made
    if len(gone) != 2 or len(hydrogens) != 1 or [step.el[a] for a in hydrogens[0]] != ['H', 'H'] or {a for b in gone for a in b} & set(hydrogens[0]) != set(hydrogens[0]):
        return None
    c, d = (next((a for a in b if step.el[a] == 'C'), None) for b in gone)
    near = neighbours(step.n, list(lost[1].sigma))
    for r in aromatic(lost[1], near):
        if c in r and d in r and c != d and len(r) == 6 and d not in near[c] and not set(near[c]) & set(near[d]) & set(r):
            return 48. if back else 43.
    return None


def measured_kind(step):
    el, R, near = step.el, step.R, step.near
    if not any(R.q):
        return across_a_ring(step) if len(step.changed) == 3 else None
    if not any(q < 0 for q in R.q):
        return None
    hops = step.hops()
    used = {pair(d, h) for d, h, _ in hops} | {pair(h, a) for _, h, a in hops}
    out, inn = [b for b in step.broken if b not in used], [b for b in step.made if b not in used]
    if len(out) > 1 or len(inn) > 1 or len(inn) + len(hops) < 1:
        return None

    def strikes(n, c):                                          # an ion that is not part of the molecule
        whole = next(part for part in R.parts if n in part)
        return R.q[n] < 0 and c not in whole and sum(R.q[a] for a in whole) < 0
    for c, n in (inn[0], inn[0][::-1]) if inn else ():
        if el[n] == 'O' and el[c] in 'CP' and strikes(n, c) and (not out or c in out[0]) and any(el[a] == 'O' and R.order[pair(c, a)] == 2 for a in near[c]):
            v = at_double_oxygen(R, near, c, acidity(R, near, n, None), out)
            return v + 2. if v is not None and out and el[c] == 'C' else v              # the measured rates belong to the way through the tetrahedral intermediate
        if el[n] == 'O' and el[c] == 'C' and len(near[c]) == 3 and strikes(n, c) and (not out or c in out[0]):
            v = at_benzene(R, near, c, acidity(R, near, n, None))
            if v is not None:
                return v + 2. if out and v < 34 else v          # with a nitro group the ring takes the charge: the addition (Meisenheimer) comes first
    if len(step.changed) > 3 or len(inn) + len(hops) != 1:
        return None
    def leaving(c, l):
        ring = el[l] == 'O' and any(a in near[c] for a in near[l] if a != c)
        return .1 if ring else -3.1 + 1.17 * (acidity(R, near, l, c) + 3.5) if el[l] == 'O' else LEAVES[el[l]]                  # methyl sulfate and phosphate with water, and a line between them

    def power(n):
        acid = next((p for a, _, p, _ in Stability(R).charges if a == n), 5.)
        return min(max(1.5 + .31 * acid, 0.), 4.2) if el[n] == 'O' else COMES[el[n]]                 # nitrate 1.0, sulfate 2.5, acetate 2.7, hydrogencarbonate 3.8, hydroxide 4.2
    known = lambda n, l: (el[l] in LEAVES or el[l] == 'O') and (el[n] in COMES or el[n] == 'O')
    if inn and out and not hops and len(step.changed) == 2 and not set(inn[0]) & set(out[0]):
        for (c, l), (d, n) in itertools.product((out[0], out[0][::-1]), (inn[0], inn[0][::-1])):
            between = [a for a in near[c] if a in near[d] and R.order[pair(a, d)] == 2]
            if el[c] == el[d] == 'C' and between and len(near[c]) == 4 and not R.q[l] and strikes(n, d) and known(n, l):
                return WATER_ON_METHYL_BROMIDE + leaving(c, l) - LOG10 * power(n) + 4.        # SN2': the double bond moves; slower than SN2 unless that is hindered
    for c, l in (out[0], out[0][::-1]) if out else ():
        n = hops[0][2] if hops else next((a for a in inn[0] if a != c and c in inn[0]), None)
        if n is None or el[c] != 'C' or len(near[c]) != 4 or R.q[l] or not strikes(n, c) or hops and not (el[hops[0][0]] == 'C' and c in near[hops[0][0]] and len(near[hops[0][0]]) == 4):
            continue
        if not known(n, l):
            return None
        ring = el[l] == 'O' and any(a in near[c] for a in near[l] if a != c)
        v = WATER_ON_METHYL_BROMIDE + leaving(c, l) - LOG10 * power(n)
        if hops:
            d = hops[0][0]
            if any(R.order[pair(a, b)] > 1 for a in near[d] if a != c for b in near[a]):
                return None                                     # an acidic hydrogen: faster, and not measured here
            return v + 3.                                       # ethyl bromide gives 1 % ethylene, isopropyl bromide 80 % propene (Hughes and Ingold)
        soft = any(el[a] == 'C' and len(near[a]) == 3 and any(R.order[pair(a, b)] == 2 and el[b] == 'C' for b in near[a]) for a in near[c])          # allyl, benzyl
        pull = 3. * sum(el[a] in ('F', 'Cl', 'Br') for a in near[c] if a != l)                           # dichloromethane
        return v + pull + {0: 0., 1: -1.4 if soft else 1., 2: 2.6 if soft else 5.}.get(0 if ring else branches(R, near, c, l), 20.)
    return None


# ---------------------------------------------------------------- the network that learned barriers and energies (data/network.py)

KNOWS = ('H', 'C', 'N', 'O', 'F', 'Si', 'P', 'S', 'Cl')          # the elements of the reactions it learned from
READS = KNOWS + ('Br', 'B', 'I')
OF_ATOM, OF_BOND = [13, 7, 7, 4, 4, 7, 7, 7, 7, 5, 5, 7], [5, 5, 6, 6, 9]                        # how many values each of the whole numbers may have
SIDES = (-1, [0, 1, 3, 5, 7, 9], [0, 2]), (1, [0, 2, 4, 6, 8, 10], [1, 3])                # what belongs to the reactant and what to the product
TURNED = [0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 11], [1, 0, 3, 2, 4]
AT_ONCE = 50                                                      # atoms other than hydrogen that the networks read at once
LEVEL = 1
NETWORK = []


def network():
    """The numbers of the networks, several that learned the same separately. Without the file the tool works with the lines of `library` alone."""
    if not NETWORK:
        nets = []
        try:
            with np.load(os.path.join(HERE, 'findmechanism_network.npz')) as f:
                raw = {k: f[k] for k in f.files}
            for k in range(int(raw['n'])):
                start = '%d/' % k
                nets.append({name[len(start):]: v * raw[name + '*'] if name + '*' in raw else v for name, v in raw.items() if name.startswith(start) and name[-1] != '*'})
        except OSError:
            pass
        NETWORK.append(nets)
    return NETWORK[0]


def side_of(m):
    """Neighbours; for every bond its order (4: aromatic) and its smallest ring (1 to 4: three to six atoms, 5: seven or eight); the same for every atom (5: aromatic,
    6: seven or eight)."""
    near = neighbours(m.n, m.sigma)
    found = rings(m.n, near, 8)
    ring, circle, atoms = {}, {b for r in aromatic(m, near, found) for b in m.sigma if b[0] in r and b[1] in r}, [0] * m.n
    for r in sorted(found, key=len, reverse=True):
        for i, j in m.sigma:
            if i in r and j in r:
                ring[i, j] = min(len(r) - 2, 5)
    for b, size in sorted(ring.items(), key=lambda w: -w[1]):
        atoms[b[0]] = atoms[b[1]] = size + (size == 5)
    for i, j in circle:
        atoms[i] = atoms[j] = 5
    return near, {b: 4 if b in circle else min(m.order[b], 3) for b in m.sigma}, ring, atoms


def in_numbers(step):
    """A step as the whole numbers that the network reads: for every atom, and for every bond of either side."""
    el, n, sides = step.el, step.n, [side_of(m) for m in (step.R, step.P)]
    bonds = sorted(set(step.R.sigma) | set(step.P.sigma))
    both, changed = neighbours(n, bonds), set(step.broken) | set(step.made)
    away, level, k = [6] * n, {a for b in changed for a in b}, 0
    while level and k < 6:
        for a in level:
            away[a] = k
        level, k = {y for a in level for y in both[a] if away[y] == 6}, k + 1

    def circle(i, j):                                           # the smallest ring through i-j with the bonds of both sides, up to eight atoms
        seen, level, size = {i}, {y for y in both[i] if y != j}, 2
        while level and size < 8:
            size += 1
            seen |= level
            level = {y for a in level for y in both[a] if y not in seen}
            if j in level:
                return size
        return 0
    atoms = [[READS.index(e) if e in READS else 12 for e in el]] + [[min(max(q, -3), 3) + 3 for q in m.q] for m in (step.R, step.P)] + [[min(q, 3) for q in m.open] for m in (step.R, step.P)] + [
        [min(len(v), 6) for v in s[0]] for s in sides] + [s[3] for s in sides] + [[min(sum(el[y] == 'H' for y in v), 4) for v in s[0]] for s in sides] + [away]
    return np.array(atoms).T, np.array([[s[1].get(b, 0) for s in sides] + [s[2].get(b, 0) for s in sides] + [circle(*b) if b in changed else 0] for b in bonds]).reshape(-1, 5), np.array(bonds).reshape(-1, 2)


def ask(w, atoms, bonds, ends, level=LEVEL):
    """One network, one direction: energy of the reaction, mean of the barriers of both directions, logarithm of the error that it expects, and the length of
    every bond in the transition state as a multiple of the sum of the radii. `level`: 1 for barriers and
    energies as by CCSD(T)-F12 with the zero-point energy; the others are LEVELS in data/network.py."""
    d, layers, d_, layers_ = w['opt']

    def line(name, v):
        v = v @ w[name + '.weight'].T
        return v + w[name + '.bias'] if name + '.bias' in w else v

    def soft(v):
        return v / (1 + np.exp(-np.clip(v, -60, 60)))

    def even(name, v):
        return (v - v.mean(1, keepdims=True)) / np.sqrt(v.var(1, keepdims=True) + 1e-5) * w[name + '.weight'] + w[name + '.bias']

    def rows(name, sizes, k):
        return w[name + '.w.weight'][k + np.cumsum([0] + sizes[:-1])].sum(1)

    def graph(name, layers, sizes, kinds, atoms, bonds, ends, all_=()):
        h, out, back = rows(name + '.start', sizes, atoms), np.concatenate([ends[:, 0], ends[:, 1]]), np.concatenate([ends[:, 1], ends[:, 0]])
        for k in range(layers):
            v = even('%s.norm.%d' % (name, k), h)
            sent, got = line('%s.send.%d' % (name, k), v), np.zeros_like(v)
            np.add.at(got, out, sent[back] * np.tile(rows('%s.edge.%d' % (name, k), kinds, bonds), (2, 1)))
            h = h + line('%s.b.%d' % (name, k), soft(line('%s.a.%d' % (name, k), np.concatenate([v, got / 2] + [np.broadcast_to(v.mean(0), v.shape) for _ in all_], 1))))
        return even(name + '.last', h)
    gain = 0.
    for sign, a, b in SIDES:
        on = bonds[:, b[0]] > 0
        u = graph('mol', layers_, [OF_ATOM[k] for k in a], [OF_BOND[k] for k in b], atoms[:, a], bonds[on][:, b], ends[on])           # an atom hears of its neighbours only
        gain += sign * 25 * float((line('own.2', soft(line('own.0', u))) + (line('level', u)[:, level - 1:level] if level else 0)).sum())
    h, g = graph('rxn', layers, OF_ATOM, OF_BOND, atoms, bonds, ends, (1,)), gain / 50
    v = np.concatenate([h[atoms[:, 11] == 0].sum(0) / 4, h.mean(0), line('gain', np.array([[g, abs(g), g * g, 1.]]))[0] + w['kind.weight'][level]])[None]
    middle, wide = line('out.5', soft(line('out.3', soft(line('out.0', v)))))[0]
    of = line('ends', h)
    return gain, 60 + 25 * middle, wide, 1.3 + line('long.2', soft(line('long.0', of[ends[:, 0]] + of[ends[:, 1]] + rows('bond', OF_BOND, bonds))))[:, 0]


def around_the_centre(atoms, bonds, ends, most=AT_ONCE):
    """The networks learned from reactions of up to fifty atoms other than hydrogen. Of a larger one they read what lies around the changing bonds, as far as it
    fits: only single bonds outside of rings are cut, and a hydrogen takes the place of the rest. None if this is still too large."""
    n, heavy = len(atoms), atoms[:, 0] > 0
    if heavy.sum() <= most:
        return atoms, bonds, ends, np.arange(n)
    near = [[] for _ in range(n)]
    for (i, j), b in zip(ends.tolist(), bonds.tolist()):
        cut = b[:2] == [1, 1] and not b[2] and not b[3]
        near[i].append((j, cut))
        near[j].append((i, cut))
    best = None
    for reach in range(1, n):
        keep = level = {a for a in range(n) if atoms[a, 11] == 0}
        for _ in range(reach):
            level = {y for a in level for y, _ in near[a]} - keep
            keep = keep | level
        todo = list(keep)
        while todo:                                             # rings and double bonds stay whole
            for y, cut in near[todo.pop()]:
                if not cut and y not in keep:
                    keep.add(y)
                    todo.append(y)
        caps = {y for a in keep for y, _ in near[a]} - keep
        if heavy[list(keep)].sum() > most or best == (keep, caps):
            break
        best = keep, caps
    if not best:
        return None
    return kept_part(atoms, bonds, ends, near, *best)


def kept_part(atoms, bonds, ends, near, keep, caps):
    """The atoms `keep`, with hydrogens in place of `caps`, and the numbers that these atoms had."""
    atoms, order = atoms.copy(), sorted(keep | caps)
    for y in caps:
        if atoms[y, 0]:                                         # not a hydrogen already
            a = next(a for a, _ in near[y] if a in keep)
            atoms[a, 9:11] = np.minimum(atoms[a, 9:11] + 1, 4)
            atoms[y, :11] = [0, 3, 3, 0, 0, 1, 1, 0, 0, 0, 0]
    at = {a: k for k, a in enumerate(order)}
    inside = [k for k, (i, j) in enumerate(ends.tolist()) if i in keep and j in at or j in keep and i in at]
    return atoms[order], bonds[inside], np.array([[at[i], at[j]] for i, j in ends[inside].tolist()]), np.array(order)


def without_tails(atoms, bonds, ends):
    """Chains of saturated carbon change nothing from afar: what of them lies more than three bonds from the changing ones is left out."""
    n, near = len(atoms), [[] for _ in range(len(atoms))]
    for i, j in ends.tolist():
        near[i].append((j, 1))
        near[j].append((i, 1))
    plain = [v[0] == 0 or v[0] == 1 and v[1:9] == [3, 3, 0, 0, 4, 4, 0, 0] for v in atoms.tolist()]
    level, seen, away, caps, gone = [a for a in range(n) if atoms[a, 11] == 0], {}, 0, set(), set()
    seen = {a: a for a in level}                                # atom -> the one before it on the way from the centre
    while level:
        new = [y for a in level for y, _ in near[a] if y not in seen and not seen.update({y: a})]
        away += 1
        for y in new if away > 3 else ():
            if atoms[y, 0] == 1 and plain[y] and y not in gone:
                part, more = {y}, [y]
                while more:
                    a = more.pop()
                    for b, _ in near[a]:
                        if b not in part and not (a == y and b == seen[y]):
                            part.add(b)
                            more.append(b)
                if all(plain[a] for a in part) and seen[y] not in part:
                    caps.add(y)
                    gone |= part - {y}
        level = new
    return kept_part(atoms, bonds, ends, near, set(range(n)) - gone - caps, caps) if caps else (atoms, bonds, ends, np.arange(n))


def both_ways(atoms, bonds, ends, level=LEVEL):
    """Barrier, energy, expected error and the lengths of the changing bonds in the transition state (as multiples of the sum of the radii): the reaction read
    forward and backward, by every network."""
    atoms, bonds, ends, first = without_tails(atoms, bonds, ends)
    cut = around_the_centre(atoms, bonds, ends)
    if cut is None:
        return None
    atoms, bonds, ends, was = cut
    was = first[was]
    out, long = [], []
    for w in network():
        (g, m, a, u), (k, n, b, v) = ask(w, atoms, bonds, ends, level), ask(w, atoms[:, TURNED[0]], bonds[:, TURNED[1]], ends, level)
        out.append(((m + n) / 2 + (g - k) / 4, (g - k) / 2, math.exp(min((a + b) / 2, 5))))
        long.append((u + v) / 2)
    out, long = np.array(out), np.mean(long, 0)
    moves = {pair(int(was[i]), int(was[j])): float(r) for (i, j), c, r in zip(ends, bonds, long) if (c[0] > 0) != (c[1] > 0)}
    return float(out[:, 0].mean()), float(out[:, 1].mean()), 1.3 * float(np.hypot(out[:, 2].mean(), out[:, 0].std())), moves           # 1.3: from the validation part


def too_large(step):
    """Whether the network would read this reaction if its molecules were smaller."""
    return bool(asked(step) and learned(step) is None)


def asked(step):
    """Whether the step is of a kind that the networks learned: no charge moves, and all electrons are paired or a single one is not."""
    lone = sum(step.R.open), sum(step.P.open)
    return bool(network() and step.changed and (not ionic(step) or within_dipoles(step)) and (lone == (0, 0) or lone == (1, 1))
                and set(step.el) <= set(KNOWS) | {'Br'} and {step.el[a] for b in step.changed for a in b} <= set(KNOWS))          # bromine only as an onlooker


def level_for(step):
    """The level of theory to ask for. Coupled cluster, but of radicals with more than seven atoms other than hydrogen the networks saw none there; those they
    know from M06-2X/def2-QZVP (RDB19-Rad), which then comes closer to the coupled-cluster barriers of BH9. All steps of a reaction get the same level."""
    return 3 if any(step.R.open) and sum(e != 'H' for e in step.el) > 7 else LEVEL


def learned(step):
    """Barrier and energy of a step from the network, the error to expect (kcal/mol) and the lengths of the changing bonds in the transition state; None where it
    has learned nothing: charges that move, several unpaired electrons, other elements, large molecules. Forward and backward are read in the same way, so that
    both barriers and the energy always fit together."""
    if not hasattr(step, 'learned_'):
        step.learned_ = None
        if asked(step):
            level = level_for(step); step.learned_ = v = both_ways(*in_numbers(step), level)
            own = v and taken(step)
            if own:
                rule = max(marcus(own, v[1]), v[1], 0.); step.learned_ = rule if level == LEVEL else (rule + v[0]) / 2, v[1], max(v[2], 3.), v[3]
    return step.learned_


# barrier (kcal/mol) when a hydrogen atom goes from an atom of this element to a second one of the same element in another molecule, no energy gained or lost: fitted
# with the equation of Marcus and the mean of both elements to 13 reactions in both directions of BH76 (Goerigk and co-workers 2017, mean error 1.2)
TAKES = dict(C=14.4, N=13.1, O=7.4, H=11.5, F=13.6, P=10.8, S=7.3, Cl=.1)


def taken(step):
    """A radical takes a hydrogen atom from another molecule: the barrier without gain or loss of energy. None for all other steps."""
    if not any(step.R.open) or len(step.broken) != 1 or len(step.made) != 1:
        return None
    for h in set(step.broken[0]) & set(step.made[0]):
        (d,), (a,) = set(step.broken[0]) - {h}, set(step.made[0]) - {h}
        apart = not any(d in p and a in p for p in step.R.parts) and not any(d in p and a in p for p in step.P.parts)
        if step.el[h] == 'H' and apart and step.R.open[a] and step.P.open[d] and step.el[d] in TAKES and step.el[a] in TAKES:
            return (TAKES[step.el[d]] + TAKES[step.el[a]]) / 2
    return None


def barrier(step, change, lonely=True):
    """The rough barrier of one step (kcal/mol)."""
    measured = by_measure(step)
    if measured is not None:
        return max(measured, change, 0.)
    own, fact, start = intrinsic(step), None, None
    if lonely and plain_step(step):
        fact = evidence(step)
        start = None if fact else library()['rare'].get(rarity(step))
    return barrier_from(own, change, bool(step.hops()), fact['rows'] if fact else (), start and start[1])


def barrier_from(own, change, hops=False, rows=(), start=None):
    """The barrier of a step that gains or loses energy. Without known reactions it comes from a rule (`own`, the barrier without gain or loss) and the
    equation of Marcus. Known reactions of the same kind (`rows` of the library, the closest kind first) move it to the line of their barriers against
    their energies, the more the more there are and the closer they lie to this line. `own` is None if electrons go round in a ring as in the Diels-Alder
    reaction; the rule is then the mean of the Cope, Claisen, Diels-Alder and ene reactions and the 1,5 shift of hydrogen, and only reactions of the same
    shape count. `start` replaces the rule for a kind of step that is not known."""
    v = start or (own if own is not None else 40. if hops else 38.)
    v = max(marcus(v, change), change)
    for r in rows[::-1] if own is not None else rows[-2::-1]:
        if r:
            energy, there, slope, spread = r[7]
            doubt = max(1., (spread / 10) ** 2)
            v = (r[0] * (there + .8 * slope * (change - energy)) + doubt * v) / (r[0] + doubt)
    return max(v, change, 0.)


def marcus(intrinsic_, change):
    if change >= 4 * intrinsic_:
        return change
    if change <= -4 * intrinsic_:
        return 0.
    return intrinsic_ * (1 + change / (4 * intrinsic_)) ** 2


def doubt(likely):
    """What intermediates cost that may not exist."""
    return FALLS * sum(1 - p for p in likely if p is not None)


def shaky(m):
    return any(h is not None and h < .5 for h in m.holds)


def flat_carbon(m, near, c):
    """C=O that can take an atom, or a carbon of a benzene ring."""
    return m.el[c] == 'C' and len(near[c]) == 3 and (is_carbonyl(m, c, near) is not None or any(c in r for r in aromatic(m, near)))


def at_once(step):
    """Whether a neutral group at C=O or a benzene ring is exchanged in one step; with ions the measured rates say it."""
    ends = [{c for b in bonds for c, x in (b, b[::-1]) if step.el[c] == 'C' and step.el[x] not in ('C', 'H')} for bonds in (step.broken, step.made)]
    return not ions(step) and any(flat_carbon(step.R, step.near, c) and flat_carbon(step.P, step.after, c) for c in ends[0] & ends[1])


def tetrahedral(step):
    """Whether the step gives the intermediate without charges that textbooks draw for the substitution at C=O."""
    return not ions(step) and step.P.q == step.R.q and not any(step.P.open) and any(len(step.after[c]) == 4 and step.el[x] in ('N', 'O', 'S') and is_carbonyl(step.R, c, step.near) is not None for b in step.made for c, x in (b, b[::-1]))


def change_between(a, b):
    return Step(a, b, sorted(set(a.sigma) - set(b.sigma)), sorted(set(b.sigma) - set(a.sigma)))


class Mechanism:
    """States one after the other, with the steps between them and the rough height of every step above the start."""

    def __init__(self, base, states, energies, heights, helpers, blocks):
        self.base, self.states, self.energies, self.heights, self.helpers, self.blocks = base, states, energies, heights, helpers, blocks
        self.holds, self.extra, self.sure = [holds(s, states[0]) for s in states[1:-1]], 0., [None] * len(heights)
        self.steps = [change_between(a, b) for a, b in zip(states, states[1:])]
        for k, step in enumerate(self.steps):
            if len(self.steps) > 1 and not step.broken and by_measure(step) is not None:          # the measured rate is that of all steps together
                for j in range(k + 1, len(self.steps)):
                    self.heights[j] = min(self.heights[j], max(self.heights[k], energies[j], energies[j + 1]))
        self.sum_up()

    def sum_up(self):
        self.height, top = max(self.heights), self.heights.index(max(self.heights))
        come, measured = len([h for h in self.helpers if h]), by_measure(self.steps[top]) is not None
        if not measured:
            self.height += 3. * come                                            # every molecule that has to come costs 3; a measured rate has this in it
        self.rank = self.height + measured * come + .5 * (len(self.heights) - 1) + doubt([1. if p and tetrahedral(s) else p for s, p in zip(self.steps, self.holds)]) + ONE_STEP * any(map(at_once, self.steps)) + self.extra                # for the choice: less likely if an intermediate may fall apart

    def refine(self, known):
        """Energies and barriers from the network where it has learned something, else from the rules. `known`: what was asked before for this reaction."""
        def ask_once(step):
            key = frozenset(step.R.sigma), frozenset(step.P.sigma), tuple(step.R.q), tuple(step.P.q)
            if key not in known:
                known[key] = learned(step)
            return known[key]
        if too_large(change_between(self.states[0], self.states[-1])):          # then the rules for all steps: numbers from two sources do not fit together
            return
        energies, heights = [0.], []
        for k, (step, s) in enumerate(zip(self.steps, self.states[1:])):
            whole, one = ask_once(change_between(self.states[0], s)), ask_once(step)
            energies.append(whole[1] if whole else self.energies[k + 1])
            change = energies[-1] - energies[-2]
            if one and by_measure(step) is None:                                # a measured barrier comes first
                v, self.sure[k] = one[0] + (change - one[1]) / 2, one[2]
            else:
                v = barrier(step, change, not self.helpers)
            heights.append(energies[-2] + max(v, change, 0.))
        self.energies, self.heights = energies, heights
        self.sum_up()


def ordered(items):
    """All ways to put items in an order where several may come together."""
    if not items:
        yield []
        return
    for k in range(1, len(items) + 1):
        for first in itertools.combinations(range(len(items)), k):
            rest = [x for n, x in enumerate(items) if n not in first]
            for more in ordered(rest):
                yield [[items[n] for n in first]] + more


def explore(step, moves, helpers=(), most=6, keep=2):
    """The best orders of the moves."""
    if len(moves) > most:                                       # too many to try: those that belong together go together
        moves = [Move(sum((m.broken for m in moves), ()), sum((m.made for m in moves), ()), sum((m.hops for m in moves), ()))]
    el, n, start = step.el, step.n, step.R
    known, costs, likely, out = {}, {}, {}, []
    bare = {a for a in range(n) if el[a] == 'H' and not all(a in {i for b in m.sigma for i in b} for m in (step.R, step.P))}              # hydride or proton as it was given
    if not hasattr(step, 'free_from'):
        step.free_from = n                                      # atoms from here on belong to helpers
    paired = ions(step) and not any(start.open) and not any(step.P.open)               # an ion does not give up its electron on the way: no radicals

    def state(bonds):
        key = frozenset(bonds)
        if key not in known:
            near = neighbours(n, bonds)
            if any(len(near[a]) > HIGHEST.get(el[a], 6) for a in range(n)) or any(el[a] == 'H' and not near[a] and a not in bare for a in range(n)):
                known[key] = None
            else:
                like = {**start.order, **step.P.order}, start.q
                m = Mol(el, None, sorted(bonds), start.charge)
                m.settle(start.charge, ({b: like[0].get(b, 1) for b in m.sigma}, like[1]))
                m.free, m.title = set(start.free), ''
                e = stability(m)
                if any(q > 0 for q in m.q) and any(q < 0 for q in m.q) and m.odd is False and not paired:
                    r = lewis(el, m.sigma, start.charge, None, 2)
                    if r:                                       # two unpaired electrons instead of two charges
                        w = Mol(el, None, sorted(bonds), start.charge)
                        w.order, w.q, w.open, w.penalty = r
                        e2 = stability(w)
                        if e2 < e - 1:
                            m, e = w, e2
                fine = not m.odd or start.odd or step.P.odd
                known[key] = (m, e) if fine and not (paired and any(m.open)) else None                         # no such molecule with this charge
        return known[key]

    first = state(start.sigma)
    zero = first[1]
    for blocks in ordered(moves):
        bonds, last, states, energies, heights = set(start.sigma), {}, [start], [0.], []
        for block in blocks:
            for m in block:
                got = m.apply(bonds, el, last)
                if got is None:
                    break
                bonds, last = got
            else:
                s = state(bonds)
                if s is not None:
                    key = frozenset(states[-1].sigma), frozenset(bonds)
                    if key not in costs:
                        a = states[-1]
                        t = Step(a, s[0], sorted(set(a.sigma) - bonds), sorted(bonds - set(a.sigma)))
                        costs[key] = barrier(t, s[1] - (energies[-1] + zero), not any(x >= step.free_from for x in t.touched))
                    heights.append(energies[-1] + costs[key])
                    states.append(s[0])
                    energies.append(s[1] - zero)
                    continue
            break
        else:
            for s in states[1:-1]:
                if id(s) not in likely:
                    likely[id(s)] = holds(s, start)
            out.append((max(heights) + .5 * len(heights) + doubt([likely[id(s)] for s in states[1:-1]]), len(out), states, energies, heights, blocks))
    out.sort(key=lambda x: x[:2])
    found, seen = [], set()
    for m in sorted((Mechanism(step, states, energies, heights, helpers, blocks) for _, _, states, energies, heights, blocks in out[:12]), key=lambda m: m.rank):
        if len(m.blocks) not in seen and len(found) < keep:
            seen.add(len(m.blocks))
            found.append(m)
    return found


def mechanisms(step, helper=None, most=4):
    """Mechanisms for one step from given structure to given structure, the most likely first."""
    out = explore(step, moves_of(step))
    hops, near = step.hops(), step.near
    tight = []
    joint = neighbours(step.n, set(step.R.sigma) | set(step.P.sigma))
    for d, h, a in hops:
        size = ring_through(neighbours(step.n, [b for b in set(step.R.sigma) | set(step.P.sigma) if h not in b] + [pair(d, h), pair(h, a)]), d, h, a, 6)
        if size and size < 6 and (step.el[d] != 'C' or step.el[a] != 'C'):
            tight.append((d, h, a))
    leaving = [(c, l) for i, j in step.broken for c, l in ((i, j), (j, i)) if is_carbonyl(step.R, c, near) is not None and is_carbonyl(step.P, c, step.after) is not None]
    carried = [m for m in moves_of(step) if not m.hops]
    if tight:
        carriers = [helper] if helper else ['water', 'carboxylate']
        for kind in carriers:
            takes_only = HELPERS[kind][3][1] is None
            big, places = with_helper(step, kind)
            at = places[0]
            moves = list(carried)
            for d, h, a in hops:
                if (d, h, a) not in tight:
                    moves.append(Move(hops=[(d, h, a, None)]))
                elif takes_only:                                # it takes the proton first and gives it back at the other place
                    moves += [Move(hops=[(d, h, at[0], None)]), Move(hops=[(at[0], None, a, None)])]
                else:
                    moves.append(Move(hops=[(d, h, a, at)]))
            if len(moves) < 7:
                out += explore(big, moves, (kind,), keep=1)
            if not takes_only and leaving:                      # through the tetrahedral intermediate without charges
                for c, l in leaving:
                    come = next((x for b in step.made for x in b if c in b and x != c), None)
                    o = is_carbonyl(step.R, c, near)
                    way_ = next(((d, h) for d, h, a in tight if a == l and d == come), None)
                    if come is not None and way_:
                        out += explore(big, [Move(made=[pair(come, c)], hops=[(way_[0], way_[1], o, at)]), Move(broken=[pair(c, l)], hops=[(o, None, l, at)])], (kind,), keep=1)
    unique = {}
    for m in sorted(out, key=lambda m: m.rank):
        unique.setdefault((len(m.steps), m.helpers), m)
    return sorted(unique.values(), key=lambda m: m.rank)[:most]


# ---------------------------------------------------------------- what is known about such reactions

LOOK = 12                                                       # mechanisms of which the network calculates the barriers
LIBRARY, HERE = {}, os.path.dirname(os.path.realpath(__file__))
SET_OF = {'MR': 'RGD1', 'RXN': 'Reaction-QM'}                    # by the first letters of the number of a reaction


def library():
    """What was learned from real reactions, by data/training.py: energies of pieces, and barriers and distances in transition states by pattern.
    Without the file the tool works with rules and textbook values alone."""
    if not LIBRARY:
        try:
            with open(os.path.join(HERE, 'findmechanism_library.json'), encoding='utf-8') as f:
                LIBRARY.update(json.load(f))
        except OSError:
            LIBRARY.update({**{level: {} for level in LEVELS}, **dict(pieces={}, bonds={}, rare={}, examples={}, about={})})
    return LIBRARY


def ions(step):
    """Whether there are ions at the start. Two opposite charges side by side, as in an azide, do not count."""
    return any(q and not any(q * step.R.q[b] < 0 for b in step.near[a]) for a, q in enumerate(step.R.q))


def plain_step(step):
    """Whether the step is of the kind that was learned: no charge moves and all electrons are paired."""
    return not ionic(step) and not any(step.R.open) and not any(step.P.open)


def evidence(step):
    """Known reactions with the same pattern: how many, their barriers and the distances in the transition state."""
    if not plain_step(step):
        return None
    keys = patterns(step)
    rows = [library()[level].get(key) if key else None for level, key in zip(LEVELS, keys)]
    for level, key, row in zip(LEVELS, keys, rows):
        if row:
            return dict(level=level, key=key, count=row[0], barrier=row[1:6], lengths=row[6], rows=rows)
    return None


def behind(step, most=None):
    """Every reaction from which the numbers for this step were learned, from the list that comes with the tool: (all of them, a list of dicts)."""
    fact = evidence(step)
    if not fact:
        return 0, []
    at = LEVELS.index(fact['level'])
    here, back, out = fact['key'], patterns(step, True)[at], []
    with gzip.open(os.path.join(HERE, 'findmechanism_records.csv.gz'), 'rt', encoding='utf-8', newline='') as f:
        names, marks = next(csv.reader(f)), (',%s,' % here, ',%s,' % back)
        for r in csv.reader(line for line in f if marks[0] in line or marks[1] in line):
            r = dict(zip(names, r))
            if r['use'] == 'training' and r[fact['level']] in (here, back):
                turn = r[fact['level']] != here
                a, _, b = r['smiles'].partition('>>')
                out.append(dict(set=r['set'], id=r['id'], smiles=(b + '>>' + a if turn else r['smiles']) if a else '', barrier=float(r['backward' if turn else 'forward']), backward=turn,
                                lengths=r['lengths'].translate({ord('x'): '+', ord('+'): 'x'}) if turn else r['lengths']))
    return len(out), sorted(out, key=lambda r: (len(r['smiles']) or 999, r['id']))[:most]


# ---------------------------------------------------------------- words

def dash(step, b):
    return '%s%d–%s%d' % (step.el[b[0]], b[0] + 1, step.el[b[1]], b[1] + 1)


def tag(step, a):
    return '%s%d' % (step.el[a], a + 1)


def is_hydride(step, d, h, a):
    """A hydrogen that takes its electrons along: the donor ends more positive, or the acceptor more negative, than after a proton transfer."""
    if step.el[d] != 'C' or step.el[a] != 'C' and not (step.el[a] == 'N' and step.R.q[a] > 0):
        return False
    return step.P.q[d] >= 0 and not any(step.P.q[x] < 0 for x in step.after[d]) and (any(step.R.q[x] < step.P.q[x] for x in [d] + step.near[d]) or step.R.q[a] > 0 or
                                                                                    is_carbonyl(step.R, a, step.near) is not None)


def step_name(step):
    """A short name for one step."""
    el, near, hops = step.el, step.near, step.hops()
    used = {pair(d, h) for d, h, _ in hops} | {pair(h, a) for _, h, a in hops}
    out, inn = [b for b in step.broken if b not in used], [b for b in step.made if b not in used]
    if not step.changed:
        return 'Rotation'
    pairs = [b for b in step.changed if el[b[0]] == el[b[1]] == 'H']
    if len(pairs) == 1:
        return 'Loss of H2' if pairs[0] in step.made else 'Addition of H2'
    loop = step.ring()
    if loop and len(loop) > 3 and (not ionic(step) or within_dipoles(step)) and (not hops or sum(el[a] == 'C' for a in loop) > 2):
        n = len(loop)
        if not hops and len(out) == 1 == len(inn):
            i, j = out[0]
            sides = [abs(loop.index(i) - loop.index(x)) for x in inn[0]]
            return {6: '[3,3]-sigmatropic shift', 4: '[1,3]-sigmatropic shift'}.get(n, 'Sigmatropic shift') + (' (Claisen)' if n == 6 and 'O' in (el[i], el[j]) else ' (Cope)' if n == 6 else '')
        if not hops and len(inn) == 2 and not out or len(out) == 2 and not inn and not hops:
            word = {4: '[2+2]', 5: '1,3-dipolar', 6: '[4+2]'}.get(n, 'cyclo')
            word = word + (' cycloaddition' if inn else ' cycloreversion') if n < 7 else 'Cycloaddition' if inn else 'Cycloreversion'
            return word + (' (Diels–Alder)' if n == 6 and inn and all(el[a] == 'C' for a in loop) else '')
        if not out and not hops or not inn and not hops:
            return 'Electrocyclic ring ' + ('closure' if inn else 'opening')
        if len(hops) == 1 and len(inn) == 1 and not out:
            return 'Ene reaction'
        if len(hops) == 1 and not inn and not out:
            return '[1,%d]-hydrogen shift' % ((n - 1) if n < 9 else 5)
        if hops and out and not inn:
            return 'Cyclic elimination' if any(is_co2(step, a) for b in out for a in b) is False else 'Loss of CO2 with a proton transfer'
        return 'Concerted reaction in a ring of %d atoms' % n
    if hops and not out and not inn:
        if len(hops) == 1:
            d, h, a = hops[0]
            return 'Hydride transfer' if is_hydride(step, d, h, a) else 'Proton transfer from %s to %s' % (el[d], el[a])
        return 'Proton relay'
    both = {x for b in out for x in b} & {x for b in inn for x in b}
    plus = ' with proton transfer' if hops else ''
    if any(el[d] == 'C' and any(el[c] == 'C' and c in b for b in out for c in near[d]) for d, h, a in hops) and not inn:
        return 'E2 elimination'
    if both:
        c = sorted(both)[0]
        four = len(near[c]) >= 4
        return ('SN2 substitution' if el[c] == 'C' and four else 'Substitution at %s in one step' % el[c]) + plus
    if inn and not out:
        c = next((x for b in inn for x in b if is_carbonyl(step.R, x, near) is not None), None)
        if c is not None:
            return 'Addition to C=O' + plus
        ends = [sum(step.R.q[a] for part in step.R.parts if x in part for a in part) for b in inn for x in b]                 # the charge may be drawn on the other end of an allyl cation
        if any(step.R.q[x] > 0 for b in inn for x in b) or min(ends) < 0 < max(ends):
            return 'Capture of the cation' + plus
        return 'Addition' + plus
    if out and not inn:
        if any(is_co2(step, a) for b in out for a in b):
            return 'Loss of CO2' + plus
        if any(step.P.q[x] > 0 and el[x] == 'C' for b in out for x in b):
            return 'Loss of the leaving group' + plus
        a, b = out[0]
        if any(is_carbonyl(step.P, x, step.after) is not None and is_carbonyl(step.R, x, near) is None for x in (a, b)):
            return 'Collapse to C=O' + plus
        return 'Bond cleavage' + plus
    return 'Bond exchange' + plus


def is_co2(step, a):
    return step.el[a] == 'C' and sorted(step.el[x] for x in step.after[a]) == ['O', 'O'] and all(step.P.order[pair(a, x)] == 2 for x in step.after[a])


def step_text(step):
    """What happens in a step, in a sentence."""
    hops = step.hops()
    used = {pair(d, h) for d, h, _ in hops} | {pair(h, a) for _, h, a in hops}
    say = [dash(step, b) + ' breaks' for b in step.broken if b not in used] + [dash(step, b) + ' forms' for b in step.made if b not in used]
    say += ['%s moves from %s to %s' % (tag(step, h), tag(step, d), tag(step, a)) for d, h, a in hops]
    return ', '.join(say)


def mechanism_name(m):
    steps, base = m.steps, m.base
    names = [step_name(s) for s in steps]
    add = {'water': ', helped by a water molecule', 'carboxylate': ', helped by a carboxylate', 'carboxylic acid': ', helped by an acid', 'imidazole': ', helped by imidazole'}
    tail = add.get(m.helpers[0], '') if len(set(m.helpers)) == 1 else ', helped by a base and an acid' if m.helpers else ''
    if len(steps) == 1:
        return names[0] + tail
    if m.helpers and set(m.helpers) == {'carboxylate', 'carboxylic acid'}:
        return 'Proton off on one face, proton on at the other' + tail
    kinds_ = ' | '.join(names)
    if 'Loss of the leaving group' in names[0]:
        left = {a for part in steps[0].P.parts if sum(steps[0].P.q[a] for a in part) < 0 and any(set(b) & set(part) for b in steps[0].broken) for a in part}
        if len(names) == 2 and names[1].startswith('Capture') and any(len(left & set(b)) == 1 and all(steps[1].el[a] != 'H' for a in b) for b in steps[1].made):        # the same group comes back
            return 'Bond cleavage, then capture of the cation' + tail
        return ('SN1 substitution' if any('Capture' in n for n in names) else 'E1 elimination') + tail
    if 'Addition to C=O' in kinds_ and 'Collapse' in kinds_:
        return 'Addition–elimination through a tetrahedral intermediate' + tail
    if names[0].startswith('Addition') and any(b in kinds_ for b in ('Bond cleavage', 'Collapse')):
        return 'Addition–elimination' + tail
    if all(n.startswith('Proton') for n in names):
        return 'Stepwise proton transfer' + tail
    return ('%s, then %s' % (names[0], names[1][0].lower() + names[1][1:] if not names[1][:2].isupper() else names[1]) if len(names) == 2 else 'Stepwise, %d steps, first: %s' % (len(names), names[0])) + tail


# ---------------------------------------------------------------- collective variables

MIDDLE = {('C', 'C'): 2.1, ('C', 'O'): 1.9, ('C', 'N'): 1.95, ('C', 'S'): 2.35, ('C', 'F'): 1.85, ('C', 'Cl'): 2.3, ('Br', 'C'): 2.45, ('C', 'I'): 2.65, ('O', 'P'): 1.95, ('O', 'S'): 2.0, ('S', 'S'): 2.4, ('N', 'P'): 2.05,
          ('C', 'H'): 1.35, ('H', 'O'): 1.25, ('H', 'N'): 1.29, ('H', 'S'): 1.6, ('H', 'H'): 1.0, ('Cl', 'H'): 1.65, ('Br', 'H'): 1.8, ('F', 'H'): 1.15, ('H', 'I'): 2.0, ('C', 'P'): 2.35}


def usual_middle(elements):
    """The length of a changing bond between two elements in a transition state, before anything was learned."""
    key = tuple(sorted(elements))
    return MIDDLE.get(key, 1.35 * (SINGLE.get(key[0], 1.3) + SINGLE.get(key[1], 1.3)))


def middle_lengths(step):
    """The lengths of the changing bonds in the transition state, from the network; else from known reactions of the same kind, or of the same elements, or from a
    table."""
    net = learned(step)
    if net:
        return {b: net[3][b] * (RADII[step.el[b[0]]] + RADII[step.el[b[1]]]) for b in step.broken + step.made}, 'the graph network'
    fact, plain_ = evidence(step), plain_step(step)
    out, source = {}, 'usual values'
    for mark, bonds in (('x', step.broken), ('+', step.made)):
        for b in bonds:
            key = '-'.join(sorted((step.el[b[0]], step.el[b[1]])))
            row, any_ = fact and fact['lengths'].get(mark + key), library()['bonds'].get(key) if plain_ else None
            out[b] = row[0] if row else any_[1] if any_ else usual_middle(key.split('-'))
            if row:
                source = '%s known reactions %s' % (format(fact['count'], ','), OF[fact['level']])
            elif any_ and source == 'usual values':
                source = 'known reactions of these elements'
    return out, source


class CV:
    """A collective variable: a weighted sum of distances (Å) or one torsion (degrees)."""

    def __init__(self, kind, terms, name, why=''):
        self.kind, self.terms, self.name, self.why = kind, terms, name, why

    def values(self, x):
        x = np.asarray(x, float)
        x = x[None] if x.ndim == 2 else x
        if self.kind == 'torsion':
            a, b, c, d = (x[:, k] for k in self.terms)
            u, v, w = b - a, c - b, d - c
            n1, n2 = np.cross(u, v), np.cross(v, w)
            t = np.degrees(np.arctan2((np.cross(n1, n2) * v).sum(-1) / np.linalg.norm(v, axis=-1), (n1 * n2).sum(-1)))
            return np.degrees(np.unwrap(np.radians(t)))
        return sum(w * np.linalg.norm(x[:, i] - x[:, j], axis=-1) for w, i, j in self.terms)

    def formula(self, step):
        if self.kind == 'torsion':
            return 'torsion ' + '–'.join(tag(step, a) for a in self.terms)
        out = ''
        same = len({abs(w) for w, _, _ in self.terms}) == 1 and abs(self.terms[0][0]) != 1
        for w, i, j in self.terms:
            sign = ' + ' if w > 0 else ' − '
            out += (sign if out else '' if w > 0 else '−') + 'd(%s)' % dash(step, (i, j))
        return '½ [%s]' % out if same and abs(self.terms[0][0]) == .5 else '1/%d [%s]' % (round(1 / abs(self.terms[0][0])), out) if same else out

    unit = property(lambda self: '°' if self.kind == 'torsion' else 'Å')


def four(terms, path=None):
    """Amber takes at most four distances in one variable: the ones that change most along the path. What is left out can move while the variable stands
    still, and that matters least for the bonds that move least (tested on the reaction paths of Reaction-QM)."""
    if len(terms) > 4 and path is not None:
        x = np.asarray(path)
        moves = [np.ptp(np.linalg.norm(x[:, i] - x[:, j], axis=1)) for _, i, j in terms]
        keep = sorted(range(len(terms)), key=lambda k: (-moves[k], k))[:4]
        terms = [terms[k] for k in sorted(keep)]
    return terms[:4]


def variables(step, torsion=None, path=None):
    """Collective variables for one step, the recommended one first, with reasons; and pairs for two dimensions."""
    if not step.changed:
        return [CV('torsion', torsion, 'Torsion', 'No bond changes; the two ends differ by a rotation around this bond.')], None
    hops = step.hops()
    used = {pair(d, h) for d, h, _ in hops} | {pair(h, a) for _, h, a in hops}
    out, inn = [b for b in step.broken if b not in used], [b for b in step.made if b not in used]
    heavy = [(1., *b) for b in out] + [(-1., *b) for b in inn]
    protons = [t for d, h, a in hops for t in ((1., *pair(d, h)), (-1., *pair(h, a)))]
    found, two = [], None
    whole = heavy + protons
    held = four(whole, path)
    left = '' if len(whole) == len(held) else (' Amber takes at most four distances in one variable, so it holds the four that change most. The others are recorded; '
                                               'if they lag behind, use the two-dimensional pair.')
    if len(whole) == 1:
        found.append(CV('distance', [(1., *whole[0][1:])], 'Distance', 'Only this bond changes.'))
    elif len({w for w, _, _ in held}) == 1:
        found.append(CV('distance', [(1. / len(held), i, j) for _, i, j in held], 'Mean distance',
                        'The bonds %s together. The mean leaves open whether one is ahead of the other.' % ('form' if held[0][0] < 0 else 'break') + left))
        two = [CV('distance', [(1., i, j)], 'd(%s)' % dash(step, (i, j))) for _, i, j in held[:2]]
    elif not protons:
        found.append(CV('distance', held, 'Distance difference', 'It rises steadily while one bond breaks and the other forms, whichever goes first.' + left))
        two = [CV('distance', [heavy[0]], 'd(%s)' % dash(step, heavy[0][1:])), CV('distance', [(1.,) + heavy[-1][1:]], 'd(%s)' % dash(step, heavy[-1][1:]))]
    elif not heavy:
        found.append(CV('distance', held, 'Distance difference', ('The proton leaves one atom and arrives at the other; the difference is near zero midway.' if len(hops) == 1 else
                                                                  'All protons of the relay move along one variable.') + left))
        if len(hops) > 1:
            two = [CV('distance', protons[:2], 'First proton'), CV('distance', protons[2:4], 'Second proton')]
    else:
        found.append(CV('distance', held, 'Distance difference', left.strip() or 'It holds every bond that breaks (+) and every bond that forms (−).'))
        two = [CV('distance', [(1. if len(heavy) == 1 else w, i, j) for w, i, j in four(heavy, path)], 'Heavy atoms'), CV('distance', four(protons, path), 'Protons')]
        found.append(two[0])
        found[-1].why = 'Shorter, but it does not see the proton. The proton then has to move by itself in every window.'
    if len(found) == 1 and two and len(step.changed) > 1:
        for v, b in ((v, v.terms[0][1:]) for v in two if len(v.terms) == 1):
            found.append(CV('distance', v.terms, 'Distance', 'One of the changing bonds alone. It can hang while the other bond has not followed.'))
    return found[:4], two


def walls(step, cv, path):
    """Limits that keep the molecules together and the side reactions out: (kind, distances, limit in Å, force constant, reason)."""
    out = []
    x = np.asarray(path)
    d = lambda i, j: np.linalg.norm(x[:, i] - x[:, j], axis=1)
    if cv.kind == 'distance' and len(cv.terms) > 1 and any(w > 0 for w, _, _ in cv.terms) and any(w < 0 for w, _, _ in cv.terms):
        total = sum(abs(w) * d(i, j) for w, i, j in cv.terms)
        out.append(('sum', [(abs(w), i, j) for w, i, j in cv.terms], math.ceil(10 * (total.max() + .4)) / 10, 100.,
                    'A difference of distances stays the same when both grow. Without this wall the molecule can fall apart unseen.'))
    seen = {b for b in step.changed}
    parts = step.R.parts
    where = {a: k for k, p in enumerate(parts) for a in p}
    for b in step.made:
        if where[b[0]] != where[b[1]] and not any(b == pair(i, j) for _, i, j in cv.terms):
            out.append(('distance', [(1., *b)], math.ceil(10 * (d(*b).max() + .4)) / 10, 50., 'Keeps the partner of %s at hand, as it is not part of the variable.' % dash(step, b)))
    risky = []                                                  # just above what the bonds reach by themselves: at 1.30 a hydroxide in water shared its hydrogen with an ester
    near, after = step.near, step.after
    core = {a for a in step.touched if step.el[a] != 'H'}
    around_ = core | {y for a in core for y in near[a] if step.el[y] != 'H'}
    for a in sorted(around_):
        for h in near[a]:
            if step.el[h] == 'H' and pair(a, h) not in seen and h in after[a]:
                polar = step.el[a] != 'C'
                risky.append((not polar, a not in core, a, h))
    for _, _, a, h in sorted(risky)[:8]:
        out.append(('distance', [(1., *pair(a, h))], {'C': 1.25, 'N': 1.2, 'O': 1.15}.get(step.el[a], 1.5), 1000., '%s should stay on %s; it does not take part in this step.' % (tag(step, h), tag(step, a))))
    return out


def windows(cv, path, spacing=None, force=None, beyond=.2):
    """Centres of the umbrella windows from reactant to product."""
    v = cv.values(path)
    a, b = float(v[0]), float(v[-1])
    spacing = spacing or (10. if cv.kind == 'torsion' else .1)
    force = force or (30. if cv.kind == 'torsion' else 100.)
    sign = 1 if b >= a else -1
    more = 0 if cv.kind == 'torsion' else beyond
    if cv.kind != 'torsion' and all(w > 0 for w, _, _ in cv.terms):                                          # a bond cannot be pressed below its length
        lo = min(a, b) - .05
        a, b = (lo, b + more) if sign > 0 else (a + more, lo)
    else:
        a, b = a - sign * more, b + sign * more
    a, b = (spacing * round(x / spacing) for x in (a, b))
    n = max(int(round(abs(b - a) / spacing)), 1)
    return [round(a + sign * spacing * k, 4) for k in range(n + 1)], force


# ---------------------------------------------------------------- the plan: from two sides to steps with structures

class Part:
    """One step of the plan with everything that the inputs need."""


def rotation(R, P):
    """The torsion that differs most between two structures with the same bonds, and its two values; None if all agree within 30 degrees."""
    near, best = neighbours(R.n, R.sigma), None
    heavy = lambda a, no: sorted((x for x in near[a] if x != no), key=lambda x: -NUMBER[R.el[x]])
    for b, c in R.sigma:
        if len(near[b]) > 1 and len(near[c]) > 1:
            t = [heavy(b, c)[0], b, c, heavy(c, b)[0]]
            if t[0] == t[3]:
                continue
            cv = CV('torsion', t, 'Torsion')
            x, y = float(cv.values(R.xyz)[0]), float(cv.values(P.xyz)[0])
            d = (y - x + 180) % 360 - 180
            if abs(d) >= 30 and (best is None or abs(d) + 40 * (R.order[b, c] == 2) > best[0]):
                best = abs(d) + 40 * (R.order[b, c] == 2), t, x, x + d
    return best and best[1:]


def inverted(R, P):
    """Centres with a hydrogen that have the other handedness in P."""
    near, out = neighbours(R.n, R.sigma), []
    for c in range(R.n):
        hs = [x for x in near[c] if R.el[x] == 'H']
        if len(near[c]) == 4 and len(hs) == 1 and R.el[c] == 'C' and c not in R.free | P.free:
            rest = [x for x in near[c] if x != hs[0]]
            v, w = volume(R.xyz, c, rest), volume(P.xyz, c, rest)
            if v * w < -.5:
                out.append((c, hs[0], rest, w))
    return out


def epimerisation(R, P, c, h, rest, w):
    """A base takes the proton on one face, an acid gives one on the other."""
    step = Step(R, P, [], [])
    big, (base, acid) = with_helper(step, 'carboxylate', 'carboxylic acid')
    found = explore(big, [Move(hops=[(c, h, base[0], None)]), Move(hops=[(acid[1], acid[2], c, None)])], ('carboxylate', 'carboxylic acid'), keep=2)
    for m in found:
        for state in m.states[1:]:
            g = acid[2]
            if pair(c, g) in state.sigma:
                state.hand = {c: (tuple(rest), w)}
        m.opposite = c, h, acid[2]
    return found


SHAKY = 'Intermediate'
ALKALINE = 'A free hydroxide takes part in this mechanism. DFTB3 makes such a barrier too high: for methyl acetate and hydroxide in water the Amber input gave 26.5 kcal/mol, and 18.5 were measured (Mabey and Mill 1978, doi 10.1063/1.555572). Use DFT for this step.'


def alkaline(step):
    """Whether a free hydroxide reacts in this step."""
    core = {a for b in step.broken + step.made for a in b}
    return any(name == 'hydroxide' and a in core for m in (step.R, step.P) for a, _, _, name in Stability(m).charges)


class Plan:
    """What to calculate for a reaction: mechanisms in order, and for the chosen one every step with structures and variables."""

    def __init__(self, R, P, labels=(None, None), helper=None, most=6):
        R, P, added = balanced(R, P)
        self.R, self.P, self.mechanisms = R, P, []
        self.notes = added + ['%d hydrogens were added to %s. Look whether they are where they belong.' % (m.added, m.title or 'the ' + w) for m, w in ((R, 'reactant'), (P, 'product')) if m.added] + [
            'No usual bonds and charges were found for the %s with a total charge of %+d. Look at its charge and hydrogens; the bonds, the order of the mechanisms and the estimates are not reliable.' % (w, m.charge)
            for m, w in ((R, 'reactant'), (P, 'product')) if m.odd]
        numbers = [sorted(k for k in m.maps if k) for m in (R, P)]
        if labels == (None, None) and numbers[0] and numbers[0] == numbers[1] and len(set(numbers[0])) == len(numbers[0]):
            labels = R.maps, P.maps
        if R.charge != P.charge:
            raise InputError('The reactant has charge %+d and the product %+d. Add the ion that is missing on one side.' % (R.charge, P.charge))
        self.candidates = possible_steps(R, P, labels)
        for s in self.candidates[:12]:
            if s.changed:
                found = mechanisms(s, helper)
                for m in found if not ions(s) else ():
                    m.extra = MORE * (len(s.changed) - min(len(t.changed) for t in self.candidates))
                    m.sum_up()
                self.mechanisms += found
        if network() and (not ions(self.candidates[0]) or within_dipoles(self.candidates[0])):          # the rules choose which are worth a closer look
            self.mechanisms, asked = sorted(self.mechanisms, key=lambda m: m.rank)[:LOOK], {}
            for m in self.mechanisms:
                m.refine(asked)
        first = self.candidates[0]
        self.torsion = None
        if first.changed and not self.mechanisms:
            raise InputError('No way from the reactant to the product was found in which every atom keeps a possible number of bonds. Add an intermediate and treat both parts one after the other.')
        if not first.changed:
            turn = inverted(first.R, first.P) if first.R.xyz is not None and first.P.xyz is not None else []
            if turn:
                for c, h, rest, w in turn[:1]:
                    self.mechanisms += epimerisation(first.R, first.P, c, h, rest, w)
                if len(turn) > 1:
                    self.notes.append('More than one centre changes its handedness; the plan treats %s first.' % tag(first, turn[0][0]))
            elif first.R.xyz is not None and first.P.xyz is not None:
                best = rotation(first.R, first.P)
                shapes = first.R.given and first.P.given        # drawn molecules have no shape apart from their double bonds
                if best is None or not shapes and first.R.order[pair(*best[0][1:3])] != 2:
                    raise InputError('Reactant and product are the same molecule.' + ('' if shapes else ' For a change of shape give both as structures.'))
                self.torsion = best
                if sum(shown(first.P)[1].get(b, (0, 0, 0))[2] * v[2] < 0 for b, v in shown(first.R)[1].items()) > 1:
                    self.notes.append('More than one double bond turns; the plan treats %s first.' % dash(first, pair(*best[0][1:3])))
                m = Mechanism(first, [first.R, first.P], [0., 0.], [0.], (), [])
                m.height = m.rank = 0.
                self.mechanisms = [m]
        if not self.mechanisms:
            raise InputError('Reactant and product are the same molecule.')
        kept = {}
        for m in sorted(self.mechanisms, key=lambda m: (round(m.height, 1), m.rank)):
            key = tuple(tuple(sorted((k, *sorted((s.el[i], s.el[j]))) for k, bs in (('x', s.broken), ('+', s.made)) for i, j in bs)) for s in m.steps), m.helpers, round(m.height, 1)
            kept.setdefault(key, m)
        best = min(kept.values(), key=lambda m: m.rank)         # the recommended one, then the others by their highest points
        self.mechanisms = [best] + [m for m in kept.values() if m is not best and m.height < best.height + 45][:most - 1]
        for m in self.mechanisms:
            m.name = mechanism_name(m) if self.torsion is None else 'Rotation around %s' % dash(first, pair(*self.torsion[0][1:3]))
        if first.skipped:
            self.notes.append('The molecule has many equal bonds; not all ways to match the atoms were tried. Give both sides with the same order of the atoms to be sure.')

    def build(self, which=0, spacing=None, force=None, images=21):
        """Structures, variables, walls and windows for every step of one mechanism."""
        m, out = self.mechanisms[which], []
        state = m.states[0]
        for k, (nxt, old) in enumerate(zip(m.states[1:], m.steps)):
            last = k == len(m.steps) - 1
            target = nxt
            if last and self.P.xyz is not None and not m.helpers and self.torsion is None and nxt.xyz is None:
                q = m.base.P
                if set(q.sigma) == set(nxt.sigma):
                    target = Mol(q.el, q.xyz, q.sigma, q.charge, None, q.title, q.free, q.given)
            if target.xyz is None:
                learn_sides(target, state, m.base.P)
            s = Part()
            s.step = step = Step(state, target, old.broken, old.made)
            s.lengths, s.source = middle_lengths(step)
            if self.torsion is not None:
                s.path = self.turn(step, images)
                s.guesses = [(s.path[images // 2], 0.)]
            else:
                many = 30 if step.n < 60 else 16
                s.guesses = middles(step, s.lengths, many)
                if s.guesses[0][1] > 3:
                    s.guesses, s.step = min(((middles(t, s.lengths, many), t) for t in [step, *relabelled(step)]), key=lambda g: g[0][0][1])
                    step = s.step
                s.path = way(step, s.guesses[0][0], images)
            s.name, s.text = step_name(step), step_text(step)
            s.cvs, s.two = variables(step, self.torsion and self.torsion[0], s.path)
            s.cv = s.cvs[0]
            if self.torsion is not None:
                s.name, s.text = m.name, 'No bond changes'
            for c in s.cvs + (s.two or []):
                v = c.values(s.path)
                c.ends = [float(v[0]), float(v[images // 2]), float(v[-1])]
                way_ = np.diff(v) * np.sign(v[-1] - v[0])
                c.steady = float((way_ > -.02 * abs(v[-1] - v[0])).mean())
            s.walls = walls(step, s.cv, s.path)
            s.windows, s.force = windows(s.cv, s.path, spacing, force)
            s.barrier, s.energy = m.heights[k], m.energies[k + 1]
            s.fact, s.papers, s.known = evidence(step), papers(step, s.cv, m.helpers), known(step)
            out.append(s)
            end = Mol(step.el, s.path[-1], target.sigma, target.charge, None, '', target.free, False)
            end.settle(target.charge, (target.order, target.q))
            end.hand, end.side = nxt.hand, nxt.side
            state = end
        self.mechanism, self.parts = m, out
        self.notes = [n for n in self.notes if n != ALKALINE and not n.startswith(SHAKY)] + ([ALKALINE] if any(alkaline(s.step) for s in out) else [])
        self.notes += ['%s %d of this mechanism may not exist: of such states about %d in 100 kept their bonds when they were optimised (GFN2-xTB, water). Optimise it first; if it falls apart, '
                       'the steps beside it are one step.' % (SHAKY, k, round(100 * h)) for k, h in enumerate(m.holds, 1) if h is not None and h < .5]
        return self

    def turn(self, step, images):
        """Rotate one side of the molecule from the first to the second value of the torsion."""
        t, a, b = self.torsion
        near, x = step.near, step.R.xyz
        side, seen = [t[2]], {t[1], t[2]}
        for i in side:
            for j in near[i]:
                if j not in seen:
                    seen.add(j)
                    side.append(j)
        u = (x[t[2]] - x[t[1]]) / np.linalg.norm(x[t[2]] - x[t[1]])
        out = []
        for f in np.linspace(0, math.radians(b - a), images):
            y, p = x.copy(), x[side] - x[t[1]]
            y[side] = x[t[1]] + p * math.cos(f) + np.cross(u, p) * math.sin(f) + np.outer(p @ u, u) * (1 - math.cos(f))
            out.append(y)
        return np.array(out)


# ---------------------------------------------------------------- papers
# A fixed list. The program chooses from it by the kind of step (papers) and never makes up a reference.
# findmechanism_papers.json holds what Crossref says about every DOI. The tests compare each entry with it, and check_papers asks Crossref again.

PAPERS = {
    'chandrasekhar1985': ('Chandrasekhar, Smith, Jorgensen', 'Theoretical examination of the SN2 reaction involving chloride ion and methyl chloride in the gas phase and aqueous solution', 'J. Am. Chem. Soc.', 1985, '107, 154–163', '10.1021/ja00287a028'),
    'rudorff2020': ('von Rudorff, Heinen, Bragato, von Lilienfeld', 'Thousands of reactants and transition states for competing E2 and SN2 reactions', 'Mach. Learn.: Sci. Technol.', 2020, '1, 045026', '10.1088/2632-2153/aba822'),
    'jorgensen1987': ('Jorgensen, Buckner, Huston, Rossky', 'Hydration and energetics for tert-butyl chloride ion pairs in aqueous solution', 'J. Am. Chem. Soc.', 1987, '109, 1891–1899', '10.1021/ja00241a001'),
    'moreoferrall1970': ("More O'Ferrall", 'Relationships between E2 and E1cB mechanisms of β-elimination', 'J. Chem. Soc. B', 1970, '274–277', '10.1039/j29700000274'),
    'goldstein1996': ('Goldstein, Beno, Houk', 'Density functional theory prediction of the relative energies and isotope effects for the concerted and stepwise mechanisms of the Diels–Alder reaction of butadiene and ethylene', 'J. Am. Chem. Soc.', 1996, '118, 6036–6043', '10.1021/ja9601494'),
    'vance1988': ('Vance, Rondan, Houk et al.', 'Transition structures for the Claisen rearrangement', 'J. Am. Chem. Soc.', 1988, '110, 2314–2315', '10.1021/ja00215a059'),
    'wiest1994a': ('Wiest, Houk', 'On the transition state of the chorismate–prephenate rearrangement', 'J. Org. Chem.', 1994, '59, 7582–7584', '10.1021/jo00104a008'),
    'wiest1994b': ('Wiest, Black, Houk', 'Density functional theory isotope effects and activation energies for the Cope and Claisen rearrangements', 'J. Am. Chem. Soc.', 1994, '116, 10336–10337', '10.1021/ja00101a078'),
    'woodward1969': ('Woodward, Hoffmann', 'The conservation of orbital symmetry', 'Angew. Chem. Int. Ed. Engl.', 1969, '8, 781–853', '10.1002/anie.196907811'),
    'kirmse1984': ('Kirmse, Rondan, Houk', 'Stereoselective substituent effects on conrotatory electrocyclic reactions of cyclobutenes', 'J. Am. Chem. Soc.', 1984, '106, 7989–7991', '10.1021/ja00337a067'),
    'loncharich1987': ('Loncharich, Houk', 'Transition structures of ene reactions of ethylene and formaldehyde with propene', 'J. Am. Chem. Soc.', 1987, '109, 6947–6952', '10.1021/ja00257a008'),
    'ess2007': ('Ess, Houk', 'Distortion/interaction energy control of 1,3-dipolar cycloaddition reactivity', 'J. Am. Chem. Soc.', 2007, '129, 10646–10647', '10.1021/ja0734086'),
    'zhan2000': ('Zhan, Landry, Ornstein', 'Reaction pathways and energy barriers for alkaline hydrolysis of carboxylic acid esters in water studied by a hybrid supermolecule-polarizable continuum approach', 'J. Am. Chem. Soc.', 2000, '122, 2621–2627', '10.1021/ja9937932'),
    'gunaydin2008': ('Gunaydin, Houk', 'Molecular dynamics prediction of the mechanism of ester hydrolysis in water', 'J. Am. Chem. Soc.', 2008, '130, 15232–15233', '10.1021/ja8050525'),
    'wolfe1995': ('Wolfe, Kim, Yang et al.', 'Hydration of the carbonyl group. A theoretical study of the cooperative mechanism', 'J. Am. Chem. Soc.', 1995, '117, 4240–4260', '10.1021/ja00120a005'),
    'cucinotta2006': ('Cucinotta, Ruini, Catellani et al.', 'Ab initio molecular dynamics study of the keto–enol tautomerism of acetone in solution', 'ChemPhysChem', 2006, '7, 1229–1234', '10.1002/cphc.200600007'),
    'hall1998': ('Hall, Smith', 'High-level ab initio molecular orbital calculations of imine formation', 'J. Phys. Chem. A', 1998, '102, 4930–4938', '10.1021/jp9810825'),
    'kwan2018': ('Kwan, Zeng, Besser, Jacobsen', 'Concerted nucleophilic aromatic substitutions', 'Nat. Chem.', 2018, '10, 917–923', '10.1038/s41557-018-0079-7'),
    'wu1987': ('Wu, Houk', 'Theoretical transition structures for hydride transfer to methyleneiminium ion from methylamine and dihydropyridine. On the nonlinearity of hydride transfers', 'J. Am. Chem. Soc.', 1987, '109, 2226–2227', '10.1021/ja00241a074'),
    'li1990': ('Li, Paddon-Row, Houk', 'Transition structures for the aldol reactions of anionic, lithium, and boron enolates', 'J. Org. Chem.', 1990, '55, 481–493', '10.1021/jo00289a020'),
    'krenske2016': ('Krenske, Petter, Houk', 'Kinetics and thermodynamics of reversible thiol additions to mono- and diactivated Michael acceptors: implications for the design of drugs that bind covalently to cysteines', 'J. Org. Chem.', 2016, '81, 11726–11733', '10.1021/acs.joc.6b02188'),
    'bach1996': ('Bach, Canepa', 'Electronic factors influencing the decarboxylation of β-keto acids. A model enzyme study', 'J. Org. Chem.', 1996, '61, 6346–6353', '10.1021/jo960356m'),
    'klahn2006': ('Klähn, Rosta, Warshel', 'On the mechanism of hydrolysis of phosphate monoesters dianions in solutions and proteins', 'J. Am. Chem. Soc.', 2006, '128, 15310–15323', '10.1021/ja065470t'),
    'rosta2008': ('Rosta, Kamerlin, Warshel', 'On the interpretation of the observed linear free energy relationship in phosphate hydrolysis: a thorough computational study of phosphate diester hydrolysis in solution', 'Biochemistry', 2008, '47, 3725–3735', '10.1021/bi702106m'),
    'tuckerman1997': ('Tuckerman, Marx, Klein, Parrinello', 'On the quantum nature of the shared proton in hydrogen bonds', 'Science', 1997, '275, 817–820', '10.1126/science.275.5301.817'),
    'raucci2022': ('Raucci, Rizzi, Parrinello', 'Discover, sample, and refine: exploring chemistry with enhanced sampling techniques', 'J. Phys. Chem. Lett.', 2022, '13, 1424–1430', '10.1021/acs.jpclett.1c03993'),
    'cohen1968': ('Cohen, Marcus', 'Slope of free energy plots in chemical kinetics', 'J. Phys. Chem.', 1968, '72, 4249–4256', '10.1021/j100858a052'),
    'zhao2023': ('Zhao, Vaddadi, Woulfe et al.', 'Comprehensive exploration of graphically defined reaction spaces', 'Sci. Data', 2023, '10, 145', '10.1038/s41597-023-02043-z'),
    'torrie1977': ('Torrie, Valleau', 'Nonphysical sampling distributions in Monte Carlo free-energy estimation: umbrella sampling', 'J. Comput. Phys.', 1977, '23, 187–199', '10.1016/0021-9991(77)90121-8'),
    'kumar1992': ('Kumar, Rosenberg, Bouzida et al.', 'The weighted histogram analysis method for free-energy calculations on biomolecules. I. The method', 'J. Comput. Chem.', 1992, '13, 1011–1021', '10.1002/jcc.540130812'),
    'senn2009': ('Senn, Thiel', 'QM/MM methods for biomolecular systems', 'Angew. Chem. Int. Ed.', 2009, '48, 1198–1229', '10.1002/anie.200802019'),
    'walker2008': ('Walker, Crowley, Case', 'The implementation of a fast and accurate QM/MM potential method in Amber', 'J. Comput. Chem.', 2008, '29, 1019–1031', '10.1002/jcc.20857'),
    'gaus2011': ('Gaus, Cui, Elstner', 'DFTB3: extension of the self-consistent-charge density-functional tight-binding method (SCC-DFTB)', 'J. Chem. Theory Comput.', 2011, '7, 931–948', '10.1021/ct100684s'),
    'gaus2013': ('Gaus, Goez, Elstner', 'Parametrization and benchmark of DFTB3 for organic molecules', 'J. Chem. Theory Comput.', 2013, '9, 338–354', '10.1021/ct300849w'),
    'wang2004': ('Wang, Wolf, Caldwell et al.', 'Development and testing of a general amber force field', 'J. Comput. Chem.', 2004, '25, 1157–1174', '10.1002/jcc.20035'),
    'jakalian2002': ('Jakalian, Jack, Bayly', 'Fast, efficient generation of high-quality atomic charges. AM1-BCC model: II. Parameterization and validation', 'J. Comput. Chem.', 2002, '23, 1623–1641', '10.1002/jcc.10128'),
    'jorgensen1983': ('Jorgensen, Chandrasekhar, Madura et al.', 'Comparison of simple potential functions for simulating liquid water', 'J. Chem. Phys.', 1983, '79, 926–935', '10.1063/1.445869'),
    'chai2008': ('Chai, Head-Gordon', 'Long-range corrected hybrid density functionals with damped atom–atom dispersion corrections', 'Phys. Chem. Chem. Phys.', 2008, '10, 6615', '10.1039/b810189b'),
    'marenich2009': ('Marenich, Cramer, Truhlar', 'Universal solvation model based on solute electron density and on a continuum model of the solvent defined by the bulk dielectric constant and atomic surface tensions', 'J. Phys. Chem. B', 2009, '113, 6378–6396', '10.1021/jp810292n'),
    'peng1996': ('Peng, Ayala, Schlegel, Frisch', 'Using redundant internal coordinates to optimize equilibrium geometries and transition states', 'J. Comput. Chem.', 1996, '17, 49–56', '10.1002/(sici)1096-987x(19960115)17:1<49::aid-jcc5>3.0.co;2-0'),
    'fukui1981': ('Fukui', 'The path of chemical reactions: the IRC approach', 'Acc. Chem. Res.', 1981, '14, 363–368', '10.1021/ar00072a001'),
    'asgeirsson2021': ('Ásgeirsson, Birgisson, Bjornsson et al.', 'Nudged elastic band method for molecular reactions using energy-weighted springs combined with eigenvector following', 'J. Chem. Theory Comput.', 2021, '17, 4929–4945', '10.1021/acs.jctc.1c00462'),
    'tribello2014': ('Tribello, Bonomi, Branduardi et al.', 'PLUMED 2: new feathers for an old bird', 'Comput. Phys. Commun.', 2014, '185, 604–613', '10.1016/j.cpc.2013.09.018'),
    'nest2019': ('The PLUMED consortium', 'Promoting transparency and reproducibility in enhanced molecular simulations', 'Nat. Methods', 2019, '16, 670–673', '10.1038/s41592-019-0506-8'),
    'barducci2008': ('Barducci, Bussi, Parrinello', 'Well-tempered metadynamics: a smoothly converging and tunable free-energy method', 'Phys. Rev. Lett.', 2008, '100, 020603', '10.1103/PhysRevLett.100.020603')}
METHODS = {'Amber': ('torrie1977', 'kumar1992', 'senn2009', 'walker2008', 'gaus2011', 'gaus2013', 'wang2004', 'jakalian2002', 'jorgensen1983'),
           'Gaussian': ('chai2008', 'marenich2009', 'peng1996', 'fukui1981'), 'ORCA': ('asgeirsson2021', 'marenich2009'), 'PLUMED': ('tribello2014', 'nest2019', 'barducci2008'),
           'Ranking of the mechanisms': ('cohen1968', 'zhao2023')}


def cite(key):
    who, title, journal, year, pages, doi = PAPERS[key]
    return dict(key=key, authors=who, title=title, journal=journal, year=year, pages=pages, doi=doi, url='https://doi.org/' + urllib.parse.quote(doi, safe='/().:;'))


def paper_records():
    """What Crossref and OpenAlex said about the papers, and on which day."""
    with open(os.path.join(HERE, 'findmechanism_papers.json'), encoding='utf-8') as f:
        return json.load(f)


def crossref(doi):
    """The record of a DOI at Crossref, the registry where the publishers enter their papers. None: there is no such DOI."""
    ask = urllib.request.Request('https://api.crossref.org/works/' + urllib.parse.quote(doi, safe=''), headers={'User-Agent': 'FindMechanism/' + __version__})
    try:
        with urllib.request.urlopen(ask, timeout=30) as f:
            m = json.load(f)['message']
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None
        raise
    return dict(doi=m['DOI'], title=': '.join(m['title'][:1] + m.get('subtitle', [])[:1]), authors=[a.get('family') or a.get('name', '') for a in m.get('author', [])],
                journal=m.get('short-container-title', [])[:1] + m.get('container-title', [])[:1], volume=m.get('volume', ''), pages=m.get('page') or m.get('article-number') or '',
                years=sorted({m[k]['date-parts'][0][0] for k in ('issued', 'published-print', 'published-online') if k in m}),
                notices=['%s %s' % (u.get('type', 'notice'), u.get('DOI', '')) for u in m.get('updated-by', [])])


def letters(text):
    """Only the letters and numbers, without accents and tags: to compare titles and names."""
    text = unicodedata.normalize('NFKD', html.unescape(re.sub(r'<[^>]+>', '', text)))
    return ''.join(c for c in text.lower() if c.isalnum())


def same_journal(short, names):
    """"Nat. Chem." is Nature Chemistry: every short word begins a word of the name, in this order."""
    for name in names:
        rest = iter(re.findall(r'\w+', name.lower()))
        if letters(short) == letters(name) or all(any(w.startswith(s) for w in rest) for s in re.findall(r'\w+', short.lower())):
            return True
    return False


def paper_faults(key, record):
    """Where the entry of a paper in this program differs from the record of its DOI."""
    if not record:
        return ['no record of this DOI']
    c, out = cite(key), []
    who = [letters(re.sub('^The ', '', w.strip())) for w in c['authors'].replace(' et al.', '').split(',')]
    real = [letters(re.sub('^The ', '', w)) for w in record['authors']]
    if len(real) < len(who) or not all(r and w.endswith(r) for w, r in zip(who, real)) or (len(real) > len(who)) != ('et al.' in c['authors']):      # Crossref has "O'Ferrall" for More O'Ferrall
        out.append('authors: ' + ', '.join(record['authors'][:6]))
    if letters(c['title']) not in (letters(record['title']), letters(record['title'].split(': ')[0])):
        out.append('title: ' + record['title'])
    if not same_journal(c['journal'], record['journal']):
        out.append('journal: ' + ', '.join(record['journal']))
    if c['year'] not in record['years']:
        out.append('year: ' + ', '.join(map(str, record['years'])))
    volume, _, pages = c['pages'].rpartition(', ')
    if volume and volume != record['volume']:
        out.append('volume: ' + record['volume'])
    if letters(pages) != letters(record['pages']):
        out.append('pages: ' + record['pages'])
    return out + ['the publisher gives notice of a ' + n for n in record['notices']]


def check_papers(ask=crossref):
    """Look every paper up at its registry: (True, False or None for no answer, words). Only the DOIs are sent."""
    for key in PAPERS:
        c = cite(key)
        name = '%s, %s %d, doi:%s' % (c['authors'], c['journal'], c['year'], c['doi'])
        try:
            faults = paper_faults(key, ask(c['doi']))
        except (OSError, ValueError, KeyError) as e:
            yield None, '%s: Crossref gave no answer (%s)' % (name, e)
            continue
        yield not faults, name + ''.join('\n        ' + w for w in faults)


def papers(step, cv=None, helpers=()):
    """Papers on this kind of step: (key, how it relates). Nothing is returned when the collection has no match."""
    name, el, near, out = step_name(step), step.el, step.near, []
    hops = step.hops()
    used = {pair(d, h) for d, h, _ in hops} | {pair(h, a) for _, h, a in hops}
    heavy = [b for b in step.broken + step.made if b not in used]
    core = {a for b in heavy for a in b}
    halide = any(el[a] in ('F', 'Cl', 'Br', 'I') for a in core)
    ion = ionic(step) and not within_dipoles(step)
    centre = next((a for a in core if is_carbonyl(step.R, a, near) is not None or is_carbonyl(step.P, a, step.after) is not None), None)
    if name.startswith('SN2'):
        out = [('chandrasekhar1985', 'Same type of reaction, followed in water with the same kind of variable: the difference of the two distances at carbon.')]
        out += [('rudorff2020', 'Data set of transition states of SN2 and E2 with halides.')] if halide else []
    elif name.startswith('E2'):
        out = [('rudorff2020', 'Data set of transition states of E2 and SN2.'), ('moreoferrall1970', 'Which of the two bonds goes first; the reason to look at both distances.')]
    elif name.startswith('Loss of the leaving group') or name.startswith('Capture of the cation') and any(el[a] == 'C' and step.R.q[a] > 0 for a in core) and ion:
        out = [('jorgensen1987', 'Ion pairs of a tertiary halide in water.')] if halide or 'Loss' in name else []
    elif 'Diels' in name:
        out = [('goldstein1996', 'Concerted against stepwise for butadiene and ethylene.'), ('woodward1969', 'Why it is allowed in one step.')]
    elif '1,3-dipolar' in name:
        out = [('ess2007', 'Barriers of 1,3-dipolar cycloadditions.')]
    elif 'Claisen' in name:
        out = [('vance1988', 'Transition structure of this rearrangement.'), ('wiest1994b', 'Barriers of the Claisen and Cope rearrangements.')]
        out += [('wiest1994a', 'The same rearrangement with two carboxylates.')] if step.R.charge == -2 else []
        out += [('raucci2022', 'Free energy of a Claisen rearrangement with another variable, built from contacts between the atoms. Input at plumed-nest.org, plumID:22.004.')]
    elif 'Cope' in name:
        out = [('wiest1994b', 'Barriers of the Cope and Claisen rearrangements.'), ('woodward1969', 'Why it is allowed in one step.')]
    elif name.startswith('Electrocyclic'):
        out = [('woodward1969', 'Selection rules for the ring opening and closure.')] + ([('kirmse1984', 'Ring opening of cyclobutenes.')] if len(step.ring()) == 4 else [])
    elif 'sigmatropic' in name or 'hydrogen shift' in name or '[2+2]' in name or '[4+2]' in name:
        out = [('woodward1969', 'Selection rules for this class of reactions.')]
    elif name.startswith('Ene'):
        out = [('loncharich1987', 'Transition structures of ene reactions of propene.')]
    elif name.startswith('Hydride'):
        out = [('wu1987', 'Transition structures of hydride transfer, also from dihydropyridine.')]
    elif 'CO2' in name:
        out = [('bach1996', 'Decarboxylation of β-keto acids.')]
    elif any(el[a] == 'P' for a in core):
        p = next(a for a in core if el[a] == 'P')
        out = [('rosta2008', 'Hydrolysis of phosphate diesters in solution.') if sum(any(el[y] == 'C' for y in near[x]) for x in near[p]) > 1 else ('klahn2006', 'Hydrolysis of phosphate monoesters.')]
    elif centre is not None:
        others = [el[x] for b in heavy for x in b if centre in b and x != centre]
        ester = sum(el[x] in ('O', 'N', 'S') for x in set(near[centre]) | set(step.after[centre])) > 2
        if 'C' in others:
            out = [('li1990', 'Transition structures of aldol additions.'), ('raucci2022', 'Free energy of an aldol reaction with a learned variable. Input at plumed-nest.org, plumID:22.004.')]
        elif 'N' in others:
            out = [('hall1998', 'Imine formation: addition of the amine, then loss of water.')]
        elif 'O' in others and ester:
            out = [('zhan2000', 'Attack of hydroxide on esters in water.')] if ion else [('gunaydin2008', 'Hydrolysis of an ester in neutral water.')]
            out += [('wolfe1995', 'Water molecules that carry the proton during the addition.')] if hops and not ion else []
        elif 'O' in others:
            out = [('wolfe1995', 'Addition of water to C=O with further water molecules that carry the proton; read backwards for the cleavage.')] if not ion or hops else []
    elif name.startswith('Bond cleavage') and any(el[a] == 'C' for a in core) and any(el[a] == 'O' for a in core) and any(el[x] == 'N' for a in core for x in near[a]):
        out = [('hall1998', 'Imine formation: addition of the amine, then loss of water.')]
    elif any(is_ring_atom(step, a) for a in core) and any(el[a] in ('F', 'Cl', 'Br', 'I', 'O', 'N', 'S') for a in core) and (name.startswith('Addition') or name.startswith('Bond cleavage') or name.startswith('Substitution')):
        out = [('kwan2018', 'Substitution at aromatic rings; many cases run in one step, so compare both mechanisms.')]
    elif name.startswith('Addition') and any(el[a] == 'S' for a in core):
        out = [('krenske2016', 'Addition of thiols to activated alkenes.')]
    elif hops and not heavy:
        if any('C' in (el[d], el[a]) and any(is_carbonyl(m, x, k) is not None for x in near[d] + near[a] for m, k in ((step.R, near), (step.P, step.after))) for d, h, a in hops):
            out = [('cucinotta2006', 'Keto–enol change of acetone in water.')]
        elif all(el[d] == el[a] == 'O' for d, h, a in hops):
            out = [('tuckerman1997', 'The shared proton between two oxygens in water complexes: nearly classical in H5O2+, while in H3O2- its quantum motion matters. Classical MD leaves this out.')]
    if cv is not None and cv.kind == 'distance' and any(w > 0 for w, _, _ in cv.terms) and any(w < 0 for w, _, _ in cv.terms) and not any(k == 'chandrasekhar1985' for k, _ in out):
        out.append(('chandrasekhar1985', 'For the form of the variable: an early free energy profile along a difference of two distances (an SN2 reaction).'))
    return out


def is_ring_atom(step, a):
    """A carbon in a ring of six with double bonds, before or after."""
    return step.el[a] == 'C' and any(len(r) == 6 and a in r and sum(step.R.order.get(pair(i, j), 1) == 2 for i, j in itertools.combinations(r, 2) if pair(i, j) in step.R.order) >= 2
                                    for r in rings(step.n, step.near))


def known(step):
    """Up to three small reactions with the same pattern of bond changes: number and name of the data set, SMILES, barrier."""
    if not plain_step(step):
        return None
    rows = library()['examples'].get(patterns(step)[1])
    return dict(rows=[dict(id=i, set=SET_OF[i.split('_')[0]], smiles=s, barrier=e) for i, s, e in rows]) if rows else None


# ---------------------------------------------------------------- input files

SOLVENT = 'water'
DFTB = {'H', 'C', 'N', 'O', 'F', 'S', 'P', 'Cl', 'Br', 'I', 'Na', 'K', 'Mg', 'Ca', 'Zn'}      # elements of the 3ob-3-1 set


def xyz_text(el, frames, notes=None):
    frames = np.asarray(frames)
    frames = frames[None] if frames.ndim == 2 else frames
    return ''.join('%d\n%s\n' % (len(el), notes[k] if notes else '') + ''.join('%-2s %12.6f %12.6f %12.6f\n' % (e, *p) for e, p in zip(el, x)) for k, x in enumerate(frames))


def atoms_text(el, x):
    return ''.join(' %-2s %14.8f %14.8f %14.8f\n' % (e, *p) for e, p in zip(el, x))


def plain(text):
    """Only signs that Gaussian allows in a title."""
    return re.sub(r'[^A-Za-z0-9,.()=+ ]+', ' ', text).strip()


BARRIER = r'''#!/usr/bin/env python3
"""Barrier and reaction energy from the outputs in this folder: python3 barrier.py

Energy: the single point at the better level. Free energy: the same plus the thermal correction (298 K, 1 atm) of the frequencies at the optimised structure.
"""
import re
END, ENERGY, THERMAL, TABLE, MODES, IMAGINARY = r"%s", r"%s", r"%s", r"%s", r"%s", r"%s"
STATES = FILES


def read(name):
    try:
        with open(name, errors='replace') as f:
            text = f.read()
    except IOError:
        raise SystemExit(name + ' is missing. Run that calculation first.')
    if END not in text:
        raise SystemExit(name + ' did not end normally.')
    return text


def last(pattern, name, text):
    found = re.findall(pattern, text)
    if not found:
        raise SystemExit(name + ' does not hold what is needed: ' + pattern)
    return float(found[-1])


rows = []
for state in ('reactant', 'transition state', 'product'):
    freq, single = STATES[state]
    text = read(freq)
    count, want = len(re.findall(IMAGINARY, ' '.join(re.findall(MODES, text.split(TABLE)[-1])))), int(state == 'transition state')
    if count != want:
        print('%%s has %%d imaginary frequencies, %%s has %%d. The numbers below do not hold.' %% (freq, count, 'a transition state' if want else 'a minimum', want))
    energy = last(ENERGY, single, read(single))
    rows.append((state, energy, energy + last(THERMAL, freq, text)))
print('%%-18s %%12s %%12s   kcal/mol, reactant = 0' %% ('', 'energy', 'free energy'))
for state, energy, free in rows:
    print('%%-18s %%12.1f %%12.1f' %% (state, (energy - rows[0][1]) * 627.5095, (free - rows[0][2]) * 627.5095))
'''


def gaussian_files(part, options):
    """Scan, transition state, reaction path and both ends, in the order in which they are needed."""
    s, el, path = part.step, part.step.el, part.path
    level = '%s/%s' % (options['method'], options['basis'])
    solvent = ' scrf=(smd,solvent=%s)' % options['solvent'] if options['solvent'] else ''
    cm = '%d %d' % (s.R.charge, part.spin)
    mid = len(path) // 2
    def job(name, route, title, x=None, tail='', old=None):
        head = '%%nprocshared=%d\n%%mem=%dGB\n' % (options['cores'], options['memory']) + ('%%oldchk=%s.chk\n' % old if old else '') + '%%chk=%s.chk\n#p %s %s%s\n\n%s\n\n%s\n' % (name, level, route, solvent, plain(title), cm)
        return head + (atoms_text(el, x) if x is not None else '') + '\n' + (tail + '\n' if tail else '')
    out = {}
    out['1_reactant.gjf'] = job('1_reactant', 'opt freq', part.name + ', reactant', path[0])
    out['1_product.gjf'] = job('1_product', 'opt freq', part.name + ', product', path[-1])
    lead = part.scan
    if lead:
        (i, j), start, end = lead
        n = max(int(round(abs(end - start) / .1)), 1)
        others = ''.join('B %d %d F\n' % (a + 1, b + 1) for a, b in part.scan_fixed)
        out['2_scan.gjf'] = job('2_scan', 'opt=(modredundant,loose)', '%s, scan of %s' % (part.name, dash(s, (i, j))), path[0 if part.scan_from == 'R' else -1],
                                'B %d %d S %d %.4f\n%s' % (i + 1, j + 1, n, (end - start) / n, others))
    if s.changed:
        out['3_ts_relax.gjf'] = job('3_ts_relax', 'opt=(modredundant,loose)', part.name + ', guess with the reacting bonds held', path[mid], ''.join('B %d %d F\n' % (i + 1, j + 1) for i, j in s.changed))
        tail = '%%nprocshared=%d\n%%mem=%dGB\n%%oldchk=3_ts_relax.chk\n%%chk=4_ts.chk\n#p %s opt=(ts,calcfc,noeigentest,nofreeze) freq geom=(check,newdefinition) guess=read%s\n\n%s, transition state\n\n%s\n\n' % (
            options['cores'], options['memory'], level, solvent, plain(part.name), cm)
        out['4_ts.gjf'] = tail
        for way_ in ('forward', 'reverse'):
            out['5_irc_%s.gjf' % way_] = '%%nprocshared=%d\n%%mem=%dGB\n%%oldchk=4_ts.chk\n%%chk=5_irc_%s.chk\n#p %s irc=(rcfc,%s,maxpoints=40,stepsize=10) geom=check guess=read%s\n\n%s, path %s\n\n%s\n\n' % (
                options['cores'], options['memory'], way_, level, way_, solvent, plain(part.name), way_, cm)
        three = ''.join('%s, %s\n\n%s\n%s\n' % (plain(part.name), w, cm, atoms_text(el, path[k])) for w, k in (('reactant', 0), ('product', -1), ('guess', mid)))
        out['alternative_qst3.gjf'] = '%%nprocshared=%d\n%%mem=%dGB\n%%chk=qst3.chk\n#p %s opt=(qst3,calcfc) freq%s\n\n' % (options['cores'], options['memory'], level, solvent) + three + '\n'
        for state, old in (('reactant', '1_reactant'), ('ts', '4_ts'), ('product', '1_product')):
            out['6_energy_%s.gjf' % state] = '%%nprocshared=%d\n%%mem=%dGB\n%%oldchk=%s.chk\n%%chk=6_energy_%s.chk\n#p %s/%s geom=check guess=read%s\n\n%s, energy of the %s\n\n%s\n\n' % (
                options['cores'], options['memory'], old, state, options['method'], options['energy_basis'], solvent, plain(part.name), 'transition state' if state == 'ts' else state, cm)
        out['barrier.py'] = BARRIER.replace('FILES', """{'reactant': ('1_reactant.log', '6_energy_reactant.log'), 'transition state': ('4_ts.log', '6_energy_ts.log'), 'product': ('1_product.log', '6_energy_product.log')}""") % (
            'Normal termination', r'SCF Done:  E\(\S+ = +(-?[\d.]+)', r'Thermal correction to Gibbs Free Energy= +(-?[\d.]+)', 'Harmonic frequencies (cm**-1)', r'Frequencies -- .*', r'-\d')
    return out


def orca_files(part, options):
    s, el, path = part.step, part.step.el, part.path
    solvent = '\n%%cpcm\n  smd true\n  SMDsolvent "%s"\nend' % options['solvent'] if options['solvent'] else ''
    head = '%%pal nprocs %d end\n%%maxcore %d%s\n' % (options['cores'], max(int(options['memory'] * 750 / options['cores']), 500), solvent)
    cm = '%d %d' % (s.R.charge, part.spin)
    out = {'reactant.xyz': xyz_text(el, path[0]), 'product.xyz': xyz_text(el, path[-1]), 'ts_guess.xyz': xyz_text(el, path[len(path) // 2])}
    for w in ('reactant', 'product'):
        out['1_%s.inp' % w] = '# %s: %s\n! %s Opt Freq\n%s* xyzfile %s %s.xyz\n' % (plain(part.name), w, options['orca'], head, cm, w)
    out['2_neb_ts.inp'] = ('# %s: path between the two optimised ends, then the transition state\n! %s NEB-TS Freq\n%s%%neb\n  NEB_End_XYZFile "1_product.xyz"\n  NEB_TS_XYZFile "ts_guess.xyz"\n'
                           '  NImages 8\nend\n* xyzfile %s 1_reactant.xyz\n') % (part.name, options['orca'], head, cm)
    out['3_irc.inp'] = '# %s: from the transition state down to both sides\n! %s IRC\n%s%%irc\n  InitHess calc_anfreq\nend\n* xyzfile %s 2_neb_ts_NEB-TS_converged.xyz\n' % (part.name, options['orca'], head, cm)
    for state, xyz in (('reactant', '1_reactant.xyz'), ('ts', '2_neb_ts_NEB-TS_converged.xyz'), ('product', '1_product.xyz')):
        out['4_energy_%s.inp' % state] = '# %s: energy of the %s\n! %s\n%s* xyzfile %s %s\n' % (part.name, 'transition state' if state == 'ts' else state, options['orca_energy'], head, cm, xyz)
    out['barrier.py'] = BARRIER.replace('FILES', """{'reactant': ('1_reactant.out', '4_energy_reactant.out'), 'transition state': ('2_neb_ts.out', '4_energy_ts.out'), 'product': ('1_product.out', '4_energy_product.out')}""") % (
        'ORCA TERMINATED NORMALLY', r'FINAL SINGLE POINT ENERGY +(-?[\d.]+)', r'G-E\(el\) +\.\.\. +(-?[\d.]+)', 'VIBRATIONAL FREQUENCIES', r'.*\*\*\*imaginary mode\*\*\*', r'imaginary')
    return out


def numbers(xs):
    return ','.join('%d' % x for x in xs)


def rst(cv, at, force, low=None, move=None, steps=0, to=lambda a: a + 1, note=''):
    """One &rst of Amber: held at `at`, or only below `low` as a wall."""
    if cv.kind == 'torsion':
        ids, weights, wide = [to(a) for a in cv.terms], '', 180.
    else:
        ids = [to(a) for _, i, j in cv.terms for a in (i, j)]
        single = len(cv.terms) == 1 and cv.terms[0][0] == 1
        weights, wide = '' if single else ' rstwt=%s,' % ','.join('%g' % round(w, 4) for w, _, _ in cv.terms), 50.
    line = lambda c, k: 'r1%s=%.3f, r2%s=%.3f, r3%s=%.3f, r4%s=%.3f' % (k, c - wide, k, c, k, c, k, c + wide)
    if low is not None:
        text = ' &rst iat=%s,%s\n   r1=%.3f, r2=%.3f, r3=%.3f, r4=%.3f, rk2=0.0, rk3=%g, /\n' % (numbers(ids), weights, -wide, -wide + 1, low, low + wide, force)
    elif move is not None:
        text = ' &rst iat=%s,%s ifvari=1, nstep1=0, nstep2=%d,\n   %s, rk2=%g, rk3=%g,\n   %s, rk2a=%g, rk3a=%g, /\n' % (numbers(ids), weights, steps, line(at, ''), force, force, line(move, 'a'), force, force)
    else:
        text = ' &rst iat=%s,%s\n   %s, rk2=%g, rk3=%g, /\n' % (numbers(ids), weights, line(at, ''), force, force)
    return ('# %s\n' % note if note else '') + text


def restraints(part, at, force, to, move=None, steps=0):
    """The variable first, then the walls, then every changing bond without a force, only to have it in the output."""
    s = part.step
    text = rst(part.cv, at, force, move=move, steps=steps, to=to, note='variable: ' + part.cv.formula(s).replace('−', '-').replace('–', '-').replace('½', '1/2'))
    for kind, terms, limit, k, why in part.walls:
        c = CV('distance', terms, '')
        text += rst(c, 0, k, low=limit, to=to, note='wall at %.2f A on %s' % (limit, c.formula(s).replace('−', '-').replace('–', '-')))
    for b in s.changed:
        text += rst(CV('distance', [(1., *b)], ''), 5., 0., to=to, note='recorded only: ' + dash(s, b).replace('–', '-'))
    return text


QMMM = ''' &cntrl
   imin=0, nstlim=%(steps)d, dt=0.001, irest=0, ntx=1, tempi=300.0, temp0=300.0,
   ntt=3, gamma_ln=2.0, ig=-1, ntc=%(shake)s, ntb=1, cut=9.0,
   ntpr=500, ntwx=%(save)d, ntwr=5000, ntxo=2, ioutfm=1, ifqnt=1, nmropt=1,
 /
 &qmmm
   qmmask='%(mask)s', qmcharge=%(charge)d, spin=%(spin)d, qm_theory='DFTB3',
   qmshake=0, qmcut=9.0, qm_ewald=1, qm_pme=1,%(slko)s
 /
 &wt type='DUMPFREQ', istep1=%(dump)d /
 &wt type='END' /
DISANG=%(rst)s
DUMPAVE=%(xi)s
LISTOUT=POUT
'''


def amber_atoms(R):
    """Residues for tleap: one for every molecule. Gives (name, atoms, kind) and the number of every atom in the topology."""
    out, count = [], {}
    for k, p in enumerate(R.parts):
        el = [R.el[a] for a in p]
        if len(p) == 1 and el[0] in ('Cl', 'Br', 'I', 'F', 'Na', 'K', 'Li', 'Mg', 'Ca', 'Zn'):
            q = R.q[p[0]]
            name = {'Cl': 'Cl-', 'Br': 'Br-', 'I': 'I-', 'F': 'F-', 'Na': 'Na+', 'K': 'K+', 'Li': 'Li+', 'Mg': 'MG', 'Ca': 'CA', 'Zn': 'ZN'}[el[0]]
            out.append((name, p, 'ion'))
        else:
            out.append(('M%02d' % (k + 1), p, 'molecule'))
    n = 0
    for _, p, _ in out:
        for a in p:
            n += 1
            count[a] = n
    return out, count


def pdb_text(el, x, atoms, name, number=1):
    seen, rows = Counter(), []
    for k, a in enumerate(atoms):
        seen[el[a]] += 1
        label = name if len(atoms) == 1 else '%s%d' % (el[a], seen[el[a]])
        rows.append('HETATM%5d %-4s %-3s  %4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n' % (k + 1, (' ' + label if len(label) < 4 and len(el[a]) == 1 else label)[:4], name[:3], number, *x[a], el[a].upper()))
    return ''.join(rows) + 'TER\nEND\n'


SETTINGS = '''# How to run Amber on this computer. Change these lines if the programs are elsewhere.
: "${CORES:=${SLURM_NTASKS:-4}}"
[ -n "$AMBERHOME" ] && [ -f "$AMBERHOME/amber.sh" ] && source "$AMBERHOME/amber.sh"
sander() { mpirun -np "$CORES" sander.MPI -O "$@"; }          # sander.MPI with DFTB3
fast() { mpirun -np "$CORES" pmemd.MPI -O "$@"; }             # classical steps; `pmemd.cuda -O "$@"` is faster
'''


def amber_files(plan, options):
    """The whole calculation: topology, equilibration, and for every step a pull and the windows."""
    first = plan.parts[0].step
    lacking = sorted(set(first.el) - DFTB)
    if lacking:
        return {}, 'No Amber input: DFTB3 (3ob-3-1) has no parameters for %s.' % ', '.join(lacking)
    own = options.get('atoms')                                  # numbers of the reacting atoms in a topology that exists already
    out, x = {'settings.sh': options.get('settings') or SETTINGS}, plan.parts[0].path[0]
    if own:
        to = lambda a: own[a]
        mask = options.get('mask') or '@' + numbers(sorted(own.values()))
    else:
        residues, count = amber_atoms(plan.parts[0].step.R)
        to = lambda a: count[a]
        mask = ':1-%d' % len(residues) if len(residues) > 1 else ':1'
    common = dict(mask=mask, charge=options.get('qmcharge', first.R.charge) if own else first.R.charge, spin=plan.parts[0].spin, slko='',
                  shake="2, ntf=2, noshakemask='%s'" % mask if own else "2, ntf=2, noshakemask='%s'" % mask)
    out['order.txt'] = 'Number in this folder   element   number in the topology\n' + ''.join('%6d %18s %18d\n' % (a + 1, first.el[a], to(a)) for a in range(first.n))
    if not own:
        build = ['#!/bin/bash', '# Topology: GAFF2 with AM1-BCC charges, TIP3P water, neutral box', 'cd "$(dirname "$0")" && source ../settings.sh', 'set -e']
        leap = ['source leaprc.gaff2', 'source leaprc.water.tip3p']
        units = []
        R = first.R
        for k, (name, p, kind) in enumerate(residues):
            if kind == 'ion':
                out['1_build/part%d.pdb' % (k + 1)] = pdb_text(first.el, x, p, name, k + 1)
                leap.append('u%d = loadpdb part%d.pdb' % (k + 1, k + 1))
            else:
                out['1_build/%s.pdb' % name] = pdb_text(first.el, x, p, name)
                q = sum(R.q[a] for a in p)
                odd = (sum(NUMBER[first.el[a]] for a in p) - q) % 2
                build.append('antechamber -i %s.pdb -fi pdb -o %s.mol2 -fo mol2 -c bcc -nc %d%s -at gaff2 -rn %s -pf y -s 0' % (name, name, q, ' -m 2' if odd else '', name))
                if len(p) <= 3 and 'O' in [first.el[a] for a in p]:
                    build.append("sed -i -E 's/ ow / oh /; s/ hw / ho /' %s.mol2     # a reacting water is not a rigid one" % name)
                build.append('parmchk2 -i %s.mol2 -f mol2 -o %s.frcmod -s gaff2' % (name, name))
                leap += ['loadamberparams %s.frcmod' % name, 'u%d = loadmol2 %s.mol2' % (k + 1, name)]
            units.append('u%d' % (k + 1))
        leap += ['all = combine { %s }' % ' '.join(units), 'solvateBox all TIP3PBOX %.1f iso' % options['box'], 'addIonsRand all Na+ 0', 'addIonsRand all Cl- 0', 'saveamberparm all ../sys.parm7 ../sys.rst7', 'quit']
        build += ['tleap -f leap.in > leap.log', 'ls -l ../sys.parm7 ../sys.rst7', 'python3 check.py']
        out['1_build/build.sh'], out['1_build/leap.in'] = '\n'.join(build) + '\n', '\n'.join(leap) + '\n'
        out['1_build/check.py'] = CHECK % dict(el=[first.el[a] for _, p, _ in residues for a in p], number=[NUMBER[first.el[a]] for _, p, _ in residues for a in p])
        hold = "ntr=1, restraint_wt=10.0, restraintmask='%s'," % mask
        md = ' &cntrl\n   imin=0, nstlim=%d, dt=0.002, %s temp0=300.0, ntt=3, gamma_ln=2.0, ig=-1,\n   ntc=2, ntf=2, %s cut=9.0,\n   ntpr=2500, ntwx=0, ntwr=25000, ntxo=2, ioutfm=1,\n   %s\n /\n'
        out['2_equilibrate/min.in'] = 'minimisation\n &cntrl\n   imin=1, maxcyc=2000, ncyc=1000, ntb=1, cut=9.0, ntpr=500, ntxo=2,\n   %s\n /\n' % hold
        out['2_equilibrate/heat.in'] = 'warm up, solute held\n' + md % (50000, 'irest=0, ntx=1, tempi=10.0,', 'ntb=1,', hold)
        out['2_equilibrate/press.in'] = 'right density, solute held\n' + md % (250000, 'irest=1, ntx=5,', 'ntb=2, ntp=1, barostat=2,', hold)
        out['2_equilibrate/run.sh'] = '''#!/bin/bash
cd "$(dirname "$0")" && source ../settings.sh
set -e
fast -i min.in   -p ../sys.parm7 -c ../sys.rst7 -ref ../sys.rst7 -o min.out   -r min.rst7
fast -i heat.in  -p ../sys.parm7 -c min.rst7    -ref min.rst7    -o heat.out  -r heat.rst7
fast -i press.in -p ../sys.parm7 -c heat.rst7   -ref heat.rst7   -o press.out -r press.rst7
cp press.rst7 ../start.rst7
'''
    done = []
    for n, part in enumerate(plan.parts, 1):
        d = 'step%d/' % n
        w = part.windows
        time_ = int(options['ps'] * 1000)
        turn = part.cv.kind == 'torsion'
        speed = lambda a, b, least: int(max(least, 10 * abs(b - a) * (.1 if turn else 1)) * 1000)               # 10 ps for 1 A or 10 degrees
        middle = None if own or turn else min(range(len(w)), key=lambda k: abs(w[k] - part.cv.ends[1]))
        start = w[middle or 0]
        out[d + 'near.in'] = 'QM/MM at the first window\n' if middle is None else 'QM/MM at the window of the transition state\n'
        out[d + 'near.in'] += QMMM % dict(common, steps=10000, save=1000, dump=100, rst='near.rst', xi='near.xi')
        out[d + 'near.rst'] = restraints(part, start, part.force, to)
        pulls = [('pull', w[-1], 'from the first to the last window')] if middle is None else [('back', w[0], 'from the transition state to the reactant'), ('pull', w[-1], 'from the transition state to the product')]
        for name, end, title in pulls:
            steps = speed(start, end, 20 if middle is None else 10)
            out[d + name + '.in'] = title + '\n' + QMMM % dict(common, steps=steps, save=100, dump=100, rst=name + '.rst', xi=name + '.xi')
            out[d + name + '.rst'] = restraints(part, start, part.force, to, move=end, steps=steps)
        for k, at in enumerate(w):
            out[d + 'w%02d/w.in' % k] = 'window at %.2f\n' % at + QMMM % dict(common, steps=time_, save=500, dump=10, rst='w.rst', xi='w.xi')
            out[d + 'w%02d/w.rst' % k] = restraints(part, at, part.force, to)
        run = 'sander -i %s.in -p ../sys.parm7 -c %s.rst7 -o %s.out -r %s.rst7 -x %s.nc\n'
        if middle is None:
            before = '../start' if n == 1 else '../step%d/w%02d/w' % (n - 1, len(plan.parts[n - 2].windows) - 1)
            text = '# Bring the system to the first window, pull it to the last one, and take a start for every window\n%s' + run % ('near', before, *3 * ['near'])
            ready = ''
        else:
            still = "ntb=1, cut=9.0, ntpr=500, ntxo=2,\n   ibelly=1, bellymask='!%s',\n /\n" % (mask if mask.count(':') == 1 and ',' not in mask else '(%s)' % mask)
            out[d + 'middle.py'] = PLACE
            out[d + 'water_min.in'] = 'the water gives way, solute fixed\n &cntrl\n   imin=1, maxcyc=1000, ncyc=500, ' + still
            out[d + 'water_md.in'] = "the water gets warm, solute fixed\n &cntrl\n   imin=0, nstlim=5000, dt=0.001, irest=0, ntx=1, tempi=300.0, temp0=300.0, ntt=3, gamma_ln=5.0, ig=-1,\n   ntc=2, ntf=2, noshakemask='%s', ntwx=0, ntwr=5000,\n   " % mask + still
            ready = 'python3 middle.py ../%s.rst7\n' % ('start' if n == 1 else 'step%d/pull' % (n - 1))
            ready += ''.join('sander -i %s.in -p ../sys.parm7 -c %s.rst7 -o %s.out -r %s.rst7\n' % (name, old, name, name) for name, old in (('water_min', 'middle'), ('water_md', 'water_min')))
            text = '# Put the model of the transition state into the water, let the water settle, then pull from there to both ends:\n# like this the shape of the molecule in the transition state (chair or boat, endo or exo) is the one that was chosen.\n%s' + run % ('near', 'water_md', *3 * ['near'])
        out[d + 'run_pull.sh'] = '#!/bin/bash\n' + text.replace('%s', 'cd "$(dirname "$0")" && source ../settings.sh\nset -e\n' + ready, 1) + ''.join(run % (name, 'near', *3 * [name]) for name, _, _ in pulls) + 'python3 seeds.py\n'
        out[d + 'run_windows.sh'] = '#!/bin/bash\n# bash run_windows.sh          all windows, one after the other\n# bash run_windows.sh 0 5 9    only these; windows do not depend on each other\ncd "$(dirname "$0")" && source ../settings.sh\n' \
            'for k in ${@:-$(seq 0 %d)}; do\n  w=$(printf "w%%02d" $((10#$k)))\n  grep -qs "Final Performance Info" $w/w.out && continue\n' \
            '  ( cd $w && sander -i w.in -p ../../sys.parm7 -c seed.rst7 -o w.out -r w.rst7 -x w.nc )\ndone\n' % (len(w) - 1)
        info = dict(centres=w, force=part.force, torsion=part.cv.kind == 'torsion', skip=options['skip'], dump_ps=.01, reactant=part.cv.ends[0], ts=part.cv.ends[1], product=part.cv.ends[2],
                    walls=[[k + 2, lim] for k, (_, _, lim, _, _) in enumerate(part.walls)], names=['variable'] + ['wall'] * len(part.walls) + [dash(part.step, b).replace('–', '-') for b in part.step.changed],
                    pulls=[name for name, _, _ in pulls], atoms=[[tag(part.step, a), to(a), 0 if part.step.el[a] in METALS else RADII[part.step.el[a]]] for a in range(part.step.n)],
                    bonds=dict(reactant=sorted([i + 1, j + 1] for i, j in part.step.R.sigma), product=sorted([i + 1, j + 1] for i, j in part.step.P.sigma)))
        if middle is not None:
            shape = part.path[len(part.path) // 2]
            info['model'] = [[round(float(c), 4) for c in shape[a]] for a in sorted(range(part.step.n), key=to)]
        out[d + 'windows.json'] = json.dumps(info, indent=1)
        out[d + 'seeds.py'], out[d + 'pmf.py'] = SEEDS, PMF
        done.append('bash step%d/run_pull.sh && bash step%d/run_windows.sh && python3 step%d/pmf.py' % (n, n, n))
    out['run_all.sh'] = '#!/bin/bash\n# Everything in order. The windows can also run at the same time as separate jobs.\ncd "$(dirname "$0")"\nset -e\n' + ('' if own else 'bash 1_build/build.sh\nbash 2_equilibrate/run.sh\n') + '\n'.join(done) + '\n'
    return out, ''


CHECK = '''"""The atoms in the topology must stand in the order that the restraints count on."""
import re, sys
want = %(number)s
text = open('../sys.parm7').read()
block = re.search(r'%%FLAG ATOMIC_NUMBER\\s+%%FORMAT\\(\\S+\\)\\s+([\\d\\s-]+)', text).group(1).split()
have = [int(x) for x in block[:len(want)]]
if have != want:
    sys.exit('The order of the atoms in sys.parm7 is not the expected one:\\n%%s\\n%%s' %% (have, want))
print('Atoms are in the expected order.')
'''

PLACE = '''"""Put the model of the transition state into the place of the solute, turned and moved so that it fits best. The water stays."""
import json, subprocess, sys
import numpy as np
model = np.array(json.load(open('windows.json'))['model'])
open('middle.cpptraj', 'w').write('parm ../sys.parm7\\ntrajin %s\\ntrajout now.rst7 restart novelocity\\nrun\\n' % sys.argv[1])
subprocess.run(['cpptraj', '-i', 'middle.cpptraj', '-o', 'middle.log'], check=True)
rows = open('now.rst7').read().split('\\n')
n, k = int(rows[1].split()[0]), len(model)
end = 2 + (n + 1) // 2
x = np.array([float(l[i:i + 12]) for l in rows[2:end] for i in range(0, len(l.rstrip()), 12)]).reshape(n, 3)
a, centre = model - model.mean(0), x[:k].mean(0)
u, _, v = np.linalg.svd(a.T @ (x[:k] - centre))
u[:, -1] *= np.sign(np.linalg.det(u @ v))
new = a @ u @ v + centre
moved = np.linalg.norm(new - x[:k], axis=1)
x[:k] = new
gap = min(np.linalg.norm(x[k:] - p, axis=1).min() for p in new) if n > k else 99
print('The model of the transition state is in place: atoms moved by %.2f A on average, %.2f A at most; nearest atom of the water %.2f A.' % (moved.mean(), moved.max(), gap))
flat = ['%12.7f' % c for c in x.ravel()]
open('middle.rst7', 'w').write('\\n'.join(['transition state in the water', '%6d' % n] + [''.join(flat[i:i + 6]) for i in range(0, len(flat), 6)] + rows[end:]))
'''

SEEDS = '''"""For every window the frame of the pull whose variable is nearest, and a look at the bonds at both ends."""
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
    open('seeds_%s.cpptraj' % name, 'w').write('\\n'.join(['parm ../sys.parm7', 'trajin %s.nc' % name] + lines + ['run', '']))
    subprocess.run(['cpptraj', '-i', 'seeds_%s.cpptraj' % name, '-o', 'seeds_%s.log' % name], check=True)
missing = [k for k in range(len(info['centres'])) if not os.path.exists('w%02d/seed.rst7' % k)]
if missing:
    sys.exit('No start for windows %s, see seeds_*.log' % missing)

def bonds(name):
    lines = open(name).read().split('\\n')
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
'''

PMF = '''"""Free energy along the variable from the windows (WHAM), with errors from blocks of 2 ps, overlap of neighbours and hits on the walls."""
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
    g.write('variable,free energy (kcal/mol),error (kcal/mol)\\n')
    for a, b, c in zip(mid, F - zero, err):
        if np.isfinite(b): g.write('%.4f,%.3f,%.3f\\n' % (a, b, c))
'''


def plumed_files(part, to=lambda a: a + 1):
    s, cv = part.step, part.cv
    out = ['# %s' % part.name, '# PLUMED: distances in Angstrom, energies in kcal/mol', 'UNITS LENGTH=A ENERGY=kcal/mol TIME=ps', '']
    bonds = []
    for terms in ([cv.terms] if cv.kind != 'torsion' else []) + [w[1] for w in part.walls] + [[(1, *b)] for b in s.changed]:
        bonds += [(i, j) for _, i, j in terms if (i, j) not in bonds]
    name = lambda i, j: 'd_%s_%s' % (tag(s, i), tag(s, j))
    out += ['%s: DISTANCE ATOMS=%d,%d' % (name(i, j), to(i), to(j)) for i, j in bonds]
    if cv.kind == 'torsion':
        out.append('xi: TORSION ATOMS=%s' % numbers(to(a) for a in cv.terms))
    else:
        out.append('xi: COMBINE ARG=%s COEFFICIENTS=%s PERIODIC=NO' % (','.join(name(i, j) for _, i, j in cv.terms), ','.join('%g' % round(w, 4) for w, _, _ in cv.terms)))
    out.append('')
    for k, (kind, terms, limit, force, why) in enumerate(part.walls):
        arg = name(*terms[0][1:])
        if len(terms) > 1:
            arg = 'sum%d' % k
            out.append('%s: COMBINE ARG=%s COEFFICIENTS=%s PERIODIC=NO' % (arg, ','.join(name(i, j) for _, i, j in terms), ','.join('%g' % round(w, 4) for w, _, _ in terms)))
        out += ['# ' + why.replace('–', '-'), 'wall%d: UPPER_WALLS ARG=%s AT=%.2f KAPPA=%g' % (k, arg, limit, 2 * force)]
    show = 'xi' + ''.join(',' + name(*b) for b in s.changed)
    c = math.radians if cv.kind == 'torsion' else float
    lo, hi = sorted(c(v) for v in (part.windows[0], part.windows[-1]))
    tail = '\nPRINT ARG=%s STRIDE=10 FILE=COLVAR\n' % show
    base = '\n'.join(out) + '\n'
    umbrella = base + '\n# Umbrella window: replace __AT__ by the centre. KAPPA is twice the force constant of Amber.\nbias: RESTRAINT ARG=xi AT=__AT__ KAPPA=%g' % (2 * part.force) + tail
    sigma = .1 if cv.kind == 'torsion' else .07
    if cv.kind == 'torsion':
        limits, grid = '', ' GRID_MIN=-pi GRID_MAX=pi'
    else:
        limits = '\nlow: LOWER_WALLS ARG=xi AT=%.2f KAPPA=200\nhigh: UPPER_WALLS ARG=xi AT=%.2f KAPPA=200' % (lo, hi)
        grid = ' GRID_MIN=%.2f GRID_MAX=%.2f' % (lo - 1.5, hi + 1.5)
    meta = base + '\n# Well-tempered metadynamics, an alternative to the windows' + limits + '\nmeta: METAD ARG=xi SIGMA=%g HEIGHT=0.3 PACE=50 BIASFACTOR=%d TEMP=300%s FILE=HILLS' % (sigma, 20 if (part.barrier or 0) < 20 else 40, grid) + tail
    return {'umbrella.dat': umbrella, 'metadynamics.dat': meta, 'centres.txt': '\n'.join('%.4f' % c(v) for v in part.windows) + '\n'}


DEFAULTS = dict(method='wB97XD', basis='6-31+G(d,p)', solvent=SOLVENT, orca='wB97X-D3 def2-TZVP def2/J RIJCOSX TightSCF', energy_basis='def2TZVPP', orca_energy='DLPNO-CCSD(T) def2-TZVPP def2-TZVPP/C def2/J RIJCOSX TightPNO TightSCF', cores=8, memory=16, box=13., ps=30., skip=10., spacing=None, force=None)


def scan_choice(part):
    """The bond to scan in Gaussian: the one between heavy atoms that forms, from the reactant; or breaks."""
    s = part.step
    part.scan, part.scan_from, part.scan_fixed = None, 'R', []
    heavy = [b for b in s.made if 'H' not in (s.el[b[0]], s.el[b[1]])]
    away = [b for b in s.broken if 'H' not in (s.el[b[0]], s.el[b[1]])]
    b = (heavy or s.made or away or [None])[0]
    if b is None:
        return
    d = np.linalg.norm(part.path[:, b[0]] - part.path[:, b[1]], axis=1)
    if b in s.made:
        part.scan = b, float(d[0]), float(d[len(d) // 2]) - .3
    else:
        part.scan = b, float(d[0]), float(d[len(d) // 2]) + .5


def summary(plan):
    """Everything the tool decided, for other programs."""
    first = plan.parts[0].step
    cv = lambda c, s: dict(name=c.name, formula=c.formula(s), kind=c.kind, terms=[[w, i + 1, j + 1] for w, i, j in c.terms] if c.kind != 'torsion' else [a + 1 for a in c.terms],
                           reactant=round(c.ends[0], 3), ts=round(c.ends[1], 3), product=round(c.ends[2], 3), why=c.why, unit=c.unit)
    return dict(tool='FindMechanism', version=__version__, methods={k: [cite(x) for x in v] for k, v in METHODS.items()}, atoms=first.el, charge=first.R.charge, multiplicity=plan.parts[0].spin, notes=plan.notes,
                mechanisms=[dict(name=m.name, estimated_barrier=round(m.height, 1), steps=[dict(name=step_name(s), text=step_text(s), barrier=round(h, 1), energy=round(e, 1))
                                                                                                                for s, h, e in zip(m.steps, m.heights, m.energies[1:])],
                                 intermediates_hold=[h if h is None else round(h, 2) for h in m.holds]) for m in plan.mechanisms],
                chosen=plan.mechanisms.index(plan.mechanism),
                steps=[dict(name=p.name, text=p.text, estimated_barrier=round(p.barrier, 1), estimated_energy=round(p.energy, 1), variable=cv(p.cv, p.step), others=[cv(c, p.step) for c in p.cvs[1:]],
                            two_dimensional=[cv(c, p.step) for c in p.two] if p.two else None, windows=p.windows, force_constant=p.force, distances_from=p.source,
                            walls=[dict(distances=[[w, i + 1, j + 1] for w, i, j in t], limit=l, force_constant=f, why=y) for _, t, l, f, y in p.walls],
                            references=[dict(cite(k), relation=w) for k, w in p.papers], examples=p.known, neutral=plain_step(p.step),
                            known=dict(count=p.fact['count'], barrier_quartiles=[p.fact['barrier'][k] for k in (1, 2, 3)], pattern=p.fact['key'], level=p.fact['level'], words=OF[p.fact['level']]) if p.fact else None) for p in plan.parts])


def line(key):
    c = cite(key)
    return '%s. %s. *%s* %d, %s. [%s](%s)' % (c['authors'].rstrip('.'), c['title'], c['journal'], c['year'], c['pages'], c['doi'], c['url'])


def readme(plan, options, note):
    s = ['# ' + plan.mechanism.name, '', 'Made by FindMechanism %s. The ranking and all barriers here are estimates that serve to choose; the calculations below give the numbers.' % __version__, '', '## Mechanisms', '',
         '| | Mechanism | Highest point, kcal/mol (estimate) |', '|---|---|---|']
    s += ['| %s | %s | %.0f |' % ('**chosen**' if m is plan.mechanism else '', m.name + ' (an intermediate may fall apart)' * shaky(m), m.height) for m in plan.mechanisms] + ['']
    if plan.mechanism.helpers:
        s += ['Extra molecules that carry protons: %s.' % ', '.join(MODEL[h] for h in plan.mechanism.helpers), '']
    for n, p in enumerate(plan.parts, 1):
        s += ['## Step %d: %s' % (n, p.name), '', p.text + '.', '', '- Variable: ξ = %s. %s' % (p.cv.formula(p.step), p.cv.why),
              '- ξ goes from %.2f (reactant) over about %.2f (transition state) to %.2f %s (product).' % (*p.cv.ends, p.cv.unit),
              '- %d windows from %.2f to %.2f, force constant %g kcal/mol per %s, energy = K(ξ − ξ0)².' % (len(p.windows), p.windows[0], p.windows[-1], p.force, 'rad²' if p.cv.kind == 'torsion' else 'Å²')]
        if p.fact:
            s.append('- %s known reactions %s have barriers of %.0f to %.0f kcal/mol (middle half, gas phase, %s).' % (
                format(p.fact['count'], ','), OF[p.fact['level']], p.fact['barrier'][1], p.fact['barrier'][3], ' and '.join(library()['about'].get('sets', ()))))
        if p.two:
            s.append('- For two dimensions: %s and %s.' % tuple(c.formula(p.step) for c in p.two))
        s += ['- Walls:'] + ['  - %s ≤ %.2f Å. %s' % (CV('distance', t, '').formula(p.step), l, y) for _, t, l, _, y in p.walls] if p.walls else []
        s += ['', '### References for this step', '']
        s += ['- %s %s' % (line(k), w) for k, w in p.papers] or ['No paper in the collection matches this step. The ranking rests on the estimate alone.']
        if p.known:
            s += ['', 'Real reactions with the same bond changes:', '', '| Data set | Number | Reaction | Barrier, kcal/mol (gas phase) |', '|---|---|---|---|']
            s += ['| %s | %s | `%s` | %.1f |' % (r['set'], r['id'], r['smiles'], r['barrier']) for r in p.known['rows']]
        s.append('')
    s += ['## Order of the calculations', '', '**Amber** (`amber/`): set the programs in `settings.sh`, then `bash run_all.sh`, or the scripts one by one. `order.txt` shows which atom is which in the topology.' if not note else note,
          '`run_pull.sh` puts the model of the transition state into the water and pulls from there to both ends, so the shape that was chosen (chair or boat, endo or exo) is the one that is calculated. `seeds.py` stops if a bond is wrong at an end. '
          'Do everything a second time: the velocities are random, and the two profiles should agree.' if not options.get('atoms') and plan.torsion is None else
          'Before the windows run, look at the pull: does it end in the product, with no other bond changed? Repeat with a pull from the product back; the two profiles should agree.',
          '', '**Gaussian** (`gaussian_step*/`): run the files in the order of their numbers. The transition state needs exactly one imaginary frequency, along the reacting bonds, and the reaction path must reach both sides. `6_energy_*` then gives the energy of the reactant, the transition state and the product at a better level on the structures found, and `python3 barrier.py` prints the barrier and the reaction energy.',
          '', '**ORCA** (`orca_step*/`): optimise both ends, then NEB-TS, then IRC, then `4_energy_*` for the energy of the three states at a better level, and `python3 barrier.py`. Keep the outputs as `NAME.out`.', '', '**PLUMED** (`plumed_step*/`): the same variable and walls for other programs.', '',
          'The structures come from a simple model with usual bond lengths. They are starting points and not results.', '', '## References for the methods', '']
    for k, v in METHODS.items():
        s += ['**%s**' % k, ''] + ['- ' + line(x) for x in v] + ['']
    return '\n'.join(s + ['Notes: ' + ' '.join(plan.notes), ''] if plan.notes else s)


def make(plan, **options):
    """All files of the plan as {path: text}."""
    o = dict(DEFAULTS, **{k: v for k, v in options.items() if v is not None})
    for p in plan.parts:
        p.spin = plan.R.spin if plan.R.mult else 1 + (sum(NUMBER[e] for e in p.step.el) - p.step.R.charge) % 2
        scan_choice(p)
    out, own = {}, o.get('atoms')
    amber, note = amber_files(plan, o)
    out.update({'amber/' + k: v for k, v in amber.items()})
    many = len(plan.parts) > 1
    for n, p in enumerate(plan.parts, 1):
        t = '_step%d' % n if many else ''
        out.update({'gaussian%s/%s' % (t, k): v for k, v in gaussian_files(p, o).items()})
        if p.step.changed:
            out.update({'orca%s/%s' % (t, k): v for k, v in orca_files(p, o).items()})
        if own:
            to = lambda a: own[a]
        elif amber:
            count = amber_atoms(plan.parts[0].step.R)[1]
            to = lambda a: count[a]
        else:
            to = lambda a: a + 1
        out.update({'plumed%s/%s' % (t, k): v for k, v in plumed_files(p, to).items()})
        v = p.cv.values(p.path)
        out['structures/path%s.xyz' % t] = xyz_text(p.step.el, p.path, ['xi = %.3f' % x for x in v])
    out['summary.json'] = json.dumps(summary(plan), indent=1, ensure_ascii=False)
    out['README.md'] = readme(plan, o, note).replace('gaussian_step*', 'gaussian_step*' if many else 'gaussian').replace('orca_step*', 'orca_step*' if many else 'orca').replace('plumed_step*', 'plumed_step*' if many else 'plumed')
    return out


def write(files, folder):
    if os.path.isdir(folder) and os.listdir(folder):
        raise InputError('%s is not empty. Give a new folder.' % folder)
    for name, text in files.items():
        path = os.path.join(folder, name)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, 'w', encoding='utf-8', newline='\n') as f:
            f.write(text)
        if name.endswith('.sh'):
            os.chmod(path, 0o755)


# ---------------------------------------------------------------- the window

class Server(http.server.ThreadingHTTPServer):
    """Serves the window to this computer only. The address holds a random word, so other programs and pages cannot use it."""
    daemon_threads = True

    def __init__(self, port):
        self.token, self.made, self.lock, self.checked = secrets.token_urlsafe(16), {}, threading.Lock(), None
        super().__init__(('127.0.0.1', port), Handler)

    @property
    def address(self):
        return 'http://127.0.0.1:%d/?t=%s' % (self.server_address[1], self.token)


class Handler(http.server.BaseHTTPRequestHandler):
    server_version, sys_version = 'findmechanism', ''

    def log_message(self, *a):
        pass

    def answer(self, status, body, kind='application/json; charset=utf-8', **head):
        body = body if isinstance(body, bytes) else (body if isinstance(body, str) else json.dumps(body, ensure_ascii=False)).encode()
        self.send_response(status)
        for k, v in dict({'Content-Type': kind, 'Content-Length': len(body), 'Cache-Control': 'no-store', 'X-Content-Type-Options': 'nosniff', 'Referrer-Policy': 'no-referrer'},
                         **{k.replace('_', '-'): v for k, v in head.items()}).items():
            self.send_header(k, str(v))
        self.end_headers()
        self.wfile.write(body)

    def allowed(self, given):
        host = re.sub(r':\d+$', '', self.headers.get('Host', ''))
        if host in ('127.0.0.1', 'localhost', '[::1]') and secrets.compare_digest(given.encode(), self.server.token.encode()):
            return True
        self.close_connection = True
        self.answer(403, {'error': 'This page belongs to an earlier start of findmechanism. Open the address it printed in the terminal.'})
        return False

    def do_GET(self):
        url = urllib.parse.urlsplit(self.path)
        if not self.allowed(dict(urllib.parse.parse_qsl(url.query)).get('t', '')):
            return
        if url.path != '/':
            return self.answer(404, 'Not found', 'text/plain')
        policy = "default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; img-src data:; connect-src 'self'; base-uri 'none'"
        facts = dict(token=self.server.token, defaults=DEFAULTS, helpers=sorted(HELPERS))
        self.answer(200, WINDOW.replace('/*FACTS*/', json.dumps(facts).replace('</', '<\\/')), 'text/html; charset=utf-8', Content_Security_Policy=policy)

    def do_POST(self):
        if not self.allowed(self.headers.get('X-Token', '')):
            return
        size = int(self.headers.get('Content-Length') or 0)
        try:
            if size > 2 ** 25:
                raise InputError('These files are too large.')
            data, action = json.loads(self.rfile.read(size) or b'{}'), self.path.rpartition('/')[2]
            if action == 'plan':
                with self.server.lock:
                    self.answer(200, self.plan(data))
            elif action == 'data':
                self.answer(200, self.data())
            elif action == 'check':
                self.answer(200, self.check(bool(data.get('start'))))
            elif action == 'records':
                with open(os.path.join(HERE, 'findmechanism_records.csv.gz'), 'rb') as f:
                    self.answer(200, f.read(), 'application/gzip')
            elif action in ('file', 'zip', 'behind'):
                if data.get('id') not in self.server.made:
                    raise InputError('Work the reaction out again first.')
                files, plan = self.server.made[data['id']]
                if action == 'behind':
                    n, rows = behind(plan.parts[int(data.get('step') or 0)].step)
                    if not data.get('csv'):
                        return self.answer(200, dict(count=n, rows=rows[:200]))
                    out = io.StringIO()
                    w = csv.DictWriter(out, ['set', 'id', 'smiles', 'barrier', 'backward', 'lengths'], lineterminator='\n')
                    w.writeheader()
                    w.writerows(rows)
                    return self.answer(200, out.getvalue(), 'text/csv; charset=utf-8')
                if action == 'file':
                    return self.answer(200, {'text': files.get(data.get('name'), '')})
                out = io.BytesIO()
                with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED) as z:
                    for name, text in files.items():
                        entry = zipfile.ZipInfo('findmechanism/' + name, time.localtime()[:6])
                        entry.compress_type, entry.external_attr = zipfile.ZIP_DEFLATED, (0o755 if name.endswith('.sh') else 0o644) << 16
                        z.writestr(entry, text)
                self.answer(200, out.getvalue(), 'application/zip')
            else:
                self.answer(404, {'error': 'Not found'})
        except InputError as e:
            self.answer(400, {'error': str(e)})
        except Exception as e:
            traceback.print_exc()
            self.answer(500, {'error': 'This went wrong inside findmechanism: %s: %s' % (type(e).__name__, e)})

    @staticmethod
    def data():
        """Where the numbers of the tool come from: the text of findmechanism_sources.json, with what the library holds."""
        try:
            with open(os.path.join(HERE, 'findmechanism_sources.json'), encoding='utf-8') as f:
                said = json.load(f)
        except OSError:
            raise InputError('The files about the data are not here. The tool works with rules and textbook values alone.')
        have = library()
        looked = paper_records()
        said['papers'] = dict(date=looked['date'], retractions=looked['retractions'], rows=[dict(cite(k), note_from=v['note_from'], retracted=v['retracted']) for k, v in looked['papers'].items()])
        return dict(said, counts=have['about'].get('sets', {}), energies_from=have['about'].get('energies_from', 0), patterns={level: len(have[level]) for level in LEVELS}, pieces=len(have['pieces']))

    def check(self, start):
        """Run data/training.py check beside the window and tell how far it is."""
        server = self.server
        if start and (server.checked is None or server.checked['done']):
            server.checked = state = dict(done=False, lines=[])

            def work():
                try:
                    for good, words in training().check():
                        state['lines'].append([bool(good), words])
                except Exception as e:
                    state['lines'].append([False, 'The check stopped: %s: %s' % (type(e).__name__, e)])
                state['done'] = True
            threading.Thread(target=work, daemon=True).start()
        return server.checked or dict(done=True, lines=[])

    def plan(self, data):
        sides = list(sides_of(data['files'])) if data.get('files') else []
        if data.get('turn'):
            sides.reverse()
        for w in () if sides else ('reactant', 'product'):
            side = data.get(w) or {}
            text, name = str(side.get('text', '')).strip('\r\n'), str(side.get('name', ''))
            if not text.strip():
                raise InputError('The %s is missing.' % w)
            if not name and '\n' in text.strip():               # pasted coordinates
                text, name = (text if re.match(r'\s*\d+\s*\n', text) else '%d\n\n%s' % (len(text.strip().splitlines()), text)), 'pasted.xyz'
            if not name and os.path.splitext(text)[1].lower() in READERS:
                raise InputError('Use "Choose files" for a structure file.')
            sides.append(read(text, name) if name else read_smiles(text.strip()))
        o = data.get('options') or {}
        def value(k, low, high):
            if o.get(k) in (None, ''):
                return None
            try:
                return min(max(float(o[k].replace(',', '.') if isinstance(o[k], str) else o[k]), low), high)
            except ValueError:
                raise InputError('In the settings, "%s" should be a number.' % str(o[k])[:40])
        plan = Plan(*sides, helper=o.get('helper') or None)
        which = int(data.get('which') or 0)
        plan.build(which if 0 <= which < len(plan.mechanisms) else 0, value('spacing', .01, 60), value('force', 1, 5000))
        word = lambda k: re.sub(r'[^\w+(),.*/ -]', '', str(o[k]))[:60] if o.get(k) is not None else None
        files = make(plan, settings=site_settings(), method=word('method') or None, basis=word('basis') or None, solvent=word('solvent'), ps=value('ps', 1, 1e5), skip=value('skip', 0, 1e4),
                     cores=o.get('cores') and int(value('cores', 1, 512)))
        key = secrets.token_urlsafe(8)
        self.server.made[key] = files, plan
        for old in list(self.server.made)[:-8]:
            del self.server.made[old]
        return dict(id=key, summary=json.loads(files['summary.json']), files=list(files), sides=[m.title for m in sides],
                    shapes=[dict(path=np.round(p.path - p.path[0].mean(0), 3).tolist(), xi=np.round(p.cv.values(p.path), 3).tolist(), R=[[i, j, k] for (i, j), k in p.step.R.order.items()],
                                 P=[[i, j, k] for (i, j), k in p.step.P.order.items()], broken=p.step.broken, made=p.step.made, touched=sorted(p.step.touched) or list(p.cv.terms)) for p in plan.parts])


def serve(port=0, browser=True):
    server = Server(port)
    print('FindMechanism is open at\n\n    %s\n\nStop it with Ctrl+C.' % server.address, flush=True)
    if browser:
        threading.Thread(target=webbrowser.open, args=(server.address,), daemon=True).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass


WINDOW = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>FindMechanism</title>
<style>
:root{--card:#fff;--raised:#f4f4f5;--line:rgba(23,23,23,.12);--ink:#171717;--second:#525252;--muted:#6e6e73;--accent:#1d62b3;--wrong:#b42318;--out:#b8322a;--in:#1d62b3;--mono:ui-monospace,SFMono-Regular,Menlo,Consolas,"Liberation Mono",monospace;color-scheme:light}
*{box-sizing:border-box}[hidden]{display:none!important}
html,body{height:100%}
body{margin:0;display:grid;grid:56px minmax(0,1fr)/336px minmax(0,1fr);background:var(--card);color:var(--ink);font:400 14px/20px system-ui,-apple-system,"Segoe UI","Noto Sans",Arial,sans-serif}
button,input,textarea,select{font:inherit;color:inherit;margin:0}
:focus-visible{outline:2px solid var(--accent);outline-offset:1px}
header{grid-column:1/-1;display:flex;align-items:center;gap:8px;padding:0 16px 0 20px;border-bottom:1px solid var(--line)}
header b{font-size:16px;font-weight:600}header span{flex:1;color:var(--muted);margin-left:12px}
button{height:32px;padding:0 12px;border:1px solid var(--line);border-radius:8px;background:var(--card);cursor:pointer;white-space:nowrap;transition:background-color .15s}
button:hover{background:var(--raised)}button:disabled{cursor:default;color:var(--muted)}
.main{border-color:var(--ink);background:var(--ink);color:#fff}.main:hover{background:#333}.main:disabled{border-color:transparent;background:#d6d6d8;color:var(--second)}
.plain{height:24px;padding:0 8px;border-color:transparent;color:var(--accent);font-size:12px;border-radius:6px}
aside{overflow:auto;padding:20px 16px 40px;border-right:1px solid var(--line)}
h2{margin:0;font-size:14px;line-height:20px;font-weight:600}
.side{margin-bottom:12px}#swap{display:block;margin:-4px 0 4px -4px}.side>div{display:flex;align-items:center;justify-content:space-between;height:24px}
#drop{padding:16px 12px;margin-bottom:20px;border:1.5px dashed rgba(23,23,23,.28);border-radius:12px;text-align:center;color:var(--second);transition:background-color .15s}#drop p{margin:0 0 8px;font-weight:600;color:var(--ink)}#drop small{display:block;margin-top:8px;color:var(--muted);font-size:12px;line-height:16px}
.over #drop{background:#eaf1f9;border-color:var(--accent)}
.or{display:flex;align-items:center;gap:8px;margin:0 0 12px;color:var(--muted);font-size:12px}.or:before,.or:after{content:"";flex:1;border-top:1px solid var(--line)}
textarea{display:block;width:100%;height:56px;margin-top:4px;padding:8px 12px;border:1px solid var(--line);border-radius:8px;resize:vertical;font:13px/18px var(--mono)}
#go{width:100%;height:36px}
#error{margin:12px 0 0;color:var(--wrong)}
.tries{margin-top:16px;color:var(--muted);font-size:12px}.tries .plain{margin:0 0 0 -4px}
details{margin-top:20px;border-top:1px solid var(--line);padding-top:12px}summary{cursor:pointer;font-weight:600}
label{display:block;margin-top:12px;color:var(--second);font-size:12px;line-height:16px}
label input,label select{display:block;width:100%;height:32px;margin-top:4px;padding:0 10px;border:1px solid var(--line);border-radius:8px;background:var(--card);color:var(--ink);font-size:13px}
.two{display:grid;grid-template-columns:1fr 1fr;gap:0 8px}
main{overflow:auto;padding:24px 32px 56px}
#empty{max-width:520px;margin:16vh auto 0;color:var(--second)}#empty h1{margin:0 0 8px;font-size:20px;line-height:28px;font-weight:600;color:var(--ink)}
#result{max-width:1180px;margin:0 auto}
.list{margin:12px 0 32px;border-top:1px solid var(--line)}
.mech{display:grid;grid-template-columns:20px minmax(0,1fr) 160px 32px;gap:0 12px;align-items:center;width:100%;height:auto;min-height:44px;padding:8px;border:0;border-bottom:1px solid var(--line);border-radius:0;text-align:left;white-space:normal}
.mech[aria-pressed=true]{background:var(--raised)}.mech[aria-pressed=true] .n{font-weight:600}
.mech i{width:10px;height:10px;border:1.5px solid var(--muted);border-radius:50%}.mech[aria-pressed=true] i{border:3px solid var(--ink)}
.bar{height:6px;background:#e6e6e8;border-radius:3px}.bar b{display:block;height:6px;border-radius:3px;background:#a5a5aa}.mech[aria-pressed=true] .bar b{background:var(--ink)}
.mech em{font-style:normal;text-align:right;font-variant-numeric:tabular-nums}
.note{color:var(--muted);font-size:12px;line-height:16px}
.tabs{display:flex;gap:8px;flex-wrap:wrap;margin:0 0 16px}.tabs button[aria-pressed=true]{border-color:var(--ink);font-weight:600}
.step{display:grid;grid-template-columns:minmax(0,1.05fr) minmax(0,1fr);gap:32px}
.view{position:relative;border:1px solid var(--line);border-radius:12px;padding:0 16px 12px}
canvas{display:block;width:100%;height:360px;touch-action:none;cursor:grab}
input[type=range]{width:100%;accent-color:var(--ink);margin:0}
.ends{display:flex;justify-content:space-between;color:var(--second);font-size:12px}
.key{position:absolute;top:8px;left:16px;right:8px;display:flex;align-items:center;font-size:12px;color:var(--second)}.key span:before{content:"";display:inline-block;width:18px;border-top:2.5px dashed;margin-right:6px;vertical-align:middle}.key .o:before{color:var(--out)}.key .m:before{color:var(--in)}.key span{margin-right:14px}#play{margin-left:auto}
.xi{margin:8px 0 4px;font-size:18px;line-height:28px;font-weight:500}.xi .plain{margin-left:8px;vertical-align:2px}
dd .plain{height:20px;padding:0;border:0;font-size:inherit}.note{line-height:16px}#data>table+.note{margin-top:8px}
dl{display:grid;grid-template-columns:auto minmax(0,1fr);gap:4px 16px;margin:12px 0 0}dt{color:var(--muted)}dd{margin:0}
.walls{margin:4px 0 0;padding:0;list-style:none}.walls li{padding:6px 0;border-bottom:1px solid var(--line)}.walls small{display:block;color:var(--muted);font-size:12px;line-height:16px}
.files{display:grid;grid-template-columns:250px minmax(0,1fr);height:440px;margin-top:12px;border:1px solid var(--line);border-radius:12px;overflow:hidden}
nav{overflow:auto;padding:8px;border-right:1px solid var(--line)}nav p{margin:8px 8px 4px;color:var(--muted);font-size:12px}
nav button{display:block;width:100%;height:26px;padding:0 8px;border:0;border-radius:6px;text-align:left;overflow:hidden;text-overflow:ellipsis;font:12px/18px var(--mono)}nav button[aria-pressed=true]{background:var(--raised);font-weight:600}
pre{margin:0;padding:12px 16px;overflow:auto;font:12px/18px var(--mono)}
a{color:var(--accent);text-decoration:none}a:hover{text-decoration:underline}code{font:12px/18px var(--mono);overflow-wrap:anywhere}
table{width:100%;margin:8px 0 0;border-collapse:collapse;font-size:13px;line-height:18px}th{padding:8px 16px 8px 0;border-bottom:1px solid var(--line);color:var(--muted);font-weight:400;text-align:left;vertical-align:bottom}td{padding:8px 16px 8px 0;border-bottom:1px solid var(--line);vertical-align:top}td:last-child,th:last-child{padding-right:0}.num{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
#data{max-width:980px;margin:0 auto}#data h1{margin:0 0 8px;font-size:20px;line-height:28px;font-weight:600}#data>p{max-width:72ch;margin:0;color:var(--second)}#data>.gap{margin-top:16px}#data h2{margin-top:36px}
.curves{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:24px;margin-top:16px}.curves svg{display:block;width:100%;height:auto;overflow:visible}.curves text{font-size:11px;fill:var(--muted)}.curves .v{fill:var(--ink);font-weight:600}
.said{margin:12px 0 0;padding:0;list-style:none}.said li{display:grid;grid-template-columns:52px minmax(0,1fr);padding:6px 0;border-bottom:1px solid var(--line)}.said b{font-weight:600}.said .bad b{color:var(--wrong)}
.row{display:flex;align-items:center;gap:8px;flex-wrap:wrap;margin-top:12px}
dialog{width:min(920px,92vw);max-height:84vh;padding:0;border:1px solid var(--line);border-radius:14px;color:var(--ink);box-shadow:0 12px 40px rgba(0,0,0,.18)}dialog::backdrop{background:rgba(23,23,23,.28)}dialog>div{padding:20px 24px 24px}dialog table{table-layout:fixed}dialog td{overflow-wrap:anywhere}.head{display:flex;align-items:center;gap:8px}.head h2{flex:1}
h3{margin:24px 0 0;font-size:14px;line-height:20px;font-weight:600}h3:first-child{margin-top:0}h3.first{margin-top:24px!important}
@media(max-width:1000px){body{display:block}.curves{grid-template-columns:minmax(0,1fr)}#data{overflow-x:auto}header{height:auto;min-height:56px;flex-wrap:wrap;padding:12px 16px}aside{border-right:0;border-bottom:1px solid var(--line)}main{padding:24px 16px}.step,.files{grid-template-columns:minmax(0,1fr)}.files{height:auto}nav{max-height:200px;border-right:0;border-bottom:1px solid var(--line)}pre{max-height:400px}.mech{grid-template-columns:20px minmax(0,1fr) 32px}.bar{display:none}}
</style></head><body>
<header><b>FindMechanism</b><span></span><button id="source">Data</button><button id="zip" class="main" disabled>Download input files</button></header>
<aside>
<div id="drop"><p>Drop reactant and product here</p><button id="pick">Choose files</button><small>One file for each side or each molecule, or one with everything: pdb, sdf, mol, mol2, xyz, gro, cdxml, rxn, smi, gjf, inp, log</small></div>
<div class="or">or type them</div>
<div class="side"><h2>Reactant</h2><textarea id="reactant" spellcheck="false" aria-label="Reactant" placeholder="SMILES or coordinates"></textarea></div>
<button id="swap" class="plain">Swap the two sides</button>
<div class="side"><h2>Product</h2><textarea id="product" spellcheck="false" aria-label="Product" placeholder="SMILES or coordinates"></textarea></div>
<button id="go" class="main">Recommend</button><p id="error" role="alert" hidden></p>
<div class="tries">Examples<br><button class="plain" data-try="C=COCC=C>>C=CCCC=O">Claisen</button><button class="plain" data-try="[Cl-].CBr>>CCl.[Br-]">SN2</button><button class="plain" data-try="COC(C)=O.[OH-]>>CC(=O)[O-].CO">Ester + hydroxide</button><button class="plain" data-try="C=CC=C.C=C>>C1CCC=CC1">Diels–Alder</button></div>
<details><summary>Settings</summary>
<label>Molecule that carries protons<select id="helper"><option value="">Choose for me</option></select></label>
<div class="two"><label>Window length (ps)<input id="ps" inputmode="decimal"></label><label>Left out at the start (ps)<input id="skip" inputmode="decimal"></label>
<label>Window spacing<input id="spacing" inputmode="decimal" placeholder="0.1 Å"></label><label>Force constant K<input id="force" inputmode="decimal" placeholder="100"></label>
<label>Gaussian method<input id="method"></label><label>Basis set<input id="basis"></label><label>Solvent<input id="solvent"></label><label>Cores<input id="cores" inputmode="numeric"></label></div></details>
<input type="file" id="file" multiple hidden>
</aside>
<main><div id="empty"><h1>Reactant and product in, input files out</h1>Both sides need the same atoms. You get the likely mechanism, the variable to follow it with, and input for Amber, Gaussian, ORCA and PLUMED.</div>
<div id="data" hidden></div>
<div id="result" hidden><h2>Mechanisms</h2><div class="note">The recommended one first, then the others by the highest point in kcal/mol, a rough estimate. Every molecule that has to come and help adds 3.</div><div class="list" id="mechs"></div><p class="note" id="notes" hidden></p>
<div class="tabs" id="tabs"></div><div class="step"><div><div class="view"><div class="key"><span class="o">breaks</span><span class="m">forms</span><button class="plain" id="play">Play</button></div><canvas id="c"></canvas><input type="range" id="t" min="0" max="20" step="0.05" value="0" aria-label="Along the reaction"><div class="ends"><span>Reactant</span><span id="xi"></span><span>Product</span></div></div><div id="refs"></div></div><div id="facts"></div></div>
<h3>Input files</h3><div class="files"><nav id="names"></nav><pre id="text" tabindex="0"></pre></div></div></main>
<dialog id="list"><div><div class="head"><h2 id="listname"></h2><button id="listcsv">Save the list (CSV)</button><button id="listclose">Close</button></div><div class="note" id="listnote"></div><table id="listrows"></table></div></dialog>
<script>
const F=/*FACTS*/;const $=i=>document.getElementById(i);let D=null,step=0,which=0,names={},given=null,turned=false,half=false;
for(const h of F.helpers)$('helper').add(new Option(h[0].toUpperCase()+h.slice(1),h));
for(const k of ['ps','skip','method','basis','solvent','cores'])$(k).value=F.defaults[k];
async function ask(a,b){let r;try{r=await fetch('/api/'+a,{method:'POST',headers:{'X-Token':F.token},body:JSON.stringify(b)})}catch{throw new Error('findmechanism has stopped. Start it again in the terminal.')}
 if(!r.ok)throw new Error((await r.json()).error);return b.csv||a==='zip'||a==='records'?r.blob():r.json()}
function el(t,c,x){const e=document.createElement(t);if(c)e.className=c;if(x!=null)e.textContent=x;return e}
function fail(e){$('error').hidden=!e;$('error').textContent=e?e.message:''}
function save(blob,name){const u=URL.createObjectURL(blob),a=el('a');a.href=u;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(u),9e3)}
// what the window asks for now; the download compares it with what was asked for last time
const side=k=>({text:$(k).value,name:names[k]||''}),from=()=>given?{files:given,turn:turned}:{reactant:side('reactant'),product:side('product')},options=()=>Object.fromEntries(['helper','ps','skip','spacing','force','method','basis','solvent','cores'].map(k=>[k,$(k).value.trim()]));
let made={};
async function work(w=0){fail();$('go').disabled=$('zip').disabled=true;$('go').textContent='Working …';let good=true;
 const now={from:JSON.stringify(from()),options:JSON.stringify(options())};
 try{D=await ask('plan',{...from(),which:w,options:options()});made=now;
  if(given)for(const [k,n] of [['reactant',D.sides[0]],['product',D.sides[1]]])$(k).placeholder='from '+n;
  which=D.summary.chosen;step=0;half=false;page('result');draw()}catch(e){fail(e);half=!!given&&given.length===1&&/only one side/.test(e.message);good=false}
 $('go').disabled=false;$('zip').disabled=!D;$('go').textContent='Recommend';return good}
function page(x){for(const k of ['empty','result','data'])$(k).hidden=k!==x;$('source').textContent=x==='data'&&D?'Back to the reaction':'Data';document.querySelector('main').scrollTop=0}
async function take(list){const f=[...list];if(!f.length)return;const typed=['reactant','product'].filter(k=>$(k).value.trim()),t=typed.length===1?$(typed[0]).value.trim():'',
  mine=t.includes('\n')?{name:typed[0]+'.xyz',text:/^\s*\d+\s*\n/.test(t)?t:t.split('\n').length+'\n\n'+t}:{name:typed[0]+'.smi',text:t};
 const come=await Promise.all(f.slice(0,9).map(async x=>({name:x.name,text:/\.(pdf|cdx|png|jpe?g|gif|tiff?|docx?|pptx?|zip)$/i.test(x.name)?'':await x.text()})));
 given=f.length===1&&half&&given?[...given,...come]:f.length===1&&t?[mine,...come]:come;for(const k of ['reactant','product'])$(k).value='';names={};turned=false;half=false;work()}
function draw(){const S=D.summary;$('zip').disabled=false;$('notes').hidden=!S.notes.length;$('notes').textContent=S.notes.join(' ');
 const top=Math.max(...S.mechanisms.map(m=>m.estimated_barrier),1);
 $('mechs').replaceChildren(...S.mechanisms.map((m,k)=>{const b=el('button','mech');b.setAttribute('aria-pressed',k===which);const n=el('span');n.append(el('span','n',m.name),el('div','note',m.steps.map(s=>s.text).join(' → ')+(m.intermediates_hold.some(h=>h!==null&&h<.5)?'. An intermediate may fall apart':'')));const r=el('span','bar'),f=el('b');f.style.width=100*m.estimated_barrier/top+'%';r.append(f);b.append(el('i'),n,r,el('em','',Math.round(m.estimated_barrier)));b.onclick=()=>k!==which&&work(k);return b}));
 $('tabs').hidden=S.steps.length<2;$('tabs').replaceChildren(...S.steps.map((s,k)=>{const b=el('button','','Step '+(k+1));b.title=s.name;b.setAttribute('aria-pressed',k===step);b.onclick=()=>{step=k;draw()};return b}));
 const s=S.steps[step],v=s.variable,f=$('facts'),xi=el('div','xi'),said='ξ = '+v.formula,copy=el('button','plain','Copy');copy.id='copy';xi.append(el('span','',said),copy);
 copy.onclick=async()=>{try{await navigator.clipboard.writeText(said);copy.textContent='Copied'}catch{getSelection().selectAllChildren(xi.firstChild);copy.textContent='Press Ctrl+C'}setTimeout(()=>copy.textContent='Copy',1500)};
 f.replaceChildren(el('h3','',s.name),el('div','',s.text),el('h3','','Collective variable'),xi,el('div','note',v.why));
 const dl=el('dl'),add=(a,b)=>dl.append(el('dt','',a),el('dd','',b)),n=x=>x.toFixed(2).replace('-','−');
 add('Reactant',n(v.reactant)+' '+v.unit);add('Transition state','about '+n(v.ts)+' '+v.unit);add('Product',n(v.product)+' '+v.unit);add('Windows',s.windows.length+', from '+n(s.windows[0])+' to '+n(s.windows.at(-1))+' '+v.unit);add('Force constant','K = '+s.force_constant+' in K(ξ − ξ₀)²');
 const dd=el('dd');if(s.known){dd.append(s.known.count.toLocaleString('en')+' '+s.known.words+', half of them '+Math.round(s.known.barrier_quartiles[0])+' to '+Math.round(s.known.barrier_quartiles[2])+' kcal/mol ');const b=el('button','plain','Show them');b.onclick=()=>behind(s);dd.append(b)}else dd.textContent=s.neutral?'none of this kind; the numbers come from rougher groups and rules':'none used: a charge or a single electron moves here, and everything learned is neutral with paired electrons';
 dl.append(el('dt','','Known reactions'),dd);add('Distances from',s.distances_from);
 if(s.two_dimensional)add('In two dimensions',s.two_dimensional.map(c=>c.formula).join('  and  '));f.append(dl);
 if(s.walls.length){f.append(el('h3','','Walls'));const u=el('ul','walls'),by=new Map;for(const w of s.walls){const d=w.distances.map(([,i,j])=>'d('+S.atoms[i-1]+i+'–'+S.atoms[j-1]+j+')').join(' + ');const k=w.force_constant>=1000?'H':d;if(!by.has(k))by.set(k,[[],w]);by.get(k)[0].push(d+' ≤ '+w.limit.toFixed(2))}
  for(const [k,[d,w]] of by){const li=el('li','',d.join(', '));li.append(el('small','',k==='H'?'These hydrogens take no part and should stay where they are.':w.why));u.append(li)}f.append(u)}
 const q=$('refs');q.replaceChildren(el('h3','first','References'));if(s.references.length){const u=el('ul','walls');for(const r of s.references){const li=el('li'),a=el('a','',r.authors+', '+r.journal+' '+r.year+', '+r.pages);a.href=r.url;a.target='_blank';a.rel='noopener noreferrer';li.append(a,el('div','',r.title),el('small','',r.relation));u.append(li)}q.append(u,el('div','note','From the fixed list of papers in the program; every one was looked up at Crossref. How this was checked is on the page “Data”.'))}else q.append(el('div','note','No paper in the collection matches this step. The ranking rests on the estimate alone.'));
 if(s.examples){q.append(el('h3','','Real reactions with the same bond changes'));const u=el('ul','walls');for(const r of s.examples.rows){const li=el('li','real');li.append(el('code','',r.smiles),el('small','',r.id+' in '+r.set+', barrier '+r.barrier.toFixed(1)+' kcal/mol, gas phase'));u.append(li)}q.append(u)}
 const groups={};for(const x of D.files){const i=x.indexOf('/'),g=i<0?'':x.slice(0,i);(groups[g]??=[]).push(x)}
 const nav=[];for(const g in groups){if(g)nav.push(el('p','',g));for(const x of groups[g]){if(/\/w(?!00)\d\d\//.test(x))continue;const b=el('button','',g?x.slice(g.length+1):x);b.dataset.f=x;b.onclick=()=>open_(x);nav.push(b)}}
 $('names').replaceChildren(...nav);open_(D.files.find(x=>x.endsWith('step'+(step+1)+'/w00/w.rst'))||D.files.find(x=>x.includes('4_ts'))||D.files[0]);stop();$('t').value=0;paint()}
async function open_(x){for(const b of $('names').querySelectorAll('button')){const on=b.dataset.f===x;b.setAttribute('aria-pressed',on);if(on)$('names').scrollTop=Math.max(0,b.offsetTop-$('names').offsetTop-160)}
 try{$('text').textContent=(await ask('file',{id:D.id,name:x})).text;$('text').scrollTop=0}catch(e){fail(e)}}
async function behind(s){try{const r=await ask('behind',{id:D.id,step}),t=$('listrows');$('listname').textContent=s.name;
  $('listnote').textContent=r.count.toLocaleString('en')+' reactions from which the numbers for this step were learned'+(r.count>r.rows.length?'; the '+r.rows.length+' smallest are shown':'')+'. The numbers are those in the files of the data sets.';
  const h=el('tr');for(const [x,w,c] of [['Data set','110px',''],['Number','140px',''],['Reaction','',''],['Barrier, kcal/mol','128px','num']]){const c_=el('th',c,x);if(w)c_.style.width=w;h.append(c_)}
  t.replaceChildren(h,...r.rows.map(q=>{const e=el('tr');e.append(el('td','',q.set),el('td','',q.id),el('td'),el('td','num',q.barrier.toFixed(1)));e.children[2].append(el('code','',q.smiles||'—'));return e}));$('list').showModal()}catch(e){fail(e)}}
$('listclose').onclick=()=>$('list').close();$('listcsv').onclick=async()=>save(await ask('behind',{id:D.id,step,csv:true}),'reactions.csv');
const grid=(names,rows)=>{const t=el('table'),h=el('tr');for(const n of names)h.append(el('th',n[1]||'',n[0]));t.append(h);for(const r of rows){const e=el('tr');r.forEach((x,k)=>{const c=el('td',names[k][1]||'');c.append(x??'');e.append(c)});t.append(e)}return t};
const to=(x,u)=>{const a=el('a','',x);a.href=u;a.target='_blank';a.rel='noopener noreferrer';return a},many=x=>x.toLocaleString('en');
function curve(rows,key,name,unit){const W=280,H=150,l=8,b=22,t=30,N='http://www.w3.org/2000/svg',g=(n,a,x)=>{const e=document.createElementNS(N,n);for(const k in a)e.setAttribute(k,a[k]);if(x!=null)e.textContent=x;return e};
 const s=g('svg',{viewBox:`0 0 ${W} ${H}`,role:'img','aria-label':name}),X=v=>l+(Math.log10(v)-1.8)/(5.6-1.8)*(W-2*l-26),top=Math.max(...rows.map(r=>r[key]))*1.05,Y=v=>H-b-(H-b-t)*v/top;
 s.append(g('text',{x:0,y:12,class:'v'},name),g('line',{x1:l,x2:W-l,y1:H-b,y2:H-b,stroke:'#cfcfd2'}));for(const [v,n] of [[100,'100'],[1e3,'1,000'],[1e4,'10,000'],[1e5,'100,000']])s.append(g('text',{x:X(v),y:H-6,'text-anchor':'middle'},n));
 s.append(g('path',{d:rows.map((r,k)=>(k?'L':'M')+X(r.reactions).toFixed(1)+' '+Y(r[key]).toFixed(1)).join(''),fill:'none',stroke:'#1d62b3','stroke-width':2}));
 rows.forEach((r,k)=>{const c=g('circle',{cx:X(r.reactions),cy:Y(r[key]),r:4,fill:'#1d62b3',stroke:'#fff','stroke-width':1.5});c.append(g('title',{},many(r.reactions)+' reactions: '+r[key]+' '+unit));s.append(c);if(!k||k===rows.length-1)s.append(g('text',{x:X(r.reactions),y:Y(r[key])-9,'text-anchor':'middle',class:'v'},r[key].toFixed(key==='distance'?2:1)))});return s}
async function sources(){const d=await ask('data',{}),p=$('data'),of=r=>d.sets.filter(s=>s.role===r),T=d.results.kept_aside.all,sum=k=>Object.values(d.counts).reduce((a,c)=>a+(c[k]||0),0),left=c=>Object.entries(c).filter(([k])=>k.startsWith('left')).reduce((a,[,n])=>a+n,0);
 const f=(x,u)=>x.median.toFixed(u==='Å'?2:1)+' '+u,all=Object.values(d.counts).reduce((a,c)=>a+Object.values(c).reduce((x,y)=>x+y,0),0);
 const button=el('button','main','Check now'),list=el('button','','Save the list of all reactions'),said=el('ul','said'),row=el('div','row'),curves=el('div','curves');row.append(button,list);
 for(const [k,n,u] of [['distance','Distance in the transition state, Å','Å'],['energy','Reaction energy, kcal/mol','kcal/mol'],['barrier','Barrier, kcal/mol','kcal/mol']])curves.append(curve(d.results.curve,k,n,u));
 p.replaceChildren(el('h1','','Where the numbers come from'),el('p','','Barriers, distances in the transition state and bond energies were learned from two public collections of calculated reactions. For reactions without ions a graph network gives the energies, the barriers and the distances. For everything else learning means counting and averaging by the kind of bond change, and a fit of bond energies. Barriers of negative ions in water come from measured rate constants. One reaction in ten was kept aside and served only as a test.'),
  to('How it works, step by step, with one reaction worked out by hand','https://github.com/strawberryHunter/findmechanism/blob/main/docs/HOW_IT_WORKS.md'),
  el('h2','','Learned from'),grid([['Data set'],['Provided by'],['Licence'],['Learned','num'],['Kept aside','num'],['Left out','num']],of('training').map(s=>[to(s.name,s.url),s.provider,s.licence,many(d.counts[s.name].training),many(d.counts[s.name].test),many(left(d.counts[s.name]))])),
  el('p','','The graph network learned from seven more. They add larger molecules, dipoles, radicals and a better level of theory:'),grid([['Data set'],['Provided by'],['Licence'],['Learned','num'],['Validation','num'],['Test','num'],['Left out','num']],of('network').map(s=>[to(s.name,s.url),s.provider,s.licence,...['training','validation','test','left'].map(k=>many(s.split[k]))])),
  el('p','','For the reaction energies it also learned single molecules, and bonds that break. Molecules of a validation or test reaction were left out:'),grid([['Data set'],['Provided by'],['Licence'],['Learned','num']],of('energies').map(s=>[to(s.name,s.url),s.provider,s.licence,s.learned])),
  el('h2','','What was taken from them'),grid([['From every reaction'],['Becomes'],['You see it in']],[
   ['Which bonds break, form or change their order',many(d.patterns.close+d.patterns.exact+d.patterns.shape+d.patterns.types)+' patterns at four levels, from the whole ring or chain with the neighbours of its atoms down to the pairs of elements','the name of a step, “Known reactions”'],
   ['Barrier and reaction energy, in both directions','for every pattern a line of the barrier against the reaction energy','the order of the mechanisms'],
   ['Lengths of the changing bonds in the transition state','for every pattern their medians','the guess for the transition state, the middle of the windows'],
   ['Reaction energy ('+many(d.energies_from)+' reactions without charges)','energies of '+many(d.pieces)+' kinds of bonds and groups, by a fit that starts from textbook values','the energies of intermediates'],
   ['Reaction path (19,662 paths of Reaction-QM)','the rule that the variable holds the four distances that change most','the collective variable']]),
  el('div','note','“Show them” beside the known reactions of a step lists every single reaction behind its numbers.'),
  el('h2','','Errors on the '+many(sum('test'))+' reactions kept aside'),grid([['Median error'],['Rules and textbook values','num'],['Statistics','num'],['Network','num']],[['Distance in the transition state',f(T.distances.before,'Å'),f(T.distances.after,'Å'),f(d.results.network.test.distance,'Å')],['Reaction energy',f(T.energies.before,'kcal/mol'),f(T.energies.after,'kcal/mol'),f(d.results.network.test.energy,'kcal/mol')],['Barrier',f(T.barriers.before,'kcal/mol'),f(T.barriers.after,'kcal/mol'),f(d.results.network.test.barrier,'kcal/mol')]]),
  el('div','note','These are estimates that serve to choose what to calculate. They do not replace the calculation.'),curves,el('div','note','Mean error of the statistics on the same test reactions against the number of reactions learned'),el('p','gap',of('training').map(s=>s.result||'').join(' ').trim()),el('h2','','What version 1.5.0 changed'),grid([['Median error of the barrier'],['Reactions','num'],['1.3.0','num'],['1.4.0','num'],['1.5.0','num']],[['Small molecules','small'],['CCSD(T)-F12 barriers, RDB7','RDB7'],['Dipolar cycloadditions','CYC'],['Small radicals','RAD'],['RGD1 with substituents','AR'],['Larger radicals','R19'],['Diels–Alder reactions','DA']].map(([n,k])=>{const v=d.results.network.versions[k];return [n,many(v['1.5.0'].reactions),...['1.3.0','1.4.0','1.5.0'].map(q=>v[q]?f(v[q].barrier,'kcal/mol')+(v[q].answered<.9*v[q].reactions?' ('+many(v[q].answered)+' answered)':''):'—')]})),to('How the accuracy was raised','https://strawberryhunter.github.io/findmechanism/accuracy.html'),
  ...(H=>H?[el('h2','','Which intermediates hold'),el('p','','Intermediates that the program proposes for reactions of both collections were optimised with GFN2-xTB in water. Whether one keeps its bonds was learned from those of the training reactions, by its charged, open and unusual atoms. An intermediate that may fall apart makes its mechanism less likely. The table compares what is expected with what happened, for '+many(H.intermediates)+' intermediates of reactions kept aside.'),
   grid([['Expected to hold'],['Intermediates','num'],['Held','num']],H.ranges.map(([a,b,n,h])=>[Math.round(100*a)+' to '+Math.round(100*b)+' %',many(n),Math.round(100*h)+' %']))]:[])(d.results.intermediates),
  el('h2','','Tested on collections that were never used for learning'),grid([['Data set'],['Provided by'],['Licence'],['Result']],of('test').map(s=>[to(s.name,s.url),s.provider,s.licence,s.result||s.why])),
  el('h2','','Compared or linked'),grid([['Source'],['Licence'],['What for']],of('reference').map(s=>[to(s.name,s.url),s.licence,s.result||s.why])),
  el('h2','','Looked at and not used'),grid([['Source'],['Licence'],['Why not']],of('not used').map(s=>[to(s.name,s.url),s.licence,s.why])),
  el('h2','','Papers'),el('p','','The program recommends papers only from the list below, which is part of the program. It chooses by the kind of step and never makes up a reference. Nothing was learned from these papers. On '+d.papers.date+' authors, title, journal, year, volume and pages of all '+d.papers.rows.length+' were compared with the record of the DOI at Crossref, and '+(d.papers.rows.filter(r=>r.retracted).length||'none')+' of them is marked as retracted there or at OpenAlex.'),
  grid([['Paper'],['Title'],['The sentence beside it rests on']],d.papers.rows.map(r=>[to(r.authors+', '+r.journal+' '+r.year,r.url),r.title,r.note_from==='method'?'paper on a method or program':r.note_from])),
  el('p','note','“title” means that no abstract was at hand: read the paper before you rely on it. To look all of them up again: findmechanism --check-papers'),
  el('h2','','Check it yourself'),el('p','','The list names all '+many(all)+' reactions with their numbers in the original files, and says what each was used for. The check makes the numbers of the tool again from this list and repeats the test. It takes about half a minute.'),row,said,
  grid([['File of the provider'],['Size','num'],['MD5 of the file that was read'],['The provider gives']],['training','test'].flatMap(of).flatMap(s=>(s.files||[]).map(f=>[f.name.split('/').pop()+' ('+s.name+')',f.bytes<1e9?(f.bytes/1e6).toFixed(f.bytes<1e7?1:0)+' MB':(f.bytes/1e9).toFixed(1)+' GB',el('code','',f.md5),f.published?(f.published===f.md5?'the same':'another one'):'none']))),
  el('p','note','In a terminal: findmechanism --check. With the original files in a folder, findmechanism --check FOLDER also compares their checksums with those of the providers and calculates reactions chosen by chance again.'));
 list.onclick=async()=>{list.disabled=true;save(await ask('records',{}),'findmechanism_records.csv.gz');list.disabled=false};
 const show=c=>{said.replaceChildren(...c.lines.map(([g,w])=>{const e=el('li',g?'':'bad');e.append(el('b','',g?'ok':'wrong'),el('span','',w));return e}));button.disabled=!c.done;button.textContent=c.done?'Check now':'Checking …'};
 const follow=async()=>{const c=await ask('check',{});show(c);if(!c.done)setTimeout(follow,1000)};button.onclick=async()=>{show(await ask('check',{start:true}));setTimeout(follow,600)};const c=await ask('check',{});if(c.lines.length||!c.done){show(c);if(!c.done)follow()}}
$('source').onclick=async()=>{if(!$('data').hidden)return page(D?'result':'empty');try{await sources();page('data')}catch(e){fail(e)}};
$('go').onclick=()=>work();
for(const b of document.querySelectorAll('[data-try]'))b.onclick=()=>{[$('reactant').value,$('product').value]=b.dataset.try.split('>>');names={};given=null;work()};
$('pick').onclick=()=>{$('file').value='';$('file').click()};$('file').onchange=()=>take($('file').files);
let deep=0;addEventListener('dragenter',e=>{e.preventDefault();deep++;document.body.classList.add('over')});addEventListener('dragleave',()=>{if(--deep<1){deep=0;document.body.classList.remove('over')}});addEventListener('dragover',e=>e.preventDefault());
addEventListener('drop',e=>{e.preventDefault();deep=0;document.body.classList.remove('over');if(e.dataTransfer.files.length)take(e.dataTransfer.files);else{const t=e.dataTransfer.getData('text').trim();if(t.split('>>').length===2){[$('reactant').value,$('product').value]=t.split('>>');names={};given=null;work()}}});
$('swap').onclick=()=>{if(given){turned=!turned;return work()}[$('reactant').value,$('product').value]=[$('product').value,$('reactant').value];names={reactant:names.product,product:names.reactant};if($('reactant').value&&$('product').value)work()};
for(const k of ['reactant','product']){const change=()=>{delete names[k];given=null;for(const q of ['reactant','product'])$(q).placeholder='SMILES or coordinates';const v=$(k).value;if(v.includes('>>')){[$('reactant').value,$('product').value]=v.trim().split('>>');names={}}};
 $(k).oninput=change;$(k).onpaste=()=>setTimeout(()=>{change();if($('reactant').value.trim()&&$('product').value.trim())work()});
 $(k).onkeydown=e=>{if(e.key==='Enter'&&(e.ctrlKey||e.metaKey||!e.shiftKey&&!$(k).value.includes('\n'))){e.preventDefault();work()}}}
$('zip').onclick=async()=>{const same=made.from===JSON.stringify(from());if(!(same&&made.options===JSON.stringify(options()))&&!await work(same?which:0))return;try{save(await ask('zip',{id:D.id}),'findmechanism.zip')}catch(e){fail(e)}};
let rot=[1,0,0,0,1,0,0,0,1];const mul=(a,b)=>[0,1,2].flatMap(i=>[0,1,2].map(j=>a[3*i]*b[j]+a[3*i+1]*b[3+j]+a[3*i+2]*b[6+j]));
const turn=(x,y)=>{const c=Math.cos,s=Math.sin;rot=mul(mul([1,0,0,0,c(y),-s(y),0,s(y),c(y)],[c(x),0,s(x),0,1,0,-s(x),0,c(x)]),rot);paint()};turn(.5,.35);
const C={H:'#fff',C:'#4a4a4d',N:'#3b63c4',O:'#cf3a30',F:'#58a05c',Cl:'#3f9a48',Br:'#8f3f2a',I:'#6b3a8c',S:'#d1a92a',P:'#d9812e'},Z={H:.24,C:.36,N:.35,O:.34};
function paint(){if(!D)return;const G=D.shapes[step],cv=$('c'),k=devicePixelRatio||1,w=cv.clientWidth,h=cv.clientHeight;if(!w)return;cv.width=w*k;cv.height=h*k;const g=cv.getContext('2d');g.scale(k,k);g.clearRect(0,0,w,h);
 const t=+$('t').value,a=Math.min(Math.floor(t),G.path.length-2),f=t-a,E=D.summary.atoms.concat(),N=G.path[0].length;
 let X=G.path[a].map((p,i)=>p.map((v,d)=>v*(1-f)+G.path[a+1][i][d]*f));let size=2;for(const F_ of G.path)for(const p of F_)size=Math.max(size,Math.hypot(...p));
 const mid=[0,1,2].map(d=>X.reduce((s,p)=>s+p[d],0)/N),z0=Math.min(w,h-24)/2/(size*.92+.4);X=X.map(p=>{const q=p.map((v,d)=>v-mid[d]);return [0,1,2].map(i=>rot[3*i]*q[0]+rot[3*i+1]*q[1]+rot[3*i+2]*q[2])});
 const P=X.map(p=>{const s=z0*(1+p[2]*.025);return [w/2+p[0]*s,h/2+8-p[1]*s,p[2],s]}),items=[],key=(i,j)=>i<j?i+'-'+j:j+'-'+i,out=new Set(G.broken.map(b=>key(...b))),inn=new Set(G.made.map(b=>key(...b)));
 const list=new Map;for(const [i,j,o] of (t<G.path.length/2?G.R:G.P))list.set(key(i,j),[i,j,o]);for(const b of [...G.broken,...G.made])if(!list.has(key(...b)))list.set(key(...b),[...b,1]);
 for(const [q,[i,j,o]] of list)items.push([(X[i][2]+X[j][2])/2-.2,()=>{const [A,B]=[P[i],P[j]],c=out.has(q)?'#b8322a':inn.has(q)?'#1d62b3':'#8b8b90',dx=B[0]-A[0],dy=B[1]-A[1],l=Math.hypot(dx,dy)||1,s=z0*.075;g.strokeStyle=c;g.lineCap='round';
  if(out.has(q)||inn.has(q)){g.setLineDash([z0*.13,z0*.15]);g.lineWidth=z0*.09;g.beginPath();g.moveTo(A[0],A[1]);g.lineTo(B[0],B[1]);g.stroke();g.setLineDash([]);return}
  const n=o>=2?(o>=3?[-1.5,0,1.5]:[-.8,.8]):[0];g.lineWidth=n.length>1?z0*.07:z0*.13;for(const m of n){const ox=-dy/l*s*m,oy=dx/l*s*m;g.beginPath();g.moveTo(A[0]+ox,A[1]+oy);g.lineTo(B[0]+ox,B[1]+oy);g.stroke()}}]);
 P.forEach((p,i)=>items.push([p[2],()=>{const e=E[i]||'C',r=(Z[e]||.42)*p[3]*.72;g.beginPath();g.arc(p[0],p[1],r,0,7);g.fillStyle=C[e]||'#7a7a80';g.fill();g.lineWidth=1;g.strokeStyle=e==='H'?'#a0a0a5':'rgba(0,0,0,.35)';g.stroke()}]));
 items.sort((p,q)=>p[0]-q[0]).forEach(x=>x[1]());g.font='600 12px system-ui,Arial';g.textAlign='left';g.lineWidth=3;g.strokeStyle='#fff';g.fillStyle='#171717';for(const i of G.touched){const p=P[i],x=p[0]+z0*.26+2,y=p[1]-z0*.2,s=E[i]+(i+1);g.strokeText(s,x,y);g.fillText(s,x,y)}
 const v=G.xi[a]*(1-f)+G.xi[a+1]*f;$('xi').textContent='ξ = '+v.toFixed(2).replace('-','−')+' '+D.summary.steps[step].variable.unit}
let film=0;const stop=()=>{cancelAnimationFrame(film);film=0;$('play').textContent='Play'};
$('play').onclick=()=>{if(film)return stop();const t=$('t');let last=performance.now(),at=+t.value;if(at>=+t.max)at=0;$('play').textContent='Pause';
 const go=now=>{at=Math.min(at+(now-last)*t.max/4000,+t.max);last=now;t.value=at;paint();at<+t.max?film=requestAnimationFrame(go):stop()};film=requestAnimationFrame(go)};      // from the reactant to the product in four seconds
$('t').oninput=()=>{stop();paint()};addEventListener('resize',paint);let at=null;$('c').onpointerdown=e=>{at=[e.clientX,e.clientY];$('c').setPointerCapture(e.pointerId)};$('c').onpointermove=e=>{if(at){turn((e.clientX-at[0])*.01,(e.clientY-at[1])*.01);at=[e.clientX,e.clientY]}};$('c').onpointerup=$('c').onpointercancel=()=>at=null;
</script></body></html>
"""


# ---------------------------------------------------------------- the command

def reaction(words):
    """(reactant, product) from SMILES with >>, from structure files, or from two of either."""
    if len(words) == 1 and words[0].count('>') == 2:
        a, _, b = words[0].split('>')                           # what stands between are solvents and catalysts
        return read(a), read(b)
    paths = [os.path.expanduser(w) for w in words]
    if words and all(os.path.isfile(w) for w in paths):
        files = []
        for w in paths:
            with open(w, encoding='utf-8', errors='replace') as f:
                files.append(dict(name=w, text='' if UNREAD.search(w) else f.read()))
        return sides_of(files)
    if len(words) != 2:
        raise InputError('Give a reaction as "reactant>>product" in SMILES, or structure files for both sides.')
    return read(words[0]), read(words[1])


def training():
    """data/training.py, which made the library and can check it."""
    spec = importlib.util.spec_from_file_location('findmechanism_training', os.path.join(HERE, 'data', 'training.py'))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def site_settings():
    """Lines for settings.sh that a user keeps for the own computer."""
    path = os.path.join(os.environ.get('XDG_CONFIG_HOME') or os.path.expanduser('~/.config'), 'findmechanism', 'settings.sh')
    try:
        with open(path, encoding='utf-8') as f:
            return f.read()
    except OSError:
        return None


def show(plan):
    """The recommendation as text."""
    out = ['Mechanisms (highest point in kcal/mol, rough estimate)']
    out += ['  %s %d  %-90s %3.0f%s' % ('>' if getattr(plan, 'mechanism', None) is m else ' ', k + 1, m.name, m.height, '   an intermediate may fall apart' * shaky(m)) for k, m in enumerate(plan.mechanisms)]
    for n, p in enumerate(plan.parts, 1):
        out += ['', 'Step %d: %s' % (n, p.name), '  ' + p.text, '  xi = %s' % p.cv.formula(p.step), '  reactant %.2f, transition state about %.2f, product %.2f %s' % (*p.cv.ends, p.cv.unit),
                '  %d windows from %.2f to %.2f, K = %g' % (len(p.windows), p.windows[0], p.windows[-1], p.force)]
        if p.fact:
            out.append('  %d known reactions %s: %.0f to %.0f kcal/mol' % (p.fact['count'], OF[p.fact['level']], p.fact['barrier'][1], p.fact['barrier'][3]))
        out += ['  paper: %s, %s %d, %s, doi:%s' % (*(cite(k)[x] for x in ('authors', 'journal', 'year', 'pages', 'doi')),) for k, _ in p.papers] or ['  paper: none in the collection']
        out += ['  %s: %s, %.1f kcal/mol' % (r['id'], r['smiles'], r['barrier']) for r in (p.known['rows'] if p.known else [])]
        out += ['  wall: %s <= %.2f' % (CV('distance', t, '').formula(p.step), l) for _, t, l, _, _ in p.walls]
    return '\n'.join(out + [''] + plan.notes)


def main(argv=None):
    a = argparse.ArgumentParser(prog='findmechanism', description=__doc__.split('\n')[0], formatter_class=argparse.RawDescriptionHelpFormatter, epilog='\n'.join(__doc__.split('\n')[1:]))
    a.add_argument('reaction', nargs='*', help='"reactant>>product" as SMILES, or the structure files of both sides')
    a.add_argument('-o', '--out', help='new folder for the input files')
    a.add_argument('-m', '--mechanism', type=int, default=1, help='number of the mechanism in the list (default 1)')
    a.add_argument('--helper', choices=sorted(HELPERS), help='molecule that carries protons')
    a.add_argument('--method', help='Gaussian method (%s)' % DEFAULTS['method'])
    a.add_argument('--basis', help='Gaussian basis set (%s)' % DEFAULTS['basis'])
    a.add_argument('--solvent', help='solvent for Gaussian and ORCA (water); "none" for the gas phase')
    a.add_argument('--orca', help='ORCA keywords (%s)' % DEFAULTS['orca'])
    a.add_argument('--energy-basis', help='Gaussian basis set for the energies of the optimised states (%s)' % DEFAULTS['energy_basis'])
    a.add_argument('--orca-energy', help='ORCA keywords for the same (%s)' % DEFAULTS['orca_energy'])
    a.add_argument('--cores', type=int)
    a.add_argument('--memory', type=int, help='GB')
    a.add_argument('--ps', type=float, help='length of an umbrella window (%g)' % DEFAULTS['ps'])
    a.add_argument('--skip', type=float, help='ps left out at the start of every window (%g)' % DEFAULTS['skip'])
    a.add_argument('--spacing', type=float, help='distance between windows (0.1 A or 10 degrees)')
    a.add_argument('--force', type=float, help='force constant K in K(x-x0)^2 (100 kcal/mol/A^2)')
    a.add_argument('--atoms', help='numbers of the atoms in your own topology, in the order of the reactant, as 4101,4117,... ; leaves out the building of a system')
    a.add_argument('--mask', help='QM region in your own topology (with --atoms), as ":35,78,210"')
    a.add_argument('--qmcharge', type=int, help='charge of that QM region')
    a.add_argument('--json', action='store_true', help='print the result as JSON')
    a.add_argument('--check', nargs='?', const='', metavar='FOLDER', help='make the learned numbers again and compare; with a FOLDER also from the files of the providers')
    a.add_argument('--check-papers', action='store_true', help='look every paper that the program can recommend up at Crossref: does it exist, is it cited correctly, was it retracted')
    a.add_argument('--port', type=int, default=0, help='port of the window')
    a.add_argument('--no-browser', action='store_true')
    a.add_argument('--version', action='version', version='FindMechanism ' + __version__)
    o = a.parse_args(argv)
    for stream in (sys.stdout, sys.stderr):                     # a terminal that does not know every sign shows a question mark
        if hasattr(stream, 'reconfigure'):
            stream.reconfigure(errors='replace')
    try:
        if o.check_papers:
            bad = quiet = n = 0
            for good, words in check_papers():
                n, bad, quiet = n + 1, bad + (good is False), quiet + (good is None)
                print({True: 'ok      ', False: 'WRONG   ', None: 'no word '}[good] + words, flush=True)
            print('%d papers: %d agree with Crossref, %d do not, %d without an answer' % (n, n - bad - quiet, bad, quiet))
            return 1 if bad or quiet else 0
        if o.check is not None:
            return 1 if training().main('check', *([o.check] if o.check else [])) else 0
        if not o.reaction:
            return serve(o.port, not o.no_browser)
        R, P = reaction(o.reaction)
        plan = Plan(R, P, helper=o.helper)
        if not 1 <= o.mechanism <= len(plan.mechanisms):
            raise InputError('There are %d mechanisms.' % len(plan.mechanisms))
        plan.build(o.mechanism - 1, o.spacing, o.force)
        options = {k: getattr(o, k) for k in ('method', 'basis', 'solvent', 'orca', 'energy_basis', 'orca_energy', 'cores', 'memory', 'ps', 'skip', 'mask', 'qmcharge')}
        if (o.solvent or '').lower() in ('none', 'gas'):
            options['solvent'] = ''
        if o.atoms:
            own = [int(x) for x in re.split(r'[,\s]+', o.atoms.strip())]
            n = plan.parts[0].step.n
            if len(own) != n or len(set(own)) != n:
                raise InputError('--atoms needs %d different numbers, one for every atom of the reactant%s; there are %d.' % (n, ' and of the helper' if plan.mechanism.helpers else '', len(own)))
            options['atoms'] = dict(enumerate(own))
            if o.mask and o.qmcharge is None:
                raise InputError('Give the charge of the QM region with --qmcharge.')
        files = make(plan, settings=site_settings(), **options)
        if o.out:
            write(files, o.out)
        print(files['summary.json'] if o.json else show(plan) + ('\n%d files in %s' % (len(files), o.out) if o.out else ''))
    except InputError as e:
        print('findmechanism: %s' % e, file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())
