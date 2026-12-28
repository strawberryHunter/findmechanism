#!/usr/bin/env python3
"""Barrier and reaction energy from the outputs in this folder: python3 barrier.py

Energy: the single point at the better level. Free energy: the same plus the thermal correction (298 K, 1 atm) of the frequencies at the optimised structure.
"""
import re
END, ENERGY, THERMAL, TABLE, MODES, IMAGINARY = r"ORCA TERMINATED NORMALLY", r"FINAL SINGLE POINT ENERGY +(-?[\d.]+)", r"G-E\(el\) +\.\.\. +(-?[\d.]+)", r"VIBRATIONAL FREQUENCIES", r".*\*\*\*imaginary mode\*\*\*", r"imaginary"
STATES = {'reactant': ('1_reactant.out', '4_energy_reactant.out'), 'transition state': ('2_neb_ts.out', '4_energy_ts.out'), 'product': ('1_product.out', '4_energy_product.out')}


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
        print('%s has %d imaginary frequencies, %s has %d. The numbers below do not hold.' % (freq, count, 'a transition state' if want else 'a minimum', want))
    energy = last(ENERGY, single, read(single))
    rows.append((state, energy, energy + last(THERMAL, freq, text)))
print('%-18s %12s %12s   kcal/mol, reactant = 0' % ('', 'energy', 'free energy'))
for state, energy, free in rows:
    print('%-18s %12.1f %12.1f' % (state, (energy - rows[0][1]) * 627.5095, (free - rows[0][2]) * 627.5095))
