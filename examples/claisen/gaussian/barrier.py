#!/usr/bin/env python3
"""Barrier and reaction energy from the outputs in this folder: python3 barrier.py

Energy: the single point at the better level. Free energy: the same plus the thermal correction (298 K, 1 atm) of the frequencies at the optimised structure.
"""
import re
END, ENERGY, THERMAL, TABLE, MODES, IMAGINARY = r"Normal termination", r"SCF Done:  E\(\S+ = +(-?[\d.]+)", r"Thermal correction to Gibbs Free Energy= +(-?[\d.]+)", r"Harmonic frequencies (cm**-1)", r"Frequencies -- .*", r"-\d"
STATES = {'reactant': ('1_reactant.log', '6_energy_reactant.log'), 'transition state': ('4_ts.log', '6_energy_ts.log'), 'product': ('1_product.log', '6_energy_product.log')}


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
