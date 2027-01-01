"""The network that estimates energies, barriers and the bonds of the transition state, from the published collections to the file in the program.

    python3 network.py graphs FOLDER WHERE [PART PARTS]     every reaction of the list as whole numbers (FOLDER as for training.py; h5py)
    python3 network.py molecules FOLDER WHERE [PART PARTS]  the collections of molecules as whole numbers (RDKit)
    python3 network.py join WHERE                           one file, with the reactions kept aside marked
    python3 network.py train WHERE SEED [epochs=25 ...]     learns (PyTorch and a graphics card, about 15 minutes)
    python3 network.py write WHERE SEED ...                 findmechanism_network.npz, 8-bit numbers
    python3 network.py test WHERE FILE.npz [PART PARTS]     the errors, calculated with numpy as the program does it

Collections (name: what, folder, size of the test part)
    RGD1, Reaction-QM   training.py                         n = 0 mod 10 of the reaction number; validation n = 1 mod 20
    AR                  RGD1 reactions with substituents    ar/, goes where its RGD1 reaction goes
    CYC                 dipolar cycloadditions in water     cyc/, one in five pairs of molecules; validation one in ten
    RAD                 radicals                            rad/, one in five; validation one in ten
    RDB7                CCSD(T)-F12                         rdb7/, split as RGD1
    R19                 RDB19-Rad, larger radicals          rdb19/, split as RGD1
    DA, DAX             Diels-Alder reactions               da/, split as CYC; M06-2X and GFN2-xTB
    XAT                 boryl radicals take chlorine        boryl/, split as RGD1 (BorylXAT-DB)
    BDE                 bonds that break (BDE-db2)          bde2/, energies only: molecules with S, P or a halogen; 1 in 50 for validation, no test part
Molecules, for the energy alone; none that occurs in a validation or test reaction
    G4                  GDB-9 by G4(MP2)                    g4/
    M06                 BDE-db, molecules and radicals      mol/paton_formation_*.csv
    QMUGS               drug-like molecules                 mol/qmugs1_*.csv, up to 24 atoms other than hydrogen
Every collection has a level, see LEVELS. The network learns all of them and the differences; the program shows level 1.
Validation is for choices, the test parts are looked at when everything is decided.
"""
import csv, glob, hashlib, json, os, pickle, re, sys, tarfile, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.dirname(os.path.dirname(HERE))]
import findmechanism as x
import training as t

ATOM = [13, 7, 7, 4, 4, 7, 7, 7, 7, 5, 5, 7]            # how many values each number can have, see in_numbers in the program
BOND = [5, 5, 6, 6, 9]
SWAPN = [0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 11]; SWAPE = [1, 0, 3, 2, 4]          # the same reaction read backward
RN, PN, RE, PE = [0, 1, 3, 5, 7, 9], [0, 2, 4, 6, 8, 10], [0, 2], [1, 3]         # what one side alone knows
MEAN, WIDTH, HARTREE = 60., 25., 627.5095
JOIN = 12.2, 15.1                                       # free energy (1 M) minus electronic energy, barrier and reaction, when two molecules join by two new bonds: medians of 2,215 training reactions of RGD1
LOOSE = 7.7, 10., 11.                                   # the same with one unpaired electron: barrier when a radical takes an atom (787 training reactions of R19 against the barriers of BH76), barrier and
MOLAR = 1.9                                             # reaction when it adds to a molecule (923, against the network of 1.4, which had learned RAD); from 1 atm to 1 M
LEVELS = {'RGD1': 0, 'Reaction-QM': 0, 'AR': 0,              # B3LYP-D3/TZVP
          'RDB7': 1, 'CYC': 1, 'RAD': 1,                    # CCSD(T)-F12 or as good
          'R19': 3,                                         # M06-2X/def2-QZVP, free energies
          'DA': 4, 'DAX': 5,                                # free energies by M06-2X/def2-TZVP and by GFN2-xTB
          'BDE': 6,                                         # M06-2X/def2-TZVP, enthalpies
          'XAT': 8}                                         # wB97X-D/6-311+G(d,p) in toluene, free energies
MOLECULES = {'G4': 1, 'M06': 6, 'QMUGS': 7}                 # the last one by wB97X-D/def2-SVP
COUNT = 9                                               # level 2 is free: Halo8 was tried there and left out, docs/HOW_IT_WORKS.md says why
TRAIN, VALID, TEST, OTHER_TS, NOT_ITS_TS = 0, 1, 2, 8, 9


def remainder(text, n):
    return int(hashlib.sha1(text.encode()).hexdigest()[:8], 16) % n


def graphs(folder, where, part=0, parts=1):
    """Every reaction with its barriers and, where it is published, its transition state."""
    import h5py, outside
    part, parts, rows, out = int(part), int(parts), {(r['set'], r['id']): r for r in t.read([t.RECORDS]) if r['use'] in ('test', 'training')}, []
    at = lambda *name: os.path.join(folder, *name)

    def add(name, key, R, P, f, b, ts=None, parent=''):
        atoms, bonds, ends = x.in_numbers(x.change_between(R, P))
        known = [sorted(int(x.Graph([m.el[a] for a in p], [x.pair(p.index(i), p.index(j)) for i, j in m.sigma if i in p]).hashes([()])[0]) for p in map(sorted, m.parts)) for m in (R, P)]
        fits = ts is not None and [x.NUMBER[e] for e in R.el] == [int(e) for e in ts[0]]
        out.append(dict(set=name, id=key, n=t.reaction_number(R, P), f=f, b=b, node=atoms.astype(np.int8), edge=bonds.astype(np.int8), e=ends.astype(np.int16), known=known[0] + known[1], parent=parent,
                        pair='.'.join(map(str, known[0])), ts=np.array(ts[1], np.float32) if fits else np.full((R.n, 3), np.nan, np.float32)))

    def both(a, b, mult=None):
        (ea, ba), (eb, bb) = t.mapped(a), t.mapped(b)
        if ea != eb:
            raise ValueError('not the same atoms')
        order = sorted(ea); k = {n: i for i, n in enumerate(order)}; el = [ea[n] for n in order]
        return [x.Mol(el, None, [(k[i], k[j]) for i, j in q], 0, mult) for q in (ba, bb)]

    def whole(smiles):
        """The hydrogens that CYC only counts, as in [CH2:1], written out; each gets the number of its atom, so that it is the same one on both sides."""
        from rdkit import Chem
        m = Chem.AddHs(Chem.MolFromSmiles(smiles)); seen = {}
        for a in m.GetAtoms():
            if not a.GetAtomMapNum():
                if a.GetAtomicNum() != 1:
                    raise ValueError('an atom without a number')
                n = a.GetNeighbors()[0].GetAtomMapNum(); seen[n] = seen.get(n, 0) + 1; a.SetAtomMapNum(1000 * seen[n] + n)
        return Chem.MolToSmiles(m, allHsExplicit=True)
    store = h5py.File(at('rgd1/RGD1_CHNO.h5'), 'r'); more = h5py.File(at('reactionqm/B3LYPD3_TZVP.h5'), 'r')
    boxes = sorted((min(map(int, re.findall(r'\d+', k))), k) for k in more); first = [b[0] for b in boxes]
    for name, path, col in (('RGD1', 'rgd1/RGD1CHNO_AMsmiles.csv', 'reaction'), ('Reaction-QM', 'reactionqm/B3LYPD3_TZVP_reaction_info.csv', 'reaction_id')):
        for k, r in enumerate(csv.DictReader(open(at(path)))):
            if k % parts != part or (name, r[col]) not in rows:
                continue
            row = rows[name, r[col]]
            if name == 'RGD1':
                g = store[r[col]]; z = g['elements'][()]; el = [x.ELEMENTS[int(e)] for e in z]
                R, P = (x.Mol(el, np.array(g[q]), charge=0) for q in ('RG', 'PG')); ts = z, g['TSG'][()]
            else:
                R, P = both(*r['reaction_smiles'].split('>>')); ts = None
                for a in range(np.searchsorted(first, int(re.search(r'\d+', r[col]).group()), 'right') - 1, -1, -1):
                    if r[col] in more[boxes[a][1]]:
                        g = more[boxes[a][1]][r[col]]['TS']; ts = g['atomic_numbers'][()], g['coordinates'][()]
                        break
            add(name, r[col], R, P, float(row['forward']), float(row['backward']), ts=ts)
    for k, r in enumerate(csv.DictReader(open(at('rdb7/ccsdtf12_dz.csv')))):
        if k % parts == part:
            try:
                add('RDB7', r['idx'], *outside.graphs(r['rsmi'], r['psmi']), float(r['dE0']), float(r['dE0']) - float(r['dHrxn298']))
            except Exception as e:
                print('RDB7', r['idx'], 'left out:', type(e).__name__)
    # RGD1 reactions with substituents; barriers from the electronic energies of the files
    js = lambda n: json.load(open(at('ar', n))); maps, plain, parent = (js('ar_%s_dict.json' % n) for n in ('atom_mapped_smi', 'smi', 'mr')); ids = sorted(maps)[part::parts]; want = set(ids)
    sides, tops = ({r[c]: float(r['spe']) for r in csv.DictReader(open(at('ar', n))) if r['spe']} for n, c in (('react_prod_smi_energy_list.csv', 'smi'), ('ar_transition_state_energy_list.csv', 'ar'))); shape = {}
    for k, lines in xyz_files(at('ar/ar_transition_state_geometries_dft_optimized.tar.gz'), want):
        shape[k] = [x.NUMBER[w[0]] for w in lines], [[float(v) for v in w[1:4]] for w in lines]
    for k in ids:
        try:
            a, b = (sum(sides[q] for q in s.split('.')) for s in plain[k].split('>>'))
            add('AR', k, *both(*maps[k].split('>>')), (tops[k] - a) * HARTREE, (tops[k] - b) * HARTREE, ts=shape.get(k), parent=parent[k])
        except Exception as e:
            print('AR', k, 'left out:', type(e).__name__)
    for name, path, mult in (('CYC', 'cyc/full_dataset.csv', None), ('RAD', 'rad/ccsdtf12_rad.csv', 2)):
        for k, r in enumerate(csv.DictReader(open(at(path)))):
            if k % parts == part:
                try:
                    if name == 'CYC':
                        add(name, 'C' + r['rxn_id'], *both(*map(whole, r['rxn_smiles'].split('>>'))), float(r['G_act']) - JOIN[0], float(r['G_act']) - float(r['G_r']) - JOIN[0] + JOIN[1])
                    else:
                        add(name, 'R' + r['idx'], *both(r['rsmi'], r['psmi'], mult), float(r['dE0']), float(r['dE0']) - float(r['dH0']))
                except Exception as e:
                    print(name, k, 'left out:', type(e).__name__)

    def joined(R, P, g, e):
        """Barriers in both directions from free energies (1 M)."""
        less, lone = len(R.parts) - len(P.parts), sum(R.open) == 1
        up = (LOOSE[0] if set(R.sigma) - set(P.sigma) else LOOSE[1]) if lone else JOIN[0]
        return g - up * (len(R.parts) - 1), g - e - up * (len(R.parts) - 1) + (LOOSE[2] if lone else JOIN[1]) * less
    for k, r in enumerate(csv.DictReader(open(at('rdb19/all_rxn_water_forward_noresonance.csv')))):
        if k % parts == part:
            try:
                R, P = both(*r['rxn_smi'].split('>>'), 2); add('R19', 'L' + r['rxn_idx'], R, P, *joined(R, P, float(r['DeltaG_ET_gas_molar_kcal_mol']), float(r['DeltaG_EP_gas_molar_kcal_mol'])))
            except Exception as e:
                print('R19', k, 'left out:', type(e).__name__, e)
    for name, path, g, e in (('DA', 'da/dataset_xtb_final.csv', 'DG_act', 'DrG'), ('DAX', 'da/da_dataset_xtb.csv', 'G(TS)_xtb', 'DrG_xtb')):
        for k, r in enumerate(csv.DictReader(open(at(path)))):
            if k % parts == part:
                try:
                    R, P = both(*r['smiles'].split('>>')); add(name, name[2:] + r['R'], R, P, *joined(R, P, float(r[g]), float(r[e])))
                except Exception as e:
                    print(name, k, 'left out:', type(e).__name__, e)
    shape = {}
    with open(at('boryl/Data/TS/Borane_all.xyz')) as f:
        while True:
            first = f.readline()
            if not first.strip():
                break
            name = f.readline().strip(); shape[name] = [f.readline().split() for _ in range(int(first))]
    for k, r in enumerate(csv.DictReader(open(at('boryl/Data/TS/Borane_all.csv')))):
        if k % parts == part:
            try:
                R, P = both(*r['AAM'].split('>>'), 2); q = shape.get(r['AAM']); add('XAT', 'X%d' % k, R, P, *joined(R, P, float(r['deltaGa(kcal/mol)']) - MOLAR, float(r['deltaG(kcal/mol)'])), ts=q and ([x.NUMBER[w[0]] for w in q], [[float(v) for v in w[1:4]] for w in q]))
            except Exception as e:
                print('XAT', k, 'left out:', type(e).__name__, e)
    with open(os.path.join(where, 'part_%d.pkl' % part), 'wb') as f:
        pickle.dump(out, f)
    print(part, len(out))


def g4_energies(folder):
    """Elements, coordinates and energies of atomization (0 K). The files are pickles, of which only arrays of numbers are accepted."""
    from numpy.core import multiarray as q

    class Numbers(pickle.Unpickler):
        def find_class(self, module, name):
            if (module.replace('._core', '.core'), name) not in (('numpy.core.multiarray', '_reconstruct'), ('numpy.core.multiarray', 'scalar'), ('numpy', 'ndarray'), ('numpy', 'dtype')):
                raise pickle.UnpicklingError('not allowed: %s %s' % (module, name))
            return getattr(np if module == 'numpy' else q, name)
    for name in ('nuclear_charges', 'xyz_coordinates', 'total_atomization_energy'):
        with open(os.path.join(folder, 'all_%s.npy' % name), 'rb') as f:
            np.lib.format.read_array_header_1_0(f) if np.lib.format.read_magic(f) == (1, 0) else np.lib.format.read_array_header_2_0(f); yield Numbers(f).load()


def molecules(folder, where, part=0, parts=1):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog('rdApp.*'); part, parts, out, lost = int(part), int(parts), [], {}; at = lambda *name: os.path.join(folder, *name)

    def drawn(smiles):
        m = Chem.AddHs(Chem.MolFromSmiles(smiles)); el = [a.GetSymbol() for a in m.GetAtoms()]
        if Chem.GetFormalCharge(m) or set(el) - set(x.READS):
            raise ValueError('a charge or an element that is not read')
        return el, [x.pair(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]

    def add(name, m, energy):
        atoms, bonds, ends = x.in_numbers(x.change_between(m, m))
        out.append(dict(set=name, v=energy, node=atoms[:, RN].astype(np.int8), edge=bonds[:, RE].astype(np.int8), e=ends.astype(np.int16), known=int(x.Graph(m.el, m.sigma).hashes([()])[0])))

    def each(name, rows, make):
        for k, r in rows:
            try:
                make(r)
            except Exception as e:
                lost[name, type(e).__name__] = lost.get((name, type(e).__name__), 0) + 1
    Z, X, E = g4_energies(at('g4/x/GDB_9_G4MP2'))
    each('G4', ((k, k) for k in range(part, len(Z), parts)), lambda k: add('G4', x.Mol([x.ELEMENTS[int(z)] for z in Z[k]], np.array(X[k], float), charge=0), -float(E[k])))

    def table(name, limit):
        def make(r):
            el, bonds = drawn(r['smiles'])
            if sum(e != 'H' for e in el) <= limit:
                add(name, x.Mol(el, None, bonds, 0, 1 + sum(x.NUMBER[e] for e in el) % 2), float(r['formation_energy']))
        return make
    lines = lambda files: ((k, r) for k, r in enumerate(r for f in files for r in csv.DictReader(open(f))) if k % parts == part)
    each('M06', lines(sorted(glob.glob(at('mol/paton_formation_*.csv')))), table('M06', 99)); each('QMUGS', lines(sorted(glob.glob(at('mol/qmugs1_*.csv')))), table('QMUGS', 24))
    import gzip
    pairs, seen = [], set()
    with gzip.open(at('bde2/bde-db2.csv.gz'), 'rt') as f:
        for r in csv.DictReader(f):
            q = r['molecule'], min(r['fragment1'], r['fragment2']), max(r['fragment1'], r['fragment2'])
            if re.search('Cl|Br|I|F|S|P', q[0]) and q not in seen and (r['bond_type'] != 'C-H' or remainder(' '.join(q), 4) == 0):
                seen.add(q); pairs.append(r)

    def split(r):
        el, bonds = drawn(r['molecule']); m = Chem.AddHs(Chem.MolFromSmiles(r['molecule'])); b = m.GetBondWithIdx(int(r['bond_index'])); cut = x.pair(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        R, P = x.Mol(el, None, bonds, 0), x.Mol(el, None, [q for q in bonds if q != cut], 0, 3)
        for part_ in P.parts:                                   # two ions for the program, here two radicals
            ids = sorted(part_); new = {a: k for k, a in enumerate(ids)}; u = x.Mol([el[a] for a in ids], None, [(new[i], new[j]) for i, j in P.sigma if i in new and j in new], 0, 2)
            for a, k in new.items():
                P.q[a], P.open[a] = u.q[k], u.open[k]
            for (i, j), o in u.order.items():
                P.order[x.pair(ids[i], ids[j])] = o
        if len(P.parts) != 2 or any(R.open) or sum(P.open) != 2:
            raise ValueError('not two radicals')
        atoms, bonds, ends = x.in_numbers(x.change_between(R, P)); out.append(dict(set='BDE', v=float(r['bde']), node=atoms.astype(np.int8), edge=bonds.astype(np.int8), e=ends.astype(np.int16), known=int(x.Graph(R.el, R.sigma).hashes([()])[0]),
                   id='%s %s' % (r['molecule'], r['bond_index']), n=hashlib.sha1(r['molecule'].encode()).hexdigest()[:10]))
    each('BDE', enumerate(pairs[part::parts]), split)
    with open(os.path.join(where, 'mols_%d.pkl' % part), 'wb') as f:
        pickle.dump(out, f)
    print(part, len(out), lost)


def xyz_files(path, want):
    with tarfile.open(path) as tar:
        for m in tar:
            k = os.path.basename(m.name).replace('-TSopt.xyz', '')
            if k in want:
                L = tar.extractfile(m).read().decode().split('\n')
                yield k, [l.split() for l in L[2:2 + int(L[0])]]


def centre(r):
    """The changing bonds: broken or made, elements, length in the transition state as a multiple of the sum of the radii."""
    el = [x.READS[k] if k < len(x.READS) else 'X' for k in r['node'][:, 0]]
    return sorted((bool(b[0]), tuple(sorted((el[i], el[j]))), float(np.linalg.norm(r['ts'][i] - r['ts'][j]) / (x.RADII.get(el[i], 1.5) + x.RADII.get(el[j], 1.5)))) for (i, j), b in zip(r['e'].tolist(), r['edge']) if (b[0] > 0) != (b[1] > 0))


def not_its_own(r):
    """Whether all changing bonds of the transition state look as in the reactant, or all as in the product: then it belongs to another reaction."""
    c = [(b, v) for b, _, v in centre(r)]
    return bool(c) and not any(np.isnan(v) for _, v in c) and any(all(v < 1.15 if b == side else v > 1.45 for b, v in c) for side in (True, False))


def join(where):
    rows = []
    for p in glob.glob(os.path.join(where, 'part_*.pkl')):                # made by `graphs`, nobody else
        with open(p, 'rb') as f:
            rows += pickle.load(f)
    rows.sort(key=lambda r: (r['set'], r['id'])); wrong = [not_its_own(r) for r in rows]; main, own, small = {}, {}, {}
    for k, r in enumerate(rows):
        n = int(r['n'], 16)
        if r['set'] in ('RGD1', 'Reaction-QM'):
            main[r['n']] = TEST if n % 10 == 0 else VALID if n % 20 == 1 else TRAIN
            if r['set'] == 'RGD1':
                own[r['id']] = k

    def by_ten(number):
        n = int(number, 16); return TEST if n % 10 == 0 else VALID if n % 20 == 1 else TRAIN

    def place(r, bad):
        """Where a reaction goes: training, validation, test, outside; or left out of the learning."""
        if r['set'] in ('R19', 'DA', 'DAX', 'XAT'):             # a reaction that another collection has too goes where it is there
            k = remainder(r['pair'], 10)
            return main.get(r['n'], small.get(r['n'], by_ten(r['n']) if r['set'] in ('R19', 'XAT') else TEST if k % 5 == 0 else VALID if k == 1 else TRAIN))
        if r['set'] == 'RDB7':
            n = int(r['n'], 16); return main.get(r['n'], TEST if n % 10 == 0 else VALID if n % 20 == 1 else TRAIN)
        if r['set'] == 'RAD':
            k = remainder(r['n'], 10); return TEST if k < 2 else VALID if k == 2 else TRAIN
        if r['set'] == 'CYC':                                   # the two ways to add stay together
            k = remainder(r['pair'], 10); s = TEST if k % 5 == 0 else VALID if k == 1 else TRAIN
            return main.get(r['n'], s)
        if r['set'] == 'AR':                                    # only with the transition state of the reaction it was made from: two thirds found another one
            p = own.get(r['parent'], own.get('_'.join(r['parent'].split('_')[:3]))); k = remainder(r['parent'], 20)
            a, b = centre(r), centre(rows[p]) if p is not None else []
            same = bool(b) and not bad and not wrong[p] and [v[:2] for v in a] == [v[:2] for v in b] and np.mean([abs(u[2] - v[2]) for u, v in zip(a, b)]) < .08
            s = main.get(r['n'], main[rows[p]['n']] if p is not None else TEST if k % 10 == 0 else VALID if k == 1 else TRAIN)
            return s if same else OTHER_TS
        return NOT_ITS_TS if bad and main[r['n']] == TRAIN else main[r['n']]
    split = [None if r['set'] in ('R19', 'DA', 'DAX', 'XAT') else place(r, w) for r, w in zip(rows, wrong)]
    for r, s in zip(rows, split):
        if s is not None and s < 3 and r['set'] in ('RDB7', 'CYC', 'RAD', 'AR'):
            small[r['n']] = min(s, small.get(r['n'], s))
    split = np.array([place(r, w) if s is None else s for r, w, s in zip(rows, wrong, split)])
    known = {k for r, s in zip(rows, split) if s < 2 for k in r['known']}; kept = {k for r, s in zip(rows, split) if s in (VALID, TEST) for k in r['known']}
    single, hard = [], [s == TEST and not any(k in known for k in r['known']) for r, s in zip(rows, split)]
    for p in glob.glob(os.path.join(where, 'mols_*.pkl')):                # made by `molecules`; what occurs in a validation or test reaction is left out
        with open(p, 'rb') as f:
            single += [r for r in pickle.load(f) if r['known'] not in kept]
    more = [r for r in single if r['set'] == 'BDE']; single = [r for r in single if r['set'] != 'BDE']; split = list(split) + [VALID if int(r['n'], 16) % 50 == 0 else TRAIN for r in more]; hard += [False] * len(more)
    rows += [dict(r, f=r['v'], b=0., ts=np.full((len(r['node']), 3), np.nan, np.float32)) for r in more]; split = np.array(split)
    if single:
        np.savez(os.path.join(where, 'molecules.npz'), atoms=np.array([len(r['node']) for r in single]), bonds=np.array([len(r['edge']) for r in single]), valid=np.array([r['known'] % 50 == 0 for r in single]), **{k: np.array([r[k] for r in single]) for k in ('set', 'v')}, **{k: np.concatenate([r[k] for r in single]) for k in ('node', 'edge', 'e')})
        print('molecules:', dict(zip(*(v.tolist() for v in np.unique([r['set'] for r in single], return_counts=True)))))
    np.savez(os.path.join(where, 'graphs.npz'), split=split, hard=np.array(hard),                          # no molecule was seen
             level=np.array([LEVELS[r['set']] for r in rows]), atoms=np.array([len(r['node']) for r in rows]), bonds=np.array([len(r['edge']) for r in rows]),
             **{k: np.array([r[k] for r in rows]) for k in ('set', 'id', 'f', 'b')}, **{k: np.concatenate([r[k] for r in rows]) for k in ('node', 'edge', 'e', 'ts')})
    for name in sorted({r['set'] for r in rows}):
        print('%-12s training, validation, test: %s' % (name, np.bincount([s for r, s in zip(rows, split) if r['set'] == name], minlength=10)[:3]))


def load(where):
    D = dict(np.load(os.path.join(where, 'graphs.npz')))
    D['fa'], D['fe'] = (np.concatenate([[0], np.cumsum(D[k])]) for k in ('atoms', 'bonds'))
    e = D['e'] + np.repeat(D['fa'][:-1], D['bonds'])[:, None]; r = np.array([x.RADII[q] for q in x.READS] + [1.5])[D['node'][:, 0]]
    D['ratio'] = np.linalg.norm(D['ts'][e[:, 0]] - D['ts'][e[:, 1]], axis=1) / r[e].sum(1)          # the bonds of the transition state
    D['ratio'][np.repeat(np.isin(D['split'], (NOT_ITS_TS,)), D['bonds'])] = np.nan
    return D


def test(where, path, part=0, parts=1):
    """Both directions as in `learned` of the program; no reaction is left out."""
    D, part, parts = load(where), int(part), int(parts); x.NETWORK[:] = []; x.HERE = os.path.dirname(os.path.abspath(path)); assert os.path.basename(path) == 'findmechanism_network.npz' and x.network()
    rows = np.flatnonzero((D['split'] == VALID) | (D['split'] == TEST))[part::parts]
    got = np.array([x.both_ways(*(D[k][D[q][i]:D[q][i + 1]].astype(int) for k, q in (('node', 'fa'), ('edge', 'fe'), ('e', 'fe'))), D['level'][i])[:3] for i in rows])
    np.savez(os.path.join(where, 'test_%d.npz' % part), rows=rows, got=got); S = [np.load(p) for p in glob.glob(os.path.join(where, 'test_*.npz'))]
    rows, got = np.concatenate([s['rows'] for s in S]), np.concatenate([s['got'] for s in S]); split, hard = D['split'][rows], D['hard'][rows]; e, h = np.abs(got[:, 0] - D['f'][rows]), np.abs(got[:, 1] - D['f'][rows] + D['b'][rows])
    sets, both = D['set'][rows], np.isin(D['set'][rows], ('RGD1', 'Reaction-QM'))
    for name, g in [(n + ', ' + w, q & m) for n, q in [(q, sets == q) for q in np.unique(D['set'])] + [('RGD1 and Reaction-QM', both)] for w, m in (('validation', split == VALID), ('test', split == TEST), ('test, no molecule seen', (split == TEST) & hard))]:
        if g.any():
            print('%-46s %6d reactions, mean and median error, kcal/mol: barrier %5.2f %5.2f, energy %5.2f %5.2f' % (name, g.sum(), e[g].mean(), np.median(e[g]), h[g].mean(), np.median(h[g])))


def write(where, *seeds):
    import torch
    out = {'n': len(seeds)}
    for k, seed in enumerate(seeds):
        c = torch.load(os.path.join(where, 'network_%s.pt' % seed), map_location='cpu', weights_only=True); out['%d/opt' % k] = np.array([c['opt'][w] for w in ('d', 'layers', 'du', 'lu')])
        for name, v in c['net'].items():
            v = v.numpy()
            if name.endswith('first'):
                continue
            if v.ndim == 2:                                     # whole numbers from -127 to 127 and one scale for every row
                s = np.abs(v).max(1, keepdims=True) / 127 + 1e-12
                out['%d/%s' % (k, name)], out['%d/%s*' % (k, name)] = np.rint(v / s).astype(np.int8), s.astype(np.float32)
            else:
                out['%d/%s' % (k, name)] = v.astype(np.float32)
    np.savez_compressed(os.path.join(where, 'findmechanism_network.npz'), **out)


def learn(where, seed, *words):
    """Everything that needs PyTorch."""
    import torch, torch.nn as nn, torch.nn.functional as F
    seed = int(seed)

    class Words(nn.Module):
        """One vector for several whole numbers: the sum of a row for each."""
        def __init__(self, sizes, d):
            super().__init__(); self.register_buffer('first', torch.tensor(np.cumsum([0] + sizes[:-1]))); self.w = nn.Embedding(sum(sizes), d); nn.init.normal_(self.w.weight, std=.5)
        def forward(self, k): return self.w(k + self.first).sum(1)

    class Graphs(nn.Module):
        def __init__(self, node, edge, d, layers, drop=0., mean=True):                       # `mean`: an atom also hears of the mean of all atoms
            super().__init__(); self.start, self.drop, self.mean = Words(node, d), drop, mean
            self.edge = nn.ModuleList(Words(edge, d) for _ in range(layers)); self.norm = nn.ModuleList(nn.LayerNorm(d) for _ in range(layers)); self.last = nn.LayerNorm(d)
            self.send = nn.ModuleList(nn.Linear(d, d, bias=False) for _ in range(layers)); self.a = nn.ModuleList(nn.Linear((2 + mean) * d, 2 * d) for _ in range(layers)); self.b = nn.ModuleList(nn.Linear(2 * d, d) for _ in range(layers))
        def forward(self, node, edge, i, j, of, count, keep=None):
            h = self.start(node)
            for e, norm, send, a, b in zip(self.edge, self.norm, self.send, self.a, self.b):
                v = norm(h); m, w = send(v), e(edge)
                if keep is not None: w = w * keep[:, None]
                s = torch.zeros_like(h).index_add_(0, torch.cat([i, j]), (torch.cat([m[j], m[i]]) * torch.cat([w, w])).float())
                g = [(torch.zeros(len(count), v.shape[1], device=v.device).index_add_(0, of, v.float()) / count[:, None])[of]] if self.mean else []
                h = h + F.dropout(b(F.silu(a(torch.cat([v, s / 2.] + g, 1)))), self.drop, self.training)
            return self.last(h)

    class Net(nn.Module):
        def __init__(self, d=192, layers=6, du=192, lu=4, drop=0.):
            super().__init__()
            self.mol, self.rxn = Graphs([ATOM[k] for k in RN], [BOND[k] for k in RE], du, lu, drop, False), Graphs(ATOM, BOND, d, layers, drop)
            self.own = nn.Sequential(nn.Linear(du, du), nn.SiLU(), nn.Linear(du, 1)); self.gain = nn.Linear(4, d)
            self.level, self.kind = nn.Linear(du, COUNT - 1), nn.Embedding(COUNT, d)              # from level 0 to the others: of the energy, of the barrier
            self.out = nn.Sequential(nn.Linear(3 * d, d), nn.SiLU(), nn.Dropout(drop), nn.Linear(d, d), nn.SiLU(), nn.Linear(d, 2))
            self.ends = nn.Linear(d, 64); self.bond = Words(BOND, 64); self.long = nn.Sequential(nn.Linear(64, 64), nn.SiLU(), nn.Linear(64, 1))
            for w in (self.own[2].weight, self.own[2].bias, self.level.weight, self.level.bias, self.kind.weight): nn.init.zeros_(w)
        def energy(self, B):
            total, better = 0., F.one_hot(B['level'], COUNT)[B['of']][:, 1:].float()
            for sign, n, e in ((-1, RN, RE), (1, PN, PE)):
                on = (B['edge'][:, e[0]] > 0).float(); h = self.mol(B['node'][:, n], B['edge'][:, e], B['i'], B['j'], B['of'], B['count'], on)
                total = total + sign * torch.zeros(len(B['count']), device=h.device).index_add_(0, B['of'], self.own(h)[:, 0].float() + (better * self.level(h).float()).sum(1))
            return total * WIDTH
        def single(self, B):
            h = self.mol(B['node'], B['edge'], B['i'], B['j'], B['of'], B['count'], torch.ones(len(B['edge']), device=B['node'].device)); better = F.one_hot(B['level'], COUNT)[B['of']][:, 1:].float()
            return WIDTH * torch.zeros(len(B['count']), device=h.device).index_add_(0, B['of'], self.own(h)[:, 0].float() + (better * self.level(h).float()).sum(1))
        def forward(self, B):
            gain = self.energy(B); h = self.rxn(B['node'], B['edge'], B['i'], B['j'], B['of'], B['count']); h = h.float(); zero = torch.zeros(len(B['count']), h.shape[1], device=h.device)
            core = (B['node'][:, 11] == 0).float()[:, None]; g = gain / 50
            v = torch.cat([zero.index_add(0, B['of'], h * core) / 4, zero.index_add(0, B['of'], h) / B['count'][:, None], self.gain(torch.stack([g, g.abs(), g * g, torch.ones_like(g)], 1)) + self.kind(B['level'])], 1)
            s, width = self.out(v).float().T; e = self.ends(h)
            self.length = 1.3 + self.long(e[B['i']] + e[B['j']] + self.bond(B['edge'])).float()[:, 0]                # of every bond in the transition state
            return gain, MEAN + WIDTH * s, width                # energy of the reaction, mean of the barriers of both directions, log of the error to expect

    class Batches:
        def __init__(self, D, dev):
            t = lambda v, ty=torch.long: torch.tensor(v, dtype=ty, device=dev)
            self.node, self.edge, self.e, self.fa, self.fe, self.dev = t(D['node'].astype(int), torch.int16), t(D['edge'].astype(int), torch.int16), t(D['e'].astype(int), torch.int16), t(D['fa']), t(D['fe']), dev
            self.f, self.b = t(D['f'], torch.float), t(D['b'], torch.float); self.ratio, self.level = t(D['ratio'], torch.float), t(D['level'])
            self.only = t(np.isin(D['set'], ('BDE',)), torch.bool)          # an energy without a barrier
        def spread(self, first, k):
            n = first[k + 1] - first[k]; of = torch.repeat_interleave(torch.arange(len(k), device=self.dev), n); start = torch.cumsum(n, 0) - n
            return of, torch.arange(len(of), device=self.dev) - start[of] + first[k][of], start, n
        def take(self, k, turn):
            """`turn`: these reactions are read backward."""
            of, at, start, n = self.spread(self.fa, k); oe, ae, _, _ = self.spread(self.fe, k)
            node, edge, e = self.node[at].long(), self.edge[ae].long(), self.e[ae].long() + start[oe][:, None]
            node, edge = torch.where(turn[of][:, None], node[:, SWAPN], node), torch.where(turn[oe][:, None], edge[:, SWAPE], edge)
            return dict(node=node, edge=edge, i=e[:, 0], j=e[:, 1], of=of, count=n.float(), ratio=self.ratio[ae], level=self.level[k])

    class Singles(Batches):
        """Molecules: their energy less the best sum of one number for every element, which has no meaning in a reaction."""
        def __init__(self, path, dev):
            D = dict(np.load(path)); t = lambda v, ty=torch.long: torch.tensor(v, dtype=ty, device=dev); D['fa'], D['fe'] = (np.concatenate([[0], np.cumsum(D[k])]) for k in ('atoms', 'bonds')); v = D['v'].copy()
            count = np.zeros((len(v), 13)); np.add.at(count, (np.repeat(np.arange(len(v)), D['atoms']), D['node'][:, 0]), 1)
            for q in MOLECULES:
                m = (D['set'] == q); a = np.linalg.lstsq(count[m & ~D['valid']], v[m & ~D['valid']], rcond=None)[0]; v[m] -= count[m] @ a; print(q, m.sum(), 'molecules, spread of the rest %.1f kcal/mol' % v[m].std())
            self.node, self.edge, self.e, self.fa, self.fe, self.dev = t(D['node'].astype(int), torch.int16), t(D['edge'].astype(int), torch.int16), t(D['e'].astype(int), torch.int16), t(D['fa']), t(D['fe']), dev
            self.v, self.level, self.set, self.valid = t(v, torch.float), t(np.array([MOLECULES[q] for q in D['set']])), D['set'], D['valid']; self.count = t(count, torch.float)
        def take(self, k):
            of, at, start, n = self.spread(self.fa, k); oe, ae, _, _ = self.spread(self.fe, k); e = self.e[ae].long() + start[oe][:, None]
            return dict(node=self.node[at].long(), edge=self.edge[ae].long(), i=e[:, 0], j=e[:, 1], of=of, count=n.float(), level=self.level[k])

    @torch.no_grad()
    def predict(net, data, k, size=2048):
        net.eval(); out = []
        for c in torch.split(k, size):
            no = torch.zeros(len(c), dtype=torch.bool, device=c.device); (g, s, w), (g2, s2, w2) = (net(data.take(c, t)) for t in (no, ~no))
            g, s = (g - g2) / 2, (s + s2) / 2; out.append(torch.stack([s + g / 2, s - g / 2, (w + w2) / 2], 1))
        return torch.cat(out)

    opt = dict(d=192, layers=6, du=192, lu=4, drop=0., lr=1e-3, size=512, epochs=25, decay=1e-2, hours=3., many=3, each=512, weight=1.)
    opt.update({a: type(opt[a])(float(b)) for a, b in (w.split('=') for w in words)})
    torch.manual_seed(seed); dev = 'cuda'; D = load(where); data = Batches(D, dev)
    few = np.isin(D['set'], ('AR', 'CYC', 'RAD', 'RDB7', 'R19', 'DA')); pick = lambda m: torch.tensor(np.flatnonzero(m), device=dev)            # the small collections are read `many` times as often
    train = torch.cat([pick(D['split'] == TRAIN)] + [pick((D['split'] == TRAIN) & few)] * (opt['many'] - 1)); V = {q: pick((D['split'] == VALID) & (D['set'] == q)) for q in LEVELS if q in set(D['set'])}
    path = os.path.join(where, 'molecules.npz'); M = Singles(path, dev) if os.path.exists(path) and opt['each'] else None
    if M: MT, MV = pick(~M.valid), {q: pick(M.valid & (M.set == q)) for q in MOLECULES}; shift = nn.Parameter(torch.zeros(COUNT, 13, device=dev))          # the numbers of the elements may still move
    net = Net(opt['d'], opt['layers'], opt['du'], opt['lu'], opt['drop']).to(dev); ema = Net(opt['d'], opt['layers'], opt['du'], opt['lu'], opt['drop']).to(dev); ema.load_state_dict(net.state_dict())
    o = torch.optim.AdamW(list(net.parameters()) + ([shift] if M else []), lr=opt['lr'], weight_decay=opt['decay']); steps = opt['epochs'] * (len(train) // opt['size']); print(seed, opt, sum(p.numel() for p in net.parameters()), 'numbers', len(train), flush=True)
    t0, done = time.time(), 0
    for epoch in range(opt['epochs']):
        net.train(); order = train[torch.randperm(len(train), device=dev)]; total = torch.zeros(3, device=dev)
        for k in order[:len(order) // opt['size'] * opt['size']].view(-1, opt['size']):
            for q in o.param_groups: q['lr'] = opt['lr'] * min(1, (done + 1) / 2000) * (.5 * (1 + np.cos(np.pi * done / steps)) + 1e-3)
            turn = torch.rand(len(k), device=dev) < .5; f, b = torch.where(turn, data.b[k], data.f[k]), torch.where(turn, data.f[k], data.b[k])
            B = data.take(k, turn)
            with torch.autocast('cuda', torch.bfloat16): g, s, w = net(B)
            L = lambda e: F.huber_loss(e, torch.zeros_like(e), delta=3., reduction='none') / 3.
            err = (s + g / 2 - f).abs() + (s - g / 2 - b).abs(); wide = w.clamp(-2, 5); ok = ~torch.isnan(B['ratio']); moves = (B['edge'][:, 0] > 0) != (B['edge'][:, 1] > 0)
            long = (F.smooth_l1_loss(net.length, torch.nan_to_num(B['ratio']), beta=.05, reduction='none') * ok * (1 + 4 * moves)).sum() / ok.sum().clamp(min=1)
            on = ~data.only[k]; part = lambda v: (v * on).sum() / on.sum()
            loss = part(L(s + g / 2 - f) + L(s - g / 2 - b)) + L(g - f + b).mean() + .1 * part(err.detach() / 2 / wide.exp() + wide) + 3 * long
            if M:
                c = MT[torch.randint(len(MT), (opt['each'],), device=dev)]
                with torch.autocast('cuda', torch.bfloat16): v = net.single(M.take(c))
                loss = loss + opt['weight'] * L(v + (shift[M.level[c]] * M.count[c]).sum(1) * 10 - M.v[c]).mean()
            o.zero_grad(); loss.backward(); nn.utils.clip_grad_norm_(net.parameters(), 5.); o.step(); done += 1; total += torch.stack([part((s + g / 2 - f).abs()), (g - f + b).abs().mean(), long]).detach()
            r = min(.999, done / (done + 10))
            with torch.no_grad():
                for p, q in zip(ema.parameters(), net.parameters()): p.lerp_(q, 1 - r)
        m, text = total / (len(order) // opt['size']), []
        for q, k in V.items():
            p = predict(ema, data, k); e = (p[:, :2] - torch.stack([data.f[k], data.b[k]], 1)).abs(); text.append('%s %.2f (median %.2f), energy %.2f' % (q, e.mean(), e.median(), (p[:, 0] - p[:, 1] - data.f[k] + data.b[k]).abs().mean()))
        if M:
            with torch.no_grad():
                for q, k in MV.items():
                    e = torch.cat([ema.single(M.take(c)) + (shift[M.level[c]] * M.count[c]).sum(1) * 10 - M.v[c] for c in torch.split(k, 2048)]).abs(); text.append('%s %.2f (median %.2f)' % (q, e.mean(), e.median()))
        print('epoch %d  training %.2f %.2f %.3f  validation: %s  %.0f s' % (epoch + 1, *m, '; '.join(text), time.time() - t0), flush=True)
        torch.save(dict(opt=opt, net=ema.state_dict(), epoch=epoch + 1), os.path.join(where, 'network_%d.pt' % seed))
        if time.time() - t0 > opt['hours'] * 3600: break


if __name__ == '__main__':
    word, more = (sys.argv + ['help'])[1], sys.argv[2:]
    jobs = dict(graphs=graphs, molecules=molecules, join=join, train=learn, write=write, test=test)
    print(__doc__) if word not in jobs else jobs[word](*more)
