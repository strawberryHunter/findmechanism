"""The network that estimates energies, barriers and the bonds of the transition state, from the published collections to the file in the program.

    python3 network.py graphs FOLDER WHERE [PART PARTS]     every reaction of the list as whole numbers (FOLDER as for training.py; h5py)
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
RGD1, Reaction-QM and AR hold energies as by B3LYP (level 0), the others better ones (level 1). The network learns both and the difference; the program shows level 1.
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
    with open(os.path.join(where, 'part_%d.pkl' % part), 'wb') as f:
        pickle.dump(out, f)
    print(part, len(out))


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
    rows.sort(key=lambda r: (r['set'], r['id'])); wrong = [not_its_own(r) for r in rows]; main, own = {}, {}
    for k, r in enumerate(rows):
        n = int(r['n'], 16)
        if r['set'] in ('RGD1', 'Reaction-QM'):
            main[r['n']] = TEST if n % 10 == 0 else VALID if n % 20 == 1 else TRAIN
            if r['set'] == 'RGD1':
                own[r['id']] = k

    def place(r, bad):
        """Where a reaction goes: training, validation, test, outside; or left out of the learning."""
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
    split = np.array([place(r, w) for r, w in zip(rows, wrong)])
    known = {k for r, s in zip(rows, split) if s < 2 for k in r['known']}
    np.savez(os.path.join(where, 'graphs.npz'), split=split, hard=np.array([s == TEST and not any(k in known for k in r['known']) for r, s in zip(rows, split)]),          # no molecule was seen
             level=np.array([int(r['set'] in ('RDB7', 'CYC', 'RAD')) for r in rows]), atoms=np.array([len(r['node']) for r in rows]), bonds=np.array([len(r['edge']) for r in rows]),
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
            self.level, self.kind = nn.Linear(du, 1), nn.Embedding(2, d)                        # from level 0 to level 1: of the energy, of the barrier
            self.out = nn.Sequential(nn.Linear(3 * d, d), nn.SiLU(), nn.Dropout(drop), nn.Linear(d, d), nn.SiLU(), nn.Linear(d, 2))
            self.ends = nn.Linear(d, 64); self.bond = Words(BOND, 64); self.long = nn.Sequential(nn.Linear(64, 64), nn.SiLU(), nn.Linear(64, 1))
            for w in (self.own[2].weight, self.own[2].bias, self.level.weight, self.level.bias, self.kind.weight): nn.init.zeros_(w)
        def energy(self, B):
            total, better = 0., B['level'][B['of']].float()
            for sign, n, e in ((-1, RN, RE), (1, PN, PE)):
                on = (B['edge'][:, e[0]] > 0).float(); h = self.mol(B['node'][:, n], B['edge'][:, e], B['i'], B['j'], B['of'], B['count'], on)
                total = total + sign * torch.zeros(len(B['count']), device=h.device).index_add_(0, B['of'], self.own(h)[:, 0].float() + better * self.level(h)[:, 0].float())
            return total * WIDTH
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
        def spread(self, first, k):
            n = first[k + 1] - first[k]; of = torch.repeat_interleave(torch.arange(len(k), device=self.dev), n); start = torch.cumsum(n, 0) - n
            return of, torch.arange(len(of), device=self.dev) - start[of] + first[k][of], start, n
        def take(self, k, turn):
            """`turn`: these reactions are read backward."""
            of, at, start, n = self.spread(self.fa, k); oe, ae, _, _ = self.spread(self.fe, k)
            node, edge, e = self.node[at].long(), self.edge[ae].long(), self.e[ae].long() + start[oe][:, None]
            node, edge = torch.where(turn[of][:, None], node[:, SWAPN], node), torch.where(turn[oe][:, None], edge[:, SWAPE], edge)
            return dict(node=node, edge=edge, i=e[:, 0], j=e[:, 1], of=of, count=n.float(), ratio=self.ratio[ae], level=self.level[k])

    @torch.no_grad()
    def predict(net, data, k, size=2048):
        net.eval(); out = []
        for c in torch.split(k, size):
            no = torch.zeros(len(c), dtype=torch.bool, device=c.device); (g, s, w), (g2, s2, w2) = (net(data.take(c, t)) for t in (no, ~no))
            g, s = (g - g2) / 2, (s + s2) / 2; out.append(torch.stack([s + g / 2, s - g / 2, (w + w2) / 2], 1))
        return torch.cat(out)

    opt = dict(d=192, layers=6, du=192, lu=4, drop=0., lr=1e-3, size=512, epochs=25, decay=1e-2, hours=3., many=3)
    opt.update({a: type(opt[a])(float(b)) for a, b in (w.split('=') for w in words)})
    torch.manual_seed(seed); dev = 'cuda'; D = load(where); data = Batches(D, dev)
    few = np.isin(D['set'], ('AR', 'CYC', 'RAD', 'RDB7')); pick = lambda m: torch.tensor(np.flatnonzero(m), device=dev)            # the small collections are read `many` times as often
    train = torch.cat([pick(D['split'] == TRAIN)] + [pick((D['split'] == TRAIN) & few)] * (opt['many'] - 1)); V = {q: pick((D['split'] == VALID) & (D['set'] == q)) for q in ('RGD1', 'Reaction-QM', 'AR', 'CYC', 'RAD', 'RDB7')}
    net = Net(opt['d'], opt['layers'], opt['du'], opt['lu'], opt['drop']).to(dev); ema = Net(opt['d'], opt['layers'], opt['du'], opt['lu'], opt['drop']).to(dev); ema.load_state_dict(net.state_dict())
    o = torch.optim.AdamW(net.parameters(), lr=opt['lr'], weight_decay=opt['decay']); steps = opt['epochs'] * (len(train) // opt['size']); print(seed, opt, sum(p.numel() for p in net.parameters()), 'numbers', len(train), flush=True)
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
            loss = (L(s + g / 2 - f) + L(s - g / 2 - b) + L(g - f + b)).mean() + .1 * (err.detach() / 2 / wide.exp() + wide).mean() + 3 * long
            o.zero_grad(); loss.backward(); nn.utils.clip_grad_norm_(net.parameters(), 5.); o.step(); done += 1; total += torch.stack([(s + g / 2 - f).abs().mean(), (g - f + b).abs().mean(), long]).detach()
            r = min(.999, done / (done + 10))
            with torch.no_grad():
                for p, q in zip(ema.parameters(), net.parameters()): p.lerp_(q, 1 - r)
        m, text = total / (len(order) // opt['size']), []
        for q, k in V.items():
            p = predict(ema, data, k); e = (p[:, :2] - torch.stack([data.f[k], data.b[k]], 1)).abs(); text.append('%s %.2f (median %.2f), energy %.2f' % (q, e.mean(), e.median(), (p[:, 0] - p[:, 1] - data.f[k] + data.b[k]).abs().mean()))
        print('epoch %d  training %.2f %.2f %.3f  validation: %s  %.0f s' % (epoch + 1, *m, '; '.join(text), time.time() - t0), flush=True)
        torch.save(dict(opt=opt, net=ema.state_dict(), epoch=epoch + 1), os.path.join(where, 'network_%d.pt' % seed))
        if time.time() - t0 > opt['hours'] * 3600: break


if __name__ == '__main__':
    word, more = (sys.argv + ['help'])[1], sys.argv[2:]
    jobs = dict(graphs=graphs, join=join, train=learn, write=write, test=test)
    print(__doc__) if word not in jobs else jobs[word](*more)
