"""The network that estimates energies and barriers, from the published collections to the file in the program.

    python3 network.py graphs FOLDER WHERE [PART PARTS]     every reaction of the list as whole numbers (FOLDER as for training.py; h5py)
    python3 network.py join WHERE                           one file, with the reactions kept aside marked
    python3 network.py train WHERE SEED [epochs=30 ...]     learns (PyTorch and a graphics card, about one hour)
    python3 network.py write WHERE SEED ...                 findmechanism_network.npz, 8-bit numbers
    python3 network.py test WHERE FILE.npz [PART PARTS]     the errors, calculated with numpy as the program does it

Training: reactions whose number n is not 0 mod 10 and not 1 mod 20. Validation (n = 1 mod 20) is for choices. The test set (n = 0 mod 10) is the one of training.py.
"""
import csv, glob, os, pickle, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.dirname(os.path.dirname(HERE))]
import findmechanism as x
import training as t

ATOM = [13, 7, 7, 4, 4, 7, 7, 7, 7, 5, 5, 7]            # how many values each number can have, see in_numbers in the program
BOND = [5, 5, 6, 6, 9]
SWAPN = [0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 11]; SWAPE = [1, 0, 3, 2, 4]          # the same reaction read backward
RN, PN, RE, PE = [0, 1, 3, 5, 7, 9], [0, 2, 4, 6, 8, 10], [0, 2], [1, 3]         # what one side alone knows
MEAN, WIDTH = 60., 25.


def graphs(folder, where, part=0, parts=1):
    """RGD1, Reaction-QM and (for the test only) RDB7."""
    import h5py, outside
    part, parts, rows, out = int(part), int(parts), {(r['set'], r['id']): r for r in t.read([t.RECORDS]) if r['use'] in ('test', 'training')}, []

    def add(name, key, R, P, f, b, h=np.nan):
        atoms, bonds, ends = x.in_numbers(x.change_between(R, P))
        known = [sorted(int(x.Graph([m.el[a] for a in p], [x.pair(p.index(i), p.index(j)) for i, j in m.sigma if i in p]).hashes([()])[0]) for p in map(sorted, m.parts)) for m in (R, P)]
        out.append(dict(set=name, id=key, n=t.reaction_number(R, P), f=f, b=b, h=h, node=atoms.astype(np.int8), edge=bonds.astype(np.int8), e=ends.astype(np.int16), known=known[0] + known[1]))
    store = h5py.File(os.path.join(folder, 'rgd1/RGD1_CHNO.h5'), 'r')
    for name, path, col in (('RGD1', 'rgd1/RGD1CHNO_AMsmiles.csv', 'reaction'), ('Reaction-QM', 'reactionqm/B3LYPD3_TZVP_reaction_info.csv', 'reaction_id')):
        for k, r in enumerate(csv.DictReader(open(os.path.join(folder, path)))):
            if k % parts != part or (name, r[col]) not in rows:
                continue
            row = rows[name, r[col]]
            if name == 'RGD1':
                g = store[r[col]]; el = [x.ELEMENTS[int(e)] for e in g['elements'][()]]
                R, P = (x.Mol(el, np.array(g[q]), charge=0) for q in ('RG', 'PG'))
            else:
                (ea, ba), (_, bb) = map(t.mapped, r['reaction_smiles'].split('>>'))
                order = sorted(ea); at = {n: i for i, n in enumerate(order)}; el = [ea[n] for n in order]
                R, P = (x.Mol(el, None, [(at[i], at[j]) for i, j in q], 0) for q in (ba, bb))
            add(name, r[col], R, P, float(row['forward']), float(row['backward']))
    for k, r in enumerate(csv.DictReader(open(os.path.join(folder, 'rdb7/ccsdtf12_dz.csv')))):
        if k % parts == part:
            try:
                add('RDB7', r['idx'], *outside.graphs(r['rsmi'], r['psmi']), float(r['dE0']), np.nan, float(r['dHrxn298']))
            except Exception as e:
                print('RDB7', r['idx'], 'left out:', type(e).__name__)
    with open(os.path.join(where, 'part_%d.pkl' % part), 'wb') as f:
        pickle.dump(out, f)
    print(part, len(out))


def join(where):
    rows = []
    for p in glob.glob(os.path.join(where, 'part_*.pkl')):                # made by `graphs`, nobody else
        with open(p, 'rb') as f:
            rows += pickle.load(f)
    rows.sort(key=lambda r: (r['set'], r['id'])); n = np.array([int(r['n'], 16) for r in rows]); out = np.array([r['set'] == 'RDB7' for r in rows])
    split = np.where(out, 3, np.where(n % 10 == 0, 2, np.where(n % 20 == 1, 1, 0)))            # 0 training, 1 validation, 2 test, 3 RDB7
    known, numbers = {k for r, s in zip(rows, split) if s < 2 for k in r['known']}, {r['n'] for r, s in zip(rows, split) if s < 3}
    np.savez(os.path.join(where, 'graphs.npz'), split=split, hard=np.array([s >= 2 and not any(k in known for k in r['known']) for r, s in zip(rows, split)]),          # no molecule was seen
             seen=np.array([s == 3 and r['n'] in numbers for r, s in zip(rows, split)]), atoms=np.array([len(r['node']) for r in rows]), bonds=np.array([len(r['edge']) for r in rows]),
             **{k: np.array([r[k] for r in rows]) for k in ('set', 'id', 'f', 'b', 'h')}, **{k: np.concatenate([r[k] for r in rows]) for k in ('node', 'edge', 'e')})
    print(len(rows), 'training, validation, test, RDB7:', np.bincount(split, minlength=4))


def load(where):
    D = dict(np.load(os.path.join(where, 'graphs.npz')))
    D['fa'], D['fe'] = (np.concatenate([[0], np.cumsum(D[k])]) for k in ('atoms', 'bonds'))
    return D


def test(where, path, part=0, parts=1):
    """Both directions as in `learned` of the program; no reaction is left out."""
    D, part, parts = load(where), int(part), int(parts); x.NETWORK[:] = []; x.HERE = os.path.dirname(os.path.abspath(path)); assert os.path.basename(path) == 'findmechanism_network.npz' and x.network()
    rows = np.flatnonzero((D['split'] > 0) & ~D['seen'])[part::parts]
    got = np.array([x.both_ways(*(D[k][D[q][i]:D[q][i + 1]].astype(int) for k, q in (('node', 'fa'), ('edge', 'fe'), ('e', 'fe')))) for i in rows])
    np.savez(os.path.join(where, 'test_%d.npz' % part), rows=rows, got=got); S = [np.load(p) for p in glob.glob(os.path.join(where, 'test_*.npz'))]
    rows, got = np.concatenate([s['rows'] for s in S]), np.concatenate([s['got'] for s in S]); split, hard = D['split'][rows], D['hard'][rows]; e = np.abs(got[:, 0] - D['f'][rows])
    for name, g in (('validation', split == 1), ('test', split == 2), ('test, no molecule seen', (split == 2) & hard), ('RDB7', split == 3)):
        if g.any():
            print('%-24s %6d reactions, barrier: mean error %.2f, median %.2f kcal/mol' % (name, g.sum(), e[g].mean(), np.median(e[g])))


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
        def __init__(self, node, edge, d, layers, drop=0.):
            super().__init__(); self.start, self.drop = Words(node, d), drop
            self.edge = nn.ModuleList(Words(edge, d) for _ in range(layers)); self.norm = nn.ModuleList(nn.LayerNorm(d) for _ in range(layers)); self.last = nn.LayerNorm(d)
            self.send = nn.ModuleList(nn.Linear(d, d, bias=False) for _ in range(layers)); self.a = nn.ModuleList(nn.Linear(3 * d, 2 * d) for _ in range(layers)); self.b = nn.ModuleList(nn.Linear(2 * d, d) for _ in range(layers))
        def forward(self, node, edge, i, j, of, count, keep=None):
            h = self.start(node)
            for e, norm, send, a, b in zip(self.edge, self.norm, self.send, self.a, self.b):
                v = norm(h); m, w = send(v), e(edge)
                if keep is not None: w = w * keep[:, None]
                s = torch.zeros_like(h).index_add_(0, torch.cat([i, j]), (torch.cat([m[j], m[i]]) * torch.cat([w, w])).float())
                g = torch.zeros(len(count), v.shape[1], device=v.device).index_add_(0, of, v.float()) / count[:, None]
                h = h + F.dropout(b(F.silu(a(torch.cat([v, s / 2., g[of]], 1)))), self.drop, self.training)
            return self.last(h)

    class Net(nn.Module):
        def __init__(self, d=256, layers=6, du=192, lu=5, drop=0.):
            super().__init__()
            self.mol, self.rxn = Graphs([ATOM[k] for k in RN], [BOND[k] for k in RE], du, lu, drop), Graphs(ATOM, BOND, d, layers, drop)
            self.own = nn.Sequential(nn.Linear(du, du), nn.SiLU(), nn.Linear(du, 1)); self.gain = nn.Linear(4, d)
            self.out = nn.Sequential(nn.Linear(3 * d, d), nn.SiLU(), nn.Dropout(drop), nn.Linear(d, d), nn.SiLU(), nn.Linear(d, 2))
            nn.init.zeros_(self.own[2].weight); nn.init.zeros_(self.own[2].bias)
        def energy(self, B):
            total = 0.
            for sign, n, e in ((-1, RN, RE), (1, PN, PE)):
                on = (B['edge'][:, e[0]] > 0).float(); h = self.mol(B['node'][:, n], B['edge'][:, e], B['i'], B['j'], B['of'], B['count'], on)
                total = total + sign * torch.zeros(len(B['count']), device=h.device).index_add_(0, B['of'], self.own(h)[:, 0].float())
            return total * WIDTH
        def forward(self, B):
            gain = self.energy(B); h = self.rxn(B['node'], B['edge'], B['i'], B['j'], B['of'], B['count']); h = h.float(); zero = torch.zeros(len(B['count']), h.shape[1], device=h.device)
            core = (B['node'][:, 11] == 0).float()[:, None]; g = gain / 50
            v = torch.cat([zero.index_add(0, B['of'], h * core) / 4, zero.index_add(0, B['of'], h) / B['count'][:, None], self.gain(torch.stack([g, g.abs(), g * g, torch.ones_like(g)], 1))], 1)
            s, width = self.out(v).float().T
            return gain, MEAN + WIDTH * s, width                # energy of the reaction, mean of the barriers of both directions, log of the error to expect

    class Batches:
        def __init__(self, D, dev):
            t = lambda v, ty=torch.long: torch.tensor(v, dtype=ty, device=dev)
            self.node, self.edge, self.e, self.fa, self.fe, self.dev = t(D['node'].astype(int), torch.int16), t(D['edge'].astype(int), torch.int16), t(D['e'].astype(int), torch.int16), t(D['fa']), t(D['fe']), dev
            self.f, self.b = t(D['f'], torch.float), t(D['b'], torch.float)
        def spread(self, first, k):
            n = first[k + 1] - first[k]; of = torch.repeat_interleave(torch.arange(len(k), device=self.dev), n); start = torch.cumsum(n, 0) - n
            return of, torch.arange(len(of), device=self.dev) - start[of] + first[k][of], start, n
        def take(self, k, turn):
            """`turn`: these reactions are read backward."""
            of, at, start, n = self.spread(self.fa, k); oe, ae, _, _ = self.spread(self.fe, k)
            node, edge, e = self.node[at].long(), self.edge[ae].long(), self.e[ae].long() + start[oe][:, None]
            node, edge = torch.where(turn[of][:, None], node[:, SWAPN], node), torch.where(turn[oe][:, None], edge[:, SWAPE], edge)
            return dict(node=node, edge=edge, i=e[:, 0], j=e[:, 1], of=of, count=n.float())

    @torch.no_grad()
    def predict(net, data, k, size=2048):
        net.eval(); out = []
        for c in torch.split(k, size):
            no = torch.zeros(len(c), dtype=torch.bool, device=c.device); (g, s, w), (g2, s2, w2) = (net(data.take(c, t)) for t in (no, ~no))
            g, s = (g - g2) / 2, (s + s2) / 2; out.append(torch.stack([s + g / 2, s - g / 2, (w + w2) / 2], 1))
        return torch.cat(out)

    opt = dict(d=192, layers=6, du=128, lu=5, drop=0., lr=1e-3, size=512, epochs=30, decay=1e-2, hours=3.)
    opt.update({a: type(opt[a])(float(b)) for a, b in (w.split('=') for w in words)})
    torch.manual_seed(seed); dev = 'cuda'; D = load(where); data = Batches(D, dev); train, valid = (torch.tensor(np.flatnonzero(D['split'] == s), device=dev) for s in (0, 1))
    net = Net(opt['d'], opt['layers'], opt['du'], opt['lu'], opt['drop']).to(dev); ema = Net(opt['d'], opt['layers'], opt['du'], opt['lu'], opt['drop']).to(dev); ema.load_state_dict(net.state_dict())
    o = torch.optim.AdamW(net.parameters(), lr=opt['lr'], weight_decay=opt['decay']); steps = opt['epochs'] * (len(train) // opt['size']); print(seed, opt, sum(p.numel() for p in net.parameters()), 'numbers', len(train), flush=True)
    t0, done = time.time(), 0
    for epoch in range(opt['epochs']):
        net.train(); order = train[torch.randperm(len(train), device=dev)]; total = torch.zeros(2, device=dev)
        for k in order[:len(order) // opt['size'] * opt['size']].view(-1, opt['size']):
            for q in o.param_groups: q['lr'] = opt['lr'] * min(1, (done + 1) / 2000) * (.5 * (1 + np.cos(np.pi * done / steps)) + 1e-3)
            turn = torch.rand(len(k), device=dev) < .5; f, b = torch.where(turn, data.b[k], data.f[k]), torch.where(turn, data.f[k], data.b[k])
            with torch.autocast('cuda', torch.bfloat16): g, s, w = net(data.take(k, turn))
            L = lambda e: F.huber_loss(e, torch.zeros_like(e), delta=3., reduction='none') / 3.
            err = (s + g / 2 - f).abs() + (s - g / 2 - b).abs(); wide = w.clamp(-2, 5); loss = (L(s + g / 2 - f) + L(s - g / 2 - b) + L(g - f + b)).mean() + .1 * (err.detach() / 2 / wide.exp() + wide).mean()
            o.zero_grad(); loss.backward(); nn.utils.clip_grad_norm_(net.parameters(), 5.); o.step(); done += 1; total += torch.stack([(s + g / 2 - f).abs().mean(), (g - f + b).abs().mean()]).detach()
            r = min(.999, done / (done + 10))
            with torch.no_grad():
                for p, q in zip(ema.parameters(), net.parameters()): p.lerp_(q, 1 - r)
        p = predict(ema, data, valid); e = (p[:, :2] - torch.stack([data.f[valid], data.b[valid]], 1)).abs(); h = (p[:, 0] - p[:, 1] - data.f[valid] + data.b[valid]).abs(); m = total / (len(order) // opt['size'])
        print('epoch %d  training %.2f %.2f  validation barrier %.2f (median %.2f) energy %.2f (%.2f)  %.0f s' % (epoch + 1, m[0], m[1], e.mean(), e.median(), h.mean(), h.median(), time.time() - t0), flush=True)
        torch.save(dict(opt=opt, net=ema.state_dict(), epoch=epoch + 1), os.path.join(where, 'network_%d.pt' % seed))
        if time.time() - t0 > opt['hours'] * 3600: break


if __name__ == '__main__':
    word, more = (sys.argv + ['help'])[1], sys.argv[2:]
    jobs = dict(graphs=graphs, join=join, train=learn, write=write, test=test)
    print(__doc__) if word not in jobs else jobs[word](*more)
