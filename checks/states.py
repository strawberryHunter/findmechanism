#!/usr/bin/env python3
"""Runs reactions that were not learned through the whole program, from the SMILES to the last structure, and checks every state.

    states.py OUT.jsonl [PART PARTS [MOST]] [noqc]     one line of JSON for every reaction; PART of PARTS for many processors, at most MOST reactions
    IDS=file states.py OUT.jsonl ...                   only the reactions named in the file
    DATA=folder states.py OUT.jsonl ...                also starts GFN2-xTB from the published transition states (the provider's files in DATA/rgd1, DATA/reactionqm)

The program gets plain SMILES with the atoms in random order, so the numbering cannot help it. Checked without the program's own functions: the
electrons of every atom, bond lengths, atoms that are too close, handedness, and whether the variable rises. Then GFN2-xTB (tblite) optimises both ends
of every step and looks for a transition state from the model. Without tblite use `noqc`. summary.py counts the results.
"""
import sys, os, json, time, hashlib, signal, traceback, warnings
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.environ.get('DATA'); sys.path[:0] = [HERE, os.path.dirname(HERE), os.path.join(os.path.dirname(HERE),'findmechanism','data')]; warnings.filterwarnings('ignore')
import numpy as np, qc, findmechanism as x, training as t
from rdkit import Chem, RDLogger; RDLogger.DisableLog('rdApp.*')
PT = Chem.GetPeriodicTable()

class Late(Exception): pass
def late(*_): raise Late()
signal.signal(signal.SIGALRM, late)

def shuffled(smiles, seed):
    m = Chem.MolFromSmiles(smiles)
    if m is None: return None
    o = np.random.default_rng(seed).permutation(m.GetNumAtoms()).tolist()
    return Chem.MolToSmiles(Chem.RenumberAtoms(m, o), canonical=False)

def as_rdkit(m, xyz=None):
    """A state of the tool as RDKit molecule with nothing implied: RDKit says whether the valences are possible."""
    w = Chem.RWMol()
    for e,q,o in zip(m.el, m.q, m.open):
        a = Chem.Atom(e); a.SetFormalCharge(int(q)); a.SetNoImplicit(True); a.SetNumRadicalElectrons(int(o)); w.AddAtom(a)
    for (i,j),o in m.order.items(): w.AddBond(int(i), int(j), {1:Chem.BondType.SINGLE,2:Chem.BondType.DOUBLE,3:Chem.BondType.TRIPLE}[int(o)])
    w = w.GetMol()
    if xyz is not None:
        c = Chem.Conformer(m.n)
        for i,p in enumerate(xyz): c.SetAtomPosition(i, [float(k) for k in p])
        w.AddConformer(c)
    return w

LONE = {'H':0,'B':0,'C':0,'N':2,'O':4,'F':6,'Si':0,'P':2,'S':4,'Cl':6,'Br':6,'I':6}; VAL = {'H':1,'B':3,'C':4,'N':5,'O':6,'F':7,'Si':4,'P':5,'S':6,'Cl':7,'Br':7,'I':7}
def electrons(m):
    """What is wrong with the electrons of a state: [] if every atom has a possible number. Counted here and by RDKit."""
    bad = []; total = [0]*m.n
    for (i,j),o in m.order.items(): total[i] += o; total[j] += o
    lacking = 0
    for a,e in enumerate(m.el):
        own = VAL[e]-m.q[a]-total[a]                                     # electrons that are left on the atom
        shell = own+2*total[a]
        if own < 0: bad.append('%s%d negative count' % (e,a+1))
        elif e == 'H' and shell not in (0,2): bad.append('H%d shell %d' % (a+1,shell))
        elif e in 'CNOF' and shell > 8: bad.append('%s%d shell %d' % (e,a+1,shell))
        elif own % 2 != m.open[a] % 2: bad.append('%s%d odd' % (e,a+1))
        if e in 'CNOF' and shell < 8 and not m.open[a]: lacking += 1
    if sum(m.q) != m.charge: bad.append('charge %d %d' % (sum(m.q), m.charge))
    try: Chem.SanitizeMol(as_rdkit(m))
    except Exception as e: bad.append('RDKit: '+str(e)[:60])
    return bad, lacking

def shape(el, X, sigma, changed=(), want=None):
    """Distances of a structure: worst bond against the sum of radii, bonds that are not there, pairs that look bonded but are not, clashes."""
    r = np.array([qc.RCOV[e] for e in el]); vd = np.array([qc.VDW[e] for e in el]); n = len(el)
    if not np.isfinite(X).all(): return dict(bad=['not finite'])
    D = np.linalg.norm(X[:,None]-X[None],axis=-1); Q = D/(r[:,None]+r[None]); S = set(sigma)|set(changed); near = [set() for _ in el]
    for i,j in S: near[i].add(j); near[j].add(i)
    bad = []; stay = [p for p in S if p not in set(changed)]; q = [Q[p] for p in stay] or [1.]
    for p in stay:
        if not .72 < Q[p] < 1.3: bad.append('bond %s%d-%s%d %.2f' % (el[p[0]],p[0]+1,el[p[1]],p[1]+1,D[p]))
    for p in changed:
        if not .9 < Q[p] < 2.6: bad.append('changing %s%d-%s%d %.2f' % (el[p[0]],p[0]+1,el[p[1]],p[1]+1,D[p]))
        if want and abs(D[p]-want[p]) > .15: bad.append('not at its length %s%d-%s%d %.2f for %.2f' % (el[p[0]],p[0]+1,el[p[1]],p[1]+1,D[p],want[p]))
    low = 9.
    for i in range(n):
        for j in range(i+1,n):
            if (i,j) in S: continue
            two = bool(near[i] & near[j])
            lim = 1.2 if not el[i]==el[j]=='H' else 2.2
            if Q[i,j] < (1.05 if two else lim): bad.append('too close %s%d..%s%d %.2f' % (el[i],i+1,el[j],j+1,D[i,j]))
            if not two: low = min(low, D[i,j]/(vd[i]+vd[j]))
    return dict(bad=bad, bond=[round(float(min(q)),3), round(float(max(q)),3)], contact=round(float(low),3))

def sign_sides(el, sigma, order, X):
    """Every centre with four neighbours (sign of the volume) and every flat double bond (which neighbours lie on one side)."""
    near = {}; out = {}
    for i,j in sigma: near.setdefault(i,[]).append(j); near.setdefault(j,[]).append(i)
    for c,n in near.items():
        n = sorted(n)
        if len(n) == 4:
            u = [X[k]-X[c] for k in n]; u = [k/np.linalg.norm(k) for k in u]; v = float(np.dot(u[0]-u[3],np.cross(u[1]-u[3],u[2]-u[3])))
            if abs(v) > 1: out[c] = v > 0
    for (i,j),o in order.items():
        if o != 2: continue
        A,B = [sorted(k for k in near[p] if k != q) for p,q in ((i,j),(j,i))]
        if not(0 < len(A) < 3 and 0 < len(B) < 3): continue
        w = X[j]-X[i]; w = w/np.linalg.norm(w); f = lambda a,o: (lambda v: v/max(np.linalg.norm(v),1e-6))(X[a]-X[o]-np.dot(X[a]-X[o],w)*w); M = np.array([[f(a,i)@f(b_,j) for b_ in B] for a in A]); line = min([np.linalg.norm(np.cross(X[a]-X[o],w)) for o,E in ((i,A),(j,B)) for a in E]) < .4
        if not line and (abs(M) > .5).all() and abs(M.sum(0)).max() < (.7 if len(A) == 2 else 9) and abs(M.sum(1)).max() < (.7 if len(B) == 2 else 9): out[i,j] = bool(M[0,0] > 0)
    return out

def alike(m):
    """Colours of the atoms: a centre or a double bond with two equal neighbours has no handedness."""
    w = Chem.RWMol()
    for e in m.el: a = Chem.Atom(e); a.SetNoImplicit(True); w.AddAtom(a)
    for i,j in m.sigma: w.AddBond(i,j,Chem.BondType.SINGLE)
    return list(Chem.CanonicalRankAtoms(w.GetMol(), breakTies=False, includeChirality=False))

def handed(m, X, asked, loose):
    """The last or first structure of the path against the one read from the SMILES (atom by atom): which centres and double bonds are turned."""
    if asked is None: return None
    A,B,c = sign_sides(m.el,m.sigma,m.order,asked),sign_sides(m.el,m.sigma,m.order,X),alike(m); near = x.neighbours(m.n,m.sigma); bad = []
    for k in A:
        ends = [near[k]] if not isinstance(k,tuple) else [[q for q in near[k[0]] if q != k[1]],[q for q in near[k[1]] if q != k[0]]]
        if k in loose or any(len({c[q] for q in e}) < len(e) for e in ends): continue
        if k not in B: bad.append('flat %s' % (k,))
        elif A[k] != B[k]: bad.append('turned %s' % (k,))
    return 'same' if not bad else bad

def as_read(m, smiles):
    """The structure made from a SMILES against the SMILES: what is written has to be there. RDKit compares the same atoms."""
    h = Chem.AddHs(Chem.MolFromSmiles(smiles)); want = {k: v for k,v in x_marks(h).items() if v[2]}
    if not want: return None
    if [a.GetSymbol() for a in h.GetAtoms()] != m.el: return 'other order'
    got = x_marks(h, m.xyz); bad = [str(k) for k,v in want.items() if got.get(k,('',()))[:2] != v[:2]]
    return 'same' if not bad else bad

def x_marks(h, xyz=None):
    h = Chem.Mol(h)
    if xyz is not None:
        c = Chem.Conformer(h.GetNumAtoms())
        for i,p in enumerate(xyz): c.SetAtomPosition(i, [float(k) for k in p])
        h.RemoveAllConformers(); h.AddConformer(c); Chem.AssignStereochemistryFrom3D(h)
    return {(str(s.type),s.centeredOn): (str(s.descriptor),tuple(s.controllingAtoms),s.specified == Chem.StereoSpecified.Specified) for s in Chem.FindPotentialStereo(h)}

def fits(el, y, sigma): g,n = qc.unfit(el, y, sigma); return not g and not n

def along(ts, br, mk):
    v = np.zeros_like(ts)
    for S,s in ((br,1),(mk,-1)):
        for i,j in S: d = ts[i]-ts[j]; d /= max(np.linalg.norm(d),1e-6); v[i] += s*d; v[j] -= s*d
    return v

def top(el, ts, br, mk, R, P, pes):
    """From a model to the transition state and down on both sides."""
    X,e,H,ok = qc.saddle(pes, ts, along(ts,br,mk)); out = dict(found=ok)
    if not ok: return out, X
    nu,M = qc.frequencies(el,X,H); out.update(nu=[round(float(k)) for k in nu[:2]], moved=round(float(np.sqrt(((x.superpose(ts,X)-ts)**2).sum(1).mean())),3))
    a,b = qc.sides(pes,X,M[:,0]); g = [fits(el,y,s) for y in (a,b) for s in (R,P)]
    out['joins'] = 'both' if g[0]&g[3] or g[1]&g[2] else 'reactant' if g[0]|g[2] else 'product' if g[1]|g[3] else 'others'
    out['e'] = round(e*qc.H2K,2); out['len'] = [round(float(np.linalg.norm(X[i]-X[j])),3) for i,j in list(br)+list(mk)]
    return out, X

def one_mechanism(plan, k, qcm, ask, left):
    """All states and steps of a mechanism."""
    m = plan.mechanisms[k]; out = dict(k=k, name=m.name, helpers=[h for h in m.helpers if h], steps=[])
    t0 = time.time(); plan.build(k); out['build'] = round(time.time()-t0,2)
    for s,part in enumerate(plan.parts):
        st,path = part.step, part.path; mid = len(path)//2; want = {b: part.lengths[b] for b in st.changed} if st.changed else None
        d = dict(n=st.n, changed=len(st.changed), strain=round(part.guesses[0][1],1), cv=[round(c,3) for c in part.cv.ends], steady=part.cv.steady, barrier=round(part.barrier,1), windows=len(part.windows))
        for w,mol,X in (('R',st.R,path[0]),('P',st.P,path[-1])):
            e,l = electrons(mol); d[w] = dict(electrons=e, lacking=l, charged=sum(q != 0 for q in mol.q), open=sum(mol.open), **shape(st.el,X,mol.sigma))
        both = sorted(set(st.R.sigma) & set(st.P.sigma)); d['TS'] = shape(st.el,path[mid],both,st.changed,want)
        if s == 0: d['R']['hand'] = None if m.helpers else handed(st.R,path[0],m.states[0].xyz,set(m.states[0].free))
        if s == len(plan.parts)-1: d['P']['hand'] = None if m.helpers or set(m.base.P.sigma) != set(st.P.sigma) else handed(st.P,path[-1],st.P.xyz,set(m.base.P.free)|set(m.base.R.free))
        out['steps'].append(d)
        if qcm and st.changed and time.time()-t0 < left:
            try:
                signal.alarm(150); q = st.R.charge; odd = (sum(x.NUMBER[e] for e in st.el)-q) % 2; wet = any(st.R.q) or any(st.P.q); pes = qc.PES(st.el,q,odd,wet); X = {}; d['wet'] = bool(wet)
                for w,mol,Y in (('R',st.R,path[0]),('P',st.P,path[-1])):
                    Y2,e,ok = qc.minimum(pes,Y); d[w]['opt'] = dict(ok=ok, keeps=fits(st.el,Y2,mol.sigma), e=round(e*qc.H2K,2), becomes='' if fits(st.el,Y2,mol.sigma) else 'other' if not fits(st.el,Y2,st.R.sigma if w=='P' else st.P.sigma) else 'the other side')
                g,_,_ = qc.minimum(pes, path[mid], 120, 3e-3, [(i,j,want[i,j]) for i,j in st.changed]); d['TS']['xtb'] = top(st.el,g,st.broken,st.made,st.R.sigma,st.P.sigma,pes)[0]
            except Late: d['late'] = 1
            except Exception as e: d['qcfail'] = repr(e)[:100]
            finally: signal.alarm(0)
    return out

def one(r, ref, qcm=True):
    seed = int(hashlib.sha1(r['id'].encode()).hexdigest()[:8],16); a,b = r['smiles'].split('>>'); out = dict(id=r['id'], set=r['set']); t0 = time.time()
    try: a2,b2 = shuffled(a,seed),shuffled(b,seed+1)
    except Exception as e: a2 = None
    if not a2 or not b2: return dict(out, fail='SMILES of the list unreadable')
    try:
        signal.alarm(120); R,P = x.reaction([a2+'>>'+b2]); plan = x.Plan(R,P); out['read'] = round(time.time()-t0,2)
    except x.InputError as e: return dict(out, fail='InputError: '+str(e)[:120], smiles=a2+'>>'+b2)
    except Late: return dict(out, fail='more than 120 s', smiles=a2+'>>'+b2)
    except Exception as e: return dict(out, fail='CRASH '+repr(e)[:120]+traceback.format_exc()[-200:], smiles=a2+'>>'+b2)
    finally: signal.alarm(0)
    hands = []
    for w in (a2,b2):                                                    # every molecule as it is read
        for piece in w.split('.'):
            try: hands.append(as_read(x.read_smiles(piece),piece))
            except Exception as e: hands.append(repr(e)[:60])
    out['read_hand'] = [h for h in hands if h is not None]
    same = []
    for c in plan.candidates:
        try: same.append(t.reaction_number(c.R,c.P) == r['reaction'])
        except Exception: same.append(False)
    right = [k for k,m in enumerate(plan.mechanisms) if any(s and m.base is c for s,c in zip(same,plan.candidates)) and not m.helpers]
    out.update(first=same[0], listed=any(same), nmech=len(plan.mechanisms), states=sum(len(m.states) for m in plan.mechanisms), truth=right[:1])
    bad = []                                                             # the electrons of every state of every mechanism
    for k,m in enumerate(plan.mechanisms):
        for s,mol in enumerate(m.states):
            e,l = electrons(mol)
            if e: bad.append([k,s,e[:3]])
    out['states_bad'] = bad; out['mech'] = []
    todo = [0]+[k for k in right if len(plan.mechanisms[k].steps) == 1 and k][:1]
    for k in todo:
        try: signal.alarm(240); q = one_mechanism(plan,k,False,(a2,b2),0); signal.alarm(0)
        except Late: out['mech'].append(dict(k=k,fail='more than 240 s')); continue
        except Exception as e: signal.alarm(0); out['mech'].append(dict(k=k,fail='CRASH '+repr(e)[:120]+traceback.format_exc()[-300:])); continue
        if qcm: q = one_mechanism(plan,k,True,(a2,b2),200) if False else calc(plan,q)
        q['truth'] = k in right; out['mech'].append(q)
    if qcm and ref is not None:                                          # the transition state of the data set with the same xTB: what the method can reach
        try:
            signal.alarm(150); RR,PP,ts = ref; br,mk = set(RR.sigma)-set(PP.sigma),set(PP.sigma)-set(RR.sigma); out['dft'] = top(RR.el,ts,sorted(br),sorted(mk),RR.sigma,PP.sigma,qc.PES(RR.el))[0]
            D = lambda X,S: [round(float(np.linalg.norm(X[i]-X[j])),3) for i,j in S]; out['dft']['start'] = D(ts,sorted(br)+sorted(mk)); out['dft']['kinds'] = [RR.el[i]+RR.el[j] for i,j in sorted(br)+sorted(mk)]
        except Late: out['dft'] = dict(late=1)
        except Exception as e: out['dft'] = dict(fail=repr(e)[:100])
        finally: signal.alarm(0)
    out['time'] = round(time.time()-t0,1); return out

def calc(plan, out):
    for d,part in zip(out['steps'],plan.parts):
        st,path = part.step,part.path; mid = len(path)//2
        if not st.changed: continue
        t0 = time.time()
        try:
            signal.alarm(150); want = {b: part.lengths[b] for b in st.changed}; q = st.R.charge; odd = (sum(x.NUMBER[e] for e in st.el)-q) % 2; wet = any(st.R.q) or any(st.P.q); pes = qc.PES(st.el,q,odd,wet); d['wet'] = bool(wet)
            for w,mol,Y in (('R',st.R,path[0]),('P',st.P,path[-1])):
                Y2,e,ok = qc.minimum(pes,Y); k = fits(st.el,Y2,mol.sigma); d[w]['opt'] = dict(ok=ok, keeps=k, e=round(e*qc.H2K,2), becomes='' if k else 'the other side' if fits(st.el,Y2,(st.R if w=='P' else st.P).sigma) else 'another molecule')
            g,_,_ = qc.minimum(pes,path[mid],120,3e-3,[(i,j,want[i,j]) for i,j in st.changed]); d['TS']['xtb'] = top(st.el,g,st.broken,st.made,st.R.sigma,st.P.sigma,pes)[0]
        except Late: d['late'] = 1
        except Exception as e: d['qcfail'] = repr(e)[:100]
        finally: signal.alarm(0)
        d['qctime'] = round(time.time()-t0,1)
    return out

def references(rows):
    """Reactant, product and transition state of the data set for some rows."""
    a = {r['id'] for r in rows if r['set'] == 'Reaction-QM'}; b = {r['id'] for r in rows if r['set'] == 'RGD1'}; out = {}
    if a:
        for k,d in t.reactionqm(os.path.join(DATA,'reactionqm'), lambda k,i: i in a):
            if d: out[k] = d[:3]
    if b:
        for k,d in t.rgd1(os.path.join(DATA,'rgd1'), lambda k,i: i in b):
            if d: out[k] = d[:3]
    return out

if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1].startswith('-'): sys.exit(__doc__)
    args = [a for a in sys.argv[1:] if a != 'noqc']; qcm = 'noqc' not in sys.argv; O = args[0]; part,parts = map(int,args[1:3]) if len(args) > 2 else (0,1); most = int(args[3]) if len(args) > 3 else 10**9
    want = set(open(os.environ['IDS']).read().split()) if os.environ.get('IDS') else None
    rows = sorted((r for r in t.read([t.RECORDS]) if r['use'] == 'test' and (want is None or r['id'] in want)), key=lambda r: hashlib.sha1(('v'+r['id']).encode()).hexdigest())[part::parts][:most]
    done = {json.loads(l)['id'] for l in open(O)} if os.path.exists(O) else set(); rows = [r for r in rows if r['id'] not in done]; refs = references(rows) if qcm and DATA else {}
    with open(O,'a') as f:
        for r in rows: f.write(json.dumps(one(r,refs.get(r['id']),qcm))+'\n'); f.flush()
