#!/usr/bin/env python3
"""Writes all input files for reactions that were not learned (or for ions.tsv), reads them back, and compares them with the plan.

    inputs.py OUT.jsonl PART PARTS MOST                at most MOST reactions of this part
    inputs.py OUT.jsonl PART PARTS ions                the reactions with ions in ions.tsv

Checked: elements, coordinates, charge and multiplicity of every structure; atoms and range of scans; files that one file expects from another; Python files
compile; PLUMED files are parsed by PLUMED, if it is installed; the variable and the centre of every Amber window against the plan. No calculation is run.
"""
import sys,os,json,hashlib,re,shutil,subprocess,tempfile,traceback
import states as S; x=S.x; import numpy as np
PL=shutil.which('plumed'); NUM=r'-?\d+\.\d+'
def geometry(lines): return [l.split()[0] for l in lines],np.array([[float(v) for v in l.split()[1:4]] for l in lines])
def check(plan):
    f=x.make(plan); bad=[]; many=len(plan.parts)>1; B=bad.append; seen=0
    for k,v in f.items():
        if k.endswith('.py'):
            try: compile(v,k,'exec')
            except SyntaxError as e: B('%s: %s'%(k,e))
        if re.search(r'\b(nan|inf|None)\b',v) and not k.endswith(('.py','.md','.json')): B(k+': nan, inf or None')
        seen+=1
    for n,p in enumerate(plan.parts,1):
        t='_step%d'%n if many else ''; st=p.step; q=st.R.charge; ne=sum(x.NUMBER[e] for e in st.el)-q; ends={'reactant':p.path[0],'product':p.path[-1],'guess':p.path[len(p.path)//2]}
        for k,v in f.items():
            if k.startswith('gaussian%s/'%t) and k.endswith('.gjf'):
                b=re.split(r'\n\s*\n',v); route=b[0].split('\n')[-1]
                if not route.startswith('#p'): B(k+': route '+route)
                cm=[l for l in v.split('\n') if re.fullmatch(r'-?\d+ \d+',l.strip())]
                for c in cm:
                    c,m=map(int,c.split())
                    if c!=q or (ne+m)%2==0 or m!=p.spin: B('%s: charge %d multiplicity %d'%(k,c,m))
                if not cm: B(k+': no charge')
                geo=[]; cur=[]
                for l in v.split('\n'):
                    if re.fullmatch(r'\s*[A-Z][a-z]?(\s+%s){3}\s*'%NUM,l): cur.append(l)
                    elif cur: geo.append(cur); cur=[]
                need=0 if 'check' in route else 3 if 'qst3' in route else 1
                if len(geo)!=need: B('%s: %d structures'%(k,len(geo)))
                for g,want in zip(geo,(ends['reactant'],ends['product'],ends['guess']) if need==3 else (None,)):
                    el,X=geometry(g)
                    if el!=st.el: B(k+': elements')
                    elif want is not None and abs(X-want).max()>1e-4: B(k+': coordinates')
                    elif want is None and min(abs(X-Y).max() for Y in p.path)>1e-4: B(k+': coordinates')
                for l in v.split('\n'):
                    m=re.match(r'^(B|A|D|X) ((?:\d+ )+)([SFBKR])(.*)$',l)
                    if m:
                        a=[int(i) for i in m[2].split()]
                        if max(a)>st.n or min(a)<1 or len(set(a))<len(a): B(k+': '+l)
                        if m[1]=='B' and m[3] in 'SFB' and st.changed and x.pair(a[0]-1,a[1]-1) not in st.changed and m[3]=='S': B(k+': scan of '+l)
                        if m[3]=='S':
                            c,step=m[4].split(); d=np.linalg.norm(p.path[:,a[0]-1]-p.path[:,a[1]-1],axis=1); X=geometry(geo[0])[1]; d0=np.linalg.norm(X[a[0]-1]-X[a[1]-1]); end=d0+int(c)*float(step)
                            if not .6<end<8: B('%s: scan ends at %.2f'%(k,end))
            if k.startswith('orca%s/'%t) and k.endswith('.inp'):
                m=re.search(r'^\* xyzfile (-?\d+) (\d+) (\S+)',v,re.M)
                if not m: B(k+': no structure')
                elif int(m[1])!=q or int(m[2])!=p.spin: B(k+': charge or multiplicity')
                elif 'orca%s/%s'%(t,m[3]) not in f and 'orca%s/%s.inp'%(t,re.sub('(_NEB-TS_converged)?.xyz$','',m[3])) not in f: B(k+': %s is not there'%m[3])
                for a in re.findall(r'"(\S+\.xyz)"',v):
                    if 'orca%s/%s'%(t,a) not in f and 'orca%s/%s.inp'%(t,a[:-4]) not in f: B(k+': %s is not there'%a)
            if k.startswith('orca%s/'%t) and k.endswith('.xyz'):
                el,X=geometry(v.strip().split('\n')[2:]); want=ends['guess' if 'ts' in k else k.split('/')[-1][:-4]]
                if el!=st.el or abs(X-want).max()>1e-4: B(k+': coordinates')
            if PL and k.startswith('plumed%s/'%t) and k.endswith('.dat'):
                with tempfile.TemporaryDirectory() as d:
                    open(d+'/p.dat','w').write(v.replace('__AT__','1.0')); r=subprocess.run([PL,'driver','--plumed','p.dat','--natoms','1000','--parse-only'],cwd=d,capture_output=True,text=True)
                    if r.returncode: B(k+': PLUMED '+(r.stdout+r.stderr)[-200:])
        # the variable of Amber and of PLUMED, evaluated on the structures, against the plan
        am=any(k.startswith('amber/step') or k.startswith('amber/1_build') for k in f)
        if am and st.changed:
            to=x.amber_atoms(plan.parts[0].step.R)[1]; back={to[a]:a for a in range(st.n)}; fold='amber/step%d/'%n if many else next((k.split('w00')[0] for k in f if k.startswith('amber') and '/w00/' in k),None)
            own=p.cv.values(p.path); cents=[w for w in p.windows]
            for w,c in enumerate(cents):
                v=f.get('%sw%02d/w.rst'%(fold,w))
                if v is None: B('%sw%02d is missing'%(fold,w)); continue
                row=v.split('&rst')[1]; iat=[int(i) for i in re.search(r'iat=([\d,]+)',row)[1].strip(',').split(',')]; rw=re.search(r'rstwt=([-\d.,]+)',row); rw=[float(i) for i in rw[1].strip(',').split(',')] if rw else [1.]; r2=float(re.search(r'r2=\s*(-?[\d.]+)',row)[1])
                if p.cv.kind in('angle','torsion'): break
                if any(i not in back for i in iat): B('%sw%02d: atom %s'%(fold,w,iat)); break
                val=sum(u*np.linalg.norm(p.path[:,back[i]]-p.path[:,back[j]],axis=1) for u,i,j in zip(rw,iat[::2],iat[1::2]))
                if abs(val-own).max()>1e-3: B('%sw%02d: the restraint is another variable'%(fold,w)); break
                if abs(r2-c)>2e-3: B('%sw%02d: centre %.3f for %.3f'%(fold,w,r2,c)); break
            if cents and not (min(cents)<=own.min()+.35 and max(cents)>=own.max()-.35): B('%s: windows %.2f to %.2f, path %.2f to %.2f'%(fold,min(cents),max(cents),own.min(),own.max()))
    return bad,seen
if __name__=='__main__':
    if len(sys.argv)<5: sys.exit(__doc__)
    O,part,parts,most=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),-1 if sys.argv[4]=='ions' else int(sys.argv[4])
    if most<0: rows=[dict(id=l.split('\t')[0],smiles=l.split('\t')[1].strip()) for l in open(os.path.join(S.HERE,'ions.tsv'))][part::parts]
    else: rows=sorted([r for r in S.t.read([S.t.RECORDS]) if r['use']=='test'],key=lambda r:hashlib.sha1(('f'+r['id']).encode()).hexdigest())[part::parts][:most]
    with open(O,'w') as fo:
        for r in rows:
            out=dict(id=r['id'],smiles=r['smiles'])
            try:
                plan=x.Plan(*x.reaction([r['smiles']])); out['names']=[(m.name,list(m.helpers),round(m.height,1)) for m in plan.mechanisms[:3]]; plan.build(0); out['bad'],out['files']=check(plan)
            except x.InputError as e: out['stop']=str(e)[:150]
            except Exception as e: out['crash']=repr(e)[:150]+traceback.format_exc()[-400:]
            fo.write(json.dumps(out)+'\n'); fo.flush()
