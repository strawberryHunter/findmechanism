"""Small xTB tools: minimum, transition state (P-RFO with exact second derivatives), what a structure becomes. Coordinates in Å."""
import numpy as np, warnings
from tblite.interface import Calculator
B = 0.529177210903; H2K = 627.5094740631
MASS = {'H':1.008,'B':10.81,'C':12.011,'N':14.007,'O':15.999,'F':18.998,'Si':28.085,'P':30.974,'S':32.06,'Cl':35.45,'Br':79.904,'I':126.904}
RCOV = {'H':.31,'B':.84,'C':.76,'N':.71,'O':.66,'F':.57,'Si':1.11,'P':1.07,'S':1.05,'Cl':1.02,'Br':1.20,'I':1.39}   # Cordero 2008
VDW = {'H':1.20,'B':1.92,'C':1.70,'N':1.55,'O':1.52,'F':1.47,'Si':2.10,'P':1.80,'S':1.80,'Cl':1.75,'Br':1.85,'I':1.98}  # Bondi
Z = {'H':1,'B':5,'C':6,'N':7,'O':8,'F':9,'Si':14,'P':15,'S':16,'Cl':17,'Br':35,'I':53}

def graph(el, x, tol=1.3):
    """Bonds from distances alone, with other radii than the tool uses."""
    r = np.array([RCOV[e] for e in el]); D = np.linalg.norm(x[:,None]-x[None],axis=-1); out = set()
    m = tol*(r[:,None]+r[None])
    for i,j in zip(*np.nonzero(np.triu(D < m,1))):
        if el[i]==el[j]=='H' and D[i,j] > .95: continue
        out.add((int(i),int(j)))
    return out

def unfit(el, x, bonds, tight=1.2, loose=1.45):
    """Bonds of a graph that are clearly open, and pairs outside it that are clearly bonded; between the two limits nothing is claimed."""
    r = np.array([RCOV[e] for e in el]); D = np.linalg.norm(x[:,None]-x[None],axis=-1)/(r[:,None]+r[None]); b = {tuple(sorted(p)) for p in bonds}
    gone = [p for p in b if D[p] > loose]; n = len(el); new = [(i,j) for i in range(n) for j in range(i+1,n) if (i,j) not in b and D[i,j] < (1.2 if not el[i]==el[j]=='H' else 1.45)]
    return gone, new

class PES:
    def __init__(s, el, charge=0, uhf=0, water=False, method='GFN2-xTB'):
        s.el, s.z, s.q, s.u, s.n, s.calls = el, np.array([Z[e] for e in el]), charge, uhf, 0, 0; s.water, s.method, s.c, s.r = water, method, None, None
    def __call__(s, x):
        p = np.asarray(x,float).reshape(-1,3)/B
        if s.c is None:
            s.c = Calculator(s.method, s.z, p, charge=s.q, uhf=s.u); s.c.set('verbosity',0); s.c.set('accuracy',.1); s.c.set('max-iter',150)
            if s.water: s.c.add('alpb-solvation','water')
        else: s.c.update(p)
        s.calls += 1
        try: s.r = s.c.singlepoint(s.r) if s.r is not None else s.c.singlepoint()
        except Exception:
            s.r = None; s.r = s.c.singlepoint()
        return float(s.r.get('energy')), np.array(s.r.get('gradient')).reshape(-1)/B          # Hartree, Hartree/Å
    def hessian(s, x, h=.005):
        x = np.asarray(x,float).reshape(-1); H = np.zeros((x.size,x.size)); s(x); r0 = s.r
        for i in range(x.size):
            d = np.zeros(x.size); d[i] = h; s.r = r0; a = s(x+d)[1]; s.r = r0; b = s(x-d)[1]; H[i] = (a-b)/(2*h)
        s.r = r0
        return (H+H.T)/2

def rigid(x, w=None):
    """Orthonormal vectors of translation and rotation."""
    x = x.reshape(-1,3); n = len(x); w = np.ones(n) if w is None else np.sqrt(w); c = (x*(w**2)[:,None]).sum(0)/(w**2).sum(); V = []
    for k in range(3): e = np.zeros(3); e[k] = 1; V.append((np.tile(e,(n,1))*w[:,None]).ravel()); V.append((np.cross(e,x-c)*w[:,None]).ravel())
    u,s,_ = np.linalg.svd(np.array(V).T, full_matrices=False); return u[:,s > 1e-6*s[0]]

def frequencies(el, x, H):
    """Wave numbers (negative = imaginary) and modes in Å."""
    m = np.array([MASS[e] for e in el]); w = np.repeat(m,3)**-.5; F = H*w[:,None]*w[None]; V = rigid(x,m); P = np.eye(len(F))-V@V.T
    e,U = np.linalg.eigh(P@F@P); k = np.abs(V.T@U).max(0) < .5; e,U = e[k],U[:,k]
    f = 4.3597447222e-18/1e-20/1.66053906660e-27; nu = np.sign(e)*np.sqrt(np.abs(e)*f)/(2*np.pi*2.99792458e10); M = U*w[:,None]; return nu, M/np.linalg.norm(M,axis=0)

def guess_hessian(el, x):
    """A simple model of the curvature for starting a minimisation (Schlegel-like pair springs)."""
    x = x.reshape(-1,3); n = len(x); r = np.array([RCOV[e] for e in el]); H = np.eye(3*n)*.02
    for i in range(n):
        for j in range(i):
            d = x[i]-x[j]; l = np.linalg.norm(d); k = 1.3*np.exp(-2.6*(l/(r[i]+r[j])-1))
            if k > 1e-3:
                T = np.outer(d,d)/l**2*min(k,2.); a,b = slice(3*i,3*i+3),slice(3*j,3*j+3); H[a,a]+=T; H[b,b]+=T; H[a,b]-=T; H[b,a]-=T
    return H

def minimum(pes, x, steps=300, gmax=1e-3, hold=(), k=3.):
    """BFGS with a trust radius; `hold`: (i, j, distance) kept by springs (Hartree/Å2)."""
    el = pes.el; x = np.array(x,float).ravel()
    def f(x):
        e,g = pes(x)
        for i,j,d in hold:
            v = x[3*i:3*i+3]-x[3*j:3*j+3]; l = np.linalg.norm(v); e += k/2*(l-d)**2; q = k*(l-d)*v/l; g[3*i:3*i+3] += q; g[3*j:3*j+3] -= q
        return e,g
    H = guess_hessian(el,x); e,g = f(x); R = .3
    for it in range(steps):
        V = rigid(x); g = g-V@(V.T@g)
        if abs(g).max() < gmax: return x.reshape(-1,3), e, True
        w,U = np.linalg.eigh(H); w = np.maximum(np.abs(w),.02); p = -U@((U.T@g)/w); l = np.linalg.norm(p)
        if l > R: p *= R/l
        e2,g2 = f(x+p)
        if e2 > e+1e-5: R = max(R*.35,1e-3); 
        else: R = min(R*1.3,.6)
        y = g2-g; V2 = rigid(x+p); y = y-V2@(V2.T@y)
        if y@p > 1e-8: Hp = H@p; H = H+np.outer(y,y)/(y@p)-np.outer(Hp,Hp)/(p@Hp)
        if e2 <= e+1e-5: x,e,g = x+p,e2,g2
        elif R <= 1e-3: H = guess_hessian(el,x); R = .05
    return x.reshape(-1,3), e, False

def saddle(pes, x, along, cycles=90, every=6, gmax=8e-4):
    """P-RFO uphill along the mode most like `along` (the reaction), downhill in everything else. Exact Hessian at the start and every few steps."""
    x = np.array(x,float).ravel(); v = np.array(along,float).ravel(); V = rigid(x); v = v-V@(V.T@v); v /= np.linalg.norm(v); R = .12; x0 = x.copy()
    e,g = pes(x); H = pes.hessian(x); age = 0
    for it in range(cycles):
        V = rigid(x); P = np.eye(x.size)-V@V.T; gp = P@g; 
        w,U = np.linalg.eigh(P@H@P); keep = np.abs(V.T@U).max(0) < .5; w,U = w[keep],U[:,keep]
        o = np.abs(U.T@v); neg = np.nonzero(w < -1e-3)[0]
        k = int(np.argmax(o)) if not len(neg) else int(neg[np.argmax(o[neg])]) if it else int(np.argmax(o*(1+(w<0))))
        v = U[:,k]*np.sign(U[:,k]@v or 1)
        if abs(gp).max() < gmax and len(neg) == 1:
            if age == 0: return x.reshape(-1,3), e, H, True
            H = pes.hessian(x); age = 0; continue
        q = U.T@gp; lp = w[k]/2+np.sqrt(w[k]**2/4+q[k]**2); rest = np.delete(np.arange(w.size),k); 
        A = np.zeros((rest.size+1,)*2); A[:-1,:-1] = np.diag(w[rest]); A[-1,:-1] = A[:-1,-1] = q[rest]; ln = min(np.linalg.eigvalsh(A)[0],-1e-9)
        s = np.zeros(w.size); s[k] = -q[k]/(w[k]-lp) if abs(w[k]-lp) > 1e-9 else 0; s[rest] = -q[rest]/(w[rest]-ln); p = U@s; l = np.linalg.norm(p)
        if l > R: p *= R/l
        e2,g2 = pes(x+p); pred = gp@p+.5*p@H@p; rho = (e2-e)/pred if abs(pred) > 1e-7 else 1.
        if not (-.5 < rho < 2.5) and np.linalg.norm(p) > .02: R = max(.02,np.linalg.norm(p)/2); 
        elif .6 < rho < 1.4 and l > R*.9: R = min(.3,R*1.4)
        y = g2-g-H@p; pp = p@p; c = (y@p)**2/max((y@y)*pp,1e-30)                                                         # Bofill
        H = H+c*np.outer(y,y)/(y@p if abs(y@p) > 1e-10 else 1e-10)+(1-c)*((np.outer(y,p)+np.outer(p,y))/pp-(y@p)*np.outer(p,p)/pp**2); x = x+p; e,g = e2,g2; age += 1
        if np.sqrt(((x-x0)**2).sum()/(x.size/3)) > 1.6: break
        if age >= every: H = pes.hessian(x); age = 0
    return x.reshape(-1,3), e, H, False

def sides(pes, x, mode, push=.12):
    """Down from a saddle on both sides: small steps along the gradient first, then a minimisation."""
    out = []
    for s in (-1,1):
        y = x+s*push*(mode.reshape(-1,3)/np.abs(mode).max())
        for _ in range(25):                                                            # follow the path before the minimiser takes larger steps
            e,g = pes(y); V = rigid(y); g = (g-V@(V.T@g)).reshape(-1,3); l = np.sqrt((g**2).sum(1)).max()
            if l < 2e-3: break
            y = y-g/l*min(.06,l*1.5)
        out.append(minimum(pes,y,250)[0])
    return out
