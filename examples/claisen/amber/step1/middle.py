"""Put the model of the transition state into the place of the solute, turned and moved so that it fits best. The water stays."""
import json, subprocess, sys
import numpy as np
model = np.array(json.load(open('windows.json'))['model'])
open('middle.cpptraj', 'w').write('parm ../sys.parm7\ntrajin %s\ntrajout now.rst7 restart novelocity\nrun\n' % sys.argv[1])
subprocess.run(['cpptraj', '-i', 'middle.cpptraj', '-o', 'middle.log'], check=True)
rows = open('now.rst7').read().split('\n')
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
open('middle.rst7', 'w').write('\n'.join(['transition state in the water', '%6d' % n] + [''.join(flat[i:i + 6]) for i in range(0, len(flat), 6)] + rows[end:]))
