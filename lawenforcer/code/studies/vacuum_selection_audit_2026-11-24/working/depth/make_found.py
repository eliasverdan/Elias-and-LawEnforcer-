# Collect directions found by the global searches / descents that are not in the base library -> found.pkl
import glob, pickle, numpy as np
import dlib as D
from dlib import rge
found = {}
for fn in sorted(glob.glob('gs_*.pkl')):
    for o in pickle.load(open(fn, 'rb')):
        for nd in o['nodes']:
            if nd['new']:
                x = nd['minima'][0][3]
                if rge.is_D5(x, tol=1e-4): continue
                found['gs %s %s phi/Lb=%.3f' % (o['job'][:2], o['job'][4], np.exp(nd['lnphi']))] = x
for fn in sorted(glob.glob('hess_*.pkl')):
    for o in pickle.load(open(fn, 'rb')):
        for it in o.get('found', []):
            n = D.unit(it['x'])
            if rge.is_D5(n, tol=1e-4): continue
            found['hess %s c=%g from %s' % (o['job'][:2], o['job'][4], it['from'][:30])] = n
print(len(found), "directions")
for k, v in found.items(): print("  ", k, "|", D.cls_str(v))
pickle.dump(found, open('found.pkl', 'wb'))
