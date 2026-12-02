"""Referee check 2, step 1b (no engine): distinct faces of the linearised D5 region at W from r2_linear_W.npz, and the
linearised prediction of eps* for B1T's 64 directions against B1T's measured bracket [last pass, first failure]."""
import sys, json, glob, pathlib, math
sys.dont_write_bytecode = True
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
RH = pathlib.Path(__file__).resolve().parent; T = RH.parents[1]
name = sys.argv[1] if len(sys.argv) > 1 else 'W'
z = np.load(RH / f'r2_linear_{name}.npz', allow_pickle=True)
YX, YI, fam, G0, g, XD, xD0, elin = z['YX'], z['YI'], z['fam'], z['G0'], z['g'], z['XD'], float(z['xD0']), z['elin']
d = np.load(T / 'b1t' / 'metric_and_directions.npz'); M = d['M']; basis = d['basis']
DIRS = dict(zip([str(x) for x in d['names']], d['dirs']))
L = math.log(1e16) - math.log(4.518e13)
rows = {}
for f in sorted(glob.glob(str(T / 'b1t' / f'tol_{name}_w*.jsonl'))):
    for l in open(f, encoding='utf-8'):
        if l.strip():
            r = json.loads(l); rows[r['dir']] = r
gn = np.linalg.norm(g, axis=1)
nrm = lambda X, sl: np.linalg.norm(X[:, sl], axis=1)
nR = nrm(YX, slice(0, 60)); nL = nrm(YX, slice(60, 120)); nP = nrm(YX, slice(120, 128))
order = np.argsort(elin); faces = []
for j in order:
    if not np.isfinite(elin[j]) or elin[j] > 0.2:
        break
    a = -g[j] / gn[j]
    if all(a @ f_[1] < 0.995 for f_ in faces):
        faces.append((j, a))
    if len(faces) >= 25:
        break
print(f'{name}: distinct faces (normals differing by more than 5.7 degrees), by linearised tolerance:')
for j, a in faces:
    top = sorted(range(20), key=lambda i: -abs(a[i]))[:5]
    print(f'  {elin[j]:.4e} {str(fam[j]):7s} |R| {nR[j]:.2f} |L| {nL[j]:.2f} |P| {nP[j]:.2f}  G0 {G0[j]:.3f}  normal: ' + ', '.join(f'{"+" if a[i] > 0 else "-"}e{i + 1} {abs(a[i]):.2f}' for i in top))
# prediction for the 64 directions
print('direction: measured [last pass, first failure] (B1T kind) | linearised boundary (face) | ratio prediction / geometric mean of the bracket')
ne_n = XD / (L - xD0)                       # NO-EXIT: eps = 1 / (ne_n . a)
bad = 0; ratios = []
for dn, r in sorted(rows.items(), key=lambda q: q[1]['eps_star']):
    e = DIRS[dn]; a = basis @ M @ e
    s = -(g @ a)                            # decrease of G per unit eps
    with np.errstate(divide='ignore', invalid='ignore'):
        ep = np.where(s > 0, G0 / s, np.inf)
    ep[:2] = np.inf                         # D5_R, D5_L rows (special directions 0, 1)
    j = int(np.argmin(ep)); pred = float(ep[j]); kind = f'{fam[j]} |R|{nR[j]:.2f}|L|{nL[j]:.2f}|P|{nP[j]:.2f}'
    pne = 1.0 / (ne_n @ a) if ne_n @ a > 0 else np.inf
    if pne < pred:
        pred = pne; kind = 'NO-EXIT'
    lo, hi = r['eps_star'], r['first_fail']['eps']; gm = math.sqrt(lo * hi); ratios.append(pred / gm)
    flag = '' if lo / 1.15 <= pred <= hi * 1.15 else ('  PRED BELOW LAST PASS' if pred < lo else '  pred above first failure')
    bad += pred < lo / 1.15
    ff = r['first_fail']
    print(f"  {dn:5s} [{lo:.3e}, {hi:.3e}] ({ff['out']} {ff.get('label', '')} {ff.get('sig', '')}) | {pred:.3e} ({kind}) | {pred / gm:.2f}{flag}")
ratios = np.array(ratios)
print(f'ratio prediction / bracket mean: median {np.median(ratios):.2f}, 10% {np.percentile(ratios, 10):.2f}, 90% {np.percentile(ratios, 90):.2f}; predictions more than 15% below the last pass: {bad}')
