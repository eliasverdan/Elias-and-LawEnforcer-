"""Referee recomputation of B1T's summary numbers from its own records (no engine): minima, medians, slopes, the
scale ratios of READING item 5, the failure kinds, and the tolerance in other norms (Euclidean; relative change of V)."""
import sys, json, glob, pathlib, math
sys.dont_write_bytecode = True
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
RH = pathlib.Path(__file__).resolve().parent; T = RH.parents[1]; N = T.parent
SETS = {'L0.1': 0.1, 'L0.3': 0.3, 'W': 1.0, 'L3': 3.0, 'L30': 30.0, 'L1e4': 1e4, 'V': 1.0}
K0 = json.load(open(T / 'b1t' / 'controls.json'))['K0']
d = np.load(T / 'b1t' / 'metric_and_directions.npz'); M = d['M']; DIRS = dict(zip([str(x) for x in d['names']], d['dirs']))
lib = np.load(N / 'ir_universality_2026-11-09' / 'iru' / 'iru_cache.npz'); LibI = lib['LibI']


def rows(name):
    out = {}
    for f in sorted(glob.glob(str(T / 'b1t' / f'tol_{name}_w*.jsonl'))):
        for l in open(f, encoding='utf-8'):
            if l.strip():
                r = json.loads(l); out[r['dir']] = r
    return out


ALL = {s: rows(s) for s in SETS}
print('set     lamN    eps_min (dir, fail)        eps_min(no NO-EXIT)   median     lam*min    lam*min(noNE)  lam*median  n>=1e-2  NO-EXIT')
tab = {}
for s, lam in SETS.items():
    R = ALL[s]; es = np.array([r['eps_star'] for r in R.values()])
    rmin = min(R.values(), key=lambda r: r['eps_star'])
    ne = [r for r in R.values() if r['first_fail']['out'] != 'NO-EXIT']
    rmin2 = min(ne, key=lambda r: r['eps_star'])
    nNE = sum(r['first_fail']['out'] == 'NO-EXIT' for r in R.values())
    tab[s] = (lam, es.min(), rmin2['eps_star'], float(np.median(es)))
    print(f"{s:6s} {lam:7g}  {es.min():.3e} ({rmin['dir']}, {rmin['first_fail']['out']} {rmin['first_fail'].get('label')})  {rmin2['eps_star']:.3e} ({rmin2['dir']})  "
          f"{np.median(es):.3e}  {lam * es.min():.2e}  {lam * rmin2['eps_star']:.2e}  {lam * np.median(es):.2e}  {int((es >= 1e-2).sum())}  {nNE}")
lad = ['L0.1', 'L0.3', 'W', 'L3', 'L30', 'L1e4']
x = np.log([tab[s][0] for s in lad])
for k, nm in ((1, 'eps_min'), (2, 'eps_min without NO-EXIT'), (3, 'median')):
    y = np.log([tab[s][k] for s in lad])
    print(f'slope of ln {nm} against ln lambda_N: endpoints {(y[-1] - y[0]) / (x[-1] - x[0]):.4f}; least squares over 6 points {np.polyfit(x, y, 1)[0]:.4f}; '
          f'from W up {(y[-1] - y[2]) / (x[-1] - x[2]):.4f}; lambda_N x value: ratio 1e4 / 0.1 = {math.exp(y[-1] - y[0]) * 1e5:.2f}')
print('linearised: slope', -(1 - 24 / 272), 'ratio', 1e5 ** (24 / 272))
# per-direction slopes
sl = []
for dn in ALL['W']:
    y = np.log([ALL[s][dn]['eps_star'] for s in lad]); sl.append((y[-1] - y[0]) / (x[-1] - x[0]))
sl = np.array(sl)
print(f'per-direction endpoint slopes (64): min {sl.min():.3f}, 10% {np.percentile(sl, 10):.3f}, median {np.median(sl):.3f}, 90% {np.percentile(sl, 90):.3f}, max {sl.max():.3f}; '
      f'number within 0.1 of -0.912: {int((np.abs(sl + 0.912) < 0.1).sum())}; number above -0.5: {int((sl > -0.5).sum())}')
# item 5: the scale ratios
for s in SETS:
    R = ALL[s]; mu0 = K0[s]['mustar']; q = np.array([r['mustar_last_pass'] / mu0 for r in R.values()]); dn = list(R)
    j = int(np.argmax(q)); q2 = np.delete(q, j)
    print(f"{s}: mu*/mu*(0): median {np.median(q):.3f}, 5% {np.percentile(q, 5):.3f}, 95% {np.percentile(q, 95):.3f}, within 10% of 1: {int((np.abs(q - 1) <= 0.1).sum())} of {len(q)}; "
          f"max {q.max():.1f} ({dn[j]}, eps* {R[dn[j]]['eps_star']:.3g}, {R[dn[j]]['first_fail']['out']} {R[dn[j]]['first_fail'].get('label')}); without it {q2.min():.3f} to {q2.max():.3f}")
# failure kinds at W
R = ALL['W']; kinds = {}
for r in R.values():
    ff = r['first_fail']; k = ff['out'] if ff['out'] != 'NOT-D5' else f"{ff['label']} {ff['sig']}"
    kinds[k] = kinds.get(k, 0) + 1
print('W first failures:', kinds)
# other norms at W
nNM = math.sqrt(d['basis'][0] @ M @ d['basis'][0]); print('check: |e1|_M', nNM)
# cN from the record: the parity-even vector with eigenvalue 2 is not stored; recover |cN|_M and cN from LibI rows is not possible -> use the
# special row D5_R ratio: start = cN + eps |cN|_M e, V changes are ratios against V_cN. cN is needed: read it from W1's fit by lstsq on LibI:
# V_cN(y) = |y|^4 / 4 = 1/4 on unit vectors.
cN, *_ = np.linalg.lstsq(LibI, np.full(len(LibI), 0.25), rcond=None)
ncN = math.sqrt(cN @ M @ cN); print('|cN|_M recovered', ncN, '|cN|_2', np.linalg.norm(cN), 'lstsq residual', float(np.abs(LibI @ cN - 0.25).max()))
eu = {}; sup = {}; rms = {}
for dn, r in R.items():
    e = DIRS[dn]; dc = r['eps_star'] * ncN * e
    eu[dn] = np.linalg.norm(dc) / np.linalg.norm(cN)
    rel = (LibI @ dc) / 0.25
    sup[dn] = float(np.abs(rel).max()); rms[dn] = float(np.sqrt((rel[11:] ** 2).mean()))
for nm, dct in (('Euclidean |delta c|/|cN| at eps*', eu), ('largest |delta V / V| over the 11 special + 20000 random directions at eps*', sup), ('rms delta V / V over the random directions at eps*', rms)):
    v = np.array(list(dct.values())); j = int(np.argmin(v))
    print(f'{nm}: min {v.min():.3e} ({list(dct)[j]}), median {np.median(v):.3e}, max {v.max():.3e}; number at or above 1e-2: {int((v >= 1e-2).sum())} of 64')
print('per direction at W (dir, eps*, Euclid, sup dV/V on the library, first failure):')
for dn, r in sorted(R.items(), key=lambda z: z[1]['eps_star'])[:16]:
    print(f"   {dn:5s} {r['eps_star']:.3e}  {eu[dn]:.3e}  {sup[dn]:.3e}  {r['first_fail']['out']} {r['first_fail'].get('label')} {r['first_fail'].get('sig')}")
