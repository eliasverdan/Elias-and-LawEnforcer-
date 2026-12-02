"""Task A item 3: the unprotected two-loop pieces (g^6, g^4 Y^2, g^2 Y^4, Y^6) at the record's couplings (g at m_R;
f patterns D 0.3, D 0.5681, S 1e-5; y_3 = 0.4585) as functions on the unit sphere of Delta_R: size relative to the
one-loop direction-dependent term D1 = 3/2 S_V - S_F, extremality at D5 (sign: a piece HELPS D5 reach zero first if
it is larger at D5 than elsewhere, since dV4/dt > 0 lowers V4 towards the infrared), and a global search for the
extrema. Input: taskA_<label>.npz (direct functional values). The search uses the exact representation of each piece
on the 5 pure-Delta_R invariants of W1's basis. Usage: py -3.11 taskA3.py > taskA3.log"""
import sys, math, time
import numpy as np
import tl_paths
import glc_common as G
import tl_common as T
from fastv2 import FastV2

sys.stdout.reconfigure(encoding='utf-8')
t0 = time.time()
m = T.model(); w = m.w; C = m.C; B = w.M.B; n = C.n
K16 = T.K16
mask = np.zeros(n, bool); mask[60:] = True
rng = np.random.default_rng(5)

def search(c5, starts, sign):
    """global max (sign = +1) or min (sign = -1) of c5 . I(x) on the unit sphere of Delta_R"""
    c37 = np.zeros(37); c37[:5] = -sign * c5
    fv = FastV2(w, c37)
    best = None
    vals = []
    for x0 in starts:
        v, x, gn = T.minimise_from(fv, x0, mask=mask)
        vals.append(-sign * v)
        if best is None or v < best[0]:
            best = (v, x, gn)
    vals = np.array(vals)
    return -sign * best[0], best[1], best[2], vals

for label in ('D0.3', 'D0.5681', 'S1e-5'):
    d = np.load(tl_paths.HERE / f'taskA_{label}.npz', allow_pickle=True)
    X = d['XR']; names = list(d['namesR'])
    VR5 = np.array([B.val(x)[:5] for x in X])
    iD5 = names.index('D5 (R rank-1)')
    rnd = np.array([nm == 'random' for nm in names])
    D1 = 1.5 * d['shR_SV'] - d['shR_SF']
    pc = {k: d['R_' + k] for k in ('g6', 'g4y2', 'g2y4', 'y6', 'l1g4', 'l1y4', 'part_A6', 'part_AS', 'part_Ag')}
    pc['U (sum unprotected)'] = pc['g6'] + pc['g4y2'] + pc['g2y4'] + pc['y6']
    for lam in (0.03, 0.1, 0.3, 1.0, 3.0):
        pc[f'W2(lam={lam:g}) = lam(l1g4+l1y4)+U'] = lam * (pc['l1g4'] + pc['l1y4']) + pc['U (sum unprotected)']
    print(f'\n================ pattern {label}; g (4, L, R) = {d["g"].tolist()}; (f, y) per family = {d["fam"].tolist()}')
    named = [i for i, nm in enumerate(names) if nm != 'random' and not nm.startswith('s:')]
    print('one-loop direction-dependent term D1 = 3/2 S_V - S_F (x 16pi^2 dV4/dt): D5 %.6f; random-sample mean %.6f, std %.6f, max %.6f; D5 is the sample max: %s'
          % (D1[iD5], D1[rnd].mean(), D1[rnd].std(), D1.max(), bool(D1[iD5] >= D1.max() - 1e-12)))
    print('named directions: D1(D5) - D1(X):')
    for i in named:
        if i != iD5:
            print(f'    {names[i]:42s} {D1[iD5] - D1[i]:+.6f}')
    co1, *_ = np.linalg.lstsq(VR5, D1, rcond=None)
    starts = [X[i] for i in named] + [X[i] for i, nm in enumerate(names) if nm.startswith('s:')]
    for _ in range(40):
        x = np.zeros(n); x[:60] = rng.normal(size=60); starts.append(T.unit(x))
    print(f"\n{'piece':38s} {'D5':>11s} {'mean':>11s} {'std':>10s} | {'[p(D5)-mean]/K16 / [D1(D5)-mean]':>33s} {'std ratio':>10s} | "
          f"{'global max':>11s} {'global min':>11s}  D5 is")
    summary = {}
    for k, v in pc.items():
        co, *_ = np.linalg.lstsq(VR5, v, rcond=None)
        res = np.linalg.norm(VR5 @ co - v) / max(np.linalg.norm(v), 1e-300)
        vmax, xmax, g1, _ = search(co, starts, +1); vmin, xmin, g2, _ = search(co, starts, -1)
        sc = max(abs(vmax - vmin), 1e-300)
        where = 'MAX (helps)' if abs(v[iD5] - vmax) < 1e-7 * sc else ('MIN (hurts)' if abs(v[iD5] - vmin) < 1e-7 * sc else 'neither')
        rel = (v[iD5] - v[rnd].mean()) / K16 / (D1[iD5] - D1[rnd].mean())
        summary[k] = dict(co=co, vmax=vmax, vmin=vmin, xmax=xmax, xmin=xmin, where=where)
        print(f'{k:38s} {v[iD5]:11.5f} {v[rnd].mean():11.5f} {v[rnd].std():10.5f} | {rel:+33.5f} {v[rnd].std() / K16 / D1[rnd].std():10.5f} | '
              f'{vmax:11.5f} {vmin:11.5f}  {where}   [5-invariant fit residual {res:.0e}]')
        if where != 'MAX (helps)' and not k.startswith('part_') and k not in ('l1g4', 'l1y4'):
            print(f'      max at: {T.fmt(C, xmax)}')
        if where == 'neither' and not k.startswith('part_'):
            print(f'      min at: {T.fmt(C, xmin)}')
    print('\nD5 minus named direction X, each two-loop piece divided by 16pi^2 and by the one-loop difference D1(D5) - D1(X) (i.e. relative change of D5\'s lead):')
    cols = ['g6', 'g4y2', 'g2y4', 'y6', 'U (sum unprotected)', 'l1g4', 'l1y4']
    print(f"    {'X':42s} " + ' '.join(f'{c[:10]:>10s}' for c in cols) + '   (l1g4, l1y4 are per unit lambda_N)')
    for i in named:
        if i == iD5: continue
        dd = D1[iD5] - D1[i]
        print(f'    {names[i]:42s} ' + ' '.join(f'{(pc[c][iD5] - pc[c][i]) / K16 / dd:+10.5f}' for c in cols))
    # total one-loop + two-loop direction-dependent part on the Delta_R sphere: is D5 its global maximum?
    print('\ntotal direction-dependent beta on the Delta_R sphere, D1/16pi^2 + W2(lam)/(16pi^2)^2: global maximum')
    for lam in (0.0, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0):
        tot = D1 / K16 + (lam * (pc['l1g4'] + pc['l1y4']) + pc['U (sum unprotected)']) / K16 ** 2
        co, *_ = np.linalg.lstsq(VR5, tot, rcond=None)
        vmax, xmax, g1, vals = search(co, starts, +1)
        sc = tot.max() - tot.min()
        second = np.sort(vals[vals < vmax - 1e-6 * sc])[-1] if np.any(vals < vmax - 1e-6 * sc) else float('nan')
        only1 = (D1[iD5] / K16 - np.sort(D1)[-1] / K16)
        print(f'   lam {lam:5.2f}: max {vmax:.6e}, at D5 {tot[iD5]:.6e} -> D5 is the global max: {abs(vmax - tot[iD5]) < 1e-7 * sc}; '
              f'next-best local max found {second:.6e} (lead {(vmax - second):.3e}; one-loop-only D5 value {D1[iD5] / K16:.6e})')
print(f'\ndone in {time.time() - t0:.0f} s')
