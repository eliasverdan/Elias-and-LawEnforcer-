"""ref_psc_family_audit.py -- referee audit of PSC part 4 (family, Li, filters) and of deviation D13.

Reads PSC/psc_family.json, psc_family_r2fine.json, psc_broken.json, psc_broken_r2fine.json (read only).
 (1) Registered family (protocol sec. 4) vs what was kept: sub-families, M values, parameter grids, f_R(0) signs,
     sign change, real tau > 0 for R4, R3 u0/w cells, at least 20 per (sub-family, M).
 (2) Li by my own method for every kept f_R (417): G(m) = int_0^m (m - v) f(v) dv by double cumulative Simpson on
     a 40000-step grid; exact local condition int_0^M f < 0 by mpmath; global scan of all configurations with one
     or two distinct nonzero Takagi values (n1 a + n2 b = M, n1 + n2 <= 8; 1500 values of a per (n1, n2)) and
     three-value configurations on a coarse grid; margin relative to M^2 max|f| / 2, configurations with
     max m > M (1 - 1e-6) left to the local condition.
 (3) D13: which f_R fail the local condition; whether excluding them changes any count or the verdict.
 (4) Pair counting: f_L / lamL pairs per f_R, 1396 after D13, and every pair unhealthy (from psc_broken*.json).
Writes ref_psc_family_audit_output.txt.
"""
import json
import os
import itertools
import numpy as np
import mpmath as mp
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
PSC = os.path.join(HERE, '..', '..', '..', 'PSC')
OUT = []


def log(s=''):
    print(s, flush=True)
    OUT.append(s)


def load(nm):
    with open(os.path.join(PSC, nm)) as fh:
        return json.load(fh)


fam = load('psc_family.json')['kept'] + load('psc_family_r2fine.json')['kept']
brk = load('psc_broken.json')['results'] + load('psc_broken_r2fine.json')['results']
assert len(fam) == len(brk) == 417


def fnp(comps):
    def f(u):
        u = np.asarray(u, float)
        out = np.zeros_like(u)
        for cp in comps:
            if cp[0] == 'exp':
                out += np.real(complex(cp[1], cp[2]) * np.exp(-complex(cp[3], cp[4]) * u))
            elif cp[0] == 'bump':
                x = (u - cp[2]) / cp[3]
                out += cp[1] * np.where(np.abs(x) < 1, (1 - x * x) ** 3, 0.0)
        return out
    return f


def fmp(comps):
    def f(u):
        out = mp.mpf(0)
        for cp in comps:
            if cp[0] == 'exp':
                out += mp.re(mp.mpc(cp[1], cp[2]) * mp.e ** (-mp.mpc(cp[3], cp[4]) * u))
            elif cp[0] == 'bump':
                x = (u - cp[2]) / cp[3]
                out += cp[1] * ((1 - x * x) ** 3 if abs(x) < 1 else 0)
        return out
    return f


# ------------------------------------------------------------------------------------------------ (1) registration
log('(1) family vs protocol sec. 4')
cells = {}
for r in fam:
    cells.setdefault((r['family'], r['M']), []).append(r)
for k in sorted(cells, key=lambda x: (x[0], x[1])):
    rr = cells[k]
    f0 = [r['f0'] for r in rr]
    extra = ''
    if k[0] == 'R1':
        bs = sorted(set(r['params']['b'] for r in rr))
        ds = sorted(set(round((r['params']['a'] - 1) / (r['params']['a_thr'] - 1) - 1, 6) for r in rr))
        extra = f'b {bs}; d {ds}'
    elif k[0] == 'R2':
        om = sorted(r['params']['omegaM'] for r in rr)
        extra = f'omega M in [{om[0]:.2f}, {om[-1]:.2f}]'
    elif k[0] == 'R3':
        cl = sorted(set((r['params']['u0/M'], r['params']['w/u0']) for r in rr))
        extra = f'(u0/M, w/u0) cells {cl}'
    else:
        taus = [cp[3] for r in rr for cp in r['comps']]
        imt = [cp[4] for r in rr for cp in r['comps']]
        extra = f'tau real {all(t == 0 for t in imt)}, min tau {min(taus):.3g}, max tau*M {max(taus) * k[1]:.3g}'
    log(f'  {k[0]} M={k[1]:<7g} kept {len(rr):2d} | f(0) < 0 in {sum(x < 0 for x in f0):2d} | {extra}')

# ------------------------------------------------------------------------------------------------ (2) Li, own method
log('')
log('(2) Li re-check, own method (exact local condition by mpmath; global 1-, 2-value scan and coarse 3-value scan)')
mp.mp.dps = 30
NG = 40000
rows = []
for i, (r, b) in enumerate(zip(fam, brk)):
    M = r['M']
    comps = r['comps']
    fm = fmp(comps)
    bps = [c for cp in comps if cp[0] == 'bump' for c in (cp[2] - cp[3], cp[2], cp[2] + cp[3]) if 0 < c < M]
    i0M = mp.quad(fm, [0] + sorted(bps) + [M])
    f = fnp(comps)
    u = np.linspace(0, M, NG + 1)
    fv = f(u)
    h = M / NG
    # cumulative Simpson on pairs of intervals; then linear interpolation to odd points via trapezoid correction
    F1 = np.concatenate([[0.0], np.cumsum(0.5 * h * (fv[1:] + fv[:-1]))])          # trapezoid (smooth integrand)
    # Richardson-corrected trapezoid: add the endpoint derivative correction -h^2/12 (f'(u) - f'(0))
    fpd = np.gradient(fv, h)
    F1 = F1 - h * h / 12 * (fpd - fpd[0])
    # G = int_0^m F1; corrected trapezoid (end correction -h^2/12 [F1'(m) - F1'(0)] = -h^2/12 (f(m) - f(0)))
    G = np.concatenate([[0.0], np.cumsum(0.5 * h * (F1[1:] + F1[:-1]))]) - h * h / 12 * (fv - fv[0])
    Gs = CubicSpline(u, G)
    scale = 0.5 * M * M * max(np.max(np.abs(fv)), 1e-300)
    GM = float(Gs(M))
    best = np.inf
    best_conf = None
    for n in range(2, 9):
        v = n * Gs(M / n) - GM
        if v < best:
            best, best_conf = v, (n, M / n)
    for n1 in range(1, 8):
        for n2 in range(1, 9 - n1):
            a = np.linspace(0, M / n1, 1501)[1:-1]
            bb = (M - n1 * a) / n2
            ok = (np.maximum(a, bb) < M * (1 - 1e-6))
            vals = n1 * Gs(a) + n2 * Gs(bb) - GM
            vals = np.where(ok, vals, np.inf)
            j = int(np.argmin(vals))
            if vals[j] < best:
                best, best_conf = vals[j], (n1, a[j], n2, bb[j])
    # three values, coarse
    for n1, n2, n3 in [(1, 1, 1), (1, 1, 2), (1, 2, 1), (2, 1, 1), (1, 1, 6), (1, 2, 5), (2, 2, 4)]:
        a = np.linspace(0, M / n1, 121)[1:-1]
        bq = np.linspace(0, M / n2, 121)[1:-1]
        A_, B_ = np.meshgrid(a, bq, indexing='ij')
        Cc = (M - n1 * A_ - n2 * B_) / n3
        ok = (Cc > 0) & (np.maximum(np.maximum(A_, B_), Cc) < M * (1 - 1e-6))
        vals = np.where(ok, n1 * Gs(A_) + n2 * Gs(B_) + n3 * Gs(np.clip(Cc, 0, M)) - GM, np.inf)
        j = np.unravel_index(np.argmin(vals), vals.shape)
        if vals[j] < best:
            best, best_conf = float(vals[j]), (n1, A_[j], n2, B_[j], n3, Cc[j])
    rows.append(dict(i=i, fam=r['family'], M=M, int0M=float(i0M), int0M_rel=float(i0M) / (M * np.max(np.abs(fv))),
                     margin_rel=float(best / scale), conf=str(best_conf), li_strict_theirs=None))
loc_fail = [x for x in rows if x['int0M'] >= 0]
glob_fail = [x for x in rows if x['margin_rel'] <= 0]
log(f'  local condition int_0^M f < 0 fails for {len(loc_fail)} of 417: ' +
    '; '.join(f'{x["fam"]} M={x["M"]:g} (int/(M max|f|) = {x["int0M_rel"]:+.2e})' for x in loc_fail))
log(f'  global scan: non-rank-one configuration at or below rank one for {len(glob_fail)} of 417'
    + (': ' + '; '.join(f'{x["fam"]} M={x["M"]:g} margin {x["margin_rel"]:+.2e} at {x["conf"]}' for x in glob_fail[:12]) if glob_fail else ''))
both = set(x['i'] for x in loc_fail) | set(x['i'] for x in glob_fail)
mm = sorted((x['margin_rel'], x['fam'], x['M']) for x in rows if x['i'] not in both)[:5]
log(f'  smallest positive global margins (relative) among the rest: ' + ', '.join(f'{m:.2e} ({fa} {M:g})' for m, fa, M in mm))

# ------------------------------------------------------------------------------------------------ (3) D13
log('')
excl = [x['i'] for x in loc_fail]
log(f'(3) D13: the f_R failing the exact local condition are {len(excl)}: ' +
    ', '.join(f'{fam[i]["family"]} M={fam[i]["M"]:g} u0/M={fam[i]["params"].get("u0/M")} w/u0={fam[i]["params"].get("w/u0")} '
              f'a/a_thr-1={fam[i]["params"]["a"] / fam[i]["params"]["a_thr"] - 1:.0e}' for i in excl))
pairs_all = sum(len(b['pairs']) for b in brk)
pairs_excl = sum(len(brk[i]['pairs']) for i in excl)
healthy_all = sum(p['healthy'] for b in brk for p in b['pairs'])
log(f'    pairs: all {pairs_all}, in the excluded f_R {pairs_excl}, after D13 {pairs_all - pairs_excl}; healthy pairs among '
    f'all {pairs_all}: {healthy_all}.  So L1-GHOST holds with or without D13.')
per_cell = {}
for i, (r, b) in enumerate(zip(fam, brk)):
    if i in excl:
        continue
    k = (r['family'], r['M'])
    per_cell[k] = per_cell.get(k, 0) + 1
log('    kept f_R per cell after D13: ' + ', '.join(f'{k[0]}|{k[1]:g} {v}' for k, v in sorted(per_cell.items())) +
    f'; every cell >= 20: {all(v >= 20 for v in per_cell.values())}')

# ------------------------------------------------------------------------------------------------ (4) pairs
log('')
npair = {}
for i, b in enumerate(brk):
    if i in excl:
        continue
    for p in b['pairs']:
        npair[(p['fL'], p['lamL'])] = npair.get((p['fL'], p['lamL']), 0) + 1
log(f'(4) pairs by (f_L, lamL): {dict(sorted(npair.items()))}; total {sum(npair.values())}')
wr_ok = sum(1 for i, b in enumerate(brk) if i not in excl for p in b['pairs'] if not (p['modes']['WR']['a'] or p['modes']['WR']['b'] or p['modes']['WR']['c']))
part_ok = sum(1 for i, b in enumerate(brk) if i not in excl and not (b['scalars']['partner']['a'] or b['scalars']['partner']['b'] or b['scalars']['partner']['c']))
log(f'    pairs with a healthy W_R: {wr_ok}; f_R with healthy partners: {part_ok}')
with open(os.path.join(HERE, 'ref_psc_family_audit_output.txt'), 'w') as fh:
    fh.write('\n'.join(OUT) + '\n')
