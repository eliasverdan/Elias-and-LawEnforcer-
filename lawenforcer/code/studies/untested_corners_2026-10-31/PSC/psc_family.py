"""psc_family.py -- Test PSC part 4: the registered cutoff family, the Li check, C4, the symmetric-phase filter.

Li(V; M) (COMMON sec. 3): the fixed-norm global minimum of V = sum_k F_R(m_k) (lem:density; the H-dependence at
phi = 0 is the R block only) lies on the rank-one stratum.  Using sum_k m_k = M, V = const + sum_k Gred(m_k),
Gred(m) = int_0^m (m-v) f(v) dv (cancellation-free).  Checked by (i) an exact dynamic programme over the simplex
on a 600-step grid (global on the grid), (ii) reference points (S8, two, three, four equal values, (M-eps, eps)),
(iii) a 200-start continuous multistart (exponentiated gradient on the simplex = the Takagi values on the unit
sphere of the arena; seed 31120).  The reduction to the simplex is exact (lem:density: V depends on H only through
the Takagi values, and the arena sphere maps onto the simplex).
C4: every kept f_R has pi_fR < 0 somewhere on (0, 4M] (thm:lock).
Filter: (f_L, f_R) kept if for some lamL in {1,2,4,8,16,64} the gluon, SU(2)_L and U(1)_Y symmetric-phase form
factors lamL pi_fL w^L + pi_fR w^R (weights from the traces, C1) are >= 0 on [0, 400 M].
Run: python psc_family.py   (writes psc_family_output.txt, psc_family.json)
"""
import sys
import os
import json
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from psc_common import *  # noqa

LOG = []


def log(s=''):
    print(s, flush=True)
    LOG.append(s)


T0 = time.time()
md = build_model(31101)
d5 = d5_data(md)
iT = md['iT']
WRb = np.real(np.einsum('ij,ajk,bki->ab', d5['PRb'], iT, iT))
WLb = np.real(np.einsum('ij,ajk,bki->ab', d5['PLb'], iT, iT))
# unbroken classes: gluon (idx 0), SU(2)_L (idx 8), U(1)_Y (idx 11)
WGT = {'gluon': (WLb[0, 0], WRb[0, 0]), 'SU2L': (WLb[8, 8], WRb[8, 8]), 'U1Y': (WLb[11, 11], WRb[11, 11])}
log('symmetric-phase weights (w^L, w^R) from the traces: ' + ', '.join(f'{k} ({v[0]:.4f}, {v[1]:.4f})' for k, v in WGT.items()))
LAMS = [1, 2, 4, 8, 16, 64]
FL = {'exp': cut_exp(), 'cm3': cut_cm3()}
MSEED = 31120


# ------------------------------------------------------------------------------------------------ Li machinery
def dp_margin(cut, M, N=600):
    m = np.linspace(0.0, M, N + 1)
    Gv = np.real(cut.Gred(m))
    Gv[0] = 0.0
    J = np.arange(N + 1)
    D = J[:, None] - J[None, :]
    valid = D >= 0
    best = Gv.copy()
    bests = {1: best}
    for k in range(2, 9):
        mat = np.where(valid, best[np.clip(D, 0, N)] + Gv[None, :], np.inf)
        best = mat.min(axis=1)
        bests[k] = best
    non1 = np.min(Gv[1:N] + bests[7][N - np.arange(1, N)])
    scale = 0.5 * M * M * max(np.max(np.abs(cut.f(np.linspace(0, M, 201)))), 1e-300)
    return (non1 - Gv[N]) / scale


def ref_margins(cut, M):
    W1 = float(cut.Gred(M))
    scale = 0.5 * M * M * max(np.max(np.abs(cut.f(np.linspace(0, M, 201)))), 1e-300)
    out = {}
    for nm, conf in (('S8', [M / 8] * 8), ('2eq', [M / 2] * 2), ('3eq', [M / 3] * 3), ('4eq', [M / 4] * 4),
                     ('M-eps,eps', [M * (1 - 1e-3), M * 1e-3])):
        out[nm] = (float(np.sum(cut.Gred(np.array(conf)))) - W1) / scale
    return out


def multistart(cut, M, nstart=200, iters=1500, seed=MSEED):
    rng = np.random.default_rng(seed)
    X = rng.dirichlet(np.ones(8), size=nstart) * M
    W1 = float(cut.Gred(M))
    scale = 0.5 * M * M * max(np.max(np.abs(cut.f(np.linspace(0, M, 201)))), 1e-300)
    gsc = M * max(np.max(np.abs(cut.f(np.linspace(0, M, 201)))), 1e-300)
    for it in range(iters):
        g = np.real(cut.dGred(X)) / gsc
        eta = 2.0 if it < iters // 2 else 0.5
        X = X * np.exp(-eta * (g - g.min(axis=1, keepdims=True)))
        X = np.maximum(X, 1e-300)
        X = X / X.sum(axis=1, keepdims=True) * M
    W = np.sum(np.real(cut.Gred(X)), axis=1)
    rank1 = X.max(axis=1) > M * (1 - 1e-3)
    marg = (W - W1) / scale
    non1 = marg[~rank1]
    return dict(n_rank1=int(rank1.sum()), min_non1=float(non1.min()) if non1.size else None,
                min_all=float(marg.min()))


def li_full(cut, M):
    dpm = dp_margin(cut, M)
    rm = ref_margins(cut, M)
    ms = multistart(cut, M)
    ok = dpm > 1e-10 and min(rm.values()) > 1e-10 and (ms['min_non1'] is None or ms['min_non1'] > 1e-10) \
        and ms['min_all'] > -1e-10
    return ok, dict(dp=dpm, ref=rm, ms=ms)


def threshold(make, M, lo=None, hi=None, nb=60):
    """smallest parameter a with Li on the DP grid, Li monotone in a; make(a) -> cutoff."""
    a = hi if hi is not None else 1.0
    tries = 0
    while dp_margin(make(a), M) <= 1e-10:
        a *= 2.0
        tries += 1
        if a > 1e9:
            return None, tries
    hi = a
    lo = lo if lo is not None else 0.0
    for _ in range(nb):
        mid = 0.5 * (lo + hi)
        if dp_margin(make(mid), M) > 1e-10:
            hi = mid
        else:
            lo = mid
    return hi, tries


# ------------------------------------------------------------------------------------------------ filter and C4
def qgrid_filter(M):
    return np.concatenate([[0.0], np.logspace(np.log10(1e-4 * M), np.log10(400 * M), 1200)])


PIL_CACHE = {}


def piL(name, M):
    key = (name, M)
    if key not in PIL_CACHE:
        qs = qgrid_filter(M)
        p = pi_f(FL[name], qs)
        p[0] = 2.0 / 3.0 * float(FL[name].f(0.0))
        PIL_CACHE[key] = p
    return PIL_CACHE[key]


def filt(cutR, M):
    qs = qgrid_filter(M)
    pR = pi_f(cutR, qs)
    pR[0] = 2.0 / 3.0 * float(cutR.f(0.0))
    q4 = np.linspace(4 * M / 4000, 4 * M, 4000)
    p4 = pi_f(cutR, q4)
    c4_min = float(p4.min())
    c4_qmin = float(q4[np.argmin(p4)])
    out = {}
    for nm in FL:
        pL = piL(nm, M)
        res = {}
        lam_min = None
        for lam in LAMS:
            worst = np.inf
            qhold = qs[-1]
            ok = True
            for cls, (wl, wr) in WGT.items():
                ff = lam * pL * wl + pR * wr
                bad = np.where(ff < -1e-13 * np.max(np.abs(ff)))[0]
                if bad.size:
                    ok = False
                    qhold = min(qhold, qs[bad[0] - 1] if bad[0] > 0 else 0.0)
                worst = min(worst, float(np.min(ff)))
            res[lam] = dict(ok=ok, q_hold=float(qhold))
            if ok and lam_min is None:
                lam_min = lam
        out[nm] = dict(lam_min=lam_min, by_lam=res)
    return out, c4_min, c4_qmin, float(pR.min()), float(qs[np.argmin(pR)])


def comps_json(cut):
    out = []
    for cp in cut.comps:
        if cp[0] == 'exp':
            out.append(['exp', float(np.real(cp[1])), float(np.imag(cp[1])), float(np.real(cp[2])), float(np.imag(cp[2]))])
        elif cp[0] == 'cm3':
            out.append(['cm3', float(cp[1])])
        else:
            out.append(['bump', float(cp[1]), float(cp[2]), float(cp[3])])
    return out


def sign_changing(cut):
    u = np.concatenate([[0.0], np.logspace(-9, 3, 4000)])
    v = cut.f(u)
    return bool(np.any(v > 0) and np.any(v < 0))


# ------------------------------------------------------------------------------------------------ families
KEPT = []
SUMMARY = {}


def process(fam, M, cands, note=''):
    """cands: list of (cutoff, params).  Li check, C4, filter.  Keep all Li ones (cap 30, evenly spread)."""
    li_ok = []
    for cut, prm in cands:
        if not sign_changing(cut):
            continue
        if dp_margin(cut, M) <= 1e-10:
            continue
        li_ok.append((cut, prm))
    n_dp = len(li_ok)
    if len(li_ok) > 30:
        idx = np.unique(np.round(np.linspace(0, len(li_ok) - 1, 30)).astype(int))
        li_ok = [li_ok[i] for i in idx]
    kept = []
    for cut, prm in li_ok:
        ok, det = li_full(cut, M)
        if not ok:
            continue
        fr, c4m, c4q, pmin, pq = filt(cut, M)
        rec = dict(family=fam, M=M, params=prm, comps=comps_json(cut), f0=float(cut.f(0.0)),
                   int0M=float(cut.fint(0.0, M)), li=det, c4_min_pi=c4m, c4_q=c4q, c4_ok=bool(c4m < 0),
                   pi_min_400M=pmin, pi_qmin=pq, filter=fr)
        kept.append(rec)
    npass = {nm: sum(1 for r in kept if r['filter'][nm]['lam_min'] is not None) for nm in FL}
    lmins = {nm: sorted(set(r['filter'][nm]['lam_min'] for r in kept if r['filter'][nm]['lam_min'] is not None)) for nm in FL}
    c4all = all(r['c4_ok'] for r in kept)
    f0neg = sum(1 for r in kept if r['f0'] < 0)
    log(f'{fam} M={M:g}: candidates {len(cands)}, Li on DP grid {n_dp}, kept (full Li check) {len(kept)}; '
        f'f_R(0)<0 in {f0neg}; C4 (pi_fR<0 on (0,4M]) {"all" if c4all else "NOT all"}; filter pass '
        f'f_L=exp {npass["exp"]} (lamL {lmins["exp"]}), f_L=cm3 {npass["cm3"]} (lamL {lmins["cm3"]}) {note}')
    SUMMARY[f'{fam}|{M:g}'] = dict(candidates=len(cands), li_dp=n_dp, kept=len(kept), f0_negative=f0neg, c4_all=c4all,
                                   pass_exp=npass['exp'], pass_cm3=npass['cm3'], lam_exp=lmins['exp'],
                                   lam_cm3=lmins['cm3'], note=note)
    KEPT.extend(kept)
    return kept


MODE = sys.argv[1] if len(sys.argv) > 1 else 'main'
SUFFIX = '' if MODE == 'main' else '_' + MODE
if MODE == 'r2fine':
    # refinement of R2 (main grid step 0.1 in omega M found 18/18/19 < 20): midpoints of the main grid inside the
    # rank-one windows found there, omega M in [4.35, 6.35] and [12.05, 12.65]
    for M in (3e-4, 1e-2, 0.3):
        cands = []
        for c in np.concatenate([np.arange(4.35, 6.36, 0.1), np.arange(12.05, 12.66, 0.1)]):
            om = c / M
            cands.append((Cutoff([('exp', 1.0, complex(1.0, -om))], 'R2', {'omega': om, 'omegaM': c}), {'omega': om, 'omegaM': c}))
        process('R2', M, cands, note='(refinement: midpoints of the main grid)')

# R1: f = e^{-u} - a e^{-b u}
for M in ((1e-6, 3e-4, 1e-2, 0.3) if MODE == 'main' else ()):
    cands = []
    notes = []
    for b in (2.0, 5.0, 20.0):
        def mk(a, b=b):
            return Cutoff([('exp', 1.0, 1.0), ('exp', -a, b)], 'R1', {'a': a, 'b': b})
        athr, _ = threshold(mk, M, lo=0.0, hi=1.0)
        notes.append(f'b={b:g}: a_thr={athr:.8g}')
        for d in (1e-3, 0.03, 0.1, 0.2, 0.3, 0.5, 1.0, 3.0, 10.0, 100.0):
            a = 1 + (athr - 1) * (1 + d) if athr > 1 else athr * (1 + d)
            cands.append((mk(a), {'a': a, 'b': b, 'a_thr': athr}))
    process('R1', M, cands, note='; '.join(notes))

# R2: f = e^{-u} cos(omega u), omega = c/M
for M in ((3e-4, 1e-2, 0.3) if MODE == 'main' else ()):
    cands = []
    for c in np.linspace(0.5, 13.0, 126):
        om = c / M
        cands.append((Cutoff([('exp', 1.0, complex(1.0, -om))], 'R2', {'omega': om, 'omegaM': c}), {'omega': om, 'omegaM': c}))
    process('R2', M, cands)

# R3: f = e^{-u} - a B((u-u0)/w)
for M in ((1e-6, 3e-4, 1e-2, 0.3) if MODE == 'main' else ()):
    cands = []
    notes = []
    for uf in (0.5, 1.0, 2.0):
        for wf in (0.25, 0.5):
            u0, w = uf * M, wf * uf * M

            def mk(a, u0=u0, w=w):
                return Cutoff([('exp', 1.0, 1.0), ('bump', -a, u0, w)], 'R3', {'a': a, 'u0': u0, 'w': w})
            athr, tries = threshold(mk, M, lo=0.0, hi=1.0)
            if athr is None:
                notes.append(f'u0={uf:g}M,w={wf:g}u0: no a <= 1e9 prefers rank one ({tries} doublings)')
                continue
            notes.append(f'u0={uf:g}M,w={wf:g}u0: a_thr={athr:.6g}')
            for d in (1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0):
                a = athr * (1 + d)
                cands.append((mk(a), {'a': a, 'u0/M': uf, 'w/u0': wf, 'a_thr': athr}))
    process('R3', M, cands, note='; '.join(notes))

# R4: random signed sums of three exponentials, real tau
for M, seed in (((3e-4, 31111), (1e-2, 31112), (0.3, 31113)) if MODE == 'main' else ()):
    rng = np.random.default_rng(seed)
    cands = []
    ntry = 0
    nli = 0
    while ntry < 4000 and nli < 40:
        ntry += 1
        c = rng.normal(size=3)
        c = c / np.max(np.abs(c))
        tau = np.exp(rng.uniform(np.log(0.2), np.log(20.0 / M), 3))
        cut = Cutoff([('exp', float(c[i]), float(tau[i])) for i in range(3)], 'R4', {'c': list(c), 'tau': list(tau)})
        if not sign_changing(cut):
            continue
        if dp_margin(cut, M) > 1e-10:
            nli += 1
            cands.append((cut, {'c': [float(x) for x in c], 'tau': [float(x) for x in tau]}))
    process('R4', M, cands, note=f'(draws {ntry}, sign-changing and Li on DP grid {nli}; seed {seed})')

log('')
log(f'TOTAL kept f_R: {len(KEPT)}; C4 holds for all kept: {all(r["c4_ok"] for r in KEPT)}; '
    f'pairs passing the filter: f_L=exp {sum(1 for r in KEPT if r["filter"]["exp"]["lam_min"] is not None)}, '
    f'f_L=cm3 {sum(1 for r in KEPT if r["filter"]["cm3"]["lam_min"] is not None)}   ({time.time() - T0:.0f} s)')
with open(os.path.join(HERE, 'psc_family_output' + SUFFIX + '.txt'), 'w') as fh:
    fh.write('\n'.join(LOG) + '\n')
with open(os.path.join(HERE, 'psc_family' + SUFFIX + '.json'), 'w') as fh:
    json.dump(dict(kept=KEPT, summary=SUMMARY, weights={k: list(v) for k, v in WGT.items()}), fh, indent=0, default=float)
