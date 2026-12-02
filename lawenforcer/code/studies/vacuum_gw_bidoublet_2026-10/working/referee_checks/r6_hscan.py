"""Referee check r6: where the D5 point of case (b) turns H-unstable as the declared bidoublet mass grows (the upper end
of the window that P2 does not compute), with the referee's own potential: the D5 radial minimum refined by brentq on
the own dV/ds, the own H and phi Hessians, and the H eigenvalues counted after projecting out the gauge-orbit tangent
space (span of th_X x), so that Goldstone modes cannot pass for instabilities. mphi^2 = m_sc 2^(j/2), j = 0, 1, ...
up to the window's top; then a bisection of the first unstable step to a ratio of 1.05.
Usage: python r6_hscan.py <kappa>[,<kappa>...] > r6_hscan_output.txt
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import json
import time
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '3')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W.parents[1]/'vacuum_gw_2026-10'/'working'))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
sys.path.insert(0, str(HERE))
import r_own as RO  # noqa: E402
import r_search as RS  # noqa: E402

SCR = pathlib.Path(str(_REPO / "scratch/bd_tensors"))
T0 = time.time()


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


R = json.loads((W/'bd_run1.json').read_text(encoding='utf-8'))
P6 = np.zeros((80, 80))
for B_ in range(72):
    Hm = RO.HB[B_].reshape(4, 2, 4, 2)
    P6[:72, B_] = RO.q_of(((Hm - Hm.transpose(2, 1, 0, 3))/2).reshape(8, 8))
PH = np.zeros((80, 80))
PH[:72, :72] = np.eye(72)
P10, Pphi = PH - P6, np.eye(80) - PH
QD5 = RO.q_of(RS.unitH(RS.NAMED_H['D5']))
ND5 = np.concatenate([QD5, np.zeros(8)])/np.sqrt(2)
OUT = {}
for kap in [float(k) for k in sys.argv[1].split(',')]:
    b = R['T2'][f'{kap:.6f}']['b']
    f_ = SCR/f'bd_lam_tD5_{kap:.6f}.npz'
    Z = np.load(f_ if f_.exists() else SCR.parent/'bd_referee'/f'ref_lam_tD5_{kap:.6f}.npz')   # r9's rebuilt states
    yM, yD, _ = RO.couplings_of(Z['Y'])
    t, u, g = float(Z['t']), Z['m'], Z['g']
    mu = float(np.exp(t))
    L = RO.Own(Z['lam'], yM, yD, g, t).L
    del Z

    def point(mp):
        p = RO.Own(None, yM, yD, g, t, M2=mp*(u[0]*P10 + u[1]*P6 + u[2]*Pphi), L=L)
        r = RS.radial(p, ND5, mu)
        dV = lambda s: float(p(s*ND5)[1] @ ND5)  # noqa: E731
        a_, b_ = r['s']*0.98, r['s']*1.02
        s = brentq(dV, a_, b_, xtol=1e-15*b_, rtol=1e-15) if dV(a_) < 0 < dV(b_) else r['s']
        x = s*ND5
        Hh = p.hess_block(x, list(range(72)))
        T = np.array([(RO.TH[X] @ x)[:72] for X in range(21)]).T          # orbit tangents (H part; phi = 0 here)
        Uo, so, _ = np.linalg.svd(T, full_matrices=False)
        Uo = Uo[:, so > 1e-10*so.max()]
        Pp = np.eye(72) - Uo @ Uo.T
        eh = np.linalg.eigvalsh(Pp @ Hh @ Pp)
        eall = np.linalg.eigvalsh(Hh)
        tol = 1e-8*np.max(np.abs(eall))
        nzero_expected = Uo.shape[1]
        # the projected spectrum has nzero_expected exact zeros; count negatives beyond them
        neg = int(np.sum(eh < -tol))
        ep = np.linalg.eigvalsh(p.hess_block(x, list(range(72, 80))))
        return dict(mphi2=mp, rho=s/np.sqrt(2), depth=float(p(x)[0] - p.V0), dVds=dV(s), H_neg_raw=int(np.sum(eall < -tol)),
                    H_neg_proj=neg, H_min_proj=float(eh[0]), n_orbit=int(nzero_expected), phi_min=float(ep[0]),
                    term=float(mp*u[0]*(s/np.sqrt(2))**2))
    m_sc, top = b['m_sc'], b['window'][1]
    log(f'kappa {kap}: m_sc {m_sc:.5e}, window top {top:.4g}; u(t_D5) {np.round(u, 5).tolist()}')
    rows = []
    j = 0
    first_bad = last_good = None
    while True:
        mp = m_sc*2**(j/2)
        if mp > top*(1 + 1e-12):
            break
        r = point(mp)
        rows.append(r)
        log(f'  mphi2 {mp:.4e} ({mp/m_sc:8.2f} m_sc): rho {r["rho"]:.5e} depth {r["depth"]:+.4e} |dV/ds| {abs(r["dVds"]):.1e}; '
            f'phi min {r["phi_min"]:+.3e}; H negative (raw {r["H_neg_raw"]}, orbit-projected {r["H_neg_proj"]}, '
            f'{r["n_orbit"]} orbit directions), projected H min {r["H_min_proj"]:+.3e}; term/depth {r["term"]/r["depth"]:.2f}')
        if r['H_neg_proj'] > 0 and first_bad is None:
            first_bad = mp
            break
        last_good = mp
        j += 1
    if first_bad is not None and last_good is not None:
        lo, hi = last_good, first_bad
        while hi/lo > 1.05:
            mid = (lo*hi)**0.5
            r = point(mid)
            log(f'  bisect {mid:.4e} ({mid/m_sc:.2f} m_sc): H negative (projected) {r["H_neg_proj"]}, projected H min '
                f'{r["H_min_proj"]:+.3e}')
            if r['H_neg_proj'] > 0:
                hi = mid
            else:
                lo = mid
        log(f'  kappa {kap}: D5 H-stable up to {lo:.4e} ({lo/m_sc:.2f} m_sc), unstable from {hi:.4e} ({hi/m_sc:.2f} m_sc)')
        OUT[f'{kap}'] = dict(stable_to=lo, unstable_from=hi, m_sc=m_sc, rows=rows)
    else:
        log(f'  kappa {kap}: no H instability up to {rows[-1]["mphi2"] if rows else None} (window top {top})')
        OUT[f'{kap}'] = dict(stable_to=(rows[-1]['mphi2'] if rows else None), unstable_from=None, m_sc=m_sc, rows=rows)
    (HERE/'r6_hscan.json').write_text(json.dumps(OUT, indent=1), encoding='utf-8')
    del L
log('done')
