"""Test TS-N2, supplementary controls on the machinery (they cannot change the word).
 S1. the first flat direction by the generic search (bisection with the 75-start minimisation over the stored
     trajectory, no use of the NEUTRAL point) against the tracked NEUTRAL root, at 8 grid points.
 S2. dependence of the one-loop Hessian on the finite-difference step (h = 5e-4, 2e-3, 8e-3 times v) at 3 points,
     among them points where delta_R^{++} comes out tachyonic at one loop.
 S3. the scale mu at which the one-loop potential is evaluated: v and M_WR from mu = mu* e^{s}, s in {-0.5, 0, 0.5, 1}
     with V/phi^4 = lam(mu) + A(mu) + 2 B(mu) ln(phi/mu) (W1's gw_check, method 2), at 3 points; and the one-loop
     masses of delta_R^{++}, Delta_L and the doublets from the Hessian at that mu.
Usage: python tsn2_supp.py > tsn2_supp_run2_output.txt   (run 1 stopped with a KeyError at the 6th S1 point:
   from the default start L = 8 that lam_N = 0.6 point has its zero at t = -12.46, below the cut-off -12)
"""
import math
import sys
import time

import numpy as np

import lr_model as lr
from tsn2_engine import Engine, rk4_step
import tsn2_flow as fl

E = Engine()
N = 20
print('python', sys.version.split()[0], 'numpy', np.__version__)
t0 = time.time()

def solve(mR, lN, p, f, ym):
    r = fl.solve_point(E, mR, lN, p, f, ym, with_loop=False, verify=False)
    if 'L' not in r or r.get('status') != 'ok':
        print(' solve_point from the default start L = 8 gave: %s %s; retried from L = 14' % (r.get('status'), r.get('hist', '')))
        r = fl.solve_point(E, mR, lN, p, f, ym, L0=14.0, with_loop=False, verify=False)
    y0, sm = fl.start_state(E, mR, p, f, ym)
    yL = E.run_gy(y0, r['L']); rd = fl.run_down(E, yL, lN * E.cN, r['L'])
    return r, rd

print('\n===== S1: generic first-flat search against the tracked NEUTRAL root =====')
for args in ((3.162e13, 0.1, 'S', 0.0, '0'), (3.162e13, 0.1, 'D', 0.8, 'ht'), (3.236e10, 0.03, 'D', 0.8, 'ht'),
             (3.236e10, 0.3, 'S', 0.5, '0'), (1e8, 0.01, 'D', 0.6, 'ht'), (1e12, 0.6, 'D', 0.8, 'ht'),
             (3.162e13, 0.003, 'D', 0.8, '0'), (1e8, 0.003, 'S', 0.4, '0.01')):
    r, rd = solve(*args)
    ys = rd['ystar']
    ybelow = rk4_step(E.rhs, rd['tstar'], ys, -fl.DELTA)
    rd['traj_t'] = np.append(rd['traj_t'], rd['tstar'] - fl.DELTA); rd['traj_y'] = np.vstack([rd['traj_y'], ybelow])
    ff = fl.first_flat_generic(E, rd, seed=21)
    d = E.describe(ff['x'], ff['y_first'][1], ff['y_first'][2])
    print(' m_R %.3e lam_N %.3f %s f %.1f y_nu %-4s: t*(tracked) %.6f, t(generic) %.6f, difference %+.1e e-folds; direction:'
          ' |Phi|^2 %.1e other %.1e inv %.1e unbroken %d neutral %s' %
          (args + (rd['tstar'], ff['t_first'], ff['t_first'] - rd['tstar'], d['nPhi'], min(d['nL'], d['nR']), d['inv'],
                   d['unbroken'], d['neutral'])), flush=True)
print(' (the generic bisection resolves the scale to (step 0.02)/2^14 = 1.2e-6 e-folds)')

print('\n===== S2: finite-difference step of the one-loop Hessian =====')
pts = ((3.162e13, 0.1, 'S', 0.4, 'ht'), (3.162e13, 0.003, 'D', 0.8, '0'), (3.236e10, 0.003, 'S', 0.8, 'ht'))
for args in pts:
    r, rd = solve(*args)
    ys = rd['ystar']; n = E.nR
    A, B, parts, C2d = fl.gw_at(E, ys, n)
    v = math.exp(-A / (2 * B) - 0.25)
    print(' m_R %.3e lam_N %.3f %s f %.1f y_nu %s: 8B = %.8f' % (args + (8 * B,)))
    for hrel in (5e-4, 2e-3, 8e-3):
        import types
        # same construction as tsn2_flow.vacuum_analysis, with another step
        H0 = 12.0 * (C2d @ np.outer(n, n).reshape(-1)).reshape(N, N)
        sR = lr.SL['R']
        cols = [n]
        for t in E.gens:
            w = t @ n
            for c_ in cols:
                w = w - (w @ c_) * c_
            if np.linalg.norm(w) > 1e-8:
                cols.append(w / np.linalg.norm(w))
        for k in range(sR.start, sR.stop):
            w = np.zeros(N); w[k] = 1.0
            for c_ in cols:
                w = w - (w @ c_) * c_
            if np.linalg.norm(w) > 1e-6 and len(cols) < 6:
                cols.append(w / np.linalg.norm(w))
        Q = np.eye(N); Q[:, sR] = np.array(cols).T
        H1, g1 = E.hessian_V1(C2d, v * n, ys[1], ys[2], ys[3:8], h=hrel * v, Q=Q)
        Ht = (H0 * v * v + H1) / (v * v)
        dpp = [cols[4] @ Ht @ cols[4], cols[5] @ Ht @ cols[5]]
        print('    h = %.0e v: n.H.n %.8f | dR++ %.8f %.8f (tree %.8f) | D_L %.8f (tree %.8f) | Phi %.8f .. %.8f (tree %.8f .. %.8f)' %
              (hrel, n @ Ht @ n, dpp[0], dpp[1], cols[4] @ H0 @ cols[4], np.mean(np.linalg.eigvalsh(Ht[lr.SL['L'], lr.SL['L']])),
               np.mean(np.linalg.eigvalsh(H0[lr.SL['L'], lr.SL['L']])), min(np.linalg.eigvalsh(Ht[lr.SL['P'], lr.SL['P']])),
               max(np.linalg.eigvalsh(Ht[lr.SL['P'], lr.SL['P']])), min(np.linalg.eigvalsh(H0[lr.SL['P'], lr.SL['P']])),
               max(np.linalg.eigvalsh(H0[lr.SL['P'], lr.SL['P']]))), flush=True)

print('\n===== S3: scale of the one-loop potential =====')
for args in pts:
    r, rd = solve(*args)
    ys = rd['ystar']; n = E.nR
    print(' m_R %.3e lam_N %.3f %s f %.1f y_nu %s:' % args)
    for s in (-0.5, 0.0, 0.5, 1.0):
        y = rk4_step(E.rhs, rd['tstar'], ys, s) if s != 0.0 else ys
        C2d = E.C2d(y[8:]); lam = float(y[8:] @ E.vR)
        A, B = E.AB(C2d, n, y[1], y[2], y[3:8])
        lnphi = -(lam + A) / (2 * B) - 0.25                       # ln(phi_min / mu)
        vmu = math.exp(lnphi)
        nz, ev = fl.mwr_unit(E, n, y[1], y[2])
        mwr = math.sqrt(nz[0]) * math.exp(rd['tstar'] + s + lnphi)
        H0 = 12.0 * (C2d @ np.outer(n, n).reshape(-1)).reshape(N, N)
        H1, g1 = E.hessian_V1(C2d, vmu * n, y[1], y[2], y[3:8], h=2e-3 * vmu)
        Ht = (H0 * vmu * vmu + H1) / (vmu * vmu)
        eR = np.linalg.eigvalsh(Ht[lr.SL['R'], lr.SL['R']])
        print('    mu = mu* e^%+.1f: lam %+.6f B %.6f v/mu %.4f M_WR/m_R %.4f | one-loop m^2/v^2: Delta_R block %s | D_L %.6f | Phi %.6f .. %.6f'
              % (s, lam, B, vmu, mwr, np.array2string(eR, precision=6, suppress_small=True),
                 np.mean(np.linalg.eigvalsh(Ht[lr.SL['L'], lr.SL['L']])), min(np.linalg.eigvalsh(Ht[lr.SL['P'], lr.SL['P']])),
                 max(np.linalg.eigvalsh(Ht[lr.SL['P'], lr.SL['P']]))), flush=True)
print('total time %.0f s' % (time.time() - t0))
