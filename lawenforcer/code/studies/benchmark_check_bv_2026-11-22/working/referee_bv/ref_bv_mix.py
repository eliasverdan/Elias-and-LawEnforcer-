"""Referee BV, engine check 3 (read-only; writes only its stdout file and referee_bv/out_mix.json).
CB's referee check R4 (ref_cb_mix.py, REFEREE_CB F4) carried to the benchmark K1 at x = 0.5, 1, 2: the light-heavy mixing
that the projected heavy blocks drop (D3 and the record's V1 convention). With a mixing block X between heavy states
(m^2 M_a) and massless light states, at one loop (MS-bar, units of mu):
    scalars: V1_mix = (1/32 pi^2) sum_al X_al^2 (ln M_a - 1);   vectors: (3/32 pi^2) sum_al X_al^2 (ln M_a - 1/3)
(R4's expression, copied). Evaluated on the plane with the heavy bases of the projected blocks at (s, h), at BV's
one-loop vacuum and tuning (bv_lib.one_loop), and passed through cb_run's formula-(b) stencils alone:
    dlambda = 4 dLam - 2 (K/B) dK + (K/B)^2 dB.
Usage: py -3.11 ref_bv_mix.py > ref_bv_mix_output.txt"""
import json
import math
import os
import pathlib
import sys
import time

sys.dont_write_bytecode = True
for k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(k, '4')
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import numpy as np   # noqa: E402
import bv_common as Bc   # noqa: E402
import bv_lib as BL   # noqa: E402

K16 = 16 * math.pi ** 2
t0 = time.time()
RF = Bc.RF
pt = Bc.point(1)
below = RF.run_below(Bc.R, pt['r'], x_min=0.45)
res = {}
for x in (0.5, 1.0, 2.0):
    sc = Bc.at_scale(pt, x, below=below)
    mu = sc['mu']
    P = Bc.CBL.PlanePotential(Bc.cp, sc['c'], sc['g'], sc['fam'], sc['rdir'], np.zeros((2, 2), complex), 0.0, two_loop=False)
    P.state = 0
    one = BL.one_loop(P, Bc.v_ext_over_mu(sc), mu, sc['dl_mf'], RF.mh_of)
    s1 = one['s0']
    UL, Qs, ULv, Qv = P.UL, P.Qs, P.ULv, P.Qv

    def mix_parts(s, h):
        Ms = P.Ms(s, h)
        wh, Vh = np.linalg.eigh(Qs.T @ Ms @ Qs)
        X = (Qs @ Vh).T @ Ms @ UL
        Mv = P.Mv(s, h)
        wv, Wv = np.linalg.eigh(Qv.T @ Mv @ Qv)
        XV = (Qv @ Wv).T @ Mv @ ULv
        return wh, X, wv, XV

    def Vmix(s, h):
        wh, X, wv, XV = mix_parts(s, h)
        vs = float(np.sum((X ** 2).sum(axis=1) * (np.log(np.abs(wh)) - 1.0))) / (2 * K16)
        vv = 3.0 * float(np.sum((XV ** 2).sum(axis=1) * (np.log(np.abs(wv)) - 1.0 / 3.0))) / (2 * K16)
        return vs + vv

    wh, X0, wv, XV0 = mix_parts(s1, 0.0)
    x0 = s1 * s1; dx = 2e-3 * x0

    def m2h(xx):
        s = math.sqrt(xx); f0 = Vmix(s, 0.0)
        dh = 1e-3 * s1

        def sd(e):
            return (Vmix(s, e) - 2 * f0 + Vmix(s, -e)) / (e * e)
        return (4 * sd(dh) - sd(2 * dh)) / 3

    dB = 0.5 * (Vmix(math.sqrt(x0 + dx), 0.0) - 2 * Vmix(s1, 0.0) + Vmix(math.sqrt(x0 - dx), 0.0)) / dx ** 2
    dK = 0.5 * (m2h(x0 + dx) - m2h(x0 - dx)) / (2 * dx)
    ts = BL.TS * s1
    f0 = Vmix(s1, 0.0)
    yy = np.array([Vmix(s1, t) - f0 for t in ts])
    Xf = np.vstack([ts ** 2, ts ** 4, ts ** 6]).T
    co, *_ = np.linalg.lstsq(Xf, yy, rcond=None)
    dLam = float(co[1])
    Kb, Bb = one['K_eff'], one['B_eff']
    dlam = 4 * dLam - 2 * (Kb / Bb) * dK + (Kb / Bb) ** 2 * dB
    X1 = (Qs @ np.linalg.eigh(Qs.T @ P.Ms(s1, 0.0) @ Qs)[1]).T @ (2 * P.Hx) @ UL
    print(f'x {x}: one loop s1 {s1:.6f} m_t^2 {P.mt2:+.5e} lambda {one["lam"]:+.6f} (as bv_run); h = 0 mixing max |X0| '
          f'{np.abs(X0).max():.2e} (heavy m^2 min {wh.min():.3e}); O(s h) block max |2 Hx| {np.abs(X1).max():.2e}; vectors '
          f'max |XV0| {np.abs(XV0).max():.1e}', flush=True)
    print(f'    stencils on V1_mix: dB {dB:+.3e} (B {Bb:.5f}), dK {dK:+.3e} (K {Kb:.5f}), dLam {dLam:+.3e} (Lam '
          f'{one["Lam_eff"]:.5f}) -> dlambda {dlam:+.6f}  ({time.time() - t0:.0f} s)', flush=True)
    res[str(x)] = dict(s1=s1, lam_one=one['lam'], maxX0=float(np.abs(X0).max()), max2Hx=float(np.abs(X1).max()),
                       dB=dB, dK=dK, dLam=dLam, dlam=dlam)
    BL._CACHE.clear()
Bc.EN.restore_setting()
(HERE / 'out_mix.json').write_text(json.dumps(res, indent=1), encoding='utf-8')
print(f'done ({time.time() - t0:.0f} s)', flush=True)
