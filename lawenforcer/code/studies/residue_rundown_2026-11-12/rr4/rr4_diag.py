"""rr4_diag.py - where the order D5 / LK changes between the record's leading log (K11b (4)) and the resummed
two-stage flow of rr4_scan.py. Post-freeze diagnostic; it decides nothing, it decomposes one benchmark and its
neighbours. Usage: python -B rr4_diag.py > rr4_diag_runK_output.txt
"""
import numpy as np
from scipy.integrate import solve_ivp
import rr4_engine as E
import rr4_scan as R

S = R.Setup(verbose=False, with_noY=True)
F = S.F0
L = float(np.log((5e17 / R.MR_GEV) ** 2))
NAMES = ('D5', 'LK', 'KB-real', 'KB', 'CB', 'rank-2', 'rank-2-real')


def cross_times(c5fun, t_end):
    T = np.linspace(0, t_end, 4001)
    C = c5fun(T)
    out = {}
    for n in NAMES:
        lam = C @ F[n]
        idx = np.where(lam <= 0)[0]
        out[n] = None if len(idx) == 0 else float(T[idx[0]])
    mp = (C @ np.array(S.pool_F).T).min(axis=1)
    idx = np.where(mp <= 0)[0]
    tp = None if len(idx) == 0 else float(T[idx[0]])
    first = None
    if tp is not None:
        cq = c5fun(np.array([tp]))[0]
        order = np.argsort(np.array(S.pool_F) @ cq)[:8]
        val, v = S.sm.minimise(cq, starts=[S.pool_V[i] for i in order], nrand=24)
        Fv = E.fvec(v)
        first = ('D5' if Fv[E.I_CARTAN] >= 1 - 1e-6 else 'not D5', val, float(E.dterm(v)), E.stabiliser_dim(v))
    return out, tp, first


def light_only(g2, yg, fg, nf, x, w20, mode):
    """the light theory from t = 0 (no stage 1). mode 'LL': frozen slopes at t = 0 without the anomalous term (K11b);
    'LLg': frozen slopes with it; 'RG': the engine's full flow."""
    g = np.sqrt(g2); f = fg * g; y2 = (yg * g) ** 2
    cos2 = 0.5 * (1 + np.sqrt(x))
    M = S.ML0
    c0 = (E.light_map(S.MF.B, M.B, cos2) @ E.boundary_full(S.MF.B, g2, y2, w20))[:5]
    fl = f * np.sqrt(cos2)
    if mode in ('LL', 'LLg'):
        sc, ga, fe, an = E.beta_parts(M, c0, {'4': g, 'R': g}, nf, fl)
        b = 0.5 * (sc + ga + fe + (an if mode == 'LLg' else 0)) / E.PI16
        return (lambda T: c0[None, :] - np.atleast_1d(T)[:, None] * b[None, :]), L
    flow = E.Flow(M, nf)
    sol = R.integrate(flow, 0.0, L, np.concatenate([c0, [g, g, fl]]), 1e-9, 1e-11)
    return (lambda T: sol.sol(np.atleast_1d(T))[:5].T), float(sol.t[-1])


def fmt(d):
    return ', '.join(f"{n} {('%.3f' % t) if t is not None else 'none'}" for n, t in d.items())


print('rr4_diag: decomposition of the D5 / LK order. g^2 = 0.5, f = g, n_f = 3, w20 = 0, M_s = 5e17 GeV.')
for x, yg in ((0.1, 1.07), (0.3, 2.0), (0.05, 0.75)):
    p0 = dict(g2=0.5, yg=yg, fg=1.0, nf=3, x=x, w20=0.0)
    print(f"\nx = {x} (|B|/|dm^2| = {0.5 * np.sqrt(1 / x - 1):.2f}), |y|/g = {yg}: first crossing time of each named orbit")
    for mode, lab in (('LL', 'A  light mode only, leading log, no anomalous term (K11b\'s treatment)'),
                      ('LLg', 'A\' light mode only, leading log, with the anomalous term'),
                      ('RG', 'B  light mode only, resummed (full one-loop flow)')):
        fun, te = light_only(mode=mode, **p0)
        ct, tp, first = cross_times(fun, te)
        print(f"  {lab}:\n      {fmt(ct)}\n      first over the pool at t = {tp}, global minimiser there: {first}")
    for Y, lab in (('c', 'C  two stages, no singlet loop (Yc)'), ('a', 'D  two stages, singlet loop in stage 1 (Ya)'),
                   ('b', 'E  two stages, singlet loop in both stages (Yb)')):
        r = R.run_point(S, dict(Y=Y, **p0))
        print(f"  {lab}: t_H = {r['tH']:.3f}\n      "
              + fmt({n: r['named_cross'][n] for n in NAMES})
              + f"\n      t_c = {r['t_c']:.3f}, first {'D5' if r['first']['isD5'] else 'not D5'} (V_D {r['first']['VD']:.3f}, "
              f"stabiliser {r['first']['stab']}), next non-D5 in the pool at {r['t_nonD5_pool']}")
    # stage-1 slopes at t = 0 on the light direction
    g = np.sqrt(0.5); cos2 = 0.5 * (1 + np.sqrt(x))
    for M, lab in ((S.MF, 'full arena (Delta, Delta-bar, Y)'), (S.MF0, 'Delta, Delta-bar without Y')):
        cF = E.boundary_full(S.MF.B, 0.5, (yg * g) ** 2, 0.0)
        if M is S.MF0:
            cF = cF[R.full_to_noY(S.MF, S.MF0)]
        Lm = E.light_map(M.B, S.ML0.B, cos2)
        parts = [0.5 * (Lm @ q)[:5] / E.PI16 for q in E.beta_parts(M, cF, {'4': g, 'R': g}, 3, g)]
        for n in ('D5', 'LK'):
            sc, ga, fe, an = (q @ F[n] for q in parts)
            lam0 = (Lm @ cF)[:5] @ F[n]
            print(f"  stage-1 slope at t = 0, {lab}, {n}: lam0 {lam0:.4f}; -d lam/dt = scalar {sc:+.5f} gauge {ga:+.5f} "
                  f"fermion {fe:+.5f} anomalous {an:+.5f}: total {sc + ga + fe + an:+.5f}; lam0/(total) = "
                  f"{lam0 / (sc + ga + fe + an):.3f}; without the anomalous term {lam0 / (sc + ga + fe):.3f}")
print('\nrr4_diag DONE')
