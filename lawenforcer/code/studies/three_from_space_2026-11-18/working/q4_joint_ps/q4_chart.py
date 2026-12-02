# Q4: mass-chart solver for the two 11-parameter sub-cases b and d. Written after the closure test of the brute engine
# FAILED (q4_closure.py: 0 of 3 with 40 starts; q4_opt_test: 0 to 2 hits in 60 starts). No data had been fitted yet.
#
# ALGEBRA [H; checked numerically against q4_engine builders by `py -3.11 q4_chart.py check`]:
#  d (A, B real, phase in the up vevs only): M_d = X and M_e = Y are both REAL V2 matrices, and
#       M_u = mu (X + xi Y),   M_nuD ~ 3(1 - eta) X + (1 + 3 eta) Y,   eta = (1 - 3 xi)/(1 + xi) = e^{i fu}/rho,   xi complex.
#  b (A, B real, phase in the down vevs only): M_u = X and M_nuD = Y are both REAL V2 matrices, and
#       M_d = kappa (X + xi Y),   M_e = kappa (3 xi X + (1 - 2 xi) Y),   rho e^{i fd} = (1 - 3 xi)/(1 + xi).
#  A real V2 matrix with given singular values is a one-parameter family (Q3 section 5.2): signed eigenvalues lam_i,
#  t = a0 = -sign(e3) exp(tau), a2 = e1 - t, c^2 = -e3/t, a1^2 = (e1 - t) t + e3/t - e2.
#  Chart: x = (ln masses of X (3), tau_X, ln masses of Y (3), tau_Y, ln scale, ln|xi|, arg xi): 11 = the hand count.
#  Discrete branch: eigenvalue signs of X and of Y (4 each up to overall sign), relative signs of a1 and c (4): 64.
#  Residuals are ALWAYS computed from the actual matrices by q4_engine.obs13, so a chart point outside the valid range
#  (a1^2 < 0, clipped to 0) is still an honest member of the family.
# PRE-REGISTERED (before the first run of this script): closure recovery (chi^2 < 0.01) in at least 80 per cent of
#  model-generated targets with 384 starts (6 per branch), for both b and d. d should be easier than b (in d the two
#  real matrices have known masses; in b the Dirac neutrino masses are free).
# Run: py -3.11 q4_chart.py check | closure CASE NTRIAL NST
import sys, time, itertools, numpy as np
from scipy.optimize import least_squares
from q4_engine import Tm, SIG, obs13, target, CASES, EPS
SG = [np.array(s) for s in ((1, 1, 1), (-1, 1, 1), (1, -1, 1), (1, 1, -1))]
BR = [(i, j, s1, s3) for i in range(4) for j in range(4) for s1 in (1, -1) for s3 in (1, -1)]
def v2c(lnm, tau, sg, s1=1, s3=1):
    lam = sg * np.exp(lnm); e1 = lam.sum(); e2 = lam[0] * lam[1] + lam[0] * lam[2] + lam[1] * lam[2]; e3 = lam.prod()
    t = -np.sign(e3) * np.exp(tau); q = (e1 - t) * t + e3 / t - e2
    return Tm([t, s1 * np.sqrt(max(q, 0.0)), e1 - t, s3 * np.sqrt(-e3 / t)]), q
def mats(x, case, br):
    X, _ = v2c(x[0:3], x[3], SG[br[0]]); Y, _ = v2c(x[4:7], x[7], SG[br[1]], br[2], br[3])
    s = np.exp(x[8]); xi = np.exp(x[9] + 1j * x[10])
    if case == 'd': return s * (X + xi * Y), X, Y, 3 * (1 - (1 - 3 * xi) / (1 + xi)) * X + (1 + 3 * (1 - 3 * xi) / (1 + xi)) * Y     # M_u, M_d, M_e, M_nuD
    return X, s * (X + xi * Y), s * (3 * xi * X + (1 - 2 * xi) * Y), Y
def resid(x, tg, case, br):
    Mu, Md, Me, Mn = mats(x, case, br); o = obs13(Mu, Md, Me)
    r = np.empty(13); r[:12] = np.log(np.maximum(o[:12], 1e-300) / tg[:12]) / SIG[:12]; r[12] = (abs(o[12]) - tg[12]) / (SIG[12] * tg[12])
    r[~np.isfinite(r)] = 1e6; return np.clip(r, -1e6, 1e6)
LB = np.array([-25.] * 3 + [-25.] + [-25.] * 3 + [-25.] + [-20., -18., -np.inf]); UB = np.array([8.] * 3 + [8.] + [8.] * 3 + [8.] + [20., 18., np.inf])
def start(tg, case, br, rng):
    mX = tg[3:6] if case == 'd' else tg[0:3]
    mY = tg[6:9] if case == 'd' else np.sort(tg[0:3] * np.exp(rng.normal(scale=2.0, size=3)))
    x = np.zeros(11); x[0:3] = np.log(mX); x[4:7] = np.log(mY)
    for k, (m, sg) in ((3, (mX, SG[br[0]])), (7, (mY, SG[br[1]]))):
        for _ in range(60):
            tau = rng.uniform(np.log(1e-3 * m[0]), np.log(1.5 * m[2])); M, q = v2c(np.log(m), tau, sg)
            if q > 0: break
        x[k] = tau
    x[9] = rng.uniform(-4, 3) * np.log(10); x[10] = rng.uniform(0, 2 * np.pi); x[8] = 0.0
    Mu, Md, Me, Mn = mats(x, case, br); M = Mu if case == 'd' else Md; top = tg[2] if case == 'd' else tg[5]
    x[8] = np.log(top / max(np.linalg.norm(M, 2), 1e-300)); return np.clip(x, LB + 1e-6, UB - 1e-6)
def fit(case, tg, rng, nst, npolish=8, early=1e-4, extra=()):
    pool = []; todo = [(x0, br) for x0, br in extra] + [(None, BR[t % 64]) for t in range(nst)]
    for x0, br in todo:
        if x0 is None: x0 = start(tg, case, br, rng)
        try: s = least_squares(resid, x0, args=(tg, case, br), bounds=(LB, UB), method='trf', x_scale='jac', xtol=1e-10, ftol=1e-10, gtol=1e-10, max_nfev=300)
        except Exception: continue
        pool.append((2 * s.cost, s.x, br))
        if 2 * s.cost < early: break
    pool.sort(key=lambda p: p[0]); best = pool[0]
    for c0, x0, br in pool[:npolish]:
        try: s = least_squares(resid, x0, args=(tg, case, br), bounds=(LB, UB), method='trf', x_scale='jac', xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=4000)
        except Exception: continue
        if 2 * s.cost < best[0]: best = (2 * s.cost, s.x, br)
    return best[0], best[1], best[2], pool
def to_engine(x, case, br):
    # map a chart point to the (A, B, r, rho, phase) coordinates of q4_engine (b_d or b_b), for cross-checks and stage 2
    X, _ = v2c(x[0:3], x[3], SG[br[0]]); Y, _ = v2c(x[4:7], x[7], SG[br[1]], br[2], br[3]); X, Y = X.real, Y.real
    s = np.exp(x[8]); xi = np.exp(x[9] + 1j * x[10]); eta = (1 - 3 * xi) / (1 + xi)
    if case == 'd':
        rho = 1 / abs(eta); f = np.angle(eta); r = abs(3 + eta) / (4 * s); A = (3 * X + Y) / (4 * r); B = (X - Y) / (4 * r * rho)
    else:
        rho = abs(eta); f = np.angle(eta); r = s * abs(1 + xi); A = (3 * X + Y) / 4; B = (X - Y) / 4
    v = lambda M: np.array([M[1, 1], M[0, 1], M[0, 0], M[0, 2]])
    return np.concatenate([np.arcsinh(v(A) / EPS), np.arcsinh(v(B) / EPS), [np.log(r), np.arcsinh(rho / 1e-4), f]])
if __name__ == '__main__':
    if sys.argv[1] == 'check':
        rng = np.random.default_rng(1); tg = target('2e16GeV')
        for case in ('d', 'b'):
            for k in range(5):
                br = BR[rng.integers(64)]; x = start(tg, case, br, rng); o1 = obs13(*mats(x, case, br)[:3])
                Ms = CASES[case][0](to_engine(x, case, br)); o2 = obs13(*Ms[:3])
                m1 = np.linalg.svd(mats(x, case, br)[3], compute_uv=False); m2 = np.linalg.svd(Ms[3], compute_uv=False)
                print(f'{case} point {k}: max relative difference of the 13 observables chart vs engine {np.max(np.abs(o1 / o2 - 1)):.1e};'
                      f' M_nuD singular-value ratios (should be one common number) {np.array2string(m1 / m2, precision=6)}')
    else:
        case, ntr, nst = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(88 + ord(case)); tg0 = target('2e16GeV'); ok = 0; t0 = time.time(); tot = 0
        for k in range(ntr):
            br = BR[rng.integers(64)]; x = start(tg0, case, br, rng); x[0:3] += rng.normal(scale=0.7, size=3); x[4:7] += rng.normal(scale=0.7, size=3)
            o = obs13(*mats(x, case, br)[:3]); o[12] = abs(o[12])
            c, xb, bb, pool = fit(case, o, rng, nst); ok += c < 0.01; tot += len(pool)
            print(f'trial {k}: chi^2_min {c:.3e} after {len(pool)} starts; |V| {o[9]:.3f} {o[10]:.4f} {o[11]:.5f} J/prod {o[12] / np.prod(o[9:12]):.2f}', flush=True)
        print(f'{case}: recovered {ok} of {ntr}; {time.time() - t0:.0f} s for {tot} starts ({(time.time() - t0) / max(tot, 1):.3f} s per start)')
