"""Referee XI, check A: independent integration of the xi running from the stored trajectory (out/xi_run.json),
eigen-analysis of M at Lambda_b and m_R, symmetry n_i A_ij, strong-coupling projection, and robustness of the
zero-start xi_eff to rescaling the quartic part. No engine; reads stored outputs only."""
import json, math, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

W = pathlib.Path(__file__).resolve().parents[1]
rn = json.loads((W / 'out' / 'xi_run.json').read_text())
rs = json.loads((W / 'out' / 'xi_resp.json').read_text())
BL = rn['blocks']; n = np.array([rn['n'][b] for b in BL], float)
K16 = 16 * math.pi ** 2
tr = rn['traj']
taus = np.array([t['tau'] for t in tr])
A = np.array([t['A'] for t in tr]); D = np.array([t['D'] for t in tr]); M = np.array([t['M'] for t in tr])
print('taus', taus[0], taus[-1], len(taus), 'mu', tr[0]['mu'], tr[-1]['mu'])
print('max |M - (A + diag D)|', np.abs(M - A - np.array([np.diag(d) for d in D])).max())

# symmetry n_i A_ij
for k in (0, len(tr) - 1):
    S = n[:, None] * A[k]
    print(f'tau {taus[k]:.3f}: max asym of n_i A_ij {np.abs(S - S.T).max():.2e} (scale {np.abs(S).max():.1f})')

# eigen-analysis
for k, lab in ((len(tr) - 1, 'Lambda_b'), (0, 'm_R')):
    w, V = np.linalg.eig(M[k]); o = np.argsort(-w.real); w = w[o].real; V = V[:, o].real
    wl, U = np.linalg.eig(M[k].T); ol = np.argsort(-wl.real); U = U[:, ol].real
    v = V[:, 0] / np.abs(V[:, 0]).max(); u = U[:, 0] / np.abs(U[:, 0]).max()
    print(f'{lab}: eig {np.round(w, 3)}; top right eigvec {np.round(v, 3)}; left {np.round(u, 3)}')
    # quartic-only top eigenvalue
    wa = np.linalg.eigvals(A[k]).real
    print(f'   A-only eig {np.round(np.sort(wa)[::-1], 3)}; D {np.round(D[k], 3)}')

# norm-term contribution (lam_N = 1 at Lambda_b, inferred from A_RL = 120 = 2 lam_N n_L)
lamN = A[-1][0, 1] / (2 * n[1])
print(f'lam_N(Lambda_b) inferred from A_RL: {lamN:.6f}; at m_R: {A[0][0, 1] / (2 * n[1]):.6f} (if only the norm term feeds R-L)')
# norm term alone on R,L,X: eigen 2 lam (132 + 2) for the uniform mode
print('norm term alone, uniform R,L,X mode eigenvalue 2 lam_N (n_R+n_L+n_X+2) =', 2 * lamN * (60 + 60 + 12 + 2))

# spline M(tau) and integrate downward
spl = [[CubicSpline(taus, M[:, i, j]) for j in range(5)] for i in range(5)]
splA = [[CubicSpline(taus, A[:, i, j]) for j in range(5)] for i in range(5)]
splD = [CubicSpline(taus, D[:, i]) for i in range(5)]


def Mt(t, s=1.0):
    Am = np.array([[splA[i][j](t) for j in range(5)] for i in range(5)])
    Dm = np.array([splD[i](t) for i in range(5)])
    return s * Am + np.diag(Dm)


def prop(thi, tlo, s=1.0):
    f = lambda t, y: (Mt(t, s) @ y.reshape(5, 5) / K16).ravel()
    sol = solve_ivp(f, (thi, tlo), np.eye(5).ravel(), method='DOP853', rtol=1e-10, atol=1e-13)
    return sol.y[:, -1].reshape(5, 5)


P = prop(taus[-1], 0.0)
P0 = np.array(rn['P_Lb_to_mR'])
print('P (referee) =\n', np.round(P, 4))
print('max |P_ref - P_note|', np.abs(P - P0).max())

c = np.array([rs['tree_coef'][b]['xi'] for b in BL]); c[0] = -1.18672
tau = np.array([rs['thr_scalar'][b]['xi'] for b in BL]); thr = rs['thr_vf']['xi']
xe = lambda x: float(c @ x + thr + tau @ (x - 1 / 6))
for x0 in (0.0, 1e-3):
    xm = 1 / 6 + P @ np.full(5, x0 - 1 / 6)
    print(f'start {x0}: xi(m_R) {np.round(xm, 4)}; xi_eff {xe(xm):+.5f}')

# strong-coupling projection at Lambda_b: remove the top mode only (left/right eigvecs), no further running
w, V = np.linalg.eig(M[-1]); o = np.argsort(-w.real); V = V[:, o].real
Vi = np.linalg.inv(V)
d0 = np.full(5, -1 / 6)
coef = Vi @ d0
dproj = d0 - V[:, 0] * coef[0]
print('projection (top mode erased at Lambda_b, rest frozen): xi =', np.round(1 / 6 + dproj, 4), 'xi_eff', round(xe(1 / 6 + dproj), 5))
# then run the remainder down with the full M (top mode re-fed)
dpr = P @ dproj  # crude: apply full propagator
print('   then run down with P:', np.round(1 / 6 + dpr, 4), 'xi_eff', round(xe(1 / 6 + dpr), 5))

# robustness: scale the quartic part
for s in (0.25, 0.5, 2.0, 5.0):
    Ps = prop(taus[-1], 0.0, s)
    xm = 1 / 6 + Ps @ d0
    print(f'quartic x{s}: xi(m_R) {np.round(xm, 4)}; xi_eff {xe(xm):+.5f}')
# gauge+Yukawa only (s = 0): growth factors
P0g = prop(taus[-1], 0.0, 0.0)
print('quartic off (gauge+Yukawa only) diag growth over Lambda_b -> m_R:', np.round(np.diag(P0g), 4),
      'span', round(taus[-1], 3), 'e-folds')
# only the D-term sign: running DOWN, delta(lo) = exp(-D * dt/16pi^2) delta(hi): D < 0 => growth
print('D at Lambda_b', np.round(D[-1], 3), '-> exp(-D*span/16pi^2) =', np.round(np.exp(-D[-1] * taus[-1] / K16), 4))
