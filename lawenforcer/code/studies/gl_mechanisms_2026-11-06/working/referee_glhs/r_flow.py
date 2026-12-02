"""Referee GL-HS item 4: the strong-limit boundary flows, with the referee's own bi-O(n) betas and a separatrix lemma.
(a) The pure one-loop quartic flow restricted to O(120) x O(128)-invariant potentials V = u A^2 + v P^2 + 2 w A P
    (A^2 = (phi_A^2)^2/4 etc.): betas derived from the standard O(n) x O(m) one-loop result and checked against GL-S's
    83-element beta (beta_c with g = 0, Yukawas 0) projected on (A^2, P^2, AP).
(b) Lemma (referee): D = w^2 - u v obeys, on D = 0 with w > 0, dD/dt = -8 u v (sqrt u - sqrt v)^2 (t = ln mu), so
    toward the infrared D grows unless u = v: w^2 = uv with u != v is pushed into D > 0. Checked numerically here.
(c) The fixed rays of the projective flow and the instability exponent of the isotropic (B1) ray.
(d) Integrations from the four boundaries at lambda_N = 1e4 (pure quartic), and near-B1 boundaries.
(e) The full flow (gauge + Yukawa, GL-S's run_down with the original beta_c) at one primary point for the four
    boundaries: runaway, decoupled ray, isotropic ray.
Usage: python r_flow.py -> printed output (r_flow_run<N>_output.txt)."""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import r_common as R

n, m = 120, 128
K16 = R.K16


def beta(x):
    u, v, w = x
    return np.array([2 * (n + 8) * u * u + 2 * m * w * w, 2 * (m + 8) * v * v + 2 * n * w * w,
                     2 * (n + 2) * u * w + 2 * (m + 2) * v * w + 8 * w * w]) / K16


# (a) check against GL-S's 83-element beta with gauge and Yukawa couplings switched off
P = R.Ref(fast=False); S = P.S
g0 = {'4': 0.0, 'L': 0.0, 'R': 0.0}; fam0 = [{'f': 0.0, 'y': 0.0, 's': 0.0} for _ in range(3)]
Bm = np.array([P.eA2, P.eP2, P.eAP]).T
rng = np.random.default_rng(3)
worst = 0.0; resid = 0.0
for _ in range(5):
    u, v, w = rng.uniform(0.1, 2, 3) * rng.choice([1, -1], 3)
    c = u * P.eA2 + v * P.eP2 + 2 * w * P.eAP
    bt = S.beta_c(c, g0, fam0)
    co, *_ = np.linalg.lstsq(Bm, bt, rcond=None)
    resid = max(resid, float(np.linalg.norm(Bm @ co - bt) / np.linalg.norm(bt)))
    mine = beta([u, v, w])
    worst = max(worst, float(np.abs(np.array([co[0], co[1], co[2] / 2]) - mine).max() / np.abs(mine).max()))
print(f'(a) GL-S beta_c (g = Y = 0) on (u A^2 + v P^2 + 2 w AP): projection residual {resid:.1e}; '
      f'equals the referee bi-O(n) betas to {worst:.1e} (relative)')

# (b) the separatrix lemma, numerically
for (u, v) in ((1.0, 0.3), (0.7, 0.2), (1.0, 1.0)):
    w = math.sqrt(u * v); b = beta([u, v, w])
    dD = 2 * w * b[2] - u * b[1] - v * b[0]
    print(f'(b) u {u} v {v} w = sqrt(uv): dD/dt = {dD * K16:+.6f}/16pi^2; lemma -8uv(sqrt u - sqrt v)^2 = '
          f'{-8 * u * v * (math.sqrt(u) - math.sqrt(v)) ** 2:+.6f}')

# (c) fixed rays x = (a, b, c)/tau of the IR flow (x' = -beta): (a, b, c) = 16 pi^2 beta(a, b, c)
def eqs(z):
    return K16 * beta(z) - z
sols = []
for guess in ([1 / 512, 1 / 512, 1 / 512], [1 / 256, 1 / 272, 0.0], [0.002, 0.003, 0.001], [0.003, 0.001, 0.002],
              [0.001, 0.002, 0.003], [0.002, 0.002, -0.002], [0.0039, 0.0036, 0.0001], [0.001, 0.001, 0.003]):
    z, info, ier, msg = fsolve(eqs, guess, full_output=True, xtol=1e-14)
    if ier == 1 and np.abs(eqs(z)).max() < 1e-12 and not any(np.allclose(z, s_, atol=1e-10) for s_ in sols):
        sols.append(z)
for z in sols:
    a, b, c = z
    # projective stability: eigenvalues of d beta at the ray, relative to the radial mode
    J = np.zeros((3, 3)); h = 1e-9
    for j in range(3):
        e = np.zeros(3); e[j] = h
        J[:, j] = (K16 * beta(z + e) - K16 * beta(z - e)) / (2 * h)
    ev = np.sort(np.linalg.eigvals(J).real)
    print(f'(c) fixed ray (a, b, c) = ({a:.6f}, {b:.6f}, {c:.6f}); D = c^2 - ab = {c * c - a * b:+.3e}; '
          f'eigenvalues of 16pi^2 d beta: {np.round(ev, 4).tolist()} (radial = 2; a direction with eigenvalue < 1 grows toward the IR)')

# (d) integrations from the boundaries (pure quartic), lambda_N = 1e4, 3.8 e-folds
def run(rho, sb, lN=1e4, T=3.8):
    x0 = np.array([lN, rho * lN, sb * math.sqrt(rho) * lN])
    ev_ = lambda t, x: 1e9 * lN - np.abs(x).max()
    ev_.terminal = True
    sol = solve_ivp(lambda t, x: -beta(x), (0, T), x0, method='LSODA', rtol=1e-11, atol=1e-14, events=ev_,
                    dense_output=True)
    return sol
for rho, sb in ((1, 1), (0.3, 0.5), (1, 0.5), (0.3, 1), (1, 0.99), (1, 0.9), (1, 1.01), (0.95, 1), (1.05, 1),
                (0.99, 1)):
    sol = run(rho, sb)
    if sol.status == 1:
        print(f'(d) (rho, s_b) = ({rho}, {sb}): RUNAWAY at {sol.t_events[0][0]:.4f} e-folds below Lambda_b '
              f'(u, v, w = {np.round(sol.y[:, -1], 1).tolist()})')
    else:
        u, v, w = sol.y[:, -1]
        print(f'(d) (rho, s_b) = ({rho}, {sb}): after 3.8 e-folds u {u:.5f} v {v:.5f} w {w:.6f} (w/u {w/u:.3e}, v/u {v/u:.4f}, '
              f'w/sqrt(uv) {w/math.sqrt(u*v):.4f})')

# (e) the full flow at one primary point ((0.4, D) L_c, F(0.8)'s (y, |s|)), GL-S's ORIGINAL run_up / run_down
F8 = R.gr.fit_F(0.8)
Lb = 1.899131853457372e15
su, adm = P.up(0.4, 'D', F8['y'], abs(F8['s']), Lb)
print(f'(e) full flow at (0.4, D) L_c with F(0.8)\'s Yukawas (admissible {adm})')
for cfg in ((1.0, 1.0), (0.3, 0.5), (1.0, 0.5), (0.3, 1.0)):
    c0 = P.c0(1e4, *cfg)
    cap = 1e8 * float(np.abs(c0).max())
    def evr(t, c):
        return cap - np.abs(c).max()
    evr.terminal = True
    sd = solve_ivp(lambda t, c: S.beta_c(c, *P.couplings(su, t)), (math.log(Lb), math.log(R.MR)), c0, method='RK45',
                   rtol=1e-9, atol=1e-13, events=evr, dense_output=True)
    if sd.status != 0:
        tb_ = sd.t_events[0][0] if len(sd.t_events[0]) else sd.t[-1]
        print(f'    cfg {cfg}: RUNAWAY (status {sd.status}; |c| reaches 1e8 |c0| at {math.log(Lb) - tb_:.4f} e-folds below Lambda_b)')
        continue
    sd = S.run_down(su, c0, Lb, nsave=400)
    cm = sd.y[:, -1]
    co, *_ = np.linalg.lstsq(Bm, cm, rcond=None)
    res_ = float(np.linalg.norm(Bm @ co - cm) / np.linalg.norm(cm))
    print(f'    cfg {cfg}: at m_R projections u {co[0]:.5f} v {co[1]:.5f} w {co[2]/2:.5f} (w/sqrt(uv) {co[2]/2/math.sqrt(abs(co[0]*co[1])):.4f}); '
          f'residual outside (A^2, P^2, AP) {res_:.3f}; lambda_D5 {cm @ S.vD5:+.5f}')
print('done')
