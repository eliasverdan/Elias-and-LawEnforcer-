"""TD C3: generic quartic couplings at m_R run UP into the one-loop pole with the audit's 37-invariant engine
(vacuum_selection_audit_2026-11-24/working/rg, read-only; content Delta_R, Delta_L, Phi = 128 real scalars, no Sigma,
gauge one loop, Yukawa one loop, Majorana pattern D f = 0.5681, y = 0.45848, W1's g4, g2 at m_R).
Measures along each trajectory, with the sphere-L2 inner product <p,q> = E_{x in S^127}[p q] (Monte Carlo, 6000 points):
  lamN(t)  = <V, N^2>/<N^2, N^2>, N = |x|^2 (the norm-only direction, record cN);
  shape(t) = || V - P_norm V || where P_norm projects onto span{A_i A_j} (A_R, A_L, A_Phi block norms), i.e. the part of
             V that is NOT a function of the three block norms (absolute, in units of ||N^2||);
  frac(t)  = || P_norm V - lamN N^2 || (norm-fraction / weighting part, absolute);
  r(t) = shape/||V||, the relative shape deviation.
Expected (one loop, scalar-dominated near the pole): r ~ lam^-(1-24/272) = lam^-0.912 (shrinks), shape ~ lam^+0.088.
The engine's own normalisation is used (record: V = (lam_N/4)(phi.phi)^2 corresponds to cN with 16pi^2 beta = 272 lam^2
for this content; here lamN is read in units of cN).
Usage: py -3.11 td_runup.py > td_runup_output.txt"""
import os, sys, math, json
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
RG = os.path.abspath(os.path.join(HERE, '..', '..', 'vacuum_selection_audit_2026-11-24', 'working', 'rg'))
os.chdir(RG)
sys.path.insert(0, RG)
import numpy as np
from scipy.integrate import solve_ivp
import rge as R
import model as m

rng = np.random.default_rng(11262026)
NS = 6000
X = rng.normal(size=(NS, m.NX)); X /= np.linalg.norm(X, axis=1, keepdims=True)
I = R.ivals(X)                                   # (NS, 37)
AR = np.sum(X[:, :60] ** 2, 1); AL = np.sum(X[:, 60:120] ** 2, 1); AF = np.sum(X[:, 120:] ** 2, 1)
NORMP = np.stack([AR * AR, AL * AL, AF * AF, AR * AL, AR * AF, AL * AF], 1)   # (NS, 6)
# express the six products in the invariant basis (exact if the basis contains them)
coef, res, rk, sv = np.linalg.lstsq(I, NORMP, rcond=None)
fit_err = np.max(np.abs(I @ coef - NORMP))
print(f"norm-sector products in the 37-basis: max fit error {fit_err:.2e} (rank of I: {np.linalg.matrix_rank(I)})")
Vn = I @ R.cN
print(f"cN on the sphere: min {Vn.min():.6f} max {Vn.max():.6f} (norm-only => constant)")
G = I.T @ I / NS                                 # sphere-L2 Gram matrix of the basis
Bn = coef                                        # 37x6: norm-sector subspace in coefficient space
Gnn = Bn.T @ G @ Bn
cN = R.cN.copy(); nN2 = cN @ G @ cN


def measures(c):
    Vc2 = c @ G @ c
    lamN = (c @ G @ cN) / nN2
    # projection onto norm sector
    a = np.linalg.solve(Gnn, Bn.T @ G @ c)
    pn = Bn @ a
    sh = c - pn
    shape = math.sqrt(max(sh @ G @ sh, 0) / nN2)
    fr = pn - lamN * cN
    frac = math.sqrt(max(fr @ G @ fr, 0) / nN2)
    return lamN, shape, frac, math.sqrt(Vc2 / nN2)


# check the record's linearised exponents at cN with gauge off: shape eigen-ratio
K = R.K
f0 = R.pattern('D', 0.5681)


def rhs(t, z, gauge=True):
    u = z[:6]; c = z[6:]
    g4, g2, f, y = u[0], u[1], u[2:5], u[5]
    if gauge:
        bf, by = R.yuk_rhs(g4, g2, f, y)
        du = np.array([-R.BG['4'] * g4 ** 3, -R.BG['R'] * g2 ** 3, *bf, by]) / K
        dc = R.beta_c(c, g4, g2, g2, f, y) / K
    else:
        du = np.zeros(6)
        dc = np.einsum('kmn,m,n->k', R.A3, c, c) / K
    return np.concatenate([du, dc])


def run_up(c0, gauge=True, tmax=60.0, cap=300.0):
    z0 = np.concatenate([[R.G4_0, R.G2_0, *f0, R.Y_0], c0])
    ev = lambda t, z: cap - np.max(np.abs(z[6:])); ev.terminal = True
    sol = solve_ivp(lambda t, z: rhs(t, z, gauge), (0, tmax), z0, method='DOP853', rtol=1e-10, atol=1e-13,
                    events=ev, dense_output=True)
    return sol


def random_shape_dir():
    """random direction in coefficient space orthogonal (sphere-L2) to the norm sector, unit ||.|| in units of ||N^2||."""
    v = rng.normal(size=37)
    a = np.linalg.solve(Gnn, Bn.T @ G @ v); v = v - Bn @ a
    return v / math.sqrt((v @ G @ v) / nN2)


def random_frac_dir():
    a = rng.normal(size=6); v = Bn @ a
    v = v - ((v @ G @ cN) / nN2) * cN
    return v / math.sqrt((v @ G @ v) / nN2)


out = []
print("\nRuns UP from m_R. Columns at each sampled lamN: t = ln(mu/m_R), lamN, shape (abs), frac (abs), r = shape/||V||")
cases = []
for lam0 in (0.05, 0.2):
    for sig_s in (0.1, 0.5):
        for sig_f in (0.0, 0.3):
            for rep in range(2):
                cases.append((lam0, sig_s, sig_f, rep))
for gauge in (True, False):
    print("=" * 110)
    print("GAUGE + YUKAWA ON" if gauge else "SCALAR ONLY (gauge and Yukawa off)")
    for lam0, sig_s, sig_f, rep in cases:
        c0 = lam0 * (cN + sig_s * random_shape_dir() + sig_f * random_frac_dir())
        sol = run_up(c0, gauge)
        ts = np.linspace(0, sol.t[-1], 3000)
        recs = [(t, *measures(sol.sol(t)[6:])) for t in ts]
        lamNs = np.array([r_[1] for r_ in recs])
        line = []
        for target in (lam0, 1.0, 3.0, 10.0, 30.0, 100.0):
            j = np.searchsorted(lamNs, target) if target > lam0 else 0
            if j >= len(recs):
                continue
            t, lN, shp, frc, nV = recs[j]
            line.append((t, lN, shp, frc, shp / nV))
        # local exponents near the pole between lamN 10 and 100
        sel = (lamNs > 10) & (lamNs < 100)
        if sel.sum() > 5:
            ll = np.log(lamNs[sel]); ls = np.log([recs[i][2] for i in np.where(sel)[0]])
            lr = np.log([recs[i][2] / recs[i][4] for i in np.where(sel)[0]])
            ex_s = np.polyfit(ll, ls, 1)[0]; ex_r = np.polyfit(ll, lr, 1)[0]
        else:
            ex_s = ex_r = float('nan')
        print(f" lam0 {lam0:4.2f} sig_shape {sig_s:3.1f} sig_frac {sig_f:3.1f} rep {rep}: pole region at t = {sol.t[-1]:.3f} "
              f"(mu/m_R = {math.exp(sol.t[-1]):.3g}); d ln shape/d ln lamN = {ex_s:+.3f}, d ln r/d ln lamN = {ex_r:+.3f}")
        for t, lN, shp, frc, rr in line:
            print(f"     t {t:7.3f}  lamN {lN:8.3f}  shape {shp:.4e}  frac {frc:.4e}  r {rr:.4e}")
        out.append(dict(gauge=gauge, lam0=lam0, sig_s=sig_s, sig_f=sig_f, rep=rep, tpole=float(sol.t[-1]),
                        ex_shape=float(ex_s), ex_r=float(ex_r), line=[list(map(float, l_)) for l_ in line]))

# B1 start at lamN = 1 run UP: the gauge-generated shape on the way to the pole
print("=" * 110)
print("Norm-only start (B1) at lamN = 1 placed at t0 = ln(1e16/m_R) and run UP (gauge on): shape generated by gauge loops")
t0 = math.log(1e16 / R.MR)
u_run = solve_ivp(lambda t, u: rhs(t, np.concatenate([u, np.zeros(37)]))[:6], (0, t0), [R.G4_0, R.G2_0, *f0, R.Y_0],
                  rtol=1e-11, atol=1e-13)
z0 = np.concatenate([u_run.y[:, -1], 1.0 * cN])
ev = lambda t, z: 300 - np.max(np.abs(z[6:])); ev.terminal = True
sol = solve_ivp(lambda t, z: rhs(t, z, True), (t0, t0 + 10), z0, method='DOP853', rtol=1e-10, atol=1e-13, events=ev,
                dense_output=True)
for t in np.linspace(t0, sol.t[-1], 8):
    lN, shp, frc, nV = measures(sol.sol(t)[6:])
    print(f"   t-t0 {t - t0:6.3f}  lamN {lN:9.3f}  shape {shp:.3e}  frac {frc:.3e}  r {shp / nV:.3e}")
json.dump(out, open(os.path.join(HERE, 'td_runup_results.json'), 'w'), indent=1)
print("done")
