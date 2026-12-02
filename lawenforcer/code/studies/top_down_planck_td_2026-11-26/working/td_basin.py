"""TD C3b: size of the cone around B1 inside which the relative shape deviation shrinks running UP into the pole.
Same engine and measures as td_runup.py (audit 37-invariant engine, 128 content). Starts at lamN0 = 0.2 at m_R, shape
deviation sigma (relative, sphere-L2, random direction orthogonal to the norm sector; no norm-fraction part), 6 random
directions per sigma; run up to lamN = 30. Linear prediction (scalar-dominated): r(30)/r0 = (30/0.2)^-0.912 = 0.0104.
Reports the ratio r(lamN=30)/r0 (and at lamN = 3, 10), scalar-only and with gauge + Yukawa.
Usage: py -3.11 td_basin.py > td_basin_output.txt"""
import os, sys, math
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
RG = os.path.abspath(os.path.join(HERE, '..', '..', 'vacuum_selection_audit_2026-11-24', 'working', 'rg'))
os.chdir(RG); sys.path.insert(0, RG)
import numpy as np
from scipy.integrate import solve_ivp
import rge as R
import model as m

rng = np.random.default_rng(4242)
NS = 6000
X = rng.normal(size=(NS, m.NX)); X /= np.linalg.norm(X, axis=1, keepdims=True)
I = R.ivals(X)
AR = np.sum(X[:, :60] ** 2, 1); AL = np.sum(X[:, 60:120] ** 2, 1); AF = np.sum(X[:, 120:] ** 2, 1)
NORMP = np.stack([AR * AR, AL * AL, AF * AF, AR * AL, AR * AF, AL * AF], 1)
Bn = np.linalg.lstsq(I, NORMP, rcond=None)[0]
G = I.T @ I / NS; Gnn = Bn.T @ G @ Bn; cN = R.cN.copy(); nN2 = cN @ G @ cN
f0 = R.pattern('D', 0.5681); K = R.K


def measures(c):
    lamN = (c @ G @ cN) / nN2
    a = np.linalg.solve(Gnn, Bn.T @ G @ c); pn = Bn @ a; sh = c - pn
    shape = math.sqrt(max(sh @ G @ sh, 0) / nN2); fr = pn - lamN * cN
    return lamN, shape, math.sqrt(max(fr @ G @ fr, 0) / nN2), math.sqrt((c @ G @ c) / nN2)


def rhs(t, z, gauge):
    u = z[:6]; c = z[6:]
    if gauge:
        g4, g2, f, y = u[0], u[1], u[2:5], u[5]
        bf, by = R.yuk_rhs(g4, g2, f, y)
        return np.concatenate([np.array([-R.BG['4'] * g4 ** 3, -R.BG['R'] * g2 ** 3, *bf, by]) / K,
                               R.beta_c(c, g4, g2, g2, f, y) / K])
    return np.concatenate([np.zeros(6), np.einsum('kmn,m,n->k', R.A3, c, c) / K])


def shape_dir():
    v = rng.normal(size=37); a = np.linalg.solve(Gnn, Bn.T @ G @ v); v = v - Bn @ a
    return v / math.sqrt((v @ G @ v) / nN2)


lam0 = 0.2
print(f"start lamN0 = {lam0} at m_R; ratio r(lamN)/r0 for lamN = 3, 10, 30; linear prediction at 30: "
      f"{(30 / lam0) ** -0.912:.4f}; also frac(30)/lamN(30) (norm-fraction part generated)")
for gauge in (False, True):
    print("=" * 100)
    print("GAUGE + YUKAWA" if gauge else "SCALAR ONLY")
    for sig in (1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3):
        rows = []
        for rep in range(6):
            c0 = lam0 * (cN + sig * shape_dir())
            z0 = np.concatenate([[R.G4_0, R.G2_0, *f0, R.Y_0], c0])
            ev = lambda t, z: 100 - np.max(np.abs(z[6:])); ev.terminal = True
            sol = solve_ivp(lambda t, z: rhs(t, z, gauge), (0, 40), z0, method='DOP853', rtol=1e-10, atol=1e-14,
                            events=ev, dense_output=True)
            ts = np.linspace(0, sol.t[-1], 4000)
            ms = [measures(sol.sol(t)[6:]) for t in ts]
            lN = np.array([q[0] for q in ms]); r = np.array([q[1] / q[3] for q in ms])
            r0 = r[0]
            out = []
            for tgt in (3.0, 10.0, 30.0):
                j = np.searchsorted(lN, tgt)
                out.append(r[j] / r0 if j < len(lN) else float('nan'))
            j = np.searchsorted(lN, 30.0)
            fr = ms[j][2] / ms[j][0] if j < len(ms) else float('nan')
            rows.append(out + [fr])
        rows = np.array(rows)
        print(f"  sigma {sig:6.3f}: r/r0 at lamN 3: {np.round(rows[:, 0], 4).tolist()}")
        print(f"                 at lamN 10: {np.round(rows[:, 1], 4).tolist()}")
        print(f"                 at lamN 30: {np.round(rows[:, 2], 4).tolist()}   frac/lamN at 30: {np.round(rows[:, 3], 4).tolist()}")
print("done")
