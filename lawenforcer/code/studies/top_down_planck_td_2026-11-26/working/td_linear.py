"""TD C3c: linearisation of the 37-invariant scalar flow at the norm-only point cN, and runs UP restricted to its
eigenspaces (scalar only and with gauge + Yukawa). Explains td_basin.py: a random non-norm direction contains rank-2
(O(128)) components that are NOT in the block-norm sector (Phi-internal bilinears times N), with exponent 288 > 272.
Usage: py -3.11 td_linear.py > td_linear_output.txt"""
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

rng = np.random.default_rng(777)
NS = 6000
X = rng.normal(size=(NS, m.NX)); X /= np.linalg.norm(X, axis=1, keepdims=True)
I = R.ivals(X)
G = I.T @ I / NS
AR = np.sum(X[:, :60] ** 2, 1); AL = np.sum(X[:, 60:120] ** 2, 1); AF = np.sum(X[:, 120:] ** 2, 1)
NORMP = np.stack([AR * AR, AL * AL, AF * AF, AR * AL, AR * AF, AL * AF], 1)
Bn = np.linalg.lstsq(I, NORMP, rcond=None)[0]
cN = R.cN.copy(); nN2 = cN @ G @ cN
A3 = R.A3
J = np.einsum('kmn,n->km', A3, cN) + np.einsum('knm,n->km', A3, cN)
w, V = np.linalg.eig(J)
order = np.argsort(-w.real); w = w[order].real; V = V[:, order].real
vals, counts = np.unique(np.round(w, 6), return_counts=True)
print("eigenvalues of the linearised scalar beta at cN (x16pi^2) with multiplicities:")
for v_, c_ in sorted(zip(vals, counts), key=lambda z: -z[0]):
    print(f"   {v_:10.4f}  x{c_}")
# eigenspace projectors (J is self-adjoint in an O(128)-invariant metric; use the G metric)
def basis_of(val):
    idx = np.where(np.abs(w - val) < 1e-4)[0]
    B = V[:, idx]
    # orthonormalise in G
    Q, _ = np.linalg.qr(np.linalg.cholesky(G).T @ B)
    return np.linalg.solve(np.linalg.cholesky(G).T, Q)
E = {v_: basis_of(v_) for v_ in vals}
# check self-adjointness in G
print("asymmetry of G J in the G metric:", float(np.max(np.abs(G @ J - (G @ J).T)) / np.max(np.abs(G @ J))))
# which rank-2 directions lie in the block-norm sector?
for v_ in vals:
    if abs(v_ - 288) < 1:
        B = E[v_]
        Gnn = Bn.T @ G @ Bn
        for j in range(B.shape[1]):
            b = B[:, j]; a = np.linalg.solve(Gnn, Bn.T @ G @ b); res = b - Bn @ a
            # describe on sample points: correlation with Phi-only part
            vals_b = I @ b
            print(f"   rank-2 eigvec {j}: fraction outside block-norm sector {math.sqrt(res @ G @ res / (b @ G @ b)):.4f}")
f0 = R.pattern('D', 0.5681); K = R.K


def rhs(t, z, gauge):
    u = z[:6]; c = z[6:]
    if gauge:
        g4, g2, f, y = u[0], u[1], u[2:5], u[5]
        bf, by = R.yuk_rhs(g4, g2, f, y)
        return np.concatenate([np.array([-R.BG['4'] * g4 ** 3, -R.BG['R'] * g2 ** 3, *bf, by]) / K,
                               R.beta_c(c, g4, g2, g2, f, y) / K])
    return np.concatenate([np.zeros(6), np.einsum('kmn,m,n->k', A3, c, c) / K])


def comps(c):
    """G-norm of the components of c in each eigenspace (projectors from G-orthonormal bases), relative to |cN|."""
    out = {}
    for v_, B in E.items():
        p = B @ (B.T @ G @ c)
        out[v_] = math.sqrt(max(p @ G @ p, 0) / nN2)
    return out


lam0 = 0.2
print(f"\nruns UP from lamN0 = {lam0} at m_R; start cN*lam0 + lam0*sigma*e, e a random unit vector in one eigenspace;")
print("printed: the component in that eigenspace divided by the 544-component (relative deviation), at lamN(544-comp) = 0.2, 3, 30")
for gauge in (False, True):
    print("=" * 100)
    print("GAUGE + YUKAWA" if gauge else "SCALAR ONLY")
    for v_ in vals:
        if abs(v_ - 544) < 1:
            continue
        for sig in (1e-3, 1e-2, 0.1):
            ratios = []
            for rep in range(3):
                B = E[v_]; e = B @ rng.normal(size=B.shape[1]); e /= math.sqrt(e @ G @ e / nN2)
                c0 = lam0 * (cN + sig * e)
                z0 = np.concatenate([[R.G4_0, R.G2_0, *f0, R.Y_0], c0])
                ev = lambda t, z: 100 - np.max(np.abs(z[6:])); ev.terminal = True
                sol = solve_ivp(lambda t, z: rhs(t, z, gauge), (0, 40), z0, method='DOP853', rtol=1e-11, atol=1e-15,
                                events=ev, dense_output=True)
                ts = np.linspace(0, sol.t[-1], 3000)
                cs = [comps(sol.sol(t)[6:]) for t in ts]
                lam = np.array([q[544.0] if 544.0 in q else q[max(q)] for q in cs])
                rel = np.array([q[v_] / q[max(q)] for q in cs])
                row = []
                for tgt in (lam0, 3.0, 30.0):
                    j = min(np.searchsorted(lam, tgt), len(lam) - 1)
                    row.append(rel[j])
                ratios.append([row[1] / row[0], row[2] / row[0]])
            pred = (30 / lam0) ** ((v_ - 272) / 272)
            print(f"  eigenspace {v_:7.2f} sigma {sig:6.3f}: rel(3)/rel0, rel(30)/rel0 = "
                  f"{[tuple(np.round(r_, 4)) for r_ in ratios]}  linear prediction at 30: {pred:.4f}")
print("done")
