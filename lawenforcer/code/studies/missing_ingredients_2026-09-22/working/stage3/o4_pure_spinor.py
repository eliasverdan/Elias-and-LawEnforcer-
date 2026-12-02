"""O lens: the rank-one constraint S = 0 as Cartan's pure-spinor constraint, whose multiplier lives in the vector 10 of
Spin(10) (complexified Spin(6,4)) = the fibre V = (6,1,1)+(1,2,2).
Jordan-Wigner Cl(10) = Cl(6) (qubits 0-2) x Cl(4) (qubits 3-4).  psi supported on one Weyl block (4,2) of Spin(6)xSpin(4)
= a 4x2 matrix X.  Checks: (i) dim L_psi = 5 iff X rank one (reproduces corpus prop:pure); (ii) the symmetric bilinear
beta^A = psi^T C Gamma^A psi has SO(4) components identically 0 on the block and SO(6) components = the 2x2 minors of X.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from functools import reduce
rng = np.random.default_rng(7)
s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1.]).astype(complex)
def kr(*a): return reduce(np.kron, a)
G = []
for k in range(5):
    pre = [s3]*k; post = [s0]*(4 - k)
    G.append(kr(*(pre + [s1] + post))); G.append(kr(*(pre + [s2] + post)))
for a in range(10):
    for b in range(10):
        assert np.allclose(G[a]@G[b] + G[b]@G[a], 2*(a == b)*np.eye(32))
g7 = kr(s3, s3, s3, s0, s0); r5 = kr(s0, s0, s0, s3, s3)
# charge conjugation: C Gamma_A C^-1 = eps Gamma_A^T
def find_C(eps):
    rows = [np.kron(np.eye(32), GA.T) - eps*np.kron(GA, np.eye(32)).T for GA in G]  # placeholder, replaced below
    # solve C GA - eps GA^T C = 0  (vec row-major: vec(C GA) = (I (x) GA^T) vec C ; vec(GA^T C) = (GA^T (x) I) vec C)
    rows = [np.kron(np.eye(32), GA.T) - eps*np.kron(GA.T, np.eye(32)) for GA in G]
    K = np.vstack(rows); _, s, Vh = np.linalg.svd(K)
    null = Vh[np.sum(s > 1e-9):]
    return [v.reshape(32, 32) for v in null]
# block of psi: gamma7 = -1 and rho5 = -1  (Gamma11 ~ g7 r5 = +1)
P = np.diag(((np.diag(g7).real < 0) & (np.diag(r5).real < 0)).astype(float))
idx = np.where(np.diag(P) > 0)[0]
print("block dimension:", len(idx), "(= 4 x 2)")
def psi_of(X): v = np.zeros(32, complex); v[idx] = X.ravel(); return v
for eps in (+1, -1):
    Cs = find_C(eps)
    for C in Cs:
        sym = [np.allclose((C@GA)[np.ix_(idx, idx)], (C@GA)[np.ix_(idx, idx)].T) for GA in G]
        nz = [np.max(abs((C@GA)[np.ix_(idx, idx)])) > 1e-9 for GA in G]
        print("eps = %+d: C found, C Gamma_A symmetric on the block: %s, nonzero on block for A = %s" % (eps, all(sym), [a for a in range(10) if nz[a]]))
        if all(sym) and any(nz):
            Cgood = C
def dimL(psi):
    M = np.column_stack([GA@psi for GA in G]); s = np.linalg.svd(M, compute_uv=False)
    return 10 - int(np.sum(s > 1e-9))
def minors(X):
    return np.array([X[i, 0]*X[j, 1] - X[i, 1]*X[j, 0] for i in range(4) for j in range(i+1, 4)])
print("\n  X                        rank  dim L_psi  |beta_SO6|   |beta_SO4|   |minors|   beta_SO6 in span(minors) (lstsq resid)")
for name, X in (("rank one c r^T", np.outer(rng.normal(size=4) + 1j*rng.normal(size=4), rng.normal(size=2) + 1j*rng.normal(size=2))),
                ("rank two random", rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2))),
                ("rank two e1f1 + e2f2", np.outer(np.eye(4)[0], np.eye(2)[0]) + np.outer(np.eye(4)[1], np.eye(2)[1]) + 0j)):
    psi = psi_of(X)
    beta = np.array([psi@Cgood@GA@psi for GA in G])
    m = minors(X)
    print("  %-24s %d     %d          %.2e     %.2e     %.2e" % (name, np.linalg.matrix_rank(X), dimL(psi), np.linalg.norm(beta[:6]), np.linalg.norm(beta[6:]), np.linalg.norm(m)))
# linear relation beta_SO6 = A minors, fitted over random X (quadratic both): check it is an invertible linear map
rows_b, rows_m = [], []
for _ in range(20):
    X = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)); psi = psi_of(X)
    rows_b.append([psi@Cgood@GA@psi for GA in G[:6]]); rows_m.append(minors(X))
B = np.array(rows_b); Mm = np.array(rows_m)
A, res, rk, _ = np.linalg.lstsq(Mm, B, rcond=None)
print("\n  beta_SO6 = minors @ A : residual %.1e, rank(A) = %d (6 = invertible: the SO(6)-vector part of the pure-spinor"
      " bilinear IS the sextet S of the composite)" % (np.max(abs(Mm@A - B)), np.linalg.matrix_rank(A)))
print("DONE")
