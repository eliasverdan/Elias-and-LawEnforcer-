"""C5 - Krein toy: Euclidean Weyl hyperquarks (16 flavours) at fixed momentum k with kinetic metric h (diag(+1_8,-1_8)
or 1_16) and Majorana-type mass S (complex symmetric).  Action 1/2 Theta^T A Theta, Theta = (psi, psibar):
A = [[S x eps, -(h x k.sigmabar)^T], [h x k.sigmabar, Sbar x eps]] (Sbar = conj(S) as an independent mass).
Check: det A = det(k^2 1 + X)^2 with X = S h Sbar h (up to sign), i.e. the loop depends on S only through the
spectrum of X: Tr log -> single traces Tr X^n. Then the quartic Tr X^2 on {Tr X = 0}: both signs (unbounded, as RF).
"""
import numpy as np
rng = np.random.default_rng(7)
n = 16
eps = np.array([[0, 1], [-1, 0]], complex)
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]

def A_mat(S, Sb, h, k):
    ksb = k[3] * np.eye(2) - 1j * sum(k[i] * sig[i] for i in range(3))
    K = 1j * np.kron(h, ksb)  # i in the kinetic term (Euclidean convention)
    Z = np.zeros((2 * n, 2 * n), complex)
    A = np.block([[np.kron(S, eps), -K.T], [K, np.kron(Sb, eps)]])
    assert np.allclose(A, -A.T)
    return A

for hname, h in (("h = 1_16", np.eye(n)), ("h = diag(1_8,-1_8)", np.diag([1.0] * 8 + [-1.0] * 8))):
    print(hname)
    for trial in range(4):
        S = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); S = (S + S.T) / 4
        k = rng.normal(size=4)
        k2 = k @ k
        A = A_mat(S, S.conj(), h, k)
        sA, ldA = np.linalg.slogdet(A)
        for lab, X in (("X = S h Sbar h", S @ h @ S.conj() @ h), ("X = S Sbar (ignoring h)", S @ S.conj())):
            sX, ldX = np.linalg.slogdet(k2 * np.eye(n) + X)
            print(f"   trial {trial} {lab:24s}: log|det A| - 2 log|det(k^2+X)| = {ldA - 2*ldX:+.3e}")
# Tr X^2 on Tr X = 0 for the Krein X
h = np.diag([1.0] * 8 + [-1.0] * 8)
vals = []
for _ in range(2000):
    S = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); S = (S + S.T) / 2
    X = S @ h @ S.conj().T @ h
    t1 = np.trace(X).real; t2 = np.trace(X @ X).real
    vals.append((t1, t2))
vals = np.array(vals)
near = vals[np.abs(vals[:, 0]) < 0.05 * np.abs(vals[:, 1]) ** 0.5]
print(f"\nKrein X = S h S^dag h: random samples with |Tr X| small: {len(near)}; Tr X^2 range there "
      f"{near[:,1].min() if len(near) else float('nan'):+.2f} .. {near[:,1].max() if len(near) else float('nan'):+.2f}")
print(f"all samples: Tr X^2 min {vals[:,1].min():+.2f}, max {vals[:,1].max():+.2f}; fraction negative {np.mean(vals[:,1]<0):.3f}")
