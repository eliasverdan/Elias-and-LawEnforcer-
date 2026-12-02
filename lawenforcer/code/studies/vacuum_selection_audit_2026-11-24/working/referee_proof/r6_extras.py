import numpy as np
from refcommon import *
rng = np.random.default_rng(5)
m8, vec8, unvec8 = model_S8()
eps2 = np.array([[0, 1], [-1, 0]], complex) / np.sqrt(2)
w = 0; w6 = 0
for t in [0.0, 0.906, 5.99]:
    m8.set(1.0, t)
    for _ in range(30):
        H = rand_H(rng); a = rng.uniform(0.1, 1); b = np.sqrt(1 - a * a)
        A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); A = A - A.T; A /= np.linalg.norm(A)
        h10 = a * vec8(embed_W_in_S8(H)); h6 = b * vec8(np.kron(A, eps2))
        w = max(w, abs(m8.F(h10 + h6) - m8.F(h10) - m8.F(h6) - 1.5 * a * a * b * b))
        # sextet: F6 = 3/4 + 3 p1, p1 = |Pf-type invariant|^2/6 <= 1/6 ; invariant = eps^{abcd} A_ab A_cd / 4 normalised
        pf = A[0, 1] * A[2, 3] - A[0, 2] * A[1, 3] + A[0, 3] * A[1, 2]
        p1 = abs(4 * pf) ** 2 / 6      # |A.A|^2/6 with A.A = (1/2) eps A A = 4 Pf for unit-normalised 6-vector
        w6 = max(w6, abs(m8.F(vec8(np.kron(A, eps2))) - (0.75 + 3 * p1)))
print("F(H10+H6) - F(H10) - F(H6) - (3/2) a^2 b^2 : max", w, "   F6 = 3/4 + 3 p1 :", w6)

# exact transverse Hessian eigenvalues of -F on the sphere at the SM point (x=1), guessed closed forms
mW, vec, unvec = model_W()
h0 = vec(sm_point()); r0 = np.concatenate([h0.real, h0.imag]); N = 30
def grad(r):
    F, G = mW.Fg(r[:N] + 1j * r[N:]); return F, np.concatenate([G.real, G.imag])
for t in [0.2, 0.906, 2.2, 4.7, 5.9]:
    mW.set(1.0, t); n = 60; e = 1e-4; Hm = np.zeros((n, n))
    for i in range(n):
        d = np.zeros(n); d[i] = e; Hm[:, i] = (grad(r0 + d)[1] - grad(r0 - d)[1]) / (2 * e)
    Hm = (Hm + Hm.T) / 2; F, g = grad(r0); P = np.eye(n) - np.outer(r0, r0)
    ev = np.sort(-np.linalg.eigvalsh(P @ (Hm - (r0 @ g) * np.eye(n)) @ P))
    pred = np.sort(np.array([0] * 10 + [4 * t * (6 - t)] * 2 + [8 + 4 * t + 2 * t * t] * 6 + [12 + 8 * t] * 12 + [8 + 16 * t] * 18 + [12 + 12 * t + 2 * t * t] * 12))
    print("t=%g  max |eig(-Hess F) - predicted| = %.2e" % (t, np.abs(ev - pred).max()))
