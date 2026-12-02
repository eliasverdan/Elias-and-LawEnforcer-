import numpy as np, sys
from scipy.optimize import minimize
from refcommon import *

rng = np.random.default_rng(88)
m8, vec8, unvec8 = model_S8()
N = 36
D = m8.D

# sectors: decuplet = image of the embedding, sextet = antisym (x) antisym
eps2 = np.array([[0, 1], [-1, 0]], complex) / np.sqrt(2)
def sextet(Aanti):
    return np.kron(Aanti, eps2)
B10 = []
for i in range(3):
    for S in sym_basis(4):
        H = np.zeros((3, 4, 4), complex); H[i] = S; B10.append(vec8(embed_W_in_S8(H)))
B6 = []
for a in range(4):
    for b in range(a + 1, 4):
        A = np.zeros((4, 4), complex); A[a, b] = 1 / np.sqrt(2); A[b, a] = -1 / np.sqrt(2); B6.append(vec8(sextet(A)))
B10 = np.array(B10).T; B6 = np.array(B6).T
Uall = np.concatenate([B10, B6], axis=1)
print("decuplet+sextet basis unitary:", np.abs(Uall.conj().T @ Uall - np.eye(36)).max())
# generators preserve the sectors
print("generators block-diagonal (10,3)+(6,1):", max(np.abs(B6.conj().T @ D[a] @ B10).max() for a in range(18)))
# Casimir values on the sectors
C4 = sum(D[a] @ D[a] for a in range(15)); C2 = sum(D[a] @ D[a] for a in range(15, 18))
print("C4 on 10, 6:", np.round(np.linalg.eigvalsh(B10.conj().T @ C4 @ B10)[[0, -1]], 8), np.round(np.linalg.eigvalsh(B6.conj().T @ C4 @ B6)[[0, -1]], 8),
      " C2 on triplet, singlet:", np.round(np.linalg.eigvalsh(B10.conj().T @ C2 @ B10)[[0, -1]], 8), np.round(np.linalg.eigvalsh(B6.conj().T @ C2 @ B6)[[0, -1]], 8))
# Q operator on each sector of W8 (x) W8, x=1,y=t
def Qop(t):
    K4 = sum(np.kron(D[a], D[a]) for a in range(15)); K2 = sum(np.kron(D[a], D[a]) for a in range(15, 18))
    K = K4 + t * K2
    return K @ K + K4 + 0.5 * t * t * K2
for t in [0.0, 0.906, 5.99]:
    Q = Qop(t)
    P_x = np.kron(B10, B6); P_66 = np.kron(B6, B6); P_tt = np.kron(B10, B10)
    ex = np.linalg.eigvalsh(P_x.conj().T @ Q @ P_x); e66 = np.linalg.eigvalsh(P_66.conj().T @ Q @ P_66); ett = np.linalg.eigvalsh(P_tt.conj().T @ Q @ P_tt)
    off = max(np.abs(P_x.conj().T @ Q @ P_tt).max(), np.abs(P_66.conj().T @ Q @ P_tt).max(), np.abs(P_66.conj().T @ Q @ P_x).max())
    print("t=%g: Q eigenvalues on 10x6: %s ; on 6x6: %s ; top on 10x10: %.6f (F(SM)=%.6f); off-sector blocks: %.1e" % (t, sorted(set(np.round(ex, 6))), sorted(set(np.round(e66, 6))), ett.max(), F_SM(1, t), off))

def maximise(h0, t):
    m8.set(1.0, t)
    r0 = np.concatenate([h0.real, h0.imag])
    res = minimize(m8.neg_sphere, r0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'ftol': 1e-16, 'gtol': 1e-11})
    r = res.x / np.linalg.norm(res.x)
    return -res.fun, r[:N] + 1j * r[N:]

def rnd(n):
    v = rng.normal(size=n) + 1j * rng.normal(size=n); return v / np.linalg.norm(v)
hsm = vec8(embed_W_in_S8(sm_point()))
nrand = int(sys.argv[1]) if len(sys.argv) > 1 else 100
for t in [0.906, 3.0, 5.5, 5.99, 0.0]:
    Fsm = F_SM(1, t); best = -1; nsm = 0; ntot = 0; sextw = 0; other = {}
    starts = [("random", rnd(36)) for _ in range(nrand)]
    starts += [("pure sextet", B6 @ rnd(6)) for _ in range(6)]
    starts += [("sextet-heavy", (lambda v: v / np.linalg.norm(v))(B6 @ rnd(6) + 0.2 * rnd(36))) for _ in range(10)]
    starts += [("SM + sextet eps=%g" % e, (lambda v: v / np.linalg.norm(v))(hsm + e * B6 @ rnd(6))) for e in (1e-3, 1e-2, 0.1, 0.5, 1, 3)]
    starts += [("SM + noise eps=%g" % e, (lambda v: v / np.linalg.norm(v))(hsm + e * rnd(36))) for e in (1e-3, 1e-2, 0.1, 0.5)]
    # real sextet vector (max singlet weight) and null sextet vector
    v = np.zeros(6, complex); v[0] = 1; starts.append(("sextet basis vector", B6 @ v))
    for name, h0 in starts:
        Fm, h = maximise(h0, t); ntot += 1
        if Fm > best: best = Fm; bn = name
        if abs(Fm - Fsm) < 1e-7:
            nsm += 1; sextw = max(sextw, np.linalg.norm(B6.conj().T @ h) ** 2)
        else:
            other[round(Fm, 5)] = other.get(round(Fm, 5), 0) + 1
        if Fm > Fsm + 1e-8: print("  !!! VIOLATION on Sym2(C8): t=%g %s F=%.10f" % (t, name, Fm))
    print("Sym2(C8) t=%-5g F(SM)=%.8f best=%.8f (diff %.1e, '%s') reached SM value %d/%d, max sextet weight at those endpoints %.1e, other: %s" % (t, Fsm, best, best - Fsm, bn, nsm, ntot, sextw, dict(sorted(other.items(), reverse=True)[:5])))
    sys.stdout.flush()

# Hessian at the embedded SM point in Sym2(C8)
r0 = np.concatenate([hsm.real, hsm.imag]); n = 72
for t in [0.906, 5.99, 0.0]:
    m8.set(1.0, t)
    def g(r):
        F, G = m8.Fg(r[:N] + 1j * r[N:]); return F, np.concatenate([G.real, G.imag])
    Hm = np.zeros((n, n)); e = 1e-4
    for i in range(n):
        d = np.zeros(n); d[i] = e
        Hm[:, i] = (g(r0 + d)[1] - g(r0 - d)[1]) / (2 * e)
    Hm = (Hm + Hm.T) / 2; F, gr = g(r0)
    P = np.eye(n) - np.outer(r0, r0)
    ev = np.linalg.eigvalsh(P @ (Hm - (r0 @ gr) * np.eye(n)) @ P)
    print("Sym2(C8) t=%g: Hessian of F on the unit sphere at SM: zero modes (excl. radial) %d, positive %d, negative %d, least negative %.5f" % (t, np.sum(np.abs(ev) < 1e-5) - 1, np.sum(ev > 1e-5), np.sum(ev < -1e-5), max(v for v in ev if v < -1e-5)))
# pure-sextet maximum
best = 0
m8.set(1.0, 0.906)
for _ in range(20):
    v = rnd(6)
    res = minimize(lambda r: -m8.F(B6 @ ((r[:6] + 1j * r[6:]) / np.linalg.norm(r))), np.concatenate([v.real, v.imag]), method='L-BFGS-B')
    best = max(best, -res.fun)
print("max of F on the pure sextet (unit norm, x=1):", best, " (hand value 5/4)")
