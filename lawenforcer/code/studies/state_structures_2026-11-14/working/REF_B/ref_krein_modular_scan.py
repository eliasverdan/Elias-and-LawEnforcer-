# Referee B, 14 Nov 2026. Follow-up to ref_krein_modular.py: is the maximal "relative-modular invariance" (boost
# stabiliser dimension 12) attained ONLY on the D5 and E orbits?  Re-uses the same construction (copied, not imported).
import numpy as np
s0 = np.eye(2, dtype=complex); s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex); s3 = np.array([[1, 0], [0, -1]], complex)
def kr(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms: out = np.kron(out, m)
    return out
g6 = [kr(s1, s0, s0), kr(s2, s0, s0), kr(s3, s1, s0), kr(s3, s2, s0), kr(s3, s3, s1), kr(s3, s3, s2)]
c6 = (-1j)**3 * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
g4 = [kr(s1, s0), kr(s2, s0), kr(s3, s1), kr(s3, s2)]
c4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
Gam = [kr(g, np.eye(4)) for g in g6] + [kr(c6, g) for g in g4]
def eigsp(A, val):
    w, V = np.linalg.eigh((A + A.conj().T)/2); return V[:, np.abs(w - val) < 1e-8]
B16 = np.hstack([np.kron(eigsp(c6, 1), eigsp(c4, 1)), np.kron(eigsp(c6, -1), eigsp(c4, -1))])
r16 = lambda X: B16.conj().T @ X @ B16
M = {(a, b): 0.25*(Gam[a] @ Gam[b] - Gam[b] @ Gam[a]) for a in range(10) for b in range(a+1, 10)}
kgen = [r16(M[ab]) for ab in M if (ab[0] < 6 and ab[1] < 6) or (ab[0] >= 6 and ab[1] >= 6)]
ipgen = [1j*r16(M[ab]) for ab in M if ab[0] < 6 <= ab[1]]
def emb(H8):
    H16 = np.zeros((16, 16), complex); H16[8:, 8:] = H8; return H16
def bstab(H8, gens=ipgen):
    H16 = emb(H8)
    rows = [np.concatenate([(X @ H16 + H16 @ X.T).real.ravel(), (X @ H16 + H16 @ X.T).imag.ravel()]) for X in gens]
    return len(gens) - np.linalg.matrix_rank(np.array(rows), tol=1e-8)
rng = np.random.default_rng(11)
e4 = np.eye(4); e2 = np.eye(2); a1, a2, a3, a4 = e4; b1, b2 = e2
v = lambda a, b: np.kron(a, b)
def unit(x): return x/np.linalg.norm(x)
# 1. rank-one states: boost stabiliser vs Schmidt angle, fine grid, and random vectors
th = np.linspace(0, np.pi/4, 46)
dims = [bstab(np.outer(unit(np.cos(t)*v(a1, b1) + np.sin(t)*v(a2, b2)), unit(np.cos(t)*v(a1, b1) + np.sin(t)*v(a2, b2))))
        for t in th]
print("1. rank one, v = cos(th) a1b1 + sin(th) a2b2, th in [0, pi/4] (46 points): boost-stab dims =", sorted(set(dims)),
      "; value 12 only at th =", [round(float(t), 4) for t, d in zip(th, dims) if d == 12])
rd = []
for _ in range(200):
    x = unit(rng.normal(size=8) + 1j*rng.normal(size=8)); rd.append(bstab(np.outer(x, x)))
print("   200 random rank-one vectors: dims", sorted(set(rd)))
# 2. rank-two states with ranges made only of D5-type or only of E-type vectors
W_list = {
    "a1 (x) C^2 (all product)": [v(a1, b1), v(a1, b2)],
    "span(a1,a2) (x) b1 (all product)": [v(a1, b1), v(a2, b1)],
    "span(a1b1+a2b2, a3b1+a4b2) (all max-entangled)": [unit(v(a1, b1) + v(a2, b2)), unit(v(a3, b1) + v(a4, b2))],
    "span(a1b1, a2b2)": [v(a1, b1), v(a2, b2)],
    "span(a1b1+a2b2, a1b2-a2b1)": [unit(v(a1, b1) + v(a2, b2)), unit(v(a1, b2) - v(a2, b1))],
    "span(a1b1+a2b2, a1b2+a2b1)": [unit(v(a1, b1) + v(a2, b2)), unit(v(a1, b2) + v(a2, b1))],
}
for nm, W in W_list.items():
    Wm = np.array(W).T
    best = 0
    for _ in range(5):
        C = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)); C = C + C.T
        best = max(best, bstab(Wm @ C @ Wm.T))
    print("2. rank two, range %-48s boost-stab dim %d" % (nm, best))
# 3. random search over rank-2 and rank-3 states whose range lies in the 4-dim kernel of a degenerate boost,
#    and over rank-2 states spanned by two random D5-type vectors
Xc2 = r16(1j*(Gam[0] @ Gam[6] + Gam[1] @ Gam[7])/2)
u, s, vh = np.linalg.svd(Xc2[:8, 8:]); Kb = vh[np.sum(s > 1e-9):].conj().T
mx = {}
for kk in (1, 2, 3, 4):
    m = 0
    for _ in range(200):
        Bs = Kb @ (rng.normal(size=(4, kk)) + 1j*rng.normal(size=(4, kk)))
        C = rng.normal(size=(kk, kk)) + 1j*rng.normal(size=(kk, kk)); C = C + C.T
        m = max(m, bstab(Bs @ C @ Bs.T))
    mx[kk] = m
print("3. states with range in ker(t(A1+A2))_LR (200 random each): max boost-stab dim by rank", mx)
m2 = 0
for _ in range(200):
    x = v(unit(rng.normal(size=4) + 1j*rng.normal(size=4)), unit(rng.normal(size=2) + 1j*rng.normal(size=2)))
    y = v(unit(rng.normal(size=4) + 1j*rng.normal(size=4)), unit(rng.normal(size=2) + 1j*rng.normal(size=2)))
    m2 = max(m2, bstab(np.outer(x, x) + np.outer(y, y)))
print("   rank two from two random D5-type vectors: max boost-stab dim", m2)
