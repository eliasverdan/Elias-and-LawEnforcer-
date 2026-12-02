import numpy as np, sys
from scipy.optimize import minimize
from refcommon import *

rng = np.random.default_rng(31)
mW, vec, unvec = model_W()

def nrm(H):
    return H / np.sqrt(ip(H, H).real)
def symm(Z):
    return Z + np.swapaxes(Z, -1, -2)
def rand_sym(n=4, rank=None):
    if rank is None:
        return symm(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    A = np.zeros((n, n), complex)
    for _ in range(rank):
        v = rng.normal(size=n) + 1j * rng.normal(size=n); A += np.outer(v, v)
    return A
def cvec():
    return rng.normal(size=3) + 1j * rng.normal(size=3)

sx = np.array([[0, 1], [1, 0]], complex); sz = np.array([[1, 0], [0, -1]], complex)
def locked():
    H = np.zeros((3, 4, 4), complex)
    H[0, :2, :2] = np.eye(2); H[1, :2, :2] = 1j * sx; H[2, :2, :2] = 1j * sz
    return nrm(H)
def realc():
    H = np.zeros((3, 4, 4), complex); H[0, 0, 0] = 1
    return H

def structured_starts():
    S = []
    for _ in range(6):   # pure tensors, generic A
        A = rand_sym(); c = cvec(); S.append(("pure tensor", nrm(np.array([c[i] * A for i in range(3)]))))
    for _ in range(4):   # pure tensors with null c
        A = rand_sym(); c = np.array([1, 1j, 0]); S.append(("pure tensor null c", nrm(np.array([c[i] * A for i in range(3)]))))
    for _ in range(4):   # pure tensor rank-1 A, generic c
        A = rand_sym(rank=1); c = cvec(); S.append(("rank-1 A, generic c", nrm(np.array([c[i] * A for i in range(3)]))))
    for _ in range(6):   # colour-rank-two points: all A_i supported on a 2x2 block
        H = np.zeros((3, 4, 4), complex)
        for i in range(3):
            H[i, :2, :2] = rand_sym(2)
        S.append(("colour rank two", nrm(H)))
    for _ in range(4):   # each A_i rank one, different vectors
        S.append(("three rank-one", nrm(np.array([rand_sym(rank=1) for i in range(3)]))))
    S.append(("locked", locked()))
    for eps in (1e-3, 1e-2, 1e-1, 0.3):
        S.append(("locked + %g noise" % eps, nrm(locked() + eps * rand_H(rng))))
    S.append(("real c", realc()))
    for eps in (1e-3, 1e-2, 1e-1, 0.3):
        S.append(("real c + %g noise" % eps, nrm(realc() + eps * rand_H(rng))))
    for eps in (1e-3, 1e-2, 1e-1, 0.3, 1.0):
        S.append(("SM + %g noise" % eps, nrm(sm_point() + eps * rand_H(rng))))
    # diag(1,1,1,1) x c, diag x null c, 'democratic' points
    for c in ([1, 1j, 0], [1, 0, 0], [1, 1, 1]):
        S.append(("identity x c=%s" % c, nrm(np.array([ci * np.eye(4, dtype=complex) for ci in c]))))
    # A_i = e_i e_i^T (three orthogonal rank-one, colour-flavour locked)
    H = np.zeros((3, 4, 4), complex)
    for i in range(3): H[i, i, i] = 1
    S.append(("A_i = e_i e_i^T", nrm(H)))
    H = np.zeros((3, 4, 4), complex)
    ph = [1, np.exp(2j * np.pi / 3), np.exp(4j * np.pi / 3)]
    for i in range(3): H[i, i, i] = ph[i]
    S.append(("A_i = w^i e_i e_i^T", nrm(H)))
    return S

def maximise(h0, x, t):
    mW.set(x, x * t)
    r0 = np.concatenate([h0.real, h0.imag])
    res = minimize(mW.neg_sphere, r0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'ftol': 1e-16, 'gtol': 1e-11})
    r = res.x / np.linalg.norm(res.x)
    return -res.fun, r[:30] + 1j * r[30:]

def lower_bound(H, t):
    u2, u3, u4, u5, _ = invariants(H)
    # item 3 written with G, rho, B computed separately
    G = np.array([[np.trace(H[i].conj().T @ H[j]) for j in range(3)] for i in range(3)])
    rho = sum(A @ A.conj().T for A in H)
    B = sum(np.kron(A, A) for A in H)
    return (1 - t + t * t / 2) * (1 - np.trace(G @ G).real) + 2 * (1 - np.trace(rho @ rho).real) + (t / 2) * (6 - t) * np.sum(np.abs(B) ** 2)

nrand = int(sys.argv[1]) if len(sys.argv) > 1 else 150
x = 1.0
for t in [0.906, 3.0, 5.5, 5.99, 6.0, 0.0, 0.05]:
    Fsm = F_SM(x, t)
    best = -1; nsm = 0; ntot = 0; other = {}
    starts = structured_starts() + [("random", rand_H(rng)) for _ in range(nrand)]
    worst_struct = None
    for name, H0 in starts:
        F0 = mW.set(x, x * t) or mW.F(vec(H0))
        Fm, h = maximise(vec(H0), x, t)
        ntot += 1
        if Fm > best: best = Fm; bestname = name
        if abs(Fm - Fsm) < 1e-7: nsm += 1
        else:
            key = round(Fm, 5); other[key] = other.get(key, 0) + 1
        if Fm > Fsm + 1e-8:
            print("   !!! VIOLATION t=%g start=%s F=%.12f > F(SM)=%.12f" % (t, name, Fm, Fsm))
        if F0 > Fsm + 1e-10:
            print("   !!! start itself above F(SM):", name)
    print("t=%-5g F(SM)=%.10f  best found=%.10f (diff %.2e, from '%s')  reached SM value: %d/%d  other stationary values: %s" % (t, Fsm, best, best - Fsm, bestname, nsm, ntot, dict(sorted(other.items(), reverse=True)[:6])))
    sys.stdout.flush()

# is every maximiser at the SM value on the orbit?  check invariants of endpoints at t=0.906 and 5.99
for t in [0.906, 5.99]:
    dev = 0
    for _ in range(40):
        Fm, h = maximise(vec(rand_H(rng)), x, t)
        if abs(Fm - F_SM(x, t)) < 1e-7:
            u2, u3, u4, u5, _ = invariants(unvec(h))
            dev = max(dev, abs(1 - u2), abs(1 - u4), abs(u3))
    print("t=%g endpoints at F(SM): max(|1-u2|,|1-u4|,|u3|) = %.2e" % (t, dev))

# t > 6: failure
for t in [6.01, 6.5, 8.0]:
    Fsm = F_SM(x, t); best = -1
    for name, H0 in structured_starts() + [("random", rand_H(rng)) for _ in range(40)]:
        Fm, h = maximise(vec(H0), x, t)
        if Fm > best: best = Fm; bn = name
    mW.set(x, x * t)
    print("t=%g F(SM)=%.6f best=%.6f  best-F(SM)=%.6f  real-c value minus F(SM)=%.6f claimed %.6f (best from %s)" % (t, Fsm, best, best - Fsm, mW.F(vec(realc())) - Fsm, t / 2 * (t - 6), bn))

# item 3 directly, all t >= 0, brute-force F
print("item 3 bound: min over samples of (F(SM)-F)/x^2 - bound")
for t in [0.0, 0.3, 0.906, 3.0, 5.5, 5.99, 6.0, 6.5, 10.0, 50.0]:
    mn = 1e9; mW.set(x, x * t)
    pts = [H for _, H in structured_starts()] + [rand_H(rng) for _ in range(300)]
    for eps in (1e-4, 1e-2, 0.1):
        pts += [nrm(sm_point() + eps * rand_H(rng)) for _ in range(30)] + [nrm(locked() + eps * rand_H(rng)) for _ in range(30)] + [nrm(realc() + eps * rand_H(rng)) for _ in range(30)]
    for H in pts:
        gap = (F_SM(x, t) - mW.F(vec(H))) / x ** 2 - lower_bound(H, t)
        mn = min(mn, gap)
    print("  t=%-5g min gap = %.3e" % (t, mn))
# with x != 1
t = 0.906; x2 = 0.37; mW.set(x2, x2 * t); mn = 1e9
for _ in range(200):
    H = rand_H(rng); mn = min(mn, (F_SM(x2, t) - mW.F(vec(H))) / x2 ** 2 - lower_bound(H, t))
print("  x=0.37,t=0.906 min gap = %.3e" % mn)
H = locked(); print("locked point invariants:", invariants(H)[:4], " lemma: u3-u5 =", invariants(H)[1] - invariants(H)[3], " 1-u4 =", 1 - invariants(H)[2])
