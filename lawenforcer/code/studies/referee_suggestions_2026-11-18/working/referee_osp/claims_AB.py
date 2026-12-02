# Referee script (18 Nov 2026): quick independent check of NOTE.md sections 2 and 4 (claims A and B).
# Run: py -3.11 claims_AB.py > claims_AB_output.txt
import itertools, numpy as np
from scipy.linalg import expm
np.set_printoptions(linewidth=160, suppress=True, precision=4)
rng = np.random.default_rng(2026)
def rk(M, tol=1e-9):
    s = np.linalg.svd(M, compute_uv=False); return int((s > tol * max(1.0, s[0] if len(s) else 1.0)).sum())
def nullsp(A, tol=1e-9):
    u, s, vh = np.linalg.svd(A); r = int((s > tol * max(1.0, s[0])).sum()); return vh[r:].conj().T
eta = np.diag([-1.0, 1, 1, 1])
def G(h, hp, lam=-0.5): return np.trace(eta @ h @ eta @ hp) + lam * np.trace(eta @ h) * np.trace(eta @ hp)
def S(a, b): return np.outer(a, b) + np.outer(b, a)
e = np.eye(4); u = e[0]
k = e[0] + e[3]; l = (-e[0] + e[3]) / 2                       # covector components; <k,l> = 1
ip = lambda a, b: a @ eta @ b
assert abs(ip(k, k)) < 1e-12 and abs(ip(l, l)) < 1e-12 and abs(ip(k, l) - 1) < 1e-12
N = [S(k, k) / 2, S(k, e[1]), S(k, e[2]), S(k, l)]; Np = [S(l, l) / 2, S(l, e[1]), S(l, e[2]), np.outer(e[1], e[1]) + np.outer(e[2], e[2])]
TT = [np.outer(e[1], e[1]) - np.outer(e[2], e[2]), S(e[1], e[2])]
gram = lambda A, B, lam=-0.5: np.array([[G(a, b, lam) for b in B] for a in A])
print('(A) N null:', np.allclose(gram(N, N), 0), ' N\' null:', np.allclose(gram(Np, Np), 0), ' pairing N x N\' nondegenerate:', rk(gram(N, Np)) == 4,
      ' TT positive and orthogonal to both:', np.all(np.linalg.eigvalsh(gram(TT, TT)) > 0) and np.allclose(gram(TT, N), 0) and np.allclose(gram(TT, Np), 0),
      ' span is V:', rk(np.array([x.ravel() for x in N + Np + TT])) == 10)
for lam in (-0.45, -0.25, -1.0, 0.0):
    print(f'    lambda = {lam}: N null {np.allclose(gram(N, N, lam), 0)}, N\' null {np.allclose(gram(Np, Np, lam), 0)};  G_lam(l(.)l... ) entries of N\' Gram: max {np.abs(gram(Np, Np, lam)).max():.3f}')
print('    N\' is not canonical: a different complement, the gauge plane of l, N_l = l (.) V, is also null and meets N_k in k (.) l:',
      np.allclose(gram([S(l, x) for x in e], [S(l, x) for x in e]), 0), rk(np.array([x.ravel() for x in N + [S(l, x) for x in e]])) == 7)
h = rng.normal(size=(4, 4)); h = h + h.T; xi = rng.normal(size=4)
dD = (eta @ k) @ h @ (eta @ xi) - 0.5 * np.trace(eta @ h) * ip(k, xi)
print('    de Donder functional (i_k h - tr h k / 2)(xi) = G(h, k(.)xi) / 2:', np.isclose(dD, G(h, S(k, xi)) / 2))
# observer-adapted orthonormal basis and Clifford algebra
sp_ = [e[1], e[2], e[3]]; g = eta.copy()
Vp = [np.outer(e[1], e[1]) - np.outer(e[2], e[2]), np.outer(e[1], e[1]) + np.outer(e[2], e[2]) - 2 * np.outer(e[3], e[3]), S(e[1], e[2]), S(e[1], e[3]), S(e[2], e[3]), g + 4 * np.outer(u, u)]
Vm = [S(u, x) for x in sp_] + [g]
bas = Vp + Vm; Gr = gram(bas, bas); assert np.allclose(Gr, np.diag(np.diag(Gr)))
sg = np.sign(np.diag(Gr)); fb = [b / np.sqrt(abs(Gr[i, i])) for i, b in enumerate(bas)]
def co(v): return np.array([sg[c] * G(fb[c], v) for c in range(10)])
# gamma matrices: a different construction from the author's (tensor products in reversed order and a random O(6) x O(4) frame is not needed)
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
Gam = []
for j in range(5):
    Gam.append(kron(*([s0] * (4 - j) + [sx] + [sz] * j))); Gam.append(kron(*([s0] * (4 - j) + [sy] + [sz] * j)))
gam = [Gam[c] if sg[c] > 0 else 1j * Gam[c] for c in range(10)]
def cl(v): return sum(x * gm for x, gm in zip(co(v), gam))
ok = all(np.allclose(cl(a) @ cl(b) + cl(b) @ cl(a), 2 * G(a, b) * np.eye(32)) for a in bas for b in bas)
chi = np.eye(32, dtype=complex)
for c in range(10): chi = chi @ gam[c]
chi = chi / np.sqrt((chi @ chi)[0, 0]); wv, vv = np.linalg.eig(chi); Sp = np.linalg.qr(vv[:, np.abs(wv - 1) < 1e-8])[0]; Sm = np.linalg.qr(vv[:, np.abs(wv + 1) < 1e-8])[0]
print('    Clifford relations:', ok, '; half-spin dimensions', Sp.shape[1], Sm.shape[1])
cN = [cl(x) for x in N]; cNp = [cl(x) for x in Np]
pair = gram(N, Np)
print('    c(N), c(N\') anticommute among themselves and square to zero:', all(np.allclose(a @ b + b @ a, 0) for a in cN for b in cN) and all(np.allclose(a @ b + b @ a, 0) for a in cNp for b in cNp))
Ngh = sum(cN[i] @ cNp[i] / (2 * pair[i, i]) for i in range(4))          # number operator: c(n_i) creates, c(n'_i) annihilates
evs = np.round(np.linalg.eigvals(Sp.conj().T @ Ngh @ Sp).real, 6)
print('    ghost-number operator sum c(n_i) c(n\'_i) / 2G(n_i,n\'_i) on S+: spectrum', sorted({float(x): int((evs == x).sum()) for x in set(evs)}.items()))
print('    joint kernel of the four c(n): dimension', nullsp(np.vstack(cN)).shape[1], '; of the four c(n\'):', nullsp(np.vstack(cNp)).shape[1])
def lor(m, n):
    L = np.zeros((4, 4)); L[m, n] = eta[n, n]; L[n, m] = -eta[m, m]; return L
def onV(L): return np.array([co(L @ b + b @ L.T) for b in fb]).T
def lift(X): return sum(X[a, b] * sg[b] * gam[a] @ gam[b] for a in range(10) for b in range(10)) / 4
assert all(np.allclose(lift(onV(lor(m, n))) @ cl(b) - cl(b) @ lift(onV(lor(m, n))), cl(lor(m, n) @ b + b @ lor(m, n).T)) for (m, n) in ((0, 3), (1, 2)) for b in bas)
J = [lift(onV(lor(2, 3))), lift(onV(lor(3, 1))), lift(onV(lor(1, 2)))]; Kb = [lift(onV(lor(0, i))) for i in (1, 2, 3)]
A_ = [(J[i] + 1j * Kb[i]) / 2 for i in range(3)]; B_ = [(J[i] - 1j * Kb[i]) / 2 for i in range(3)]
for nm, T in (('first su(2)', A_), ('second su(2)', B_)):
    C = -sum(Sp.conj().T @ t @ t @ Sp for t in T); ev = np.round(np.linalg.eigvals(C).real, 4)
    print(f'    Lorentz Casimir j(j+1) of the {nm} on S+:', sorted({float(x): int((ev == x).sum()) for x in set(ev)}.items()))
print('    ghost number commutes with the boost along k / rotation about k / a null rotation fixing k:',
      np.allclose(Ngh @ Kb[2], Kb[2] @ Ngh), np.allclose(Ngh @ J[2], J[2] @ Ngh), np.allclose(Ngh @ (Kb[0] - J[1]), (Kb[0] - J[1]) @ Ngh) or np.allclose(Ngh @ (Kb[0] + J[1]), (Kb[0] + J[1]) @ Ngh))
# ---------------- (B)
print('(B)')
ep = e[1] + 1j * e[2]; em = e[1] - 1j * e[2]
def co_c(v): return co(v.real) + 1j * co(v.imag)
def cl_c(v): return cl(v.real) + 1j * cl(v.imag)
rotK = [(a, b) for a in range(6) for b in range(a + 1, 6)] + [(a, b) for a in range(6, 10) for b in range(a + 1, 10)]
def rotm(a, b):
    X = np.zeros((10, 10)); X[a, b] = 1; X[b, a] = -1; return X
Kg = [lift(rotm(a, b)) for (a, b) in rotK]
m = [6, 7, 8, 9]; s_ = lambda a, b: lift(rotm(a, b))
Lg = [(s_(m[0], m[1]) + s_(m[2], m[3])) / 2, (s_(m[0], m[2]) - s_(m[1], m[3])) / 2, (s_(m[0], m[3]) + s_(m[1], m[2])) / 2]
casL = -sum(x @ x for x in Lg); wl, vl = np.linalg.eigh((casL + casL.conj().T) / 2); PLd = vl[:, wl > 0.1] @ vl[:, wl > 0.1].conj().T
def stab_dim(p):
    M = np.array([Xg @ p for Xg in Kg]).T
    Mr = np.hstack([np.vstack([M.real, M.imag]), np.vstack([p.real, p.imag]).reshape(-1, 1), np.vstack([-p.imag, p.real]).reshape(-1, 1)])
    return Mr.shape[1] - rk(Mr)
def pure(W):
    Wc = np.array([co_c(w) for w in W]).T
    ps = nullsp(np.vstack([cl_c(w) for w in W])); assert ps.shape[1] == 1; p = ps[:, 0]
    return p, 10 - rk(np.hstack([Wc, Wc.conj()])), round(float((p.conj() @ chi @ p).real)), float((p.conj() @ PLd @ p).real)
out = {}
for nm, pol in (('+', np.outer(ep, ep)), ('-', np.outer(em, em))):
    p, ri, ch, wl_ = pure([x.astype(complex) for x in N] + [pol]); out[nm] = (p, ch)
    print(f'    N_k + helicity {nm}2: real index {ri}, chirality {ch:+d}, weight in the su(2)_L-doublet block {wl_:.4f}, stabiliser of the line in Lie(K): {stab_dim(p)}')
# stabiliser of the plane N_k in Lie(K), on V
Nc = np.array([co(x) for x in N]).T; PN = Nc @ np.linalg.pinv(Nc)
Am = np.array([((np.eye(10) - PN) @ rotm(a, b) @ Nc).ravel() for (a, b) in rotK]).T
cf = nullsp(Am); print('    stabiliser of N_k in Lie(K): dimension', cf.shape[1], '; every element of it stabilises both pure-spinor lines:',
      all(rk(np.array([sum(c[i] * Kg[i] for i in range(21)) @ out[s][0], out[s][0]]).T) == 1 for c in cf.T for s in '+-'))
Wd = [fb[0] + 1j * fb[1], fb[2] + 1j * fb[3], fb[4] + 1j * fb[5], fb[6] + 1j * fb[7], fb[8] + 1j * fb[9]]
pd, ri, chd, wld = pure(Wd)
print(f'    a majorant-commuting complex structure: real index {ri}, chirality {chd:+d}, weight in the su(2)_L-doublet block {wld:.4f}, stabiliser {stab_dim(pd)}')
# the boost limit
Hb = Kb[2]; print('    boost along the axis of k: Hermitian:', np.allclose(Hb, Hb.conj().T), '; spectrum', sorted(set(np.round(np.linalg.eigvalsh((Hb + Hb.conj().T) / 2), 6))))
wb, vb = np.linalg.eigh((Hb + Hb.conj().T) / 2)
for sgn_, lab in ((+1, 'top'), (-1, 'bottom')):
    Pt = vb[:, np.abs(wb - 2 * sgn_) < 1e-8]; Pt = Pt @ Pt.conj().T
    for nm in '+-':
        p, ch = out[nm]
        print(f'      pure spinor of N_k + helicity {nm}2 lies in the {lab}-weight space: {np.allclose(Pt @ p, p)}', end=';')
    print(f'  dimension of the {lab}-weight space inside each half-spin module: {rk(Pt @ Sp)}, {rk(Pt @ Sm)}')
sign_top = +1 if np.allclose((vb[:, np.abs(wb - 2) < 1e-8] @ vb[:, np.abs(wb - 2) < 1e-8].conj().T) @ out['+'][0], out['+'][0]) else -1
Pt = vb[:, np.abs(wb - 2 * sign_top) < 1e-8]; Pt = Pt @ Pt.conj().T
ptarget = out['+'][0] if out['+'][1] == chd else out['-'][0]
def limit_overlap(q):
    r = Pt @ q; n_ = np.linalg.norm(r)
    return None if n_ < 1e-9 else abs(ptarget.conj() @ r) / n_
print('    limit overlap for the representative above:', limit_overlap(pd), ' (direct, rapidity 12:', abs(ptarget.conj() @ (lambda q: q / np.linalg.norm(q))(expm(sign_top * 12 * Hb) @ pd)), ')')
ovs = []; zero = 0
for _ in range(3000):
    c = rng.normal(size=21); Ug = expm(sum(ci * Xg for ci, Xg in zip(c, Kg)))
    o = limit_overlap(Ug @ pd)
    if o is None: zero += 1
    else: ovs.append(o)
ovs = np.array(ovs)
print(f'    3000 random K-rotations of the vacuum-class spinor (same class, same chirality): limit overlap min {ovs.min():.4f}, max {ovs.max():.4f}, mean {ovs.mean():.4f}; projection vanished in {zero} cases')
ov32 = []
for signs in itertools.product([1, -1], repeat=5):
    W = [fb[2 * i] + 1j * signs[i] * fb[2 * i + 1] for i in range(5)]; p, ri, ch, wl_ = pure(W)
    if ch == chd:
        o = limit_overlap(p); ov32.append(None if o is None else round(float(o), 4))
print('    the 16 sign choices of the same chirality in the adapted basis: limit overlaps', sorted(set(str(x) for x in ov32)))
# can the limit overlap reach 1, i.e. does the boosted ray of SOME vacuum-class spinor tend to the null pure spinor?
from scipy.optimize import minimize
def negov(c):
    o = limit_overlap(expm(sum(ci * Xg for ci, Xg in zip(c, Kg))) @ pd); return 0.0 if o is None else -o
best = 0
for t in range(6):
    r = minimize(negov, rng.normal(size=21), method='BFGS', options={'gtol': 1e-10, 'maxiter': 400}); best = max(best, -r.fun)
print(f'    maximum of the limit overlap over the K-orbit (BFGS, 6 starts): {best:.10f}')
r = minimize(lambda c: -negov(c), rng.normal(size=21), method='BFGS', options={'gtol': 1e-10, 'maxiter': 400})
print(f'    minimum of the limit overlap over the K-orbit (BFGS, 1 start): {r.fun:.10f}')
