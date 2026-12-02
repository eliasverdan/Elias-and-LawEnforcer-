"""Q1: is the physical Euclideanisation (coordinate Wick rotation + Gibbons-Hawking-Perry) of the gravitational
quadratic form a polarisation of the Lorentzian DeWitt form, and what is its stabiliser?  All prints prefixed '##'."""
import json
import numpy as np
np.set_printoptions(precision=4, suppress=True, linewidth=170)
rng = np.random.default_rng(1)
out = {}
def P(*a): print("##", *a, flush=True)
eta = np.diag([1.0, -1.0, -1.0, -1.0]); delta = np.eye(4); LAM = -0.5
pairs = [(m, n) for m in range(4) for n in range(m, 4)]
Bv = []
for (m, n) in pairs:
    E = np.zeros((4, 4))
    if m == n: E[m, m] = 1.0
    else: E[m, n] = E[n, m] = 1 / np.sqrt(2)
    Bv.append(E)
def vec(h): return np.array([np.trace(E @ h) for E in Bv])
def mat(c): return sum(ci * E for ci, E in zip(c, Bv))
def Gform(h, k, g): return np.trace(g @ h @ g @ k) + LAM * np.trace(g @ h) * np.trace(g @ k)
def gram(g): return np.array([[Gform(a, b, g) for b in Bv] for a in Bv])
def sig(M):
    ev = np.linalg.eigvalsh((M + M.T) / 2); return int(np.sum(ev > 1e-9)), int(np.sum(ev < -1e-9)), int(np.sum(np.abs(ev) <= 1e-9))
Geta, Gdel = gram(eta), gram(delta)
P(f"inertia of the Lorentzian DeWitt form {sig(Geta)}, of the Euclidean one {sig(Gdel)}")
# Q1.1 congruence A = diag(i,1,1,1)
A = np.diag([1j, 1, 1, 1])
res = 0.0
for _ in range(20):
    h = rng.normal(size=(4, 4)); h = h + h.T; k = rng.normal(size=(4, 4)); k = k + k.T
    lhs = np.trace(eta @ (A @ h @ A.T) @ eta @ (A @ k @ A.T)) + LAM * np.trace(eta @ A @ h @ A.T) * np.trace(eta @ A @ k @ A.T)
    res = max(res, abs(lhs - Gform(h, k, delta)))
P(f"Q1.1: G_eta(A h A^T, A k A^T) - G_delta(h, k): max residual {res:.1e}")
# Q1.2 the Euclideanised positive form Q_E and R_phys = G_eta^-1 Q_E
w, U = np.linalg.eigh(Gdel)
neg = U[:, w < 0]; pos = U[:, w > 0]
QE = pos @ np.diag(w[w > 0]) @ pos.T - neg @ np.diag(w[w < 0]) @ neg.T           # flip the sign of the negative (trace) direction
P(f"Q1.2: Q_E positive definite: {np.all(np.linalg.eigvalsh(QE) > 1e-9)}; negative direction of G_delta is the trace: {np.allclose(np.abs(neg[:, 0]) / np.linalg.norm(neg[:, 0]), np.abs(vec(delta)) / np.linalg.norm(vec(delta)))}")
Rphys = np.linalg.solve(Geta, QE)
evR = np.linalg.eigvals(Rphys)
P(f"      eigenvalues of R_phys = G_eta^-1 Q_E: {np.round(np.sort(evR.real), 4)} ; R_phys^2 = 1: {np.allclose(Rphys @ Rphys, np.eye(10), atol=1e-8)}")
# eigenvalue bookkeeping by block: traceless spatial (5), shifts (3), (h00, s) block (2)
idx_shift = [pairs.index((0, i)) for i in (1, 2, 3)]
Pshift = np.zeros((10, 10)); Pshift[idx_shift, idx_shift] = 1
sp_tl = []
for (m, n) in pairs:
    if m >= 1 and n >= 1 and m != n: sp_tl.append(vec(Bv[pairs.index((m, n))]))
sp_tl += [vec(np.diag([0, 1, -1, 0]) / np.sqrt(2)), vec(np.diag([0, 1, 1, -2]) / np.sqrt(6))]
Stl = np.array(sp_tl).T
lapse_s = np.array([vec(np.diag([1, 0, 0, 0])), vec(np.diag([0, 1, 1, 1]) / np.sqrt(3))]).T
for name, Bm in (("traceless spatial", Stl), ("shifts", np.eye(10)[:, idx_shift]), ("(h00, s) block", lapse_s)):
    sub = np.linalg.lstsq(Bm, Rphys @ Bm, rcond=None)[0]
    leak = np.linalg.norm(Rphys @ Bm - Bm @ sub)
    P(f"      R_phys on the {name} block: eigenvalues {np.round(np.linalg.eigvals(sub).real, 4)} (leakage out of the block {leak:.1e})")
# Q1.3 joint stabiliser of G_eta and Q_E in so(6,4)
so64 = []
for i in range(10):
    for j in range(i + 1, 10):
        M = np.zeros((10, 10)); M[i, j] = 1; M[j, i] = -1
        so64.append(np.linalg.solve(Geta, M))                                       # X = G^-1 M with M antisymmetric: X^T G + G X = 0
assert all(np.allclose(X.T @ Geta + Geta @ X, 0) for X in so64)
Aq = np.array([(X.T @ QE + QE @ X).ravel() for X in so64]).T
u, s, vt = np.linalg.svd(Aq); r = int(np.sum(s > 1e-9 * s[0])); ns = vt[r:]
stab = [sum(c * X for c, X in zip(n, so64)) for n in ns]
def lie_id(basis):
    n = len(basis); Bm = np.array([b.ravel() for b in basis])
    ad = [np.array([np.linalg.lstsq(Bm.T, (X @ Y - Y @ X).ravel(), rcond=None)[0] for Y in basis]).T for X in basis]
    K = np.array([[np.trace(ad[i] @ ad[j]) for j in range(n)] for i in range(n)]); ev = np.linalg.eigvalsh((K + K.T) / 2)
    der = np.linalg.matrix_rank(np.array([(a @ b - b @ a).ravel() for a in basis for b in basis]), tol=1e-9) if n else 0
    return n, (int(np.sum(ev > 1e-9)), int(np.sum(ev < -1e-9)), int(np.sum(np.abs(ev) <= 1e-9))), der
n_, ksig, der = lie_id(stab)
P(f"Q1.3: joint stabiliser of G_eta and Q_E in so(6,4): dim {n_}, Killing signature {ksig}, derived dim {der}  [so(5)+so(3): dim 13, Killing (0,13,0), derived 13]")
# does it preserve the traceless-spatial block and the shift block?
leak_tl = max(np.linalg.norm(X @ Stl - Stl @ np.linalg.lstsq(Stl, X @ Stl, rcond=None)[0]) for X in stab)
leak_sh = max(np.linalg.norm(X @ np.eye(10)[:, idx_shift] - np.eye(10)[:, idx_shift] @ np.linalg.lstsq(np.eye(10)[:, idx_shift], X @ np.eye(10)[:, idx_shift], rcond=None)[0]) for X in stab)
P(f"      preserves the traceless-spatial block (leak {leak_tl:.1e}) and the shift block (leak {leak_sh:.1e})")
# Q1.4 the observer polarisation R_n: V- = shifts + negative eigendirection of G_eta on the (h00, s) block
Gls = lapse_s.T @ Geta @ lapse_s; wl, Ul = np.linalg.eigh(Gls)
neg_ls = lapse_s @ Ul[:, wl < 0]; pos_ls = lapse_s @ Ul[:, wl > 0]
Vminus = np.hstack([np.eye(10)[:, idx_shift], neg_ls]); Vplus = np.hstack([Stl, pos_ls])
# G-orthonormalise and build R_n = P+ - P-
def g_orth(Bm, sgn):
    Gb = Bm.T @ Geta @ Bm; L = np.linalg.cholesky(sgn * Gb); return Bm @ np.linalg.inv(L).T
Vp, Vm = g_orth(Vplus, +1), g_orth(Vminus, -1)
Rn = Vp @ Vp.T @ Geta - Vm @ Vm.T @ Geta * (-1) * (-1)
Rn = Vp @ (Vp.T @ Geta) + Vm @ (Vm.T @ Geta)          # P+ - P- with P+ = Vp Vp^T G, P- = -Vm Vm^T G (since G on V- is -1)
P(f"Q1.4: observer polarisation R_n: R_n^2 = 1: {np.allclose(Rn @ Rn, np.eye(10), atol=1e-8)}; G-symmetric: {np.allclose(Rn.T @ Geta, Geta @ Rn, atol=1e-8)}; "
  f"G(R_n .,.) positive: {np.all(np.linalg.eigvalsh((Geta @ Rn + (Geta @ Rn).T) / 2) > 1e-9)}; R_n = R_phys: {np.allclose(Rn, Rphys, atol=1e-8)}")
Ar = np.array([(X @ Rn - Rn @ X).ravel() for X in so64]).T
u, s, vt = np.linalg.svd(Ar); r = int(np.sum(s > 1e-9 * s[0]))
P(f"      stabiliser of R_n in so(6,4): dim {45 - r} (Pati-Salam = 21); Lorentz orbit of R_n: dim {np.linalg.matrix_rank(np.array([(X @ Rn - Rn @ X).ravel() for X in [np.linalg.solve(Geta, np.zeros((10,10)))]]) , tol=1e-9) if False else 'see below'}")
# Lorentz algebra acting on V: generators of so(1,3) and their action, then the orbit dimension of R_n
def genL(a, b):
    w = np.zeros((4, 4))
    for mu in range(4):
        for nu in range(4):
            w[mu, nu] = (1.0 if mu == a else 0.0) * eta[b, nu] - (1.0 if mu == b else 0.0) * eta[a, nu]
    return w
def rhoV(w): return np.array([vec(-(w.T @ E + E @ w)) for E in Bv]).T
lor = [rhoV(genL(a, b)) for (a, b) in [(2, 3), (3, 1), (1, 2), (0, 1), (0, 2), (0, 3)]]
orbit = np.array([(X @ Rn - Rn @ X).ravel() for X in lor])
P(f"      Lorentz orbit of R_n: dim {np.linalg.matrix_rank(orbit, tol=1e-9)} (expect 3: the boosts move it, the rotations fix it)")
out.update(Q11=float(res), evR=np.sort(evR.real).tolist(), stab_dim=n_, killing=ksig, Rn_is_pol=bool(np.allclose(Rn @ Rn, np.eye(10), atol=1e-8)), Rn_eq_Rphys=bool(np.allclose(Rn, Rphys, atol=1e-8)))
json.dump(out, open("../results/qg_q1_numbers.json", "w"), indent=1, default=str)
P("saved ../results/qg_q1_numbers.json")
