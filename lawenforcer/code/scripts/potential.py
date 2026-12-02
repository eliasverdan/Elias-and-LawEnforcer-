"""Spectral-action scalar potential of the derived Pati-Salam finite triple (fundamental-H scenario).

V(phi) = 4 g^2 Tr(Phi^4) - mu^2 Tr(Phi^2),  Phi = sum_i phi_i E_i over an orthonormal (Frobenius) basis of the
80-real physical fluctuation space (bidoublet 8 + H 72), phi_i canonically normalised real fields, mu^2 universal.
Derivation: a4 coefficient with E = -Phi^2 + i gamma^mu gamma5 D_mu Phi + ..., f0 = pi^2/(2 g^2) from the gauge term.
"""
import numpy as np
from math import pi, sqrt, log, exp
import itertools
import scipy.optimize as opt
import fst_check4 as F4
from fst_check4 import W1dir, W2, rspan_basis, N
from fst_check3 import D_dir, D_maj, chi, P4, P4b, PL, PR, Jconj, close, su4_pi, suL_pi, suR_pi, e4, e2R
from fst_check2 import g6, g4, chi6, chi4, I8, I4

np.set_printoptions(precision=5, suppress=True, linewidth=150)
gU = 0.5281                       # composite-scenario unified coupling (gut_rg.py)

# ---------- orthonormal field basis ----------
B_h = W1dir                       # 8 real, bidoublet
B_H = W2                          # 72 real, H = Sym^2(2_R x 4)
def gram(B):
    return np.array([[np.trace(a @ b).real for b in B] for a in B])
assert close(gram(B_h), np.eye(8)) and close(gram(B_H), np.eye(72))
E_s = D_maj / sqrt(np.trace(D_maj @ D_maj).real)
coef = np.array([np.trace(E_s @ b).real for b in B_H])
print("E_s (nu_R Majorana line) inside H-space: residual", np.linalg.norm(E_s - sum(c * b for c, b in zip(coef, B_H))))
basis9 = list(B_h) + [E_s]

# ---------- charge generators on S (anti-Hermitian), via least squares onto the compact bivectors ----------
so6 = [0.5 * np.kron(g6[a] @ g6[b], I4) for a in range(6) for b in range(a + 1, 6)]
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
def M4(a, b):
    return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]
qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]
qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
chi4L = (np.eye(4) + chi4) / 2
qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
so4L = [np.kron(I8, q) for q in qL]; so4R = [np.kron(I8, q) for q in qR]
# targets: on the 4-block of S(V+) (chi6=+1) in the e4 basis, B-L generator = (i/2) diag(1/3,1/3,1/3,-1); T3R on 2_R = (i/2)diag(1,-1)
E4 = np.array(e4).T                                   # 8x4, columns = e4 basis
def fit_generator(gens, target_block_fn):
    # least squares: sum_c x_c gens_c restricted to block = target
    A = np.array([target_block_fn(g).ravel() for g in gens]).T
    tgt = target_block_fn(None)
    x, *_ = np.linalg.lstsq(np.vstack([A.real, A.imag]), np.concatenate([tgt.ravel().real, tgt.ravel().imag]), rcond=None)
    G = sum(xc * g for xc, g in zip(x, gens))
    return G, np.linalg.norm(target_block_fn(G) - tgt)
def blk4(G):
    if G is None:
        return 0.5j * np.diag([1/3, 1/3, 1/3, -1.0])
    return E4.conj().T @ G[:8, :8] @ E4 if G.shape[0] == 8 else None
# work on the 8x8 S(V+) factor: so6 generators are kron(x, I4); extract x
so6_8 = [0.5 * g6[a] @ g6[b] for a in range(6) for b in range(a + 1, 6)]
T_BL8, r1 = fit_generator(so6_8, blk4)
T_BL = np.kron(T_BL8, I4)
e2L = [np.zeros(4, complex) for _ in range(2)]
idxL = np.where(np.abs(np.diag(chi4L)) > 0.5)[0]
for k in range(2): e2L[k][idxL[k]] = 1.0
E2L = np.array(e2L).T; E2R = np.array(e2R).T
def blkR(G):
    if G is None: return 0.5j * np.diag([1.0, -1.0])
    return E2R.conj().T @ G @ E2R
def blkL(G):
    if G is None: return 0.5j * np.diag([1.0, -1.0])
    return E2L.conj().T @ G @ E2L
T3R4, r2 = fit_generator(qR, blkR); T3L4, r3 = fit_generator(qL, blkL)
T_3R = np.kron(I8, T3R4); T_3L = np.kron(I8, T3L4)
print("generator fits (residuals): B-L %.1e, T3R %.1e, T3L %.1e" % (r1, r2, r3))
Q_em = T_3L + T_3R + T_BL   # T_BL already carries the factor 1/2: T_BL = (i/2)(B-L)
# check: nu_R line is Q-neutral and has T3R = +1/2 ... (E_s built from e4[3] x e2R[0])
l = np.kron(e4[3], e2R[0])
print("nu_R line: Q_em eigenvalue", (l.conj() @ Q_em @ l) / 1j, " T3R", (l.conj() @ T_3R @ l) / 1j, " (B-L)/2", (l.conj() @ T_BL @ l) / 1j)
# su(3) generators: so6 elements commuting with T_BL (stabiliser of the lepton line) -> project
def ad_norm(X, Y):
    return np.linalg.norm(X @ Y - Y @ X)
# SM check of E_s: it should commute with T_3L, su(3), Q_em (SM-preserving vacuum) and not with T3R/BL separately
print("E_s commutes with: T3L %.1e, Q_em %.1e; with T3R %.2f, B-L %.2f (these break)" % (ad_norm(T_3L, E_s), ad_norm(Q_em, E_s), ad_norm(T_3R, E_s), ad_norm(T_BL, E_s)))

# ---------- quartic tensor on the 9-dim (bidoublet + s) subspace ----------
nb = 9
T4 = np.zeros((nb, nb, nb, nb))
prods = {}
for a in range(nb):
    for b in range(nb):
        prods[(a, b)] = basis9[a] @ basis9[b]
for a in range(nb):
    for b in range(nb):
        AB = prods[(a, b)]
        for c in range(nb):
            for d in range(nb):
                T4[a, b, c, d] = np.trace(AB @ prods[(c, d)]).real
def Q4(phi):
    return np.einsum('abcd,a,b,c,d->', T4, phi, phi, phi, phi)
phi_test = np.random.default_rng(3).normal(size=nb)
Phi_test = sum(p * E for p, E in zip(phi_test, basis9))
print("quartic tensor check: %.2e" % abs(Q4(phi_test) - np.trace(np.linalg.matrix_power(Phi_test, 4)).real))
s_idx = 8
# Hessian in the bidoublet directions at h = 0, s = 1 (coefficient structure of h_i h_j s^2)
def hess_at_s(T4, s_idx, w=1.0):
    n = T4.shape[0]; Hs = np.zeros((8, 8))
    sl = [s_idx] * 4
    for i in range(8):
        for j in range(8):
            tot = 0.0
            for p in range(4):
                for q in range(4):
                    if p == q: continue
                    idx = list(sl); idx[p] = i; idx[q] = j
                    tot += T4[tuple(idx)]
            Hs[i, j] = tot
    return w**2 * Hs
Hs = hess_at_s(T4, s_idx)
evals, evecs = np.linalg.eigh(Hs)
print("\nbidoublet mass^2 shifts from <s>=w (units 4 g^2 w^2, before the universal -mu^2):", np.round(evals, 5))
lam_s = T4[8, 8, 8, 8]
print("s quartic: Tr(E_s^4) =", round(lam_s, 6), " (lambda_s = 4g^2 * this)")

# light subspace = eigenvectors with the smallest eigenvalue
light = evecs[:, np.isclose(evals, evals.min(), atol=1e-6)]
heavy = evecs[:, ~np.isclose(evals, evals.min(), atol=1e-6)]
print("unshifted doublet real dim:", light.shape[1], "; shifted doublet real dim:", heavy.shape[1])
def op_of(v):
    return sum(c * E for c, E in zip(v, B_h))
def neutral_directions(sub):
    M = np.array([ (Q_em @ op_of(sub[:, k]) - op_of(sub[:, k]) @ Q_em).ravel() for k in range(sub.shape[1])]).T
    u, s_, vt = np.linalg.svd(np.vstack([M.real, M.imag]), full_matrices=False)
    k = int(np.sum(s_ > 1e-8)); null = vt[k:]
    return [sub @ n for n in null]
# physical states: nu_L, e_L (T3L = +1/2, -1/2 on the lepton line), nu_R, e_R
diagL = np.array([ (e2L[k].conj() @ T3L4 @ e2L[k]) / 1j for k in range(2)]).real
nuL = np.kron(e4[3], e2L[int(np.argmax(diagL))]); eL = np.kron(e4[3], e2L[int(np.argmin(diagL))])
nuR = np.kron(e4[3], e2R[0]); eR = np.kron(e4[3], e2R[1])
for name, sub in [("unshifted doublet", light), ("shifted doublet", heavy)]:
    neut = neutral_directions(sub)
    ell = neut[0] / np.linalg.norm(neut[0]); E_ell = op_of(ell)
    m_up = abs(nuR.conj() @ E_ell @ nuL); m_dn = abs(eR.conj() @ E_ell @ eL)
    print(f"{name}: neutral real directions {len(neut)}; |<nu_R|E|nu_L>| = {m_up:.4f}, |<e_R|E|e_L>| = {m_dn:.4f}  -> {'up-type (H_u-like)' if m_up > m_dn else 'down-type (H_d-like)'}")
    lam_ell = np.einsum('abcd,a,b,c,d->', T4[:8, :8, :8, :8], ell, ell, ell, ell)
    c_ls = 0.5 * (ell @ Hs @ ell)
    lamH = 4 * gU**2 * lam_ell; lamHs = 4 * gU**2 * c_ls; lamS = 4 * gU**2 * lam_s
    lam_eff = lamH - lamHs**2 / (4 * lamS)
    print(f"   T(ell^4) = {lam_ell:.6f}  c(ell^2 s^2) = {c_ls:.6f}  T(s^4) = {lam_s:.6f}")
    print(f"   lambda_H = {lamH:.4f}  lambda_Hs = {lamHs:.4f}  lambda_s = {lamS:.4f}  -> lambda_eff = {lam_eff:.4f} ; lambda_SM = 4 lambda: no mixing {4*lamH:.4f}, with s mixing {4*lam_eff:.4f}")
    if name == "unshifted doublet":
        lam_unshift = (4*lamH, 4*lam_eff); E_unshift = E_ell
    else:
        lam_shift = (4*lamH, 4*lam_eff); E_shift = E_ell
print("   shifted-doublet mass^2 = %.4f w^2 ; s-fluctuation mass^2 = 8 lambda_s w^2 = %.4f w^2" % (4*gU**2*(evals.max()-evals.min()), 8*4*gU**2*lam_s))
E_ell = E_shift   # used below for the vertex test (the doublet that couples to nu_R)
# ---------- other H directions: do they mix with ell at tree level (cubic ell^2 X vertices)? ----------
# coefficient of ell^2 s X for X in the H-space orthogonal to s: from Tr(Phi^4) with Phi = ell E_ell + s E_s + x E_X
vert = []
for k in range(72):
    EX = B_H[k]
    if abs(np.trace(EX @ E_s).real) > 0.999: continue
    EXp = EX - np.trace(EX @ E_s).real * E_s
    nrm = sqrt(np.trace(EXp @ EXp).real)
    if nrm < 1e-8: continue
    EXp /= nrm
    # symmetrised coefficient of ell^2 s x: sum over orderings of Tr(E_ell E_ell E_s E_X)
    ops = [E_ell, E_ell, E_s, EXp]
    c = 0.0
    for perm in set(itertools.permutations(range(4))):
        c += np.trace(ops[perm[0]] @ ops[perm[1]] @ ops[perm[2]] @ ops[perm[3]]).real
    vert.append(abs(c))
print("max |ell^2 s X| vertex over the other H directions: %.2e (should vanish by SM gauge invariance)" % max(vert))

# ---------- vacuum selection by the universal-mass potential ----------
def ratio_min(B, n_starts=12, seed=0):
    rng = np.random.default_rng(seed)
    best = (np.inf, None)
    Bs = np.array([b.ravel() for b in B])
    def R(x):
        Phi = (x @ Bs).reshape(N, N)
        P2 = Phi @ Phi
        return np.trace(P2 @ P2).real / (np.trace(P2).real ** 2)
    for _ in range(n_starts):
        x0 = rng.normal(size=len(B)); x0 /= np.linalg.norm(x0)
        res = opt.minimize(R, x0, method='L-BFGS-B')
        if res.fun < best[0]:
            best = (res.fun, res.x / np.linalg.norm(res.x))
    return best
print("\nVacuum selection with the universal mass term (minimise Tr(Phi^4)/Tr(Phi^2)^2 on the unit sphere):")
rb, xb = ratio_min(B_h)
Phib = sum(c * E for c, E in zip(xb, B_h))
print("   bidoublet alone: min ratio = %.5f ; for comparison Tr(E_ell^4) = %.5f ; |[Q_em,Phi_min]| = %.3f ; |[T3R,Phi_min]| = %.3f" % (rb, lam_ell, ad_norm(Q_em, Phib), ad_norm(T_3R, Phib)))
rH, xH = ratio_min(B_H)
PhiH = sum(c * E for c, E in zip(xH, B_H))
sv = np.linalg.svd(PhiH, compute_uv=False)
print("   H alone: min ratio = %.5f ; Segre line Tr(E_s^4) = %.5f ; rank of Phi_min = %d ; |[Q_em,Phi_min]| = %.3f ; |[T3L,Phi_min]| = %.3f" % (rH, lam_s, int(np.sum(sv > 1e-6)), ad_norm(Q_em, PhiH), ad_norm(T_3L, PhiH)))
# su(3) check: generators of so6 commuting with T_BL
# u(3) = commutant of T_BL in so(6): solve [sum c_i so6_i, T_BL] = 0
Mc = np.array([(g @ T_BL - T_BL @ g).ravel() for g in so6]).T
u_, s_, vt_ = np.linalg.svd(np.vstack([Mc.real, Mc.imag]), full_matrices=False)
null_ = vt_[int(np.sum(s_ > 1e-9)):]
u3 = [sum(c * g for c, g in zip(n, so6)) for n in null_]
print("   commutant of B-L in su(4) has dim", len(u3), "(u(3) = 9 expected)")
# su(3) = part of u(3) orthogonal (Frobenius) to T_BL
tb = T_BL / np.linalg.norm(T_BL)
su3 = []
for g in u3:
    gp = g - np.trace(g.conj().T @ tb) * tb
    if np.linalg.norm(gp) > 1e-9: su3.append(gp / np.linalg.norm(gp))
def colour_breaking(Phi):
    return max(ad_norm(g, Phi) for g in su3)
print("   su(3) generators (B-L removed):", len(su3), "; H-space minimiser: max |[su(3) gen, Phi_min]| = %.3f ; Segre line: %.1e ; |[T_BL, Phi_H,min]| = %.3f" % (colour_breaking(PhiH), colour_breaking(E_s), ad_norm(T_BL, PhiH)))
np.save("phi_H_min.npy", PhiH); np.save("phi_b_min.npy", Phib)
svb = np.linalg.svd(Phib, compute_uv=False); print("   bidoublet minimiser singular values (nonzero):", np.round(svb[svb > 1e-6], 4))
rW, xW = ratio_min(list(B_h) + list(B_H), n_starts=8)
PhiW = sum(c * E for c, E in zip(xW, list(B_h) + list(B_H)))
print("   full 80-dim space: min ratio = %.5f ; bidoublet weight %.3f ; |[Q_em,Phi_min]| = %.3f" % (rW, np.linalg.norm(xW[:8])**2, ad_norm(Q_em, PhiW)))

# ---------- run lambda_SM from m_R to m_t and get m_H ----------
mR, Lam = 4.23e13, 2.414e15
v = 246.22; mt = 172.6; alphas = 0.118
MZ = 91.1876; a1 = 0.6 * (1 - 0.23121) * 127.951; a2 = 0.23121 * 127.951; a3 = 1 / 0.118
def rk4(f, y, t0, t1, n):
    h = (t1 - t0) / n; t = t0
    for _ in range(n):
        k1 = f(t, y); k2 = f(t + h/2, y + h*k1/2); k3 = f(t + h/2, y + h*k2/2); k4 = f(t + h, y + h*k3)
        y = y + h*(k1 + 2*k2 + 2*k3 + k4)/6; t += h
    return y
bps = (-31/3, -3.0, -7/3); bsm = (41/10, -19/6, -7.0)
def f_ps(t, s):
    g4, gL, gR, yt = s
    return np.array([bps[0]*g4**3, bps[1]*gL**3, bps[2]*gR**3, yt*(5.5*yt**2 - (45/4)*g4**2 - (9/4)*gL**2 - (9/4)*gR**2)]) / (16*pi**2)
def f_sm(t, s):
    g1, g2, g3, yt, lam = s
    gp2 = 0.6 * g1**2
    return np.array([bsm[0]*g1**3, bsm[1]*g2**3, bsm[2]*g3**3,
                     yt*(4.5*yt**2 - 8*g3**2 - 2.25*g2**2 - 0.85*g1**2),
                     24*lam**2 + 12*lam*yt**2 - 6*yt**4 - 3*lam*(3*g2**2 + gp2) + 0.375*(2*g2**4 + (g2**2 + gp2)**2)]) / (16*pi**2)
s = rk4(f_ps, np.array([gU, gU, gU, gU]), log(Lam), log(mR), 3000)
g4_, gL_, gR_, yt_ = s
a1m = 0.6 * (4*pi/gR_**2) + 0.4 * (4*pi/g4_**2)
print("\nRunning from m_R = %.2e (y_t(m_R) = %.3f) to m_t:" % (mR, yt_))
for label, lam0 in [("unshifted (H_d-like) light doublet, no mixing available", lam_unshift[0]),
                    ("shifted (H_u-like) doublet made light by tuning, no mixing", lam_shift[0]),
                    ("shifted (H_u-like) doublet made light by tuning, with s mixing", lam_shift[1])]:
    sm = rk4(f_sm, np.array([sqrt(4*pi/a1m), gL_, g4_, yt_, lam0]), log(mR), log(mt), 5000)
    lam_mt = sm[4]
    mH = sqrt(2*lam_mt)*v if lam_mt > 0 else float('nan')
    print("   %s = %.4f  ->  lambda(m_t) = %.4f  ->  m_H = %.1f GeV" % (label, lam0, lam_mt, mH))
# what lambda_SM(m_R) would give 125 GeV?
def mH_of(lam0):
    sm = rk4(f_sm, np.array([sqrt(4*pi/a1m), gL_, g4_, yt_, lam0]), log(mR), log(mt), 5000)
    return sqrt(2*sm[4])*v if sm[4] > 0 else -1
lo, hi = -0.6, 0.6
for _ in range(60):
    mid = (lo + hi) / 2
    (lo, hi) = (mid, hi) if mH_of(mid) < 125.2 else (lo, mid)
print("   lambda_SM(m_R) needed for m_H = 125.2 GeV: %.4f" % lo)
