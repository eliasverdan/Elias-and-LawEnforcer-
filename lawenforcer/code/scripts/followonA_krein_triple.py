"""Follow-on A: the finite geometry as an indefinite (Krein) spectral triple, with the pair selected by Test 1:
J = J_- = gamma_F J_+ (J^2 = -1, anticommutes with all Gamma), beta = chi_- (the paper's eta_+ up to sign;
all Gamma Krein-self-adjoint).  Krein form (psi,phi) = <psi, beta phi>, Krein adjoint D^x = beta D^dag beta.
1. menu: odd D with D^x = D, J D = D J; decomposition under su(4)+su(2)_L+su(2)_R; comparison with 10+126 / 120.
   Same for the other three (J, beta) pairs: the menu is Sym^2(16) iff kappa = +1 (m = 6) and Lambda^2(16) iff kappa = -1 (m = 2).
2. symmetry of the fermionic bilinear A(psi,chi) = (J psi, D chi) block by block.
3. inner fluctuations of a Chamseddine-Connes-form D_F with the Krein conditions; Higgs content.
4. proxy potential with the Euclidean trace on the Krein fluctuation space.
"""
import json, itertools
import numpy as np
import fst_check3 as F3
from fst_check3 import (N, Gam, chi, chi_p, chi_m, P16, P16b, P4, P4b, PL, PR, C, Cinv, E6, E4, pi_CC, opp, basis_AF, piA,
                        l_segre, e4, e2R, g4, I8, I4, close, decompose, span_basis, to_mats, D_dir, D_maj, majorana_on)

np.set_printoptions(precision=4, suppress=True, linewidth=150)
rng = np.random.default_rng(5)
out = {}
gamF = chi
Cp = C                       # J_+
Cm = gamF @ C                # J_-
def Jop(Cc):
    return lambda X: Cc @ np.conj(X) @ np.linalg.inv(Cc)
idx16 = np.where(np.abs(np.diag(P16)) > 0.5)[0]
idx16b = np.where(np.abs(np.diag(P16b)) > 0.5)[0]
idx_4L = np.where(np.abs(np.diag(P16 @ P4)) > 0.5)[0]      # (4,2,1) inside the 16
idx_4bR = np.where(np.abs(np.diag(P16 @ P4b)) > 0.5)[0]    # (4bar,1,2) inside the 16
def real_basis(mats, tol=1e-8):
    A = np.array([np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in mats])
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > tol * max(1.0, s[0])))
    return [b[:N * N].reshape(N, N) + 1j * b[N * N:].reshape(N, N) for b in vt[:k]]
def menu(Cc, beta):
    """real basis of {D odd : beta D^dag beta = D, J D J^-1 = D} for J = Cc o conj."""
    Jc = Jop(Cc)
    gens = []
    for i in idx16:
        for j in idx16b:
            for (r, c) in ((i, j), (j, i)):
                E = np.zeros((N, N), complex); E[r, c] = 1.0
                for Y in (E, 1j * E):
                    Z = (Y + beta @ Y.conj().T @ beta) / 2
                    Z = (Z + Jc(Z)) / 2
                    gens.append(Z)
    return real_basis(gens)
def bilinear(Cc, beta, D):
    """B[i,j] = (J e_i, D e_j) = <J e_i, beta D e_j> on the 16 (rows/cols in idx16)."""
    B = Cc.conj().T @ beta @ D
    return B[np.ix_(idx16, idx16)]
def sym_sign(B):
    n1, n2 = np.linalg.norm(B - B.T), np.linalg.norm(B + B.T)
    if n1 < 1e-9 * max(1, np.linalg.norm(B)): return "symmetric"
    if n2 < 1e-9 * max(1, np.linalg.norm(B)): return "antisymmetric"
    return f"neither (|B-B^T|={n1:.2e}, |B+B^T|={n2:.2e})"

# ================= 1. menus for all four (J, beta) pairs =================
print("=== 1. Dirac menus: odd D with beta D^dag beta = D and J D = D J ===")
pairs = {("J+", "chi_+"): (Cp, chi_p), ("J+", "chi_-"): (Cp, chi_m), ("J-", "chi_+"): (Cm, chi_p), ("J-", "chi_-"): (Cm, chi_m)}
mn_of = {("J+", "chi_+"): (2, 6), ("J+", "chi_-"): (6, 6), ("J-", "chi_+"): (6, 2), ("J-", "chi_-"): (2, 2)}   # from Test 1
kappa_of = {("J+", "chi_+"): -1, ("J+", "chi_-"): +1, ("J-", "chi_+"): +1, ("J-", "chi_-"): -1}
menus = {}
for key, (Cc, beta) in pairs.items():
    W = menu(Cc, beta)
    Dr = sum(rng.normal() * w for w in W)
    B = bilinear(Cc, beta, Dr)
    menus[key] = W
    print(f"({key[0]}, {key[1]}) (m,n)={mn_of[key]}, kappa={kappa_of[key]:+d}: real dim of menu = {len(W)} "
          f"(272 = Sym^2(16) real, 240 = Lambda^2(16) real); fermionic bilinear on the 16 is {sym_sign(B)}")
    out[f"menu_{key[0]}_{key[1]}"] = dict(dim=len(W), bilinear=sym_sign(B), mn=mn_of[key], kappa=kappa_of[key])
print("(reference: Euclidean Hilbert case J+, beta = 1: dim", len(menu(Cp, np.eye(N))), ", bilinear", sym_sign(bilinear(Cp, np.eye(N), sum(rng.normal() * w for w in menu(Cp, np.eye(N))))), ")")
WK = menus[("J-", "chi_-")]
print("\nDecomposition of the (J-, chi_-) Krein menu under su(4)+su(2)_L+su(2)_R (labels: C2 su4, C2 L, C2 R, -ad(omega)^2):")
decompose(WK, "Krein menu (J-, chi_-)")
print("expected for Lambda^2(16) = 120 = (1,2,2) 8 + (15,2,2) 120 + (6,3,1) 36 + (6,1,3) 36 + (10,1,1)+(10bar,1,1) 40  [real dims]")
print("expected for Sym^2(16) = 10+126: (1,2,2) 8 + (15,2,2) 120 + (6,1,1) 24 + (10bar,1,3) 60 + (10,3,1) 60")
print("\nDecomposition of the (J-, chi_+) menu (m=6) for comparison:")
decompose(menus[("J-", "chi_+")], "menu (J-, chi_+)")

# ================= 2. bilinear symmetry block by block for the Krein CC-form =================
print("\n=== 2. Krein CC-form D_F and the fermionic bilinear block by block ===")
beta = chi_m; JK = Jop(Cm)
def krein_props(D, name):
    print(f"{name}: odd {close(D @ gamF + gamF @ D, 0*D)}, Krein-self-adjoint {close(beta @ D.conj().T @ beta, D)}, "
          f"J_- commuting {close(JK(D), D)}, Hermitian {close(D, D.conj().T)}, anti-Hermitian {close(D, -D.conj().T)}")
y = rng.normal(size=4)
D_dirK = sum(y[b] * np.kron(I8, g4[b]) for b in range(4))            # real coefficients: Krein-self-adjoint, J_- real
krein_props(D_dirK, "D_dir^K = sum y_b (1 x g4_b), real y")
krein_props(D_dir, "Euclidean D_dir = i sum y_b (1 x g4_b)")
# Majorana line: Krein/J_- projection of |J_- l><beta l|
l = l_segre
X = np.outer(Cm @ np.conj(l), (beta @ l).conj())
Z = (X + beta @ X.conj().T @ beta) / 2; Z = (Z + JK(Z)) / 2
Z = (Z - gamF @ Z @ gamF) / 2                                            # odd part
print(f"Krein projection of the nu_R Majorana line |J_- l><beta l|: norm {np.linalg.norm(Z):.2e} (0 means the Majorana line is not in the Krein menu)")
# more generally: projection of the whole Euclidean Majorana-type (10bar,1,3)+(6,1,1) space onto the Krein menu
WKmat = np.array([w.ravel() for w in WK])
def proj_norm(D):
    v = D.ravel(); c = WKmat.conj() @ v            # coefficients (orthonormal real basis... complex inner product)
    # real-span projection: use real coordinates
    A = np.array([np.concatenate([w.real.ravel(), w.imag.ravel()]) for w in WK])
    vr = np.concatenate([D.real.ravel(), D.imag.ravel()])
    return np.linalg.norm(A.T @ (A @ vr)) / max(np.linalg.norm(vr), 1e-300)
print(f"relative norm of the projection onto the Krein menu: Euclidean D_maj(Segre) {proj_norm(D_maj):.2e}; Euclidean D_dir {proj_norm(D_dir):.2e}; i*D_dir {proj_norm(1j*D_dir):.2e}")
D_FK = D_dirK
B = bilinear(Cm, beta, D_FK)
Bdir = B[np.ix_([list(idx16).index(i) for i in idx_4L], [list(idx16).index(i) for i in idx_4bR])]
BL = B[np.ix_([list(idx16).index(i) for i in idx_4L], [list(idx16).index(i) for i in idx_4L])]
BR = B[np.ix_([list(idx16).index(i) for i in idx_4bR], [list(idx16).index(i) for i in idx_4bR])]
print(f"bilinear (J_- psi, D_F^K chi) on the 16: {sym_sign(B)}; Dirac block (4,2,1)x(4bar,1,2) norm {np.linalg.norm(Bdir):.3f}, "
      f"L-Majorana block norm {np.linalg.norm(BL):.1e}, R-Majorana block norm {np.linalg.norm(BR):.1e}")
Dr = sum(rng.normal() * w for w in WK); Br = bilinear(Cm, beta, Dr)
BLr = Br[np.ix_([list(idx16).index(i) for i in idx_4L], [list(idx16).index(i) for i in idx_4L])]
BRr = Br[np.ix_([list(idx16).index(i) for i in idx_4bR], [list(idx16).index(i) for i in idx_4bR])]
print(f"generic Krein-menu element: whole 16 {sym_sign(Br)}; L-Majorana block {sym_sign(BLr)} (norm {np.linalg.norm(BLr):.2f}); R-Majorana block {sym_sign(BRr)} (norm {np.linalg.norm(BRr):.2f})")
print("=> every Majorana block is antisymmetric: a one-family Majorana entry (nu_R nu_R in particular) vanishes identically;")
print("   a three-family Majorana matrix in this menu is antisymmetric (rank <= 2).")
out["bilinear"] = dict(whole=sym_sign(Br), L=sym_sign(BLr), R=sym_sign(BRr), majorana_line_norm=float(np.linalg.norm(Z)))

# ================= 3. inner fluctuations with the Krein conditions =================
print("\n=== 3. inner fluctuations of D_F^K (Krein physical projection) ===")
def real_closure_K(V):
    mats = to_mats(V)
    phys = []
    for X in mats:
        for Y in (X, beta @ X.conj().T @ beta, JK(X), beta @ JK(X).conj().T @ beta):
            for Yc in (Y, 1j * Y):
                Zc = (Yc + beta @ Yc.conj().T @ beta) / 2
                Zc = (Zc + JK(Zc)) / 2
                phys.append(Zc)
    return real_basis(phys)
piAhat = [JK(a) for a in piA]
def fluct(D, label):
    A1 = span_basis(a @ (D @ b - b @ D) for a in piA for b in piA)
    A1m = to_mats(A1)
    A2 = span_basis(ah @ (Xm @ bh - bh @ Xm) for ah in piAhat for Xm in A1m for bh in piAhat) if A1.shape[0] else np.zeros((0, N * N))
    W1 = real_closure_K(A1) if A1.shape[0] else []
    W2 = real_closure_K(A2) if A2.shape[0] else []
    print(f"{label}: dim_C Omega^1 = {A1.shape[0]}, dim_C second order = {A2.shape[0]}; physical (Krein-s.a., J_- real): first order {len(W1)} real, second order {len(W2)} real")
    if W1: decompose(W1, f"   {label} first-order physical")
    if W2: decompose(W2, f"   {label} second-order physical")
    return W1, W2
W1K, W2K = fluct(D_FK, "D_F^K = Krein bidoublet Dirac block")
# a Krein-menu 'Majorana-type' element on the nu_R line: the (6,1,3)+(10bar,1,1) directions that involve l
# take the projection of |J_- l><beta e| + ... over all e in the (4bar,1,2): the part of the menu supported on the R sector
WR = [w for w in WK if np.linalg.norm(w[np.ix_(idx_4bR, idx16b)]) + np.linalg.norm(w[np.ix_(idx16b, idx_4bR)]) > 1e-9 and np.linalg.norm(P4 @ P16 @ w) < 1e-9 and np.linalg.norm(w @ P4 @ P16) < 1e-9]
print(f"Krein-menu elements supported on the R-sector (Majorana-type, (6,1,3)+(10bar,1,1)): {len(WR)} basis elements found by filtering")
if WR:
    D_RK = WR[0]
    krein_props(D_RK, "one R-Majorana-type Krein element")
    fluct(D_dirK + D_RK, "D_F^K + R-Majorana-type element")
# charge check of the R-Majorana-type space: does any element commute with Q_em and su(3)?  (SM-singlet vev?)
# build Q_em and su(3) as in test2 (least squares)
so6_8 = [0.5 * F3.g6[a] @ F3.g6[b] for a in range(6) for b in range(a + 1, 6)]
E4m = np.array(e4).T
def fit(gens, target, block):
    A = np.array([block(g).ravel() for g in gens]).T
    x, *_ = np.linalg.lstsq(np.vstack([A.real, A.imag]), np.concatenate([target.ravel().real, target.ravel().imag]), rcond=None)
    return sum(xc * g for xc, g in zip(x, gens))
T_BL = np.kron(fit(so6_8, 0.5j * np.diag([1/3, 1/3, 1/3, -1.0]), lambda g: E4m.conj().T @ g @ E4m), I4)
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
def M4(a, b):
    return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]
qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]; qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
chi4L = (np.eye(4) + F3.chi4) / 2
qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
idxL = np.where(np.abs(np.diag(chi4L)) > 0.5)[0]; E2L = np.eye(4)[:, idxL]; E2R = np.array(e2R).T
T_3R = np.kron(I8, fit(qR, 0.5j * np.diag([1.0, -1.0]), lambda g: E2R.conj().T @ g @ E2R))
T_3L = np.kron(I8, fit(qL, 0.5j * np.diag([1.0, -1.0]), lambda g: E2L.conj().T @ g @ E2L))
Q_em = T_3L + T_3R + T_BL
# su(3): commutant of T_BL in so(6) minus T_BL
so6 = [np.kron(x, I4) for x in so6_8]
Mc = np.array([(g @ T_BL - T_BL @ g).ravel() for g in so6]).T
u_, s_, vt_ = np.linalg.svd(np.vstack([Mc.real, Mc.imag]), full_matrices=False)
u3 = [sum(c * g for c, g in zip(n, so6)) for n in vt_[int(np.sum(s_ > 1e-9)):]]
tb = T_BL / np.linalg.norm(T_BL)
su3 = [g - np.trace(g.conj().T @ tb) * tb for g in u3]; su3 = [g for g in su3 if np.linalg.norm(g) > 1e-9]
def invariant_subspace_dim(W, gens):
    """real dim of {Phi in span W : [g, Phi] = 0 for all g in gens}"""
    if not W: return 0
    A = np.vstack([np.array([(g @ w - w @ g).ravel() for w in W]).T for g in gens])
    Ar = np.vstack([A.real, A.imag])
    s = np.linalg.svd(Ar, compute_uv=False)
    return len(W) - int(np.sum(s > 1e-8 * max(1.0, s[0])))
print(f"SM-singlet directions (commuting with Q_em, su(3), T_3L) in: Krein menu {invariant_subspace_dim(WK, [Q_em, T_3L] + su3)}; "
      f"Euclidean menu {invariant_subspace_dim(menus[('J+', 'chi_-')], [Q_em, T_3L] + su3)} (the nu_R Majorana line)")
print(f"Q_em- and su(3)-preserving, PS-breaking directions (commute with Q_em, su(3), T_3L; not with T_3R or T_BL): "
      f"Krein {invariant_subspace_dim(WK, [Q_em, T_3L] + su3) - invariant_subspace_dim(WK, [Q_em, T_3L, T_3R, T_BL] + su3)}; "
      f"Euclidean {invariant_subspace_dim(menus[('J+', 'chi_-')], [Q_em, T_3L] + su3) - invariant_subspace_dim(menus[('J+', 'chi_-')], [Q_em, T_3L, T_3R, T_BL] + su3)}")

# ================= 4. proxy potential =================
print("\n=== 4. proxy potential V = 4 g^2 Tr(Phi^4) - mu^2 Tr(Phi^2) with the Euclidean trace on the Krein first-order space ===")
if W1K:
    Gm = np.array([[np.trace(a @ b).real for b in W1K] for a in W1K])
    ev = np.linalg.eigvalsh(Gm)
    print(f"Euclidean trace form Tr(E_i E_j) on the Krein bidoublet: eigenvalues {np.round(ev, 4)} -> signature ({np.sum(ev > 1e-9)},{np.sum(ev < -1e-9)})")
    Gh = np.array([[np.trace(a.conj().T @ b).real for b in W1K] for a in W1K])
    print(f"Hilbert form Tr(E_i^dag E_j): eigenvalues {np.round(np.linalg.eigvalsh(Gh), 4)}")
    # quartic on the unit sphere of the Hilbert form
    quart = []
    for _ in range(200):
        c = rng.normal(size=len(W1K)); Phi = sum(ci * w for ci, w in zip(c, W1K)); Phi /= np.sqrt(np.trace(Phi.conj().T @ Phi).real)
        quart.append((np.trace(np.linalg.matrix_power(Phi, 4)).real, np.trace(Phi @ Phi).real))
    quart = np.array(quart)
    print(f"on the Hilbert unit sphere of the Krein bidoublet: Tr(Phi^4) in [{quart[:,0].min():.4f}, {quart[:,0].max():.4f}], Tr(Phi^2) in [{quart[:,1].min():.4f}, {quart[:,1].max():.4f}]")
    print("=> with the Euclidean trace, Tr(Phi^2) is NEGATIVE on the whole Krein bidoublet: the universal mass term -mu^2 Tr(Phi^2) is +mu^2|Phi|^2, no symmetry breaking;")
    print("   there is no singlet direction in the Krein fluctuation space (no H field), so the doublet-splitting analysis of potential.py has no counterpart. PROXY ONLY.")
json.dump(out, open("../results/followonA_numbers.json", "w"), indent=1, default=str)
print("saved ../results/followonA_numbers.json")
