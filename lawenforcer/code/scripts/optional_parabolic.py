"""Optional exploration (handoff sec. 10): the light-cone parabolic reduction.
N_v = v (.) T*X (maximal null 4-plane of (V, G_{-1/2}) for a null v).  Stab(N_v) in so(6,4): parabolic with Levi gl(4)+so(2).
Decompose the 16 under the Levi; compute Stab(N_v) ∩ (so(6)+so(4)) and Stab(N_v) ∩ u(3,2) (u(3,2) = Stab(J_l) from Test 2).
Identification of (V, G) with the Clifford R^{6,4}: G-orthonormal eigenbasis of the Gram matrix in the trace-orthonormal
symmetric-matrix basis (positive block first).  This fixes the Cartan datum as the observer polarisation of the frame e_0.
Report only.
"""
import json
import numpy as np
import fst_check2 as F
from fst_check2 import Gam, chi, P16, close, g6, g4, I8, I4

np.set_printoptions(precision=4, suppress=True, linewidth=150)
rng = np.random.default_rng(3)
out = {}
eta = np.diag([1.0, -1.0, -1.0, -1.0]); LAM = -0.5
pairs = [(m, n) for m in range(4) for n in range(m, 4)]
Bv = []
for (m, n) in pairs:
    E = np.zeros((4, 4))
    if m == n: E[m, m] = 1.0
    else: E[m, n] = E[n, m] = 1 / np.sqrt(2)
    Bv.append(E)
def vec(h): return np.array([np.trace(E @ h) for E in Bv])
def Gform(h, k): return np.trace(eta @ h @ eta @ k) + LAM * np.trace(eta @ h) * np.trace(eta @ k)
Gsym = np.array([[Gform(a, b) for b in Bv] for a in Bv])
w, U = np.linalg.eigh(Gsym)
order = np.concatenate([np.where(w > 0)[0], np.where(w < 0)[0]])
U = U[:, order]                                     # columns: G-orthonormal basis, positive first
G = np.diag([1.0] * 6 + [-1.0] * 4)
assert close(U.T @ Gsym @ U, G)
def to_clifford(x):                                 # coordinates in the symmetric basis -> Clifford orthonormal coordinates
    return U.T @ Gsym @ x                           # since U^T Gsym U = G and G^2 = 1: x = U c  =>  c = G U^T Gsym x ... check below
# check: x = U c  ->  c = U^{-1} x ;  U^{-1} = G U^T Gsym  (from U^T Gsym U = G)
Uinv = G @ U.T @ Gsym
assert close(Uinv @ U, np.eye(10))
# null 4-plane N_v
v_null = np.array([1.0, 0.0, 0.0, 1.0]); v_cov = eta @ v_null
Nv_sym = np.array([vec((np.outer(v_cov, e) + np.outer(e, v_cov)) / 2) for e in np.eye(4)]).T
Nv = Uinv @ Nv_sym                                  # 10 x 4 in Clifford coordinates
print("N_v totally null in Clifford coordinates: max|G(N,N)| = %.1e ; dim %d" % (np.max(np.abs(Nv.T @ G @ Nv)), np.linalg.matrix_rank(Nv)))
# so(6,4) basis and stabiliser of N_v
so64 = []
for a in range(10):
    for b in range(a + 1, 10):
        M = np.zeros((10, 10)); M[a, b] = 1; M[b, a] = -1
        so64.append(M @ G)
def null_space(M, tol=1e-9):
    u, s, vt = np.linalg.svd(M, full_matrices=True)
    r = int(np.sum(s > tol * max(1.0, s[0]))) if s.size else 0
    return vt[r:].T
Pperp = np.eye(10) - Nv @ np.linalg.pinv(Nv)       # projector killing N_v (Euclidean complement, fine for the linear condition)
A = np.array([(Pperp @ X @ Nv).ravel() for X in so64]).T
ns = null_space(A)
stabN = [sum(c * X for c, X in zip(n, so64)) for n in ns.T]
print("dim Stab(N_v) in so(6,4) =", len(stabN), "(parabolic: expect 45 - dim(so(6,4)/P) = 45 - 16 = 29? Levi gl(4)+so(2) = 17, nilradical 4x2 + Lambda^2(4) = 8+6 = 14 -> 31)")
# Levi and nilradical: the nilradical n = {X in stab : X V ⊂ N^perp, X N^perp ⊂ N, X N = 0 ...}; compute the derived structure numerically
def rho(X):
    M = X @ G
    return 0.25 * sum(M[a, b] * Gam[a] @ Gam[b] for a in range(10) for b in range(10))
# so(2) of the Levi: rotation of N^perp/N; gl(4): acts on N and dually on V/N^perp.  Identify the centre-ish elements:
# elements of stab that preserve N^perp and act as zero on N (nilradical + so(2)-part), etc.  Simplest: grade by the action on the flag N ⊂ N^perp ⊂ V.
Nperp = null_space((G @ Nv).T)                     # 10 x 6
Pn = Nv @ np.linalg.pinv(Nv); Pp = Nperp @ np.linalg.pinv(Nperp)
def grade_dims():
    # n = {X : X(V) ⊂ N^perp and X(N^perp) ⊂ N}  (strictly lowering the flag)
    A = np.vstack([np.array([((np.eye(10) - Pp) @ X).ravel() for X in stabN]).T,
                   np.array([((np.eye(10) - Pn) @ X @ Nperp).ravel() for X in stabN]).T])
    nsn = null_space(A)
    nil = [sum(c * X for c, X in zip(n, stabN)) for n in nsn.T]
    return nil
nil = grade_dims()
print("dim nilradical (X: V -> N^perp, N^perp -> N) =", len(nil), "; Levi dim =", len(stabN) - len(nil), "(expect gl(4)+so(2) = 17)")
# a Levi complement: choose a complement of N in N^perp (M, 2-dim, positive) and a complement of N^perp (N', 4-dim, null, dual to N): Levi = stabiliser of N, M, N'
# Build N' as an isotropic 4-plane dual to N: G-orthogonal complement of N^perp inside a chosen Lagrangian complement
# simpler: Levi = {X in stab : X(M) ⊂ M and X(N') ⊂ N'} for M = positive part of N^perp, N' = null complement chosen via Gram-Schmidt
wq, Wq = np.linalg.eigh(Nperp.T @ G @ Nperp); Mpos = Nperp @ Wq[:, wq > 1e-9]        # 10 x 2
# N': solve for 4 vectors y_i with G(y_i, N_j) = delta_ij, G(y_i, M) = 0, G(y_i, y_j) = 0 : take y = G-dual then isotropise
Y0 = np.linalg.lstsq(np.vstack([Nv.T @ G, Mpos.T @ G]), np.vstack([np.eye(4), np.zeros((2, 4))]), rcond=None)[0]   # 10 x 4 with G(N,y)=I, G(M,y)=0
S = Y0.T @ G @ Y0
Y = Y0 - 0.5 * Nv @ S                                # isotropise: G(Y,Y) = S - S = 0 ; keeps G(N,Y) = I
assert close(Y.T @ G @ Y, np.zeros((4, 4))) and close(Nv.T @ G @ Y, np.eye(4))
PM = Mpos @ np.linalg.pinv(Mpos); PY = Y @ np.linalg.pinv(Y)
A = np.vstack([np.array([((np.eye(10) - PM) @ X @ Mpos).ravel() for X in stabN]).T,
               np.array([((np.eye(10) - PY) @ X @ Y).ravel() for X in stabN]).T])
nsl = null_space(A)
levi = [sum(c * X for c, X in zip(n, stabN)) for n in nsl.T]
print("dim Levi complement (stabiliser of N, M, N') =", len(levi))
# so(2) generator: element of the Levi acting as zero on N and N' (rotation of M)
A = np.vstack([np.array([(X @ Nv).ravel() for X in levi]).T, np.array([(X @ Y).ravel() for X in levi]).T])
nso2 = null_space(A); so2 = [sum(c * X for c, X in zip(n, levi)) for n in nso2.T]
print("dim of the so(2) (Levi elements killing N and N') =", len(so2))
# gl(4): Levi elements killing M
A = np.array([(X @ Mpos).ravel() for X in levi]).T
ngl = null_space(A); gl4 = [sum(c * X for c, X in zip(n, levi)) for n in ngl.T]
print("dim of the gl(4) (Levi elements killing M) =", len(gl4))
# ---- the 16 under the Levi ----
idx16 = np.where(np.abs(np.diag(P16)) > 0.5)[0]
R2 = rho(so2[0]); R2_16 = R2[np.ix_(idx16, idx16)]
ev2 = np.linalg.eigvals(R2_16)
vals, counts = np.unique(np.round(ev2.imag / np.max(np.abs(ev2.imag)), 6), return_counts=True)
print("so(2) generator on the 16: normalised eigenvalues", vals, "multiplicities", counts, "(expect two charges with multiplicities 8, 8: Lambda^even(N) vs Lambda^odd(N))")
# gl(4) Casimir-like: the identity of gl(4) (scaling N by t, N' by -t): element of gl(4) commuting with all of gl(4)
Agl = np.array([[np.trace((X @ Yg - Yg @ X).T @ (X @ Yg - Yg @ X)) for Yg in gl4] for X in gl4])
# centre: X with [X, gl4] = 0
A = np.vstack([np.array([(X @ Yg - Yg @ X).ravel() for X in gl4]).T for Yg in gl4])
nc = null_space(A); centre = [sum(c * X for c, X in zip(n, gl4)) for n in nc.T]
print("dim centre of gl(4) part =", len(centre))
Rc = rho(centre[0])[np.ix_(idx16, idx16)]
evc = np.linalg.eigvals(Rc); valsc, countsc = np.unique(np.round(evc.real / np.max(np.abs(evc.real)), 4), return_counts=True)
print("gl(4)-centre (dilation) on the 16: normalised eigenvalues", valsc, "multiplicities", countsc, "(expect Lambda^k(N) weights: 1,4,6,4,1 pattern within the two chiral halves: (1,6,1) and (4,4))")
# joint: sl(4) Casimir on the 16
sl4 = [X - (np.trace(X @ np.linalg.pinv(centre[0])) / np.trace(centre[0] @ np.linalg.pinv(centre[0]))) * centre[0] for X in gl4]
# eigen-decomposition of the 16 under the commuting pair (so2, dilation)
Mjoint = R2_16 * 1.0 + np.pi * Rc
evj, Vj = np.linalg.eig(Mjoint)
labels = {}
for i in range(16):
    vv = Vj[:, i]
    key = (round(float((vv.conj() @ R2_16 @ vv).imag / np.max(np.abs(ev2.imag))), 3), round(float((vv.conj() @ Rc @ vv).real / np.max(np.abs(evc.real))), 3))
    labels[key] = labels.get(key, 0) + 1
print("joint (so(2) charge, dilation weight) on the 16 with multiplicities:", sorted(labels.items()))
out["levi_16"] = {str(k): int(v) for k, v in labels.items()}

# ---- intersections ----
compact = [X for X in so64 if (X[:6, 6:] == 0).all() and (X[6:, :6] == 0).all()]
def inter(A, B):
    MA = np.array([a.ravel() for a in A]); MB = np.array([b.ravel() for b in B])
    rA, rB = np.linalg.matrix_rank(MA, tol=1e-9), np.linalg.matrix_rank(MB, tol=1e-9)
    rAB = np.linalg.matrix_rank(np.vstack([MA, MB]), tol=1e-9)
    return rA + rB - rAB
def inter_basis(A, B):
    MA = np.array([a.ravel() for a in A]); MB = np.array([b.ravel() for b in B])
    # solve x MA = y MB
    Mx = np.vstack([MA, -MB]).T
    ns = null_space(Mx)
    return [sum(c * a for c, a in zip(n[:len(A)], A)) for n in ns.T]
sc = inter_basis(stabN, compact)
print("\nStab(N_v) ∩ (so(6)+so(4)): dim", len(sc))
# structure: is it so(3)+so(3)+u(1)... check brackets and Casimir-type invariants: dims of derived algebra
brs = [a @ b - b @ a for a in sc for b in sc]
print("   derived algebra dim", np.linalg.matrix_rank(np.array([b.ravel() for b in brs]), tol=1e-9) if brs else 0)
Rsc = [rho(X)[np.ix_(idx16, idx16)] for X in sc]
Cas = -sum(X @ X for X in Rsc)
evC = np.linalg.eigvalsh((Cas + Cas.conj().T) / 2); vC, cC = np.unique(np.round(evC, 4), return_counts=True)
print("   Casimir (sum -rho(X)^2 over an orthonormalised basis is basis dependent; raw sum) eigenvalues on the 16:", vC, "mult", cC)
# u(3,2) = Stab(J_l)
Jl = np.load("../results/test2_Jl.npy")
A = np.array([(Jl @ X - X @ Jl).ravel() for X in so64]).T
nsJ = null_space(A); u32 = [sum(c * X for c, X in zip(n, so64)) for n in nsJ.T]
print("dim u(3,2) =", len(u32))
sj = inter_basis(stabN, u32)
print("Stab(N_v) ∩ u(3,2): dim", len(sj), "(for the observer polarisation identification and the nu_R line of Test 2)")
brs = [a @ b - b @ a for a in sj for b in sj]
print("   derived algebra dim", np.linalg.matrix_rank(np.array([b.ravel() for b in brs]), tol=1e-9) if brs else 0)
# generic relative position: rotate the identification by a random element of SO(6)xSO(4) (changes the Cartan datum relative to N_v)
dims_c, dims_j = [], []
for _ in range(10):
    Xc = sum(rng.normal() * X for X in compact); Rot = np.eye(10)
    # exponentiate
    from scipy.linalg import expm
    Rot = expm(Xc)
    NvR = Rot @ Nv
    PperpR = np.eye(10) - NvR @ np.linalg.pinv(NvR)
    A = np.array([(PperpR @ X @ NvR).ravel() for X in so64]).T
    nsR = null_space(A); stabR = [sum(c * X for c, X in zip(n, so64)) for n in nsR.T]
    dims_c.append(inter(stabR, compact)); dims_j.append(inter(stabR, u32))
print("generic relative position (10 random SO(6)xSO(4) rotations of N_v): dim Stab ∩ compact =", dims_c, "; dim Stab ∩ u(3,2) =", dims_j)
out.update(dim_stabN=len(stabN), dim_nil=len(nil), dim_levi=len(levi), dim_stab_cap_compact=len(sc), dim_stab_cap_u32=len(sj), generic_c=dims_c, generic_j=dims_j)
json.dump(out, open("../results/optional_parabolic.json", "w"), indent=1, default=str)
print("saved ../results/optional_parabolic.json")

# ---- Lie-algebra identification of the two intersections via Killing form and centre ----
def lie_id(basis, name):
    n = len(basis)
    Bm = np.array([b.ravel() for b in basis])
    def coords(X):
        return np.linalg.lstsq(Bm.T, X.ravel(), rcond=None)[0]
    ad = [np.array([coords(X @ Yb - Yb @ X) for Yb in basis]).T for X in basis]
    K = np.array([[np.trace(ad[i] @ ad[j]) for j in range(n)] for i in range(n)])
    ev = np.linalg.eigvalsh((K + K.T) / 2)
    cen = null_space(np.vstack([np.array([(X @ Yb - Yb @ X).ravel() for X in basis]).T for Yb in basis])).shape[1]
    der = np.linalg.matrix_rank(np.array([(a @ b - b @ a).ravel() for a in basis for b in basis]), tol=1e-9)
    print(f"{name}: dim {n}, Killing form signature (+{np.sum(ev > 1e-9)}, -{np.sum(ev < -1e-9)}, 0:{np.sum(np.abs(ev) <= 1e-9)}), centre dim {cen}, derived dim {der}")
    return ev
lie_id(sc, "Stab(N_v) ∩ (so(6)+so(4))   [expect so(4)+so(2): Killing (0,6,1), centre 1, derived 6]")
lie_id(sj, "Stab(N_v) ∩ u(3,2)")
# 16 under Stab(N_v) ∩ compact: use the so(2) centre and the so(4) Casimir (Killing-orthonormalised on the derived algebra)
brs = [a @ b - b @ a for a in sc for b in sc]
Ab = np.array([b.ravel() for b in brs]); u_, s_, vt_ = np.linalg.svd(Ab, full_matrices=False)
der_sc = [vt_[i].reshape(10, 10) for i in range(int(np.sum(s_ > 1e-9)))]
# split so(4) = so(3)+so(3): Casimirs of the two ideals -> compute the centre of the associative algebra; simpler: eigenvalues of the full so(4) Casimir on the 16
Bm = np.array([b.ravel() for b in der_sc]); ad = [np.array([np.linalg.lstsq(Bm.T, (X @ Yb - Yb @ X).ravel(), rcond=None)[0] for Yb in der_sc]).T for X in der_sc]
K = np.array([[np.trace(ad[i] @ ad[j]) for j in range(len(der_sc))] for i in range(len(der_sc))]); Ki = np.linalg.inv(K)
R16 = [rho(X)[np.ix_(idx16, idx16)] for X in der_sc]
Cas = sum(Ki[i, j] * R16[i] @ R16[j] for i in range(len(der_sc)) for j in range(len(der_sc)))
evC = np.linalg.eigvals(Cas); vC, cC = np.unique(np.round(evC.real, 4), return_counts=True)
print("   so(4) Killing-Casimir on the 16: eigenvalues", vC, "multiplicities", cC)
# centre element of the 7-dim algebra on the 16
cz = null_space(np.vstack([np.array([(X @ Yb - Yb @ X).ravel() for X in sc]).T for Yb in sc]))
Zc = sum(c * X for c, X in zip(cz[:, 0], sc)); RZ = rho(Zc)[np.ix_(idx16, idx16)]
evz = np.linalg.eigvals(RZ); vz, czc = np.unique(np.round(evz.imag / np.max(np.abs(evz.imag)), 4), return_counts=True)
print("   centre of Stab(N_v) ∩ compact on the 16: normalised eigenvalues", vz, "multiplicities", czc)
# 16 under Stab(N_v) ∩ u(3,2): invariant subspaces (joint kernel of the nilpotent part) and centre action
cz2 = null_space(np.vstack([np.array([(X @ Yb - Yb @ X).ravel() for X in sj]).T for Yb in sj]))
print("   Stab(N_v) ∩ u(3,2): centre dim", cz2.shape[1])
for k in range(cz2.shape[1]):
    Zc2 = sum(c * X for c, X in zip(cz2[:, k], sj)); RZ2 = rho(Zc2)[np.ix_(idx16, idx16)]
    ev2 = np.linalg.eigvals(RZ2)
    print(f"     centre element {k}: eigenvalues on the 16 (rounded) {np.unique(np.round(ev2, 3))}")
Rsj = [rho(X)[np.ix_(idx16, idx16)] for X in sj]
# composition series length proxy: dimension of the joint kernel of all X in the derived algebra acting on the 16? -> invariant subspace dims
brsj = [a @ b - b @ a for a in sj for b in sj]
Abj = np.array([b.ravel() for b in brsj]); u_, s_, vt_ = np.linalg.svd(Abj, full_matrices=False)
der_sj = [vt_[i].reshape(10, 10) for i in range(int(np.sum(s_ > 1e-9)))]
lie_id(der_sj, "   derived algebra of Stab(N_v) ∩ u(3,2)")
