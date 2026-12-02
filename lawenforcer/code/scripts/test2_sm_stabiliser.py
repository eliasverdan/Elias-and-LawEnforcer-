"""Test 2: the Standard Model as the joint stabiliser of the polarisation R and the nu_R complex structure J_l.
V = R^10 with G = diag(+1_6, -1_4) in the orthonormal basis e_a, Gamma_a = Gamma(e_a) (fst_check2 conventions).
Spinor representation of X in so(6,4):  rho(X) = 1/4 sum_ab (X G)_ab Gamma_a Gamma_b,  [rho(X), Gamma(v)] = Gamma(X v).
"""
import json
import numpy as np
import scipy.linalg as sla
import fst_check3 as F3
from fst_check3 import (N, Gam, chi, chi_p, chi_m, P16, P16b, P4, P4b, PL, PR, C, Cinv, Jconj, Jvec, E6, E4,
                        pi_CC, opp, basis_AF, piA, l_segre, l_rank2, e4, e2R, g6, g4, chi6, chi4, I8, I4, close)

np.set_printoptions(precision=5, suppress=True, linewidth=150)
TOL = 1e-8
out = {}
G = np.diag([1.0] * 6 + [-1.0] * 4)
R = G.copy()                                    # polarisation R = diag(+1_6, -1_4), R^2 = 1
def Gamma_of(v):                                # Clifford multiplication by v in V (x) C
    return sum(v[a] * Gam[a] for a in range(10))
def rho(X):
    M = X @ G
    return 0.25 * sum(M[a, b] * Gam[a] @ Gam[b] for a in range(10) for b in range(10))
def real_span_dim(mats, tol=TOL):
    A = np.array([np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in mats])
    return int(np.linalg.matrix_rank(A, tol=tol * max(1.0, np.abs(A).max())))
def real_orth_basis(mats, tol=TOL):
    A = np.array([np.concatenate([m.real.ravel(), m.imag.ravel()]) for m in mats])
    u, s, vt = np.linalg.svd(A, full_matrices=False)
    k = int(np.sum(s > tol * max(1.0, s[0])))
    n = mats[0].shape[0]
    return [b[:n * n].reshape(n, n) + 1j * b[n * n:].reshape(n, n) for b in vt[:k]]
def inter_dim(A, B):
    return real_span_dim(A) + real_span_dim(B) - real_span_dim(list(A) + list(B))
def null_space(M, tol=TOL):
    u, s, vt = np.linalg.svd(M, full_matrices=True)
    r = int(np.sum(s > tol * max(1.0, s[0]))) if s.size else 0
    return vt[r:].conj().T

# ---- so(6,4) as a real matrix Lie algebra and its compact part ----
so64 = []
for a in range(10):
    for b in range(a + 1, 10):
        X = np.zeros((10, 10)); X[a, b] = 1.0; X[b, a] = 0.0
        # element e_a e_b^T G - e_b e_a^T G is in so(G): X = E_ab G - (E_ab G)^T G?  build directly: X = M G with M antisymmetric
        M = np.zeros((10, 10)); M[a, b] = 1.0; M[b, a] = -1.0
        so64.append(M @ G)
assert all(close(X.T @ G + G @ X, 0 * X) for X in so64) and real_span_dim(so64) == 45
compact = [X for X in so64 if (X[:6, 6:] == 0).all() and (X[6:, :6] == 0).all()]
assert len(compact) == 21
# verify the spinor representation
rng = np.random.default_rng(7)
Xr = sum(rng.normal() * X for X in so64); vr = rng.normal(size=10)
print("spinor rep check |[rho(X),Gamma(v)] - Gamma(Xv)| = %.1e" % np.max(np.abs(rho(Xr) @ Gamma_of(vr) - Gamma_of(vr) @ rho(Xr) - Gamma_of(Xr @ vr))))
print("rho of compact generators anti-Hermitian:", all(close(rho(X), -rho(X).conj().T) for X in compact))

# ======================= step 1: annihilator of the nu_R line =======================
def annihilator(l):
    M = np.array([Gam[a] @ l for a in range(10)]).T          # 32 x 10, columns Gamma_a l
    return null_space(M)                                      # 10 x k basis of L = {v : Gamma(v) l = 0}
l = l_segre
L = annihilator(l)
k = L.shape[1]
iso = np.max(np.abs(L.T @ G @ L))                             # bilinear form G on L (isotropy)
LLbar_rank = np.linalg.matrix_rank(np.hstack([L, np.conj(L)]), tol=1e-8)
print(f"\n[step 1] nu_R line: dim L_l = {k} (expect 5); max |G(L,L)| = {iso:.1e} (isotropic); rank[L, conj L] = {LLbar_rank} (10 means L ∩ conj L = 0)")
out["step1"] = dict(dimL=int(k), isotropy=float(iso), rank_L_Lbar=int(LLbar_rank))

# ======================= step 2: the complex structure J_l =======================
B = np.hstack([L, np.conj(L)])
Jl = B @ np.diag([1j] * k + [-1j] * k) @ np.linalg.inv(B)
Jl_real = np.max(np.abs(Jl.imag)); Jl = Jl.real
print(f"[step 2] J_l real: max|Im| = {Jl_real:.1e}; J_l^2 = -1: {close(Jl @ Jl, -np.eye(10))}; J^T G J = G: {close(Jl.T @ G @ Jl, G)}; "
      f"[J_l, R] = 0: {close(Jl @ R, R @ Jl)}; J_l in so(6,4): {close(Jl.T @ G + G @ Jl, 0 * G)}")
print("        J_l restricted to V+ (6x6 block):\n", Jl[:6, :6])
print("        J_l restricted to V- (4x4 block):\n", Jl[6:, 6:])
out["step2"] = dict(max_imag=float(Jl_real), J2=bool(close(Jl @ Jl, -np.eye(10))), JGJ=bool(close(Jl.T @ G @ Jl, G)), commutes_R=bool(close(Jl @ R, R @ Jl)))

# ======================= step 3: Hermitian signature and stabilisers =======================
H = L.conj().T @ G @ L                                        # Hermitian form G(x, conj y) on L  (sesquilinear)
H = (H + H.conj().T) / 2
evH = np.linalg.eigvalsh(H)
sig = (int(np.sum(evH > 1e-8)), int(np.sum(evH < -1e-8)))
print(f"[step 3] Hermitian form on L: eigenvalues {np.round(evH, 4)} -> signature {sig} (expect (3,2) up to overall sign convention)")
# alternative: complex dimensions of the definite blocks: V+ is J-invariant with G > 0: 6/2 = 3; V- : 4/2 = 2
def stab_dim(J, algebra):
    A = np.array([(J @ X - X @ J).ravel() for X in algebra]).T
    ns = null_space(A)
    return ns.shape[1], [sum(c * X for c, X in zip(n, algebra)) for n in ns.T]
d25, stab = stab_dim(Jl, so64)
d13, stabc = stab_dim(Jl, compact)
print(f"        dim Stab(J_l) in so(6,4) = {d25} (expect 25 = dim u(3,2)); dim Stab(J_l) ∩ (so(6)+so(4)) = {d13} (expect 13)")
# is the stabiliser closed under brackets (a subalgebra)?  check [stab, stab] ⊂ stab
brs = [a @ b - b @ a for a in stab for b in stab]
print("        stabiliser is a Lie subalgebra:", real_span_dim(stab + brs) == d25)
out["step3"] = dict(signature=sig, dim_stab=int(d25), dim_stab_compact=int(d13))

# ======================= step 4: compare with the step-one equalizer =======================
def equalizer_null(D):
    rows = []
    for (m, q) in basis_AF:
        a = pi_CC(m, q); Da = D @ a - a @ D
        rows.append(np.concatenate([(Da @ opp(b) - opp(b) @ Da).ravel() for b in piA]))
    Mx = np.array(rows).T
    Mr = np.vstack([Mx.real, Mx.imag])
    u, s, vt = np.linalg.svd(Mr, full_matrices=False)
    rank = int(np.sum(s > 1e-8 * max(1.0, s[0])))
    return vt[rank:]
D_maj = F3.majorana_on(l_segre)
nullv = equalizer_null(D_maj)
eq_elems = [sum(c * pi_CC(m, q) for c, (m, q) in zip(n, basis_AF)) for n in nullv]
print(f"[step 4] equalizer real dim = {len(eq_elems)} (step one: 24)")
# anti-Hermitian part: real coefficient vectors x with sum x_i (E_i + E_i^dag) = 0
Msym = np.array([np.concatenate([(x + x.conj().T).real.ravel(), (x + x.conj().T).imag.ravel()]) for x in eq_elems]).T
u, s, vt = np.linalg.svd(Msym, full_matrices=False)
nullc = vt[int(np.sum(s > 1e-8 * max(1.0, s[0]))):]
eq_anti = [sum(c * e for c, e in zip(n, eq_elems)) for n in nullc]
print(f"        anti-Hermitian part of the equalizer: real dim = {len(eq_anti)} (expect 13 = u(1)+su(2)+u(3))")
def tot(X):
    return X + Jconj(X)
E13 = [tot(a) for a in eq_anti]                               # action on H_F (both sectors)
B13 = [rho(X) for X in stabc]                                 # compact stabiliser of J_l on S
bivec = [rho(X) for X in compact]                             # all of so(6)+so(4) on S
print(f"        dim tot(equalizer_anti) = {real_span_dim(E13)}, dim rho(compact stabiliser) = {real_span_dim(B13)}, dim bivectors = {real_span_dim(bivec)}")
print(f"        dim [tot(equalizer_anti) ∩ bivectors] = {inter_dim(E13, bivec)}  ;  dim [tot(equalizer_anti) ∩ rho(stab_c)] = {inter_dim(E13, B13)}")
print(f"        dim [tot(equalizer_anti) + rho(stab_c)] = {real_span_dim(E13 + B13)}")
# the non-bivector direction of the equalizer: is it the centre of u(4) (6-vector i chi_+)?
sixv = 1j * chi_p
print(f"        dim [tot(equalizer_anti) + bivectors] - dim bivectors = {real_span_dim(E13 + bivec) - real_span_dim(bivec)} ; "
      f"tot(equalizer_anti) ⊂ bivectors + R·(i chi_+): {real_span_dim(E13 + bivec + [sixv]) == real_span_dim(bivec + [sixv])}")
# unimodular part of the equalizer: Tr_S restricted?  Chamseddine-Connes unimodularity: Tr(pi(a)) = 0 on the M4 block <=> tr(m) = 0
eq_unimod = []
Mtr = np.array([[np.trace(pi_CC(m, q) @ P4b).real, np.trace(pi_CC(m, q) @ P4b).imag] for (m, q) in basis_AF])   # trace of the M4 action
# coefficient vectors of eq_anti in the basis_AF basis are nullc rows (real); unimodular <=> sum c_i Tr(pi(e_i) P4b) = 0
tr_vec = np.array([np.trace(a @ P4b) for a in eq_anti])          # trace of the M4(C) action on the 4bar sector
A_tr = np.vstack([tr_vec.real, tr_vec.imag])
ns_tr = null_space(A_tr)
E12 = [tot(sum(c * a for c, a in zip(n, eq_anti))) for n in ns_tr.T]
print(f"        unimodular anti-Hermitian equalizer: real dim = {len(E12)} (expect 12); ⊂ bivectors: {inter_dim(E12, bivec) == len(E12)}; "
      f"⊂ rho(stab_c): {inter_dim(E12, B13) == len(E12)}; = tot(eq_anti) ∩ bivectors: {inter_dim(E12, bivec) == len(E12) and inter_dim(E13, bivec) == len(E12)}")
# the two 13-dimensional algebras differ by one direction each: the u(4) centre (6-vector) in the equalizer, rho(J_l) in the stabiliser
rJl = rho(Jl)
print(f"        rho(stab_c) = unimodular equalizer + R·rho(J_l): {real_span_dim(E12 + [rJl]) == 13 and inter_dim(E12 + [rJl], B13) == 13}; "
      f"rho(J_l) in tot(eq_anti): {inter_dim([rJl], E13) == 1}; i chi_+ in tot(eq_anti)+bivectors: {inter_dim([sixv], E13 + bivec) == 1}")
out["step4"] = dict(dim_eq=len(eq_elems), dim_eq_anti=len(eq_anti), dim_E13=real_span_dim(E13), dim_B13=real_span_dim(B13),
                    dim_E13_cap_bivec=inter_dim(E13, bivec), dim_E13_cap_B13=inter_dim(E13, B13), dim_E12=len(E12),
                    E12_in_B13=bool(inter_dim(E12, B13) == len(E12)))

# ======================= step 5: J_l on the 16, hypercharge =======================
rJ = rho(Jl)
idx16 = np.where(np.abs(np.diag(P16)) > 0.5)[0]
ev16 = np.linalg.eigvals(rJ[np.ix_(idx16, idx16)])
vals, counts = np.unique(np.round(ev16.imag, 6), return_counts=True)
print(f"\n[step 5] rho(J_l) on the 16: eigenvalues (imaginary parts) {vals} with multiplicities {counts} (expect three values, multiplicities 1,5,10)")
# charge generators (potential.py construction): T_BL on the 4-block of S(V+), T3R on 2_R, T3L on 2_L
E4m = np.array(e4).T
so6_8 = [0.5 * g6[a] @ g6[b] for a in range(6) for b in range(a + 1, 6)]
def fit(gens, target, block):
    A = np.array([block(g).ravel() for g in gens]).T
    x, *_ = np.linalg.lstsq(np.vstack([A.real, A.imag]), np.concatenate([target.ravel().real, target.ravel().imag]), rcond=None)
    Gx = sum(xc * g for xc, g in zip(x, gens))
    return Gx, np.linalg.norm(block(Gx) - target)
T_BL8, r1 = fit(so6_8, 0.5j * np.diag([1/3, 1/3, 1/3, -1.0]), lambda g: E4m.conj().T @ g @ E4m)
T_BL = np.kron(T_BL8, I4)
eps3 = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
def M4(a, b):
    return 0.5 * g4[a] @ g4[b] if a < b else -0.5 * g4[b] @ g4[a]
qA = [0.5 * (M4(j, k) + M4(0, i)) for (i, j, k) in eps3]
qB = [0.5 * (M4(j, k) - M4(0, i)) for (i, j, k) in eps3]
chi4L = (np.eye(4) + chi4) / 2
qL, qR = (qA, qB) if np.linalg.norm(chi4L @ qA[0] @ chi4L) > 1e-6 else (qB, qA)
idxL = np.where(np.abs(np.diag(chi4L)) > 0.5)[0]
e2L = [np.eye(4)[:, i] for i in idxL]
E2L, E2R = np.array(e2L).T, np.array(e2R).T
T3R4, r2 = fit(qR, 0.5j * np.diag([1.0, -1.0]), lambda g: E2R.conj().T @ g @ E2R)
T3L4, r3 = fit(qL, 0.5j * np.diag([1.0, -1.0]), lambda g: E2L.conj().T @ g @ E2L)
T_3R, T_3L = np.kron(I8, T3R4), np.kron(I8, T3L4)
print(f"        generator fits: B-L {r1:.1e}, T3R {r2:.1e}, T3L {r3:.1e}")
Y = T_3R + T_BL
# are Y, T_3R, T_BL in rho(stab_c)?  and is rho(J_l) a combination of T3R, T_BL?
def in_span(X, S):
    return inter_dim([X], S) == 1
print(f"        Y = T3R + T_BL in rho(stab_c): {in_span(Y, B13)}; T3R in rho(stab_c): {in_span(T_3R, B13)}; T_BL in rho(stab_c): {in_span(T_BL, B13)}; T3L in rho(stab_c): {in_span(T_3L, B13)}")
A = np.array([T_3R.ravel(), T_BL.ravel()]).T
coef, res, *_ = np.linalg.lstsq(np.vstack([A.real, A.imag]), np.concatenate([rJ.ravel().real, rJ.ravel().imag]), rcond=None)
print(f"        rho(J_l) = {coef[0]:+.4f} T3R {coef[1]:+.4f} T_BL ; residual {np.linalg.norm(np.vstack([A.real, A.imag]) @ coef - np.concatenate([rJ.ravel().real, rJ.ravel().imag])):.1e}")
evY = np.linalg.eigvals(Y[np.ix_(idx16, idx16)])
valsY, countsY = np.unique(np.round(evY.imag, 6), return_counts=True)
print(f"        Y on the 16: eigenvalues {valsY} multiplicities {countsY}  (SM one generation: 1/6 x6, -1/2 x2, -2/3 x3, 1/3 x3, 1 x1, 0 x1 up to overall sign)")
# which u(1) in stab_c is the 'extra' one (orthogonal to Y in the trace form) and does the nu_R Majorana vacuum break it?
extra = rJ - (np.trace(rJ.conj().T @ Y).real / np.trace(Y.conj().T @ Y).real) * Y
print(f"        |[Y, D_maj]| = {np.linalg.norm(Y @ D_maj - D_maj @ Y):.1e} (Y preserved by the nu_R vacuum); |[rho(J_l), D_maj]| = {np.linalg.norm(rJ @ D_maj - D_maj @ rJ):.3f}; "
      f"|[extra u(1), D_maj]| = {np.linalg.norm(extra @ D_maj - D_maj @ extra):.3f}")
print(f"        does rho(J_l) commute with su(2)_L generators: {all(close(rJ @ np.kron(I8, q), np.kron(I8, q) @ rJ) for q in qL)}; with su(2)_R: {all(close(rJ @ np.kron(I8, q), np.kron(I8, q) @ rJ) for q in qR)}")
out["step5"] = dict(J_eigs_16=[[float(v), int(c)] for v, c in zip(vals, counts)], coef_T3R_TBL=[float(coef[0]), float(coef[1])],
                    Y_eigs_16=[[float(v), int(c)] for v, c in zip(valsY, countsY)], Y_in_stab=bool(in_span(Y, B13)))

# ======================= step 6: Schmidt-rank-two line =======================
L2 = annihilator(l_rank2)
print(f"\n[step 6] Schmidt-rank-2 line: dim L = {L2.shape[1]} (5 would be pure; expect < 5) -> no maximal isotropic subspace, no complex structure")
print(f"        first-order equalizer real dims (fst_check3): Segre {F3.equalizer_dim(F3.majorana_on(l_segre))}, rank-2 {F3.equalizer_dim(F3.majorana_on(l_rank2))} (step one: 24 vs 13)")
out["step6"] = dict(dimL_rank2=int(L2.shape[1]))
# purity scan: annihilator dimension over random lines in the 16 and in the 4-sector R-doublet
dims = {}
for _ in range(20):
    v = rng.normal(size=32) + 1j * rng.normal(size=32); v = P16 @ v; v /= np.linalg.norm(v)
    d = annihilator(v).shape[1]; dims[d] = dims.get(d, 0) + 1
print(f"        annihilator dims for 20 random Weyl spinors in the 16: {dims} (a generic Weyl spinor of Spin(10) is not pure)")
json.dump(out, open("../results/test2_numbers.json", "w"), indent=1, default=str)
np.save("../results/test2_Jl.npy", Jl)
print("saved ../results/test2_numbers.json, test2_Jl.npy")

# ======================= step 4b: the SM algebra as the stabiliser of the vector l inside u(3)+u(2) =======================
A_l = np.array([(rho(X) @ l).ravel() for X in stabc]).T
ns_l = null_space(np.vstack([A_l.real, A_l.imag]))
stab_l = [rho(sum(c * X for c, X in zip(n, stabc))) for n in ns_l.T]
print(f"\n[step 4b] {{X in Stab(J_l) ∩ (so(6)+so(4)) : rho(X) l = 0}}: dim {len(stab_l)} (expect 12); equals the unimodular anti-Hermitian equalizer (SM algebra): {inter_dim(stab_l, E12) == 12 and len(stab_l) == 12}")
print(f"          rho(J_l) l = ({(l.conj() @ rho(Jl) @ l)/1j:.3f}) i l  (nonzero: J_l's own U(1) acts on the nu_R line and is what the Majorana condensate breaks); Y l = {np.linalg.norm(Y @ l):.1e}")
