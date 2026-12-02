# e2_structures.py - Agent G, Scoping EMJ, question E2 (15 Nov 2026).
# What natural structures of a Euclidean 4-geometry induce on the fibre tangent V = Sym^2(T*M):
# Kaehler (U(2)), hyperkaehler / half-flat (SU(2)_-), the twistor S^2, Weyl spinors and Weyl pairs (T^2), the round
# hemisphere's isotropy, and the Kaehler-Einstein saddles CP^2 and S^2 x S^2. Conventions in g_common.py; the Euclidean
# rotations are written in Lorentzian components (KE_i = -i K_i), so they act by complex matrices on V_C that are real
# on the slices V_E and V_T. The time direction used for the PS split is u = e_0.
import itertools
from collections import Counter
import numpy as np
from g_common import *

np.set_printoptions(precision=4, suppress=True, linewidth=150)
rng = np.random.default_rng(15112026)


def hdr(t):
    print("\n" + "=" * 110 + "\n" + t + "\n" + "=" * 110)


def comm(A, B):
    return A @ B - B @ A


def eig_space(M, lam, tol=1e-7):
    w, V = np.linalg.eig(M)
    return V[:, np.abs(w - lam) < tol]


def inter_dim(A, B):
    return A.shape[1] + B.shape[1] - rank(np.hstack([A, B]))


def plus_i_space(J):
    return eig_space(J, 1j, 1e-6)


# ---------------------------------------------------------------------------------------------------------------
hdr("0. so(4)_E = su(2)_+ (+) su(2)_- in Lorentzian components; self-dual complex structures on T_xM")
best = None
for s in (+1, -1):
    Ap = [(ROT[i] + s * KE[i]) / 2 for i in range(3)]
    Am = [(ROT[i] - s * KE[i]) / 2 for i in range(3)]
    err = max(np.linalg.norm(comm(a, b)) for a in Ap for b in Am)
    if best is None or err < best[0]:
        best = (err, s, Ap, Am)
err, SGN, AP, AM = best
print("max ||[A+_i, A-_j]|| =", f"{err:.1e}", "with sign", SGN)
# structure constants: [A_1, A_2] = c A_3
c = np.trace(comm(AP[0], AP[1]) @ np.linalg.pinv(AP[2])) / 4
print("[A+_1, A+_2] = c A+_3 with c =", np.round(c, 6), "; same for A-:", np.round(np.trace(comm(AM[0], AM[1]) @ np.linalg.pinv(AM[2])) / 4, 6))
def I_plus(n):
    n = np.asarray(n, float); n = n / np.linalg.norm(n)
    return 2 * sum(n[i] * AP[i] for i in range(3))
def I_minus(n):
    n = np.asarray(n, float); n = n / np.linalg.norm(n)
    return 2 * sum(n[i] * AM[i] for i in range(3))
Ip = I_plus([0, 0, 1]); Im = I_minus([0, 0, 1])
print("I+ = I+_(e3): I+^2 = -1 on C^4:", np.allclose(Ip @ Ip, -np.eye(4)), "; I-^2 = -1:", np.allclose(Im @ Im, -np.eye(4)),
      "; [I+, I-] = 0:", np.allclose(comm(Ip, Im), 0))
print("I+ e_0 =", np.round(Ip @ np.array([1, 0, 0, 0]), 4), " (= +-i e_3 in Lorentzian components, i.e. the Euclidean axis e3)")
# conjugation action of SO(3)_u on the S^2 of self-dual complex structures
X = sum(rng.normal() * R_ for R_ in ROT)
img = comm(X, Ip)
coef = [np.trace(img @ np.linalg.pinv(AP[i])) / 4 for i in range(3)]
print("[rotation, I+_(e3)] lies in su(2)_+ (residual):", f"{np.linalg.norm(img - sum(cf * AP[i] for i, cf in enumerate(coef))):.1e}",
      " -> SO(3)_u moves the twistor point: the S^2 of I+ is one SO(3)_u-orbit (no point fixed by u)")

# ---------------------------------------------------------------------------------------------------------------
hdr("1. KAEHLER structure I = I+_(e3), structure group U(2) = U(1)_+ x SU(2)_-")
RI = rho(Ip)
w = np.linalg.eigvals(RI)
print("eigenvalues of rho(I) on V_C:", Counter(np.round(w, 6)))
Vanti = np.hstack([eig_space(RI, 2j), eig_space(RI, -2j)])     # I-anti-invariant symmetric tensors (complex dim 6)
Vinv = eig_space(RI, 0)                                          # Hermitian symmetric tensors (dim 4, contains g)
for nm, Sp in (("V_I^anti", Vanti), ("V_I^inv", Vinv)):
    BEr = real_basis(Sp, conj_E); BTr = real_basis(Sp, conj_T)
    print(f"{nm}: complex dim {Sp.shape[1]};  G on its V_E-real points: {signature(form_on(BEr).real)};"
          f"  on its V_T-real points: {signature(form_on(BTr).real)}")
g_vec = m2v(ETA).astype(complex)[:, None]
print("trace direction g lies in V_I^inv:", rank(np.hstack([Vinv, g_vec])) == Vinv.shape[1])
Vp = BMAT[:, :6].astype(complex); Vm = BMAT[:, 6:].astype(complex)
print("relative position to the PS split of u = e0:  dim(V_I^anti cap V+) =", inter_dim(Vanti, Vp),
      ", dim(V_I^anti cap V-) =", inter_dim(Vanti, Vm), ", dim(V_I^inv cap V+) =", inter_dim(Vinv, Vp),
      ", dim(V_I^inv cap V-) =", inter_dim(Vinv, Vm))
print("||[rho(I), R(u)]|| =", round(np.linalg.norm(comm(RI, R_MAJ)), 4), " (V_I^anti is not R-invariant, so J_I = rho(I)/2 on it is not a J6)")
print("[A] SO(4)_E acts transitively on pairs (u, I) (S^3 x S^2), so these dimensions hold for EVERY time direction u.")
# U(2)-invariant G-orthogonal endomorphisms: commutant of {rho(I), rho(A-_i)} inside so(G)
SOB = []
for a in range(10):
    for b in range(a + 1, 10):
        A = np.zeros((10, 10)); A[a, b] = 1; A[b, a] = -1
        SOB.append(BMAT @ (A @ ETA10) @ BINV)
def commutant_in_so(gens):
    M = np.array([np.concatenate([comm(Y, X).flatten() for Y in gens]) for X in SOB]).T
    ns = nullspace(M)
    return [sum(c * X for c, X in zip(ns[:, k], SOB)) for k in range(ns.shape[1])]
CU2 = commutant_in_so([RI] + [rho(a) for a in AM])
print("dim_C of the U(2)-commutant in so(G_C):", len(CU2),
      "; every element kills V_I^inv:", all(np.linalg.norm(X @ Vinv) < 1e-8 for X in CU2),
      " -> no U(2)-invariant complex structure on V at any end (only rho(I)/2 on the 6-plane V_I^anti)")
# Are any of the 32 SO(2)_e3-invariant D5-type J's (e1_ends section E) invariant under U(1)_+ x SU(2)_-? (rebuild them)
R3 = rho(ROT[2]); R3b = BINV @ R3 @ BMAT
def so2_Js(R3b):
    def planes(idx):
        sub = R3b[np.ix_(idx, idx)]; w, V = np.linalg.eig(sub); out = []; used = np.zeros(len(w), bool)
        for q in (1, 2):
            for k in range(len(w)):
                if not used[k] and abs(w[k] - 1j * q) < 1e-8:
                    used[k] = True
                    for k2 in range(len(w)):
                        if not used[k2] and abs(w[k2] + 1j * q) < 1e-8:
                            used[k2] = True; break
                    P = np.zeros((10, 2)); P[idx, 0] = V[:, k].real; P[idx, 1] = V[:, k].imag; out.append((q, P))
        k0 = [k for k in range(len(w)) if abs(w[k]) < 1e-8]
        Z = np.zeros((10, len(k0)), complex); Z[idx, :] = V[:, k0]
        Zr = np.hstack([Z.real, Z.imag]); u_, s_, _ = np.linalg.svd(Zr); out.append((0, u_[:, :2]))
        return out
    pl = planes(list(range(6))) + planes(list(range(6, 10)))
    blocks = []
    for q, P in pl:
        sgn = np.sign(P[:, 0] @ ETA10 @ P[:, 0])
        a = P[:, 0] / np.sqrt(abs(P[:, 0] @ ETA10 @ P[:, 0]))
        b = P[:, 1] - (P[:, 1] @ ETA10 @ a) / (a @ ETA10 @ a) * a; b = b / np.sqrt(abs(b @ ETA10 @ b))
        blocks.append(np.outer(b, a @ ETA10 * sgn) - np.outer(a, b @ ETA10 * sgn))
    out = []
    for signs in itertools.product((1, -1), repeat=len(blocks)):
        out.append(BMAT @ sum(sg * Bk for sg, Bk in zip(signs, blocks)) @ BINV)
    return out
J32 = so2_Js(R3b)
nU1 = sum(np.linalg.norm(comm(J, rho(AP[2]))) < 1e-8 for J in J32)
nSU2 = sum(all(np.linalg.norm(comm(J, rho(a))) < 1e-8 for a in AM) for J in J32)
print(f"of the 32 R-commuting SO(2)_e3-invariant J's: {nU1} commute with U(1)_+ (rho(A+_3)), {nSU2} with SU(2)_-")
# Kaehler -> J4 through the soldering-type isometry Phi_u: (T_xM, Euclidean) -> V-(u)
def J4_from_complex_structure(I4, time_sign=+1):
    """Transport a Euclidean orthogonal complex structure I4 on T_xM (given in Lorentzian components, i.e. complex)
    to V-(u) via e_i -> unit shift u.e_i, e_tau -> time_sign * g^.  Returns an operator on V_C (zero on V+)."""
    C = np.diag([1j, 1, 1, 1])               # Euclidean components -> Lorentzian components for vectors (v_t = -i v_tau)
    IE = np.linalg.inv(C) @ I4 @ C           # real matrix in Euclidean components (tau, x, y, z)
    assert np.allclose(IE.imag, 0), "complex structure is not real in Euclidean components"
    IE = IE.real
    cols = [time_sign * G_HAT, BMAT[:, 6], BMAT[:, 7], BMAT[:, 8]]   # images of e_tau, e_x, e_y, e_z
    B4 = np.array(cols).T
    Pminus = BMAT[:, 6:] @ BINV[6:, :]
    return B4 @ IE @ np.linalg.pinv(B4) @ Pminus
J6ref = BMAT[:, :6] @ np.array([[0, -1, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0], [0, 0, 0, -1, 0, 0], [0, 0, 1, 0, 0, 0],
                                 [0, 0, 0, 0, 0, -1], [0, 0, 0, 0, 1, 0]]) @ BINV[:6, :]
print("J4 induced from a complex structure on T_xM via V-(u) = (T_xM, g_u) [needs u and a sign for the conformal mode]:")
for nm, I4 in (("self-dual I+_(e3)", Ip), ("anti-self-dual I-_(e3)", Im)):
    for ts in (+1, -1):
        J4 = J4_from_complex_structure(I4, ts); Jt = J6ref + J4
        ok = np.allclose(Jt @ Jt, -np.eye(10)) and is_so(Jt) and np.allclose(comm(Jt, R_MAJ), 0)
        sp = pure_spinor_of(plus_i_space(Jt))
        h = v2m(J4 @ G_HAT)
        print(f"   {nm:24s} conformal mode -> {ts:+d} e_tau : valid D5-type J = {ok}; <C4> = {blocks_of_spinor(sp[:, 0])[2]:+.0f};"
              f" n(J) = {np.round([h[0,1], h[0,2], h[0,3]], 3)}")
print("   -> the J4 class (L/R) is fixed only by (orientation of M) x (sign of the conformal-mode/time identification).")

# ---------------------------------------------------------------------------------------------------------------
hdr("2. HYPERKAEHLER / half-flat: holonomy SU(2)_-, the S^2 = {I+_n} parallel")
CSU2 = commutant_in_so([rho(a) for a in AM])
kills_trace = all(np.linalg.norm(X @ g_vec) < 1e-8 for X in CSU2)
spec = sorted(set(np.round(np.linalg.eigvals(sum(rng.normal() * X for X in CSU2)), 4))) if CSU2 else []
print("dim_C of the SU(2)_- commutant in so(G_C):", len(CSU2), "; every element kills the trace g:", kills_trace)
gen_X = sum(rng.normal() * X for X in CSU2)
print("a generic commutant element has eigenvalue 0 with multiplicity",
      int(np.sum(np.abs(np.linalg.eigvals(gen_X)) < 1e-7)), " -> no SU(2)_- -invariant J (the trivial isotypic part is 1-dim)")
print("the commutant is spanned by rho(su(2)_+) itself:",
      rank(np.array([X.flatten() for X in CSU2] + [rho(a).flatten() for a in AP]).T) == len(CSU2))

# ---------------------------------------------------------------------------------------------------------------
hdr("3. WEYL PAIRS (psi in S+, chi in S-) = T^2-structures: T^2 generated by A+_3, A-_3 (planes (0,3) and (1,2))")
T2 = [rho(AP[2]), rho(AM[2])]
# T^2-invariant G-orthogonal J's on the tetrad slice V_T: weight blocks
H = 0.731 * T2[0] + 0.277 * T2[1]
w, V = np.linalg.eig(H)
print("T^2 weights on V_C (pairs (a,b) = eigenvalues of rho(A+_3)/i, rho(A-_3)/i):")
wts = []
for k in range(10):
    v = V[:, k]
    a = np.vdot(v, T2[0] @ v) / np.vdot(v, v) / 1j; b = np.vdot(v, T2[1] @ v) / np.vdot(v, v) / 1j
    wts.append((round(a.real, 3), round(b.real, 3)))
print("   ", Counter(wts))
# zero-weight plane and its forms
Z0 = V[:, [k for k in range(10) if abs(w[k]) < 1e-8]]
print("zero-weight plane: G on V_E-real points", signature(form_on(real_basis(Z0, conj_E)).real),
      "; on V_T-real points", signature(form_on(real_basis(Z0, conj_T)).real),
      " (it is span(trace on P1, trace on P2): both null under the (9,1) form)")
# enumerate T^2-invariant J's on V_T: on each weight pair (w, -w) choose +-i on w; zero-weight plane +-rotation (V_T)
pairs = {}
for k in range(10):
    if abs(w[k]) > 1e-8:
        key = tuple(np.round([w[k].imag], 6))
        pairs.setdefault(abs(key[0]), []).append(k)
cands = []
nonzero = sorted(pairs.keys())
for signs in itertools.product((1, -1), repeat=len(nonzero) + 1):
    D = np.zeros(10, complex)
    for sg, key in zip(signs[:-1], nonzero):
        for k in pairs[key]:
            D[k] = 1j * sg * np.sign(w[k].imag)
    Jw = V @ np.diag(D) @ np.linalg.inv(V)
    # zero-weight plane: complex structure on its V_T-real points
    BZ = real_basis(Z0, conj_T).real if np.allclose(real_basis(Z0, conj_T).imag, 0) else real_basis(Z0, conj_T)
    BZc = real_basis(Z0, conj_T)
    Gz = form_on(BZc)
    # orthonormalise w.r.t. G (positive on V_T-real points)
    L = np.linalg.cholesky(Gz.real); BZo = BZc @ np.linalg.inv(L).T
    rot = np.array([[0, -1], [1, 0]]) * signs[-1]
    PZ = BZo @ rot @ np.linalg.pinv(BZo)
    # projector onto the zero-weight plane along the others
    Jfull = Jw + PZ @ (V[:, [k for k in range(10) if abs(w[k]) < 1e-8]] @ np.linalg.pinv(V)[[k for k in range(10) if abs(w[k]) < 1e-8], :])
    cands.append(Jfull)
valid = [J for J in cands if np.allclose(J @ J, -np.eye(10), atol=1e-8) and is_so(J, tol=1e-7)
         and np.allclose(conj_T(J @ np.eye(10)), J @ conj_T(np.eye(10).astype(complex)), atol=1e-8)]
print("T^2-invariant G-orthogonal J's real on V_T:", len(valid), "of", len(cands), "sign choices")
nR = [J for J in valid if np.allclose(comm(J, R_MAJ), 0, atol=1e-8)]
print("   of these, commuting with R(u = e0) (u in the plane P1 = (0,3)):", len(nR))
for J in nR:
    sp = pure_spinor_of(plus_i_space(J))
    h = v2m(J @ G_HAT)
    print("      blocks", blocks_of_spinor(sp[:, 0]), " n(J) =", np.round([h[0, 1], h[0, 2], h[0, 3]], 3))
# discrete isotropy (reflections r1 in P1 and r2 in P2: an orientation-preserving element of O(2) x O(2))
r1r2 = np.diag([1.0, 1.0, -1.0, -1.0])        # x -> x, y -> -y in P2... (0,3)-plane: t->t, z->-z ; (1,2)-plane: x->x, y->-y
r1r2 = np.diag([1.0, 1.0, -1.0, 1.0]) @ np.diag([1.0, 1.0, 1.0, -1.0])
Oi = np.linalg.inv(r1r2)
RG = np.array([m2v(Oi.T @ E @ Oi) for E in BASIS]).T
print("   invariant also under the reflection pair r1 r2 (S^2 x S^2 isotropy):",
      sum(np.allclose(comm(J, RG), 0, atol=1e-8) for J in valid))

# Weyl-pair-induced fibre pure spinors: the 16 under su(2)_+ (+) su(2)_-
SP = [spin_lift(rho(a)) for a in AP]; SM = [spin_lift(rho(a)) for a in AM]
print("spin lift check [S(X), gamma(v)] = gamma(X v):",
      max(np.linalg.norm(comm(spin_lift(rho(a)), gamma(e)) - gamma(rho(a) @ e)) for a in AP + AM for e in np.eye(10)) < 1e-9)
wch, Vch = np.linalg.eigh(CHI)
for chir in (+1, -1):
    P16 = Vch[:, np.abs(wch - chir) < 1e-6]
    CasP = -sum(P16.conj().T @ S @ S @ P16 for S in SP); CasM = -sum(P16.conj().T @ S @ S @ P16 for S in SM)
    print(f"chirality {chir:+d}: (j+, j-) content:", Counter((round((-1 + np.sqrt(1 + 4 * a.real)) / 2, 3), round((-1 + np.sqrt(1 + 4 * b.real)) / 2, 3))
                                                   for a, b in zip(np.linalg.eigvals(CasP), np.diag(np.linalg.inv(np.linalg.eig(CasP)[1]) @ CasM @ np.linalg.eig(CasP)[1])))
          if False else "")
    # simultaneous weights
    Hs = P16.conj().T @ (0.913 * SP[2] + 0.217 * SM[2] + 0.0371 * (SP[0] @ SP[0] + SP[1] @ SP[1] + SP[2] @ SP[2])
                         + 0.0113 * (SM[0] @ SM[0] + SM[1] @ SM[1] + SM[2] @ SM[2])) @ P16
    ww, VV = np.linalg.eig(Hs)
    table = []
    for k in range(16):
        x = P16 @ VV[:, k]; x = x / np.linalg.norm(x)
        a = np.vdot(x, SP[2] @ x) / 1j; b = np.vdot(x, SM[2] @ x) / 1j
        cp = -np.vdot(x, sum(S @ S for S in SP) @ x); cm = -np.vdot(x, sum(S @ S for S in SM) @ x)
        jp = (-1 + np.sqrt(1 + 4 * cp.real)) / 2; jm = (-1 + np.sqrt(1 + 4 * cm.real)) / 2
        Nx = annihilator(x)
        table.append((round(jp, 3), round(jm, 3), round(a.real, 3), round(b.real, 3), Nx.shape[1], x, Nx))
    print(f"chirality {chir:+d}: (j+, j-) multiplicities:", Counter((t[0], t[1]) for t in table))
    for (jp, jm, a, b, dimN, x, Nx) in table:
        extremal = (abs(abs(a) - jp) < 1e-6 and abs(abs(b) - jm) < 1e-6) and (max(jp, jm) > 1)
        if extremal:
            rL, rE, rT = real_index(Nx, conj_L), real_index(Nx, conj_E), real_index(Nx, conj_T)
            JT = J_from(Nx, conj_T)
            commR = np.linalg.norm(comm(JT, R_MAJ))
            print(f"   extremal weight (j+,j-)=({jp},{jm}) weight ({a:+.1f},{b:+.1f}): annihilator dim {dimN} (pure iff 5);"
                  f" real index L/E/T = {rL}/{rE}/{rT}; ||[J_T, R(u=e0)]|| = {commR:.3f}; blocks {blocks_of_spinor(x)}")

# ---------------------------------------------------------------------------------------------------------------
hdr("4. ROUND HEMISPHERE / S^4 isotropy and the Euclidean-natural involution")
Cas4 = sum(rho(X) @ rho(X) for X in ROT + KE)
print("isotropy SO(4) at the pole: Casimir multiplicities on V_C", Counter(np.round(np.linalg.eigvals(Cas4).real, 6)),
      "-> V = 9 + 1, no invariant J (odd-dimensional isotypic parts)")
Cas3 = sum(rho(X) @ rho(X) for X in ROT)
print("isotropy SO(3) on the slices tau > 0 (incl. the equator, where its normal becomes u): multiplicities",
      Counter(np.round(np.linalg.eigvals(Cas3).real, 6)), "-> 5 + 3 + 2, no invariant J [R 16 Sep Test 3]")
trP = np.outer(m2v(ETA), m2v(ETA) @ GL) / (m2v(ETA) @ GL @ m2v(ETA))
RE = np.eye(10) - 2 * trP          # flips the trace: SO(4)_E-invariant majorant of the (9,1) form
print("Euclidean-natural involution R_E (flip the conformal mode) commutes with so(4)_E:",
      all(np.allclose(comm(rho(X), RE), 0) for X in ROT + KE), "; G(., R_E .) on V_E-real points:",
      signature(form_on(np.array([(1j if (a == 0 and b > 0) else 1.0) * np.eye(10)[k] for k, (a, b) in enumerate(IDX)]).T, GL @ RE).real))
print("R_E vs the PS majorant R(u): ||R_E - R(u)|| =", round(np.linalg.norm(RE - R_MAJ), 4),
      " (R_E's split is 9 + 1: no J can commute with it; R(u)'s split 6 + 4 needs u)")

# ---------------------------------------------------------------------------------------------------------------
hdr("5. T^2-invariant J's against the PS majorant of OTHER time directions u = Lambda e0 (Lambda in SO(4)_E)")
def expm_c(A, terms=40):
    nrm = np.linalg.norm(A, 1); k = max(0, int(np.ceil(np.log2(nrm + 1e-300))) + 1) if nrm > 0.5 else 0
    B = A / (2 ** k); out = np.eye(A.shape[0], dtype=complex); term = np.eye(A.shape[0], dtype=complex)
    for n_ in range(1, terms):
        term = term @ B / n_; out = out + term
    for _ in range(k):
        out = out @ out
    return out
hits = []
special = {"u in P2 (rotate (tau,x) by pi/2)": (np.pi / 2) * KE[0]}
for name, Xg in list(special.items()) + [(f"random {k}", sum(rng.normal() * Y for Y in ROT + KE)) for k in range(30)]:
    Lg = expm_c(rho(Xg))                    # group element acting on V_C
    RL = Lg @ R_MAJ @ np.linalg.inv(Lg)     # PS majorant of the rotated time direction
    nc = sum(np.allclose(comm(J, RL), 0, atol=1e-7) for J in valid)
    hits.append((name, nc))
print("number of the 32 T^2-invariant J's commuting with R(Lambda e0):", hits[:3], "...; max over all =", max(h[1] for h in hits))
