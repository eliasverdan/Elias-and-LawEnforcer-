# e1_ends.py - Agent G, Scoping EMJ, question E1 (15 Nov 2026).
# Complex structures compatible with the fibre's quadratic form at the three ends:
#   L = Lorentzian fibre (6,4) [slice V_L], T = rotated tetrad end V+ (+) iV- (10,0) [V_T],
#   E = geometric Euclidean fibre (9,1) [V_E].  Conventions in g_common.py.
import numpy as np
from g_common import *

np.set_printoptions(precision=4, suppress=True, linewidth=150)
rng = np.random.default_rng(20261115)


def expm(A, terms=30):
    nrm = np.linalg.norm(A, 1)
    k = max(0, int(np.ceil(np.log2(nrm + 1e-300))) + 1) if nrm > 0.5 else 0
    B = A / (2 ** k)
    out = np.eye(A.shape[0], dtype=complex); term = np.eye(A.shape[0], dtype=complex)
    for n in range(1, terms):
        term = term @ B / n; out = out + term
    for _ in range(k):
        out = out @ out
    return out


def hdr(t):
    print("\n" + "=" * 110 + "\n" + t + "\n" + "=" * 110)


def so_basis(compact_only=None):
    """Real basis of so(G) in E-coordinates (45), optionally only k (=[X,R]=0, 21) or only p (24)."""
    out = []
    for a in range(10):
        for b in range(a + 1, 10):
            A = np.zeros((10, 10)); A[a, b] = 1; A[b, a] = -1
            same = (a < 6) == (b < 6)
            if compact_only is True and not same: continue
            if compact_only is False and same: continue
            Xb = A @ ETA10          # X_b in so(eta10)
            out.append(BMAT @ Xb @ BINV)
    return out


def stab_dim(J, basis):
    M = np.array([(X @ J - J @ X).flatten() for X in basis]).T
    return len(basis) - rank(np.vstack([M.real, M.imag]))


def J_block(pairs):
    Jb = np.zeros((10, 10))
    for (a, b) in pairs:
        Jb[b, a] = 1; Jb[a, b] = -1      # b_a -> b_b, b_b -> -b_a
    return BMAT @ Jb @ BINV


def plus_i_space(J):
    w, V = np.linalg.eig(J)
    return V[:, np.abs(w - 1j) < 1e-6]


# ------------------------------------------------------------------------------------------------------------
hdr("A. The three slices and their forms")
BE = np.array([(1j if (a == 0 and b > 0) else 1.0) * np.eye(10)[k] for k, (a, b) in enumerate(IDX)]).T
BT = np.hstack([BMAT[:, :6], 1j * BMAT[:, 6:]])
print("signature of G on V_L (Lorentzian real slice)      :", signature(form_on(BMAT.astype(complex)).real))
print("signature of G on V_E (Euclidean real slice)       :", signature(form_on(BE).real))
print("signature of G on V_T = V+ (+) iV- (tetrad end)    :", signature(form_on(BT).real))
print("check: V_E basis is conj_E-real:", np.allclose(conj_E(BE), BE), "; V_T basis is conj_T-real:", np.allclose(conj_T(BT), BT))
ok = all(is_so(rho(X)) for X in ROT + BOOST + KE)
print("rho(so(1,3)) and rho(so(4)_E) lie in so(G_C):", ok)
print("||[rho(J_i), R]|| =", [round(np.linalg.norm(rho(X) @ R_MAJ - R_MAJ @ rho(X)), 12) for X in ROT],
      " ||{rho(K_i), R}|| =", [round(np.linalg.norm(rho(X) @ R_MAJ + R_MAJ @ rho(X)), 12) for X in BOOST])
def commutes_conj(X, conj):
    v = rng.normal(size=10) + 1j * rng.normal(size=10)
    return np.allclose(conj((X @ v)[:, None]).ravel(), X @ conj(v[:, None]).ravel())
print("so(4)_E acts by real operators on V_E:", all(commutes_conj(rho(X), conj_E) for X in ROT + KE),
      "; on V_T:", all(commutes_conj(rho(X), conj_T) for X in ROT + KE),
      "; on V_L:", all(commutes_conj(rho(X), conj_L) for X in ROT + KE))
print("so(1,3) acts by real operators on V_L:", all(commutes_conj(rho(X), conj_L) for X in ROT + BOOST))
print("SO(4)_E does NOT preserve the 6/4 split: ||[rho(KE_i), R]|| =",
      [round(np.linalg.norm(rho(X) @ R_MAJ - R_MAJ @ rho(X)), 4) for X in KE])
trP = np.outer(m2v(ETA), m2v(ETA) @ GL) / (m2v(ETA) @ GL @ m2v(ETA))   # G-orthogonal projector on the trace line
print("SO(4)_E preserves traceless (+) trace on V_C: ||[rho(KE_i), P_trace]|| =",
      [round(np.linalg.norm(rho(X) @ trP - trP @ rho(X)), 12) for X in KE])

# ------------------------------------------------------------------------------------------------------------
hdr("B. The D5-class complex structure J_std (record's J_ell block form) and its three real indices")
PAIRS6 = [(0, 1), (2, 3), (4, 5)]; PAIRS4 = [(6, 7), (8, 9)]
Jstd = J_block(PAIRS6 + PAIRS4)
print("J^2 = -1:", np.allclose(Jstd @ Jstd, -np.eye(10)), "; J in so(G):", is_so(Jstd),
      "; [J,R] = 0:", np.allclose(Jstd @ R_MAJ, R_MAJ @ Jstd), "; J in so(G R) (tetrad form):", is_so(Jstd, GL @ R_MAJ))
N = plus_i_space(Jstd)
s = pure_spinor_of(N)
print("dim N =", N.shape[1], "; N isotropic:", np.allclose(N.T @ GL @ N, 0), "; dim of pure spinor line:", s.shape[1])
print("pure spinor blocks (<CHI>, <C6>, <C4>):", blocks_of_spinor(s[:, 0]))
print("real index of N:  on V_L =", real_index(N, conj_L), "  on V_T =", real_index(N, conj_T), "  on V_E =", real_index(N, conj_E))
K = so_basis(True); P_ = so_basis(False); ALL = K + P_
print("stabiliser of J_std: in k = so(6)+so(4) (21):", stab_dim(Jstd, K), " -> PS-orbit dim", 21 - stab_dim(Jstd, K))
print("                     in so(G) = so(6,4) (45):", stab_dim(Jstd, ALL), " -> SO(6,4)-orbit dim", 45 - stab_dim(Jstd, ALL))
# compact real form so(Q_T) = k + i p acting on V_T
ALLT = K + [1j * X for X in P_]
print("                     in so(Q_T) = so(10) (45):", stab_dim(Jstd, ALLT), " -> SO(10)-orbit dim", 45 - stab_dim(Jstd, ALLT))
# the real null vector of N at the Euclidean end
NE = np.hstack([N, conj_E(N)])
w = nullspace(np.hstack([N, -conj_E(N)]))
r = N @ w[:5, 0]
r = r + conj_E(r[:, None]).ravel()           # fix the phase: N cap conj_E(N) is a conj_E-invariant line
if np.linalg.norm(r) < 1e-8:
    r = 1j * (N @ w[:5, 0]); r = r + conj_E(r[:, None]).ravel()
r = r / np.linalg.norm(r)
print("N cap conj_E(N) is spanned by r (E-coordinates, labels", IDX, "):\n   r =", np.round(r, 4))
print("   G(r,r) =", np.round(r @ GL @ r, 12), "; conj_E-real:", np.allclose(conj_E(r[:, None]).ravel(), r))
print("   (i.e. r = conformal mode + i * shift along n: in Euclidean components a REAL null vector, trace + h_tau,n)")
print("four orientation classes of R-commuting J (pure-spinor blocks):")
for name, pairs in [("J6 +, J4 +", PAIRS6 + PAIRS4), ("J6 +, J4 -", PAIRS6 + [(6, 7), (9, 8)]),
                    ("J6 -, J4 +", [(0, 1), (2, 3), (5, 4)] + PAIRS4), ("J6 -, J4 -", [(0, 1), (2, 3), (5, 4), (6, 7), (9, 8)])]:
    Jc = J_block(pairs); sc = pure_spinor_of(plus_i_space(Jc))
    print(f"   {name}: blocks {blocks_of_spinor(sc[:, 0])};  -J has blocks {blocks_of_spinor(pure_spinor_of(plus_i_space(-Jc))[:, 0])}")

# ------------------------------------------------------------------------------------------------------------
hdr("C. Real indices of ALL pure spinors at each end (random maximal isotropic subspaces g.N, g in SO(10,C))")
counts = {"L": {}, "T": {}, "E": {}}
for trial in range(300):
    A = rng.normal(size=(10, 10)) + 1j * rng.normal(size=(10, 10)); A = A - A.T
    Xb = A @ ETA10; X = BMAT @ Xb @ BINV
    Ng = expm(0.7 * X) @ N
    for key, cj in (("L", conj_L), ("T", conj_T), ("E", conj_E)):
        ri = real_index(Ng, cj); counts[key][ri] = counts[key].get(ri, 0) + 1
print("real-index histogram over 300 random pure spinors (one chirality):", counts)
# non-generic Lorentzian orbits: real index 2 and 4 examples (the null 4-plane N_l of G_INVENTORY O6)
l = np.array([1.0, 0, 0, 1.0])                      # null vector of eta
Nl = np.array([m2v(np.outer(l, e) + np.outer(e, l)) for e in np.eye(4)]).T
print("N_l = l.T*M: dim", rank(Nl), ", G|N_l = 0:", np.allclose(Nl.T @ GL @ Nl, 0), ", real index on V_L =", real_index(Nl, conj_L))
print("[A] constraint: real index r satisfies r = p mod 2, r <= min(p,q): (6,4) -> {0,2,4}; (10,0) -> {0}; (9,1) -> {1}.")
print("    So at the geometric Euclidean end NO maximal isotropic subspace has r = 0: no G-orthogonal complex structure.")

# ------------------------------------------------------------------------------------------------------------
hdr("D. Dictionary: every D5-class J fixes an oriented spatial axis n(J) = J g^ and a unit shear sigma(J) = J ell^")
def Ok(theta):
    return expm(sum(t * Rm for t, Rm in zip(theta, ROT))).real
def rho_g(O):   # group action on forms: h -> O^{-T} h O^{-1}
    Oi = np.linalg.inv(O)
    return np.array([m2v(Oi.T @ E @ Oi) for E in BASIS]).T
def n_of(J):
    h = v2m(J @ G_HAT); return np.array([h[0, 1], h[0, 2], h[0, 3]]), h
def sigma_of(J):
    return v2m(J @ ELL_HAT)
maxbad = 0.0; eq_err = 0.0; cls = set()
for trial in range(200):
    kX = sum(rng.normal() * X for X in K)
    kk = expm(kX).real
    Jk = kk @ Jstd @ np.linalg.inv(kk)
    n, h = n_of(Jk); sg = sigma_of(Jk)
    maxbad = max(maxbad, abs(h[0, 0]), np.linalg.norm(h[1:, 1:]), abs(sg[0, 0]), np.linalg.norm(sg[0, 1:]), abs(np.trace(sg[1:, 1:])))
    O = Ok(rng.normal(size=3)); RG = rho_g(O)
    Jr = RG @ Jk @ np.linalg.inv(RG)
    n2, _ = n_of(Jr); sg2 = sigma_of(Jr)
    O3 = O[1:, 1:]
    eq_err = max(eq_err, np.linalg.norm(n2 - O3 @ n), np.linalg.norm(sg2[1:, 1:] - O3 @ sg[1:, 1:] @ O3.T))
    cls.add(blocks_of_spinor(pure_spinor_of(plus_i_space(Jk))[:, 0]))
print("200 random PS-conjugates of J_std: max non-shift part of J g^ and non-(traceless spatial) part of J ell^ =", f"{maxbad:.2e}")
print("equivariance under random spatial rotations O: max |n(OJO^-1) - O n(J)|, |sigma - O sigma O^T| =", f"{eq_err:.2e}")
print("pure-spinor block classes met (PS-conjugation keeps the class):", cls)
print("|n(J)| for J_std:", np.round(np.linalg.norm(n_of(Jstd)[0]), 6), " n(J_std) =", np.round(n_of(Jstd)[0], 6))
# stabiliser of J_std inside so(3)_u
M = np.array([(rho(X) @ Jstd - Jstd @ rho(X)).flatten() for X in ROT]).T
ns = nullspace(np.vstack([M.real, M.imag]))
print("so(3)_u stabiliser of J_std: dim", ns.shape[1], "; axis (theta vector) =", np.round(ns[:, 0].real / np.linalg.norm(ns[:, 0]), 6) if ns.shape[1] else None)
# bijection J4 <-> n inside one class: build J4(n) for random n and check the class is constant and n(J) = n
def J4_of_n(n, orient=+1):
    """J4: g^ -> shift along n (unit, G-normalised), shift(n) -> -g^, rotation +-90 deg on the shifts perpendicular to n."""
    n = n / np.linalg.norm(n)
    e = np.cross(n, [1.0, 0.3, 0.2]); e /= np.linalg.norm(e); f = np.cross(n, e)
    sh = lambda w: m2v(np.outer([1, 0, 0, 0], np.r_[0, w]) + np.outer(np.r_[0, w], [1, 0, 0, 0])) / np.sqrt(2)
    cols = [G_HAT, sh(n), sh(e), sh(f)]          # G-orthonormal (negative) basis of V-
    B4 = np.array(cols).T
    J4b = np.zeros((4, 4)); J4b[1, 0] = 1; J4b[0, 1] = -1; J4b[3, 2] = orient; J4b[2, 3] = -orient
    Pm = B4 @ J4b @ np.linalg.pinv(B4)
    Pminus = BMAT[:, 6:] @ BINV[6:, :]
    return Pm @ Pminus
J6std = BMAT[:, :6] @ np.array([[0, -1, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0], [0, 0, 0, -1, 0, 0], [0, 0, 1, 0, 0, 0],
                                 [0, 0, 0, 0, 0, -1], [0, 0, 0, 0, 1, 0]]) @ BINV[:6, :]
for orient in (+1, -1):
    seen = set(); err = 0
    for trial in range(50):
        n = rng.normal(size=3); Jn = J6std + J4_of_n(n, orient)
        ok = np.allclose(Jn @ Jn, -np.eye(10)) and is_so(Jn) and np.allclose(Jn @ R_MAJ, R_MAJ @ Jn)
        err = max(err, np.linalg.norm(n_of(Jn)[0] - n / np.linalg.norm(n) * np.linalg.norm(n_of(Jn)[0])))
        seen.add((ok, blocks_of_spinor(pure_spinor_of(plus_i_space(Jn))[:, 0])))
    print(f"J4 built from a random axis n, orientation {orient:+d}: (valid J, blocks) met = {seen}; max |n(J) - n| = {err:.1e}")

# ------------------------------------------------------------------------------------------------------------
hdr("E. SO(2)_n-invariant D5-class J's (n = e3): the record's 32 R-commuting points, classified")
R3 = rho(ROT[2])
R3b = BINV @ R3 @ BMAT
def planes(block_idx):
    """Real 2-planes of the rho(R3) action inside a block of the b-basis, with their charges."""
    sub = R3b[np.ix_(block_idx, block_idx)]
    w, V = np.linalg.eig(sub)
    out = []
    used = np.zeros(len(w), bool)
    # charged planes
    for q in (1, 2):
        for k in range(len(w)):
            if not used[k] and abs(w[k] - 1j * q) < 1e-8:
                v = V[:, k]; used[k] = True
                for k2 in range(len(w)):
                    if not used[k2] and abs(w[k2] + 1j * q) < 1e-8:
                        used[k2] = True; break
                P = np.zeros((10, 2)); P[block_idx, 0] = v.real; P[block_idx, 1] = v.imag
                out.append((q, P))
    # neutral subspace
    k0 = [k for k in range(len(w)) if abs(w[k]) < 1e-8]
    if k0:
        Z = np.zeros((10, len(k0)), complex); Z[block_idx, :] = V[:, k0]
        Zr = np.linalg.qr(np.hstack([Z.real, Z.imag]))[0]
        Zr = Zr[:, :rank(np.hstack([Z.real, Z.imag]))]
        out.append((0, Zr))
    return out
pl = planes(list(range(6))) + planes(list(range(6, 10)))
print("weight planes (charge, real dim, block):", [(q, P.shape[1], "V+" if np.linalg.norm(P[6:]) < 1e-12 else "V-") for q, P in pl])
def cplx_on(P, q):
    # orthonormalise P w.r.t. eta10 (definite on each block), then the 90-degree rotation of that plane
    sgn = np.sign((P[:, 0] @ ETA10 @ P[:, 0]))
    Q = gram = P.copy()
    a = Q[:, 0] / np.sqrt(abs(Q[:, 0] @ ETA10 @ Q[:, 0]))
    b = Q[:, 1] - (Q[:, 1] @ ETA10 @ a) / (a @ ETA10 @ a) * a; b = b / np.sqrt(abs(b @ ETA10 @ b))
    if q > 0:   # orient as the rotation itself: R3 a should be +q b
        if (R3b @ a) @ ETA10 @ b * sgn < 0: b = -b
    Jp = np.outer(b, a @ ETA10 * sgn) - np.outer(a, b @ ETA10 * sgn)
    return Jp
blocksJ = [cplx_on(P, q) for q, P in pl]
results = []
import itertools
for signs in itertools.product((1, -1), repeat=len(blocksJ)):
    Jb = sum(sg * Bk for sg, Bk in zip(signs, blocksJ))
    J = BMAT @ Jb @ BINV
    ok = np.allclose(J @ J, -np.eye(10)) and is_so(J) and np.allclose(J @ R_MAJ, R_MAJ @ J) and np.allclose(J @ R3, R3 @ J)
    sp = pure_spinor_of(plus_i_space(J))[:, 0]
    S3 = spin_lift(R3)
    # split the spin lift into the V+ and V- parts
    R3p = BMAT[:, :6] @ R3b[:6, :6] @ BINV[:6, :]; R3m = BMAT[:, 6:] @ R3b[6:, 6:] @ BINV[6:, :]
    m6 = np.real(np.vdot(sp, spin_lift(R3p) @ sp) / np.vdot(sp, sp) / 1j)
    m4 = np.real(np.vdot(sp, spin_lift(R3m) @ sp) / np.vdot(sp, sp) / 1j)
    n, _ = n_of(J)
    results.append((ok, blocks_of_spinor(sp), round(m6, 3), round(m4, 3), tuple(np.round(n / np.linalg.norm(n), 3))))
print("number of sign choices:", len(results), "; all valid R-commuting SO(2)-invariant J:", all(r_[0] for r_ in results))
from collections import Counter
print("class (blocks) counts:", Counter(r_[1] for r_ in results))
print("(blocks, m6, m4, n) table, R-class = <C4> = -1 rows of the 16 (<CHI> = +1):")
for r_ in sorted(set(results), key=lambda x: (x[1], x[2], x[3])):
    if r_[1][0] > 0:
        print("   ", r_[1:], )

# ------------------------------------------------------------------------------------------------------------
hdr("F. Orientation reversal: P and T act on V as +1 on V+, (-,-,-,+) on V-, and flip the J4 class")
for name, Lm in (("P", np.diag([1.0, -1, -1, -1])), ("T", np.diag([-1.0, 1, 1, 1])), ("PT", -np.eye(4))):
    RG = rho_g(Lm); RGb = BINV @ RG @ BMAT
    Jp = RG @ Jstd @ np.linalg.inv(RG)
    print(f"{name}: rho(L) in b-basis diagonal = {np.round(np.diag(RGb), 3)}; blocks of J_std: "
          f"{blocks_of_spinor(s[:, 0])} -> of L.J_std: {blocks_of_spinor(pure_spinor_of(plus_i_space(Jp))[:, 0])}")

# ------------------------------------------------------------------------------------------------------------
hdr("G. Reproduction of the record's obstruction (RESULTS_2026-09-16_tests.md l.86-87, l.100-102)")
Cas3 = sum(rho(X) @ rho(X) for X in ROT)
ev = np.round(np.linalg.eigvals(Cas3).real, 6)
print("so(3)_u Casimir on V: eigenvalue multiplicities", Counter(ev))
Cas13 = sum(rho(X) @ rho(X) for X in ROT) - sum(rho(X) @ rho(X) for X in BOOST)
print("so(1,3) Casimir on V: eigenvalue multiplicities", Counter(np.round(np.linalg.eigvals(Cas13).real, 6)))
Cas4 = sum(rho(X) @ rho(X) for X in ROT + KE)
print("so(4)_E Casimir on V_C: eigenvalue multiplicities", Counter(np.round(np.linalg.eigvals(Cas4).real, 6)),
      "(9 + 1: no SO(4)_E-invariant J on V_E or V_T)")
