"""K(E10) chirality kill test, part 1: the 32 of K_(6,4)(E10) built from the programme's Cl(6,4) (NOTE.md sec. 2-3).

A. the programme's gammas: Clifford relations, Hermiticity, gamma_F, cross-check with core_model_II's exact matrices.
B. E10 data and the twisted Berman relations (sign derivation checked in sl(3) and sl(2)+sl(2)).
C. the 32 for the primary placement: relation residuals, generated Lie and associative algebras, real form.
D. chirality: gamma_F, chi_+, chi_- against every generator; Omega = lift of -1 in SO_0(6,4); level parity.
E. commutants (all generators; level zero; so(7)+so(3)).
F. level-zero and su(4)+su(2)_L+su(2)_R content of the invariant subspaces.
G. K(E10)-invariant antilinear structures (real structures) on the 32.
H. all 210 placements of the four negative directions.
I. systematic search for the level-one generator on M = 16, 16+16, 16bar, 32 (no three-form assumed).
"""
import itertools
import os
import sys
import time

import numpy as np
from scipy.linalg import expm

from ke10_common import (SCRIPTS, berman_residuals, comm, commutant_dense, e10, generators_32, highest_weights, K,
                         lie_closure_dim, assoc_closure_dim, null_space, nrm, placement, programme_gammas,
                         sign_character, spin, su4_dim, su4_label, vec_level0, weyl_dim_D)

np.set_printoptions(precision=4, suppress=True, linewidth=150)
T0 = time.time()


def hdr(t):
    print("\n" + "=" * 110 + "\n" + t + "\n" + "=" * 110)


# ------------------------------------------------------------------------------------------------------------------
hdr("A. The programme's Clifford module (verified, not trusted)")
P = programme_gammas()
Gam, G, gF, chi_p, chi_m = P["Gam"], P["G"], P["gF"], P["chi_p"], P["chi_m"]
I32 = np.eye(32)
cl = max(nrm(Gam[a] @ Gam[b] + Gam[b] @ Gam[a] - (2 * G[a] * I32 if a == b else 0 * I32)) for a in range(10) for b in range(10))
print(f"Clifford relations {{Gamma_a, Gamma_b}} = 2 G_ab, G = diag(+1 x6, -1 x4): max residual {cl:.1e}")
herm = max(nrm(Gam[a] - Gam[a].conj().T) for a in range(6))
aherm = max(nrm(Gam[a] + Gam[a].conj().T) for a in range(6, 10))
print(f"Gamma_0..5 Hermitian: {herm:.1e};  Gamma_6..9 anti-Hermitian: {aherm:.1e}")
prod10 = np.linalg.multi_dot(Gam)
sgn = "+" if nrm(gF - 1j * prod10) < 1e-12 else ("-" if nrm(gF + 1j * prod10) < 1e-12 else "?")
print(f"gamma_F = chi_+ chi_- equals {sgn} i Gamma_0...Gamma_9  (Reading A eq. after (gammas) states +i)")
print(f"gamma_F^2 = 1: {nrm(gF @ gF - I32):.1e};  chi_+^2 = 1: {nrm(chi_p @ chi_p - I32):.1e};  chi_-^2 = 1: "
      f"{nrm(chi_m @ chi_m - I32):.1e};  [chi_+, chi_-] = {nrm(comm(chi_p, chi_m)):.1e}")
print(f"dims: gamma_F=+1: {int(round(np.trace(gF).real / 2 + 16))}, (chi_+,chi_-) = (+,+): "
      f"{int(round(np.trace((I32 + chi_p) @ (I32 + chi_m)).real / 4))}, (-,-): {int(round(np.trace((I32 - chi_p) @ (I32 - chi_m)).real / 4))}")
# cross-check with core_model_II's exact sympy declarations
cwd = os.getcwd()
try:
    os.chdir(SCRIPTS)
    sys.path.insert(0, str(SCRIPTS))
    import core_model_II as cm  # noqa: E402
    dev = max(nrm(np.array(cm.Gam[a].evalf(), dtype=complex) - Gam[a]) for a in range(10))
    devchi = nrm(np.array(cm.chi.evalf(), dtype=complex) - gF)
    devJ = nrm(np.array(cm.C.evalf(), dtype=complex) - np.linalg.multi_dot([Gam[i] for i in (0, 2, 4, 7, 9)]))
    print(f"core_model_II exact matrices vs ours: Gamma {dev:.1e}, chi(=gamma_F) {devchi:.1e}, "
          f"J_+ matrix Gamma_0 Gamma_2 Gamma_4 Gamma_7 Gamma_9 {devJ:.1e}")
finally:
    os.chdir(cwd)

# ------------------------------------------------------------------------------------------------------------------
hdr("B. E10 and the twisted involution")
roots, A = e10()
print("simple roots (rows; columns = directions 1..10):")
print(roots)
print("Cartan matrix:")
print(A)
edges = sorted((i + 1, j + 1) for i in range(10) for j in range(i + 1, 10) if A[i, j] == -1)
print(f"symmetric: {np.array_equal(A, A.T)};  det = {round(np.linalg.det(A))};  edges (1-based): {edges}")
print("node 10 (three-form root e_8+e_9+e_10) is attached to node",
      [j + 1 for j in range(9) if A[9, j] == -1])

# sign derivation check: x = e - s f in sl(3) (adjacent pair) and sl(2)+sl(2) (non-adjacent pair)
E = lambda i, j, n: np.eye(n)[:, [i]] @ np.eye(n)[[j], :]
e1, e2, f1, f2 = E(0, 1, 3), E(1, 2, 3), E(1, 0, 3), E(2, 1, 3)
worst = 0.0
for si, sj in itertools.product((1, -1), repeat=2):
    xi, xj = e1 - si * f1, e2 - sj * f2
    worst = max(worst, nrm(comm(xi, comm(xi, xj)) + si * xj), nrm(comm(xj, comm(xj, xi)) + sj * xi))
ea, fa, eb, fb = E(0, 1, 4), E(1, 0, 4), E(2, 3, 4), E(3, 2, 4)
worst0 = max(nrm(comm(ea - si * fa, eb - sj * fb)) for si in (1, -1) for sj in (1, -1))
print(f"generalised Berman relations from Chevalley-Serre, all sign pairs: adjacent residual {worst:.1e}, "
      f"non-adjacent residual {worst0:.1e}")
print("  => [x_i,[x_i,x_j]] = -s_i x_j (A_ij = -1) and [x_i,x_j] = 0 (A_ij = 0), with x_i = e_i - s_i f_i.")

# ------------------------------------------------------------------------------------------------------------------
hdr("C. The 32 of K_(6,4)(E10), primary placement (negative directions 1-4 -> V-)")
NEG0 = [0, 1, 2, 3]
pi, eps = placement(NEG0)
s = sign_character(eps, roots)
print(f"pi (E10 direction -> programme gamma index): {pi}")
print(f"eps = {eps.tolist()}   (signature ({sum(eps > 0)},{sum(eps < 0)}))")
print(f"sign character s_i on nodes 1..10: {s.tolist()}   (s_i = -1: x_i = e_i + f_i is non-compact)")
xv = vec_level0(s)
eta = np.diag(eps).astype(complex)
print(f"level zero in the vector rep lies in so(eta): {max(nrm((x @ eta) + (x @ eta).T) for x in xv):.1e};  "
      f"vector-rep relations (nodes 1-9): adj/non-adj residuals {berman_residuals(xv, A[:9, :9], s[:9])}")
X, Gp = generators_32(Gam, pi, eps)
dev_spin = max(nrm(spin(xv[i], Gp, eps) - X[i]) for i in range(9))
print(f"explicit bivectors (eps_(i+1)/2) Gamma Gamma = S(x_i^vec) from the spin formula: max dev {dev_spin:.1e}")
hom = max(nrm(comm(spin(xv[i], Gp, eps), spin(xv[j], Gp, eps)) - spin(comm(xv[i], xv[j]), Gp, eps))
          for i in range(9) for j in range(9))
print(f"S is a homomorphism on level zero: max |[S x, S y] - S[x, y]| = {hom:.1e}")
adj, nonadj = berman_residuals(X, A, s)
print(f"TWISTED BERMAN RELATIONS on C^32: adjacent residual {adj:.2e}, non-adjacent residual {nonadj:.2e}")
print(f"generator norms (max entry): {[round(nrm(x), 3) for x in X]}")
d0, L0 = lie_closure_dim(X[:9], 200)
d0r, _ = lie_closure_dim(X[:9], 200, real=True)
print(f"level-zero Lie algebra generated by x_1..x_9: complex dim {d0}, real dim {d0r}  (so(6,4): 45)")
d, Lmats = lie_closure_dim(X, 1100)
dr, Lr = lie_closure_dim(X, 1100, real=True)
print(f"Lie algebra generated by x_1..x_10 on C^32: complex dim {d}, real dim {dr}  (so(32,C): 496)")
# real form: signature of the trace form tr(XY) on the real algebra
B = np.array([[np.trace(a @ b).real for b in Lr] for a in Lr])
evB = np.linalg.eigvalsh((B + B.T) / 2)
npos, nneg = int(np.sum(evB > 1e-8)), int(np.sum(evB < -1e-8))
print(f"trace form on the real image: {npos} positive (non-compact), {nneg} negative (compact), "
      f"{len(evB) - npos - nneg} null")
print("  reference: so(32): (0, 496); so(16,16): (256, 240); so*(32): (240, 256)")
da, _ = assoc_closure_dim(X, 1100)
print(f"associative algebra generated (with 1): dim {da}  (1024 = M_32(C): irreducible by Burnside)")

# ------------------------------------------------------------------------------------------------------------------
hdr("D. Chirality against the generators; Omega and level parity")
print("node:            " + "  ".join(f"{i + 1:>7d}" for i in range(10)))
for name, op in (("gamma_F", gF), ("chi_+", chi_p), ("chi_-", chi_m)):
    print(f"|[{name:7s}, x]|:  " + "  ".join(f"{nrm(comm(op, x)):7.3f}" for x in X))
    print(f"|{{{name:7s}, x}}|: " + "  ".join(f"{nrm(op @ x + x @ op):7.3f}" for x in X))
planes = [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)]
assert all(eps[a] == eps[b] for a, b in planes)
Hom = np.pi * sum(spin(K(a, b, eps), Gp, eps) for a, b in planes)
Om = expm(Hom)
c_ = np.trace(np.linalg.solve(gF, Om)) / 32
print(f"Omega = exp(pi (J_12 + J_34 + J_56 + J_78 + J_9,10)) (the lift of -1 in SO_0(6,4)); "
      f"Omega = c gamma_F with c = {c_:.6f}, residual {nrm(Om - c_ * gF):.1e}")
print(f"  Omega x_i Omega^-1 - x_i (level zero, max): {max(nrm(Om @ X[i] @ np.linalg.inv(Om) - X[i]) for i in range(9)):.1e};"
      f"  Omega x_10 Omega^-1 + x_10: {nrm(Om @ X[9] @ np.linalg.inv(Om) + X[9]):.1e}")
ad7 = lambda Y: comm(X[6], Y)
Y = X[9].copy()
expad = np.zeros_like(Y)
term = Y.copy()
for k in range(60):
    expad += term
    term = (np.pi / (k + 1)) * ad7(term)
print(f"  direct: exp(pi ad x_7) x_10 + x_10 = {nrm(expad + X[9]):.1e}   (from (ad x_7)^2 x_10 = -x_10 alone)")

# ------------------------------------------------------------------------------------------------------------------
hdr("E. Commutants on C^32")
Call, gap = commutant_dense(X)
print(f"commutant of the K(E10) image (x_1..x_10): dim {len(Call)}  (eigenvalues of M^H M: largest null {gap[0]:.1e}, "
      f"smallest non-null {gap[1]:.1e})")
if len(Call) == 1:
    C0 = Call[0] / Call[0][0, 0]
    print(f"  it is the scalars: |C - 1| = {nrm(C0 - I32):.1e}")
C0s, gap0 = commutant_dense(X[:9])
print(f"commutant of level zero (x_1..x_9): dim {len(C0s)}")
span = np.array([c.ravel() for c in C0s]).T
for name, op in (("1", I32), ("gamma_F", gF)):
    coef = np.linalg.lstsq(span, op.ravel(), rcond=None)[0]
    print(f"  {name} lies in it: residual {nrm(span @ coef - op.ravel()):.1e}")
sub73 = [X[i] for i in (0, 1, 2, 3, 4, 5, 7, 8)]
C73, _ = commutant_dense(sub73)
print(f"commutant of so(7)+so(3) (nodes 1-6, 8, 9): dim {len(C73)}")
print("=> the 32 is irreducible under K_(6,4)(E10); its only invariant subspaces are 0 and C^32; no invariant chirality.")

# ------------------------------------------------------------------------------------------------------------------
hdr("F. Level-zero and Pati-Salam content of the invariant subspace C^32")
so10 = [K(a, b, eps) for a in range(10) for b in range(a + 1, 10)]
Vm, Vp = [d for d in range(10) if eps[d] < 0], [d for d in range(10) if eps[d] > 0]
ps = [K(a, b, eps) for a in range(10) for b in range(a + 1, 10) if eps[a] == eps[b]]
ps_planes = [(4, 5), (6, 7), (8, 9), (0, 1), (2, 3)]  # so(6) on V+ first, then so(4) on V-
rep32 = lambda Yv: spin(Yv, Gp, eps)
hw = highest_weights(rep32, np.eye(32, dtype=complex), so10, planes, eps)
print("so(10)_C highest weights on C^32 (orthogonal basis, planes (12)(34)(56)(78)(9,10)):")
for wt, m in sorted(hw.items()):
    print(f"  {wt}  dim {weyl_dim_D(wt)}  multiplicity {m}")
# calibrate su(4) and su(2)_L/R names against the programme's chi_+ (4 = +1) and chi_- (2_L = +1)
calib = {}
for lab, Pr in (("4", (I32 + chi_p) / 2), ("4bar", (I32 - chi_p) / 2)):
    Q, _, _ = np.linalg.svd(Pr)
    Q = Q[:, :16]
    hwq = highest_weights(rep32, Q, [K(a, b, eps) for a in Vp for b in Vp if a < b], [(4, 5), (6, 7), (8, 9)], eps)
    calib[lab] = sorted(hwq)
for lab, Pr in (("2_L", (I32 + chi_m) / 2), ("2_R", (I32 - chi_m) / 2)):
    Q, _, _ = np.linalg.svd(Pr)
    Q = Q[:, :16]
    hwq = highest_weights(rep32, Q, [K(a, b, eps) for a in Vm for b in Vm if a < b], [(0, 1), (2, 3)], eps)
    calib[lab] = sorted(hwq)
print("calibration (so(6) and so(4) highest weights on the programme's chirality halves):")
for k, v in calib.items():
    print(f"  {k:5s}: {v}")
four = su4_label(calib["4"][0])
L_is_plus = calib["2_L"][0][0] + calib["2_L"][0][1] != 0   # (1/2, 1/2) -> j_a = 1/2


def ps_name(wt):
    m6, n4 = wt[:3], wt[3:]
    l = su4_label(m6)
    dimc = su4_dim(l)
    if l == four or (l[0] != l[2] and ((l[0] > l[2]) == (four[0] > four[2]))):
        nm = f"{dimc}"
    elif l[0] == l[2]:
        nm = f"{dimc}"
    else:
        nm = f"{dimc}bar"
    ja, jb = (n4[0] + n4[1]) / 2, (n4[0] - n4[1]) / 2
    jL, jR = (ja, jb) if L_is_plus else (jb, ja)
    return f"({nm},{int(2 * jL + 1)},{int(2 * jR + 1)})"


def ps_content(Q):
    hwps = highest_weights(rep32, Q, ps, ps_planes, eps)
    return sorted([(ps_name(wt), m) for wt, m in hwps.items()])


for lab, sgnF in (("gamma_F = +1", 1), ("gamma_F = -1", -1)):
    Q, _, _ = np.linalg.svd((I32 + sgnF * gF) / 2)
    Q = Q[:, :16]
    hwq = highest_weights(rep32, Q, so10, planes, eps)
    print(f"  {lab}: so(10) highest weight {sorted(hwq)}, dim {weyl_dim_D(sorted(hwq)[0])};  "
          f"su(4)+su(2)_L+su(2)_R: {ps_content(Q)}")
print(f"  whole invariant subspace C^32 (the only one): su(4)+su(2)_L+su(2)_R: {ps_content(np.eye(32, dtype=complex))}")

# ------------------------------------------------------------------------------------------------------------------
hdr("G. K(E10)-invariant antilinear structures J = C o conj on the 32")
I = np.eye(32)
Mrows = [np.kron(I, x.conj().T) - np.kron(x, I) for x in X]
# J x J^-1 = x  <=>  C conj(x) = x C  <=>  C xbar - x C = 0.  Row-major vec: (I (x) xbar^T) vec C - (x (x) I) vec C
Mrows = [np.kron(I, x.conj().T) - np.kron(x, I) for x in X]
N, sv = null_space(np.vstack(Mrows))
print(f"complex dimension of {{C : C conj(x_i) = x_i C, all i}}: {N.shape[1]}")
Jp = np.linalg.multi_dot([Gam[i] for i in (0, 2, 4, 7, 9)])
if N.shape[1] == 1:
    Csol = N[:, 0].reshape(32, 32)
    ph = np.trace(np.linalg.solve(Jp, Csol)) / 32
    print(f"  the solution is a multiple of the programme's J_+ matrix Gamma_0 Gamma_2 Gamma_4 Gamma_7 Gamma_9: "
          f"residual {nrm(Csol - ph * Jp):.1e}")
Jm = gF @ Jp
for name, Cm in (("J_+", Jp), ("J_- = gamma_F J_+", Jm)):
    rel = [nrm(Cm @ x.conj() - x @ Cm) for x in X]
    arel = [nrm(Cm @ x.conj() + x @ Cm) for x in X]
    print(f"  {name}: |J x - x J| per node {np.round(rel, 3).tolist()}")
    print(f"  {' ' * len(name)}  |J x + x J| per node {np.round(arel, 3).tolist()}")
print(f"  J_+ J_+bar = {nrm(Jp @ Jp.conj() - I):.1e} (J_+^2 = +1);  J_+ conj(gamma_F) J_+^-1 = -gamma_F: "
      f"{nrm(Jp @ gF.conj() @ np.linalg.inv(Jp) + gF):.1e};  J_+ conj(Omega) = Omega J_+: {nrm(Jp @ Om.conj() - Om @ Jp):.1e}")

# ------------------------------------------------------------------------------------------------------------------
hdr("H. All 210 placements of the four negative directions")
rows = []
for neg in itertools.combinations(range(10), 4):
    pi_, eps_ = placement(neg)
    s_ = sign_character(eps_, roots)
    X_, Gp_ = generators_32(Gam, pi_, eps_)
    a_, n_ = berman_residuals(X_, A, s_)
    Cs, _ = commutant_dense(X_)
    anti = nrm(gF @ X_[9] + X_[9] @ gF)
    com = nrm(comm(gF, X_[9]))
    lvl0 = max(nrm(comm(gF, x)) for x in X_[:9])
    rows.append((neg, a_, n_, len(Cs), anti, com, lvl0, int(np.sum(s_ < 0))))
print(f"placements: {len(rows)}")
print(f"max adjacent residual {max(r[1] for r in rows):.1e}; max non-adjacent residual {max(r[2] for r in rows):.1e}")
print(f"commutant dimensions found: {sorted(set(r[3] for r in rows))}")
print(f"max |{{gamma_F, x_10}}| = {max(r[4] for r in rows):.1e};  min |[gamma_F, x_10]| = {min(r[5] for r in rows):.3f};  "
      f"max |[gamma_F, level zero]| = {max(r[6] for r in rows):.1e}")
print(f"number of non-compact simple generators (s_i = -1) across placements: {sorted(set(r[7] for r in rows))}")

# ------------------------------------------------------------------------------------------------------------------
hdr("I. Systematic search for the level-one generator (no three-form assumed)")
print("For a level-zero module M (orthonormal basis Q), find every X on M with [X, x_i] = 0 for i in {1..6, 8, 9},")
print("(ad x_7)^2 X = -s_7 X, and [X, [X, x_7]] = -s_10 x_7.  These are all relations that involve x_10.")


def level_one_search(Q, label, Xlev0):
    m = Q.shape[1]
    Xm = [Q.conj().T @ x @ Q for x in Xlev0]
    inv = max(nrm(x @ Q - Q @ (Q.conj().T @ x @ Q)) for x in Xlev0)
    Bs, _ = commutant_dense([Xm[i] for i in (0, 1, 2, 3, 4, 5, 7, 8)])
    if not Bs:
        print(f"  [{label}] dim {m}: invariance {inv:.1e}; so(7)+so(3) commutant 0")
        return []
    x7 = Xm[6]
    Lc = np.array([(comm(x7, comm(x7, b)) + s[6] * b).ravel() for b in Bs]).T
    Nc, _ = null_space(Lc)
    Bp = [sum(Nc[r, k] * Bs[r] for r in range(len(Bs))) for k in range(Nc.shape[1])]
    print(f"  [{label}] dim {m}: level-zero invariance {inv:.1e}; so(7)+so(3) commutant dim {len(Bs)}; "
          f"after (ad x_7)^2 = -s_7: dim {len(Bp)}")
    if not Bp:
        print(f"      only X = 0 is left, and then [X,[X,x_7]] + s_10 x_7 = s_10 x_7 has norm {nrm(x7):.3f} != 0: "
              f"NO level-one generator exists on {label}.")
    return Bp


Q16, _, _ = np.linalg.svd((I32 + gF) / 2)
Q16 = Q16[:, :16]
Q16b, _, _ = np.linalg.svd((I32 - gF) / 2)
Q16b = Q16b[:, :16]
level_one_search(Q16, "M = 16 = {gamma_F=+1}", X[:9])
level_one_search(Q16b, "M = 16bar = {gamma_F=-1}", X[:9])
# two copies of the 16: C^2 (x) 16
X2 = [np.kron(np.eye(2), Q16.conj().T @ x @ Q16) for x in X[:9]]
level_one_search(np.eye(32, dtype=complex), "M = 16 + 16", X2)
Bp = level_one_search(np.eye(32, dtype=complex), "M = 32", X[:9])
# quadratic step on the 32
Tm = 0.5 * Gp[7] @ Gp[8] @ Gp[9]
Um = 0.5 * np.linalg.multi_dot(Gp[:7])
basis = [Tm, Um]
cover = np.array([b.ravel() for b in basis]).T
res = max(nrm(cover @ np.linalg.lstsq(cover, b.ravel(), rcond=None)[0] - b.ravel()) for b in Bp)
back = np.array([b.ravel() for b in Bp]).T
res2 = max(nrm(back @ np.linalg.lstsq(back, b.ravel(), rcond=None)[0] - b.ravel()) for b in basis)
print(f"      the solution space of the linear conditions = span{{(1/2) Gamma^8 Gamma^9 Gamma^10, (1/2) Gamma^1...Gamma^7}} "
      f"(E10 directions): residuals {res:.1e}, {res2:.1e}")
x7 = X[6]
q = np.zeros((2, 2), complex)
for r_ in range(2):
    for t_ in range(2):
        Qrt = 0.5 * (comm(basis[r_], comm(basis[t_], x7)) + comm(basis[t_], comm(basis[r_], x7)))
        q[r_, t_] = np.vdot(x7.ravel(), Qrt.ravel()) / np.vdot(x7.ravel(), x7.ravel())
        assert nrm(Qrt - q[r_, t_] * x7) < 1e-10
print(f"      with X = a T + b U (T = (1/2) Gamma^8 Gamma^9 Gamma^10, U = (1/2) Gamma^1...Gamma^7): "
      f"[X,[X,x_7]] = (a, b) q (a, b)^T x_7, q = {np.round(q.real, 6).tolist()} (imag {nrm(q.imag):.0e});  s_10 = {s[9]}")
print("      so the relation [X,[X,x_7]] = -s_10 x_7 is the conic a^2 + b^2 = 1 (over C): one family, all of it")
print("      conjugate under exp(phi * Gamma_1...Gamma_10) (which commutes with level zero).")
phis = np.linspace(0, 2 * np.pi, 7)[:-1]
Gvol = np.linalg.multi_dot(Gp)
worst_rel, worst_anti = 0.0, 0.0
for ph in phis:
    Xs = X[:9] + [np.cos(ph) * Tm + np.sin(ph) * Um]
    worst_rel = max(worst_rel, *berman_residuals(Xs, A, s))
    worst_anti = max(worst_anti, nrm(gF @ Xs[9] + Xs[9] @ gF))
print(f"      check on 6 points of the conic (X = cos(phi) T + sin(phi) U): relation residual {worst_rel:.1e}; "
      f"|{{gamma_F, x_10}}| = {worst_anti:.1e} (every solution is odd)")
Vv = expm(0.3 * Gvol)
rot = Vv @ Tm @ np.linalg.inv(Vv)
cf = np.linalg.lstsq(cover, rot.ravel(), rcond=None)[0]
print(f"      exp(0.3 Gamma_vol) T exp(-0.3 Gamma_vol) = {np.round(cf, 4).tolist()} in (T, U), residual "
      f"{nrm(cover @ cf - rot.ravel()):.1e};  [Gamma_vol, level zero] = {max(nrm(comm(Gvol, x)) for x in X[:9]):.1e}")

print(f"\nrun time {time.time() - T0:.1f} s")
