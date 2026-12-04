"""Referee check of L-B (SM transitivity), independent of superspace_checks.py.

The representations are BUILT, not assumed:
- V+ = the real form of Lambda^2(C^4) (the 6 of SU(4)), fixed by the antilinear map sigma(w) = *(conj w);
- V- = the real form of C^2 (x) C^2 (the (2,2) of SU(2)_L x SU(2)_R), fixed by conj followed by eps (x) eps;
- colour su(3) = su(4) elements supported on the first three indices; B-L ~ i diag(1,1,1,-3); T3R ~ i sigma_3 / 2 on
  the second factor.

B1  su(4) -> so(6) and su(2)+su(2) -> so(4) are isomorphisms onto (ranks 15 and 6).
B2  Colour on V+: commutant (End_su(3)(R^6)) and the complex structure it contains; orbit dimensions (min singular value
    of the orbit map over 20000 random unit vectors and the coordinate points). Same for su(2)_L on V-.
B3  Invariant polynomials on V = V+ + V- (all mixed monomials) up to degree 4, and on V+, V- alone up to degree 6,
    by COLLOCATION at random points (a different method from the author's monomial derivation).
B4  Invariant bilinears on pairs (x, p): su(3) on V+, su(2)_L and su(2)_L + u(1)_T3R on V-, the SM on V, PS on V.
    The joint stabiliser in PS of the two extra SM bilinears (record: stab(R, J) = u(3) + u(2), dim 13).
B5  Rescue screen: Lorentz- and rotation-invariant 2-forms on V (a 'magnetic field' on superspace).
"""
import itertools

import numpy as np

from ref_common import (BASIS, ETA, I3, ISH, commutant_dim, dewitt, inertia, orth_null, say, span_dim, subalgebra,
                        to_vec)

np.set_printoptions(linewidth=150, precision=5, suppress=True)
rng = np.random.default_rng(2710271)

# ------------------------------------------------------------------ su(4) and its real 6
def su_n_basis(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            E = np.zeros((n, n), complex); E[i, j], E[j, i] = 1, -1; out.append(E)
            E = np.zeros((n, n), complex); E[i, j], E[j, i] = 1j, 1j; out.append(E)
    for k in range(1, n):
        d = np.zeros(n, complex); d[:k] = 1j; d[k] = -1j * k
        out.append(np.diag(d) / np.sqrt(k * (k + 1)))
    return out


su4 = su_n_basis(4)
L2 = list(itertools.combinations(range(4), 2))                    # e_i ^ e_j, i < j


def wedge_action(X):
    """6x6 complex matrix of X acting on Lambda^2 C^4"""
    M = np.zeros((6, 6), complex)
    for c, (i, j) in enumerate(L2):
        # X e_i ^ e_j + e_i ^ X e_j
        for k in range(4):
            for (a, b), s in (((k, j), X[k, i]), ((i, k), X[k, j])):
                if a == b or s == 0:
                    continue
                if a < b:
                    M[L2.index((a, b)), c] += s
                else:
                    M[L2.index((b, a)), c] -= s
    return M


def perm_sign(p):
    return int(round(np.linalg.det(np.eye(len(p))[list(p)])))


STAR = np.zeros((6, 6))                                          # complex-linear Hodge star on Lambda^2 C^4
for c, (i, j) in enumerate(L2):
    k, l = [m for m in range(4) if m not in (i, j)]
    STAR[L2.index((k, l)), c] = perm_sign((i, j, k, l))


def realify(M):
    """real 2n x 2n matrix of a complex-linear map, coordinates (Re, Im)"""
    return np.block([[M.real, -M.imag], [M.imag, M.real]])


SIG = np.block([[STAR, np.zeros((6, 6))], [np.zeros((6, 6)), -STAR]])   # w -> STAR conj(w), real coordinates
Vplus_emb = orth_null(SIG - np.eye(12))                           # 12 x 6: the real 6 inside C^6 = R^12
say("B1  sigma^2 = 1:", np.allclose(SIG @ SIG, np.eye(12)), "  dim of the real form:", Vplus_emb.shape[1])


def on_Vplus(X):
    R = realify(wedge_action(X))
    return Vplus_emb.T @ R @ Vplus_emb


so6_img = [on_Vplus(X) for X in su4]
say("    su(4) generators preserve the real form:", max(np.linalg.norm(realify(wedge_action(X)) @ Vplus_emb
                                                         - Vplus_emb @ on_Vplus(X)) for X in su4) < 1e-12,
    "  antisymmetric:", max(np.linalg.norm(A + A.T) for A in so6_img) < 1e-12,
    "  rank of su(4) -> so(6):", span_dim(so6_img))

colour = [X for X in su4 if np.allclose(X[3, :], 0) and np.allclose(X[:, 3], 0)]
BL = 1j * np.diag([1, 1, 1, -3.0]) / 3.0                          # B-L acting on the 4 (charges 1/3, -1)
c_img = [on_Vplus(X) for X in colour]
J_plus = on_Vplus(BL)
say("    colour su(3): %d generators; B-L on V+ squares to %s x identity (a complex structure up to scale)"
    % (len(colour), np.round(np.diag(J_plus @ J_plus)[0], 6)))
say("    B-L commutes with colour on V+:", max(np.linalg.norm(J_plus @ A - A @ J_plus) for A in c_img) < 1e-12)
say("    commutant of colour in End(V+): dim", commutant_dim(c_img, 6), "(2: R + R J, the realification of 3)")
J_plus = J_plus / np.sqrt(-np.diag(J_plus @ J_plus)[0])

# ------------------------------------------------------------------ the real (2,2)
su2 = su_n_basis(2)
EPS = np.array([[0, 1], [-1, 0]], complex)
SIG4 = np.kron(EPS, EPS)
SIG4r = np.block([[SIG4.real, SIG4.imag], [SIG4.imag, -SIG4.real]])  # w -> SIG4 conj(w) in (Re, Im) coordinates
Vminus_emb = orth_null(SIG4r - np.eye(8))
say("\n    (2,2): sigma^2 = 1:", np.allclose(SIG4r @ SIG4r, np.eye(8)), " real form dim:", Vminus_emb.shape[1])


def on_Vminus(M4):
    R = realify(M4)
    return Vminus_emb.T @ R @ Vminus_emb


suL = [on_Vminus(np.kron(X, np.eye(2))) for X in su2]
suR = [on_Vminus(np.kron(np.eye(2), X)) for X in su2]
T3R = on_Vminus(np.kron(np.eye(2), 1j * np.diag([1, -1.0]) / 2))
say("    su(2)_L + su(2)_R -> so(4) rank:", span_dim(suL + suR), " antisymmetric:",
    max(np.linalg.norm(A + A.T) for A in suL + suR) < 1e-12)
say("    commutant of su(2)_L on V-: dim", commutant_dim(suL, 4), "(4: right multiplication by H);",
    " of su(2)_L + u(1)_T3R: dim", commutant_dim(suL + [T3R], 4))
J_minus = T3R / np.sqrt(-np.diag(T3R @ T3R)[0])


# ------------------------------------------------------------------ B2 orbit dimensions
def orbit_sv(gens, x):
    M = np.column_stack([A @ x for A in gens])
    return np.linalg.svd(M, compute_uv=False)


def min_rank_sv(gens, dim, npts):
    worst = np.inf
    pts = [x / np.linalg.norm(x) for x in rng.normal(size=(npts, dim))] + list(np.eye(dim))
    for x in pts:
        s = orbit_sv(gens, x)
        worst = min(worst, s[dim - 2])
    return worst


say("\nB2  colour on V+: smallest 5th singular value of the orbit map over 20000 random unit vectors + axes: %.4f"
    % min_rank_sv(c_img, 6, 20000), "(bounded away from 0: rank 5 everywhere sampled)")
say("    su(2)_L on V-: smallest 3rd singular value over 20000 points + axes: %.4f" % min_rank_sv(suL, 4, 20000))
# product: su(3) + su(2)_L on V = V+ + V-, orbit dimension 8 at random points
gens_V = [np.block([[A, np.zeros((6, 4))], [np.zeros((4, 6)), np.zeros((4, 4))]]) for A in c_img] + \
         [np.block([[np.zeros((6, 6)), np.zeros((6, 4))], [np.zeros((4, 6)), B]]) for B in suL]
dims = set()
for _ in range(200):
    x = rng.normal(size=10)
    dims.add(int(np.sum(orbit_sv(gens_V, x) > 1e-9)))
say("    su(3)+su(2)_L orbit dimension on V at 200 random points:", dims, "(5 + 3 = 8 = dim S5 x S3)")


# ------------------------------------------------------------------ B3 invariant polynomials by collocation
def monomials(n, d):
    return list(itertools.combinations_with_replacement(range(n), d))


def inv_poly_count(gens, n, d, npts=None):
    mons = monomials(n, d)
    m = len(mons)
    npts = npts or max(2 * m, 40)
    X = rng.normal(size=(npts, n))
    rows = []
    for A in gens:
        V = X @ A.T                                   # velocity field A x at each point
        block = np.zeros((npts, m))
        for c, mon in enumerate(mons):
            # derivative of prod x_i along V: sum_k V_k d/dx_k
            for pos in range(d):
                k = mon[pos]
                rest = mon[:pos] + mon[pos + 1:]
                block[:, c] += V[:, k] * np.prod(X[:, list(rest)], axis=1) if rest else V[:, k]
        rows.append(block)
    M = np.vstack(rows)
    s = np.linalg.svd(M, compute_uv=False)
    rank = int(np.sum(s > 1e-9 * s[0]))
    return m - rank


so6_gens = [np.eye(6)[:, [i]] @ np.eye(6)[[j]] - np.eye(6)[:, [j]] @ np.eye(6)[[i]] for i in range(6) for j in range(i + 1, 6)]
so4_gens = [np.eye(4)[:, [i]] @ np.eye(4)[[j]] - np.eye(4)[:, [j]] @ np.eye(4)[[i]] for i in range(4) for j in range(i + 1, 4)]


def embed(A, which):
    Z = np.zeros((10, 10))
    if which == '+':
        Z[:6, :6] = A
    else:
        Z[6:, 6:] = A
    return Z


SMV = [embed(A, '+') for A in c_img] + [embed(B, '-') for B in suL]
PSV = [embed(A, '+') for A in so6_gens] + [embed(B, '-') for B in so4_gens]
say("\nB3  invariant polynomials on V (10 variables, all mixed monomials), collocation:")
for d in (1, 2, 3, 4):
    say("    degree %d: su(3)+su(2)_L %d   so(6)+so(4) %d" % (d, inv_poly_count(SMV, 10, d), inv_poly_count(PSV, 10, d)))
say("    on V+ alone, degree 2..6:  su(3)", [inv_poly_count(c_img, 6, d) for d in range(2, 7)],
    " so(6)", [inv_poly_count(so6_gens, 6, d) for d in range(2, 7)])
say("    on V- alone, degree 2..6:  su(2)_L", [inv_poly_count(suL, 4, d) for d in range(2, 7)],
    " so(4)", [inv_poly_count(so4_gens, 4, d) for d in range(2, 7)])


# ------------------------------------------------------------------ B4 bilinears on pairs
def inv_bilinears(gens, n):
    """dim of {B : A^T B + B A = 0 for all A}  (bilinear forms B(x, p) = x^T B p invariant under x,p -> A x, A p)"""
    rows = []
    I = np.eye(n)
    for A in gens:
        rows.append(np.kron(I, A.T) + np.kron(A.T, I))
    return orth_null(np.vstack(rows)).shape[1]


Yv = embed(J_plus, '+') / 3.0 + embed(J_minus, '-') / 2.0          # hypercharge on V, up to the normalisation
say("\nB4  invariant bilinear forms B(x, p) on pairs:")
say("    V+: so(6) %d, su(3) %d, u(3) %d" % (inv_bilinears(so6_gens, 6), inv_bilinears(c_img, 6),
                                        inv_bilinears(c_img + [J_plus], 6)))
say("    V-: so(4) %d, su(2)_L %d, su(2)_L + u(1)_T3R %d" % (inv_bilinears(so4_gens, 4), inv_bilinears(suL, 4),
                                                            inv_bilinears(suL + [J_minus], 4)))
say("    V : PS %d, su(3)+su(2)_L %d, SM = su(3)+su(2)_L+u(1)_Y %d" % (inv_bilinears(PSV, 10),
                                                                   inv_bilinears(SMV, 10),
                                                                   inv_bilinears(SMV + [Yv], 10)))
# the two extra SM bilinears are x.J+.p and x.J-.p: check they are SM-invariant and find their joint PS stabiliser
Jp10, Jm10 = embed(J_plus, '+'), embed(J_minus, '-')
inv_ok = max(np.linalg.norm(A.T @ Jp10 + Jp10 @ A) + np.linalg.norm(A.T @ Jm10 + Jm10 @ A) for A in SMV + [Yv])
stab_J = subalgebra(PSV, [lambda A: A @ Jp10 - Jp10 @ A, lambda A: A @ Jm10 - Jm10 @ A])
say("    x.J+.p and x.J-.p are SM-invariant: %s;  joint stabiliser in PS: dim %d (record: u(3)+u(2) = 13)"
    % (inv_ok < 1e-12, len(stab_J)))
stab_Jp = subalgebra(PSV, [lambda A: A @ Jp10 - Jp10 @ A])
say("    with J+ alone (the note's L-B(iii)): dim %d = u(3) + so(4) (SU(2)_R unbroken)" % len(stab_Jp))

# ------------------------------------------------------------------ B5 invariant 2-forms on V (magnetic fields)
G = dewitt(ETA, -0.5)


def op_matrix(f):
    return np.column_stack([to_vec(f(b)) for b in BASIS])


lor = []
for a in range(4):
    for b in range(a + 1, 4):
        A = np.zeros((4, 4)); A[a, b] = 1.0; A[b, a] = -1.0
        A = A @ ETA                      # an element of so(1,3): A^T eta + eta A = 0
        assert np.allclose(A.T @ ETA + ETA @ A, 0)
        lor.append(op_matrix(lambda h, A=A: -(A.T @ h + h @ A)))
rot = lor_rot = [op_matrix(lambda h, A=A: -(A.T @ h + h @ A)) for A in
                 [np.eye(4)[:, [i]] @ np.eye(4)[[j]] - np.eye(4)[:, [j]] @ np.eye(4)[[i]] for i in (1, 2, 3)
                  for j in (1, 2, 3) if i < j]]


def inv_2forms(gens):
    """antisymmetric Omega with A^T Omega + Omega A = 0"""
    n = 10
    basis = []
    for i in range(n):
        for j in range(i + 1, n):
            O = np.zeros((n, n)); O[i, j], O[j, i] = 1.0, -1.0; basis.append(O)
    return subalgebra(basis, [lambda O, A=A: A.T @ O + O @ A for A in gens])


say("\nB5  Lorentz-invariant 2-forms on V: dim", len(inv_2forms(lor)))
rot_forms = inv_2forms(rot)
say("    rotation-invariant 2-forms on V: dim", len(rot_forms))
if rot_forms:
    from ref_common import I00, theta_record
    Om = rot_forms[0]
    X = np.linalg.inv(G) @ Om              # the corresponding element of so(G)
    th = theta_record()
    u1 = np.zeros(10); u1[I00] = 1.0
    u2 = to_vec(np.diag([0.0, 1, 1, 1]) / np.sqrt(3))
    plane = np.outer(u1, u2) - np.outer(u2, u1)
    c = np.sum(Om * plane) / np.sum(plane * plane)
    say("    it is the (h00, s)-plane form h00 ^ s:", np.allclose(Om, c * plane, atol=1e-10),
        "; its so(G) element anticommutes with theta (non-compact part m):", np.allclose(X @ th + th @ X, 0,
                                                                                     atol=1e-10))
    # rotation-invariant 2-forms restricted to V+ (i.e. inside Lambda^2 V+): none
    from ref_common import ISH as _ish
    Vm = np.column_stack([np.eye(10)[:, i] for i in _ish] + [to_vec(ETA) / np.linalg.norm(to_vec(ETA))])
    Vp = orth_null(Vm.T @ G)
    restr = [Vp.T @ O @ Vp for O in rot_forms]
    say("    rotation-invariant 2-forms with a non-zero Lambda^2 V+ component: rank", span_dim(restr),
        "(so no observer-natural J+ on V+)")
