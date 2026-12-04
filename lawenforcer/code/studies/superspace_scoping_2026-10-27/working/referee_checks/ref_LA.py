"""Referee check of L-A (the canonical split's stabiliser), independent of superspace_checks.py.

R1  K1: signatures of G, G|V3, G|V_ls, the Schur complement, and its identity with the WDW (lambda_3 = -1) form.
R2  The observer polarisation theta built as the brief specifies (Frobenius-orthonormal (h00, s) block); identity
    with the record's R = tau o T (COS 10.1, TD 1); w_- and w_+ located; PS = commutant (dim 21).
R3  stab(V3, V_ls) in so(G): dimension, compactness, semisimplicity, decomposition of V, inclusion in PS, fixed space.
R4  Robustness: stab(V3) alone, stab(V_ls) alone, their PS parts; other polarisations (boosts of the (h00,s) block,
    a boosted observer, a random conjugate, the unnormalised-basis eigenvector choice).
R5  Record cross-checks: the 13 Oct geometric-slice stabiliser (ST NOTE l.195) and the 22 Sep FRW comoving stabiliser
    (A1 F10) are the same 13-dimensional subalgebra.
R6  Chirality of the so(3): self-dual / anti-self-dual parts on V_-.
"""
import numpy as np
from scipy.linalg import expm

from ref_common import (BASIS, ETA, I00, I3, ILS, ISH, PAIRS, casimir, centre_dim, commutant_dim, coord_projector,
                        derived_dim, dewitt, fixed_space, inertia, is_closed, killing_form, orth_null, say,
                        so_G_basis, span_dim, subalgebra, subspace_equal, to_mat, to_vec, trace_form)

np.set_printoptions(linewidth=150, precision=5, suppress=True)
rng = np.random.default_rng(271027)

# ------------------------------------------------------------------ R1
G = dewitt(ETA, -0.5)
say("R1  inertia of G (Frobenius basis):", inertia(G))
G3 = G[np.ix_(I3, I3)]
Gls = G[np.ix_(ILS, ILS)]
say("    G|V3:", inertia(G3), "  G|V_ls:", inertia(Gls))
schur = G3 - G[np.ix_(I3, ILS)] @ np.linalg.inv(Gls) @ G[np.ix_(ILS, I3)]
# WDW velocity metric on 3-metrics: W(h,k) = tr(hk) - tr h tr k  (lambda_3 = -1), in the same coordinates
W = np.zeros((6, 6))
for a, i in enumerate(I3):
    for b, j in enumerate(I3):
        hi, hj = BASIS[i][1:, 1:], BASIS[j][1:, 1:]
        W[a, b] = np.trace(hi @ hj) - np.trace(hi) * np.trace(hj)
say("    Schur complement over V_ls:", inertia(schur), "  equals the lambda_3 = -1 WDW form:",
    np.allclose(schur, W, atol=1e-12))
cross = G[np.ix_(I3, ILS)]
say("    rank of the V3 x V_ls cross block of G:", np.linalg.matrix_rank(cross, 1e-12),
    "(only s <-> h00 couple, so the split is not G-orthogonal)")

# ------------------------------------------------------------------ R2
u1 = np.zeros(10); u1[I00] = 1.0                               # diag(1,0,0,0)
u2 = to_vec(np.diag([0.0, 1, 1, 1]) / np.sqrt(3))              # diag(0,1,1,1)/sqrt3
Bblk = np.array([u1, u2]).T
Gb = Bblk.T @ G @ Bblk
evals, evecs = np.linalg.eigh(Gb)
say("\nR2  G on the (h00, s) block in the Frobenius-orthonormal basis:\n", Gb, " eigenvalues", evals)
w_m = Bblk @ evecs[:, 0]
w_p = Bblk @ evecs[:, 1]
eta_v = to_vec(ETA) / np.linalg.norm(to_vec(ETA))
d3111 = to_vec(np.diag([3.0, 1, 1, 1])); d3111 /= np.linalg.norm(d3111)
say("    |<w_-, eta/|eta|>| =", abs(w_m @ eta_v), " (1 means w_- is the 4D conformal direction h ~ eta)")
say("    |<w_+, diag(3,1,1,1)/norm>| =", abs(w_p @ d3111), " cosine of w_+ with h00:", abs(w_p[I00]))
Vm = np.column_stack([np.eye(10)[:, i] for i in ISH] + [w_m])
Vp = orth_null(Vm.T @ G)                                       # G-orthogonal complement
P = np.hstack([Vp, Vm])
theta = P @ np.diag([1.0] * 6 + [-1.0] * 4) @ np.linalg.inv(P)
say("    theta^2 = 1:", np.allclose(theta @ theta, np.eye(10)), " G theta symmetric:",
    np.allclose(G @ theta, (G @ theta).T), " inertia of G theta:", inertia(G @ theta))


# the record's formula R = tau o T (trace reversal, then the observer's time reflection)
def op_matrix(f):
    return np.column_stack([to_vec(f(b)) for b in BASIS])


def trace_rev(h, g=ETA):
    return h - 0.5 * np.trace(np.linalg.inv(g) @ h) * g


def refl_along(n, g=ETA):
    """linear map x -> x + 2 g(x,n)/(-g(n,n)) n ... for unit timelike n with g(n,n) = -1: x -> x + 2 g(x,n) n"""
    nl = g @ n
    return np.eye(4) + 2.0 * np.outer(n, nl) / (-(n @ g @ n))


def tau_n(n):
    L = refl_along(n)
    return lambda h: L.T @ h @ L


R_rec = op_matrix(lambda h: tau_n(np.array([1.0, 0, 0, 0]))(trace_rev(h)))
say("    record's R = tau o T equals theta:", np.allclose(R_rec, theta, atol=1e-12))
soG = so_G_basis(G)
PS = subalgebra(soG, [lambda X: X @ theta - theta @ X])
say("    dim so(G) =", len(soG), "  dim PS = commutant of theta =", len(PS))

# ------------------------------------------------------------------ R3
P3 = coord_projector(I3)
Pls = coord_projector(ILS)
stab = subalgebra(soG, [lambda X: Pls @ X @ P3, lambda X: P3 @ X @ Pls])
say("\nR3  stab(V3, V_ls) in so(G): dim", len(stab), "  closed under brackets (residual):", is_closed(stab))
say("    trace form on V:", inertia(trace_form(stab)), "  Killing form:", inertia(killing_form(stab)),
    "  derived dim:", derived_dim(stab), "  centre dim:", centre_dim(stab))
say("    commutes with theta:", max(np.linalg.norm(X @ theta - theta @ X) for X in stab) < 1e-10)
Fx = fixed_space(stab)
say("    fixed subspace dim:", Fx.shape[1], "  equals span(h00, s):",
    subspace_equal(Fx, np.column_stack([u1, u2])))
say("    fixed directions inside V+:", fixed_space(stab, Vp).shape[1], "  inside V-:", fixed_space(stab, Vm).shape[1])
C = casimir(stab)
ce = np.sort(np.linalg.eigvals(C).real)
say("    Casimir eigenvalues on V:", np.round(ce, 6))
vals, vecs = np.linalg.eig(C)
groups = {}
for v, col in zip(np.round(vals.real, 6), vecs.T):
    groups.setdefault(v, []).append(col.real)
shears = np.column_stack([to_vec(m) for m in [np.diag([0, 1, -1, 0.0]), np.diag([0, 1, 1, -2.0]),
                                              to_mat(np.eye(10)[PAIRS.index((1, 2))]),
                                              to_mat(np.eye(10)[PAIRS.index((1, 3))]),
                                              to_mat(np.eye(10)[PAIRS.index((2, 3))])]])
shifts = np.column_stack([np.eye(10)[:, i] for i in ISH])
for v, cols in sorted(groups.items()):
    U = np.column_stack(cols)
    tag = ""
    if U.shape[1] == 5:
        tag = " = traceless shears: %s" % subspace_equal(U, shears)
    if U.shape[1] == 3:
        tag = " = shifts: %s" % subspace_equal(U, shifts)
    say("      eigenvalue %+.4f  multiplicity %d%s" % (v, U.shape[1], tag))
# restriction ranks: the image on the shears (should be all of so(5), dim 10) and on the shifts (so(3), dim 3)
Qs, _ = np.linalg.qr(shears)
Qh, _ = np.linalg.qr(shifts)
img5 = [Qs.T @ X @ Qs for X in stab]
img3 = [Qh.T @ X @ Qh for X in stab]
say("    image on the 5 shears: dim", span_dim(img5), "(so(5) = 10);  image on the shifts: dim", span_dim(img3),
    "(so(3) = 3)")

# ------------------------------------------------------------------ R4  robustness
say("\nR4  robustness")
stab3 = subalgebra(soG, [lambda X: Pls @ X @ P3])            # X(V3) in V3
stabls = subalgebra(soG, [lambda X: P3 @ X @ Pls])           # X(V_ls) in V_ls
for name, alg in (("stab(V3) alone", stab3), ("stab(V_ls) alone", stabls)):
    psp = subalgebra(alg, [lambda X: X @ theta - theta @ X])
    say("    %-17s dim %d, Killing inertia %s, derived %d;  its intersection with PS: dim %d, same as stab(split): %s"
        % (name, len(alg), inertia(killing_form(alg)), derived_dim(alg), len(psp),
           span_dim(psp + stab) == len(stab) == len(psp)))
# (a) boosts of the (h00, s) block: any polarisation +1 on shears, -1 on shifts, G-orthogonal involution on the block
Gb_inv = np.linalg.inv(Gb)
Kb = Bblk @ (Gb_inv @ np.array([[0.0, 1.0], [-1.0, 0.0]])) @ np.linalg.pinv(Bblk)   # block generator in so(G)
say("    block generator in so(G):", np.allclose(Kb.T @ G + G @ Kb, 0, atol=1e-12))
for beta in (0.3, 1.0, 2.5):
    U = expm(beta * Kb)
    th_b = U @ theta @ np.linalg.inv(U)
    comm = max(np.linalg.norm(X @ th_b - th_b @ X) for X in stab)
    PSb = subalgebra(soG, [lambda X, t=th_b: X @ t - t @ X])
    say("    block boost beta=%.1f: polarisation (G theta' definite %s); stab(split) inside PS': %s; dim PS cap PS' = %d"
        % (beta, inertia(G @ th_b)[1] == 0 or inertia(G @ th_b)[0] == 0, comm < 1e-9,
           len(subalgebra(PS, [lambda X, t=th_b: X @ t - t @ X]))))


# (b) a boosted observer n' (spacetime boost along x): its own R_{n'} = tau_{n'} o T
def rho(L):
    """congruence action h -> L^{-T} h L^{-1} of a Lorentz map L on covariant h (pushforward)"""
    Li = np.linalg.inv(L)
    return op_matrix(lambda h: Li.T @ h @ Li)


for chi in (0.4, 1.2):
    Lb = np.eye(4)
    Lb[0, 0] = Lb[1, 1] = np.cosh(chi)
    Lb[0, 1] = Lb[1, 0] = np.sinh(chi)
    n2 = Lb @ np.array([1.0, 0, 0, 0])
    R2 = op_matrix(lambda h: tau_n(n2)(trace_rev(h)))
    say("    boosted observer chi=%.1f: R_n' involution %s, G R_n' definite %s, R_n' = rho(L) R_n rho(L)^-1 %s"
        % (chi, np.allclose(R2 @ R2, np.eye(10)), inertia(G @ R2)[1] == 0,
           np.allclose(R2, rho(Lb) @ theta @ np.linalg.inv(rho(Lb)), atol=1e-10)))
    inter = subalgebra(stab, [lambda X: X @ R2 - R2 @ X])
    say("      dim stab(split_n) cap PS_n' =", len(inter),
        "  (the n'-split's own stabiliser is conjugate and lies in PS_n')")
# (c) a random conjugate polarisation
Xr = sum(rng.normal() * X for X in soG) * 0.7
Ur = expm(Xr)
th_r = Ur @ theta @ np.linalg.inv(Ur)
say("    random SO(G)-conjugate polarisation: dim stab(split) cap PS_random =",
    len(subalgebra(stab, [lambda X: X @ th_r - th_r @ X])))
# (d) eigenvector of the Gram matrix in the UNnormalised basis {diag(1,0,0,0), diag(0,1,1,1)}
v1, v2 = u1, to_vec(np.diag([0.0, 1, 1, 1]))
Bu = np.array([v1, v2]).T
Gu = Bu.T @ G @ Bu
eu, wu = np.linalg.eigh(Gu)
wm2 = Bu @ wu[:, 0]
Vm2 = np.column_stack([np.eye(10)[:, i] for i in ISH] + [wm2])
Vp2 = orth_null(Vm2.T @ G)
P2 = np.hstack([Vp2, Vm2])
th2 = P2 @ np.diag([1.0] * 6 + [-1.0] * 4) @ np.linalg.inv(P2)
say("    unnormalised-basis eigenvector choice: G-sign of w_-'' = %.3f; G theta'' inertia %s (a polarisation iff "
    "definite); stab(split) commutes with theta'': %s; cos(w_-, w_-'') = %.4f"
    % (wm2 @ G @ wm2, inertia(G @ th2), max(np.linalg.norm(X @ th2 - th2 @ X) for X in stab) < 1e-9,
       abs(w_m @ wm2) / np.linalg.norm(wm2)))

# ------------------------------------------------------------------ R5  record cross-checks
say("\nR5  record cross-checks")
for th in (np.pi / 3, np.pi / 2, 2.0):
    gth = np.diag([np.exp(1j * th), 1, 1, 1])
    F = dewitt(gth, -0.5)
    # real X with X^T F + F X = 0 (complex), i.e. real and imaginary parts
    basis = []
    for k in range(100):
        E = np.zeros(100); E[k] = 1.0
        basis.append(E.reshape(10, 10))
    alg = subalgebra(basis, [lambda X: (X.T @ F + F @ X).real, lambda X: (X.T @ F + F @ X).imag])
    same = span_dim(alg + stab) == len(stab) == len(alg)
    say("    13 Oct geometric slice g_theta = diag(e^{i theta},1,1,1), theta = %.3f: real stabiliser of F dim %d; "
        "equal to stab(V3, V_ls): %s" % (th, len(alg), same))
S_frw = w_p / np.sqrt(3) - w_m
stab_frw = subalgebra(PS, [lambda X: X @ S_frw])
say("    22 Sep A1 F10 'FRW comoving' S ~ lapse/sqrt3 - conformal: stab in PS dim %d; equal to stab(V3, V_ls): %s"
    % (len(stab_frw), span_dim(stab_frw + stab) == len(stab) == len(stab_frw)))

# ------------------------------------------------------------------ R6  the so(3) on V_- is the diagonal (vector) one
Qm, _ = np.linalg.qr(Vm)
Gm = Qm.T @ G @ Qm
# orthonormal basis of V_- for -G
ev, evv = np.linalg.eigh(-Gm)
On = Qm @ evv @ np.diag(1 / np.sqrt(ev))
Oinv = np.linalg.pinv(On)


def hodge4(A):
    """Hodge star on 2-forms of R^4 (Euclidean), A antisymmetric 4x4"""
    out = np.zeros((4, 4))
    import itertools
    for i, j, k, l in itertools.permutations(range(4)):
        sgn = np.linalg.det(np.eye(4)[[i, j, k, l]])
        out[i, j] += 0.5 * sgn * A[k, l]
    return out


worst_ratio = []
for X in stab:
    A = Oinv @ X @ On                     # action on V_- in the orthonormal basis
    if np.linalg.norm(A) < 1e-9:
        continue
    sd = 0.5 * (A + hodge4(A))
    asd = 0.5 * (A - hodge4(A))
    worst_ratio.append((np.linalg.norm(sd), np.linalg.norm(asd)))
ratios = [a / b for a, b in worst_ratio if b > 1e-12]
say("\nR6  elements acting non-trivially on V_-: %d; |SD| / |ASD| ratios: %s (all 1: the diagonal su(2)_V, not chiral)"
    % (len(worst_ratio), np.round(ratios, 6)))
say("    so(5) part acts trivially on V_-: rank of the action of stab on V_- =",
    span_dim([Oinv @ X @ On for X in stab]))
