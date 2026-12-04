"""CC01 - The identities behind the per-k (LMS-transported) contour on a complex metric.

 (a) Theorem B(3) of the 15 Oct report holds for COMPLEX g: on V/N_k the Fierz-Pauli symbol is
     Q_k = -1/2 c(k) ADM_gamma(s,s), s = h|ker k, gamma = g|ker k, ADM = DeWitt(-1) on Sym^2(ker k)
     (polynomial identity; random complex g, k, h; Schwartz-Zippel).
 (b) For any complex symmetric gamma = A^2 (A symmetric): ADM_gamma(A sigma A) = tr(sigma^2) - (tr sigma)^2.
     With sigma = sigma_0 + i t 1 (sigma_0 real traceless): tr sigma_0^2 + 6 t^2 > 0  (sympy, symbolic A).
 (c) The lift: h = lift_beta(s) restricts to s and has v_beta(h) = 0; S_{alpha,beta} has no cross terms between
     N_k and the lifted plane, and on the lifted plane it equals -sqrt(g) Q_k for every (alpha, beta), beta != 1.
 (d) Ghost symbol: v_beta(k (.) x) = c x + (1 - 2 beta) <k,x> k, eigenvalues c (x3) and 2(1-beta) c:
     beta = 1 is degenerate (gradient diffeomorphisms unfixed).
 (e) The pencil ratio rho(lam) = (2-n)(1+lam)/(1+n lam) of Theorem B(4) holds on complex g (theta-independent):
     generalized eigenvalues of (Q_k, G_lam|slice_lam) are -c/2 (x5) and -c rho/2.
 (f) The contour is canonical: independent of the choice of the delta_ref-orthonormal basis P of ker k
     (random O(3) rotations), and Gamma_{-k} = Gamma_k (needed for the reality pairing of modes k, -k).
 (g) Continuity in theta for fixed real k (principal branch never crosses its cut for theta < pi).
"""
import math

import numpy as np
import sympy as sp

from cc_common import (Recorder, banner, g_path, sqrt_det, odot, G_form, cfac, fp, vgf, S_gram, gram,
                       per_k_contour, quotient_frame, lift, sigma_basis, ker_basis, rand_real_k,
                       principal_angles, sym_sqrtm)

banner("CC01  identities of the per-k contour on a complex metric")
rec = Recorder("CC01_identities")
rng = np.random.default_rng(20261015)


def rand_csym(n=4, scale=1.0):
    a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return scale * (a + a.T)


def adm(gam, s1, s2):
    gi = np.linalg.inv(gam)
    return np.trace(gi @ s1 @ gi @ s2) - np.trace(gi @ s1) * np.trace(gi @ s2)


# ---------------------------------------------------------------- (a) Q_k = -1/2 c ADM on the quotient, complex g
dev = 0.0
for _ in range(300):
    g = rand_csym() + 5 * np.eye(4)
    k = rng.normal(size=4) + 1j * rng.normal(size=4)
    P = ker_basis(k)                                  # complex basis of ker k
    assert np.max(np.abs(k @ P)) < 1e-10
    h1, h2 = rand_csym(), rand_csym()
    gam = P.T @ g @ P
    lhs = fp(g, k, h1, h2)
    rhs = -0.5 * cfac(g, k) * adm(gam, P.T @ h1 @ P, P.T @ h2 @ P)
    dev = max(dev, abs(lhs - rhs) / max(1.0, abs(rhs)))
rec.add("CC01.a", "complex g, complex k: Q_k(h1,h2) = -1/2 c(k) ADM_gamma(h1|ker k, h2|ker k) (Theorem B(3) "
        "continued to complex metrics)", "proved", dev < 1e-10, f"max rel dev {dev:.1e} over 300 random points",
        "1e-10; polynomial identity (Schwartz-Zippel)")

# ---------------------------------------------------------------- (b) ADM on the frame contour, symbolic
a11, a12, a13, a22, a23, a33 = sp.symbols("a11 a12 a13 a22 a23 a33")
A = sp.Matrix([[a11, a12, a13], [a12, a22, a23], [a13, a23, a33]])
x = sp.symbols("x0:5", real=True)
t = sp.Symbol("t", real=True)
sig0 = sp.Matrix([[x[3] + x[4], x[0], x[1]], [x[0], -x[3] + x[4], x[2]], [x[1], x[2], -2 * x[4]]])
sig = sig0 + sp.I * t * sp.eye(3)
gam = A * A
Ainv = A.inv()
# gamma^-1 (A sigma A) = A^-1 sigma A, so the identity holds before simplification; verify it exactly
M = Ainv * Ainv * (A * sig * A)
Mred = sp.simplify(M - Ainv * sig * A)
lhs = (Ainv * sig * A * Ainv * sig * A).trace() - (Ainv * sig * A).trace() ** 2
val = sp.simplify(sp.expand(lhs) - ((sig0 * sig0).trace() + 6 * t ** 2))
rec.add("CC01.b", "for every complex symmetric gamma = A^2: ADM_gamma(A sigma A) = tr(sigma^2) - (tr sigma)^2, "
        "= tr(sigma_0^2) + 6 t^2 > 0 on sigma = sigma_0 + i t 1 (the frame contour C_k is real positive for R_k)",
        "proved", Mred == sp.zeros(3, 3) and val == 0, f"gamma^-1 A s A - A^-1 s A = {Mred == sp.zeros(3, 3)}; "
        f"residual {val}", "exact (sympy, symbolic A)")

# ---------------------------------------------------------------- (c) lift, cross terms, gauge independence
dev_restr, dev_v, dev_cross, dev_gauge = 0.0, 0.0, 0.0, 0.0
gauges = [(1.0, 0.5), (0.5, 0.5), (2.0, 0.5), (1.0, 0.0), (0.3 * np.exp(0.7j), 0.25), (4.0, 0.75), (1.0, -1.0)]
for trial in range(60):
    th = rng.uniform(0, math.pi * 0.999)
    k = rng.normal(size=4)
    g = g_path(th)
    sq = sqrt_det(th)
    P, gamP, A = quotient_frame(g, k)
    ref_phys = None
    for (al, be) in gauges:
        gb, ph, d = per_k_contour(th, k, beta=be)
        for h, sP in zip(ph, d["sP"]):
            dev_restr = max(dev_restr, np.max(np.abs(d["P"].T @ h @ d["P"] - sP)))
            dev_v = max(dev_v, np.max(np.abs(vgf(g, k, h, be))))
        M = S_gram(g, sq, k, gb + ph, al, be)
        dev_cross = max(dev_cross, float(np.max(np.abs(M[:4, 4:]))) / max(1.0, float(np.max(np.abs(M)))))
        phys = M[4:, 4:]
        if ref_phys is None:
            ref_phys = phys
        dev_gauge = max(dev_gauge, float(np.max(np.abs(phys - ref_phys))))
rec.add("CC01.c1", "lift_beta(s) restricts to s on ker k and lies in ker v_beta (60 random (theta, k) x 7 gauges, "
        "incl. complex alpha)", "verified", dev_restr < 1e-10 and dev_v < 1e-10,
        f"max |P^T h P - s| {dev_restr:.1e}, max |v_beta(h)| {dev_v:.1e}", "1e-10")
rec.add("CC01.c2", "S_{alpha,beta} has no cross terms between the real gauge directions N_k^R and the lifted physical "
        "plane, in every gauge (gauge invariance of Q_k + v_beta = 0 on the lift)", "proved", dev_cross < 1e-10,
        f"max |cross| / max |S| = {dev_cross:.1e}", "1e-10")
rec.add("CC01.c3", "on the lifted physical plane S_{alpha,beta} is the same matrix for every (alpha, beta) (beta != 1): "
        "the physical factor of the per-k contour is gauge independent", "proved", dev_gauge < 1e-10,
        f"max deviation between gauges {dev_gauge:.1e}", "1e-10")

# ---------------------------------------------------------------- (d) ghost symbol and beta = 1
dev_gh, ok_deg = 0.0, True
for _ in range(100):
    th = rng.uniform(0, math.pi)
    g = g_path(th)
    gi = np.linalg.inv(g)
    k = rng.normal(size=4) + 1j * rng.normal(size=4) * rng.integers(0, 2)
    beta = rng.uniform(-1, 2)
    c = k @ gi @ k
    L = np.array([vgf(g, k, odot(k, e), beta) for e in np.eye(4)]).T      # columns: x = e_a (covector)
    pred = c * np.eye(4) + (1 - 2 * beta) * np.outer(k, gi @ k)
    dev_gh = max(dev_gh, float(np.max(np.abs(L - pred))))
    ev = np.sort_complex(np.linalg.eigvals(L))
    want = np.sort_complex(np.array([c, c, c, 2 * (1 - beta) * c]))
    dev_gh = max(dev_gh, float(np.max(np.abs(ev - want))) / max(1.0, abs(c)))
    L1 = np.array([vgf(g, k, odot(k, e), 1.0) for e in np.eye(4)]).T
    # x is the covector g xi; the null direction x = k is xi = g^-1 k, a gradient diffeomorphism
    ok_deg &= np.linalg.norm(L1 @ k) < 1e-10 * max(1.0, np.linalg.norm(k)) ** 3
rec.add("CC01.d", "ghost symbol v_beta(k (.) x) = c x + (1-2beta)<k,x>k, eigenvalues c (x3), 2(1-beta)c; at beta = 1 "
        "it annihilates x = k, i.e. xi = g^-1 k (gradient diffeomorphisms are not fixed: a degenerate gauge)",
        "proved", dev_gh < 1e-9 and ok_deg, f"max dev {dev_gh:.1e}; beta = 1 null vector x = k: {ok_deg}", "1e-9")

# ---------------------------------------------------------------- (e) rho(lam) on complex g
dev_rho = 0.0
for _ in range(40):
    th = rng.uniform(0, math.pi * 0.999)
    g = g_path(th)
    k = rng.normal(size=4)
    lam = rng.uniform(-0.99, -0.26)
    beta = -lam
    P, gamP, A = quotient_frame(g, k)
    # a complex basis of the lam-slice: lifts of a basis of Sym^2(ker k)
    Eb = []
    for (i, j) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]:
        m = np.zeros((3, 3), dtype=complex)
        m[i, j] = m[j, i] = 1.0
        Eb.append(lift(g, k, P, m, beta))
    Qm = gram(lambda a, b: fp(g, k, a, b), Eb)
    Rm = gram(lambda a, b: G_form(g, a, b, lam), Eb)
    ev = np.sort_complex(np.linalg.eigvals(np.linalg.solve(Rm, Qm)))
    c = cfac(g, k)
    rho = (2 - 4) * (1 + lam) / (1 + 4 * lam)
    want = np.sort_complex(np.array([-c / 2] * 5 + [-c * rho / 2]))
    dev_rho = max(dev_rho, float(np.max(np.abs(ev - want))) / abs(c))
rec.add("CC01.e", "on complex g_theta the pencil (Q_k, G_lam|slice) has eigenvalues -c/2 (x5) and -c rho/2 with "
        "rho = (2-n)(1+lam)/(1+n lam): the LMS isotropy (rho = 1 iff lam = -1/2) is theta-independent", "proved",
        dev_rho < 1e-8, f"max rel dev {dev_rho:.1e} (40 random theta, k, lam in the window)", "1e-8")

# ---------------------------------------------------------------- (f) canonical: basis independence, k -> -k
dmax_basis, dmax_sign = 0.0, 0.0
for _ in range(30):
    th = rng.uniform(0, math.pi * 0.999)
    k = rng.normal(size=4)
    g = g_path(th)
    gb, ph, d = per_k_contour(th, k)
    O, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    P2 = d["P"] @ O
    gam2 = P2.T @ g @ P2
    A2 = sym_sqrtm(gam2)
    ph2 = [lift(g, k, P2, A2 @ s @ A2, 0.5) for s in sigma_basis()]
    dmax_basis = max(dmax_basis, float(principal_angles(gb + ph, gb + ph2).max()))
    gbm, phm, _ = per_k_contour(th, -k)
    dmax_sign = max(dmax_sign, float(principal_angles(gb + ph, gbm + phm).max()))
rec.add("CC01.f", "the per-k plane does not depend on the delta-orthonormal basis of ker k (random O(3)), and "
        "Gamma_{-k} = Gamma_k", "verified", dmax_basis < 1e-6 and dmax_sign < 1e-6,
        f"max principal angle: basis change {dmax_basis:.1e}, k -> -k {dmax_sign:.1e}", "1e-6 rad")

# ---------------------------------------------------------------- (g) continuity in theta
def max_jump(k, n):
    ths = np.linspace(0, math.pi - 1e-3, n)
    prev, jm = None, 0.0
    for th in ths:
        gb, ph, _ = per_k_contour(th, k)
        if prev is not None:
            jm = max(jm, float(principal_angles(prev, gb + ph).max()))
        prev = gb + ph
    return jm


ratios, rows = [], []
for kind in ("timelike", "spacelike", None):
    for _ in range(4):
        k = rand_real_k(rng, kind)
        j1, j4 = max_jump(k, 400), max_jump(k, 1600)
        ratios.append(j1 / j4)
        rows.append(f"q_L={-k[0] ** 2 + k[1:] @ k[1:]:+.2f}: {j1:.1e}/{j4:.1e}")
# Linear scaling of the largest step with the grid step means a continuous (Lipschitz) family; a branch jump
# would not shrink.  The largest steps sit at theta -> pi for nearly null k (speed ~ 1/|c_pi(k)|).
rec.add("CC01.g", "theta -> Gamma_k(theta) is continuous on [0, pi): the largest principal-angle step between grid "
        "neighbours shrinks 4x when the grid is refined 4x (12 momenta; no branch jump; fast rotation near "
        "theta = pi for nearly null k)", "verified", min(ratios) > 3.5 and max(ratios) < 4.5,
        f"step ratio (400 vs 1600 points) in [{min(ratios):.2f}, {max(ratios):.2f}]; " + "; ".join(rows[:6]) + " ...",
        "ratio in (3.5, 4.5)")
rec.finish()
