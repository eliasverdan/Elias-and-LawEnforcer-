"""CC04 - Item (2): the Lorentzian end of the per-k contour, and its KO class.

 (a) Gamma_k(theta) -> Gamma_k(pi) (continuous limit).  At theta = pi, F = sqrt(g) G_{-1/2} is i x (real) on the plane:
     Re F = 0 and F/i = G_eta|Gamma with inertia (7,3) for timelike k and (9,1) for spacelike k; the physical part
     is (6,0).  (The gauge directions carry G_eta = 2 c(k) eta, inertia (1,3) / (3,1).)  So F/i is NOT >= 0: the
     per-k plane escapes the 13 Oct endpoint theorem, which needs convergence of the full Feynman symbol (CC03.b).
 (b) Not the geometric slice: principal angles to Sym^2(R^4) are 0 (x9) and pi/2 (x1) for timelike k (only the
     gauge-invariant conformal mode is rotated), 0 (x7) and pi/2 (x3) for spacelike k (also the two ker-k shear
     modes that mix the timelike direction of ker k).
 (c) Not the observer/tetrad slice V+ (+) iV-: positive angles for the path's observer, for boosted observers and,
     for timelike k, for the rest-frame observer of k.  Lemma: G_eta|N_k^R is indefinite, while G_eta is positive
     on every observer plane, so no observer plane contains the real gauge orbit; dim(N_k^R cap V+(+)iV-) <= 1
     (timelike) or 3 (spacelike).  Nor modulo gauge (c3): V+ (+) iV- meets N_k^C in at most 3 real dimensions, so it
     does not descend to a contour of the physical quotient.
 (d) Uniform Feynman phase: on the physical plane S = (i/2) c(k) 1 (phase +pi/2 for spacelike k, -pi/2 for timelike
     k, the same for all six modes); the geometric quotient mixes both phases, and under the Feynman rotation of k0
     it diverges (conformal mode for timelike k; three modes for spacelike k).
 (e) Little-group obstruction: for spacelike k no SO(1,2)-invariant real 6-plane C in Sym^2(ker k)_C has
     Re(R_k|C) > 0 (invariant planes are e^{ia}R gamma (+) e^{ib} Sym^2_0,R and Re R = cos 2b x (3,2) on the
     second); for timelike k the SO(3)-invariant plane with R_k|C real positive is unique and is the LMS plane.
     The per-k plane at spacelike k is not invariant under the little group.
 (f) Observer dependence through the path: a path that rotates another time direction (Lam^T g_theta Lam) ends on
     the same plane for timelike k and on a different plane for spacelike k.
 (g) KO: Clifford-verified classes (q - p mod 8, gamma^2 = +Q, eta = +1); per-k plane (conventions beta = 1/2, xi^mu
     real): Euclidean end (10,0) KO 6; Lorentzian end (7,3) KO 4 (timelike k) / (9,1) KO 0 (spacelike k); physical
     quotient (6,0) at EVERY theta (convention-free).  In the interior the full plane has no (twisted) real structure;
     the physical part has one.
 (h) (referee M2) The full-fibre end form is fixed by two conventions that carry no action: the lift beta (beta != 1/2:
     Re F != 0, tau not G_eta-self-adjoint) and the real form of the divided-out orbit (tetrad-real gauge parameters:
     (6,4)/(10,0), KO 6, and for spacelike k a non-observer polarisation plane).
"""
import math

import numpy as np

from cc_common import (Recorder, banner, g_path, sqrt_det, cfac, odot, G_form, gram, S_gram, min_re_eig,
                       inertia, per_k_contour, quotient_frame, lift, sigma_basis, rand_real_k, principal_angles,
                       plane_Q, real_rank, boost, ko_class, st_slices, ETA, coords, theta_reflect)

banner("CC04  item (2): the Lorentzian end of the per-k contour and its KO class")
rec = Recorder("CC04_lorentzian_end")
rng = np.random.default_rng(1504)
stc = st_slices()
KT = [rand_real_k(rng, "timelike") for _ in range(8)]
KS_ = [rand_real_k(rng, "spacelike") for _ in range(8)]
PI = math.pi


def Gram_G(theta, basis):
    g = g_path(theta)
    return gram(lambda a, b: G_form(g, a, b), basis)


# ---------------------------------------------------------------- (a) limit, Re F = 0, inertia of F/i
ok_lim, ok_a, rows = True, True, []
for kind, KK in (("timelike", KT), ("spacelike", KS_)):
    for k in KK:
        gb, ph, _ = per_k_contour(PI, k)
        gb1, ph1, _ = per_k_contour(PI - 1e-7, k)
        ok_lim &= principal_angles(gb + ph, gb1 + ph1).max() < 1e-3
        F = sqrt_det(PI) * Gram_G(PI, gb + ph)
        Fi = (F / 1j)
        reF = float(np.max(np.abs(F.real)))
        full = inertia(Fi.real)
        phys = inertia(Fi.real[4:, 4:])
        gauge = inertia(Fi.real[:4, :4])
        want = ((7, 3, 0), (6, 0, 0), (1, 3, 0)) if kind == "timelike" else ((9, 1, 0), (6, 0, 0), (3, 1, 0))
        ok_a &= reF < 1e-9 and (full, phys, gauge) == want
    rows.append(f"{kind}: full {full}, physical {phys}, gauge {gauge}")
rec.add("CC04.a1", "Gamma_k(theta) -> Gamma_k(pi): principal angles between theta = pi - 1e-7 and pi below 1e-3 (16 k)",
        "verified", ok_lim, "", "1e-3 rad")
rec.add("CC04.a2", "theta = pi: Re F = 0 on the per-k plane and F/i = G_eta|Gamma has inertia (7,3) (timelike k) / "
        "(9,1) (spacelike k); physical part (6,0); real gauge directions (1,3) / (3,1).  F/i is not >= 0: the per-k "
        "end plane is not a limit of planes convergent for the full Feynman symbol", "proved", ok_a, " | ".join(rows),
        "exact inertia (8 k each)")

# ---------------------------------------------------------------- (b) not the geometric slice
geo = stc.geometric_slice()
ok_b, rows = True, []
for kind, KK in (("timelike", KT), ("spacelike", KS_)):
    for k in KK:
        gb, ph, _ = per_k_contour(PI, k)
        ang = principal_angles(gb + ph, geo)
        n90 = int(np.sum(np.abs(ang - PI / 2) < 1e-6))
        n0 = int(np.sum(ang < 1e-6))
        want = (1, 9) if kind == "timelike" else (3, 7)
        ok_b &= (n90, n0) == want
    rows.append(f"{kind}: {n90} angles pi/2, {n0} angles 0")
rec.add("CC04.b", "not the geometric (6,4) slice: the per-k end plane differs from Sym^2(R^4) by a rotation of exactly "
        "one direction (timelike k: the gauge-invariant conformal mode) or three (spacelike k: the conformal mode and "
        "the two ker-k shears through its timelike direction)", "proved", ok_b, " | ".join(rows), "1e-6 rad")

# ---------------------------------------------------------------- (c) not the observer slice; the lemma
T0 = stc.frame_slice(PI)                           # V+ (+) iV- of the path's observer e_0


def observer_plane(Lam):
    """V+ (+) iV- of the observer n = Lam e_0 (Lam a Lorentz map on vectors): h -> Lam^-T h Lam^-1."""
    Li = np.linalg.inv(Lam)
    return [Li.T @ h @ Li for h in T0]


def lorentz_to(n):
    """a Lorentz map sending e_0 to the unit timelike vector n (n^0 > 0), as a boost."""
    n = n / math.sqrt(-n @ ETA.real @ n)
    gam = n[0]
    v = n[1:] / gam
    L = np.eye(4)
    L[0, 0] = gam
    L[0, 1:] = L[1:, 0] = gam * v
    vv = v @ v
    if vv > 0:
        L[1:, 1:] = np.eye(3) + (gam - 1) * np.outer(v, v) / vv
    return L


assert np.allclose(lorentz_to(np.array([2.0, 1.0, 0.5, 0.3])).T @ ETA.real @ lorentz_to(np.array([2.0, 1.0, 0.5, 0.3])),
                   ETA.real)
min_ang, ok_lemma, rows = np.inf, True, []
def rand_observer():
    u = rng.normal(size=3)
    u /= np.linalg.norm(u)
    r = rng.uniform(0.1, 1.5)
    return lorentz_to(np.array([math.cosh(r), *(math.sinh(r) * u)]))


obs = [np.eye(4)] + [rand_observer() for _ in range(6)]
for kind, KK in (("timelike", KT), ("spacelike", KS_)):
    for k in KK:
        gb, ph, _ = per_k_contour(PI, k)
        Ls = list(obs)
        if kind == "timelike":
            ksharp = np.linalg.inv(ETA.real) @ k
            Ls.append(lorentz_to(ksharp if ksharp[0] > 0 else -ksharp))      # rest frame of k
        for L in Ls:
            Tn = observer_plane(L)
            min_ang = min(min_ang, float(principal_angles(gb + ph, Tn).max()))
            # lemma: G_eta positive on Tn, indefinite on N_k^R; intersection dimension bound
            ok_lemma &= inertia(Gram_G(PI, Tn).real) == (10, 0, 0)
            dim_int = 4 + 10 - real_rank(gb + Tn)
            bound = 1 if kind == "timelike" else 3
            ok_lemma &= dim_int <= bound
        GN = inertia(Gram_G(PI, gb).real)
        ok_lemma &= GN[0] > 0 and GN[1] > 0
    rows.append(f"{kind}: G_eta on N_k^R {GN}")
GT = Gram_G(PI, T0)
ok_lemma &= inertia(GT.real) == (10, 0, 0) and float(np.max(np.abs(GT.imag))) < 1e-9
rec.add("CC04.c1", "not the observer/tetrad slice: the per-k end plane is at positive distance from V+ (+) iV- for the "
        "path's observer, six boosted observers and (timelike k) the rest-frame observer of k", "verified",
        min_ang > 0.1, f"smallest largest-principal-angle over all pairs: {min_ang:.3f} rad", "> 0.1 rad")
rec.add("CC04.c2", "lemma: G_eta is positive definite on every observer plane but indefinite on the real gauge orbit "
        "N_k^R, so no observer plane contains it; measured dim(N_k^R cap observer plane) <= 1 (timelike) / 3 "
        "(spacelike)", "proved", ok_lemma, " | ".join(rows) + f"; G_eta on V+ (+) iV-: {inertia(GT.real)}", "exact")

# "modulo gauge" does not help: V+ (+) iV- meets the complex gauge plane N_k^C in at most 3 real dimensions, so its image
# in V/N_k^C is 7- to 10-dimensional, never a 6-dimensional contour of the physical quotient
dims_int = {}
k_par = np.array([1.0, 0, 0, 0])                         # k parallel to the path's observer (k = dt)
k_perp = np.array([0.0, 0, 0, 1.0])                      # k orthogonal to it (k = dz)
for name, k in [("k = dt", k_par), ("k = dz", k_perp)] + [(f"random {i}", rand_real_k(rng)) for i in range(6)]:
    gb, _, _ = per_k_contour(PI, k)
    NkC = gb + [1j * b for b in gb]
    dims_int[name] = 10 + 8 - real_rank(T0 + NkC)
ok_c3 = all(v_ <= 3 for v_ in dims_int.values()) and dims_int["k = dt"] == 3 and dims_int["k = dz"] == 3
# Proof of the bound.  For real k, N_k^C cap (V+ (+) iV-) = (N_k^R cap V+) (+) i (N_k^R cap V-), so its dimension is 4 only
# if N_k^R = (N_k^R cap V+) (+) (N_k^R cap V-), i.e. only if R_n preserves N_k^R.  But R_n = theta_n o T with T the trace
# reversal, T(k(.)x) = k(.)x - <k,x> eta, and eta (rank 4) is not of the form k(.)x' (rank <= 2): R_n never preserves N_k^R.
EB = []
for i in range(4):
    for j in range(i, 4):
        m_ = np.zeros((4, 4))
        m_[i, j] = m_[j, i] = 1.0
        EB.append(m_)


def mat_of(fun):
    """10 x 10 matrix of a linear map on Sym^2 in the coordinates `coords` (upper triangle)."""
    return np.array([coords(fun(e_)).real for e_ in EB]).T


def tau_of_plane(basis):
    """for a conjugation-split real 10-plane W+ (+) iW-: the involution +1 on W+, -1 on W- (coordinates)."""
    Z = np.array([coords(b_) for b_ in basis]).T
    U, sv, Vt = np.linalg.svd(Z.imag)
    Wp = (Z @ Vt[np.sum(sv > 1e-9):].T).real
    U, sv, Vt = np.linalg.svd(Z.real)
    Wm = (Z @ Vt[np.sum(sv > 1e-9):].T).imag
    T_ = np.hstack([Wp, Wm])
    assert T_.shape == (10, 10), T_.shape
    return T_ @ np.diag([1.0] * Wp.shape[1] + [-1.0] * Wm.shape[1]) @ np.linalg.inv(T_), Wp, Wm


ok_R, ok_split, nonpres = True, True, np.inf
for L in obs:
    Tn = observer_plane(L)
    tauN, Vp, Vm = tau_of_plane(Tn)
    n_vec = L @ np.array([1.0, 0, 0, 0])
    Th = theta_reflect(n_vec)
    RT = mat_of(lambda h: Th.T @ (h - 0.5 * np.trace(np.linalg.inv(ETA.real) @ h) * ETA.real) @ Th)
    ok_R &= np.allclose(RT, tauN, atol=1e-9)
    for k in [k_par, k_perp] + KT[:3] + KS_[:3]:
        gb, _, _ = per_k_contour(PI, k)
        Nmat = np.array([coords(b_).real for b_ in gb]).T
        # distance of R_n(N_k^R) from N_k^R (relative)
        proj = Nmat @ np.linalg.lstsq(Nmat, tauN @ Nmat, rcond=None)[0]
        nonpres = min(nonpres, float(np.linalg.norm(tauN @ Nmat - proj) / np.linalg.norm(tauN @ Nmat)))
        d_p = 4 + Vp.shape[1] - np.linalg.matrix_rank(np.hstack([Nmat, Vp]), tol=1e-9)
        d_m = 4 + Vm.shape[1] - np.linalg.matrix_rank(np.hstack([Nmat, Vm]), tol=1e-9)
        d_c = 10 + 8 - real_rank(Tn + gb + [1j * b_ for b_ in gb])
        ok_split &= d_c == d_p + d_m <= 3
rec.add("CC04.c3", "nor modulo gauge: dim(V+ (+) iV- cap N_k^C) = dim(N_k^R cap V+) + dim(N_k^R cap V-) <= 3 for every "
        "real k and observer (proof: equality 4 would make N_k^R invariant under R_n = theta_n o T, impossible since "
        "T(k(.)x) = k(.)x - <k,x> eta with eta of rank 4); measured 3 for k along or orthogonal to the observer, 0 for "
        "generic k.  So the observer plane does not descend to a contour of the physical quotient", "proved",
        ok_c3 and ok_R and ok_split and nonpres > 1e-3,
        f"{dims_int}; R_n = theta_n o T for 7 observers: {ok_R}; dimension split identity: {ok_split}; "
        f"min relative distance of R_n(N_k^R) from N_k^R: {nonpres:.3f}", "exact ranks; identity 1e-9")

# ---------------------------------------------------------------- (d) uniform Feynman phase vs geometric quotient
ok_d, rows = True, []
for kind, KK in (("timelike", KT), ("spacelike", KS_)):
    for k in KK:
        g, sq = g_path(PI), sqrt_det(PI)
        gb, ph, d = per_k_contour(PI, k)
        M = S_gram(g, sq, k, ph, 1.0, 0.5)
        c = cfac(g, k).real
        ok_d &= np.allclose(M, 0.5j * c * np.eye(6), atol=1e-10)
        # geometric quotient: real basis of Sym^2(ker k), lifted
        P = d["P"]
        Eb = []
        for (i, j) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]:
            m = np.zeros((3, 3), dtype=complex)
            m[i, j] = m[j, i] = 1.0
            Eb.append(lift(g, k, P, m, 0.5))
        Mg = S_gram(g, sq, k, Eb, 1.0, 0.5)
        npos, nneg, _ = inertia((Mg / 1j).real)
        # Feynman i-epsilon on the quotient: c -> c - i eps (S is linear in c on V/N_k, CC01.a)
        eps = 0.05 * abs(c)
        fac = (c - 1j * eps) / c
        nbad = int(np.sum(np.linalg.eigvalsh((fac * Mg).real) < 0))
        conv_perk = min_re_eig(fac * M) > 0
        # and the actual rotation of k0 for the per-k plane (its own ker k and frame)
        kk = k.astype(complex)
        kk[0] *= np.exp(0.05j)
        conv_perk &= min_re_eig(S_gram(g, sq, kk, per_k_contour(PI, kk)[1], 1.0, 0.5)) > 0
        want_split = (5, 1) if kind == "timelike" else (3, 3)
        sgn = (npos, nneg) if c > 0 else (nneg, npos)
        ok_d &= sgn == want_split and conv_perk and nbad == want_split[1]
    rows.append(f"{kind}: geometric quotient S/i split {(npos, nneg)}, divergent under Feynman rotation {nbad}; "
                f"per-k converges {conv_perk}")
rec.add("CC04.d", "theta = pi: on the per-k physical plane S = (i/2) c(k) 1 (one Feynman phase for all six modes); the "
        "geometric quotient carries both phases and its wrong-phase modes diverge under the Feynman i-epsilon "
        "c -> c - i eps (1 mode for timelike k, 3 for spacelike k) while the per-k plane converges (also with k0 "
        "rotated by +0.05 rad)", "proved", ok_d, " | ".join(rows), "exact; eps = 0.05|c|")

# ---------------------------------------------------------------- (e) little-group obstruction


def invariant_plane(theta, k, a, b):
    """e^{ia} R gamma (+) e^{ib} {gamma-traceless real} in Sym^2(ker k), P-basis coordinates (theta = pi only)."""
    g = g_path(theta)
    P, gam, A = quotient_frame(g, k)
    gi = np.linalg.inv(gam.real)
    basis = []
    for (i, j) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]:
        m = np.zeros((3, 3))
        m[i, j] = m[j, i] = 1.0
        basis.append(m - np.trace(gi @ m) / 3 * gam.real)          # gamma-traceless projections
    U, sv, _ = np.linalg.svd(np.array([b_.ravel() for b_ in basis]).T)    # the 6 projections span 5 dims
    tl = [U[:, i].reshape(3, 3) for i in range(5)]
    return [np.exp(1j * a) * gam.real] + [np.exp(1j * b) * t for t in tl], gam.real


def R_on(gam, plane):
    gi = np.linalg.inv(gam)
    return gram(lambda s1, s2: np.trace(gi @ s1 @ gi @ s2) - np.trace(gi @ s1) * np.trace(gi @ s2), plane)


grid = np.linspace(0, PI, 60, endpoint=False)               # contains 0 and pi/2
best_sp = -np.inf
for k in KS_[:4]:
    for a in grid:
        for b in grid:
            pl, gam = invariant_plane(PI, k, a, b)
            best_sp = max(best_sp, min_re_eig(R_on(gam, pl)))
uniq = []
for k in KT[:4]:
    for a in grid:
        for b in grid:
            pl, gam = invariant_plane(PI, k, a, b)
            Rm = R_on(gam, pl)
            if np.max(np.abs(Rm.imag)) < 1e-9 and min_re_eig(Rm) > 1e-9:
                uniq.append((round(a, 4), round(b, 4)))
uniq = sorted(set(uniq))
# the LMS plane is the (pi/2, 0) one for timelike k
k = KT[0]
gb, ph, d = per_k_contour(PI, k)
pl, gam = invariant_plane(PI, k, PI / 2, 0.0)
lifted = [lift(g_path(PI), k, d["P"], s, 0.5) for s in pl]
same = principal_angles(ph, lifted).max() < 1e-6
# spacelike: the per-k plane is moved by a little-group boost (inside ker k, fixing k)
k = KS_[0]
gb, ph, d = per_k_contour(PI, k)
P = d["P"]
w, V = np.linalg.eigh(d["gamma"].real)
tdir = P @ V[:, np.argmin(w)]                           # timelike direction of ker k
sdir = P @ V[:, np.argmax(w)]                           # a spacelike direction of ker k
tdir /= math.sqrt(abs(tdir @ ETA.real @ tdir))
sdir /= math.sqrt(sdir @ ETA.real @ sdir)
# boost generator in the (t, s) plane of ker k: K t = s, K s = t, K = t (x) s_flat - s (x) t_flat
B = np.eye(4) + math.sinh(0.7) * (np.outer(tdir, sdir @ ETA.real) - np.outer(sdir, tdir @ ETA.real)) \
    + (math.cosh(0.7) - 1) * (np.outer(sdir, sdir @ ETA.real) - np.outer(tdir, tdir @ ETA.real))
assert np.allclose(B.T @ ETA.real @ B, ETA.real) and np.allclose(k @ np.linalg.inv(B), k)
Bi = np.linalg.inv(B)
moved = [Bi.T @ h @ Bi for h in ph]
moved_ang = principal_angles(ph, moved).max()
rec.add("CC04.e", "little-group obstruction: for spacelike k no SO(1,2)-invariant plane e^{ia}R gamma (+) e^{ib}Sym^2_0 "
        "has Re(R_k|C) > 0 (60 x 60 grid, 4 k); for timelike k the SO(3)-invariant plane with R_k|C real positive is "
        "unique, (a, b) = (pi/2, 0), and is the LMS plane; the per-k plane at spacelike k is moved by a little-group "
        "boost", "proved", best_sp <= 1e-9 and uniq == [(round(PI / 2, 4), 0.0)] and same and moved_ang > 0.1,
        f"spacelike: best min Re-eig {best_sp:+.2e}; timelike real-positive set {uniq}; LMS = (pi/2, 0): {same}; "
        f"little-group boost (rapidity 0.7) moves the spacelike plane by {moved_ang:.3f} rad", "Schur + scan")

# ---------------------------------------------------------------- (f) observer dependence through the path
Lam = boost(0.6, axis=2) @ boost(-0.4, axis=1)
assert np.allclose(Lam.T @ ETA.real @ Lam, ETA.real)
dt, ds = 0.0, np.inf
for k in KT:
    a1 = per_k_contour(PI, k)
    a2 = per_k_contour(PI, k, Lam=Lam)
    dt = max(dt, float(principal_angles(a1[0] + a1[1], a2[0] + a2[1]).max()))
for k in KS_:
    a1 = per_k_contour(PI, k)
    a2 = per_k_contour(PI, k, Lam=Lam)
    ds = min(ds, float(principal_angles(a1[0] + a1[1], a2[0] + a2[1]).max()))
# and the boosted path converges too (its own frame)
okp = all(min_re_eig(S_gram(g_path(t_, Lam), sqrt_det(t_), k, per_k_contour(t_, k, beta=0.0, Lam=Lam)[1], 0.5, 0.0)) > 0
          for t_ in (0.5, 1.5, 2.5, 3.1) for k in KT[:3] + KS_[:3])
# the dependence is through the spacelike 2-plane ker k cap n^perp: for k in the plane of an x-boost it does not change
Lx = boost(0.6, axis=1)
same_bp = max(float(principal_angles(sum(per_k_contour(PI, kk)[:2], []), sum(per_k_contour(PI, kk, Lam=Lx)[:2], [])).max())
              for kk in (np.array([0.0, 1.0, 0, 0]), np.array([0.3, 1.0, 0, 0]) / np.linalg.norm([0.3, 1.0])))
rec.add("CC04.f", "the end plane depends on the path's time direction n only through spacelike k, and there only through "
        "the spacelike 2-plane ker k cap n^perp: a path rotating a boosted time direction ends on the same plane for every "
        "timelike k, on a different one for generic spacelike k, and on the same one for spacelike k in the boost plane "
        "(converging along the way, here in gauge (0.5, 0))", "verified",
        dt < 1e-6 and ds > 0.05 and okp and same_bp < 1e-6,
        f"timelike: max angle {dt:.1e}; generic spacelike: min over 8 k of max angle {ds:.3f}; k in the x-boost plane: "
        f"{same_bp:.1e}; boosted path converges: {okp}", "1e-6 / 0.05 rad")

# ---------------------------------------------------------------- (g) KO classes
table = {}
for (p, q) in [(10, 0), (6, 4), (9, 1), (7, 3), (6, 0), (5, 1), (3, 3)]:
    ko, eps, epp, rr = ko_class(p, q)
    table[(p, q)] = ko
ok_tab = all(table[pq] == (pq[1] - pq[0]) % 8 for pq in table) and table[(6, 4)] == 6 and table[(10, 0)] == 6
rec.add("CC04.g1", "KO classes from explicit Clifford modules (gamma^2 = +Q, J gamma J^-1 = +gamma, ST04 convention): "
        "(10,0) 6, (6,4) 6, (9,1) 0, (7,3) 4, (6,0) 2, (5,1) 4, (3,3) 0 = (q - p) mod 8", "verified", ok_tab,
        str(table), "exact labels")
# Euclidean end of the per-k plane (full) and the physical quotient along the path
ok_e0 = True
for k in KT[:3] + KS_[:3]:
    gb, ph, _ = per_k_contour(0.0, k)
    G0 = Gram_G(0.0, gb + ph)
    ok_e0 &= inertia(G0.real) == (10, 0, 0) and float(np.max(np.abs(G0.imag))) < 1e-9
ok_q = True
for th in np.linspace(0, PI, 13):
    for k in KT[:2] + KS_[:2]:
        gb, ph, _ = per_k_contour(th, k)
        ok_q &= np.allclose(Gram_G(th, ph), np.eye(6), atol=1e-9)
rec.add("CC04.g2", "conventions beta = 1/2 and xi^mu real (see h): per-k plane Euclidean end (10,0) -> KO 6 (as the "
        "tetrad contour); Lorentzian end (7,3) -> KO 4 (timelike k), (9,1) -> KO 0 (spacelike k) (a2).  Convention-free: "
        "the physical quotient has R_k|C = identity at EVERY theta -> (6,0), (q - p) mod 8 = 2, a real structure on the "
        "physical part along the whole path", "proved", ok_e0 and ok_q,
        f"Euclidean end (10,0): {ok_e0}; R_k|C = 1 on 13 theta x 4 k: {ok_q}", "exact")


def twisted_distance(phases):
    """min over chi of the matching distance between {p} and {chi - p} (a twisted real structure needs 0)."""
    best = np.inf
    for chi in np.linspace(-PI, PI, 2001):
        best = min(best, stc.phase_multiset_distance(np.array(phases), chi - np.array(phases)))
    return best


dists = []
for th in (0.6, 1.4, 2.2, 2.9):
    for k in (KT[0], KS_[0]):
        gb, ph, _ = per_k_contour(th, k)
        F = sqrt_det(th) * Gram_G(th, gb + ph)
        assert np.allclose(F, np.diag(np.diag(F)), atol=1e-9)
        dists.append(twisted_distance(np.angle(np.diag(F))))
d_end = [twisted_distance(np.angle(np.diag(sqrt_det(t_) * Gram_G(t_, sum(per_k_contour(t_, k)[:2], [])))))
         for t_ in (0.0, PI) for k in (KT[0], KS_[0])]
rec.add("CC04.g3", "interior: F on the full per-k plane is diagonal with non-matching phases (gauge block phases "
        "theta/2 + arg c + {0, theta}), so it has no twisted real structure for 0 < theta < pi; at both ends it has "
        "one", "verified", min(dists) > 0.05 and max(d_end) < 5e-3,
        f"interior min distance {min(dists):.3f}; endpoints max {max(d_end):.1e}", "grid 3.1e-3")

# ---------------------------------------------------------------- (h) the full-fibre end form is fixed by conventions
GM = np.array([[G_form(ETA, a_, b_).real for b_ in EB] for a_ in EB])            # G_eta in coordinates


def end_data(k, beta, real_form):
    """F on the theta = pi plane (gauge block in the given real form) (+) lift_beta(C_k); |Re F|/|F|; the
    G_eta-self-adjointness defect of tau; the V- coordinates."""
    gpi = g_path(PI)
    gb, ph, _ = per_k_contour(PI, k, beta=beta)
    if real_form == "tetrad":
        Einv = np.diag([np.exp(-0.5j * PI), 1, 1, 1])
        gb = [odot(k, gpi @ (Einv @ e_)) for e_ in np.eye(4)]
    F = sqrt_det(PI) * Gram_G(PI, gb + ph)
    ratio = float(np.max(np.abs(F.real)) / np.max(np.abs(F)))
    tau, Wp, Wm = tau_of_plane(gb + ph)
    GT = GM @ tau
    defect = float(np.max(np.abs(GT - GT.T)) / np.max(np.abs(GT)))
    return F, ratio, defect, Wm


rows, ok_h1 = [], True
for kind, KK in (("timelike", KT[:3]), ("spacelike", KS_[:3])):
    for be in (0.5, 0.0, 0.25, 0.75):
        rmin, dmin, rmax, dmax = np.inf, np.inf, 0.0, 0.0
        for k in KK:
            F, ratio, defect, _ = end_data(k, be, "real")
            rmin, rmax = min(rmin, ratio), max(rmax, ratio)
            dmin, dmax = min(dmin, defect), max(dmax, defect)
        if be == 0.5:
            ok_h1 &= rmax < 1e-9 and dmax < 1e-9
        else:
            ok_h1 &= rmin > 0.3 and dmin > 1e-3
        rows.append(f"{kind} beta={be}: |ReF|/|F| {rmin:.2f}-{rmax:.2f}, tau defect {dmin:.1e}-{dmax:.1e}")
neg0 = []
for k in KT[:2] + KS_[:2]:
    gb, ph, _ = per_k_contour(0.0, k, beta=0.75)
    neg0.append(float(np.linalg.eigvalsh(Gram_G(0.0, gb + ph).real).min()))
rec.add("CC04.h1", "the lift beta carries no action but fixes the full-fibre end form: with beta in {0, 1/4, 3/4} (same "
        "physical factor, CC01.c3) Re F != 0 on the theta = pi plane and tau_k is not G_eta-self-adjoint; at theta = 0, "
        "beta = 3/4, Re F has a negative eigenvalue, so the full-fibre '(10,0) at the Euclidean end' is a beta = 1/2 "
        "statement", "verified", ok_h1 and max(neg0) < -0.1, " | ".join(rows) + f" | theta=0, beta=3/4: min eig Re F "
        f"{min(neg0):.2f}..{max(neg0):.2f}", "beta = 1/2: 1e-9; others > 0.3 / 1e-3")

ok_h2, rows = True, []
eta_v = coords(ETA).real
for kind, KK in (("timelike", KT[:4]), ("spacelike", KS_[:4])):
    rels = []
    for k in KK:
        F, ratio, defect, Wm = end_data(k, 0.5, "tetrad")
        inr = inertia((F / 1j).real)
        want = (6, 4, 0) if kind == "timelike" else (10, 0, 0)
        ok_h2 &= ratio < 1e-9 and inr == want
        if kind == "spacelike":
            # a Krein polarisation plane (split, G_eta > 0), but its V- does not contain eta
            ok_h2 &= defect < 1e-9
            P_ = Wm @ np.linalg.lstsq(Wm, eta_v, rcond=None)[0]
            rels.append(float(np.linalg.norm(eta_v - P_) / np.linalg.norm(eta_v)))
    ok_h2 &= all(r_ > 0.2 for r_ in rels)
    rows.append(f"{kind}: F/i {inr}" + (f", eta off V- by {min(rels):.2f}-{max(rels):.2f}" if rels else ""))
rec.add("CC04.h2", "the real form of the divided-out orbit also fixes it: with tetrad-real gauge parameters (as in CC03.c) the "
        "same beta = 1/2 plane ends with F/i of inertia (6,4) (timelike k) and (10,0) (spacelike k), KO 6 in both "
        "cases (the 13 Oct value); for spacelike k the end plane is then a Krein polarisation plane, but not an "
        "observer one (eta is not in its V-)", "verified", ok_h2, " | ".join(rows), "exact inertia; 1e-9")
rec.finish()
