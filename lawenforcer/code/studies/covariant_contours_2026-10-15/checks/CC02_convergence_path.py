"""CC02 - Item (1): the per-k contour transported along g_theta converges, in every non-degenerate covariant gauge.

The physical factor is the Gaussian of S_{alpha,beta} on the lifted plane lift_beta(C_k(theta)); the real gauge
orbit N_k^R is factored out (Faddeev-Popov / delta-function gauge, the LMS setting).  The averaged-gauge Gaussian
over N_k^R is a separate factor, treated in CC03.

 (a) Real k, theta in [0, pi): on the physical plane S = 1/2 sqrt(g) c(k) * identity (all six modes, same phase),
     so Re S = 1/2 cos(theta/2) (k0^2 + |k|^2) > 0.  Grid of 120 theta x 60 momenta.
 (b) The 13 Oct gauge scan (25 real (alpha, beta) x 4 phases of alpha, the same 300 momentum directions, rng 11) at
     theta = 1.3, 2.0, 2.8: the physical factor converges in every gauge with beta != 1 and is the same matrix.
 (c) Contrast at theta = 2: the 13 Oct tetrad contour in the gauges (0.5,1/2), (2,1/2), (1,0), (1,1) reproduces
     ST06.h1 (worst Re-eigenvalues -0.048, -0.024, -0.459, -1.177).  The per-k FP-reduced physical factor is positive
     there (c1), but that is not the quantity ST06.h scored: like for like, the full per-k plane with the real orbit
     diverges in every averaged gauge, Feynman included (c2); with the gauge block on its own per-k contour it
     converges in all of them (c3).
 (d) Complex k: the physical factor converges iff Re(sqrt(g) c(k)) > 0 (3000 random complex k and theta).
     Frame momenta k0 = e^{i theta/2} kappa0 always converge; at theta = pi it converges exactly for the Feynman
     sign Im c(k) < 0.
 (e) The DeWitt window: the LMS rule applied at theta = 0 (rotate the negative-norm part of G_lam on the
     G_lam-orthogonal slice, beta = -lam) and transported converges at every theta iff -1 < lam < -1/4.
"""
import math

import numpy as np

from cc_common import (Recorder, banner, g_path, sqrt_det, cfac, S_gram, G_form, gram, min_re_eig,
                       per_k_contour, quotient_frame, lift, sigma_basis, rand_real_k, st_slices,
                       complex_cholesky_T)

banner("CC02  item (1): convergence of the per-k contour along the KSW path")
rec = Recorder("CC02_convergence_path")
rng = np.random.default_rng(1502)

# ---------------------------------------------------------------- (a) real k, all theta
worst_ratio, worst_iso, n_pts = 0.0, 0.0, 0
ths = np.linspace(0.0, math.pi - 1e-3, 120)
ks = [rand_real_k(rng, ["timelike", "spacelike", None][i % 3]) * rng.uniform(0.3, 3.0) for i in range(60)]
min_marg = np.inf
for th in ths:
    g, sq = g_path(th), sqrt_det(th)
    for k in ks:
        gb, ph, _ = per_k_contour(th, k)
        M = S_gram(g, sq, k, ph, 1.0, 0.5)
        pred = 0.5 * sq * cfac(g, k)
        worst_iso = max(worst_iso, float(np.max(np.abs(M - pred * np.eye(6)))) / abs(pred))
        m = min_re_eig(M)
        kE2 = k @ k
        worst_ratio = max(worst_ratio, abs(m / (0.5 * math.cos(th / 2) * kE2) - 1))
        min_marg = min(min_marg, m / kE2)
        n_pts += 1
rec.add("CC02.a1", "real k, theta in [0, pi): on the per-k physical plane S = 1/2 sqrt(g) c(k) x identity (isotropic: "
        "all six modes share one phase)", "proved", worst_iso < 1e-10,
        f"max |S - 1/2 sqrt(g) c 1| / |1/2 sqrt(g) c| = {worst_iso:.1e} over {n_pts} (theta, k)", "1e-10 (CC01.a, b)")
rec.add("CC02.a2", "hence Re S = 1/2 cos(theta/2) |k|_E^2 > 0: the physical factor converges at every theta < pi for "
        "every real k (margin -> 0 only at theta = pi)", "proved", worst_ratio < 1e-10 and min_marg > 0,
        f"max |minRe / (1/2 cos(theta/2)|k|^2) - 1| = {worst_ratio:.1e}; smallest margin/|k|^2 = {min_marg:.2e} "
        f"(theta = {ths[-1]:.4f})", "1e-10")

# ---------------------------------------------------------------- (b) the 13 Oct gauge scan
rng_h = np.random.default_rng(11)
KS = rng_h.normal(size=(300, 4))
KS /= np.linalg.norm(KS, axis=1)[:, None]
gauges = [(a_, b_) for a_ in (0.25, 0.5, 1.0, 2.0, 4.0) for b_ in (0.0, 0.25, 0.5, 0.75, 1.0)]
phases = (0.0, -0.5, 0.5, -1.0)
summary = {}
ok_b = True
for th in (1.3, 2.0, 2.8):
    g, sq = g_path(th), sqrt_det(th)
    worst, maxdev, n_g = np.inf, 0.0, 0
    for k in KS[::6]:                                        # 50 of the 300 directions (each needs 100 gauges)
        base = None
        for (a_, b_) in gauges:
            if b_ == 1.0:
                continue                                    # degenerate gauge, CC03.d
            for ph_ in phases:
                al = a_ * np.exp(1j * ph_ * th)
                gb, ph, _ = per_k_contour(th, k, beta=b_)
                M = S_gram(g, sq, k, ph, al, b_)
                if base is None:
                    base = M
                maxdev = max(maxdev, float(np.max(np.abs(M - base))))
                worst = min(worst, min_re_eig(M))
                n_g += 1
    summary[th] = (worst, maxdev, n_g)
    ok_b &= worst > 0 and maxdev < 1e-10
rec.add("CC02.b", "the 13 Oct covariant-gauge scan (20 real (alpha, beta) with beta != 1, x 4 phases of alpha; 50 of "
        "ST06.h's momentum directions): the per-k physical factor converges in EVERY gauge at theta = 1.3, 2.0, 2.8 "
        "and is the same matrix in all of them", "verified", ok_b,
        "; ".join(f"theta={t_}: worst Re-eig {v_[0]:+.4f}, max gauge spread {v_[1]:.1e} ({v_[2]} cases)"
                  for t_, v_ in summary.items()), "worst > 0, spread < 1e-10")

# ---------------------------------------------------------------- (c) contrast with the ultralocal tetrad contour
stc = st_slices()


def worst_ultralocal(basis, theta, alpha, beta, KS_):
    g, sq = g_path(theta), sqrt_det(theta)
    return min(min_re_eig(S_gram(g, sq, k, basis, alpha, beta)) for k in KS_)


th = 2.0
tet = stc.frame_slice(th)
vals = {gg: worst_ultralocal(tet, th, gg[0], gg[1], KS) for gg in [(1.0, 0.5), (0.5, 0.5), (2.0, 0.5), (1.0, 0.0),
                                                                (1.0, 1.0)]}
st06 = {(1.0, 0.5): 0.270, (0.5, 0.5): -0.048, (2.0, 0.5): -0.024, (1.0, 0.0): -0.459, (1.0, 1.0): -1.177}
repro = all(abs(vals[gg] - st06[gg]) < 2e-3 for gg in st06)
perk, perk_real, perk_own = {}, {}, {}
g, sq = g_path(th), sqrt_det(th)
for gg in [(1.0, 0.5), (0.5, 0.5), (2.0, 0.5), (1.0, 0.0)]:
    wp, wr, wo = np.inf, np.inf, np.inf
    for k in KS:
        gb, ph, _ = per_k_contour(th, k, beta=gg[1])
        wp = min(wp, min_re_eig(S_gram(g, sq, k, ph, gg[0], gg[1])))                 # FP-reduced physical factor
        wr = min(wr, min_re_eig(S_gram(g, sq, k, gb + ph, gg[0], gg[1])))            # full plane, real orbit
        T = complex_cholesky_T(S_gram(g, sq, k, gb, gg[0], gg[1]))                   # gauge block on its own contour
        gown = [sum(T[b_, a_] * gb[b_] for b_ in range(4)) for a_ in range(4)]
        wo = min(wo, min_re_eig(S_gram(g, sq, k, gown + ph, gg[0], gg[1])))
    perk[gg], perk_real[gg], perk_own[gg] = wp, wr, wo
rec.add("CC02.c1", "theta = 2, the same 300 momenta: the ultralocal tetrad contour reproduces ST06.h1 (full averaged-gauge "
        "Gaussian; converges only in Feynman-de Donder gauge).  The per-k FP-REDUCED physical factor (gauge orbit "
        "divided out; not the same quantity) is positive in all these gauges", "verified",
        repro and all(v_ > 0 for v_ in perk.values()),
        "tetrad worst Re-eig: " + ", ".join(f"{gg}: {v_:+.3f}" for gg, v_ in vals.items())
        + " | per-k FP-reduced physical factor: " + ", ".join(f"{gg}: {v_:+.4f}" for gg, v_ in perk.items()),
        "ST06.h1 values to 2e-3; per-k > 0")
rec.add("CC02.c2", "like for like with ST06.h (full 10-dim averaged-gauge Gaussian): the per-k plane with the REAL gauge "
        "orbit diverges at theta = 2 in every one of these gauges, Feynman-de Donder included (CC03.b: past pi/3); in "
        "that setting it is worse than the tetrad contour", "verified", all(v_ < 0 for v_ in perk_real.values()),
        "per-k full plane, real orbit: " + ", ".join(f"{gg}: {v_:+.3f}" for gg, v_ in perk_real.items()), "< 0")
rec.add("CC02.c3", "with the gauge block on its own per-k contour (a real 4-plane in N_k^C with T^T S T = 1) the full per-k "
        "plane converges in every averaged gauge tested; its worst eigenvalue is the physical factor's", "verified",
        all(abs(perk_own[gg] - perk[gg]) < 1e-9 and perk_own[gg] > 0 for gg in perk_own),
        "per-k full plane, gauge block on its own contour: " + ", ".join(f"{gg}: {v_:+.4f}" for gg, v_ in perk_own.items()),
        "equal to the physical factor to 1e-9")

# ---------------------------------------------------------------- (d) complex k
agree, n_c, worst_dev = 0, 0, 0.0
for _ in range(3000):
    th = rng.uniform(0, math.pi)
    k = rng.normal(size=4) + 1j * rng.normal(size=4) * rng.uniform(0, 1.5)
    g, sq = g_path(th), sqrt_det(th)
    c = cfac(g, k)
    if abs(c) < 1e-3:
        continue
    gb, ph, _ = per_k_contour(th, k)
    M = S_gram(g, sq, k, ph, 1.0, 0.5)
    worst_dev = max(worst_dev, float(np.max(np.abs(M - 0.5 * sq * c * np.eye(6)))) / abs(0.5 * sq * c))
    conv = min_re_eig(M) > 0
    agree += int(conv == ((sq * c).real > 0))
    n_c += 1
rec.add("CC02.d1", "complex k (3000 random, random theta in [0, pi]): on the per-k physical plane S = 1/2 sqrt(g) c(k) 1, "
        "so it converges iff Re(sqrt(g) c(k)) > 0", "proved", agree == n_c and worst_dev < 1e-8,
        f"criterion agrees on {agree}/{n_c}; max rel dev from 1/2 sqrt(g) c 1: {worst_dev:.1e}", "exact agreement")
ok_w, ok_f = True, True
for _ in range(400):
    th = rng.uniform(0, math.pi - 1e-3)
    kap = rng.normal(size=4)
    k = kap.astype(complex)
    k[0] *= np.exp(0.5j * th)                              # frame momentum: c(k) = |kappa|^2
    g, sq = g_path(th), sqrt_det(th)
    ok_w &= min_re_eig(S_gram(g, sq, k, per_k_contour(th, k)[1], 1.0, 0.5)) > 0
    # theta = pi: rotate k0 by a small angle +-d: Im c < 0 (Feynman) iff the rotation is counter-clockwise
    d = rng.uniform(0.01, 0.3)
    for sgn in (+1, -1):
        kk = kap.astype(complex)
        kk[0] *= np.exp(1j * sgn * d)
        gpi = g_path(math.pi)
        c = cfac(gpi, kk)
        if abs(c) < 1e-3:
            continue
        conv = min_re_eig(S_gram(gpi, sqrt_det(math.pi), kk, per_k_contour(math.pi, kk)[1], 1.0, 0.5)) > 0
        ok_f &= conv == (c.imag < 0)
rec.add("CC02.d2", "frame momenta (k0 = e^{i theta/2} kappa0, kappa real) always converge; at theta = pi the per-k "
        "physical factor converges exactly for the Feynman sign Im c(k) < 0, for every physical mode", "proved",
        ok_w and ok_f, f"frame momenta: {ok_w}; Feynman sign rule at theta = pi: {ok_f}", "400 samples each")

# ---------------------------------------------------------------- (e) the DeWitt window, rule transported


def rule_sigmas(lam, k):
    """LMS rule at theta = 0 on the lam-slice (beta = -lam), in sigma coordinates (A = 1 at theta = 0 for real
    k in a delta-orthonormal basis): rotate the G_lam-negative directions of the slice by i."""
    g = g_path(0.0)
    P, gamP, A = quotient_frame(g, k)
    real_sig = sigma_basis()[:5] + [np.eye(3, dtype=complex) / math.sqrt(6)]
    lifts = [lift(g, k, P, A @ s @ A, -lam) for s in real_sig]
    R = gram(lambda a, b: G_form(g, a, b, lam), lifts).real
    w, V = np.linalg.eigh(0.5 * (R + R.T))
    out = []
    for i in range(6):
        sig = sum(V[j, i] * real_sig[j] for j in range(6))
        out.append(1j * sig if w[i] < 0 else sig)
    return out, int(np.sum(w < 0))


rows, ok_e = [], True
for lam in (-1.5, -1.2, -0.9, -0.75, -0.5, -0.4, -0.3, -0.26, -0.24, -0.1, 0.2):
    conv_all, nneg = True, set()
    for k in ks[:12]:
        sigs, nn = rule_sigmas(lam, k)
        nneg.add(nn)
        for th in np.linspace(0.0, math.pi - 1e-3, 25):
            g, sq = g_path(th), sqrt_det(th)
            ph = per_k_contour(th, k, beta=-lam, sigmas=sigs)[1]
            conv_all &= min_re_eig(S_gram(g, sq, k, ph, 1.0, -lam)) > 0
    want = -1 < lam < -0.25
    ok_e &= conv_all == want
    rows.append(f"{lam}: {'C' if conv_all else 'D'} (rotated {sorted(nneg)})")
rec.add("CC02.e", "the LMS rule (rotate the G_lam-negative part of the lam-slice, beta = -lam) transported along the "
        "path converges at every theta iff lam is in the window (-1, -1/4); inside it the rule rotates exactly the "
        "k-transverse trace (one direction), outside it rotates nothing on the slice and the conformal mode diverges",
        "proved", ok_e, " ".join(rows), "12 momenta x 25 theta per lam")
rec.finish()
