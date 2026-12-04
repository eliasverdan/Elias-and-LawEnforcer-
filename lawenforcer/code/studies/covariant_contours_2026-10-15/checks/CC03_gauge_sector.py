"""CC03 - Item (1), the gauge sector: what an averaged gauge does to the real gauge orbit, and the gauge beta = 1.

 (a) Identity: on the real gauge directions n = k (.) (g xi), xi real,
         S_{alpha,beta}(n, n) = (sqrt(g)/alpha) [ c^2 (xi.g.xi) + c (1-2beta)(3-2beta) (k.xi)^2 ].
 (b) Theorem: for EVERY covariant averaged gauge (any complex alpha, any beta) the Gaussian over the real
     diffeomorphism directions diverges for some real k once theta > pi/3.  (Directions xi in ker k see only
     c^2 (xi g xi); a nearly temporal k with spatial xi and a spatial k with temporal xi need the phase
     interval [-psi - 3 theta/2, -psi + 3 theta/2] inside (-pi/2, pi/2).)  In Feynman gauge it converges for
     theta < pi/3.  This is the pencil's threshold again.
 (c) Tetrad-real gauge parameters (xi = e^{-i theta/2} xi'_0 e_0 + spatial) do better but still fail for
     theta >= pi/2 for every alpha: the c(k)^2 phase spread 2 theta, the Weyl^2-type obstruction of ST06.f.
 (d) beta = 1 is degenerate: S_{alpha,1}(k) annihilates k (.) k for every theta, alpha (complex rank 9), hence on
     EVERY real 10-plane Re S has a non-positive direction (rank lemma), at every theta including 0.  The 13 Oct
     failures at (alpha, beta) = (1, 1) are a gauge degeneracy, not a contour effect.  The per-k lift is singular
     there (ker v_1 contains a gauge direction).
 (e) Where both converge (Feynman gauge, theta < pi/3), the per-k plane and the tetrad plane give the same
     Gaussian with respect to the holomorphic volume form: Z = det(B) det(B^T S B)^(-1/2) agrees up to sign.
 (f) The FP reduction needs no delta function (v_beta is complex on the real orbit): the gauge-invariant action
     vanishes on N_k^R, and the holomorphic volume det B of the per-k basis is independent of the lift beta.
"""
import math

import numpy as np

from cc_common import (Recorder, banner, g_path, sqrt_det, cfac, odot, S_sym, S_gram, min_re_eig, fp,
                       per_k_contour, quotient_frame, lift_matrix, sigma_basis, coords, rand_real_k, st_slices)

banner("CC03  item (1): the gauge sector and the degenerate gauge beta = 1")
rec = Recorder("CC03_gauge_sector")
rng = np.random.default_rng(1503)

# ---------------------------------------------------------------- (a) identity on N_k^R
dev = 0.0
for _ in range(300):
    th = rng.uniform(0, math.pi)
    g, sq = g_path(th), sqrt_det(th)
    k = rng.normal(size=4)
    xi = rng.normal(size=4)
    al = rng.uniform(0.2, 3) * np.exp(1j * rng.uniform(-2, 2))
    be = rng.uniform(-1, 2)
    n = odot(k, g @ xi)
    c = cfac(g, k)
    pred = sq / al * (c ** 2 * (xi @ g @ xi) + c * (1 - 2 * be) * (3 - 2 * be) * (k @ xi) ** 2)
    dev = max(dev, abs(S_sym(g, sq, k, n, n, al, be) - pred) / max(1.0, abs(pred)))
rec.add("CC03.a", "on real gauge directions n = k (.) (g xi): S(n,n) = (sqrt(g)/alpha)[c^2 xi.g.xi + c(1-2beta)(3-2beta)"
        "(k.xi)^2] (a quartic symbol: |ghost symbol|^2)", "proved", dev < 1e-10, f"max rel dev {dev:.1e}",
        "1e-10; 300 random points")

# ---------------------------------------------------------------- (b) threshold pi/3 in every covariant gauge


def k_directions(m=400):
    """real momenta covering all c(k)-phases: random, plus purely temporal / spatial and their neighbours."""
    K = list(rng.normal(size=(m, 4)))
    for s in np.linspace(0, 1, 41):
        K.append(np.array([math.cos(s * math.pi / 2), math.sin(s * math.pi / 2), 0.0, 0.0]))
    return [k / np.linalg.norm(k) for k in K]


KD = k_directions()


def gauge_worst(th, al, be, frame_real=False):
    g, sq = g_path(th), sqrt_det(th)
    E = np.diag([np.exp(-0.5j * th), 1, 1, 1]) if frame_real else np.eye(4)
    worst = np.inf
    for k in KD:
        basis = [odot(k, g @ (E @ e)) for e in np.eye(4)]
        worst = min(worst, min_re_eig(S_gram(g, sq, k, basis, al, be)))
    return worst


def threshold(al, be, frame_real=False, lo=0.0, hi=math.pi - 1e-3):
    """largest theta (bisection on [lo, hi]) up to which the gauge Gaussian converges for all sampled k."""
    if gauge_worst(1e-3, al, be, frame_real) <= 0:
        return 0.0
    if gauge_worst(hi, al, be, frame_real) > 0:
        return hi
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if gauge_worst(mid, al, be, frame_real) > 0:
            lo = mid
        else:
            hi = mid
    return lo


th_feyn = threshold(1.0, 0.5)
rows, best = [], 0.0
for (a_, b_) in [(0.5, 0.5), (2.0, 0.5), (1.0, 0.0), (1.0, 0.25), (4.0, 0.75), (0.25, 0.0)]:
    for ph_ in (0.0, -0.5, 0.5):
        al = a_ * np.exp(1j * ph_)
        t_ = threshold(al, b_)
        best = max(best, t_)
        rows.append(f"({a_},{b_},e^{{{ph_}i}}): {t_:.3f}")
# the analytic necessary condition: at theta slightly above pi/3, no alpha phase works, any beta
fail_all = True
for be in (0.0, 0.25, 0.5, 0.75, 1.5, -1.0):
    for psi in np.linspace(-math.pi, math.pi, 73):
        fail_all &= gauge_worst(math.pi / 3 + 0.02, np.exp(1j * psi), be) <= 0
rec.add("CC03.b1", "Feynman-de Donder: the Gaussian over the real diffeomorphism directions converges for all real k iff "
        "theta < pi/3", "proved", abs(th_feyn - math.pi / 3) < 2e-3,
        f"bisection threshold {th_feyn:.4f} vs pi/3 = {math.pi / 3:.4f}", "2e-3 (k sample incl. temporal/spatial)")
rec.add("CC03.b2", "every covariant averaged gauge: the real-orbit Gaussian diverges at theta = pi/3 + 0.02 for every "
        "complex alpha (73 phases) and beta in {0, 1/4, 1/2, 3/4, 3/2, -1}; sampled thresholds never exceed pi/3",
        "proved", fail_all and best <= math.pi / 3 + 2e-3,
        f"no convergent (alpha, beta) above pi/3: {fail_all}; thresholds " + ", ".join(rows), "analytic + scan")

# ---------------------------------------------------------------- (c) tetrad-real gauge parameters: < pi/2
fail_half = True
for be in (0.5, 0.0, 0.75):
    for psi in np.linspace(-math.pi, math.pi, 73):
        fail_half &= gauge_worst(math.pi / 2 + 0.02, np.exp(1j * psi), be, frame_real=True) <= 0
t_fr = max(threshold(np.exp(1j * psi), 0.5, frame_real=True) for psi in np.linspace(-1.5, 0.5, 9))
rec.add("CC03.c", "tetrad-real gauge parameters: the averaged-gauge Gaussian over the gauge orbit still diverges for "
        "theta >= pi/2 for every alpha (c(k)^2 spreads its phase over 2 theta: the Weyl^2-type obstruction); best "
        "threshold over alpha phases in Feynman beta", "proved", fail_half and t_fr <= math.pi / 2 + 2e-3,
        f"diverges at pi/2 + 0.02 for all 73 phases x 3 beta: {fail_half}; best threshold {t_fr:.4f} "
        f"(pi/2 = {math.pi / 2:.4f})", "scan")

# ---------------------------------------------------------------- (d) beta = 1 is degenerate
nullok = True
for _ in range(100):
    th = rng.uniform(0, math.pi)
    g, sq = g_path(th), sqrt_det(th)
    k = rng.normal(size=4)
    al = rng.uniform(0.2, 3) * np.exp(1j * rng.uniform(-2, 2))
    kk = odot(k, k)
    E = []
    for i in range(4):
        for j in range(i, 4):
            m = np.zeros((4, 4), dtype=complex)
            m[i, j] = m[j, i] = 1.0
            E.append(m)
    row = np.array([S_sym(g, sq, k, kk, e, al, 1.0) for e in E])
    nullok &= np.max(np.abs(row)) < 1e-10 * max(1.0, np.max(np.abs(S_gram(g, sq, k, E, al, 1.0))))
stc = st_slices()
th0 = 0.0
tet0 = stc.frame_slice(th0)
worst_tet0 = min(min_re_eig(S_gram(g_path(th0), sqrt_det(th0), k, tet0, 1.0, 1.0)) for k in KD[:200])
# random real 10-planes (graphs over the tetrad slice, the convergent ones for Feynman gauge) at theta = 0
best_rand = -np.inf
for _ in range(300):
    Y = rng.normal(size=(10, 10)) * rng.uniform(0, 0.6)
    planes = [sum(((np.eye(10) + 1j * Y)[b, a]) * tet0[b] for b in range(10)) for a in range(10)]
    k = KD[rng.integers(len(KD))]
    best_rand = max(best_rand, min_re_eig(S_gram(g_path(th0), sqrt_det(th0), k, planes, 1.0, 1.0)))
# singular lift: the map h -> (h|ker k, v_1(h)) has a kernel (ker v_1 contains a gauge direction)
svr = {}
for be in (1.0, 0.5):
    rat = []
    for k in KD[:20]:
        P, gamP, A = quotient_frame(g_path(1.0), k)
        sv = np.linalg.svd(lift_matrix(g_path(1.0), k, P, be), compute_uv=False)
        rat.append(sv[-1] / sv[0])
    svr[be] = (min(rat), max(rat))
lift_singular = svr[1.0][1] < 1e-12 and svr[0.5][0] > 1e-3
rec.add("CC03.d", "beta = 1 is a degenerate gauge: S_{alpha,1}(k) annihilates k (.) k for every theta, alpha, so by the "
        "rank lemma no real 10-plane (local or per-k) has Re S > 0, even at theta = 0; the 13 Oct (1,1) failures "
        "(-1.410 at theta 1, -1.177 at theta 2) are this degeneracy; the per-k lift is singular there", "proved",
        nullok and worst_tet0 <= 1e-9 and best_rand <= 1e-9 and lift_singular,
        f"null vector k(.)k: {nullok}; tetrad at theta = 0 worst Re-eig {worst_tet0:+.2e}; best of 300 random "
        f"planes {best_rand:+.2e}; lift map smallest/largest singular value: beta = 1 up to {svr[1.0][1]:.1e}, "
        f"beta = 1/2 at least {svr[0.5][0]:.1e}", "<= 0 (rank lemma); singular < 1e-12")

# ---------------------------------------------------------------- (e) same Gaussian where both converge


def Z(basis, g, sq, k):
    B = np.array([coords(b) for b in basis]).T                   # 10 x 10: coordinates of the real basis
    M = S_gram(g, sq, k, basis, 1.0, 0.5)
    mu = np.linalg.eigvals(M)
    assert np.all(mu.real > 0)
    # Gaussian over the plane w.r.t. dz^10 with S written in the symmetric-matrix coordinates: the metric of
    # the coordinate chart cancels between the two planes, so only det(B) det(M)^(-1/2) is compared
    return np.linalg.det(B) * np.prod(mu ** -0.5)


ratios = []
for th in (0.2, 0.6, 1.0):
    g, sq = g_path(th), sqrt_det(th)
    tet = stc.frame_slice(th)
    for k in KD[:40]:
        gb, ph, _ = per_k_contour(th, k)
        if min_re_eig(S_gram(g, sq, k, gb + ph, 1.0, 0.5)) <= 0:
            continue
        ratios.append(Z(gb + ph, g, sq, k) / Z(tet, g, sq, k))
ratios = np.array(ratios)
ok_e = len(ratios) > 50 and np.max(np.abs(np.abs(ratios) - 1)) < 1e-8 and np.max(np.abs(ratios.imag)) < 1e-8
rec.add("CC03.e", "Feynman gauge, theta < pi/3: the per-k plane (real gauge orbit) and the ultralocal tetrad plane give "
        "the same Gaussian w.r.t. the holomorphic volume form (ratio +-1): they are two contours for one integral",
        "verified", ok_e, f"{len(ratios)} (theta, k) cases; ratio values {sorted(set(np.round(ratios.real, 6)))}",
        "|ratio| = 1 to 1e-8")

# ---------------------------------------------------------------- (f) FP reduction without a delta function (S1)
# v_beta is complex on the real orbit, so delta(v_beta) is not an ordinary delta function.  None is needed: the
# gauge-invariant action vanishes on N_k^R and has no cross terms with the lifted plane, so the Gaussian over
# Gamma_k = N_k^R (+) lift_beta(C_k) is Vol(orbit) x det B x (physical Gaussian); det B, the holomorphic volume of the
# basis, does not depend on beta (lifts differ by N_k^C-valued column operations).
dev_det, dev_null = 0.0, 0.0
for _ in range(30):
    th = rng.uniform(0, math.pi * 0.999)
    k = rng.normal(size=4)
    g, sq = g_path(th), sqrt_det(th)
    dets = []
    for be in (0.5, 0.0, 0.25, 0.75, 2.0, -1.0):
        gb, ph, _ = per_k_contour(th, k, beta=be)
        dets.append(np.linalg.det(np.array([coords(b) for b in gb + ph]).T))
        for n in gb:
            for h in gb + ph:
                dev_null = max(dev_null, abs(sq * fp(g, k, n, h)))
    dets = np.array(dets)
    dev_det = max(dev_det, float(np.max(np.abs(dets / dets[0] - 1))))
rec.add("CC03.f", "FP reduction without a delta function: the gauge-invariant action -sqrt(g) Q_k vanishes on the real "
        "orbit and pairs it with nothing, and the holomorphic volume det B of the per-k basis is the same for every "
        "lift beta in {1/2, 0, 1/4, 3/4, 2, -1}: the reduced (physical) Gaussian is beta-independent", "proved",
        dev_det < 1e-9 and dev_null < 1e-10, f"max |det B_beta / det B_1/2 - 1| = {dev_det:.1e}; "
        f"max |sqrt(g) Q_k(n, .)| on N_k^R = {dev_null:.1e}", "1e-9 / 1e-10")
rec.finish()
