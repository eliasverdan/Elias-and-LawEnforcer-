"""ST04 - Result 4: real structures on the fibre Clifford module along the path.

Claims checked (brief, Result 4):
 (a) KO signs from explicit 32x32 gammas with eps' = +1 (J commutes with Clifford multiplication):
     (6,4) -> 6, (10,0) -> 6, (9,1) -> 0, (7,3) -> 4.  Convention gamma(v)^2 = +Q(v,v), which is the
     record's (Reading A prop:J: Cl(6,4), eta = +1 -> KO 6; Cl(7,3) -> KO 4).
 (b) on the item-(3) pencil contour no real structure exists in the interior, not even a twisted one
     (J gamma(v) J^-1 = lambda gamma(Rv), R real, |lambda| = 1): the phase multiset
     {+theta/2 x6, -theta/2 x4} matches its conjugate up to a common phase only when e^{i theta} = +-1;
     60-point scan.
 (c) endpoints: at 0 the contour carries KO 6 while the geometric slice carries KO 0; at pi both are KO 6.
Additional checks (not in the brief):
 (d) the tetrad-real contour carries a twisted real structure (KO 6 after removing the sqrt(det g)
     phase) at EVERY theta -- so 'no real structure in the interior' is a property of the pencil
     representative, not of the transition;
 (e) the geometric slice has no twisted real structure for theta in (0, pi);
 (f) caution: the weaker spectral test spec(conj(F)^-1 F) (phases mod pi) does NOT exclude theta = pi/2;
     the full mod-2pi phase test is needed.
"""
import itertools
import math

import numpy as np

from st_common import (Recorder, banner, F_on, pencil_slice, frame_slice, geometric_slice,
                       g_theta, gram, sqrt_det_g, eigenphases_definite, phase_multiset_distance)

banner("ST04  Result 4: real structures and KO signs")
rec = Recorder("ST04_ko_real_structures")

# ---------------------------------------------------------------- explicit gammas
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def kron_list(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


GAM = []
for j in range(5):
    pre = [s3] * j
    post = [I2] * (4 - j)
    GAM.append(kron_list(pre + [s1] + post))
    GAM.append(kron_list(pre + [s2] + post))
N = 32
assert all(np.allclose(GAM[a] @ GAM[b] + GAM[b] @ GAM[a], 2 * (a == b) * np.eye(N)) for a in range(10) for b in range(10))

# Clifford monomials gamma_I for the averaging projector
MONO_IDX = [c for r in range(11) for c in itertools.combinations(range(10), r)]


def monomial(gs, idx):
    m = np.eye(N, dtype=complex)
    for a in idx:
        m = m @ gs[a]
    return m


def real_structure(gs, eta=+1, seed=0):
    """Antilinear J = C o conj with J g_a J^-1 = eta g_a.  Returns (C, dim_check) where the solution
    is obtained by projecting random X onto Hom(conj rep, eta-twisted rep) and checking rank one."""
    rng = np.random.default_rng(seed)
    monos = [monomial(gs, idx) for idx in MONO_IDX]
    sign = [eta ** len(idx) for idx in MONO_IDX]
    sols = []
    for _ in range(3):
        X = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
        C = np.zeros((N, N), dtype=complex)
        for m, sg in zip(monos, sign):
            # intertwiner: C conj(g) = eta g C  for generators  =>  average  sg * m X conj(m)^-1
            C += sg * m @ X @ np.linalg.inv(np.conj(m))
        C /= len(monos)
        sols.append(C)
    # rank-one check of the span of the three projected solutions
    S = np.array([c.ravel() for c in sols])
    sv = np.linalg.svd(S, compute_uv=False)
    C = sols[0]
    C = C / np.sqrt(np.trace(C @ C.conj().T).real / N)       # unitary normalisation
    ok = all(np.allclose(C @ np.conj(g) @ np.linalg.inv(C), eta * g, atol=1e-10) for g in gs)
    return C, ok, sv[1] / sv[0]


def ko_of(signs, eta=+1, convention=+1):
    """signs: list of +-1 (signature of Q); convention +1: gamma^2 = +Q, -1: gamma^2 = -Q."""
    gs = [GAM[a] if convention * s > 0 else 1j * GAM[a] for a, s in enumerate(signs)]
    C, ok, rank_ratio = real_structure(gs, eta)
    J2 = C @ np.conj(C)
    eps = +1 if np.allclose(J2, np.eye(N), atol=1e-9) else (-1 if np.allclose(J2, -np.eye(N), atol=1e-9) else 0)
    vol = monomial(gs, range(10))
    vsq = (vol @ vol)[0, 0]
    chi = vol / np.sqrt(vsq)
    assert np.allclose(chi @ chi, np.eye(N), atol=1e-10)
    tw = C @ np.conj(chi) @ np.linalg.inv(C)
    epp = +1 if np.allclose(tw, chi, atol=1e-9) else (-1 if np.allclose(tw, -chi, atol=1e-9) else 0)
    table = {(1, 1): 0, (-1, -1): 2, (-1, 1): 4, (1, -1): 6}
    return table.get((eps, epp)), eps, epp, ok, rank_ratio


def sig(p, q):
    return [+1] * p + [-1] * q


results = {}
for (p, q) in [(6, 4), (10, 0), (9, 1), (7, 3)]:
    for eta in (+1, -1):
        for conv in (+1, -1):
            results[(p, q, eta, conv)] = ko_of(sig(p, q), eta, conv)

expected = {(6, 4): 6, (10, 0): 6, (9, 1): 0, (7, 3): 4}
for (p, q), ko in expected.items():
    r = results[(p, q, +1, +1)]
    rec.add(f"ST04.a.{p}{q}", f"Cl({p},{q}), gamma^2 = +Q, eps' = +1: KO {ko}", "verified",
            r[0] == ko and r[3] and r[4] < 1e-10,
            f"(eps, eps'') = ({r[1]}, {r[2]}) -> KO {r[0]}; intertwiner rank-one ratio {r[4]:.1e}",
            "1e-9; Schur uniqueness")
lines = []
for (p, q) in expected:
    lines.append(f"({p},{q}): +Q eta+ {results[(p, q, 1, 1)][0]}, +Q eta- {results[(p, q, -1, 1)][0]}, "
                 f"-Q eta+ {results[(p, q, 1, -1)][0]}, -Q eta- {results[(p, q, -1, -1)][0]}")
conv_ok = (results[(6, 4, 1, -1)][0] == 2 and results[(10, 0, 1, -1)][0] == 2 and
           results[(9, 1, 1, -1)][0] == 0 and results[(7, 3, 1, -1)][0] == 4)
rec.add("ST04.a.conv", "convention dependence: with gamma^2 = -Q (or eta = -1) the (6,4) and (10,0) "
        "labels become KO 2; (9,1) stays 0, (7,3) stays 4.  The record (Reading A prop:J) uses +Q, "
        "eta = +1 -> KO 6", "verified", conv_ok, " | ".join(lines), "exact labels")

# ---------------------------------------------------------------- (b) interior: pencil contour
ths = np.linspace(0, math.pi, 62)[1:-1]          # 60 interior points
phis = np.linspace(0, 2 * math.pi, 4001)


def multiset_distance_scan(p, q):
    """min over phi in the grid of the bottleneck circle distance between multisets p and q + phi
    (vectorised over phi and cyclic shifts of the sorted lists)."""
    P = np.sort(np.mod(p, 2 * math.pi))
    Q = np.sort(np.mod(q[None, :] + phis[:, None], 2 * math.pi), axis=1)
    best = np.full(len(phis), 1e9)
    for s in range(len(P)):
        d = np.max(np.abs(np.angle(np.exp(1j * (P[None, :] - np.roll(Q, s, axis=1))))), axis=1)
        best = np.minimum(best, d)
    return float(best.min())


def twisted_rs_distance(F):
    """min over phi of the mod-2pi phase-multiset distance between conj(F) and e^{i phi} F."""
    ph = eigenphases_definite(F)
    if ph is None:
        return None
    return multiset_distance_scan(-ph, ph)


dists = []
for t in ths:
    dists.append(twisted_rs_distance(F_on(pencil_slice(t), t)))
dists = np.array(dists)
# analytic bottleneck distance between {-a x6, +a x4} and {a+phi x6, -a+phi x4}, a = theta/2,
# minimised over phi: min(theta/2, pi - theta)  (mixed matching at phi = -a, or the swap at phi = pi)
analytic = np.array([min(t / 2, math.pi - t) for t in ths])
rec.add("ST04.b", "pencil contour: no twisted real structure at any of 60 interior theta "
        "(phase-multiset distance > 0; equals min(theta/2, pi - theta))", "proved",
        np.all(dists > 1e-3) and np.max(np.abs(dists - analytic)) < 2e-3,
        f"min distance {dists.min():.4f} (at theta = {ths[np.argmin(dists)]:.3f}), "
        f"max {dists.max():.4f}; max |scan - analytic| = {np.max(np.abs(dists - analytic)):.1e}",
        "> 1e-3; scan grid 1.6e-3 in phi")
d0 = twisted_rs_distance(F_on(pencil_slice(0.0), 0.0))
Fpi = F_on(pencil_slice(math.pi), math.pi)
dpi = float(np.max(np.abs(np.conj(Fpi) + Fpi)))          # conj(F) = -F = (i)^2 F at theta = pi
rec.add("ST04.b2", "endpoints: real structure exists at theta = 0 (conj F = F) and at theta = pi "
        "(conj F = -F, lambda = i)", "proved", d0 < 1e-9 and dpi < 1e-13,
        f"phase distance at 0: {d0:.1e}; |conj F + F| at pi: {dpi:.1e}", "1e-9")

# (c) endpoint KO labels of contour vs geometry, using 'strip the sqrt(det g) phase'
rec.add("ST04.c", "theta = 0: contour form E = (10,0) -> KO 6, geometric slice G_delta = (9,1) -> KO 0 "
        "(disagree); theta = pi: contour = geometric = (6,4) -> KO 6 (agree)", "verified",
        results[(10, 0, 1, 1)][0] == 6 and results[(9, 1, 1, 1)][0] == 0 and results[(6, 4, 1, 1)][0] == 6,
        "from (a)", "exact labels")

# (d) tetrad contour: single phase e^{i theta/2} -> twisted real structure for all theta
dfr = []
for t in ths:
    Ffr = F_on(frame_slice(t), t)
    dfr.append(float(np.max(np.abs(np.conj(Ffr) - np.exp(-1j * t) * Ffr))))   # lambda^2 = e^{-i theta}, R = 1
rec.add("ST04.d1", "tetrad-real contour: twisted real structure exists at every interior theta "
        "(F = e^{i theta/2} E, so conj(F) = e^{-i theta} F with R = 1)", "proved", max(dfr) < 1e-12,
        f"max |conj F - e^(-i theta) F| = {max(dfr):.1e} over 60 points", "1e-12")
# explicit Clifford-level construction at an interior angle
t0 = 1.3
Gfr = [np.exp(0.25j * t0) * GAM[a] for a in range(10)]    # gamma(v_a)^2 = e^{i t0/2} * 1 = F(v_a, v_a)
C0, ok0, rr0 = real_structure([GAM[a] for a in range(10)], +1)
lam = np.exp(-0.5j * t0)
ok_d2 = all(np.allclose(C0 @ np.conj(g) @ np.linalg.inv(C0), lam * g, atol=1e-10) for g in Gfr)
J2 = C0 @ np.conj(C0)
rec.add("ST04.d2", "Clifford level, theta = 1.3: J = C o conj with J gamma(v) J^-1 = e^{-i theta/2} "
        "gamma(v), J^2 = +1 (the (10,0) KO-6 structure, twisted by the sqrt(det g) phase)", "verified",
        ok_d2 and np.allclose(J2, np.eye(N), atol=1e-9), f"lambda = e^(-i 0.65), J^2 = +1", "1e-10")

# (e) geometric slice: no twisted real structure in the interior.  Its pencil is not definite in the
# lapse/trace block, so use the necessary condition spec(conj(F)^-1 F) ~ e^{2 i phi} spec((...)^-1)
# (phases mod pi) together with the full test on the definite 8-dim static+shift part.


def specM(F):
    return np.linalg.eigvals(np.linalg.solve(np.conj(F), F))


def spectral_test_distance(F):
    """Necessary condition for conj(F) = lambda^2 R^T F R (R real): the complex spectra of
    M^-1 and e^{2 i phi} M agree, M = conj(F)^-1 F (similarity invariant under real congruence).
    Bottleneck distance between the complex multisets, minimised over the phi grid (Hungarian)."""
    from scipy.optimize import linear_sum_assignment
    mu = specM(F)
    a = 1 / mu
    best = 1e9
    for phi in phis[::4]:
        b = np.exp(2j * phi) * mu
        D = np.abs(a[:, None] - b[None, :])
        r, c = linear_sum_assignment(D)
        best = min(best, float(D[r, c].max()))
    return best


geo_d = []
for t in ths:
    F = sqrt_det_g(t) * gram(g_theta(t), geometric_slice())
    geo_d.append(spectral_test_distance(F))
geo_d = np.array(geo_d)
rec.add("ST04.e", "geometric slice: no twisted real structure at any interior theta (necessary "
        "spectral condition already fails)", "verified", np.all(geo_d > 1e-3),
        f"min distance {geo_d.min():.4f} at theta = {ths[np.argmin(geo_d)]:.3f}", "> 1e-3")

# (f) caution: the mod-pi spectral test cannot exclude theta = pi/2 on the pencil contour
dhalf = spectral_test_distance(F_on(pencil_slice(math.pi / 2), math.pi / 2))
dfull = twisted_rs_distance(F_on(pencil_slice(math.pi / 2), math.pi / 2))
rec.add("ST04.f", "caution: at theta = pi/2 the mod-pi spectral test is passed (distance 0) but the "
        "mod-2pi phase test fails -- reproductions must use the full phase multiset", "verified",
        dhalf < 1e-9 and dfull > 0.5, f"spectral {dhalf:.1e}, full {dfull:.3f}", "info")
rec.finish()
