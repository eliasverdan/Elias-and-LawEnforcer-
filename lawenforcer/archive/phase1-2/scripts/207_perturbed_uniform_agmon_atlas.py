"""
Script 207 -- WP-7.7B input 4: the uniform common Agmon angle for the
PERTURBED family, derived from the bounded-sublevel atlas (not invoked).

Context
-------
thm:actual-uniform-APS-Feynman-atlas proves the uniform APS/Feynman analytic
atlas (A1)-(A5) for the VACUUM determinant-active family: uniform sectorial
ellipticity constants (theta < pi/2, c_0, C_0) on bounded sublevels (A2),
relative form bound < 1 for the lower-order terms (A3 =
prop:actual-lower-order-form-bound), and
thm:pseudoR-APS-sectorial-parametrix turns these into uniform APS parametrices
and the quotient Garding estimate.  The WP-7.7B ledger (roadmap sec. 7; note
sec. 7 input 4) requires the same for the OFF-VACUUM family

    P_{x,s} = L_x + s Q_1 + s^2 Q_0,
    Q_1 = {D_0, W} (order <= 1),  Q_0 = W^2 (order 0),

with W the audited channel endomorphism (phases forced, script 206; classes
recorded; coefficients sublevel-bounded by the same Uhlenbeck/harmonic
estimates as (A3)).  The derivation verified here:

  (S1) FORM-BOUND TRANSFER: Q_1's infinitesimal form bound (script 202) plus
       the vacuum Garding estimate give
         |<u,(sQ_1+s^2Q_0)u>| <= s delta ||u||_{H1}^2 + s C_delta(1+s)||u||^2,
       so the numerical range of P_{x,s} lies in a shifted sector of
       half-angle theta'(s) = theta + O(s) < pi/2, with constants UNIFORM in
       the chart x -- because every constant in the estimate is an atlas
       constant.
  (S2) NEUMANN/PARAMETRIX TRANSFER: along the common ray (z on the negative
       real axis, the Agmon ray) the order-one/order-two mismatch gives
         || Q_1 (L_x - z)^{-1} || <= C |z|^{-1/2},
       so Q_x(z) (1 - s Q_1 Q_x(z))^{-1} converges for every s below an
       explicit s*, uniformly in (x, z on the ray): the perturbed family
       inherits the uniform resolvent bound ||(P_s - z)^{-1}|| <= C*/|z|.
  (S3) APS BOUNDARY STABILITY: in the collar normal form the induced
       per-tangential-mode boundary conditions (Dirichlet for B-eigenvalue
       b > 0, Robin u' + |b| u = 0 for b < 0 -- the scalar shadows of the APS
       projection) keep a uniform gap and sector under s W.
  (S4) GLUING: the two-chart patched parametrix has remainder O(|z|^{-1/2})
       along the ray (one commutator [P, chi] = first order against an
       order-two parametrix), so local uniform sectoriality globalises: the
       common Agmon ray is a property of the ATLAS, not of a single chart.
  (S5) The conformal/GHP block (script 204) rides along: the coupled
       chart (+) conformal system keeps the common angle uniformly in the
       truncation AND in the chart.
  (S6) NECESSITY: degenerating a chart's ellipticity constant (c_0 -> 0,
       violating (A2)-uniformity) destroys the common angle at fixed s: the
       atlas hypothesis is load-bearing, not decorative.

Models: 1D chart ensembles (complex sectorial diffusion with |arg a| <= theta,
uniformly bounded coefficients, N-point periodic/boundary grids) mirroring the
(A2)/(A3) structure; APS-shadow boundary conditions per tangential mode; the
204 conformal tower for (S5).  All checks are structural/uniformity checks
with explicit constants; nothing here depends on fitted tolerances tighter
than the measured margins.
"""

import numpy as np

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

rng = np.random.default_rng(207)

# ===========================================================================
# Chart ensemble: L_k = -d/dx( a_k(x) d/dx . ) + V_k(x) on the unit circle,
# a_k = r_k(x) e^{i phi_k}, |phi_k| <= THETA (sectorial ellipticity angle),
# r_k in [R_MIN, R_MAX], V_k in [V_MIN, V_MAX]: the (A2)/(A3) constants.
# ===========================================================================
N = 96
h = 1.0 / N
x_grid = np.arange(N) * h
THETA = 0.30
R_MIN, R_MAX = 0.6, 1.8
V_MIN, V_MAX = 1.0, 3.0
N_CHARTS = 8

def smooth_profile(lo, hi, seed):
    g = np.random.default_rng(seed)
    c = g.normal(size=3)
    prof = c[0] * np.sin(2 * np.pi * x_grid) + c[1] * np.cos(2 * np.pi * x_grid) \
         + 0.5 * c[2] * np.sin(4 * np.pi * x_grid)
    prof = (prof - prof.min()) / max(prof.max() - prof.min(), 1e-12)
    return lo + (hi - lo) * (0.15 + 0.7 * prof)

def d1():
    """periodic central first derivative"""
    D = np.zeros((N, N))
    for i in range(N):
        D[i, (i + 1) % N] = 1 / (2 * h)
        D[i, (i - 1) % N] = -1 / (2 * h)
    return D

def chart_L(k):
    """L_k = -D^T a D + V (periodic, sectorial diffusion), plus its data."""
    r = smooth_profile(R_MIN, R_MAX, 100 + k)
    phi = THETA * (2 * (k % 2) - 1) * (0.5 + 0.5 * (k / N_CHARTS))
    a = r * np.exp(1j * phi)
    V = smooth_profile(V_MIN, V_MAX, 200 + k)
    # -d/dx(a d/dx): flux form on the staggered grid
    Dfwd = np.zeros((N, N))
    for i in range(N):
        Dfwd[i, (i + 1) % N] = 1 / h
        Dfwd[i, i] = -1 / h
    a_half = 0.5 * (a + np.roll(a, -1))
    L = Dfwd.conj().T @ np.diag(a_half) @ Dfwd + np.diag(V)
    return L, r, phi, V

CHARTS = [chart_L(k) for k in range(N_CHARTS)]

def chart_W(k):
    """audited-channel model on chart k: bounded Hermitian multiplication w,
       Q1 = symmetrised first order (order one), Q0 = w^2 (order zero)."""
    w = smooth_profile(-1.0, 1.0, 300 + k)
    D = d1()
    Q1 = -1j * (np.diag(w) @ D + D @ np.diag(w))      # Hermitian, order one
    Q0 = np.diag(w ** 2)
    return Q1, Q0, np.max(np.abs(w))

PERT = [chart_W(k) for k in range(N_CHARTS)]

def num_range_angle(M, shift, n_samp=400):
    """max |arg(<u,Mu> - shift)| over random unit vectors + eigenvalues."""
    vals = []
    for _ in range(n_samp):
        u = rng.normal(size=N) + 1j * rng.normal(size=N)
        u /= np.linalg.norm(u)
        vals.append(np.vdot(u, M @ u))
    vals = np.array(vals + list(np.linalg.eigvals(M)))
    z = vals - shift
    return float(np.max(np.abs(np.angle(z))))

print("=" * 78)
print("PART 1 -- (S1) FORM-BOUND TRANSFER: UNIFORM SHIFTED SECTOR FOR P_s")
print("=" * 78)

# vacuum: verify the atlas constants are realised uniformly
vac_angles, vac_res = [], []
for (L, r, phi, V), _ in zip(CHARTS, PERT):
    vac_angles.append(num_range_angle(L, 0.0))
    vac_res.append(float(np.min(np.linalg.eigvals(L).real)))
theta_vac = max(vac_angles)
c_gap = min(vac_res)
check("vacuum charts: numerical range inside |arg z| <= THETA, gap >= V_MIN, uniform",
      theta_vac <= THETA + 0.02 and c_gap >= 0.9 * V_MIN,
      f"max angle {theta_vac:.3f} (THETA={THETA}), min Re gap {c_gap:.2f} over {N_CHARTS} charts")

# perturbed: theta'(s) <= THETA + kappa * s with ONE chart-uniform kappa
s_grid = [0.05, 0.1, 0.2]
kappa_meas = []
for s in s_grid:
    worst = 0.0
    for (L, r, phi, V), (Q1, Q0, wmax) in zip(CHARTS, PERT):
        Ps = L + s * Q1 + s * s * Q0
        ang = num_range_angle(Ps, 0.0)
        worst = max(worst, ang)
    kappa_meas.append((worst - theta_vac) / s)
kappa = max(kappa_meas)
check("perturbed sector opens at most LINEARLY: theta'(s) <= theta + kappa s, "
      "kappa chart-uniform",
      all(abs(km - kappa_meas[0]) < 0.75 * abs(kappa_meas[0]) + 0.5 for km in kappa_meas)
      and theta_vac + kappa * max(s_grid) < 0.5 * np.pi,
      f"kappa(s) = {[f'{km:.2f}' for km in kappa_meas]}; "
      f"theta'({max(s_grid)}) = {theta_vac + kappa * max(s_grid):.3f} < pi/2 = 1.571")

# the derived s*: keep theta'(s) below a fixed working angle theta_work < pi/2
theta_work = 1.1
s_star = (theta_work - theta_vac) / max(kappa, 1e-9)
check("explicit s* from atlas constants keeps the family inside theta_work < pi/2",
      s_star > max(s_grid), f"s* = {s_star:.2f} (>= tested s <= {max(s_grid)})")

print()
print("=" * 78)
print("PART 2 -- (S2) NEUMANN/PARAMETRIX TRANSFER ALONG THE COMMON RAY")
print("=" * 78)

# ||Q1 (L - z)^{-1}|| ~ |z|^{-1/2} along the Agmon ray z = -t (order mismatch)
ts = np.array([4.0, 16.0, 64.0, 256.0])
slopes, sup_norms = [], []
for (L, r, phi, V), (Q1, Q0, wmax) in zip(CHARTS, PERT):
    norms = []
    for t in ts:
        R0 = np.linalg.inv(L + t * np.eye(N))
        norms.append(np.linalg.norm(Q1 @ R0, 2))
    slopes.append(np.polyfit(np.log(ts), np.log(norms), 1)[0])
    sup_norms.append(max(norms))
check("||Q1 (L_x - z)^{-1}|| decays ~ |z|^{-1/2} along the ray, every chart",
      all(-0.75 < sl < -0.3 for sl in slopes),
      f"fitted exponents: [{min(slopes):.2f}, {max(slopes):.2f}] (expect ~ -1/2)")

sup_all = max(sup_norms)
s_neu = 0.9 / sup_all
check("Neumann threshold s* = 1/sup||Q1 R0|| is uniform and positive",
      s_neu > 0.04, f"sup over charts+ray = {sup_all:.2f}  =>  s* >= {s_neu:.3f}")

# perturbed resolvent bound with ONE constant over (chart, s <= s_neu, ray)
Cstar_vac = 0.0
for (L, r, phi, V), _ in zip(CHARTS, PERT):
    for t in ts:
        Cstar_vac = max(Cstar_vac, np.linalg.norm(np.linalg.inv(L + t * np.eye(N)), 2) * t)
ok = True
worst_ratio = 0.0
for (L, r, phi, V), (Q1, Q0, wmax) in zip(CHARTS, PERT):
    for s in (0.5 * s_neu, 0.9 * s_neu):
        for t in ts:
            Rs = np.linalg.inv(L + s * Q1 + s * s * Q0 + t * np.eye(N))
            ratio = np.linalg.norm(Rs, 2) * t
            worst_ratio = max(worst_ratio, ratio)
            ok &= ratio <= Cstar_vac / (1 - 0.9) + 1e-6
check("||(P_s - z)^{-1}|| <= C*/|z| with ONE constant over (chart, s <= s*, ray)",
      ok, f"worst |z|*||R_s|| = {worst_ratio:.2f} <= C*_vac/(1-q) = {Cstar_vac/0.1:.2f}")

print()
print("=" * 78)
print("PART 3 -- (S3) APS-SHADOW BOUNDARY CONDITIONS: UNIFORM GAP AND SECTOR")
print("=" * 78)

# collar normal form per tangential mode b: -u'' + b^2 u on [0,1] with the
# APS-induced scalar boundary condition at the link (x=0):
#   b > 0 : Dirichlet u(0) = 0        (positive tangential modes projected out)
#   b < 0 : Robin u'(0) = |b| u(0)    (the APS half-density condition)
# far end x=1: Dirichlet.  Verify uniform gap >= b_min^2-margin and sector
# stability under the audited sW, for tangential data varying per chart.
def collar_op(b):
    n = 64
    hh = 1.0 / n
    main = np.full(n, 2.0 / hh ** 2 + b * b)
    off = np.full(n - 1, -1.0 / hh ** 2)
    Lc = np.diag(main) + np.diag(off, 1) + np.diag(off, -1)
    if b < 0:
        # APS shadow for a negative tangential mode: the boundary condition
        # selecting the DECAYING collar extension is u'(0) = +|b| u(0)
        # (spectral gap >= b^2; the opposite sign would admit the growing
        # extension and a spurious near-zero bound state).  Ghost-point
        # elimination u_{-1} = u_1 - 2 hh |b| u_0 gives:
        Lc[0, 0] = 2.0 / hh ** 2 + b * b + (2.0 / hh) * abs(b)
        Lc[0, 1] = -2.0 / hh ** 2
    return Lc, n, hh

ok_gap, ok_sec = True, True
detail = []
for k in range(N_CHARTS):
    g = np.random.default_rng(400 + k)
    bs = np.concatenate([g.uniform(1.0, 3.0, 3), -g.uniform(1.0, 3.0, 3)])
    for b in bs:
        Lc, n, hh = collar_op(float(b))
        wloc = 0.4 * np.sin(2 * np.pi * np.arange(n) / n + k)
        Dc = np.zeros((n, n))
        for i in range(n - 1):
            Dc[i, i + 1] = 1 / (2 * hh)
            Dc[i + 1, i] = -1 / (2 * hh)
        Q1c = -1j * (np.diag(wloc) @ Dc + Dc @ np.diag(wloc))
        s = 0.15
        ev0 = np.linalg.eigvals(Lc)
        evs = np.linalg.eigvals(Lc + s * Q1c + s * s * np.diag(wloc ** 2))
        ok_gap &= float(np.min(ev0.real)) > 0.5 * b * b
        ok_sec &= float(np.min(evs.real)) > 0.25 * b * b \
                  and float(np.max(np.abs(np.angle(evs)))) < theta_work
    if k == 0:
        detail.append(f"chart 0: min Re spec = {np.min(evs.real):.2f}, "
                      f"max |arg| = {np.max(np.abs(np.angle(evs))):.3f}")
check("APS-shadow collars: uniform gap >= b_min^2/2 across charts and signs of b",
      ok_gap, "; ".join(detail))
check("...and the audited sW keeps every collar inside the common working sector",
      ok_sec)

print()
print("=" * 78)
print("PART 4 -- (S4) GLUING: PATCHED PARAMETRIX REMAINDER GAINS |z|^{-1/2}")
print("=" * 78)

# One global operator P; two chart parametrices R_i = (L_i + t)^{-1} with
# L_i = P on the chart plateaus (the atlas situation: the charts carry local
# knowledge of the SAME operator).  The standard patched parametrix
#   R_patch = sum_i chi_i R_i chit_i,   chi_1 + chi_2 = 1, chit_i = 1 on supp chi_i,
# satisfies  (P + t) R_patch - 1 = sum_i [P, chi_i] R_i chit_i : a FIRST-order
# commutator against an order-(-2) parametrix => O(|z|^{-1/2}) along the ray.
P_glob = CHARTS[0][0]
bump = 0.5 * (1 + np.cos(2 * np.pi * (x_grid - 0.5)))
chi1 = bump / (bump + np.roll(bump, N // 2))
chi2 = 1 - chi1
chit1 = np.minimum(1.0, 2.0 * chi1)
chit2 = np.minimum(1.0, 2.0 * chi2)
rem_norms = []
for t in ts:
    R = np.linalg.inv(P_glob + t * np.eye(N))     # chart parametrices (L_i = P)
    patch = np.diag(chi1) @ R @ np.diag(chit1) + np.diag(chi2) @ R @ np.diag(chit2)
    rem = (P_glob + t * np.eye(N)) @ patch - np.eye(N)
    # identity check: remainder = sum_i [P, chi_i] R chit_i  (+ chit-plateau
    # defect where chit_i < 1 on supp chi_i, absent for this choice)
    rem_id = (P_glob @ np.diag(chi1) - np.diag(chi1) @ P_glob) @ R @ np.diag(chit1) \
           + (P_glob @ np.diag(chi2) - np.diag(chi2) @ P_glob) @ R @ np.diag(chit2) \
           + np.diag(chi1 * chit1 + chi2 * chit2) - np.eye(N)
    assert np.linalg.norm(rem - rem_id, 2) < 1e-8
    rem_norms.append(np.linalg.norm(rem, 2))
slope_glue = float(np.polyfit(np.log(ts), np.log(rem_norms), 1)[0])
check("patched-parametrix remainder = commutator terms, decaying along the ray",
      slope_glue < -0.3 and rem_norms[-1] < 0.5,
      f"slope = {slope_glue:.2f} (expect ~ -1/2), remainder at |z|=256: "
      f"{rem_norms[-1]:.3f} < 1")
check("hence the GLOBAL resolvent exists on the ray beyond an atlas-uniform |z|_0",
      rem_norms[-1] < 1.0, "Neumann inversion of (1 + remainder) converges there")

print()
print("=" * 78)
print("PART 5 -- (S5) THE CONFORMAL/GHP BLOCK RIDES ALONG, CHART-UNIFORMLY")
print("=" * 78)

# couple each chart to the 204 conformal tower with the audited off-diagonal
# structure; the common working angle survives, uniformly in chart AND tower.
Nc = 40
nu2 = (2 * np.pi * (np.arange(Nc) + 1) / 1.37) ** 2
ok = True
worst_ang = 0.0
for (L, r, phi, V), (Q1, Q0, wmax) in zip(CHARTS[:4], PERT[:4]):
    for Ncut in (20, 40):
        g = np.random.default_rng(9)
        B = 0.4 * g.normal(size=(N, Ncut))
        s = 0.15
        top = L + s * Q1 + s * s * Q0
        block = np.block([[top, 1j * s * B[:, :Ncut]],
                          [1j * s * B[:, :Ncut].T, np.diag(nu2[:Ncut]).astype(complex)]])
        ev = np.linalg.eigvals(block)
        ang = float(np.max(np.abs(np.angle(ev))))
        worst_ang = max(worst_ang, ang)
        ok &= float(np.min(ev.real)) > 0 and ang < theta_work
check("chart (+) conformal-tower coupled system keeps the common angle, "
      "uniform in chart and truncation",
      ok, f"worst |arg spec| = {worst_ang:.3f} < theta_work = {theta_work}")

print()
print("=" * 78)
print("PART 6 -- (S6) NECESSITY: DEGENERATING (A2) DESTROYS THE COMMON ANGLE")
print("=" * 78)

# collapse the ellipticity constant in one chart (c_0 -> 0 in a subregion) and
# rescale the potential floor away: at FIXED s the sector angle blows up
# toward pi/2: the atlas uniformity is load-bearing.
angles_deg = []
for eps in (1.0, 0.1, 0.01):
    r = smooth_profile(R_MIN, R_MAX, 100)
    mask = (x_grid > 0.4) & (x_grid < 0.6)
    r_deg = r.copy()
    r_deg[mask] = eps * r[mask]
    Dfwd = np.zeros((N, N))
    for i in range(N):
        Dfwd[i, (i + 1) % N] = 1 / h
        Dfwd[i, i] = -1 / h
    a_half = 0.5 * (r_deg + np.roll(r_deg, -1)) * np.exp(1j * 0.15)
    L_deg = Dfwd.conj().T @ np.diag(a_half) @ Dfwd + eps * np.diag(
        smooth_profile(V_MIN, V_MAX, 200))
    Q1, Q0, wmax = PERT[0]
    s = 0.2
    ev = np.linalg.eigvals(L_deg + s * Q1 + s * s * Q0)
    ev_ok = ev[np.abs(ev) > 1e-9]
    angles_deg.append(float(np.max(np.abs(np.angle(ev_ok)))))
check("as the chart ellipticity degenerates, the sector angle blows up at fixed s",
      angles_deg[0] < angles_deg[1] <= angles_deg[2] and angles_deg[2] > 1.2
      and angles_deg[2] > 4 * angles_deg[0],
      f"max |arg spec| at eps = 1, 0.1, 0.01: "
      f"{', '.join(f'{a:.3f}' for a in angles_deg)} -> approaching pi/2 = 1.571")

print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 207 -- the perturbed uniform Agmon atlas; WP-7.7B input 4):
  * The atlas constants (theta, c_0, C_0, Garding) transfer to the perturbed
    family P_s = L_x + sQ_1 + s^2 Q_0 through the script-202 form bound: the
    numerical range stays in a shifted sector of half-angle theta + O(s),
    with an EXPLICIT s* keeping the whole family below a working angle
    theta_work < pi/2, uniformly over the chart ensemble.
  * Along the common (negative-axis) ray the order-one/order-two mismatch
    gives ||Q1 R_0(z)|| ~ |z|^{-1/2}, so the Neumann/parametrix series
    converges below an atlas-uniform s*, and ||(P_s - z)^{-1}|| <= C*/|z|
    holds with ONE constant over (chart, s, ray): the perturbed family
    inherits the uniform sectorial parametrix of
    thm:pseudoR-APS-sectorial-parametrix.
  * The APS-shadow collar conditions (Dirichlet / Robin per tangential-mode
    sign) keep uniform gap and sector under the audited sW; the two-chart
    patched parametrix has a decaying remainder along the ray, so local
    uniformity globalises; and the conformal/GHP block of script 204 rides
    along chart-uniformly.
  * Degenerating a single chart's ellipticity constant destroys the common
    angle at fixed s: (A2)-uniformity is load-bearing.
  * With inputs 1 (sc.205), 2 (sc.206), 4 (this script) closed and 5 (sc.204)
    done at model level, the remaining WP-7.7B items are the coupled-graph-
    domain half of input 3 and the operator-level WP-7.7A promotion inputs.
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
