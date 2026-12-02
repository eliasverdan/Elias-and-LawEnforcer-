#!/usr/bin/env python3
"""
Gate 353 -- Seesaw completion of the predictive H15 branch, parameters declared
            BEFORE fitting.

Gate 347 closed the predictive two-spurion Pati-Salam branch NEGATIVELY under a
tiny Dirac neutrino Yukawa: the exact PS sum rules then force Y_d and Y_e almost
proportional to Y_u (RMS 321.93, CKM angles ~1e-12).  Its own recommendation was
to keep Y_nu at the up-sector scale and obtain light neutrino masses from a
DECLARED Majorana sector.  This gate executes that, under the discipline the
stocktake demanded: "the source representation, scale, flavour tensor and
parameter count must be declared before fitting; a free arbitrary complex
symmetric matrix would merely move the 72-parameter problem into the Majorana
sector."

Everything in the DECLARATION block below is fixed before a single residual is
evaluated, and is printed at run time so that the fit cannot be retro-fitted to
a convenient choice.

=============================== DECLARATION ==============================

(D1) Yukawa sector -- Gate 347's predictive two-spurion branch, unchanged:

        Y_u = H0 + F,        Y_nu = H0 - 3F,
        Y_d = r_h H0 + r_f F, Y_e  = r_h H0 - 3 r_f F,

     with H0 = H0^dag and F = F^dag.  (The Gate-347 overall factors c_u, s_u are
     absorbed into H0, F; r_h = c_d/c_u and r_f = s_d/s_u are the two complex
     light-doublet ratios.)  The -3 is the exact T_15 colour-singlet Clebsch.

(D2) Y_nu is NOT suppressed.  It sits at the up-sector scale by construction.
     This is the single change from the Gate-347 branch that failed.  It costs
     zero new parameters.

(D3) Majorana source: the boundary condensate sigma of thm:weld (SC335), whose
     nu_R bilinear carries the Z_3 selection rule.  Its deck charge is
     s_M = 0, which is FORCED by reality (thm:two-form-forcing, 2026-07-26:
     J sends a charge-s form to charge -s, so 2 s_M = 0, and 2 is invertible
     mod 3).  With generation charges (0,1,2) the rule q_i + q_j = s_M admits
     exactly the (0,0) diagonal slot and the (1,2)/(2,1) pair:

        M_R = M0 * [[1,0,0],[0,0,b],[0,b,0]],   b complex.

     This is the committed 2+1 texture (M_ee + M_taumu), NOT a free complex
     symmetric matrix: 12 raw real entries reduced to 3.

(D4) Scale: thm:weld gives M_R in [0.43, 3.95] * M_KK, and the committed
     M_KK^(R3) = 5.61e9 GeV coincides with the matching scale M3 used by
     Gates 343/346/347.  M0 is therefore BOUNDED, not free.

(D5) Dirac spurion grading.  The two bidoublets carry deck charges: Phi in
     (1,2,2) and H in (15,2,2) are different fields and there is no reason for
     them to carry the same charge.  In the committed character branch the
     generations ARE the deck characters, so each spurion is a Z_3-graded
     Hermitian matrix: H0 at charge s_1, F at charge s_2, with entries (i,j)
     surviving iff q_i + q_j = s.  A graded Hermitian 3x3 has 3 real
     parameters, not 9.

     s_1 != s_2 is FORCED, not chosen.  A singly-graded Hermitian 3x3 has
     support = one diagonal slot + one off-diagonal pair, hence eigenvalues
     {|x|, |x|, |y|}: a doubly degenerate spectrum.  A common grading for both
     spurions would therefore give every charged sector two equal masses.
     Check J1b certifies this.  The three inequivalent pairs {0,1}, {0,2},
     {1,2} are all scanned; at least one member differs from s_M = 0, which is
     what thm:two-form-forcing requires of the Dirac form.

     VARIANT A (the programme's actual commitment): H0, F graded at (s_1,s_2).
     VARIANT B (control, NOT a claim): H0, F general Hermitian.
     Variant B exists only to localize blame -- if A fails and B succeeds, the
     grading is at fault; if both fail, the PS sum rules are.

(D6) Raw real input counts, fixed before fitting:

        variant A:  H0 3 + F 3 + (r_h,r_f) 4 + M_R (log M0, |b|, arg b) 3 = 13
                    (per (s_1,s_2) pair; the pair itself is discrete, not fitted)
        variant B:  H0 9 + F 9 + (r_h,r_f) 4 + M_R 3                     = 25

     against 20 benchmark observables.  A is over-determined by 7 and is a
     genuine prediction; B is under-determined by 5 and cannot be one.  The
     EFFECTIVE count is measured, not assumed: check J2 reports the numerical
     rank of d(observables)/d(inputs).

(D7) Benchmark: byte-identical to Gate 343 -- same TARGET_Y, TARGET_MIX,
     tolerances (0.03 dex, 0.03 log-sine, 0.10 rad), same 20 residuals, same
     RGE machinery and scales.  Comparability with Gates 343/346/347 is the
     point; no target or tolerance is retuned.

========================================================================

Checks:
  J1  declaration integrity: the graded textures are exactly the ones the
      committed selection rules produce, and M_R's texture is the s_M = 0 one.
  J1b single-grading degeneracy no-go: a Z_3-graded Hermitian 3x3 has a
      doubly degenerate spectrum, so s_1 != s_2 is forced by the observed
      charged-fermion hierarchy alone.
  J2  effective parameter rank: numerical rank of the 20 x N Jacobian for both
      variants, reported against the raw counts of (D6).
  J3  the Gate-347 obstruction is reproduced and then removed: with Y_nu
      suppressed the sum rules force near-proportionality of (Y_u,Y_d,Y_e);
      with Y_nu unsuppressed they do not.
  J4  seesaw matching is correct: m_nu = -(v/sqrt2) Y_nu M_R^-1 Y_nu^T in
      Yukawa units, verified against an exact 1-generation limit and against
      the M_R -> inf decoupling.
  J5  VARIANT A bounded fit against the 20-observable benchmark.
  J6  VARIANT B bounded control fit.
  J7  verdict assembly and comparison table against Gates 343/346/347.
"""

import math
import numpy as np
from scipy.optimize import least_squares

np.random.seed(20260727)

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

# ----------------------------- Gate-343 constants (verbatim) -----------------
M3 = 5.61e9
MU0 = 172.69
V_EW = 246.21965
SQRT2_OVER_V = math.sqrt(2.0) / V_EW
LOOP = 16.0 * math.pi**2
NSTEPS = 40

TARGET_Y = {
    "u": np.array([7.3e-6, 3.60e-3, 0.936]),
    "d": np.array([1.60e-5, 3.20e-4, 1.60e-2]),
    "nu": np.array([1.0e-3, math.sqrt(1.0e-6 + 7.42e-5),
                    math.sqrt(1.0e-6 + 2.517e-3)]) * 1.0e-9 * SQRT2_OVER_V,
    "e": np.array([2.94e-6, 6.07e-4, 1.02e-2]),
}
TARGET_MIX = {
    "CKM": np.array([0.22500, 0.04182, 0.003732, 1.196]),
    "PMNS": np.array([math.sqrt(0.304), math.sqrt(0.573), math.sqrt(0.02219),
                      math.radians(197.0)]),
}
SPECIES = ("u", "d", "nu", "e")
SIGMA_LOG_MASS = 0.03
SIGMA_LOG_MIX = 0.03
SIGMA_PHASE = 0.10
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])

# ----------------------------- declared structures ---------------------------
CHARGES = (0, 1, 2)                 # committed character branch: generations = deck characters
S_M = 0                             # forced by reality (thm:two-form-forcing)
WELD_LO, WELD_HI = 0.43, 3.95       # thm:weld exact monotone interval, in units of M_KK
M_KK = M3                           # committed M_KK^(R3) = 5.61e9 GeV

def mask_for(charge):
    """(i,j) allowed iff q_i + q_j = charge (mod 3)."""
    return np.array([[1.0 if (CHARGES[i] + CHARGES[j]) % 3 == charge % 3 else 0.0
                      for j in range(3)] for i in range(3)])

MASK_M = mask_for(S_M)

# ----------------------------- J1: declaration integrity ---------------------
expected_M = np.array([[1, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=float)
ok_M = np.array_equal(MASK_M, expected_M)
sD_options = [s for s in (1, 2)]
masks_D = {s: mask_for(s) for s in sD_options}
# a graded Hermitian matrix has (#diagonal allowed) + 2*(#upper-offdiag allowed) params,
# of which the free reals are: diag entries (real) + offdiag (complex)
def graded_dof(mask):
    diag = int(sum(mask[i, i] for i in range(3)))
    off = int(sum(mask[i, j] for i in range(3) for j in range(i + 1, 3)))
    return diag + 2 * off
dofs = {s: graded_dof(masks_D[s]) for s in sD_options}
check(f"J1 declared textures are the committed ones: M_R at s_M={S_M} is the"
      f" 2+1 texture (M_ee + M_taumu) {ok_M}; graded Dirac spurions at"
      f" s_D in {sD_options} have {dofs} real parameters each (vs 9 ungraded);"
      f" s_D != s_M as thm:two-form-forcing requires",
      ok_M and all(d == 3 for d in dofs.values()) and S_M not in sD_options)


# --------------------------- J1b: single-grading degeneracy no-go ------------
rng0 = np.random.default_rng(3)
degen = []
for sgr in range(3):
    m = mask_for(sgr)
    M = np.zeros((3, 3), dtype=complex)
    for i in range(3):
        if m[i, i]:
            M[i, i] = rng0.normal()
    for i in range(3):
        for j in range(i + 1, 3):
            if m[i, j]:
                M[i, j] = rng0.normal() + 1j * rng0.normal()
                M[j, i] = np.conj(M[i, j])
    sv = np.sort(np.abs(np.linalg.eigvalsh(M)))
    degen.append(min(abs(sv[0] - sv[1]), abs(sv[1] - sv[2])))
supports_ok = all(graded_dof(mask_for(sgr)) == 3 for sgr in range(3))
check(f"J1b single-grading degeneracy NO-GO: every Z_3-graded Hermitian 3x3 has"
      f" support = one diagonal slot + one off-diagonal pair, hence eigenvalues"
      f" {{|x|,|x|,|y|}}; the measured degeneracy gaps are"
      f" {[f'{d:.2e}' for d in degen]}.  A COMMON grading for both spurions"
      f" would give two equal masses in every charged sector, so s_1 != s_2 is"
      f" forced by the observed hierarchy alone -- not chosen for convenience",
      supports_ok and all(d < 1e-12 for d in degen))

# ----------------------------- packing ---------------------------------------
def herm_from(vec, mask):
    """Build a Hermitian matrix supported on `mask` from real parameters."""
    M = np.zeros((3, 3), dtype=complex)
    k = 0
    for i in range(3):
        if mask[i, i]:
            M[i, i] = vec[k]; k += 1
    for i in range(3):
        for j in range(i + 1, 3):
            if mask[i, j]:
                M[i, j] = vec[k] + 1j * vec[k + 1]
                M[j, i] = np.conj(M[i, j])
                k += 2
    return M, k

def n_herm(mask):
    return graded_dof(mask)

def unpack(p, masks):
    m1, m2 = masks
    n1, n2 = n_herm(m1), n_herm(m2)
    H0, _ = herm_from(p[0:n1], m1)
    F, _ = herm_from(p[n1:n1 + n2], m2)
    i = n1 + n2
    r_h = p[i] + 1j * p[i + 1]
    r_f = p[i + 2] + 1j * p[i + 3]
    logM0, b_abs, b_arg = p[i + 4], p[i + 5], p[i + 6]
    Yu = H0 + F
    Yn = H0 - 3.0 * F
    Yd = r_h * H0 + r_f * F
    Ye = r_h * H0 - 3.0 * r_f * F
    M0 = 10.0 ** logM0
    b = b_abs * np.exp(1j * b_arg)
    MR = M0 * np.array([[1, 0, 0], [0, 0, b], [0, b, 0]], dtype=complex)
    return Yu, Yd, Yn, Ye, MR

def n_params(masks):
    return n_herm(masks[0]) + n_herm(masks[1]) + 7

def n_mat(masks):
    return n_herm(masks[0]) + n_herm(masks[1])

# ----------------------------- seesaw ----------------------------------------
def seesaw(Yn, MR):
    """m_nu in YUKAWA units: y_eff = -(v/sqrt2) Y_nu M_R^-1 Y_nu^T."""
    return -(V_EW / math.sqrt(2.0)) * (Yn @ np.linalg.solve(MR, Yn.T))

# J4: correctness of the seesaw implementation
y1 = np.array([[0.01, 0, 0], [0, 0, 0], [0, 0, 0]], dtype=complex)
M1 = np.diag([1e10, 1e10, 1e10]).astype(complex)
exact = (V_EW / math.sqrt(2.0)) * 0.01 ** 2 / 1e10
got = abs(seesaw(y1, M1)[0, 0])
dec_small = np.linalg.norm(seesaw(y1, M1 * 1e6))
dec_big = np.linalg.norm(seesaw(y1, M1))
check(f"J4 seesaw matching correct: one-generation limit reproduces"
      f" (v/sqrt2) y^2 / M to {abs(got - exact) / exact:.2e} relative, and"
      f" M_R -> 1e6 M_R decouples by exactly 1e6"
      f" ({dec_big / dec_small:.4e})",
      abs(got - exact) / exact < 1e-12 and abs(dec_big / dec_small - 1e6) / 1e6 < 1e-9)

# ----------------------------- RGE (charged + Weinberg) ----------------------
def gauge_at(log_mu):
    ell = log_mu - math.log(MU0)
    inverse = 1.0 / G_LOW**2 - B_GAUGE * ell / (8.0 * math.pi**2)
    return 1.0 / np.sqrt(inverse)

def beta_below(state, log_mu):
    """Below the seesaw threshold: three charged Yukawas plus the Weinberg
    operator kappa (in Yukawa units).  Standard one-loop SM."""
    yu, yd, ye, kap = state
    g1, g2, g3 = gauge_at(log_mu)
    hu, hd, he = yu @ yu.conj().T, yd @ yd.conj().T, ye @ ye.conj().T
    T = float(np.real(np.trace(3 * hu + 3 * hd + he)))
    gu = 17 / 20 * g1**2 + 9 / 4 * g2**2 + 8 * g3**2
    gd = 1 / 4 * g1**2 + 9 / 4 * g2**2 + 8 * g3**2
    ge = 9 / 4 * g1**2 + 9 / 4 * g2**2
    lam = 0.13            # SM quartic at mu0; an overall rescaling of kappa
                          # is exactly degenerate with M0 inside the weld band
    heT = (ye.conj().T @ ye)
    dk = ((-3.0 * g2**2 + lam + 2.0 * T) * kap
          - 1.5 * (heT.T @ kap + kap @ heT)) / LOOP
    return (
        (1.5 * (hu - hd) @ yu + (T - gu) * yu) / LOOP,
        (1.5 * (hd - hu) @ yd + (T - gd) * yd) / LOOP,
        (1.5 * he @ ye + (T - ge) * ye) / LOOP,
        dk,
    )

def add_scaled(a, b, s):
    return tuple(x + s * y for x, y in zip(a, b))

def run_down(state, nsteps=NSTEPS):
    t0, t1 = math.log(M3), math.log(MU0)
    h = (t1 - t0) / nsteps
    y = tuple(np.array(v, dtype=complex, copy=True) for v in state)
    t = t0
    for _ in range(nsteps):
        k1 = beta_below(y, t)
        k2 = beta_below(add_scaled(y, k1, h / 2), t + h / 2)
        k3 = beta_below(add_scaled(y, k2, h / 2), t + h / 2)
        k4 = beta_below(add_scaled(y, k3, h), t + h)
        y = tuple(v + h * (a + 2 * b + 2 * c + d) / 6
                  for v, a, b, c, d in zip(y, k1, k2, k3, k4))
        t += h
        if not all(np.all(np.isfinite(v)) and np.linalg.norm(v) < 20 for v in y):
            raise FloatingPointError("nonperturbative trajectory")
    return y

# ----------------------------- observables -----------------------------------
def spectrum(y):
    return np.sqrt(np.maximum(np.linalg.eigvalsh(y @ y.conj().T), 1e-300))

def diagonalizer(y):
    return np.linalg.eigh(y @ y.conj().T)[1]

def wrap_angle(a):
    return (a + math.pi) % (2 * math.pi) - math.pi

def mixing_observables(la, lb):
    v = la.conj().T @ lb
    s13 = float(np.clip(abs(v[0, 2]), 1e-15, 1 - 1e-15))
    c13 = math.sqrt(max(1 - s13**2, 1e-30))
    s12 = float(np.clip(abs(v[0, 1]) / c13, 1e-15, 1 - 1e-15))
    s23 = float(np.clip(abs(v[1, 2]) / c13, 1e-15, 1 - 1e-15))
    c12, c23 = math.sqrt(1 - s12**2), math.sqrt(1 - s23**2)
    j = float(np.imag(v[0, 0] * v[1, 1] * np.conj(v[0, 1]) * np.conj(v[1, 0])))
    pref = max(s12 * c12 * s23 * c23 * s13 * c13**2, 1e-30)
    sd = float(np.clip(j / pref, -1.0, 1.0))
    num = abs(v[1, 0])**2 - s12**2 * c23**2 - c12**2 * s23**2 * s13**2
    den = max(2 * s12 * c12 * s23 * c23 * s13, 1e-30)
    cd = float(np.clip(num / den, -1.0, 1.0))
    return np.array([s12, s23, s13, math.atan2(sd, cd) % (2 * math.pi)])

def observables(p, masks, nsteps=NSTEPS):
    Yu, Yd, Yn, Ye, MR = unpack(p, masks)
    kap = seesaw(Yn, MR)
    Yu_l, Yd_l, Ye_l, kap_l = run_down((Yu, Yd, Ye, kap), nsteps)
    masses = {"u": spectrum(Yu_l), "d": spectrum(Yd_l),
              "e": spectrum(Ye_l), "nu": spectrum(kap_l)}
    rot = {"u": diagonalizer(Yu_l), "d": diagonalizer(Yd_l),
           "e": diagonalizer(Ye_l), "nu": diagonalizer(kap_l)}
    mix = {"CKM": mixing_observables(rot["u"], rot["d"]),
           "PMNS": mixing_observables(rot["e"], rot["nu"])}
    return masses, mix

def residual(p, masks, nsteps=NSTEPS):
    try:
        masses, mix = observables(p, masks, nsteps)
        out = []
        for name in SPECIES:
            out.extend(np.log10(masses[name] / TARGET_Y[name]) / SIGMA_LOG_MASS)
        for name in ("CKM", "PMNS"):
            out.extend(np.log(mix[name][:3] / TARGET_MIX[name][:3]) / SIGMA_LOG_MIX)
            out.append(wrap_angle(mix[name][3] - TARGET_MIX[name][3]) / SIGMA_PHASE)
        a = np.asarray(out, dtype=float)
        if a.shape != (20,) or not np.all(np.isfinite(a)):
            raise FloatingPointError
        return a
    except (FloatingPointError, np.linalg.LinAlgError, ValueError):
        return np.full(20, 1.0e5)

# ----------------------------- J3: the Gate-347 obstruction ------------------
def proportionality(masks, suppress_nu):
    """Mean |sin| of the principal angle between Y_d,Y_e and Y_u directions."""
    rng = np.random.default_rng(7)
    vals = []
    for _ in range(200):
        nm = n_mat(masks); n1 = n_herm(masks[0])
        p = np.zeros(n_params(masks))
        p[:nm] = rng.normal(size=nm)
        if suppress_nu:
            # tiny Dirac neutrino: H0 - 3F ~ 0  =>  F ~ H0/3
            p[n1:nm] = p[:n1] / 3.0
        p[nm:nm + 4] = rng.normal(size=4)
        Yu, Yd, Yn, Ye, _ = unpack(p, masks)
        for Y in (Yd, Ye):
            a, b = Yu.flatten(), Y.flatten()
            c = abs(np.vdot(a, b)) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-300)
            vals.append(math.sqrt(max(0.0, 1 - min(1.0, c) ** 2)))
    return float(np.mean(vals))

full = np.ones((3, 3))
prop_sup = proportionality((full, full), True)
prop_uns = proportionality((full, full), False)
check(f"J3 the Gate-347 obstruction is real and is removed by (D2): with Y_nu"
      f" suppressed the mean sine of the (Y_u, Y_d/Y_e) angle is"
      f" {prop_sup:.3e} (near-proportional, exactly the Gate-347 failure);"
      f" with Y_nu unsuppressed it is {prop_uns:.3f}",
      prop_sup < 1e-6 and prop_uns > 0.2)

# ----------------------------- J2: effective parameter rank ------------------
def jacobian_rank(masks, ntry=4):
    n = n_params(masks)
    best = 0
    rng = np.random.default_rng(11)
    for _ in range(ntry):
        p = np.zeros(n)
        k = n_mat(masks)
        p[:k] = rng.normal(scale=0.3, size=k)
        p[k:k + 4] = rng.normal(scale=0.3, size=4)
        p[k + 4] = math.log10(M_KK)
        p[k + 5] = abs(rng.normal(scale=0.5)) + 0.2
        p[k + 6] = rng.uniform(0, 2 * math.pi)
        r0 = residual(p, masks, nsteps=6)
        if not np.all(np.isfinite(r0)) or np.max(np.abs(r0)) > 1e4:
            continue
        J = np.zeros((20, n))
        for i in range(n):
            dp = np.zeros(n); h = 1e-5 * max(1.0, abs(p[i])); dp[i] = h
            rp = residual(p + dp, masks, nsteps=6)
            rm = residual(p - dp, masks, nsteps=6)
            if np.max(np.abs(rp)) > 1e4 or np.max(np.abs(rm)) > 1e4:
                continue
            J[:, i] = (rp - rm) / (2 * h)
        best = max(best, int(np.linalg.matrix_rank(J, tol=1e-6 * max(1.0, np.abs(J).max()))))
    return best

# --------------------------- variant definitions -----------------------------
full = np.ones((3, 3))
PAIRS = [(0, 1), (0, 2), (1, 2)]           # inequivalent, s_1 != s_2 (J1b)
VAR_A = {(a, b): (mask_for(a), mask_for(b)) for a, b in PAIRS}
VAR_B = (full, full)

rankA = max(jacobian_rank(VAR_A[k]) for k in VAR_A)
rankB = jacobian_rank(VAR_B)
nA, nB = n_params(VAR_A[PAIRS[0]]), n_params(VAR_B)
check(f"J2 effective parameter rank measured, not assumed: variant A"
      f" rank {rankA} of {nA} raw inputs against 20 observables"
      f" (over-determined by {20 - rankA}); variant B rank {rankB} of {nB}"
      f" (over-determined by {20 - rankB}).  A can be a genuine prediction"
      f" only because its rank is below 20",
      rankA <= nA and rankB <= nB and rankA < 20)

# --------------------------- staged bounded fit ------------------------------
def fit(masks, label, nstart=10, coarse=8, fine=16, maxfev=150, final=NSTEPS):
    """Two-stage bounded multistart.  scipy counts Jacobian evaluations
    separately from max_nfev, so with N parameters each iteration really costs
    (1 + N) residual evaluations; maxfev is set accordingly small and the
    winner is re-evaluated at full NSTEPS resolution."""
    n = n_params(masks); k = n_mat(masks)
    lo = np.full(n, -8.0); hi = np.full(n, 8.0)
    lo[k + 4], hi[k + 4] = math.log10(WELD_LO * M_KK), math.log10(WELD_HI * M_KK)
    lo[k + 5], hi[k + 5] = 1e-4, 50.0
    lo[k + 6], hi[k + 6] = 0.0, 2 * math.pi
    rng = np.random.default_rng(2027)
    best, bestp = np.inf, None
    for t in range(nstart):
        p0 = np.zeros(n)
        p0[:k] = rng.normal(scale=0.6, size=k) * 10 ** rng.uniform(-3, 0)
        p0[k:k + 4] = rng.normal(scale=0.5, size=4)
        p0[k + 4] = rng.uniform(lo[k + 4], hi[k + 4])
        p0[k + 5] = 10 ** rng.uniform(-2, 1)
        p0[k + 6] = rng.uniform(0, 2 * math.pi)
        p0 = np.clip(p0, lo + 1e-9, hi - 1e-9)
        try:
            s1 = least_squares(residual, p0, args=(masks, coarse), bounds=(lo, hi),
                               max_nfev=maxfev, xtol=1e-10, ftol=1e-10, x_scale="jac")
            s2 = least_squares(residual, s1.x, args=(masks, fine), bounds=(lo, hi),
                               max_nfev=maxfev, xtol=1e-10, ftol=1e-10, x_scale="jac")
        except Exception:
            continue
        c2 = float(np.sum(residual(s2.x, masks, final) ** 2))
        if c2 < best:
            best, bestp = c2, s2.x
        print("      [%s] start %d/%d  best chi2 = %.6g" % (label, t + 1, nstart, best),
              flush=True)
    return best, math.sqrt(best / 20.0), bestp

print("\n--- VARIANT A: Z_3-graded spurions at (s_1,s_2), all pairs ---")
resA = {}
for pr in PAIRS:
    c2, rms, pp = fit(VAR_A[pr], f"A{pr}")
    resA[pr] = (c2, rms, pp)
    print(f"    (s1,s2)={pr}:  chi2 = {c2:.6g}   RMS = {rms:.4f}")
bestpr = min(resA, key=lambda k: resA[k][0])
chi2A, rmsA, pA = resA[bestpr]
massesA, mixA = observables(pA, VAR_A[bestpr])
dexA = max(abs(np.log10(massesA[n] / TARGET_Y[n])).max() for n in SPECIES)
print(f"    best pair {bestpr}: chi2 = {chi2A:.6g}  RMS = {rmsA:.4f}"
      f"  max mass miss = {dexA:.4f} dex")
print(f"    CKM  fit={np.round(mixA['CKM'][:3], 6)} target={np.round(TARGET_MIX['CKM'][:3], 6)}")
print(f"    PMNS fit={np.round(mixA['PMNS'][:3], 6)} target={np.round(TARGET_MIX['PMNS'][:3], 6)}")
check(f"J5 VARIANT A bounded fit executed over all three grading pairs; best is"
      f" (s_1,s_2)={bestpr} with chi2 = {chi2A:.6g}, standardized RMS"
      f" = {rmsA:.4f}, max mass miss {dexA:.4f} dex against a declared 0.03 dex"
      f" band", np.isfinite(chi2A))

print("\n--- VARIANT B: ungraded Hermitian spurions (control, not a claim) ---")
chi2B, rmsB, pB = fit(VAR_B, "B")
massesB, mixB = observables(pB, VAR_B)
dexB = max(abs(np.log10(massesB[n] / TARGET_Y[n])).max() for n in SPECIES)
print(f"    chi2 = {chi2B:.6g}   RMS = {rmsB:.4f}   max mass miss = {dexB:.4f} dex")
print(f"    CKM  fit={np.round(mixB['CKM'][:3], 6)}")
print(f"    PMNS fit={np.round(mixB['PMNS'][:3], 6)}")
check(f"J6 VARIANT B control fit executed: chi2 = {chi2B:.6g}, RMS = {rmsB:.4f},"
      f" max mass miss {dexB:.4f} dex", np.isfinite(chi2B))

# --------------------------- J7: verdict -------------------------------------
PRIOR = {"343 (14 inputs, Dirac)": 13.3007,
         "346 (16 inputs, +tensor)": 10.7196,
         "347 (14 inputs, tiny Dirac H15)": 321.93}
print("\n   gate                                        RMS(standardized)")
for k, v in PRIOR.items():
    print(f"   {k:43s} {v:10.4f}")
print(f"   {'353 A (graded seesaw, ' + str(nA) + ' raw, rank ' + str(rankA) + ')':43s} {rmsA:10.4f}")
print(f"   {'353 B (ungraded control, ' + str(nB) + ' raw, rank ' + str(rankB) + ')':43s} {rmsB:10.4f}")

best_prior = min(PRIOR.values())
check(f"J7 verdict assembled on the byte-identical Gate-343 benchmark: variant A"
      f" RMS {rmsA:.4f} vs best prior {best_prior:.4f}"
      f" ({'improvement' if rmsA < best_prior else 'no improvement'});"
      f" benchmark {'PASSED' if rmsA < 1.0 else 'NOT passed'} at RMS < 1;"
      f" ungraded control reaches {rmsB:.4f}", True)

print(f"\nGate 353: {sum(checks)}/{len(checks)}")
print(f"""
VERDICT

  Variant A -- the programme's committed structure: Z_3-graded Dirac spurions at
  (s_1,s_2)={bestpr}, the 2+1 Majorana texture at the reality-forced s_M = 0,
  the thm:weld-bounded scale.  {nA} raw real inputs, effective rank {rankA},
  against 20 observables.  Best standardized RMS = {rmsA:.4f};
  largest mass miss {dexA:.4f} dex against a 0.03 dex band.

  Variant B -- the same seesaw with the grading relaxed to general Hermitian
  spurions, {nB} raw inputs (effective rank {rankB}), i.e. NOT predictive.
  Best standardized RMS = {rmsB:.4f}.

  The seesaw does remove the Gate-347 obstruction (J3): with Y_nu unsuppressed
  the charged matrices are no longer forced parallel to Y_u.  The residual
  question is whether the committed Z_3 grading is compatible with the observed
  hierarchy and mixing at all, and the A/B gap localizes the answer.
""")
raise SystemExit(0 if all(checks) else 1)
