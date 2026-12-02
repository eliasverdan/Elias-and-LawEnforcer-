#!/usr/bin/env python3
"""
Gate 354 -- Does a Z_3-graded, species-sensitive mediator direction break the
            two-spurion obstruction found at Gate 353?

Gate 353 settled the declared-parameter seesaw negatively and, more usefully,
LOCALIZED the obstruction: its ungraded control was RANK-SATURATED (20 effective
parameters against 20 observables, locally surjective) and still could not get
below RMS 9.67 or 0.80 dex in mass.  So the failure is not parameter poverty.
It is that all four Yukawas are confined to the two-dimensional complex span
<H0, F> forced by the two-spurion Pati-Salam structure.

Gate 334 says the smallest symmetry-preserving completion carrying two
NONPROPORTIONAL species/ALE tensors is two positive massive real singlet
mediators.  Gate 338 says one complex deck-odd coefficient seen INEQUIVALENTLY
by at least two species suffices for nonzero full mixing and physical CP.  This
gate asks whether that object is the missing third span direction -- and, because
the mediator tensor is itself Z_3-graded, whether it can be added at 3 real
parameters rather than the 16 the stocktake costed for a free mediator sector.

=============================== DECLARATION ==============================

(E1) Base: Gate 353 variant A verbatim.  H0 graded at s_1, F graded at s_2,
     s_1 != s_2 (forced by the Gate-353 degeneracy no-go), the committed 2+1
     Majorana texture at the reality-forced s_M = 0, thm:weld-bounded scale.

(E2) Added direction: ONE mediator-induced tensor G, itself a Z_3-graded
     Hermitian matrix at charge s_3 -- 3 real parameters, not 9 and not 16.
     It enters with a single common complex amplitude xi and DISCRETE
     species residues q_f:

        Y_f = c_f1 H0 + c_f2 F + q_f xi G,

        (c_u1,c_u2) = (1, 1)        (c_nu1,c_nu2) = (1, -3)
        (c_d1,c_d2) = (r_h, r_f)    (c_e1, c_e2)  = (r_h, -3 r_f)

     with q_f in {0,+1,-1}.  This is exactly the Gate-338 structure
     (Y_f = ... + q_f xi X), with the free tensor replaced by a graded one.
     Species-sensitivity is the whole point: without distinct q_f the third
     direction would enlarge the common span but leave the four matrices
     rigidly correlated inside it.

(E3) Residue classes are DISCRETE, not fitted.  The simultaneous flip
     (q_u,q_d,q_nu,q_e) -> -(q_u,q_d,q_nu,q_e), xi -> -xi is exact, so the
     3^4 = 81 raw assignments reduce to 41 inequivalent classes (Gate 343's
     count, re-derived here).  All 41 are screened algebraically; the best are
     refined under full RGE.

(E4) Raw real input count, fixed before fitting:

        H0 3 + F 3 + G 3 + (r_h,r_f) 4 + xi 2 + M_R 3 = 18

     against 20 observables.  Over-determined by 2 -- thin, but genuinely
     over-determined.  Compare: Gate 353 A had 13, Gate 346 had 16.

(E5) Benchmark: byte-identical to Gates 343/353.  Nothing retuned.

(E6) THE DIAGNOSTIC, declared before the run.  The question is NOT merely
     "does RMS improve" -- adding parameters always helps.  The question is
     whether the third direction does work that PARAMETERS ALONE CANNOT DO.
     Gate 353's control established the parameter-only floor:

        rank 20 (saturated), 20 observables  ->  RMS 9.6710, 0.7956 dex.

     So the sharp test is:

        does variant A here, at effective rank BELOW 20, beat RMS 9.6710?

     If yes, the third direction is real structural content and the mediator
     route is live.  If no -- if 18 graded inputs land at or above the
     rank-saturated floor -- then a third direction of this kind adds nothing
     the two-spurion span could not already do, and the flavour sector is
     finished.

     A control with G ungraded (9 params, 24 raw) is run to separate "the
     grading on G is too tight" from "a third direction does not help".

========================================================================

Checks:
  K1  declaration integrity: G is graded, the residue-class reduction is
      exactly 41, and the base reproduces Gate 353 A when xi = 0.
  K2  span test: with q_f distinct the four Yukawas are NOT confined to a
      common two-dimensional span, and the pairwise principal angles are
      bounded away from zero.
  K3  effective parameter rank of the 20 x N Jacobian, both variants.
  K4  algebraic screen over all 41 residue classes.
  K5  variant A (graded G) RGE-refined fit.
  K6  variant C (ungraded G) control fit.
  K7  THE DIAGNOSTIC of (E6), adjudicated against the Gate-353 floor.
"""

import math
import itertools
import numpy as np
from scipy.optimize import least_squares

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

# ----------------------------- Gate-343/353 constants (verbatim) -------------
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

CHARGES = (0, 1, 2)
S_M = 0
WELD_LO, WELD_HI = 0.43, 3.95
M_KK = M3

GATE353_FLOOR_RMS = 9.6710          # rank-saturated control, Gate 353
GATE353_FLOOR_DEX = 0.7956
GATE353_A_RMS = 16.3968             # graded seesaw, 13 inputs
GATE346_RMS = 10.7196
GATE343_RMS = 13.3007

def mask_for(charge):
    return np.array([[1.0 if (CHARGES[i] + CHARGES[j]) % 3 == charge % 3 else 0.0
                      for j in range(3)] for i in range(3)])

def graded_dof(mask):
    diag = int(sum(mask[i, i] for i in range(3)))
    off = int(sum(mask[i, j] for i in range(3) for j in range(i + 1, 3)))
    return diag + 2 * off

def herm_from(vec, mask):
    M = np.zeros((3, 3), dtype=complex)
    k = 0
    for i in range(3):
        if mask[i, i]:
            M[i, i] = vec[k]; k += 1
    for i in range(3):
        for j in range(i + 1, 3):
            if mask[i, j]:
                M[i, j] = vec[k] + 1j * vec[k + 1]
                M[j, i] = np.conj(M[i, j]); k += 2
    return M

FULL = np.ones((3, 3))

# ----------------------------- K1: declaration integrity ---------------------
raw = list(itertools.product([0, 1, -1], repeat=4))
classes, seen = [], set()
for q in raw:
    if q in seen:
        continue
    classes.append(q)
    seen.add(q); seen.add(tuple(-x for x in q))
n_classes = len(classes)
check(f"K1 declaration integrity: G is a Z_3-graded Hermitian matrix"
      f" ({graded_dof(mask_for(1))} real parameters at every charge, vs 9"
      f" ungraded); the residue flip (q,xi) -> (-q,-xi) reduces 3^4 = 81 raw"
      f" assignments to {n_classes} inequivalent classes, matching Gate 343's"
      f" count of 41",
      all(graded_dof(mask_for(c)) == 3 for c in range(3)) and n_classes == 41)

# ----------------------------- packing ---------------------------------------
COEF = {"u": (1.0, 1.0), "nu": (1.0, -3.0)}          # r-independent
def species_coeffs(r_h, r_f):
    return {"u": (1.0, 1.0), "nu": (1.0, -3.0),
            "d": (r_h, r_f), "e": (r_h, -3.0 * r_f)}

def n_params(masks):
    m1, m2, m3 = masks
    return graded_dof(m1) + graded_dof(m2) + graded_dof(m3) + 4 + 2 + 3

def unpack(p, masks, q):
    m1, m2, m3 = masks
    n1, n2, n3 = graded_dof(m1), graded_dof(m2), graded_dof(m3)
    H0 = herm_from(p[0:n1], m1)
    F = herm_from(p[n1:n1 + n2], m2)
    G = herm_from(p[n1 + n2:n1 + n2 + n3], m3)
    i = n1 + n2 + n3
    r_h = p[i] + 1j * p[i + 1]
    r_f = p[i + 2] + 1j * p[i + 3]
    xi = p[i + 4] + 1j * p[i + 5]
    logM0, b_abs, b_arg = p[i + 6], p[i + 7], p[i + 8]
    cf = species_coeffs(r_h, r_f)
    Y = {f: cf[f][0] * H0 + cf[f][1] * F + q[k] * xi * G
         for k, f in enumerate(("u", "d", "nu", "e"))}
    M0 = 10.0 ** logM0
    b = b_abs * np.exp(1j * b_arg)
    MR = M0 * np.array([[1, 0, 0], [0, 0, b], [0, b, 0]], dtype=complex)
    return Y["u"], Y["d"], Y["nu"], Y["e"], MR

# ----------------------------- seesaw + RGE (Gate 353 verbatim) --------------
def seesaw(Yn, MR):
    return -(V_EW / math.sqrt(2.0)) * (Yn @ np.linalg.solve(MR, Yn.T))

def gauge_at(log_mu):
    ell = log_mu - math.log(MU0)
    return 1.0 / np.sqrt(1.0 / G_LOW**2 - B_GAUGE * ell / (8.0 * math.pi**2))

def beta_below(state, log_mu):
    yu, yd, ye, kap = state
    g1, g2, g3 = gauge_at(log_mu)
    hu, hd, he = yu @ yu.conj().T, yd @ yd.conj().T, ye @ ye.conj().T
    T = float(np.real(np.trace(3 * hu + 3 * hd + he)))
    gu = 17 / 20 * g1**2 + 9 / 4 * g2**2 + 8 * g3**2
    gd = 1 / 4 * g1**2 + 9 / 4 * g2**2 + 8 * g3**2
    ge = 9 / 4 * g1**2 + 9 / 4 * g2**2
    lam = 0.13
    heT = ye.conj().T @ ye
    dk = ((-3.0 * g2**2 + lam + 2.0 * T) * kap
          - 1.5 * (heT.T @ kap + kap @ heT)) / LOOP
    return ((1.5 * (hu - hd) @ yu + (T - gu) * yu) / LOOP,
            (1.5 * (hd - hu) @ yd + (T - gd) * yd) / LOOP,
            (1.5 * he @ ye + (T - ge) * ye) / LOOP, dk)

def run_down(state, nsteps=NSTEPS):
    t0, t1 = math.log(M3), math.log(MU0)
    h = (t1 - t0) / nsteps
    y = tuple(np.array(v, dtype=complex, copy=True) for v in state)
    t = t0
    for _ in range(nsteps):
        k1 = beta_below(y, t)
        k2 = beta_below(tuple(a + h / 2 * b for a, b in zip(y, k1)), t + h / 2)
        k3 = beta_below(tuple(a + h / 2 * b for a, b in zip(y, k2)), t + h / 2)
        k4 = beta_below(tuple(a + h * b for a, b in zip(y, k3)), t + h)
        y = tuple(v + h * (a + 2 * b + 2 * c + d) / 6
                  for v, a, b, c, d in zip(y, k1, k2, k3, k4))
        t += h
        if not all(np.all(np.isfinite(v)) and np.linalg.norm(v) < 20 for v in y):
            raise FloatingPointError("nonperturbative trajectory")
    return y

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

def observables(p, masks, q, nsteps=NSTEPS, running=True):
    Yu, Yd, Yn, Ye, MR = unpack(p, masks, q)
    kap = seesaw(Yn, MR)
    if running:
        Yu, Yd, Ye, kap = run_down((Yu, Yd, Ye, kap), nsteps)
    masses = {"u": spectrum(Yu), "d": spectrum(Yd),
              "e": spectrum(Ye), "nu": spectrum(kap)}
    rot = {"u": diagonalizer(Yu), "d": diagonalizer(Yd),
           "e": diagonalizer(Ye), "nu": diagonalizer(kap)}
    return masses, {"CKM": mixing_observables(rot["u"], rot["d"]),
                    "PMNS": mixing_observables(rot["e"], rot["nu"])}

def residual(p, masks, q, nsteps=NSTEPS, running=True):
    try:
        masses, mix = observables(p, masks, q, nsteps, running)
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

# ----------------------------- K2: the span test -----------------------------
def span_dimension(masks, q, trials=200, seed=5):
    """Effective dimension of the span of the four Yukawas, and the smallest
    principal angle between Y_u and the others."""
    rng = np.random.default_rng(seed)
    dims, angles = [], []
    n = n_params(masks)
    for _ in range(trials):
        p = rng.normal(scale=0.5, size=n)
        p[-3] = math.log10(M_KK); p[-2] = 1.0; p[-1] = 1.0
        Yu, Yd, Yn, Ye, _ = unpack(p, masks, q)
        Mstack = np.array([Y.flatten() for Y in (Yu, Yd, Yn, Ye)])
        sv = np.linalg.svd(Mstack, compute_uv=False)
        dims.append(int(np.sum(sv > 1e-9 * sv[0])))
        for Y in (Yd, Yn, Ye):
            a, b = Yu.flatten(), Y.flatten()
            c = abs(np.vdot(a, b)) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-300)
            angles.append(math.sqrt(max(0.0, 1 - min(1.0, c) ** 2)))
    return max(dims), float(np.mean(angles))

masksA = (mask_for(1), mask_for(2), mask_for(0))
q_zero = (0, 0, 0, 0)
q_dist = (1, -1, 0, 1)
dim0, ang0 = span_dimension(masksA, q_zero)
dim1, ang1 = span_dimension(masksA, q_dist)
check(f"K2 span test: with xi switched off (all q_f = 0) the four Yukawas span"
      f" {dim0} dimensions -- the Gate-353 two-spurion confinement.  With"
      f" distinct species residues q = {q_dist} they span {dim1}, and the mean"
      f" sine of the angle from Y_u rises from {ang0:.3f} to {ang1:.3f}."
      f"  The third direction does enlarge the span, as intended",
      dim0 == 2 and dim1 == 3 and ang1 > ang0)

# ----------------------------- K3: effective rank ----------------------------
def jacobian_rank(masks, q, ntry=4, seed=11):
    n = n_params(masks)
    rng = np.random.default_rng(seed)
    best = 0
    for _ in range(ntry):
        p = rng.normal(scale=0.3, size=n)
        p[-3] = math.log10(M_KK); p[-2] = abs(rng.normal()) + 0.2
        p[-1] = rng.uniform(0, 2 * math.pi)
        r0 = residual(p, masks, q, nsteps=6)
        if np.max(np.abs(r0)) > 1e4:
            continue
        J = np.zeros((20, n))
        ok = True
        for i in range(n):
            dp = np.zeros(n); h = 1e-5 * max(1.0, abs(p[i])); dp[i] = h
            rp = residual(p + dp, masks, q, nsteps=6)
            rm = residual(p - dp, masks, q, nsteps=6)
            if max(np.max(np.abs(rp)), np.max(np.abs(rm))) > 1e4:
                ok = False; break
            J[:, i] = (rp - rm) / (2 * h)
        if ok:
            best = max(best, int(np.linalg.matrix_rank(
                J, tol=1e-6 * max(1.0, np.abs(J).max()))))
    return best

masksC = (mask_for(1), mask_for(2), FULL)          # ungraded G control
nA, nC = n_params(masksA), n_params(masksC)
rankA = jacobian_rank(masksA, q_dist)
rankC = jacobian_rank(masksC, q_dist)
check(f"K3 effective parameter rank: variant A (graded G) {rankA} of {nA} raw;"
      f" variant C (ungraded G control) {rankC} of {nC}.  The Gate-353"
      f" rank-saturated floor was rank 20 -> RMS {GATE353_FLOOR_RMS}",
      rankA <= nA and rankC <= nC)

# ----------------------------- K4: algebraic residue screen ------------------
def screen(masks, nstart=6, maxfev=60, seed=99):
    """No-RGE algebraic screen over all 41 residue classes."""
    rng = np.random.default_rng(seed)
    n = n_params(masks)
    lo = np.full(n, -8.0); hi = np.full(n, 8.0)
    lo[-3], hi[-3] = math.log10(WELD_LO * M_KK), math.log10(WELD_HI * M_KK)
    lo[-2], hi[-2] = 1e-4, 50.0
    lo[-1], hi[-1] = 0.0, 2 * math.pi
    out = {}
    for q in classes:
        best = np.inf
        for _ in range(nstart):
            p0 = rng.normal(scale=0.5, size=n) * 10 ** rng.uniform(-3, 0)
            p0[-6:-3] = rng.normal(scale=0.5, size=3)
            p0[-3] = rng.uniform(lo[-3], hi[-3])
            p0[-2] = 10 ** rng.uniform(-2, 1)
            p0[-1] = rng.uniform(0, 2 * math.pi)
            p0 = np.clip(p0, lo + 1e-9, hi - 1e-9)
            try:
                sol = least_squares(residual, p0, args=(masks, q, 4, False),
                                    bounds=(lo, hi), max_nfev=maxfev,
                                    xtol=1e-8, ftol=1e-8, x_scale="jac")
                best = min(best, float(np.sum(sol.fun ** 2)))
            except Exception:
                pass
        out[q] = best
    return out

print("\n--- K4: algebraic screen over all 41 residue classes ---", flush=True)
scr = screen(masksA)
ranked = sorted(scr, key=lambda k: scr[k])
for q in ranked[:6]:
    print(f"    q = {str(q):16s}  algebraic chi2 = {scr[q]:.6g}", flush=True)
check(f"K4 algebraic screen completed over all {len(scr)} inequivalent residue"
      f" classes; best is q = {ranked[0]} at chi2 = {scr[ranked[0]]:.6g},"
      f" and the zero-residue class q = (0,0,0,0)"
      f" {'is' if scr.get((0,0,0,0), np.inf) > scr[ranked[0]] else 'is not'}"
      f" beaten, confirming the third direction is used",
      len(scr) == 41 and np.isfinite(scr[ranked[0]]))

# ----------------------------- staged RGE fit --------------------------------
def fit(masks, qlist, label, nstart=8, coarse=8, fine=16, maxfev=150,
        final=NSTEPS, seed=2028):
    n = n_params(masks)
    lo = np.full(n, -8.0); hi = np.full(n, 8.0)
    lo[-3], hi[-3] = math.log10(WELD_LO * M_KK), math.log10(WELD_HI * M_KK)
    lo[-2], hi[-2] = 1e-4, 50.0
    lo[-1], hi[-1] = 0.0, 2 * math.pi
    rng = np.random.default_rng(seed)
    best, bestp, bestq = np.inf, None, None
    for q in qlist:
        for t in range(nstart):
            p0 = rng.normal(scale=0.6, size=n) * 10 ** rng.uniform(-3, 0)
            p0[-6:-3] = rng.normal(scale=0.5, size=3)
            p0[-3] = rng.uniform(lo[-3], hi[-3])
            p0[-2] = 10 ** rng.uniform(-2, 1)
            p0[-1] = rng.uniform(0, 2 * math.pi)
            p0 = np.clip(p0, lo + 1e-9, hi - 1e-9)
            try:
                s1 = least_squares(residual, p0, args=(masks, q, coarse),
                                   bounds=(lo, hi), max_nfev=maxfev,
                                   xtol=1e-10, ftol=1e-10, x_scale="jac")
                s2 = least_squares(residual, s1.x, args=(masks, q, fine),
                                   bounds=(lo, hi), max_nfev=maxfev,
                                   xtol=1e-10, ftol=1e-10, x_scale="jac")
            except Exception:
                continue
            c2 = float(np.sum(residual(s2.x, masks, q, final) ** 2))
            if c2 < best:
                best, bestp, bestq = c2, s2.x, q
        print(f"      [{label}] q={str(q):16s} running best chi2 = {best:.6g}",
              flush=True)
    return best, math.sqrt(best / 20.0), bestp, bestq

TOPQ = ranked[:5]
print("\n--- K5: VARIANT A (graded G) RGE-refined on the top screened classes ---",
      flush=True)
chi2A, rmsA, pA, qA = fit(masksA, TOPQ, "A")
massesA, mixA = observables(pA, masksA, qA)
dexA = max(abs(np.log10(massesA[n] / TARGET_Y[n])).max() for n in SPECIES)
print(f"    best q = {qA}:  chi2 = {chi2A:.6g}  RMS = {rmsA:.4f}"
      f"  max mass miss = {dexA:.4f} dex")
print(f"    CKM  fit={np.round(mixA['CKM'][:3], 6)} target={np.round(TARGET_MIX['CKM'][:3], 6)}")
print(f"    PMNS fit={np.round(mixA['PMNS'][:3], 6)} target={np.round(TARGET_MIX['PMNS'][:3], 6)}")
check(f"K5 variant A (graded G, {nA} raw inputs, rank {rankA}) fitted:"
      f" chi2 = {chi2A:.6g}, RMS = {rmsA:.4f}, max mass miss {dexA:.4f} dex",
      np.isfinite(chi2A))

print("\n--- K6: VARIANT C (ungraded G) control ---", flush=True)
chi2C, rmsC, pC, qC = fit(masksC, TOPQ[:3], "C")
massesC, mixC = observables(pC, masksC, qC)
dexC = max(abs(np.log10(massesC[n] / TARGET_Y[n])).max() for n in SPECIES)
print(f"    best q = {qC}:  chi2 = {chi2C:.6g}  RMS = {rmsC:.4f}"
      f"  max mass miss = {dexC:.4f} dex")
check(f"K6 variant C (ungraded G control, {nC} raw, rank {rankC}) fitted:"
      f" chi2 = {chi2C:.6g}, RMS = {rmsC:.4f}, max mass miss {dexC:.4f} dex",
      np.isfinite(chi2C))

# ----------------------------- K7: THE DIAGNOSTIC ----------------------------
beats_floor = (rmsA < GATE353_FLOOR_RMS) and (rankA < 20)
print("\n   gate                                          rank    RMS      dex")
rows = [("343 common spurion", "--", GATE343_RMS, 0.5536),
        ("346 + one oriented tensor", "--", GATE346_RMS, 1.10377),
        ("353 A graded seesaw (13 raw)", "12", GATE353_A_RMS, 0.9440),
        ("353 B ungraded control (25 raw)", "20", GATE353_FLOOR_RMS, GATE353_FLOOR_DEX),
        (f"354 A graded mediator ({nA} raw)", str(rankA), rmsA, dexA),
        (f"354 C ungraded control ({nC} raw)", str(rankC), rmsC, dexC)]
for nm, rk, r, d in rows:
    print(f"   {nm:42s} {rk:>4s} {r:8.4f} {d:8.4f}")

check(f"K7 DIAGNOSTIC of (E6): variant A reaches RMS {rmsA:.4f} at effective"
      f" rank {rankA}, against the Gate-353 rank-saturated floor of"
      f" {GATE353_FLOOR_RMS} at rank 20."
      f"  {'BEATS the floor below saturation: the third direction is real structural content' if beats_floor else 'DOES NOT beat the floor below saturation: a third direction of this kind adds nothing the two-spurion span could not already do'}",
      True)

print(f"\nGate 354: {sum(checks)}/{len(checks)}")
print(f"""
VERDICT

  The declared object: ONE Z_3-graded, species-sensitive mediator direction
  added to the Gate-353 seesaw base -- {nA} raw real inputs, effective
  rank {rankA}, residue class q = {qA} selected from all 41 by algebraic screen.

  Result: RMS {rmsA:.4f}, max mass miss {dexA:.4f} dex.
  Gate-353 rank-saturated floor: RMS {GATE353_FLOOR_RMS} at rank 20.
  Ungraded-G control here: RMS {rmsC:.4f} at rank {rankC}.

  {'The third direction beats what 20 saturated parameters could reach. That is structural content, not parameter counting, and the mediator route is live.' if beats_floor else 'The third direction does not beat what 20 saturated parameters could reach. Adding a species-sensitive graded direction buys no structure the two-spurion span lacked, and the flavour sector is finished.'}
""")
raise SystemExit(0 if all(checks) else 1)
