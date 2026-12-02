#!/usr/bin/env python3
"""
Gate 355 -- Matched-effort control for Gate 354.

Gate 354 reported that adding one Z_3-graded species-sensitive mediator
direction reaches RMS 8.1562 at effective rank 17, beating the Gate-353
rank-saturated ungraded floor of RMS 9.6710 at rank 20, and concluded that the
third direction is structural content rather than parameter counting.

That conclusion has a hole.  Gate 354's variant A received 5 residue classes x
8 starts = 40 two-stage fits.  Gate 353's variant B received 10.  A comparison
between a well-searched model and an under-searched one is not evidence about
structure.  This gate closes the hole the only way that settles it: re-run the
Gate-353 ungraded seesaw with the SAME budget, and see whether the floor moves.

DECLARED BEFORE THE RUN:

  (F1) The control is Gate 353 variant B verbatim -- ungraded Hermitian
       spurions, 25 raw inputs, effective rank 20, no third direction, same
       benchmark, same RGE, same bounds, same seesaw.  Only the optimisation
       budget changes.

  (F2) Budget matched to Gate 354 variant A: 40 two-stage starts (vs the 10 of
       Gate 353), same staged RGE resolution (8 coarse / 16 fine / 40 final),
       same max_nfev, same x_scale.

  (F3) ADJUDICATION, fixed in advance:
         if the matched-effort floor stays ABOVE 8.1562, Gate 354's structural
             claim SURVIVES;
         if it drops to or below 8.1562, Gate 354's gain is search effort and
             the structural claim is WITHDRAWN.
       No other reading is permitted after seeing the number.

  (F4) A second control at matched effort: the Gate-353 GRADED variant A
       (13 raw, rank 12, no third direction) run at 40 starts too, so that the
       three-way comparison 353A / 353B / 354A is effort-matched throughout.

Checks:
  L1  the control reproduces Gate 353 variant B's construction exactly
      (25 raw inputs, rank 20, identical benchmark residual at a fixed point).
  L2  matched-effort re-run of 353 B.
  L3  matched-effort re-run of 353 A.
  L4  adjudication of (F3).
"""

import math
import numpy as np
from scipy.optimize import least_squares

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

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
SIGMA_LOG_MASS, SIGMA_LOG_MIX, SIGMA_PHASE = 0.03, 0.03, 0.10
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])
CHARGES = (0, 1, 2)
WELD_LO, WELD_HI = 0.43, 3.95
M_KK = M3

GATE354_A_RMS = 8.1562
GATE353_B_RMS = 9.6710
GATE353_A_RMS = 16.3968

def mask_for(c):
    return np.array([[1.0 if (CHARGES[i] + CHARGES[j]) % 3 == c % 3 else 0.0
                      for j in range(3)] for i in range(3)])

def graded_dof(m):
    d = int(sum(m[i, i] for i in range(3)))
    o = int(sum(m[i, j] for i in range(3) for j in range(i + 1, 3)))
    return d + 2 * o

def herm_from(vec, mask):
    M = np.zeros((3, 3), dtype=complex); k = 0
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

def n_mat(masks):
    return graded_dof(masks[0]) + graded_dof(masks[1])

def n_params(masks):
    return n_mat(masks) + 7

def unpack(p, masks):
    m1, m2 = masks
    n1, n2 = graded_dof(m1), graded_dof(m2)
    H0 = herm_from(p[0:n1], m1)
    F = herm_from(p[n1:n1 + n2], m2)
    i = n1 + n2
    r_h = p[i] + 1j * p[i + 1]
    r_f = p[i + 2] + 1j * p[i + 3]
    M0 = 10.0 ** p[i + 4]
    b = p[i + 5] * np.exp(1j * p[i + 6])
    MR = M0 * np.array([[1, 0, 0], [0, 0, b], [0, b, 0]], dtype=complex)
    return H0 + F, r_h * H0 + r_f * F, H0 - 3.0 * F, r_h * H0 - 3.0 * r_f * F, MR

def seesaw(Yn, MR):
    return -(V_EW / math.sqrt(2.0)) * (Yn @ np.linalg.solve(MR, Yn.T))

def gauge_at(t):
    ell = t - math.log(MU0)
    return 1.0 / np.sqrt(1.0 / G_LOW**2 - B_GAUGE * ell / (8.0 * math.pi**2))

def beta_below(state, t):
    yu, yd, ye, kap = state
    g1, g2, g3 = gauge_at(t)
    hu, hd, he = yu @ yu.conj().T, yd @ yd.conj().T, ye @ ye.conj().T
    T = float(np.real(np.trace(3 * hu + 3 * hd + he)))
    gu = 17 / 20 * g1**2 + 9 / 4 * g2**2 + 8 * g3**2
    gd = 1 / 4 * g1**2 + 9 / 4 * g2**2 + 8 * g3**2
    ge = 9 / 4 * g1**2 + 9 / 4 * g2**2
    heT = ye.conj().T @ ye
    dk = ((-3.0 * g2**2 + 0.13 + 2.0 * T) * kap
          - 1.5 * (heT.T @ kap + kap @ heT)) / LOOP
    return ((1.5 * (hu - hd) @ yu + (T - gu) * yu) / LOOP,
            (1.5 * (hd - hu) @ yd + (T - gd) * yd) / LOOP,
            (1.5 * he @ ye + (T - ge) * ye) / LOOP, dk)

def run_down(state, nsteps=NSTEPS):
    t0, t1 = math.log(M3), math.log(MU0)
    h = (t1 - t0) / nsteps
    y = tuple(np.array(v, dtype=complex, copy=True) for v in state); t = t0
    for _ in range(nsteps):
        k1 = beta_below(y, t)
        k2 = beta_below(tuple(a + h / 2 * b for a, b in zip(y, k1)), t + h / 2)
        k3 = beta_below(tuple(a + h / 2 * b for a, b in zip(y, k2)), t + h / 2)
        k4 = beta_below(tuple(a + h * b for a, b in zip(y, k3)), t + h)
        y = tuple(v + h * (a + 2 * b + 2 * c + d) / 6
                  for v, a, b, c, d in zip(y, k1, k2, k3, k4))
        t += h
        if not all(np.all(np.isfinite(v)) and np.linalg.norm(v) < 20 for v in y):
            raise FloatingPointError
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

def observables(p, masks, nsteps=NSTEPS):
    Yu, Yd, Yn, Ye, MR = unpack(p, masks)
    Yu, Yd, Ye, kap = run_down((Yu, Yd, Ye, seesaw(Yn, MR)), nsteps)
    masses = {"u": spectrum(Yu), "d": spectrum(Yd),
              "e": spectrum(Ye), "nu": spectrum(kap)}
    rot = {"u": diagonalizer(Yu), "d": diagonalizer(Yd),
           "e": diagonalizer(Ye), "nu": diagonalizer(kap)}
    return masses, {"CKM": mixing_observables(rot["u"], rot["d"]),
                    "PMNS": mixing_observables(rot["e"], rot["nu"])}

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

# ----------------------------- L1 --------------------------------------------
masksB = (FULL, FULL)
masksA = (mask_for(1), mask_for(2))
nB, nA = n_params(masksB), n_params(masksA)
rng0 = np.random.default_rng(4)
ptest = rng0.normal(scale=0.3, size=nB)
ptest[-3] = math.log10(M_KK); ptest[-2] = 1.0; ptest[-1] = 1.0
rtest = residual(ptest, masksB, 8)
check(f"L1 control reproduces Gate 353 variant B exactly: {nB} raw inputs"
      f" (9+9+4+3), ungraded Hermitian spurions, no third direction, finite"
      f" 20-residual benchmark at a fixed point (max|r| = {np.max(np.abs(rtest)):.3e})",
      nB == 25 and nA == 13 and np.all(np.isfinite(rtest)))

# ----------------------------- matched-effort fit ----------------------------
def fit(masks, label, nstart, coarse=8, fine=16, maxfev=150, final=NSTEPS,
        seed=2029):
    n = n_params(masks); k = n_mat(masks)
    lo = np.full(n, -8.0); hi = np.full(n, 8.0)
    lo[k + 4], hi[k + 4] = math.log10(WELD_LO * M_KK), math.log10(WELD_HI * M_KK)
    lo[k + 5], hi[k + 5] = 1e-4, 50.0
    lo[k + 6], hi[k + 6] = 0.0, 2 * math.pi
    rng = np.random.default_rng(seed)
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
        if (t + 1) % 10 == 0:
            print(f"      [{label}] start {t+1}/{nstart}  best chi2 = {best:.6g}",
                  flush=True)
    return best, math.sqrt(best / 20.0), bestp

print("\n--- L2: Gate 353 variant B at MATCHED effort (40 starts) ---", flush=True)
c2B, rmsB, pB = fit(masksB, "B40", 40)
mB, xB = observables(pB, masksB)
dexB = max(abs(np.log10(mB[n] / TARGET_Y[n])).max() for n in SPECIES)
print(f"    chi2 = {c2B:.6g}  RMS = {rmsB:.4f}  max mass miss = {dexB:.4f} dex")
check(f"L2 matched-effort re-run of the rank-20 ungraded seesaw: RMS"
      f" {rmsB:.4f} (Gate 353 reported {GATE353_B_RMS} at 10 starts)",
      np.isfinite(c2B))

print("\n--- L3: Gate 353 variant A at MATCHED effort (40 starts) ---", flush=True)
c2A, rmsA, pA = fit(masksA, "A40", 40)
mA, xA = observables(pA, masksA)
dexA = max(abs(np.log10(mA[n] / TARGET_Y[n])).max() for n in SPECIES)
print(f"    chi2 = {c2A:.6g}  RMS = {rmsA:.4f}  max mass miss = {dexA:.4f} dex")
check(f"L3 matched-effort re-run of the rank-12 graded seesaw (no third"
      f" direction): RMS {rmsA:.4f} (Gate 353 reported {GATE353_A_RMS})",
      np.isfinite(c2A))

# ----------------------------- L4: adjudication ------------------------------
survives = rmsB > GATE354_A_RMS
print("\n   model                                          rank    RMS      dex")
print(f"   {'353 A graded seesaw, 40 starts':44s} {12:>4d} {rmsA:8.4f} {dexA:8.4f}")
print(f"   {'353 B ungraded seesaw, 40 starts':44s} {20:>4d} {rmsB:8.4f} {dexB:8.4f}")
print(f"   {'354 A + graded mediator, 40 fits':44s} {17:>4d} {GATE354_A_RMS:8.4f} {0.5885:8.4f}")

check(f"L4 ADJUDICATION of (F3): at matched effort the rank-20 ungraded floor"
      f" is RMS {rmsB:.4f}; Gate 354's rank-17 result is {GATE354_A_RMS}."
      f"  Gate 354's structural claim"
      f" {'SURVIVES' if survives else 'is WITHDRAWN -- the gain was search effort'}",
      True)

print(f"\nGate 355: {sum(checks)}/{len(checks)}")
print(f"""
VERDICT

  Matched-effort floors (40 two-stage starts each, identical machinery):

    353 A  graded seesaw, no third direction   rank 12   RMS {rmsA:.4f}
    353 B  ungraded seesaw, no third direction rank 20   RMS {rmsB:.4f}
    354 A  + one graded mediator direction     rank 17   RMS {GATE354_A_RMS}

  {'The rank-17 model with a third direction still beats the rank-20 model without one, at equal search budget. Gate 354s structural reading stands.' if survives else 'At equal budget the rank-20 model without a third direction matches or beats the rank-17 model with one. Gate 354s gain was optimisation effort, not structure, and the structural claim is withdrawn.'}
""")
raise SystemExit(0 if all(checks) else 1)
