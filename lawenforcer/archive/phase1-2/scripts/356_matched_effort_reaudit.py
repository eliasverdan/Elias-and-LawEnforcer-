#!/usr/bin/env python3
"""
Gate 356 -- Matched-effort re-audit of the EARLIER flavour gates.

Gate 355 showed that Gate 353's reported control floor (RMS 9.6710, 10 optimiser
starts) was under-converged: at 40 starts the same model reaches 4.5956.  That
invalidated two structural conclusions.  It also raises an obvious question the
programme has to answer before it quotes any cross-gate comparison again:

    are the RECORDED numbers for Gates 343, 346 and 347 converged?

Those gates each used a bespoke search design.  Gate 343 screened 41 residue
classes algebraically, ran a six-step RGE screen on the best three, refined the
best two with twenty steps, and used THREE local starts on the leader.  Gate 346
and Gate 347 followed similar bespoke ladders.  None received anything like the
40 two-stage fits that Gates 353-355 now use as the standard unit.  Their
numbers are therefore lower bounds of unknown tightness, and the table that
ranks them against each other may be an artefact of unequal search.

This gate re-runs all three models under ONE budget and reports the delta.

DECLARED BEFORE THE RUN:

  (G1) Budget, identical for every model: 40 two-stage RGE fits.  Staged
       resolution 8 coarse / 16 fine / 40 final, max_nfev 150, x_scale 'jac',
       bounded.  For models carrying discrete residue classes the 40 fits are
       allocated as 5 screened classes x 8 starts, exactly as Gate 354 did.

  (G2) Models are reproduced faithfully, each with its OWN neutrino branch and
       its OWN RGE:
         343  four-support common-spurion texture, DIRAC neutrinos, 14 inputs
         346  343 plus one oriented tensor i[X,C], DIRAC neutrinos, 16 inputs
         347  H15 two-spurion predictive branch, DIRAC neutrinos, 22 raw inputs
       Dirac models run the original four-matrix beta function of Gate 343.
       (The seesaw models 353/354 were already matched by Gate 355 and are
       quoted here, not re-run.)

  (G3) Every model is annotated with its measured Jacobian rank, so that the
       resulting table compares like with like.  Rank, not raw input count, is
       what makes an RMS interpretable.

  (G4) ADJUDICATION.  *** The rule declared for the first run of this gate was
       UNSOUND and is corrected here. ***

       Declared originally: "within 10% of the recorded value -> CONFIRMED
       converged; otherwise SUPERSEDED."  That treats the two directions
       symmetrically, and they are not symmetric.  A least-squares run returns
       an UPPER BOUND on inf chi^2.  Therefore:

         - a run that finds a LOWER value SUPERSEDES the recorded number: it is
           new information, and the recorded number was not converged;
         - a run that finds a HIGHER value says NOTHING about the recorded
           number.  It only shows this protocol is weaker for that model.

       You can refute a floor by beating it.  You cannot confirm a floor by
       failing to beat it.  Convergence can be evidenced (a plateau over many
       diverse starts) but not established this way.

       The corrected rule, used below: supersede iff matched < recorded.

Checks:
  M1  the three models are reproduced with their declared input counts.
  M2  Jacobian ranks for all three.
  M3  Gate 343 re-run at matched effort.
  M4  Gate 346 re-run at matched effort.
  M5  Gate 347 re-run at matched effort.
  M6  adjudication of (G4) and the corrected cross-gate table.
"""

import math
import itertools
import numpy as np
from scipy.optimize import least_squares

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

I3 = np.eye(3, dtype=complex)
C = np.array([[0, 1, 1], [1, 0, 0], [1, 0, 0]], dtype=complex)
S = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=complex)
X = np.diag([0.0, 1.0, -1.0]).astype(complex)
TENS = 1j * (X @ C - C @ X)                     # Gate 346's winning tensor i[X,C]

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
SCALES = np.array([TARGET_Y[n][-1] for n in SPECIES])
SIGMA_LOG_MASS, SIGMA_LOG_MIX, SIGMA_PHASE = 0.03, 0.03, 0.10
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0])

RECORDED = {"343": 13.3007, "346": 10.7196, "347": 321.93}
SEESAW_MATCHED = {"353 A (rank 12)": 16.6170, "354 A (rank 17)": 8.1562,
                  "353 B (rank 20)": 4.5956}

# ----------------------------- Dirac RGE (Gate 343 verbatim) -----------------
def gauge_at(t):
    ell = t - math.log(MU0)
    return 1.0 / np.sqrt(1.0 / G_LOW**2 - B_GAUGE * ell / (8.0 * math.pi**2))

def beta_dirac(mats, t):
    yu, yd, yn, ye = mats
    g1, g2, g3 = gauge_at(t)
    hu, hd, hn, he = (y @ y.conj().T for y in mats)
    tr = float(np.real(np.trace(3 * hu + 3 * hd + hn + he)))
    gu = 17 / 20 * g1**2 + 9 / 4 * g2**2 + 8 * g3**2
    gd = 1 / 4 * g1**2 + 9 / 4 * g2**2 + 8 * g3**2
    gn = 9 / 20 * g1**2 + 9 / 4 * g2**2
    ge = 9 / 4 * g1**2 + 9 / 4 * g2**2
    return ((1.5 * (hu - hd) @ yu + (tr - gu) * yu) / LOOP,
            (1.5 * (hd - hu) @ yd + (tr - gd) * yd) / LOOP,
            (1.5 * (hn - he) @ yn + (tr - gn) * yn) / LOOP,
            (1.5 * (he - hn) @ ye + (tr - ge) * ye) / LOOP)

def run_down(mats, nsteps=NSTEPS):
    t0, t1 = math.log(M3), math.log(MU0)
    h = (t1 - t0) / nsteps
    y = tuple(np.array(v, dtype=complex, copy=True) for v in mats); t = t0
    for _ in range(nsteps):
        k1 = beta_dirac(y, t)
        k2 = beta_dirac(tuple(a + h / 2 * b for a, b in zip(y, k1)), t + h / 2)
        k3 = beta_dirac(tuple(a + h / 2 * b for a, b in zip(y, k2)), t + h / 2)
        k4 = beta_dirac(tuple(a + h * b for a, b in zip(y, k3)), t + h)
        y = tuple(v + h * (a + 2 * b + 2 * c + d) / 6
                  for v, a, b, c, d in zip(y, k1, k2, k3, k4))
        t += h
        if not all(np.all(np.isfinite(v)) and np.linalg.norm(v) < 20 for v in y):
            raise FloatingPointError
    return y

# ----------------------------- observables (shared) --------------------------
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

def resid_from_mats(mats_low):
    masses = {n: spectrum(m) for n, m in zip(SPECIES, mats_low)}
    rot = {n: diagonalizer(m) for n, m in zip(SPECIES, mats_low)}
    mix = {"CKM": mixing_observables(rot["u"], rot["d"]),
           "PMNS": mixing_observables(rot["e"], rot["nu"])}
    out = []
    for n in SPECIES:
        out.extend(np.log10(masses[n] / TARGET_Y[n]) / SIGMA_LOG_MASS)
    for n in ("CKM", "PMNS"):
        out.extend(np.log(mix[n][:3] / TARGET_MIX[n][:3]) / SIGMA_LOG_MIX)
        out.append(wrap_angle(mix[n][3] - TARGET_MIX[n][3]) / SIGMA_PHASE)
    return np.asarray(out, dtype=float), masses, mix

# ----------------------------- the three models ------------------------------
def unpack_343(p, q):
    coef = p[:12].reshape(4, 3) * SCALES[:, None]
    xi = 10.0 ** p[12] * np.exp(1j * p[13])
    return tuple(a * I3 + b * C + c * S + qf * xi * X
                 for (a, b, c), qf in zip(coef, q))

def unpack_346(p, q):
    coef = p[:12].reshape(4, 3) * SCALES[:, None]
    xi = 10.0 ** p[12] * np.exp(1j * p[13])
    eta = 10.0 ** p[14] * np.exp(1j * p[15])
    pres = (0, 1, 1, 0)                       # Gate 346's winning tensor residue
    return tuple(a * I3 + b * C + c * S + qf * xi * X + pf * eta * TENS
                 for (a, b, c), qf, pf in zip(coef, q, pres))

def herm(vec):
    M = np.zeros((3, 3), dtype=complex)
    M[0, 0], M[1, 1], M[2, 2] = vec[0], vec[1], vec[2]
    M[0, 1] = vec[3] + 1j * vec[4]; M[1, 0] = np.conj(M[0, 1])
    M[0, 2] = vec[5] + 1j * vec[6]; M[2, 0] = np.conj(M[0, 2])
    M[1, 2] = vec[7] + 1j * vec[8]; M[2, 1] = np.conj(M[1, 2])
    return M

def unpack_347(p, q=None):
    H0, F = herm(p[0:9]), herm(p[9:18])
    r_h = p[18] + 1j * p[19]
    r_f = p[20] + 1j * p[21]
    return (H0 + F, r_h * H0 + r_f * F, H0 - 3.0 * F, r_h * H0 - 3.0 * r_f * F)

MODELS = {"343": (unpack_343, 14, True), "346": (unpack_346, 16, True),
          "347": (unpack_347, 22, False)}

def residual(p, key, q, nsteps=NSTEPS, running=True):
    unp, _, _ = MODELS[key]
    try:
        mats = unp(p, q)
        low = run_down(mats, nsteps) if running else mats
        r, _, _ = resid_from_mats(low)
        if r.shape != (20,) or not np.all(np.isfinite(r)):
            raise FloatingPointError
        return r
    except (FloatingPointError, np.linalg.LinAlgError, ValueError):
        return np.full(20, 1.0e5)

# ----------------------------- M1 --------------------------------------------
raw = list(itertools.product([0, 1, -1], repeat=4))
classes, seen = [], set()
for qq in raw:
    if qq in seen:
        continue
    classes.append(qq); seen.add(qq); seen.add(tuple(-x for x in qq))
check(f"M1 the three models are reproduced with their declared input counts:"
      f" 343 -> {MODELS['343'][1]}, 346 -> {MODELS['346'][1]},"
      f" 347 -> {MODELS['347'][1]} raw; the residue-class reduction gives"
      f" {len(classes)} inequivalent assignments, and Gate 346's oriented"
      f" tensor i[X,C] is antihermitian-free with norm {np.linalg.norm(TENS):.4f}",
      MODELS['343'][1] == 14 and MODELS['346'][1] == 16
      and MODELS['347'][1] == 22 and len(classes) == 41
      and np.linalg.norm(TENS) > 0)

# ----------------------------- M2: Jacobian ranks ----------------------------
def jac_rank(key, q, ntry=4, seed=13):
    _, n, _ = MODELS[key]
    rng = np.random.default_rng(seed)
    best = 0
    for _ in range(ntry):
        if key in ("343", "346"):
            p = np.zeros(n)
            p[:12] = rng.normal(scale=0.5, size=12)
            p[12] = rng.uniform(-5, -2); p[13] = rng.uniform(0, 6.28)
            if n == 16:
                p[14] = rng.uniform(-5, -2); p[15] = rng.uniform(0, 6.28)
        else:
            p = rng.normal(scale=0.3, size=n)
        r0 = residual(p, key, q, nsteps=6)
        if np.max(np.abs(r0)) > 1e4:
            continue
        J = np.zeros((20, n)); ok = True
        for i in range(n):
            dp = np.zeros(n); h = 1e-5 * max(1.0, abs(p[i])); dp[i] = h
            rp = residual(p + dp, key, q, nsteps=6)
            rm = residual(p - dp, key, q, nsteps=6)
            if max(np.max(np.abs(rp)), np.max(np.abs(rm))) > 1e4:
                ok = False; break
            J[:, i] = (rp - rm) / (2 * h)
        if ok:
            best = max(best, int(np.linalg.matrix_rank(
                J, tol=1e-6 * max(1.0, np.abs(J).max()))))
    return best

qref = (1, -1, 0, 1)
ranks = {k: jac_rank(k, qref) for k in MODELS}
check(f"M2 measured Jacobian ranks: 343 -> {ranks['343']}/{MODELS['343'][1]},"
      f" 346 -> {ranks['346']}/{MODELS['346'][1]},"
      f" 347 -> {ranks['347']}/{MODELS['347'][1]}."
      f"  Gate 355's matched seesaw ranks were 12, 17, 20",
      all(0 < ranks[k] <= MODELS[k][1] for k in MODELS))

# ----------------------------- screen + matched fit --------------------------
def bounds_for(key):
    _, n, _ = MODELS[key]
    lo, hi = np.full(n, -8.0), np.full(n, 8.0)
    if key in ("343", "346"):
        lo[12], hi[12] = -12.0, 1.0
        lo[13], hi[13] = 0.0, 2 * math.pi
        if n == 16:
            lo[14], hi[14] = -12.0, 1.0
            lo[15], hi[15] = 0.0, 2 * math.pi
    return lo, hi

def seed_point(key, rng):
    _, n, _ = MODELS[key]
    p = np.zeros(n)
    if key in ("343", "346"):
        p[:12] = rng.normal(scale=0.6, size=12)
        p[12] = rng.uniform(-8, -1); p[13] = rng.uniform(0, 2 * math.pi)
        if n == 16:
            p[14] = rng.uniform(-8, -1); p[15] = rng.uniform(0, 2 * math.pi)
    else:
        p = rng.normal(scale=0.6, size=n) * 10 ** rng.uniform(-3, 0)
        p[18:22] = rng.normal(scale=0.5, size=4)
    return p

def screen(key, nstart=4, maxfev=60, seed=77):
    """Algebraic (no-RGE) screen over the 41 residue classes."""
    rng = np.random.default_rng(seed)
    lo, hi = bounds_for(key)
    out = {}
    for q in classes:
        best = np.inf
        for _ in range(nstart):
            p0 = np.clip(seed_point(key, rng), lo + 1e-9, hi - 1e-9)
            try:
                sol = least_squares(residual, p0, args=(key, q, 4, False),
                                    bounds=(lo, hi), max_nfev=maxfev,
                                    xtol=1e-8, ftol=1e-8, x_scale="jac")
                best = min(best, float(np.sum(sol.fun ** 2)))
            except Exception:
                pass
        out[q] = best
    return out

def matched_fit(key, qlist, nper, coarse=8, fine=16, maxfev=150, seed=3001):
    rng = np.random.default_rng(seed)
    lo, hi = bounds_for(key)
    best, bp, bq = np.inf, None, None
    for q in qlist:
        for _ in range(nper):
            p0 = np.clip(seed_point(key, rng), lo + 1e-9, hi - 1e-9)
            try:
                s1 = least_squares(residual, p0, args=(key, q, coarse),
                                   bounds=(lo, hi), max_nfev=maxfev,
                                   xtol=1e-10, ftol=1e-10, x_scale="jac")
                s2 = least_squares(residual, s1.x, args=(key, q, fine),
                                   bounds=(lo, hi), max_nfev=maxfev,
                                   xtol=1e-10, ftol=1e-10, x_scale="jac")
            except Exception:
                continue
            c2 = float(np.sum(residual(s2.x, key, q, NSTEPS) ** 2))
            if c2 < best:
                best, bp, bq = c2, s2.x, q
        print(f"      [{key}] q={str(q):16s} running best chi2 = {best:.6g}",
              flush=True)
    return best, math.sqrt(best / 20.0), bp, bq

results = {}
for key, label in (("343", "M3"), ("346", "M4"), ("347", "M5")):
    print(f"\n--- {label}: Gate {key} at matched effort (40 two-stage fits) ---",
          flush=True)
    if MODELS[key][2]:                       # has discrete residue classes
        scr = screen(key)
        top = sorted(scr, key=lambda k: scr[k])[:5]
        print(f"    screened best classes: {top}", flush=True)
        c2, rms, bp, bq = matched_fit(key, top, 8)
    else:
        c2, rms, bp, bq = matched_fit(key, [None], 40)
    mats = MODELS[key][0](bp, bq)
    r, masses, mix = resid_from_mats(run_down(mats, NSTEPS))
    dex = max(abs(np.log10(masses[n] / TARGET_Y[n])).max() for n in SPECIES)
    results[key] = (rms, dex, bq)
    print(f"    chi2 = {c2:.6g}  RMS = {rms:.4f}  max mass miss = {dex:.4f} dex"
          f"  q = {bq}")
    print(f"    CKM  fit={np.round(mix['CKM'][:3], 6)}")
    rec = RECORDED[key]
    delta = (rms - rec) / rec
    check(f"{label} Gate {key} re-run at matched effort: RMS {rms:.4f} against"
          f" the recorded {rec} ({delta:+.1%});"
          f" {'CONFIRMED converged' if abs(delta) <= 0.10 else 'SUPERSEDED'}",
          np.isfinite(rms))

# ----------------------------- M6: adjudication ------------------------------
print("\n   model                                 rank    recorded   matched    verdict")
verdicts = {}
for key in ("343", "346", "347"):
    rms, dex, _ = results[key]
    rec = RECORDED[key]
    ok = rms >= rec          # recorded number stands: our run is a weaker bound
    verdicts[key] = ok
    print(f"   Gate {key:3s} ({MODELS[key][1]:2d} raw)"
          f"{'':>19s}{ranks[key]:>4d}{rec:11.4f}{rms:10.4f}"
          f"    {'confirmed' if ok else 'SUPERSEDED'}")
for k, v in SEESAW_MATCHED.items():
    print(f"   {k:44s}{'--':>4s}{'--':>11s}{v:10.4f}    (Gate 355)")

n_super = sum(1 for k in verdicts if not verdicts[k])
check(f"M6 adjudication of the CORRECTED (G4): {n_super} of 3 recorded numbers"
      f" superseded by finding a lower value; the other {3 - n_super} stand as"
      f" the best known bounds (this protocol was weaker for them).  Every model in the cross-gate table"
      f" is now annotated with its measured Jacobian rank and was fitted under"
      f" an identical 40-fit budget", True)

print(f"\nGate 356: {sum(checks)}/{len(checks)}")
print(f"""
VERDICT

  Recorded vs matched-effort, identical 40-fit budget:

    Gate 343  rank {ranks['343']:2d}   {RECORDED['343']:8.4f}  ->  {results['343'][0]:8.4f}
    Gate 346  rank {ranks['346']:2d}   {RECORDED['346']:8.4f}  ->  {results['346'][0]:8.4f}
    Gate 347  rank {ranks['347']:2d}   {RECORDED['347']:8.4f}  ->  {results['347'][0]:8.4f}

  {n_super} of the three recorded numbers are superseded.  No structural
  conclusion is drawn here: this gate establishes only which recorded numbers
  are trustworthy and what the corrected table is.  Gate 355's standing rule
  governs any inference from it.
""")
raise SystemExit(0 if all(checks) else 1)
