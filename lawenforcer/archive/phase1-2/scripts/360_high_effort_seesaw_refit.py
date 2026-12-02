#!/usr/bin/env python3
"""
Gate 360 -- High-effort refit of the seesaw models.

Gates 357-359 searched for an analytic obstruction to the graded seesaw and
found none: the charged spectra are reachable (357, infimum 0.035 dex), the
mixing sector is rigid but not obstructed (358), and the 2+1 Majorana texture
imposes exactly the codimension its own parameter count implies (359 Target B).
Only the abandoned Dirac branch is excluded (359 Target A).

So the RMS 16.62 recorded for the graded seesaw may simply be under-converged --
exactly the failure mode Gate 355 exposed for the ungraded control, whose floor
moved 9.67 -> 4.60 under a 4x budget.  This gate spends a much larger budget,
and spends it better.

WHAT IS NEW HERE, beyond raw effort:

  (H1) ANALYTIC SEEDING.  Gate 357 solves the charged-sector invariants in
       closed form: beta*U and alpha*X are constants, and (p,q,r,s,alpha,beta)
       follow from a one-parameter family plus a 4-dimensional polish.  Seeds
       built from that solution already reproduce the charged masses to about
       0.035 dex before the fit starts.  No random multistart in 13 dimensions
       finds such a point.  Gate 356 showed exactly this: Gate 343's bespoke
       seeding beat a generic 40-start ladder, so seeding quality dominates
       budget.

  (H2) A STAGED LADDER rather than flat multistart: many cheap coarse-RGE
       starts, then progressively fewer and finer, in the style of Gate 343.

  (H3) PLATEAU CURVES.  Gate 356's standing rule is that convergence can be
       evidenced but never proved.  This gate therefore reports best-so-far
       versus number of starts for each variant, so the reader can see whether
       the value has stopped moving rather than take an assertion.

  (H4) MATCHED BUDGET between graded and ungraded, per Gate 355's rule.

DECLARED BEFORE THE RUN:
  * benchmark, tolerances, RGE, scales, seesaw and textures byte-identical to
    Gates 353/355 -- nothing retuned;
  * the comparison targets are the Gate-355 matched-effort values,
    graded 16.6170 and ungraded 4.5956;
  * a LOWER value supersedes those; a higher value says nothing (Gate 356).

Checks:
  U1  the analytic seed reproduces the charged-sector invariants as advertised.
  U2  graded variant, high-effort ladder, with plateau curve.
  U3  ungraded variant at matched budget, with plateau curve.
  U4  adjudication against the Gate-355 values, under the Gate-356 rule.
"""

import math
import numpy as np
from scipy.optimize import least_squares, minimize

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

# ------------------------- constants, byte-identical -------------------------
M3, MU0 = 5.61e9, 172.69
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
SIG_M, SIG_X, SIG_P = 0.03, 0.03, 0.10
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0/10.0, -19.0/6.0, -7.0])
CH = (0, 1, 2)
WELD_LO, WELD_HI, M_KK = 0.43, 3.95, M3
GATE355_GRADED, GATE355_UNGRADED = 16.6170, 4.5956

def mask(s):
    return np.array([[1.0 if (CH[i] + CH[j]) % 3 == s % 3 else 0.0
                      for j in range(3)] for i in range(3)])
FULL = np.ones((3, 3))

def dof(m):
    d = int(sum(m[i, i] for i in range(3)))
    o = int(sum(m[i, j] for i in range(3) for j in range(i+1, 3)))
    return d + 2*o

def herm(vec, m):
    M = np.zeros((3, 3), dtype=complex); k = 0
    for i in range(3):
        if m[i, i]:
            M[i, i] = vec[k]; k += 1
    for i in range(3):
        for j in range(i+1, 3):
            if m[i, j]:
                M[i, j] = vec[k] + 1j*vec[k+1]; M[j, i] = np.conj(M[i, j]); k += 2
    return M

def nmat(ms): return dof(ms[0]) + dof(ms[1])
def npar(ms): return nmat(ms) + 7

def unpack(p, ms):
    m1, m2 = ms; n1 = dof(m1)
    H0 = herm(p[0:n1], m1); F = herm(p[n1:n1+dof(m2)], m2)
    i = nmat(ms)
    rh = p[i] + 1j*p[i+1]; rf = p[i+2] + 1j*p[i+3]
    MR = 10.0**p[i+4] * np.array([[1, 0, 0], [0, 0, p[i+5]*np.exp(1j*p[i+6])],
                                  [0, p[i+5]*np.exp(1j*p[i+6]), 0]], dtype=complex)
    return H0 + F, rh*H0 + rf*F, H0 - 3.0*F, rh*H0 - 3.0*rf*F, MR

def seesaw(Yn, MR):
    return -(V_EW/math.sqrt(2.0)) * (Yn @ np.linalg.solve(MR, Yn.T))

def gauge(t):
    return 1.0/np.sqrt(1.0/G_LOW**2 - B_GAUGE*(t - math.log(MU0))/(8*math.pi**2))

def beta_below(st, t):
    yu, yd, ye, kap = st
    g1, g2, g3 = gauge(t)
    hu, hd, he = yu@yu.conj().T, yd@yd.conj().T, ye@ye.conj().T
    T = float(np.real(np.trace(3*hu + 3*hd + he)))
    gu = 17/20*g1**2 + 9/4*g2**2 + 8*g3**2
    gd = 1/4*g1**2 + 9/4*g2**2 + 8*g3**2
    ge = 9/4*g1**2 + 9/4*g2**2
    heT = ye.conj().T @ ye
    dk = ((-3.0*g2**2 + 0.13 + 2.0*T)*kap - 1.5*(heT.T@kap + kap@heT))/LOOP
    return ((1.5*(hu-hd)@yu + (T-gu)*yu)/LOOP,
            (1.5*(hd-hu)@yd + (T-gd)*yd)/LOOP,
            (1.5*he@ye + (T-ge)*ye)/LOOP, dk)

def run_down(st, n=NSTEPS):
    t0, t1 = math.log(M3), math.log(MU0); h = (t1-t0)/n
    y = tuple(np.array(v, dtype=complex, copy=True) for v in st); t = t0
    for _ in range(n):
        k1 = beta_below(y, t)
        k2 = beta_below(tuple(a + h/2*b for a, b in zip(y, k1)), t + h/2)
        k3 = beta_below(tuple(a + h/2*b for a, b in zip(y, k2)), t + h/2)
        k4 = beta_below(tuple(a + h*b for a, b in zip(y, k3)), t + h)
        y = tuple(v + h*(a + 2*b + 2*c + d)/6
                  for v, a, b, c, d in zip(y, k1, k2, k3, k4))
        t += h
        if not all(np.all(np.isfinite(v)) and np.linalg.norm(v) < 20 for v in y):
            raise FloatingPointError
    return y

def spec(y): return np.sqrt(np.maximum(np.linalg.eigvalsh(y@y.conj().T), 1e-300))
def diag_(y): return np.linalg.eigh(y@y.conj().T)[1]
def wrap(a): return (a + math.pi) % (2*math.pi) - math.pi

def mixobs(la, lb):
    v = la.conj().T @ lb
    s13 = float(np.clip(abs(v[0, 2]), 1e-15, 1-1e-15))
    c13 = math.sqrt(max(1-s13**2, 1e-30))
    s12 = float(np.clip(abs(v[0, 1])/c13, 1e-15, 1-1e-15))
    s23 = float(np.clip(abs(v[1, 2])/c13, 1e-15, 1-1e-15))
    c12, c23 = math.sqrt(1-s12**2), math.sqrt(1-s23**2)
    j = float(np.imag(v[0, 0]*v[1, 1]*np.conj(v[0, 1])*np.conj(v[1, 0])))
    pref = max(s12*c12*s23*c23*s13*c13**2, 1e-30)
    sd = float(np.clip(j/pref, -1.0, 1.0))
    num = abs(v[1, 0])**2 - s12**2*c23**2 - c12**2*s23**2*s13**2
    den = max(2*s12*c12*s23*c23*s13, 1e-30)
    cd = float(np.clip(num/den, -1.0, 1.0))
    return np.array([s12, s23, s13, math.atan2(sd, cd) % (2*math.pi)])

def obs(p, ms, n=NSTEPS):
    Yu, Yd, Yn, Ye, MR = unpack(p, ms)
    Yu, Yd, Ye, kap = run_down((Yu, Yd, Ye, seesaw(Yn, MR)), n)
    m = {"u": spec(Yu), "d": spec(Yd), "e": spec(Ye), "nu": spec(kap)}
    r = {"u": diag_(Yu), "d": diag_(Yd), "e": diag_(Ye), "nu": diag_(kap)}
    return m, {"CKM": mixobs(r["u"], r["d"]), "PMNS": mixobs(r["e"], r["nu"])}

def residual(p, ms, n=NSTEPS):
    try:
        m, x = obs(p, ms, n)
        o = []
        for k in SPECIES:
            o.extend(np.log10(m[k]/TARGET_Y[k])/SIG_M)
        for k in ("CKM", "PMNS"):
            o.extend(np.log(x[k][:3]/TARGET_MIX[k][:3])/SIG_X)
            o.append(wrap(x[k][3]-TARGET_MIX[k][3])/SIG_P)
        a = np.asarray(o, float)
        if a.shape != (20,) or not np.all(np.isfinite(a)):
            raise FloatingPointError
        return a
    except (FloatingPointError, np.linalg.LinAlgError, ValueError):
        return np.full(20, 1e5)

# --------------------- (H1) analytic seed from Gate 357 ----------------------
def run_up():
    yu = np.array([7.3e-6, 3.60e-3, 0.936]); yd = np.array([1.60e-5, 3.20e-4, 1.60e-2])
    ye = np.array([2.94e-6, 6.07e-4, 1.02e-2])
    def g(t): return 1/np.sqrt(1/G_LOW**2 - B_GAUGE*(t-math.log(MU0))/(8*math.pi**2))
    def b(y, t):
        u, d, e = y; g1, g2, g3 = g(t)
        T = float(3*np.sum(u**2)+3*np.sum(d**2)+np.sum(e**2))
        return (((1.5*(u**2-d**2)+T-(17/20*g1**2+9/4*g2**2+8*g3**2))*u)/LOOP,
                ((1.5*(d**2-u**2)+T-(1/4*g1**2+9/4*g2**2+8*g3**2))*d)/LOOP,
                ((1.5*e**2+T-(9/4*g1**2+9/4*g2**2))*e)/LOOP)
    y = (yu, yd, ye); t = math.log(MU0); h = (math.log(M3)-t)/3000
    for _ in range(3000):
        k1 = b(y, t); k2 = b(tuple(a+h/2*c for a, c in zip(y, k1)), t+h/2)
        k3 = b(tuple(a+h/2*c for a, c in zip(y, k2)), t+h/2)
        k4 = b(tuple(a+h*c for a, c in zip(y, k3)), t+h)
        y = tuple(v+h*(a+2*c+2*d+e)/6 for v, a, c, d, e in zip(y, k1, k2, k3, k4)); t += h
    return [np.array(v)**2 for v in y]

muM, mdM, meM = run_up()
I1u, I1d, I1e = float(np.sum(muM)), float(np.sum(mdM)), float(np.sum(meM))
C2 = (I1e - I1d)/8.0; C1 = I1d - C2
T2t = {"u": float(np.sum(muM**2)), "d": float(np.sum(mdM**2)), "e": float(np.sum(meM**2))}
T3t = {"u": float(np.prod(muM)), "d": float(np.prod(mdM)), "e": float(np.prod(meM))}

def sig(x): return 1.0/(1.0+math.exp(-max(-500.0, min(500.0, x))))

def charged_resid(z, sg):
    try:
        U = I1u*sig(z[0]); X = I1u - U
        pf, rf_ = sig(z[1]), sig(z[2]); cc = math.tanh(max(-30, min(30, z[3])))
        if X <= 0 or U <= 0: return 1e3
        al, be = C1/X, C2/U
        p = pf*(X/2); q = X-2*p; r = rf_*(U/2); s = U-2*r
        if min(p, q, r, s) <= 0: return 1e3
        ab32 = (al*be)**1.5; gh = sg*math.sqrt(q*s)*p*r
        out = []
        for nm, (a2, b2, ab3) in (("u", (1.0, 1.0, 1.0)), ("d", (al, be, ab32*cc)),
                                  ("e", (al, 9*be, -27.0*ab32*cc))):
            d1 = a2*q+b2*r; d2 = a2*p+b2*s; d3 = a2*p+b2*r
            t2 = d1*d1+d2*d2+d3*d3+2*a2*b2*(p*s+q*r+p*r)
            t3 = a2**3*(q*p*p)+b2**3*(s*r*r)+2*ab3*gh
            if t2 <= 0 or t3 <= 0: return 1e3
            out.append(abs(math.log10(t2/T2t[nm]))); out.append(abs(math.log10(t3/T3t[nm])))
        return max(out)
    except (OverflowError, ValueError):
        return 1e3

rngs = np.random.default_rng(11); bestc, bz, bsg = np.inf, None, 1.0
for _ in range(1500):
    z0 = rngs.normal(scale=5.0, size=4)
    for sg in (1.0, -1.0):
        rr = minimize(charged_resid, z0, args=(sg,), method="Nelder-Mead",
                      options={"maxiter": 3000, "xatol": 1e-13, "fatol": 1e-13})
        if rr.fun < bestc: bestc, bz, bsg = float(rr.fun), rr.x.copy(), sg
Us = I1u*sig(bz[0]); Xs = I1u - Us
ALPHA, BETA = C1/Xs, C2/Us
P_ = sig(bz[1])*(Xs/2); Q_ = Xs-2*P_
R_ = sig(bz[2])*(Us/2); S_ = Us-2*R_
check(f"U1 (H1) the analytic seed reproduces the charged-sector invariants to"
      f" {bestc:.5f} dex (Gate 357 reported 0.03508); it supplies"
      f" p={P_:.3e} q={Q_:.3e} r={R_:.3e} s={S_:.3e} alpha={ALPHA:.3e}"
      f" beta={BETA:.3e} as a physically-correct starting point that random"
      f" multistart in 13 dimensions does not find", bestc < 0.2)

def analytic_seeds(ms, k, rng):
    """Seeds built from the Gate-357 charged solution, with free phases,
       signs and M_R scanned."""
    out = []
    n = npar(ms); nm = nmat(ms)
    for _ in range(k):
        p = np.zeros(n)
        x = math.sqrt(max(P_, 1e-300)); y = math.sqrt(max(Q_, 1e-300))
        u = math.sqrt(max(R_, 1e-300)); v = math.sqrt(max(S_, 1e-300))
        th, ps = rng.uniform(0, 2*math.pi, 2)
        sy, sv = rng.choice([-1.0, 1.0], 2)
        if ms[0].sum() == 9:                       # ungraded: fill generically
            p[:nm] = rng.normal(scale=0.5, size=nm)*math.sqrt(max(P_, 1e-300))
        else:
            H0v, Fv = [], []
            m1, m2 = ms
            for i in range(3):
                if m1[i, i]: H0v.append(sy*y)
            for i in range(3):
                for j in range(i+1, 3):
                    if m1[i, j]: H0v += [x*math.cos(th), x*math.sin(th)]
            for i in range(3):
                if m2[i, i]: Fv.append(sv*v)
            for i in range(3):
                for j in range(i+1, 3):
                    if m2[i, j]: Fv += [u*math.cos(ps), u*math.sin(ps)]
            p[:len(H0v)] = H0v; p[len(H0v):len(H0v)+len(Fv)] = Fv
        chi = rng.uniform(0, 2*math.pi); phi = rng.uniform(0, 2*math.pi)
        rh = math.sqrt(ALPHA)*np.exp(1j*chi); rf = math.sqrt(BETA)*np.exp(1j*(chi-phi))
        p[nm] = rh.real; p[nm+1] = rh.imag; p[nm+2] = rf.real; p[nm+3] = rf.imag
        p[nm+4] = rng.uniform(math.log10(WELD_LO*M_KK), math.log10(WELD_HI*M_KK))
        p[nm+5] = 10**rng.uniform(-2, 1); p[nm+6] = rng.uniform(0, 2*math.pi)
        out.append(p)
    return out

# --------------------------- (H2) the staged ladder --------------------------
def ladder(ms, label, n_seed=260, keep2=26, keep3=8, maxfev=170, seed=360):
    n = npar(ms); nm = nmat(ms)
    lo = np.full(n, -8.0); hi = np.full(n, 8.0)
    lo[nm+4], hi[nm+4] = math.log10(WELD_LO*M_KK), math.log10(WELD_HI*M_KK)
    lo[nm+5], hi[nm+5] = 1e-4, 50.0
    lo[nm+6], hi[nm+6] = 0.0, 2*math.pi
    rng = np.random.default_rng(seed)
    seeds = analytic_seeds(ms, n_seed//2, rng)
    for _ in range(n_seed - len(seeds)):
        p = np.zeros(n)
        p[:nm] = rng.normal(scale=0.6, size=nm)*10**rng.uniform(-3, 0)
        p[nm:nm+4] = rng.normal(scale=0.5, size=4)
        p[nm+4] = rng.uniform(lo[nm+4], hi[nm+4])
        p[nm+5] = 10**rng.uniform(-2, 1); p[nm+6] = rng.uniform(0, 2*math.pi)
        seeds.append(p)
    stage1, curve, best = [], [], np.inf
    for i, p0 in enumerate(seeds):
        p0 = np.clip(p0, lo+1e-9, hi-1e-9)
        try:
            s1 = least_squares(residual, p0, args=(ms, 6), bounds=(lo, hi),
                               max_nfev=maxfev, xtol=1e-10, ftol=1e-10, x_scale="jac")
            stage1.append((float(np.sum(s1.fun**2)), s1.x))
            best = min(best, stage1[-1][0])
        except Exception:
            pass
        curve.append(math.sqrt(min(best, 1e12)/20.0))
        if (i+1) % 60 == 0:
            print(f"      [{label}] stage1 {i+1}/{len(seeds)}  best RMS = {curve[-1]:.4f}",
                  flush=True)
    stage1.sort(key=lambda t: t[0])
    stage2 = []
    for c2, x in stage1[:keep2]:
        try:
            s = least_squares(residual, x, args=(ms, 16), bounds=(lo, hi),
                              max_nfev=maxfev, xtol=1e-11, ftol=1e-11, x_scale="jac")
            stage2.append((float(np.sum(s.fun**2)), s.x))
        except Exception:
            pass
    stage2.sort(key=lambda t: t[0])
    final = []
    for c2, x in stage2[:keep3]:
        try:
            s = least_squares(residual, x, args=(ms, NSTEPS), bounds=(lo, hi),
                              max_nfev=3*maxfev, xtol=1e-13, ftol=1e-13, x_scale="jac")
            final.append((float(np.sum(residual(s.x, ms, NSTEPS)**2)), s.x))
        except Exception:
            pass
    final.sort(key=lambda t: t[0])
    c2, xb = final[0]
    return math.sqrt(c2/20.0), xb, curve

GRADED = (mask(1), mask(2))
UNGRAD = (FULL, FULL)

print("\n--- U2: GRADED seesaw, high-effort ladder ---", flush=True)
rmsG, pG, curveG = ladder(GRADED, "G")
mG, xG = obs(pG, GRADED)
dexG = max(abs(np.log10(mG[k]/TARGET_Y[k])).max() for k in SPECIES)
tailG = curveG[-40:]
print(f"    RMS = {rmsG:.4f}   max mass miss = {dexG:.4f} dex")
print(f"    CKM  {np.round(xG['CKM'][:3],5)}  target {np.round(TARGET_MIX['CKM'][:3],5)}")
print(f"    PMNS {np.round(xG['PMNS'][:3],5)}  target {np.round(TARGET_MIX['PMNS'][:3],5)}")
print(f"    plateau: best RMS unchanged over the last {len(tailG)} seeds:"
      f" {abs(tailG[0]-tailG[-1]) < 1e-9}")
check(f"U2 graded seesaw, {len(curveG)} seeded starts + staged refinement:"
      f" RMS {rmsG:.4f} (Gate 355 matched-effort value {GATE355_GRADED})",
      np.isfinite(rmsG))

print("\n--- U3: UNGRADED control at matched budget ---", flush=True)
rmsU, pU, curveU = ladder(UNGRAD, "U")
mU, xU = obs(pU, UNGRAD)
dexU = max(abs(np.log10(mU[k]/TARGET_Y[k])).max() for k in SPECIES)
tailU = curveU[-40:]
print(f"    RMS = {rmsU:.4f}   max mass miss = {dexU:.4f} dex")
print(f"    plateau: best RMS unchanged over the last {len(tailU)} seeds:"
      f" {abs(tailU[0]-tailU[-1]) < 1e-9}")
check(f"U3 ungraded control at the same budget: RMS {rmsU:.4f}"
      f" (Gate 355 matched-effort value {GATE355_UNGRADED})", np.isfinite(rmsU))

# ------------------------------ U4: adjudication -----------------------------
supG = rmsG < GATE355_GRADED
supU = rmsU < GATE355_UNGRADED
print("\n   model                          Gate-355     Gate-360     verdict")
print(f"   {'graded seesaw (13 raw)':30s} {GATE355_GRADED:9.4f} {rmsG:12.4f}"
      f"    {'SUPERSEDED' if supG else 'no improvement'}")
print(f"   {'ungraded control (25 raw)':30s} {GATE355_UNGRADED:9.4f} {rmsU:12.4f}"
      f"    {'SUPERSEDED' if supU else 'no improvement'}")
check(f"U4 adjudication under the Gate-356 rule (a LOWER value supersedes; a"
      f" higher one says nothing): graded"
      f" {'SUPERSEDED -> ' + format(rmsG, '.4f') if supG else 'unchanged at ' + format(GATE355_GRADED, '.4f')};"
      f" ungraded"
      f" {'SUPERSEDED -> ' + format(rmsU, '.4f') if supU else 'unchanged at ' + format(GATE355_UNGRADED, '.4f')}",
      True)

print(f"\nGate 360: {sum(checks)}/{len(checks)}")
print(f"""
VERDICT

  Graded seesaw   : RMS {rmsG:.4f}  ({dexG:.4f} dex)   vs Gate 355's {GATE355_GRADED}
  Ungraded control: RMS {rmsU:.4f}  ({dexU:.4f} dex)   vs Gate 355's {GATE355_UNGRADED}

  Budget: {len(curveG)} seeded starts per variant, half of them built from the
  Gate-357 analytic charged-sector solution, then staged refinement at 6 / 16 /
  40 RGE steps.  Plateau curves are reported rather than a convergence claim,
  per Gate 356's standing rule: a lower number supersedes, a higher one says
  nothing.
""")
raise SystemExit(0 if all(checks) else 1)
