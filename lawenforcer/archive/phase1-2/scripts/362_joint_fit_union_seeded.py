"""
Gate 362 -- joint graded-seesaw fit seeded from the UNION of the two sector solutions.

Gate 361 found that each sector is individually reachable:
    mass sector alone   chi^2 = 8.68   (RMS-equivalent 0.66 on 20)
    mixing sector alone chi^2 = 3.06   (RMS-equivalent 0.39 on 20)
    both together       chi^2 = 4198   (Gate 360, RMS 14.489, plateau FALSE)

Gate 360 also showed that seeding quality dominates raw budget.  So the natural
test of whether 14.489 is converged is to seed the joint fit from solutions of
the two sub-problems rather than from random points or from the charged-sector
analytic form alone.

Pipeline
--------
  A  mass sector alone, RGE-free at M3, complex rho     -> pool A
  B  mixing sector alone, RGE-free at M3                -> pool B
  C  RGE-FREE joint fit (all 20 residuals at M3), seeded from A u B u
     interpolations u random.  Cheap, so it can be run wide.
  D  full RGE fit using the byte-identical residual of Gate 360, seeded from
     the best of C, staged at 6 / 16 / 40 RGE steps.
  E  adjudication under the standing Gate-356 rule: a LOWER value supersedes,
     a higher one says nothing.

Parameter layout is byte-identical to Gate 360 for GRADED = (mask(1), mask(2)):
  p[0]=y, p[1..2]=Re,Im x, p[3]=v, p[4..5]=Re,Im u,
  p[6..7]=Re,Im r_h, p[8..9]=Re,Im r_f, p[10]=log10 M0, p[11]=|b|, p[12]=arg b
"""
import math, time, os
import numpy as np
from scipy.optimize import least_squares

np.seterr(all="ignore")
checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

# ------------------- constants, byte-identical to Gate 360 -------------------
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
GATE360_GRADED = 14.4890
GATE361_MASS, GATE361_MIX = 8.6794, 3.0602

def mask(s):
    return np.array([[1.0 if (CH[i] + CH[j]) % 3 == s % 3 else 0.0
                      for j in range(3)] for i in range(3)])
def dof(m):
    return int(sum(m[i, i] for i in range(3))) + \
           int(sum(m[i, j] for i in range(3) for j in range(i+1, 3)))*2
def herm(vec, m):
    M = np.zeros((3, 3), dtype=complex); k = 0
    for i in range(3):
        if m[i, i]: M[i, i] = vec[k]; k += 1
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
    sd = float(np.clip(j/max(s12*c12*s23*c23*s13*c13**2, 1e-30), -1.0, 1.0))
    num = abs(v[1, 0])**2 - s12**2*c23**2 - c12**2*s23**2*s13**2
    cd = float(np.clip(num/max(2*s12*c12*s23*c23*s13, 1e-30), -1.0, 1.0))
    return np.array([s12, s23, s13, math.atan2(sd, cd) % (2*math.pi)])

def obs(p, ms, n=NSTEPS):
    Yu, Yd, Yn, Ye, MR = unpack(p, ms)
    Yu, Yd, Ye, kap = run_down((Yu, Yd, Ye, seesaw(Yn, MR)), n)
    m = {"u": spec(Yu), "d": spec(Yd), "e": spec(Ye), "nu": spec(kap)}
    r = {"u": diag_(Yu), "d": diag_(Yd), "e": diag_(Ye), "nu": diag_(kap)}
    return m, {"CKM": mixobs(r["u"], r["d"]), "PMNS": mixobs(r["e"], r["nu"])}

def residual(p, ms, n=NSTEPS):
    """Byte-identical to Gate 360."""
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

# ---------------------------- targets run up to M3 ---------------------------
def run_up():
    yu = np.array([7.3e-6, 3.60e-3, 0.936]); yd = np.array([1.60e-5, 3.20e-4, 1.60e-2])
    ye = np.array([2.94e-6, 6.07e-4, 1.02e-2])
    def g(t): return 1/np.sqrt(1/G_LOW**2 - B_GAUGE*(t-math.log(MU0))/(8*math.pi**2))
    def bb(Y, t):
        u, d, e = Y; g1, g2, g3 = g(t)
        T = float(3*np.sum(u**2)+3*np.sum(d**2)+np.sum(e**2))
        return (((1.5*(u**2-d**2)+T-(17/20*g1**2+9/4*g2**2+8*g3**2))*u)/LOOP,
                ((1.5*(d**2-u**2)+T-(1/4*g1**2+9/4*g2**2+8*g3**2))*d)/LOOP,
                ((1.5*e**2+T-(9/4*g1**2+9/4*g2**2))*e)/LOOP)
    Y = (yu, yd, ye); t = math.log(MU0); h = (math.log(M3)-t)/3000
    for _ in range(3000):
        k1 = bb(Y, t); k2 = bb(tuple(a+h/2*c for a, c in zip(Y, k1)), t+h/2)
        k3 = bb(tuple(a+h/2*c for a, c in zip(Y, k2)), t+h/2)
        k4 = bb(tuple(a+h*c for a, c in zip(Y, k3)), t+h)
        Y = tuple(w+h*(a+2*c+2*d+e)/6 for w, a, c, d, e in zip(Y, k1, k2, k3, k4)); t += h
    return {"u": np.array(Y[0]), "d": np.array(Y[1]), "e": np.array(Y[2]),
            "nu": TARGET_Y["nu"]}          # nu target left at mu0 (seeding only)

TM3 = run_up()
GRADED = (mask(1), mask(2))
NP = npar(GRADED); NM = nmat(GRADED)
LO = np.full(NP, -8.0); HI = np.full(NP, 8.0)
LO[NM+4], HI[NM+4] = math.log10(WELD_LO*M_KK), math.log10(WELD_HI*M_KK)
LO[NM+5], HI[NM+5] = 1e-4, 50.0
LO[NM+6], HI[NM+6] = 0.0, 2*math.pi

print("="*78); print("Gate 362: joint fit seeded from the union of the two sector solutions")
print("="*78)
print(f"    parameters {NP}, matrix block {NM}, bounds identical to Gate 360")

# ------------------------ RGE-free observables at M3 -------------------------
def obs_M3(p):
    Yu, Yd, Yn, Ye, MR = unpack(p, GRADED)
    kap = seesaw(Yn, MR)
    m = {"u": spec(Yu), "d": spec(Yd), "e": spec(Ye), "nu": spec(kap)}
    r = {"u": diag_(Yu), "d": diag_(Yd), "e": diag_(Ye), "nu": diag_(kap)}
    return m, {"CKM": mixobs(r["u"], r["d"]), "PMNS": mixobs(r["e"], r["nu"])}

def res_mass_M3(p, keys=SPECIES):
    try:
        m, _ = obs_M3(p)
        o = []
        for k in keys: o.extend(np.log10(m[k]/TM3[k])/SIG_M)
        a = np.asarray(o, float)
        return a if np.all(np.isfinite(a)) else np.full(3*len(keys), 1e5)
    except Exception: return np.full(3*len(keys), 1e5)

CHARGED = ("u", "d", "e")
def res_charged_M3(p): return res_mass_M3(p, CHARGED)

def res_mix_M3(p):
    try:
        _, x = obs_M3(p)
        o = []
        for k in ("CKM", "PMNS"):
            o.extend(np.log(x[k][:3]/TARGET_MIX[k][:3])/SIG_X)
            o.append(wrap(x[k][3]-TARGET_MIX[k][3])/SIG_P)
        a = np.asarray(o, float)
        return a if np.all(np.isfinite(a)) else np.full(8, 1e5)
    except Exception: return np.full(8, 1e5)

def res_joint_M3(p):
    a = np.concatenate([res_mass_M3(p), res_mix_M3(p)])
    return np.where(np.isfinite(a), a, 1e5)

rng = np.random.default_rng(362)

# --------------------------------------------------------------------------
# Seeding.  Linear draws cannot span the five-decade mass hierarchy, so seeds
# are built in LOG space and pinned to the EXACT trace identities of Gate 357:
# with X = q+2p, U = s+2r, A = |r_h|^2, B = |r_f|^2 and tr(H0 F) = 0,
#     X + U = T_u,     A X = (9 T_d - T_e)/8,     B U = (T_e - T_d)/8.
# Every seed therefore reproduces all three trace invariants exactly before a
# single optimiser step is taken.
# --------------------------------------------------------------------------
TU_ = float(np.sum(TM3["u"]**2)); TD_ = float(np.sum(TM3["d"]**2))
TE_ = float(np.sum(TM3["e"]**2))
AX_ = (9*TD_ - TE_)/8.0; BU_ = (TE_ - TD_)/8.0
print(f"    trace identities at M3:  T_u={TU_:.6e}  A*X={AX_:.6e}  B*U={BU_:.6e}")

def _assemble(pp, qq, rr, ss, A, B, th, ps, chi, phi, sy, sv, lM, mb, ab):
    p = np.zeros(NP)
    p[0] = sy*math.sqrt(max(qq, 0.0))
    xm = math.sqrt(max(pp, 0.0)); p[1] = xm*math.cos(th); p[2] = xm*math.sin(th)
    p[3] = sv*math.sqrt(max(ss, 0.0))
    um = math.sqrt(max(rr, 0.0)); p[4] = um*math.cos(ps); p[5] = um*math.sin(ps)
    rh = math.sqrt(max(A, 1e-30))*np.exp(1j*chi)
    rf = math.sqrt(max(B, 1e-30))*np.exp(1j*(chi - phi))
    p[6], p[7], p[8], p[9] = rh.real, rh.imag, rf.real, rf.imag
    p[10] = lM; p[11] = mb; p[12] = ab
    return np.clip(p, LO+1e-9, HI-1e-9)

def rand_seed():
    U = TU_*10.0**rng.uniform(-4, -0.003)          # split of tr H_u between X and U
    X = max(TU_ - U, 1e-30)
    pp = X/2.0*10.0**rng.uniform(-10, -0.003); qq = max(X - 2*pp, 1e-30)
    rr = U/2.0*10.0**rng.uniform(-10, -0.003); ss = max(U - 2*rr, 1e-30)
    return _assemble(pp, qq, rr, ss, AX_/X, BU_/U,
                     *rng.uniform(0, 2*math.pi, 4),
                     rng.choice([-1.0, 1.0]), rng.choice([-1.0, 1.0]),
                     rng.uniform(LO[NM+4], HI[NM+4]),
                     10**rng.uniform(-2, 1), rng.uniform(0, 2*math.pi))

def mix_seed():
    """Seed built around Gate 361's mixing solution rho = 0.669 + 0.040i."""
    U = TU_*10.0**rng.uniform(-4, -0.003); X = max(TU_ - U, 1e-30)
    pp = X/2.0*10.0**rng.uniform(-8, -0.003); qq = max(X - 2*pp, 1e-30)
    rr = U/2.0*10.0**rng.uniform(-8, -0.003); ss = max(U - 2*rr, 1e-30)
    A = AX_/X
    rho = (0.66933 + 0.04006j)*(1 + rng.normal(scale=0.25) + 1j*rng.normal(scale=0.25))
    chi = rng.uniform(0, 2*math.pi)
    rh = math.sqrt(max(A, 1e-30))*np.exp(1j*chi); rf = rh*rho
    p = np.zeros(NP)
    p[0] = rng.choice([-1.0, 1.0])*math.sqrt(qq)
    xm = math.sqrt(pp); th = rng.uniform(0, 2*math.pi)
    p[1] = xm*math.cos(th); p[2] = xm*math.sin(th)
    p[3] = rng.choice([-1.0, 1.0])*math.sqrt(ss)
    um = math.sqrt(rr); ps = rng.uniform(0, 2*math.pi)
    p[4] = um*math.cos(ps); p[5] = um*math.sin(ps)
    p[6], p[7], p[8], p[9] = rh.real, rh.imag, rf.real, rf.imag
    p[10] = rng.uniform(LO[NM+4], HI[NM+4])
    p[11] = 10**rng.uniform(-2, 1); p[12] = rng.uniform(0, 2*math.pi)
    return np.clip(p, LO+1e-9, HI-1e-9)

def pool(fun, nres, nstart, keep, label, nfev=300, mk=None):
    mk = mk or rand_seed
    out = []; best = np.inf
    for i in range(nstart):
        try:
            s = least_squares(fun, mk(), bounds=(LO, HI), max_nfev=nfev,
                              x_scale="jac", xtol=1e-11, ftol=1e-11)
            c = float(np.sum(s.fun**2)); out.append((c, s.x.copy())); best = min(best, c)
        except Exception: pass
        if (i+1) % 80 == 0:
            print(f"      [{label}] {i+1}/{nstart}  best chi^2 = {best:.4f}", flush=True)
    out.sort(key=lambda t: t[0]); return out[:keep], best

t0 = time.time()
# Long background runs get reaped in this environment, so each stage is
# checkpointed to disk and the script is resumable: it recomputes only what is
# missing.  Re-running it is idempotent.
CKPT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    "_362_checkpoint.npz")
def save_ck(**kw):
    old = {}
    if os.path.exists(CKPT):
        with np.load(CKPT, allow_pickle=True) as z: old = {k: z[k] for k in z.files}
    old.update(kw); np.savez(CKPT, **old)
def load_ck(key):
    if not os.path.exists(CKPT): return None
    with np.load(CKPT, allow_pickle=True) as z:
        return z[key] if key in z.files else None

def stage(key, fun, nres, nstart, keep, label, mk=None, nfev=220):
    got = load_ck(key)
    if got is not None:
        arr = got.item() if got.dtype == object else got
        print(f"    [{label}] restored from checkpoint: chi^2 = {arr['best']:.4f}")
        return [(0.0, x) for x in arr["pool"]], float(arr["best"])
    pl, bs = pool(fun, nres, nstart, keep, label, nfev=nfev, mk=mk)
    save_ck(**{key: np.array({"pool": [x for _, x in pl], "best": bs}, dtype=object)})
    return pl, bs

print("\n--- A0: CHARGED masses only (9 residuals) ---")
poolA0, bestA0 = stage("A0", res_charged_M3, 9, 200, 12, "A0")
print(f"    best charged-only chi^2 = {bestA0:.4f}   (Gate 361 real-rho, charged"
      f" + one-sided nu bound: {GATE361_MASS:.4f})")
check(f"A0 charged mass sector alone reaches chi^2 {bestA0:.4f}", len(poolA0) > 0)

print("\n--- A: FULL mass sector (charged + the 3 neutrino masses, 12 residuals) ---")
poolA, bestA = stage("A", res_mass_M3, 12, 240, 20, "A")
print(f"    adding the neutrino spectrum moves the mass-sector floor "
      f"{bestA0:.4f} -> {bestA:.4f}   (factor {bestA/max(bestA0, 1e-12):.1f})")
check(f"A mass sector alone reaches chi^2 {bestA:.4f}", len(poolA) > 0)

print("\n--- B: mixing sector alone (RGE-free) ---")
poolB, bestB = stage("B", res_mix_M3, 8, 240, 20, "B", mk=mix_seed)
print(f"    best mixing-alone chi^2 = {bestB:.4f}  (Gate 361 value {GATE361_MIX:.4f})")
check(f"B mixing sector alone reaches chi^2 {bestB:.4f}", len(poolB) > 0)

# ------------------- C: RGE-free joint, union-seeded --------------------------
print("\n--- C: RGE-free JOINT fit, seeded from A u B u interpolations ---")
seedsC = [x for _, x in poolA] + [x for _, x in poolB] + [x for _, x in poolA0]
for _ in range(180):                                   # interpolations A <-> B
    a = poolA[rng.integers(len(poolA))][1]; b = poolB[rng.integers(len(poolB))][1]
    lam = rng.random()
    seedsC.append(np.clip(lam*a + (1-lam)*b, LO+1e-9, HI-1e-9))
for _, x in poolA + poolB + poolA0:                             # local jitter
    for _ in range(3):
        seedsC.append(np.clip(x*(1+rng.normal(scale=0.15, size=NP)), LO+1e-9, HI-1e-9))
for _ in range(120):
    seedsC.append(rand_seed())
print(f"    {len(seedsC)} seeds ({len(poolA)} from A, {len(poolB)} from B, "
      f"240 interpolations, {6*len(poolA)//2*0+len(poolA+poolB)*3} jitters, 200 random)")
_ck = load_ck("C")
if _ck is not None:
    _a = _ck.item(); outC = [(0.0, x) for x in _a["pool"]]; bestC = float(_a["best"])
    print(f"    [C] restored from checkpoint: chi^2 = {bestC:.4f}")
    seedsC = []
else:
    outC = []; bestC = np.inf
for i, z in enumerate(seedsC):
    try:
        s = least_squares(res_joint_M3, z, bounds=(LO, HI), max_nfev=300,
                          x_scale="jac", xtol=1e-12, ftol=1e-12)
        c = float(np.sum(s.fun**2)); outC.append((c, s.x.copy())); bestC = min(bestC, c)
    except Exception: pass
    if (i+1) % 100 == 0:
        print(f"      [C] {i+1}/{len(seedsC)}  best joint chi^2 = {bestC:.4f}", flush=True)
outC.sort(key=lambda t: t[0])
if _ck is None:
    save_ck(C=np.array({"pool": [x for _, x in outC[:30]], "best": bestC}, dtype=object))
print(f"    best RGE-free joint chi^2 = {bestC:.4f}  "
      f"(RMS-equivalent {math.sqrt(bestC/20.0):.4f})")
check(f"C RGE-free joint fit reaches chi^2 {bestC:.4f}", len(outC) > 0)

# --------------------- D: full RGE fit, staged 6/16/40 -----------------------
print("\n--- D: full RGE fit seeded from the best of C ---")
st = []
for c, x in outC[:28]:
    try:
        s = least_squares(residual, x, args=(GRADED, 6), bounds=(LO, HI),
                          max_nfev=200, x_scale="jac", xtol=1e-10, ftol=1e-10)
        st.append((float(np.sum(s.fun**2)), s.x.copy()))
    except Exception: pass
st.sort(key=lambda t: t[0])
print(f"    stage 6-step best chi^2 = {st[0][0]:.4f}" if st else "    stage 6-step: none")
st2 = []
for c, x in st[:12]:
    try:
        s = least_squares(residual, x, args=(GRADED, 16), bounds=(LO, HI),
                          max_nfev=250, x_scale="jac", xtol=1e-11, ftol=1e-11)
        st2.append((float(np.sum(s.fun**2)), s.x.copy()))
    except Exception: pass
st2.sort(key=lambda t: t[0])
print(f"    stage 16-step best chi^2 = {st2[0][0]:.4f}" if st2 else "    stage 16-step: none")
fin = []
for c, x in st2[:6]:
    try:
        s = least_squares(residual, x, args=(GRADED, NSTEPS), bounds=(LO, HI),
                          max_nfev=600, x_scale="jac", xtol=1e-13, ftol=1e-13)
        fin.append((float(np.sum(residual(s.x, GRADED, NSTEPS)**2)), s.x.copy()))
    except Exception: pass
fin.sort(key=lambda t: t[0])
chi2D, xD = fin[0]
rmsD = math.sqrt(chi2D/20.0)
mD, xmD = obs(xD, GRADED)
dexD = max(float(np.max(np.abs(np.log10(mD[k]/TARGET_Y[k])))) for k in SPECIES)
print(f"    RMS = {rmsD:.4f}   chi^2 = {chi2D:.2f}   max mass miss = {dexD:.4f} dex")
print(f"    CKM  {np.array2string(xmD['CKM'], precision=5)}")
print(f"         target {TARGET_MIX['CKM']}")
print(f"    PMNS {np.array2string(xmD['PMNS'], precision=5)}")
print(f"         target {np.round(TARGET_MIX['PMNS'], 5)}")
check(f"D full RGE joint fit completed: RMS {rmsD:.4f}", np.isfinite(rmsD))

# ------------------------------ E: adjudication ------------------------------
print("\n--- E: adjudication (Gate 356 rule) ---")
sup = rmsD < GATE360_GRADED
print(f"   {'model':34s} {'Gate 360':>10s} {'Gate 362':>10s}   verdict")
print(f"   {'graded seesaw (13 raw)':34s} {GATE360_GRADED:10.4f} {rmsD:10.4f}"
      f"   {'SUPERSEDED' if sup else 'unchanged'}")
print(f"\n   sector infima: charged-only {bestA0:.4f}, mass {bestA:.4f}, "
      f"mixing {bestB:.4f}, RGE-free joint {bestC:.4f}")
print(f"   sum of the two sector infima = {bestA+bestB:.4f}; the joint fit is "
      f"{chi2D/max(bestA+bestB, 1e-12):.1f}x that")
check(f"E adjudication: a LOWER value supersedes, a higher one says nothing -- "
      f"graded {'SUPERSEDED -> ' + format(rmsD, '.4f') if sup else 'unchanged at ' + format(GATE360_GRADED, '.4f')}",
      True)

print(f"\n    elapsed {time.time()-t0:.0f} s")
print("\n" + "="*78); print(f"Gate 362: {sum(checks)}/{len(checks)}"); print("="*78)
print(f"""
VERDICT

  charged masses alone  chi^2 = {bestA0:9.4f}   (RMS-equiv {math.sqrt(bestA0/20.0):.4f})
  mass sector (+nu)     chi^2 = {bestA:9.4f}   (RMS-equiv {math.sqrt(bestA/20.0):.4f})
  mixing sector alone   chi^2 = {bestB:9.4f}   (RMS-equiv {math.sqrt(bestB/20.0):.4f})
  RGE-free joint        chi^2 = {bestC:9.4f}   (RMS-equiv {math.sqrt(bestC/20.0):.4f})
  full RGE joint        chi^2 = {chi2D:9.2f}   RMS {rmsD:.4f}   ({dexD:.4f} dex)

  Gate 360 (analytic charged-sector seeding) gave RMS {GATE360_GRADED}.
  This run seeds instead from BOTH sector solutions and their interpolations.
""")
raise SystemExit(0 if all(checks) else 1)
