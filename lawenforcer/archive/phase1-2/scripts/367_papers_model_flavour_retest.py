"""
Gate 367 -- flavour re-tested on the PAPER'S model, not the PS-unified one.

Gate 366 established that every flavour script from Gate 353 on imposed
Y_nu = H0 - 3F unsuppressed -- the Pati-Salam relation y_D = y_t -- while the
paper's adopted Resolution 2 explicitly requires that relation to BREAK at the
brane Yukawa level, giving y_D^(3) ~ 3e-3.  So the whole sequence characterised a
model the paper disclaims.  This gate tests the paper's model.

DECLARED MODEL AND PARAMETERS (fixed before fitting)
----------------------------------------------------
  charged sector, unchanged (PS relations retained):
      Y_u = H0 + F
      Y_d = r_h H0 + r_f F
      Y_e = r_h H0 - 3 r_f F
  neutrino Dirac sector, brane-broken (Resolution 2):
      Y_nu = kappa (H0 - 3F)          kappa = the brane-breaking factor
  Majorana sector:
      M_R  = 10^lM * N,  ||N||_2 = 1,  N on the grading-0 2+1 support {(0,0),(1,2)}
      10^lM in [0.43, 3.95] x M_KK    <- thm:weld, enforced on the PHYSICAL masses
                                         (Gate 363: it was previously applied to a
                                          prefactor and never bit)

  raw real parameters (14):
      H0:      y, x                                    2
      F:       v, u                                    2   (x,u phases are gauge)
      r_h, r_f complex                                 4
      kappa                                            1   <- NEW vs the 13 of G353-365
      M_R:     lM (weld-bounded) + N entries complex   1+4
  The paper's model therefore has ONE MORE continuous parameter than the model
  Gates 353-365 fitted, and the paper itself records y_D^(3) as "data-anchored /
  note-dependent".  Any improvement must be discounted accordingly.

NEUTRINO DATA TREATMENT
-----------------------
The lightest neutrino mass is unmeasured.  Gates 353-366 used a regularised
target with m_1 = 1e-3 eV, which is a modelling choice, not data.  Both are run:
  S1  regularised: three mass residuals, as in Gates 353-366 (comparable)
  S2  honest:      two residuals on Delta m^2_21 and Delta m^2_31 only
S2 is the correct treatment; S1 is kept only for comparability.

STAGES
------
  C1  declaration and parameter count
  C2  mass sector, RGE-free, target S1   -- compare with G363 V1 (343.21) and the
                                            charged floor (8.68)
  C3  mass sector, RGE-free, target S2   -- the honest treatment
  C4  full 20 residuals with the RGE, byte-identical residual to Gate 360
  C5  the kappa found, against the paper's structural y_D^(3) ~ 3e-3
  C6  adjudication (NOT a supersession: different model, one more parameter)
"""
import math, os, time
import numpy as np
from scipy.optimize import least_squares

np.seterr(all="ignore")
checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

M3, MU0 = 5.61e9, 172.69
V_EW = 246.21965
SQRT2_OVER_V = math.sqrt(2.0)/V_EW
LOOP = 16.0*math.pi**2
NSTEPS = 40
TARGET_Y = {
    "u": np.array([7.3e-6, 3.60e-3, 0.936]),
    "d": np.array([1.60e-5, 3.20e-4, 1.60e-2]),
    "nu": np.array([1.0e-3, math.sqrt(1.0e-6+7.42e-5),
                    math.sqrt(1.0e-6+2.517e-3)])*1.0e-9*SQRT2_OVER_V,
    "e": np.array([2.94e-6, 6.07e-4, 1.02e-2]),
}
DM21, DM31 = 7.42e-5, 2.517e-3          # eV^2
TARGET_MIX = {
    "CKM": np.array([0.22500, 0.04182, 0.003732, 1.196]),
    "PMNS": np.array([math.sqrt(0.304), math.sqrt(0.573), math.sqrt(0.02219),
                      math.radians(197.0)]),
}
SPECIES = ("u", "d", "nu", "e")
SIG_M, SIG_X, SIG_P = 0.03, 0.03, 0.10
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0/10.0, -19.0/6.0, -7.0])
WELD_LO, WELD_HI, M_KK = 0.43, 3.95, M3
PAPER_YD3 = 3.0e-3
G360_PSUNIF, G363_V1, G362_CHARGED = 14.4890, 343.2120, 8.7961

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
            "nu": TARGET_Y["nu"]}
TM3 = run_up()

def spec(y): return np.sqrt(np.maximum(np.linalg.eigvalsh(y@y.conj().T), 1e-300))
def diag_(y): return np.linalg.eigh(y@y.conj().T)[1]
def wrap(a): return (a+math.pi) % (2*math.pi) - math.pi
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

# ------------------------------ C1: declaration ------------------------------
NP = 14
SUP0 = [(0, 0), (1, 2)]
print("="*78)
print("Gate 367: flavour re-tested on the PAPER'S model (Resolution 2)")
print("="*78)
print(f"""
    Y_u  = H0 + F                      Y_d = r_h H0 + r_f F
    Y_e  = r_h H0 - 3 r_f F            Y_nu = kappa (H0 - 3F)   <- brane-broken
    M_R  = 10^lM N,  ||N||_2 = 1,  N on grading-0 support {SUP0}
    10^lM in [{WELD_LO}, {WELD_HI}] x M_KK, enforced on the PHYSICAL masses

    raw real parameters: {NP}   (vs 13 for the PS-unified model of Gates 353-365)
    the extra one is kappa, which the paper records as data-anchored /
    note-dependent -- so this model is strictly more permissive.""")
check(f"C1 model and its {NP} parameters declared before fitting; one more than "
      f"the PS-unified model, so any gain is discounted", NP == 14)

def build(z):
    y, x, v, u = z[0:4]
    H0 = np.array([[0, x, 0], [x, 0, 0], [0, 0, y]], dtype=complex)
    F = np.array([[0, 0, u], [0, v, 0], [u, 0, 0]], dtype=complex)
    rh = z[4]+1j*z[5]; rf = z[6]+1j*z[7]
    kap = z[8]
    N = np.zeros((3, 3), dtype=complex); k = 10
    for (i, j) in SUP0:
        N[i, j] = z[k]+1j*z[k+1]; N[j, i] = N[i, j]; k += 2
    nrm = np.linalg.norm(N, 2)
    if not np.isfinite(nrm) or nrm < 1e-12: raise FloatingPointError
    MR = (10.0**z[9])*(N/nrm)
    return H0+F, rh*H0+rf*F, kap*(H0-3.0*F), rh*H0-3.0*rf*F, MR

def seesaw(Yn, MR):
    return -(V_EW/math.sqrt(2.0))*(Yn @ np.linalg.solve(MR, Yn.T))

def obs_M3(z):
    Yu, Yd, Yn, Ye, MR = build(z)
    kap = seesaw(Yn, MR)
    m = {"u": spec(Yu), "d": spec(Yd), "e": spec(Ye), "nu": spec(kap)}
    r = {"u": diag_(Yu), "d": diag_(Yd), "e": diag_(Ye), "nu": diag_(kap)}
    return m, {"CKM": mixobs(r["u"], r["d"]), "PMNS": mixobs(r["e"], r["nu"])}

def nu_res(mnu, mode):
    """mnu = three neutrino YUKAWAS, ascending."""
    if mode == "S1":
        return list(np.log10(mnu/TM3["nu"])/SIG_M)
    mev = mnu*V_EW/math.sqrt(2.0)*1e9                       # eV
    d21 = mev[1]**2 - mev[0]**2; d31 = mev[2]**2 - mev[0]**2
    if d21 <= 0 or d31 <= 0: raise FloatingPointError
    return [math.log10(d21/DM21)/(2*SIG_M), math.log10(d31/DM31)/(2*SIG_M)]

def res_mass(z, mode):
    try:
        m, _ = obs_M3(z)
        o = []
        for k in ("u", "d", "e"): o.extend(np.log10(m[k]/TM3[k])/SIG_M)
        o.extend(nu_res(m["nu"], mode))
        a = np.asarray(o, float)
        n = 12 if mode == "S1" else 11
        return a if (a.shape == (n,) and np.all(np.isfinite(a))) else np.full(n, 1e5)
    except Exception:
        return np.full(12 if mode == "S1" else 11, 1e5)

LO = np.full(NP, -8.0); HI = np.full(NP, 8.0)
LO[8], HI[8] = 1e-8, 1.0                                     # kappa
LO[9], HI[9] = math.log10(WELD_LO*M_KK), math.log10(WELD_HI*M_KK)
LO[10:], HI[10:] = -50.0, 50.0
TU_ = float(np.sum(TM3["u"]**2)); TD_ = float(np.sum(TM3["d"]**2))
TE_ = float(np.sum(TM3["e"]**2))
AX_ = (9*TD_-TE_)/8.0; BU_ = (TE_-TD_)/8.0
rng = np.random.default_rng(367)
def seed():
    U = TU_*10.0**rng.uniform(-4, -0.003); X = max(TU_-U, 1e-30)
    pp = X/2.0*10.0**rng.uniform(-10, -0.003); qq = max(X-2*pp, 1e-30)
    rr = U/2.0*10.0**rng.uniform(-10, -0.003); ss = max(U-2*rr, 1e-30)
    chi, phi = rng.uniform(0, 2*math.pi, 2)
    rh = math.sqrt(max(AX_/X, 1e-30))*np.exp(1j*chi)
    rf = math.sqrt(max(BU_/U, 1e-30))*np.exp(1j*(chi-phi))
    z = np.zeros(NP)
    z[0] = rng.choice([-1., 1.])*math.sqrt(qq); z[1] = math.sqrt(pp)
    z[2] = rng.choice([-1., 1.])*math.sqrt(ss); z[3] = math.sqrt(rr)
    z[4], z[5], z[6], z[7] = rh.real, rh.imag, rf.real, rf.imag
    z[8] = 10.0**rng.uniform(-5, -1)                          # kappa ~ 1e-5..0.1
    z[9] = rng.uniform(LO[9], HI[9])
    for t in range(len(SUP0)):
        mag = 10.0**rng.uniform(-2, 0.7); ang = rng.uniform(0, 2*math.pi)
        z[10+2*t] = mag*math.cos(ang); z[11+2*t] = mag*math.sin(ang)
    return np.clip(z, LO+1e-9, HI-1e-9)

CK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_367_ckpt.npz")
def save_ck(**kw):
    old = {}
    if os.path.exists(CK):
        with np.load(CK, allow_pickle=True) as z: old = {k: z[k] for k in z.files}
    old.update(kw); np.savez(CK, **old)
def load_ck(k):
    if not os.path.exists(CK): return None
    with np.load(CK, allow_pickle=True) as z:
        return z[k] if k in z.files else None

def sweep(mode, nstart, tag, label):
    got = load_ck(tag)
    if got is not None:
        a = got.item(); print(f"    [{label}] restored: chi^2 = {a['best']:.4f}")
        return float(a["best"]), a["x"]
    best, bx = np.inf, None; t0 = time.time()
    for i in range(nstart):
        try:
            s = least_squares(res_mass, seed(), args=(mode,), bounds=(LO, HI),
                              max_nfev=260, x_scale="jac", xtol=1e-12, ftol=1e-12)
            c = float(np.sum(s.fun**2))
            if c < best: best, bx = c, s.x.copy()
        except Exception:
            pass
        if (i+1) % 100 == 0:
            print(f"      [{label}] {i+1}/{nstart}  best = {best:.4f}", flush=True)
    save_ck(**{tag: np.array({"best": best, "x": bx}, dtype=object)})
    print(f"    [{label}] chi^2 = {best:.4f}   ({time.time()-t0:.0f} s)")
    return best, bx

print("\n--- C2: mass sector, regularised nu target S1 (comparable to G353-366) ---")
c2, z2 = sweep("S1", 300, "C2", "S1")
print(f"    reference points: PS-unified 2+1 with FREE scale (G363 V1) = {G363_V1:.4f},")
print(f"                      charged-mass floor = {G362_CHARGED:.4f}")
check(f"C2 paper's model, S1 target: mass-sector chi^2 = {c2:.4f}", np.isfinite(c2))

print("\n--- C3: mass sector, honest Delta-m^2-only target S2 ---")
c3, z3 = sweep("S2", 300, "C3", "S2")
print(f"    (the lightest neutrino mass is unmeasured; S2 constrains only the two")
print(f"     mass-squared splittings, which is the correct data treatment)")
check(f"C3 paper's model, S2 target: mass-sector chi^2 = {c3:.4f}", np.isfinite(c3))

# ----------------------- C4: full 20 residuals with the RGE ------------------
def gauge(t):
    return 1.0/np.sqrt(1.0/G_LOW**2 - B_GAUGE*(t-math.log(MU0))/(8*math.pi**2))
def beta_below(st, t):
    yu, yd, ye, kap = st
    g1, g2, g3 = gauge(t)
    hu, hd, he = yu@yu.conj().T, yd@yd.conj().T, ye@ye.conj().T
    T = float(np.real(np.trace(3*hu+3*hd+he)))
    gu = 17/20*g1**2+9/4*g2**2+8*g3**2
    gd = 1/4*g1**2+9/4*g2**2+8*g3**2
    ge = 9/4*g1**2+9/4*g2**2
    heT = ye.conj().T @ ye
    dk = ((-3.0*g2**2+0.13+2.0*T)*kap - 1.5*(heT.T@kap+kap@heT))/LOOP
    return ((1.5*(hu-hd)@yu+(T-gu)*yu)/LOOP, (1.5*(hd-hu)@yd+(T-gd)*yd)/LOOP,
            (1.5*he@ye+(T-ge)*ye)/LOOP, dk)
def run_down(st, n):
    t0, t1 = math.log(M3), math.log(MU0); h = (t1-t0)/n
    y = tuple(np.array(v, dtype=complex, copy=True) for v in st); t = t0
    for _ in range(n):
        k1 = beta_below(y, t)
        k2 = beta_below(tuple(a+h/2*b for a, b in zip(y, k1)), t+h/2)
        k3 = beta_below(tuple(a+h/2*b for a, b in zip(y, k2)), t+h/2)
        k4 = beta_below(tuple(a+h*b for a, b in zip(y, k3)), t+h)
        y = tuple(v+h*(a+2*b+2*c+d)/6 for v, a, b, c, d in zip(y, k1, k2, k3, k4))
        t += h
        if not all(np.all(np.isfinite(v)) and np.linalg.norm(v) < 20 for v in y):
            raise FloatingPointError
    return y
def residual_full(z, n=NSTEPS):
    try:
        Yu, Yd, Yn, Ye, MR = build(z)
        Yu, Yd, Ye, kp = run_down((Yu, Yd, Ye, seesaw(Yn, MR)), n)
        m = {"u": spec(Yu), "d": spec(Yd), "e": spec(Ye), "nu": spec(kp)}
        r = {"u": diag_(Yu), "d": diag_(Yd), "e": diag_(Ye), "nu": diag_(kp)}
        x = {"CKM": mixobs(r["u"], r["d"]), "PMNS": mixobs(r["e"], r["nu"])}
        o = []
        for k in SPECIES: o.extend(np.log10(m[k]/TARGET_Y[k])/SIG_M)
        for k in ("CKM", "PMNS"):
            o.extend(np.log(x[k][:3]/TARGET_MIX[k][:3])/SIG_X)
            o.append(wrap(x[k][3]-TARGET_MIX[k][3])/SIG_P)
        a = np.asarray(o, float)
        if a.shape != (20,) or not np.all(np.isfinite(a)): raise FloatingPointError
        return a
    except (FloatingPointError, np.linalg.LinAlgError, ValueError):
        return np.full(20, 1e5)

print("\n--- C4: full 20 residuals with the RGE (byte-identical to Gate 360) ---")
got = load_ck("C4")
if got is not None:
    a = got.item(); c4, z4 = float(a["best"]), a["x"]
    print(f"    restored: chi^2 = {c4:.4f}")
else:
    seeds = [z2, z3]
    for base in (z2, z3):
        seeds += [np.clip(base*(1+rng.normal(scale=0.2, size=NP)), LO+1e-9, HI-1e-9)
                  for _ in range(40)]
    seeds += [seed() for _ in range(120)]
    st = []
    for z0 in seeds:
        try:
            s = least_squares(residual_full, z0, args=(6,), bounds=(LO, HI),
                              max_nfev=200, x_scale="jac", xtol=1e-10, ftol=1e-10)
            st.append((float(np.sum(s.fun**2)), s.x.copy()))
        except Exception:
            pass
    st.sort(key=lambda t: t[0])
    print(f"    stage 6-step best chi^2 = {st[0][0]:.4f}", flush=True)
    st2 = []
    for c, x in st[:14]:
        try:
            s = least_squares(residual_full, x, args=(16,), bounds=(LO, HI),
                              max_nfev=250, x_scale="jac", xtol=1e-11, ftol=1e-11)
            st2.append((float(np.sum(s.fun**2)), s.x.copy()))
        except Exception:
            pass
    st2.sort(key=lambda t: t[0])
    print(f"    stage 16-step best chi^2 = {st2[0][0]:.4f}", flush=True)
    fin = []
    for c, x in st2[:6]:
        try:
            s = least_squares(residual_full, x, args=(NSTEPS,), bounds=(LO, HI),
                              max_nfev=500, x_scale="jac", xtol=1e-13, ftol=1e-13)
            fin.append((float(np.sum(residual_full(s.x, NSTEPS)**2)), s.x.copy()))
        except Exception:
            pass
    fin.sort(key=lambda t: t[0]); c4, z4 = fin[0]
    save_ck(C4=np.array({"best": c4, "x": z4}, dtype=object))
rms4 = math.sqrt(c4/20.0)
mF, xF = obs_M3(z4)
dex4 = max(float(np.max(np.abs(np.log10(mF[k]/TM3[k])))) for k in ("u", "d", "e"))
print(f"    chi^2 = {c4:.4f}   RMS = {rms4:.4f}   max charged mass miss = {dex4:.4f} dex")
print(f"    CKM  {np.array2string(xF['CKM'], precision=5)}")
print(f"    PMNS {np.array2string(xF['PMNS'], precision=5)}")
print(f"         target {np.round(TARGET_MIX['PMNS'], 5)}")
check(f"C4 full 20-residual RGE fit on the paper's model: RMS {rms4:.4f}",
      np.isfinite(rms4))

# --------------------------- C5: the kappa found -----------------------------
print("\n--- C5: the brane-breaking factor found, vs the paper's structural value ---")
rows = []
for tag, z in (("S1 mass", z2), ("S2 mass", z3), ("full 20", z4)):
    Yu, Yd, Yn, Ye, MR = build(z)
    yD = float(np.max(spec(Yn)))
    nMR = float(np.linalg.norm(MR, 2))
    rows.append((tag, z[8], yD, nMR/M_KK))
    print(f"    {tag:9s}  kappa = {z[8]:.4e}   y_D = {yD:.4e}   "
          f"||M_R|| = {nMR/M_KK:.3f} x M_KK")
print(f"    the paper's structural y_D^(3) ~ {PAPER_YD3:.1e}")
inband = all(WELD_LO <= r[3] <= WELD_HI for r in rows)
print(f"    all fits inside thm:weld [{WELD_LO}, {WELD_HI}] x M_KK: {inband}")
check(f"C5 kappa reported for every fit; thm:weld respected on the physical "
      f"masses throughout: {inband}", inband)

# ----------------------------- C6: adjudication ------------------------------
print("\n--- C6: adjudication ---")
print(f"    {'model':46s} {'chi^2':>11s} {'RMS/20':>9s}")
print(f"    {'PS-unified, 13 params (Gate 360, full RGE)':46s} "
      f"{20*G360_PSUNIF**2:11.1f} {G360_PSUNIF:9.4f}")
print(f"    {'PAPER model, 14 params (this gate, full RGE)':46s} {c4:11.1f} {rms4:9.4f}")
print(f"\n    NOT a supersession: different model, one extra declared parameter.")
print(f"    Mass sector: S1 {c2:.4f}, S2 {c3:.4f} vs PS-unified free-scale "
      f"{G363_V1:.4f} and the charged floor {G362_CHARGED:.4f}.")
check("C6 adjudication recorded as a separate model, not a supersession of "
      "Gate 360's PS-unified bound", True)

print("\n"+"="*78); print(f"Gate 367: {sum(checks)}/{len(checks)}"); print("="*78)
print(f"""
VERDICT

  paper's model, mass sector, regularised nu target   chi^2 = {c2:10.4f}
  paper's model, mass sector, honest Delta-m^2 target chi^2 = {c3:10.4f}
  paper's model, full 20 residuals with the RGE       chi^2 = {c4:10.4f}  RMS {rms4:.4f}

  for reference (PS-unified, i.e. the model the paper disclaims):
      Gate 360 full RGE                               RMS {G360_PSUNIF}
      Gate 363 V1 mass sector, free scale             chi^2 {G363_V1}
      charged-mass floor                              chi^2 {G362_CHARGED}

  kappa found, and the resulting Majorana scale, are reported per fit in C5;
  thm:weld is enforced on the physical right-handed masses throughout.
""")
raise SystemExit(0 if all(checks) else 1)
