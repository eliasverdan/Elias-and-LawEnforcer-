"""
Gate 368 -- the paper's model, full fit, with the HONEST neutrino data treatment.

Gate 367 found:
    mass sector, regularised m_1 = 1e-3 eV   chi^2 = 415.56
    mass sector, honest Delta-m^2 only       chi^2 =   8.6794  == the charged floor
so the apparent neutrino obstruction was largely an artefact of pinning the
lightest neutrino mass, which is unmeasured.

But Gate 367's full 20-residual fit (C4) was deliberately byte-identical to Gate
360's residual for comparability, and therefore still used the regularised target.
Its RMS 9.1446 inherits exactly the artefact C3 exposed.  This gate supplies the
number C4 could not: the full fit with the neutrino masses treated correctly.

RESIDUALS (19)
    9   charged masses          log10(m/target)/0.03
    2   Delta m^2_21, Delta m^2_31   log10(ratio)/(2*0.03)
    8   CKM and PMNS, three angles and one phase each

Everything else is identical to Gate 367: the same declared 14-parameter model,
Y_nu = kappa (H0 - 3F), grading-0 2+1 M_R with thm:weld enforced on the physical
right-handed masses, and the same RGE.

RMS is quoted on 19 residuals here.  For comparison with the 20-residual numbers
of Gates 360-367, sqrt(chi^2/20) is also printed -- the two differ by only 2.6%,
but they are different denominators and are labelled as such.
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
DM21, DM31 = 7.42e-5, 2.517e-3
TARGET_MIX = {
    "CKM": np.array([0.22500, 0.04182, 0.003732, 1.196]),
    "PMNS": np.array([math.sqrt(0.304), math.sqrt(0.573), math.sqrt(0.02219),
                      math.radians(197.0)]),
}
SIG_M, SIG_X, SIG_P = 0.03, 0.03, 0.10
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0/10.0, -19.0/6.0, -7.0])
WELD_LO, WELD_HI, M_KK = 0.43, 3.95, M3
PAPER_YD3 = 3.0e-3
G360_PSUNIF, G367_C4, G367_C3 = 14.4890, 9.1446, 8.6794
SUP0 = [(0, 0), (1, 2)]
NP = 14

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
    return {"u": np.array(Y[0]), "d": np.array(Y[1]), "e": np.array(Y[2])}
TM3 = run_up()
TARGET_LOW = {"u": np.array([7.3e-6, 3.60e-3, 0.936]),
              "d": np.array([1.60e-5, 3.20e-4, 1.60e-2]),
              "e": np.array([2.94e-6, 6.07e-4, 1.02e-2])}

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

def build(z):
    y, x, v, u = z[0:4]
    H0 = np.array([[0, x, 0], [x, 0, 0], [0, 0, y]], dtype=complex)
    F = np.array([[0, 0, u], [0, v, 0], [u, 0, 0]], dtype=complex)
    rh = z[4]+1j*z[5]; rf = z[6]+1j*z[7]; kap = z[8]
    N = np.zeros((3, 3), dtype=complex); k = 10
    for (i, j) in SUP0:
        N[i, j] = z[k]+1j*z[k+1]; N[j, i] = N[i, j]; k += 2
    nrm = np.linalg.norm(N, 2)
    if not np.isfinite(nrm) or nrm < 1e-12: raise FloatingPointError
    return H0+F, rh*H0+rf*F, kap*(H0-3.0*F), rh*H0-3.0*rf*F, (10.0**z[9])*(N/nrm)
def seesaw(Yn, MR):
    return -(V_EW/math.sqrt(2.0))*(Yn @ np.linalg.solve(MR, Yn.T))
def gauge(t):
    return 1.0/np.sqrt(1.0/G_LOW**2 - B_GAUGE*(t-math.log(MU0))/(8*math.pi**2))
def beta_below(st, t):
    yu, yd, ye, kp = st
    g1, g2, g3 = gauge(t)
    hu, hd, he = yu@yu.conj().T, yd@yd.conj().T, ye@ye.conj().T
    T = float(np.real(np.trace(3*hu+3*hd+he)))
    gu = 17/20*g1**2+9/4*g2**2+8*g3**2; gd = 1/4*g1**2+9/4*g2**2+8*g3**2
    ge = 9/4*g1**2+9/4*g2**2
    heT = ye.conj().T @ ye
    dk = ((-3.0*g2**2+0.13+2.0*T)*kp - 1.5*(heT.T@kp+kp@heT))/LOOP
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

def observe(z, n=NSTEPS):
    Yu, Yd, Yn, Ye, MR = build(z)
    Yu, Yd, Ye, kp = run_down((Yu, Yd, Ye, seesaw(Yn, MR)), n)
    m = {"u": spec(Yu), "d": spec(Yd), "e": spec(Ye), "nu": spec(kp)}
    r = {"u": diag_(Yu), "d": diag_(Yd), "e": diag_(Ye), "nu": diag_(kp)}
    return m, {"CKM": mixobs(r["u"], r["d"]), "PMNS": mixobs(r["e"], r["nu"])}

def residual(z, n=NSTEPS):
    """19 residuals: 9 charged masses, 2 mass-squared splittings, 8 mixing."""
    try:
        m, x = observe(z, n)
        o = []
        for k in ("u", "d", "e"):
            o.extend(np.log10(m[k]/TARGET_LOW[k])/SIG_M)
        mev = m["nu"]*V_EW/math.sqrt(2.0)*1e9
        d21 = mev[1]**2 - mev[0]**2; d31 = mev[2]**2 - mev[0]**2
        if d21 <= 0 or d31 <= 0: raise FloatingPointError
        o.append(math.log10(d21/DM21)/(2*SIG_M))
        o.append(math.log10(d31/DM31)/(2*SIG_M))
        for k in ("CKM", "PMNS"):
            o.extend(np.log(x[k][:3]/TARGET_MIX[k][:3])/SIG_X)
            o.append(wrap(x[k][3]-TARGET_MIX[k][3])/SIG_P)
        a = np.asarray(o, float)
        if a.shape != (19,) or not np.all(np.isfinite(a)): raise FloatingPointError
        return a
    except (FloatingPointError, np.linalg.LinAlgError, ValueError):
        return np.full(19, 1e5)

LO = np.full(NP, -8.0); HI = np.full(NP, 8.0)
LO[8], HI[8] = 1e-8, 1.0
LO[9], HI[9] = math.log10(WELD_LO*M_KK), math.log10(WELD_HI*M_KK)
LO[10:], HI[10:] = -50.0, 50.0
TU_ = float(np.sum(TM3["u"]**2)); TD_ = float(np.sum(TM3["d"]**2))
TE_ = float(np.sum(TM3["e"]**2))
AX_ = (9*TD_-TE_)/8.0; BU_ = (TE_-TD_)/8.0
rng = np.random.default_rng(368)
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
    z[8] = 10.0**rng.uniform(-5, -1); z[9] = rng.uniform(LO[9], HI[9])
    for t in range(len(SUP0)):
        mag = 10.0**rng.uniform(-2, 0.7); ang = rng.uniform(0, 2*math.pi)
        z[10+2*t] = mag*math.cos(ang); z[11+2*t] = mag*math.sin(ang)
    return np.clip(z, LO+1e-9, HI-1e-9)

print("="*78)
print("Gate 368: the paper's model, full fit, honest neutrino data treatment")
print("="*78)
print(f"    19 residuals: 9 charged masses + 2 mass-squared splittings + 8 mixing")
print(f"    (Gate 367 C4 used the regularised m_1 = 1e-3 eV target and got "
      f"RMS {G367_C4:.4f})")

# seed from Gate 367's C3 solution if the checkpoint is there
prev = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_367_ckpt.npz")
seeds = []
if os.path.exists(prev):
    with np.load(prev, allow_pickle=True) as zz:
        for k in ("C3", "C2", "C4"):
            if k in zz.files:
                x = zz[k].item()["x"]
                if x is not None and len(x) == NP:
                    seeds.append(np.clip(np.asarray(x, float), LO+1e-9, HI-1e-9))
    print(f"    seeded from Gate 367 checkpoints: {len(seeds)} solutions")
base = list(seeds)
for b in base:
    seeds += [np.clip(b*(1+rng.normal(scale=0.2, size=NP)), LO+1e-9, HI-1e-9)
              for _ in range(50)]
seeds += [seed() for _ in range(200)]
print(f"    {len(seeds)} seeds total\n")

t0 = time.time()
st = []
for i, z0 in enumerate(seeds):
    try:
        s = least_squares(residual, z0, args=(6,), bounds=(LO, HI), max_nfev=200,
                          x_scale="jac", xtol=1e-10, ftol=1e-10)
        st.append((float(np.sum(s.fun**2)), s.x.copy()))
    except Exception:
        pass
    if (i+1) % 100 == 0:
        print(f"      stage1 {i+1}/{len(seeds)}  best = "
              f"{min(t[0] for t in st):.4f}", flush=True)
st.sort(key=lambda t: t[0])
print(f"    stage 6-step  best chi^2 = {st[0][0]:.4f}", flush=True)
st2 = []
for c, x in st[:16]:
    try:
        s = least_squares(residual, x, args=(16,), bounds=(LO, HI), max_nfev=250,
                          x_scale="jac", xtol=1e-11, ftol=1e-11)
        st2.append((float(np.sum(s.fun**2)), s.x.copy()))
    except Exception:
        pass
st2.sort(key=lambda t: t[0])
print(f"    stage 16-step best chi^2 = {st2[0][0]:.4f}", flush=True)
fin = []
for c, x in st2[:8]:
    try:
        s = least_squares(residual, x, args=(NSTEPS,), bounds=(LO, HI), max_nfev=600,
                          x_scale="jac", xtol=1e-13, ftol=1e-13)
        fin.append((float(np.sum(residual(s.x, NSTEPS)**2)), s.x.copy()))
    except Exception:
        pass
fin.sort(key=lambda t: t[0])
c19, z19 = fin[0]
rms19 = math.sqrt(c19/19.0); rms20 = math.sqrt(c19/20.0)
print(f"\n    chi^2 = {c19:.4f}")
print(f"    RMS on 19 residuals = {rms19:.4f}      (on 20 for comparability: {rms20:.4f})")
print(f"    elapsed {time.time()-t0:.0f} s")
check(f"D1 full fit with the honest neutrino treatment: chi^2 {c19:.4f}, "
      f"RMS(19) {rms19:.4f}", np.isfinite(c19))

m, x = observe(z19)
mev = m["nu"]*V_EW/math.sqrt(2.0)*1e9
Yu, Yd, Yn, Ye, MR = build(z19)
nMR = float(np.linalg.norm(MR, 2))
print(f"\n    charged masses, max miss   {max(float(np.max(np.abs(np.log10(m[k]/TARGET_LOW[k])))) for k in ('u','d','e')):.4f} dex")
print(f"    Delta m^2_21  {mev[1]**2-mev[0]**2:.4e} eV^2  (target {DM21:.4e})")
print(f"    Delta m^2_31  {mev[2]**2-mev[0]**2:.4e} eV^2  (target {DM31:.4e})")
print(f"    neutrino masses  {np.array2string(mev, precision=5)} eV   "
      f"(lightest is a prediction, not fitted)")
print(f"    CKM  {np.array2string(x['CKM'], precision=5)}")
print(f"         target {TARGET_MIX['CKM']}")
print(f"    PMNS {np.array2string(x['PMNS'], precision=5)}")
print(f"         target {np.round(TARGET_MIX['PMNS'], 5)}")
print(f"    kappa = {z19[8]:.4e}   y_D = {float(np.max(spec(Yn))):.4e}   "
      f"(paper's structural y_D^(3) ~ {PAPER_YD3:.1e})")
print(f"    ||M_R|| = {nMR:.4e} GeV = {nMR/M_KK:.3f} x M_KK   "
      f"(thm:weld [{WELD_LO}, {WELD_HI}])")
inb = WELD_LO <= nMR/M_KK <= WELD_HI
check(f"D2 thm:weld respected on the physical right-handed masses: "
      f"{nMR/M_KK:.3f} x M_KK", inb)

r = residual(z19)
lab = (["m_u", "m_c", "m_t", "m_d", "m_s", "m_b", "m_e", "m_mu", "m_tau",
        "dm21", "dm31", "CKM s12", "CKM s23", "CKM s13", "CKM d",
        "PMNS s12", "PMNS s23", "PMNS s13", "PMNS d"])
order = np.argsort(-np.abs(r))
print(f"\n    largest residuals:")
for k in order[:6]:
    print(f"      {lab[k]:10s} {r[k]:+10.3f} sigma")
worst_is_mixing = lab[order[0]].startswith(("CKM", "PMNS"))
check(f"D3 residual breakdown reported; largest single residual is "
      f"{lab[order[0]]} at {r[order[0]]:+.2f} sigma", True)

print("\n"+"="*78); print(f"Gate 368: {sum(checks)}/{len(checks)}"); print("="*78)
print(f"""
VERDICT

  paper's model, full fit, honest neutrino treatment
      chi^2 = {c19:.4f}    RMS(19) = {rms19:.4f}    RMS(20-equivalent) = {rms20:.4f}

  for reference:
      Gate 367 C4, same model, regularised m_1 target   RMS(20) {G367_C4:.4f}
      Gate 367 C3, mass sector only, honest target      chi^2   {G367_C3:.4f}
      Gate 360, PS-unified model (paper disclaims it)   RMS(20) {G360_PSUNIF:.4f}

  The 14-parameter model here has one more declared parameter than the
  13-parameter PS-unified model, and the paper records y_D^(3) as data-anchored,
  so none of these comparisons is a supersession.
""")
raise SystemExit(0 if all(checks) else 1)
