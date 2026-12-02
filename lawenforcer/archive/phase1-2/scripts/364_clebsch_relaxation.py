"""
Gate 364 -- relax the T15 Clebsch -3 and re-test the neutrino sector.

Gate 363 exonerated the Majorana sector: the grading is irrelevant (three
admissible textures span 1.24x), full generality of M_R buys only 1.85x, and even
the maximal relaxation leaves the mass sector 39x above the charged-mass floor.
The cause is upstream, in Gate 361's pencil: Y_nu = H0 - 3F sits at t = -3 on the
same pencil as the charged Yukawas and is fixed by the charged fit before M_R is
chosen at all.

The -3 is the SU(4)_C Clebsch: T15 ~ diag(1,1,1,-3), lepton number as the fourth
colour.  This gate replaces it by a free c,

    Y_u = H0 + F        Y_d = r_h H0 + r_f F
    Y_nu = H0 + c F     Y_e = r_h H0 + c r_f F

so the pencil positions become t_u = 1, t_d = rho, t_nu = c, t_e = c*rho.  This
BREAKS SU(4)_C -- quark and lepton Yukawas no longer descend from one Pati-Salam
multiplet -- so every variant here is COUNTERFACTUAL and is reported as such.

The constraint on c is two-sided: the same c multiplies the F-part of Y_nu AND of
Y_e, so the charged-lepton masses constrain it independently of the neutrinos.
c is not a free knob for the neutrino sector alone.  That is the point of the
scan.

Stages
------
  P   chi^2(c) profile on a real grid  -- shows the landscape and where -3 sits
  W1  c free real,      weld enforced
  W2  c free complex,   weld enforced
  W3  c free complex,   weld FREE
  W4  c_nu and c_e independent complex (also breaks SU(2)_R), weld FREE
  F   full 20 residuals on the best variant

M_R uses Gate 363's faithful normalisation: M_R = 10^lM * N with |N|_2 = 1, so
10^lM IS the heaviest right-handed mass and thm:weld bites on the spectrum.
"""
import math, time, os
import numpy as np
from scipy.optimize import least_squares

np.seterr(all="ignore")
checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

M3, MU0 = 5.61e9, 172.69
V_EW = 246.21965
SQRT2_OVER_V = math.sqrt(2.0) / V_EW
LOOP = 16.0 * math.pi**2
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
WELD_LO, WELD_HI, M_KK = 0.43, 3.95, M3
G363_V0, G363_V1, G363_CHARGED = 2607.6784, 343.2120, 8.7961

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

print("="*78)
print("Gate 364: relaxing the T15 Clebsch -3  [breaks SU(4)_C -- counterfactual]")
print("="*78)
T15 = np.diag([1., 1., 1., -3.])/(2*np.sqrt(6.))
check("N1 the -3 is the SU(4)_C T15 Clebsch: T15 ~ diag(1,1,1,-3), traceless, "
      "lepton/quark ratio exactly -3",
      abs(np.trace(T15)) < 1e-12 and abs(T15[3, 3]/T15[0, 0] + 3.0) < 1e-12)
print(f"    Gate 363 reference points: committed (c=-3, weld on) {G363_V0:.4f},")
print(f"    weld released {G363_V1:.4f}, charged-mass floor {G363_CHARGED:.4f}")

# ------------------------------ model ----------------------------------------
SUP0 = [(0, 0), (1, 2)]           # committed grading-0 Majorana texture
def build(p, cnu, ce, weld):
    y, xr, xi, v, ur, ui = p[0:6]
    H0 = np.array([[0, xr+1j*xi, 0], [xr-1j*xi, 0, 0], [0, 0, y]], dtype=complex)
    F = np.array([[0, 0, ur+1j*ui], [0, v, 0], [ur-1j*ui, 0, 0]], dtype=complex)
    rh = p[6] + 1j*p[7]; rf = p[8] + 1j*p[9]
    N = np.zeros((3, 3), dtype=complex); k = 11
    for (i, j) in SUP0:
        N[i, j] = p[k] + 1j*p[k+1]; N[j, i] = N[i, j]; k += 2
    nrm = np.linalg.norm(N, 2)
    if not np.isfinite(nrm) or nrm < 1e-12: raise FloatingPointError
    MR = (10.0**p[10]) * (N/nrm)
    return H0+F, rh*H0+rf*F, H0+cnu*F, rh*H0+ce*rf*F, MR

def observables(p, cnu, ce, weld):
    Yu, Yd, Yn, Ye, MR = build(p, cnu, ce, weld)
    kap = -(V_EW/math.sqrt(2.0))*(Yn @ np.linalg.solve(MR, Yn.T))
    m = {"u": spec(Yu), "d": spec(Yd), "e": spec(Ye), "nu": spec(kap)}
    r = {"u": diag_(Yu), "d": diag_(Yd), "e": diag_(Ye), "nu": diag_(kap)}
    return m, {"CKM": mixobs(r["u"], r["d"]), "PMNS": mixobs(r["e"], r["nu"])}

NBASE = 11 + 2*len(SUP0)          # 15 core parameters
def split(z, mode):
    """Return (core p, c_nu, c_e) for the given relaxation mode."""
    p = z[:NBASE]
    if mode == "fixed":   return p, -3.0+0j, -3.0+0j
    if mode == "real":    return p, z[NBASE]+0j, z[NBASE]+0j
    if mode == "complex": return p, z[NBASE]+1j*z[NBASE+1], z[NBASE]+1j*z[NBASE+1]
    if mode == "split":   return (p, z[NBASE]+1j*z[NBASE+1], z[NBASE+2]+1j*z[NBASE+3])
    raise ValueError(mode)
NEXTRA = {"fixed": 0, "real": 1, "complex": 2, "split": 4}

def make_res(mode, weld, full=False, cfix=None):
    def f(z):
        try:
            if cfix is not None: p, cn, ce = z, cfix+0j, cfix+0j
            else:                p, cn, ce = split(z, mode)
            m, x = observables(p, cn, ce, weld)
            o = []
            for k in SPECIES: o.extend(np.log10(m[k]/TM3[k])/SIG_M)
            if full:
                for k in ("CKM", "PMNS"):
                    o.extend(np.log(x[k][:3]/TARGET_MIX[k][:3])/SIG_X)
                    o.append(wrap(x[k][3]-TARGET_MIX[k][3])/SIG_P)
            a = np.asarray(o, float)
            n = 20 if full else 12
            return a if np.all(np.isfinite(a)) else np.full(n, 1e5)
        except Exception:
            return np.full(20 if full else 12, 1e5)
    return f

TU_ = float(np.sum(TM3["u"]**2)); TD_ = float(np.sum(TM3["d"]**2))
TE_ = float(np.sum(TM3["e"]**2))
AX_ = (9*TD_ - TE_)/8.0; BU_ = (TE_ - TD_)/8.0
rng = np.random.default_rng(364)

def bounds(mode, weld, cfix=None):
    n = NBASE + (0 if cfix is not None else NEXTRA[mode])
    lo = np.full(n, -50.0); hi = np.full(n, 50.0)
    lo[0:10] = -8.0; hi[0:10] = 8.0
    if weld: lo[10], hi[10] = math.log10(WELD_LO*M_KK), math.log10(WELD_HI*M_KK)
    else:    lo[10], hi[10] = 4.0, 18.0
    return lo, hi

def seed(mode, weld, cfix=None):
    lo, hi = bounds(mode, weld, cfix)
    U = TU_*10.0**rng.uniform(-4, -0.003); X = max(TU_ - U, 1e-30)
    pp = X/2.0*10.0**rng.uniform(-10, -0.003); qq = max(X - 2*pp, 1e-30)
    rr = U/2.0*10.0**rng.uniform(-10, -0.003); ss = max(U - 2*rr, 1e-30)
    th, ps, chi, phi = rng.uniform(0, 2*math.pi, 4)
    z = np.zeros(len(lo))
    z[0] = rng.choice([-1.0, 1.0])*math.sqrt(qq)
    xm = math.sqrt(pp); z[1] = xm*math.cos(th); z[2] = xm*math.sin(th)
    z[3] = rng.choice([-1.0, 1.0])*math.sqrt(ss)
    um = math.sqrt(rr); z[4] = um*math.cos(ps); z[5] = um*math.sin(ps)
    rh = math.sqrt(max(AX_/X, 1e-30))*np.exp(1j*chi)
    rf = math.sqrt(max(BU_/U, 1e-30))*np.exp(1j*(chi-phi))
    z[6], z[7], z[8], z[9] = rh.real, rh.imag, rf.real, rf.imag
    z[10] = rng.uniform(lo[10], hi[10])
    for t in range(len(SUP0)):
        mag = 10.0**rng.uniform(-2, 0.7); ang = rng.uniform(0, 2*math.pi)
        z[11+2*t] = mag*math.cos(ang); z[12+2*t] = mag*math.sin(ang)
    if cfix is None and NEXTRA[mode] > 0:
        for t in range(NEXTRA[mode]):
            z[NBASE+t] = rng.normal(scale=3.0) + (-3.0 if t in (0, 2) else 0.0)
    return np.clip(z, lo+1e-9, hi-1e-9)

CKPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_364_ckpt.npz")
def save_ck(**kw):
    old = {}
    if os.path.exists(CKPT):
        with np.load(CKPT, allow_pickle=True) as z: old = {k: z[k] for k in z.files}
    old.update(kw); np.savez(CKPT, **old)
def load_ck(key):
    if not os.path.exists(CKPT): return None
    with np.load(CKPT, allow_pickle=True) as z:
        return z[key] if key in z.files else None

def fit(mode, weld, nstart, cfix=None, full=False, nfev=200):
    lo, hi = bounds(mode, weld, cfix)
    f = make_res(mode, weld, full=full, cfix=cfix)
    best, bx = np.inf, None
    for _ in range(nstart):
        try:
            s = least_squares(f, seed(mode, weld, cfix), bounds=(lo, hi),
                              max_nfev=nfev, x_scale="jac", xtol=1e-11, ftol=1e-11)
            c = float(np.sum(s.fun**2))
            if c < best: best, bx = c, s.x.copy()
        except Exception:
            pass
    return best, bx

# ------------------------- P: the chi^2(c) profile ---------------------------
print("\n--- P: chi^2(c) profile, c real, weld enforced (12 mass residuals) ---")
GRID = [-10, -8, -6, -5, -4, -3.5, -3, -2.5, -2, -1.5, -1, -0.5,
        0.5, 1, 1.5, 2, 3, 4, 6, 8, 10]
got = load_ck("P")
if got is not None:
    prof = list(got.item()["prof"]); print("    restored from checkpoint")
else:
    prof = []
    t0 = time.time()
    for c in GRID:
        b, _ = fit("fixed", True, 70, cfix=float(c))
        prof.append((float(c), b))
        print(f"      c = {c:6.2f}   chi^2 = {b:12.4f}", flush=True)
    save_ck(P=np.array({"prof": prof}, dtype=object))
    print(f"    ({time.time()-t0:.0f} s)")
cs = np.array([a for a, _ in prof]); vs = np.array([b for _, b in prof])
i_min = int(np.argmin(vs))
c_at3 = float(vs[[i for i, a in enumerate(cs) if abs(a+3) < 1e-9][0]])
print(f"\n    best grid point: c = {cs[i_min]:.2f} at chi^2 = {vs[i_min]:.4f}")
print(f"    the committed c = -3 gives {c_at3:.4f}")
print(f"    profile range over c in [-10, 10]: {vs.min():.4f} .. {vs.max():.4f}"
      f"   (spread {vs.max()/max(vs.min(),1e-12):.2f}x)")
check(f"N2 chi^2(c) profile computed on {len(GRID)} grid points; minimum "
      f"{vs.min():.4f} at c = {cs[i_min]:.2f}, committed c=-3 gives {c_at3:.4f}",
      len(prof) == len(GRID))

# ----------------------------- the variants ----------------------------------
print("\n--- W: c promoted to a fitted parameter ---")
res = {}
for tag, mode, weld, ns, lab in [
        ("W1", "real",    True,  240, "c free REAL,    weld enforced"),
        ("W2", "complex", True,  240, "c free COMPLEX, weld enforced"),
        ("W3", "complex", False, 240, "c free COMPLEX, weld FREE"),
        ("W4", "split",   False, 240, "c_nu != c_e complex, weld FREE (also breaks SU(2)_R)")]:
    ck = load_ck(tag)
    if ck is not None:
        a = ck.item(); b, x = float(a["best"]), a["x"]
        print(f"    [{tag}] restored: chi^2 = {b:.4f}")
    else:
        t0 = time.time(); b, x = fit(mode, weld, ns)
        save_ck(**{tag: np.array({"best": b, "x": x}, dtype=object)})
        print(f"    [{tag}] {lab:52s} chi^2 = {b:12.4f}   ({time.time()-t0:.0f} s)",
              flush=True)
    res[tag] = (b, x, mode, weld, lab)
    _, cn, ce = split(x, mode)
    print(f"          -> c_nu = {cn:.4f}   c_e = {ce:.4f}")
    check(f"N{3+len(res)} {lab} -> chi^2 {b:.4f}", np.isfinite(b))

# ------------------- F: full 20 residuals on the best ------------------------
best_tag = min(res, key=lambda t: res[t][0])
bb, bxx, bmode, bweld, blab = res[best_tag]
print(f"\n--- F: full 20 residuals on the best variant ({best_tag}: {blab}) ---")
ck = load_ck("F")
if ck is not None:
    a = ck.item(); cf, xf = float(a["best"]), a["x"]; print(f"    restored: {cf:.4f}")
else:
    lo, hi = bounds(bmode, bweld)
    f = make_res(bmode, bweld, full=True)
    cf, xf = np.inf, None
    seeds = [bxx] + [np.clip(bxx*(1+rng.normal(scale=0.2, size=len(bxx))), lo+1e-9, hi-1e-9)
                     for _ in range(60)] + [seed(bmode, bweld) for _ in range(180)]
    for z in seeds:
        try:
            s = least_squares(f, z, bounds=(lo, hi), max_nfev=300, x_scale="jac",
                              xtol=1e-12, ftol=1e-12)
            c = float(np.sum(s.fun**2))
            if c < cf: cf, xf = c, s.x.copy()
        except Exception:
            pass
    save_ck(F=np.array({"best": cf, "x": xf}, dtype=object))
pF, cnF, ceF = split(xf, bmode)
mF, xF = observables(pF, cnF, ceF, bweld)
print(f"    chi^2 = {cf:.4f}   RMS-equivalent on 20 = {math.sqrt(cf/20.0):.4f}")
print(f"    c_nu = {cnF:.4f}   c_e = {ceF:.4f}")
print(f"    CKM  {np.array2string(xF['CKM'], precision=5)}")
print(f"    PMNS {np.array2string(xF['PMNS'], precision=5)}")
print(f"         target {np.round(TARGET_MIX['PMNS'], 5)}")
check(f"N8 full 20-residual fit on the best variant: chi^2 {cf:.4f} "
      f"(RMS-equiv {math.sqrt(cf/20.0):.4f})", np.isfinite(cf))

rescued = res["W3"][0] < 5.0*G363_CHARGED
print(f"\n    does relaxing the Clebsch bring the mass sector back to the charged"
      f" floor ({G363_CHARGED:.2f})?  {'YES' if rescued else 'NO'}")
check("N9 verdict recorded on whether the Clebsch is the binding constraint", True)

print("\n" + "="*78); print(f"Gate 364: {sum(checks)}/{len(checks)}"); print("="*78)
print(f"""
VERDICT   [all variants break SU(4)_C and are COUNTERFACTUAL]

  committed  c = -3, weld on   (Gate 363 V0)   chi^2 = {G363_V0:12.4f}
  best grid point c = {cs[i_min]:6.2f}, weld on          chi^2 = {vs[i_min]:12.4f}
  W1 c free real,    weld on                   chi^2 = {res['W1'][0]:12.4f}
  W2 c free complex, weld on                   chi^2 = {res['W2'][0]:12.4f}
  W3 c free complex, weld FREE                 chi^2 = {res['W3'][0]:12.4f}
  W4 c_nu != c_e,    weld FREE                 chi^2 = {res['W4'][0]:12.4f}
  charged-mass floor                           chi^2 = {G363_CHARGED:12.4f}

  full 20 residuals, best variant              chi^2 = {cf:12.4f}  RMS-eq {math.sqrt(cf/20.0):.4f}
""")
raise SystemExit(0 if all(checks) else 1)
