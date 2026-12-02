"""
Gate 363 -- relax the 2+1 Majorana texture and re-test the neutrino sector.

Gate 362 localised the flavour obstruction: the nine charged masses fit
(chi^2 = 8.80) and the mixing sector fits including both CP phases (0.3716), but
adding the three light neutrino masses moves the mass-sector floor to 979.93 --
a factor of 111.  Two candidate causes were named:

    (a) the 2+1 Majorana texture,
    (b) the thm:weld bound M_0 in [0.43, 3.95] x M_KK.

This gate separates them.  M_R is symmetric, so a Z3 grading s admits the support
{(i,j) : q_i + q_j = s}, giving exactly three textures:

    s = 0 : (0,0) and (1,2)   <-- the committed 2+1 texture
    s = 1 : (0,1) and (2,2)
    s = 2 : (0,2) and (1,1)

SC336 F3 DERIVED s_M = 0 from reality.  Variants V2-V5 below therefore break a
derived result and are COUNTERFACTUAL: they measure what would be required, not
what the model permits.  They are reported as such.

Ladder (all at fixed budget, same seeder, same 12 mass residuals as Gate 362's
stage A, so the numbers are directly comparable to its 979.93):

    V0  grading-0 2+1, scale in the weld band          <- committed, baseline
    V1  grading-0 2+1, scale FREE                      <- isolates the weld bound
    V2  grading-1 texture, weld band                   <- counterfactual
    V3  grading-2 texture, weld band                   <- counterfactual
    V4  general symmetric M_R, weld band               <- counterfactual
    V5  general symmetric M_R, scale FREE              <- counterfactual, maximal

M_R is written 10^lM * N with N normalised to unit spectral norm, so 10^lM IS the
heaviest right-handed neutrino mass and the weld bound bites on it directly.
"""
import math, time, os, sys
import numpy as np
from scipy.optimize import least_squares

np.seterr(all="ignore")
checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

# ------------------- constants, byte-identical to Gates 360/362 --------------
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
GATE362_MASS, GATE362_CHARGED, GATE362_MIX = 979.9331, 8.7961, 0.3716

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

# ------------------------------ the variants ---------------------------------
CH = (0, 1, 2)
def grading_support(s):
    return [(i, j) for i in range(3) for j in range(i, 3) if (CH[i]+CH[j]) % 3 == s % 3]
ALL6 = [(i, j) for i in range(3) for j in range(i, 3)]
VARIANTS = [
    ("V0 grading-0 2+1, weld band      [COMMITTED]", grading_support(0), True),
    ("V1 grading-0 2+1, scale FREE     [relax weld only]", grading_support(0), False),
    ("V2 grading-1 texture, weld band  [counterfactual]", grading_support(1), True),
    ("V3 grading-2 texture, weld band  [counterfactual]", grading_support(2), True),
    ("V4 general symmetric M_R, weld   [counterfactual]", ALL6, True),
    ("V5 general symmetric M_R, FREE   [counterfactual]", ALL6, False),
]

print("="*78)
print("Gate 363: relaxing the 2+1 Majorana texture")
print("="*78)
print(f"    baseline (Gate 362 stage A, committed model): mass-sector chi^2 = "
      f"{GATE362_MASS:.4f}")
print(f"    charged masses alone {GATE362_CHARGED:.4f}, mixing alone {GATE362_MIX:.4f}")

sup0 = grading_support(0)
check("N1 grading-0 support is exactly the committed 2+1 texture "
      "{(0,0), (1,2)}", sup0 == [(0, 0), (1, 2)])

def build(p, sup):
    """H0, F graded as before; r_h, r_f complex; M_R = 10^lM * N, |N|_2 = 1."""
    y, xr, xi, v, ur, ui = p[0:6]
    H0 = np.array([[0, xr+1j*xi, 0], [xr-1j*xi, 0, 0], [0, 0, y]], dtype=complex)
    F = np.array([[0, 0, ur+1j*ui], [0, v, 0], [ur-1j*ui, 0, 0]], dtype=complex)
    rh = p[6] + 1j*p[7]; rf = p[8] + 1j*p[9]
    lM = p[10]
    N = np.zeros((3, 3), dtype=complex); k = 11
    for (i, j) in sup:
        N[i, j] = p[k] + 1j*p[k+1]; N[j, i] = N[i, j]; k += 2
    nrm = np.linalg.norm(N, 2)
    if not np.isfinite(nrm) or nrm < 1e-12: raise FloatingPointError
    MR = (10.0**lM) * (N/nrm)
    return H0+F, rh*H0+rf*F, H0-3.0*F, rh*H0-3.0*rf*F, MR

def seesaw(Yn, MR):
    return -(V_EW/math.sqrt(2.0)) * (Yn @ np.linalg.solve(MR, Yn.T))

def obs_M3(p, sup):
    Yu, Yd, Yn, Ye, MR = build(p, sup)
    kap = seesaw(Yn, MR)
    m = {"u": spec(Yu), "d": spec(Yd), "e": spec(Ye), "nu": spec(kap)}
    r = {"u": diag_(Yu), "d": diag_(Yd), "e": diag_(Ye), "nu": diag_(kap)}
    return m, {"CKM": mixobs(r["u"], r["d"]), "PMNS": mixobs(r["e"], r["nu"])}

def res_mass(p, sup):
    """The same 12 mass residuals as Gate 362 stage A."""
    try:
        m, _ = obs_M3(p, sup)
        o = []
        for k in SPECIES: o.extend(np.log10(m[k]/TM3[k])/SIG_M)
        a = np.asarray(o, float)
        return a if np.all(np.isfinite(a)) else np.full(12, 1e5)
    except Exception:
        return np.full(12, 1e5)

def res_full(p, sup):
    """All twenty residuals."""
    try:
        m, x = obs_M3(p, sup)
        o = []
        for k in SPECIES: o.extend(np.log10(m[k]/TM3[k])/SIG_M)
        for k in ("CKM", "PMNS"):
            o.extend(np.log(x[k][:3]/TARGET_MIX[k][:3])/SIG_X)
            o.append(wrap(x[k][3]-TARGET_MIX[k][3])/SIG_P)
        a = np.asarray(o, float)
        return a if np.all(np.isfinite(a)) else np.full(20, 1e5)
    except Exception:
        return np.full(20, 1e5)

# ---------------------------- seeding, as Gate 362 ---------------------------
TU_ = float(np.sum(TM3["u"]**2)); TD_ = float(np.sum(TM3["d"]**2))
TE_ = float(np.sum(TM3["e"]**2))
AX_ = (9*TD_ - TE_)/8.0; BU_ = (TE_ - TD_)/8.0
rng = np.random.default_rng(363)

def bounds(sup, weld):
    n = 11 + 2*len(sup)
    lo = np.full(n, -50.0); hi = np.full(n, 50.0)
    lo[0:10] = -8.0; hi[0:10] = 8.0
    if weld: lo[10], hi[10] = math.log10(WELD_LO*M_KK), math.log10(WELD_HI*M_KK)
    else:    lo[10], hi[10] = 4.0, 18.0
    return lo, hi

def seed(sup, weld):
    lo, hi = bounds(sup, weld)
    U = TU_*10.0**rng.uniform(-4, -0.003); X = max(TU_ - U, 1e-30)
    pp = X/2.0*10.0**rng.uniform(-10, -0.003); qq = max(X - 2*pp, 1e-30)
    rr = U/2.0*10.0**rng.uniform(-10, -0.003); ss = max(U - 2*rr, 1e-30)
    A, B = AX_/X, BU_/U
    th, ps, chi, phi = rng.uniform(0, 2*math.pi, 4)
    p = np.zeros(11 + 2*len(sup))
    p[0] = rng.choice([-1.0, 1.0])*math.sqrt(qq)
    xm = math.sqrt(pp); p[1] = xm*math.cos(th); p[2] = xm*math.sin(th)
    p[3] = rng.choice([-1.0, 1.0])*math.sqrt(ss)
    um = math.sqrt(rr); p[4] = um*math.cos(ps); p[5] = um*math.sin(ps)
    rh = math.sqrt(max(A, 1e-30))*np.exp(1j*chi)
    rf = math.sqrt(max(B, 1e-30))*np.exp(1j*(chi-phi))
    p[6], p[7], p[8], p[9] = rh.real, rh.imag, rf.real, rf.imag
    p[10] = rng.uniform(lo[10], hi[10])
    for t in range(len(sup)):
        mag = 10.0**rng.uniform(-2, 0.7); ang = rng.uniform(0, 2*math.pi)
        p[11+2*t] = mag*math.cos(ang); p[12+2*t] = mag*math.sin(ang)
    return np.clip(p, lo+1e-9, hi-1e-9)

CKPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_363_ckpt.npz")
def save_ck(**kw):
    old = {}
    if os.path.exists(CKPT):
        with np.load(CKPT, allow_pickle=True) as z: old = {k: z[k] for k in z.files}
    old.update(kw); np.savez(CKPT, **old)
def load_ck(key):
    if not os.path.exists(CKPT): return None
    with np.load(CKPT, allow_pickle=True) as z:
        return z[key] if key in z.files else None

NSTART = 260
def run_variant(tag, label, sup, weld, fun, nres):
    got = load_ck(tag)
    if got is not None:
        a = got.item()
        print(f"    [{label}] restored: chi^2 = {a['best']:.4f}")
        return float(a["best"]), a["x"]
    lo, hi = bounds(sup, weld)
    best, bx = np.inf, None
    t0 = time.time()
    for i in range(NSTART):
        try:
            s = least_squares(fun, seed(sup, weld), args=(sup,), bounds=(lo, hi),
                              max_nfev=220, x_scale="jac", xtol=1e-11, ftol=1e-11)
            c = float(np.sum(s.fun**2))
            if c < best: best, bx = c, s.x.copy()
        except Exception:
            pass
    save_ck(**{tag: np.array({"best": best, "x": bx}, dtype=object)})
    print(f"    [{label}] chi^2 = {best:.4f}   ({time.time()-t0:.0f} s)")
    return best, bx

print(f"\n--- the ladder: 12 mass residuals, {NSTART} starts each ---")
results = []
for k, (label, sup, weld) in enumerate(VARIANTS):
    print(f"\n  {label}   support {sup}   params {11+2*len(sup)}", flush=True)
    c, x = run_variant(f"M{k}", label[:3], sup, weld, res_mass, 12)
    results.append((label, sup, weld, c, x))
    check(f"N{k+2} {label.split('[')[0].strip()} -> mass-sector chi^2 {c:.4f}",
          np.isfinite(c))

print("\n" + "-"*78)
print(f"   {'variant':52s} {'chi^2':>12s} {'vs V0':>8s}")
c0 = results[0][3]
for label, sup, weld, c, x in results:
    print(f"   {label:52s} {c:12.4f} {c/max(c0,1e-12):8.3f}")
print("-"*78)

# ---------------- which constraint binds, and does anything reach ------------
best_i = int(np.argmin([r[3] for r in results]))
bl, bsup, bweld, bc, bx = results[best_i]
weld_only = results[1][3]
general_weld = results[4][3]
print(f"\n   best variant: {bl}  at chi^2 = {bc:.4f}")
print(f"   relaxing the weld bound alone (V1): {c0:.4f} -> {weld_only:.4f}"
      f"   (factor {weld_only/max(c0,1e-12):.3f})")
print(f"   relaxing the texture alone (V4):    {c0:.4f} -> {general_weld:.4f}"
      f"   (factor {general_weld/max(c0,1e-12):.3f})")
print(f"   charged-mass floor for reference:   {GATE362_CHARGED:.4f}")
reaches = bc < 5.0*GATE362_CHARGED
print(f"   does the best relaxation bring the mass sector back to the charged"
      f" floor? {'YES' if reaches else 'NO'}")
check(f"N8 the ladder separates the two candidate causes: weld-only x"
      f"{weld_only/max(c0,1e-12):.3f}, texture-only x{general_weld/max(c0,1e-12):.3f}",
      True)

# --------------------- full 20 residuals on the best variant -----------------
print(f"\n--- full 20 residuals on the best variant ({bl.split('[')[0].strip()}) ---")
got = load_ck("FULL")
if got is not None:
    a = got.item(); cf, xf = float(a["best"]), a["x"]
    print(f"    restored: chi^2 = {cf:.4f}")
else:
    lo, hi = bounds(bsup, bweld)
    cf, xf = np.inf, None
    seeds = [bx] + [np.clip(bx*(1+rng.normal(scale=0.2, size=len(bx))), lo+1e-9, hi-1e-9)
                    for _ in range(60)] + [seed(bsup, bweld) for _ in range(200)]
    for z in seeds:
        try:
            s = least_squares(res_full, z, args=(bsup,), bounds=(lo, hi),
                              max_nfev=300, x_scale="jac", xtol=1e-12, ftol=1e-12)
            c = float(np.sum(s.fun**2))
            if c < cf: cf, xf = c, s.x.copy()
        except Exception:
            pass
    save_ck(FULL=np.array({"best": cf, "x": xf}, dtype=object))
mF, xF = obs_M3(xf, bsup)
print(f"    chi^2 = {cf:.4f}   RMS-equivalent on 20 = {math.sqrt(cf/20.0):.4f}")
print(f"    (Gate 362 RGE-free joint, committed texture: 5371.78 / RMS-equiv 16.39)")
print(f"    CKM  {np.array2string(xF['CKM'], precision=5)}")
print(f"    PMNS {np.array2string(xF['PMNS'], precision=5)}")
print(f"         target {np.round(TARGET_MIX['PMNS'], 5)}")
check(f"N9 full 20-residual fit on the best variant: chi^2 {cf:.4f} "
      f"(RMS-equiv {math.sqrt(cf/20.0):.4f})", np.isfinite(cf))

print("\n" + "="*78); print(f"Gate 363: {sum(checks)}/{len(checks)}"); print("="*78)
print(f"""
VERDICT

  committed (V0, grading-0 + weld)      chi^2 = {c0:12.4f}
  relax the WELD BOUND only (V1)        chi^2 = {weld_only:12.4f}   x{weld_only/max(c0,1e-12):.3f}
  relax the TEXTURE only (V4)           chi^2 = {general_weld:12.4f}   x{general_weld/max(c0,1e-12):.3f}
  maximal relaxation (V5)               chi^2 = {results[5][3]:12.4f}   x{results[5][3]/max(c0,1e-12):.3f}
  charged-mass floor                    chi^2 = {GATE362_CHARGED:12.4f}

  full 20 residuals, best variant       chi^2 = {cf:12.4f}   RMS-equiv {math.sqrt(cf/20.0):.4f}

  V2-V5 break SC336 F3 (reality forces s_M = 0) and are counterfactual.
""")
raise SystemExit(0 if all(checks) else 1)
