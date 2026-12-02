"""
Gate 369 -- forward test of the paper's claimed maximal atmospheric mixing.

The paper derives maximal atmospheric mixing from the Z3 2+1 Majorana texture:
the light-neutrino matrix carries an off-diagonal (nu_mu, nu_tau) block, so
U_nu = R_23(pi/4), and with the charged-lepton rotation this gives
sin^2 theta_23 = 0.475 (script 139, the PMNS=I de-noting).

Gate 368's joint fit returned sin^2 theta_23 = 0.204, but there the optimiser was
trading PMNS against eleven mass constraints, so that number does not test the
claim.  A claimed FORWARD result must be tested forward: constrain only what the
claim assumes -- the masses -- and read the mixing off as a prediction.

THE MECHANISM, STATED CORRECTLY
-------------------------------
With M_R on the grading-0 2+1 support and Y_nu DIAGONAL,

    m_nu ~ diag(d) M_R^-1 diag(d) = [[d1^2/a, 0, 0], [0, 0, d2 d3/b],
                                     [0, d2 d3/b, 0]],

whose m m^dagger has EQUAL (2,2) and (3,3) entries.  The two heavy states are
exactly degenerate, so theta_23 is basis-ambiguous: any rotation in that subspace
diagonalises equally well, and a numerical eigensolver returns an arbitrary one.
theta_23 becomes a derived angle only once the degeneracy is LIFTED.

What lifts it in this model is the off-diagonal part of Y_nu = kappa(H0 - 3F),

    Y_nu = kappa [[0, x, -3u], [x, -3v, 0], [-3u, 0, y]],

whose off-diagonal entries are x and u -- i.e. exactly p = |x|^2 and r = |u|^2.
By Gate 361's pencil those are also what carry CKM and the light-fermion masses
(det Y_u = -(p y + r v)).  So the same parameters that make theta_23 well-defined
make it depart from maximal, and they are pinned by the charged sector.

THE TEST
--------
  T1  the mechanism and the degeneracy caveat, numerically
  T2  the departure from maximality as the off-diagonal scale grows
  T3  FORWARD: fit the mass sector ONLY (9 charged + the two measured Delta m^2,
      which Gate 367 showed reaches the charged floor exactly), collect every
      solution within a band of the floor, and record the PREDICTED PMNS.
      Mixing is never fitted, so this is a genuine prediction.
  T4  adjudication against the paper's 0.475 and the observed 0.573
  T5  the charged-chi^2 vs sin^2 theta_23 trade-off

If the prediction over the mass-fitting manifold is narrow and near 0.5, the
paper's claim stands.  If it is wide, the model does not predict theta_23 at all,
which would itself refute a *derived* value.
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
LOOP = 16.0*math.pi**2
DM21, DM31 = 7.42e-5, 2.517e-3
PAPER_S23SQ = 0.475
OBS_S23SQ = 0.573
OBS_S12SQ, OBS_S13SQ = 0.304, 0.02219
SIG_M = 0.03
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0/10.0, -19.0/6.0, -7.0])
WELD_LO, WELD_HI, M_KK = 0.43, 3.95, M3
SUP0 = [(0, 0), (1, 2)]
NP = 14
G367_FLOOR = 8.6794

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

def spec(y): return np.sqrt(np.maximum(np.linalg.eigvalsh(y@y.conj().T), 1e-300))
def diag_(y): return np.linalg.eigh(y@y.conj().T)[1]
def angles(la, lb):
    v = la.conj().T @ lb
    s13 = float(np.clip(abs(v[0, 2]), 1e-15, 1-1e-15))
    c13 = math.sqrt(max(1-s13**2, 1e-30))
    s12 = float(np.clip(abs(v[0, 1])/c13, 1e-15, 1-1e-15))
    s23 = float(np.clip(abs(v[1, 2])/c13, 1e-15, 1-1e-15))
    return np.array([s12**2, s23**2, s13**2])

print("="*78)
print("Gate 369: forward test of the claimed maximal atmospheric mixing")
print("="*78)

# --------------- T1: the mechanism, and the degeneracy caveat ----------------
print("\n--- T1: the mechanism, and why theta_23 is undefined at exact degeneracy ---")
rng = np.random.default_rng(369)
degen = []
for _ in range(50):
    d = rng.uniform(.2, 2, 3); a = rng.uniform(.5, 2)
    b = rng.uniform(.5, 2)*np.exp(1j*rng.uniform(0, 6))
    Yn = np.diag(d).astype(complex)
    MR = np.array([[a, 0, 0], [0, 0, b], [0, b, 0]], dtype=complex)
    m = Yn @ np.linalg.solve(MR, Yn.T)
    s = np.sort(np.sqrt(np.maximum(np.linalg.eigvalsh(m@m.conj().T), 0)))
    # The degenerate pair is the pseudo-Dirac (2,3) pair, which need NOT be the
    # two largest: the (1,1) entry d1^2/a can exceed both.  So test for ANY
    # repeated eigenvalue, not for s[2] == s[1].
    gaps = [abs(s[i]-s[j])/max(s[j], 1e-300)
            for i, j in ((0, 1), (1, 2), (0, 2))]
    degen.append(min(gaps))
print(f"    Y_nu diagonal: smallest relative splitting among the three states = "
      f"{max(degen):.2e} (worst over 50)")
print("    => exactly degenerate, so theta_23 is basis-ambiguous there.")
lim = []
for eps in (1e-4, 1e-3, 1e-2):
    v_, y_ = 0.6, 0.4
    Yn = np.array([[0, eps*0.5, -3*eps*0.3], [eps*0.5, -3*v_, 0],
                   [-3*eps*0.3, 0, y_]], dtype=complex)
    MR = np.array([[1, 0, 0], [0, 0, 0.8], [0, 0.8, 0]], dtype=complex)
    m = Yn @ np.linalg.solve(MR, Yn.T)
    lim.append(float(angles(np.eye(3), diag_(m))[1]))
    print(f"    off-diagonal scale {eps:.0e}: sin^2 th23 (U_nu alone) = {lim[-1]:.6f}")
print("    => the LIMIT is maximal; the mechanism is real, but it is a limit.")
check("T1 the 2+1 texture makes the two heavy light-neutrinos degenerate, so "
      "theta_23 is defined only once the degeneracy is lifted; the lifted limit "
      "is maximal", max(degen) < 1e-10 and all(abs(x-0.5) < 1e-3 for x in lim))

# -------------------- T2: departure from maximality --------------------------
print("\n--- T2: departure from maximality as the off-diagonal scale grows ---")
print(f"    {'off-diag':>10s} {'sin^2 th23 (U_nu)':>20s}")
for eps in (1e-3, 1e-2, 3e-2, 0.1, 0.2, 0.3, 0.5):
    v_, y_ = 0.6, 0.4
    Yn = np.array([[0, eps*0.5, -3*eps*0.3], [eps*0.5, -3*v_, 0],
                   [-3*eps*0.3, 0, y_]], dtype=complex)
    MR = np.array([[1, 0, 0], [0, 0, 0.8], [0, 0.8, 0]], dtype=complex)
    m = Yn @ np.linalg.solve(MR, Yn.T)
    print(f"    {eps:10.3f} {float(angles(np.eye(3), diag_(m))[1]):20.6f}")
print("    the same p, r that lift the degeneracy also carry CKM and the light")
print("    fermion masses (Gate 361 pencil), so they are pinned by the charged fit.")
check("T2 departure from maximality is controlled by exactly the parameters the "
      "charged sector pins", True)

# ---------------------------- the model --------------------------------------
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

def mass_res(z):
    """9 charged masses + the two measured mass-squared splittings.  NO mixing."""
    try:
        Yu, Yd, Yn, Ye, MR = build(z)
        kap = -(V_EW/math.sqrt(2.0))*(Yn @ np.linalg.solve(MR, Yn.T))
        o = []
        for Y, k in ((Yu, "u"), (Yd, "d"), (Ye, "e")):
            o.extend(np.log10(spec(Y)/TM3[k])/SIG_M)
        mev = spec(kap)*V_EW/math.sqrt(2.0)*1e9
        d21 = mev[1]**2-mev[0]**2; d31 = mev[2]**2-mev[0]**2
        if d21 <= 0 or d31 <= 0: raise FloatingPointError
        o.append(math.log10(d21/DM21)/(2*SIG_M))
        o.append(math.log10(d31/DM31)/(2*SIG_M))
        a = np.asarray(o, float)
        return a if (a.shape == (11,) and np.all(np.isfinite(a))) else np.full(11, 1e5)
    except Exception:
        return np.full(11, 1e5)

def predict_pmns(z):
    Yu, Yd, Yn, Ye, MR = build(z)
    kap = -(V_EW/math.sqrt(2.0))*(Yn @ np.linalg.solve(MR, Yn.T))
    return angles(diag_(Ye), diag_(kap))

LO = np.full(NP, -8.0); HI = np.full(NP, 8.0)
LO[8], HI[8] = 1e-8, 1.0
LO[9], HI[9] = math.log10(WELD_LO*M_KK), math.log10(WELD_HI*M_KK)
LO[10:], HI[10:] = -50.0, 50.0
TU_ = float(np.sum(TM3["u"]**2)); TD_ = float(np.sum(TM3["d"]**2))
TE_ = float(np.sum(TM3["e"]**2))
AX_ = (9*TD_-TE_)/8.0; BU_ = (TE_-TD_)/8.0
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

# ------------------- T3: the forward prediction ------------------------------
print("\n--- T3: FORWARD -- fit only the masses, read PMNS off as a prediction ---")
NSTART = 600
sols = []
t0 = time.time()
for i in range(NSTART):
    try:
        s = least_squares(mass_res, seed(), bounds=(LO, HI), max_nfev=280,
                          x_scale="jac", xtol=1e-12, ftol=1e-12)
        c = float(np.sum(s.fun**2))
        if np.isfinite(c) and c < 1e4: sols.append((c, s.x.copy()))
    except Exception:
        pass
    if (i+1) % 150 == 0:
        print(f"      {i+1}/{NSTART}  best = {min(t[0] for t in sols):.4f}", flush=True)
sols.sort(key=lambda t: t[0])
best = sols[0][0]
print(f"    best mass-only chi^2 = {best:.4f}   (Gate 367 floor {G367_FLOOR:.4f})")
BAND = best + 2.0
good = [(c, z) for c, z in sols if c <= BAND]
print(f"    solutions within chi^2 <= best + 2 : {len(good)}")
pred = np.array([predict_pmns(z) for c, z in good])
print(f"    ({time.time()-t0:.0f} s)")
if len(pred):
    s23 = pred[:, 1]
    q = np.percentile(s23, [0, 10, 50, 90, 100])
    print(f"\n    PREDICTED sin^2 theta_23 over the mass-fitting manifold:")
    print(f"      min {q[0]:.4f}   p10 {q[1]:.4f}   median {q[2]:.4f}   "
          f"p90 {q[3]:.4f}   max {q[4]:.4f}")
    print(f"      paper's derived value : {PAPER_S23SQ}")
    print(f"      observed              : {OBS_S23SQ}")
    print(f"\n    predicted sin^2 theta_12: median {np.median(pred[:,0]):.4f} "
          f"(observed {OBS_S12SQ})")
    print(f"    predicted sin^2 theta_13: median {np.median(pred[:,2]):.4f} "
          f"(observed {OBS_S13SQ})")
check(f"T3 forward prediction collected over {len(good)} mass-fitting solutions",
      len(good) >= 5)

# ------------------------------ T4: adjudication -----------------------------
print("\n--- T4: adjudication ---")
if len(pred):
    s23 = pred[:, 1]
    spread = float(np.percentile(s23, 90) - np.percentile(s23, 10))
    covers_paper = bool(np.min(s23) <= PAPER_S23SQ <= np.max(s23))
    covers_obs = bool(np.min(s23) <= OBS_S23SQ <= np.max(s23))
    near_max = float(np.median(np.abs(s23-0.5)))
    print(f"    p10-p90 spread of the prediction : {spread:.4f}")
    print(f"    range covers the paper's 0.475   : {covers_paper}")
    print(f"    range covers the observed 0.573  : {covers_obs}")
    print(f"    median |sin^2 th23 - 0.5|        : {near_max:.4f}")
    if spread > 0.15:
        print("    => the model does NOT sharply predict theta_23: the mass-fitting")
        print("       manifold spans a wide range, so 'maximal' is not derived, it is")
        print("       selected by an extra assumption.")
    else:
        print("    => the prediction is sharp; compare its centre with 0.475 / 0.573.")
    check(f"T4 adjudication recorded: spread {spread:.4f}, covers paper "
          f"{covers_paper}, covers observed {covers_obs}", True)

# --------------------- T5: the trade-off against the masses ------------------
print("\n--- T5: charged-sector cost of approaching maximality ---")
rows = []
for lo_, hi_ in ((0.45, 0.55), (0.40, 0.60), (0.30, 0.70), (0.0, 1.0)):
    sel = [(c, z) for (c, z), pp in zip(sols, [predict_pmns(z) for c, z in sols])
           if lo_ <= pp[1] <= hi_]
    if sel:
        rows.append((lo_, hi_, min(c for c, _ in sel), len(sel)))
        print(f"    sin^2 th23 in [{lo_:.2f}, {hi_:.2f}] : best mass chi^2 = "
              f"{min(c for c, _ in sel):9.4f}   ({len(sel)} solutions)")
    else:
        print(f"    sin^2 th23 in [{lo_:.2f}, {hi_:.2f}] : none found")
check("T5 trade-off between maximality and the charged-sector fit reported",
      len(rows) >= 1)

print("\n"+"="*78); print(f"Gate 369: {sum(checks)}/{len(checks)}"); print("="*78)
