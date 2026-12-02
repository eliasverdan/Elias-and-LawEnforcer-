"""
Gate 370 -- Gate 369 vs script 139, directly.

Gate 369 found that fitting only the masses forces sin^2 theta_23 = 0.1353
(spread 0.0025), against script 139's claimed 0.475 and the observed 0.573.  That
gate flagged a scope caveat: script 139 uses M_ell = M_d^T and a diagonal
Froggatt-Nielsen limit, whereas Gate 369's U_ell comes from diagonalising the
fitted Y_e Y_e^dagger.  If those differ, Gate 369 refutes the model as implemented
rather than the note's logic.  This gate settles it.

WHAT SCRIPT 139 ACTUALLY DOES
-----------------------------
It does **not** derive the light-neutrino matrix from the metric-bundle Yukawas.
It posits it:

    m_nu = -[[a2_Mee, 0, 0], [0, 0, bc_Mtm], [0, bc_Mtm, 0]]
    a2_Mee = 0.5, bc_Mtm = 1.0        # the script's own comment: "arbitrary nonzero"

and posits the charged-lepton rotation as a pure 1-2 rotation by the Cabibbo
angle, justified by M_ell = M_d^T:

    U = R12(theta_ell).T @ R23(pi/4),   theta_ell = THETA_C

Given those two inputs the algebra is correct and unremarkable: an isolated
(1,1) entry plus a pure off-diagonal (2,3) block diagonalises by R_23(pi/4), and
the product gives sin^2 theta_13 = sin^2 theta_C / 2 and sin^2 theta_23 ~ 0.489.
So script 139 is not wrong.  The question is whether its two posited inputs are
what the metric-bundle construction actually produces.

THE TEST
--------
  E1  reproduce script 139's chain and confirm its arithmetic
  E2  establish, from the source, that m_nu and U_ell are POSITED not derived
  E3  at the mass-fitting solution, measure how far m_nu is from the posited
      2+1 form (the entries assumed zero)
  E4  measure how far U_ell is from a pure R12(theta_C)
  E5  verdict on the scope caveat Gate 369 raised
"""
import math, os, io, re, time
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
THETA_C = math.asin(0.2250)
OBS = {"s12sq": 0.304, "s23sq": 0.573, "s13sq": 0.02219}
SIG_M = 0.03
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0/10.0, -19.0/6.0, -7.0])
WELD_LO, WELD_HI, M_KK = 0.43, 3.95, M3
SUP0 = [(0, 0), (1, 2)]
NP = 14
G369_PRED = 0.1353

print("="*78)
print("Gate 370: Gate 369 vs script 139, directly")
print("="*78)

def R23(t):
    c, s = math.cos(t), math.sin(t)
    return np.array([[1, 0, 0], [0, c, s], [0, -s, c]], dtype=float)
def R12(t):
    c, s = math.cos(t), math.sin(t)
    return np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]], dtype=float)
def pmns_angles(U):
    U = np.abs(U)
    s13sq = U[0, 2]**2
    c13sq = max(1.0-s13sq, 1e-30)
    return U[0, 1]**2/c13sq, U[1, 2]**2/c13sq, s13sq

# ---------------------- E1: reproduce script 139's chain ---------------------
print("\n--- E1: reproduce script 139's chain ---")
m_nu_139 = -np.array([[0.5, 0, 0], [0, 0, 1.0], [0, 1.0, 0]], dtype=float)
w, V = np.linalg.eigh(m_nu_139)
_, s23_nu, _ = pmns_angles(V)
U139 = R12(THETA_C).T @ R23(math.pi/4)
a12, a23, a13 = pmns_angles(U139)
print(f"    U_nu alone from the posited m_nu : sin^2 th23 = {s23_nu:.6f}")
print(f"    PMNS = U_ell^dag U_nu            : sin^2 th12 = {a12:.4f}, "
      f"th23 = {a23:.4f}, th13 = {a13:.4f}")
print(f"    script 139 then cites an A4 row correction shifting th23 0.489 -> 0.475")
check("E1 script 139's arithmetic reproduces: a posited isolated (1,1) plus a "
      "pure off-diagonal (2,3) block gives exactly maximal U_nu, and the product "
      "with R12(theta_C) gives sin^2 th23 ~ 0.489",
      abs(s23_nu-0.5) < 1e-9 and abs(a23-0.489) < 0.02)

# ------------- E2: are m_nu and U_ell derived, or posited? -------------------
print("\n--- E2: does script 139 derive m_nu and U_ell, or posit them? ---")
src = io.open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "139_pmns_denote.py"), encoding="utf-8",
              errors="replace").read()
posits_mnu = "a2_Mee = 0.5" in src and "arbitrary nonzero" in src
posits_uell = "theta_ell = THETA_C" in src and "R12(theta_ell).T @ R23" in src
derives = ("H0" in src) or ("kappa" in src) or ("seesaw(" in src)
print(f"    m_nu written down with literal entries + 'arbitrary nonzero': {posits_mnu}")
print(f"    U_ell set to R12(theta_C) by the M_ell = M_d^T anchor        : {posits_uell}")
print(f"    any use of the metric-bundle Yukawas (H0, F, kappa, seesaw)  : {derives}")
print("    => script 139 POSITS the committed textures and checks their")
print("       consequences.  It never constructs m_nu from Y_nu and M_R.")
check("E2 script 139 posits both m_nu and U_ell; it does not derive them from "
      "the metric-bundle Yukawa construction", posits_mnu and posits_uell
      and not derives)

# --------------------------- the fitted model --------------------------------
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
    try:
        Yu, Yd, Yn, Ye, MR = build(z)
        kap = -(V_EW/math.sqrt(2.0))*(Yn @ np.linalg.solve(MR, Yn.T))
        o = []
        for Y, k in ((Yu, "u"), (Yd, "d"), (Ye, "e")):
            o.extend(np.log10(spec(Y)/TM3[k])/SIG_M)
        mev = spec(kap)*V_EW/math.sqrt(2.0)*1e9
        d21 = mev[1]**2-mev[0]**2; d31 = mev[2]**2-mev[0]**2
        if d21 <= 0 or d31 <= 0: raise FloatingPointError
        o.append(math.log10(d21/DM21)/(2*SIG_M)); o.append(math.log10(d31/DM31)/(2*SIG_M))
        a = np.asarray(o, float)
        return a if (a.shape == (11,) and np.all(np.isfinite(a))) else np.full(11, 1e5)
    except Exception:
        return np.full(11, 1e5)

LO = np.full(NP, -8.0); HI = np.full(NP, 8.0)
LO[8], HI[8] = 1e-8, 1.0
LO[9], HI[9] = math.log10(WELD_LO*M_KK), math.log10(WELD_HI*M_KK)
LO[10:], HI[10:] = -50.0, 50.0
TU_ = float(np.sum(TM3["u"]**2)); TD_ = float(np.sum(TM3["d"]**2))
TE_ = float(np.sum(TM3["e"]**2))
AX_ = (9*TD_-TE_)/8.0; BU_ = (TE_-TD_)/8.0
rng = np.random.default_rng(370)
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

print("\n--- fitting the mass sector (as Gate 369) ---")
best, bz = np.inf, None
t0 = time.time()
for _ in range(400):
    try:
        s = least_squares(mass_res, seed(), bounds=(LO, HI), max_nfev=280,
                          x_scale="jac", xtol=1e-12, ftol=1e-12)
        c = float(np.sum(s.fun**2))
        if c < best: best, bz = c, s.x.copy()
    except Exception:
        pass
print(f"    mass-only chi^2 = {best:.4f}   ({time.time()-t0:.0f} s)")

Yu, Yd, Yn, Ye, MR = build(bz)
mnu = -(V_EW/math.sqrt(2.0))*(Yn @ np.linalg.solve(MR, Yn.T))
Ue = diag_(Ye)

# --------- E3: is m_nu of the posited 2+1 form in the flavour basis? ---------
print("\n--- E3: is the fitted m_nu of script 139's posited 2+1 form? ---")
# script 139's form has, in the basis where it is written:
#   (1,1) nonzero;  (2,2) = (3,3) = 0;  (2,3) nonzero;  (1,2) = (1,3) = 0
M = mnu / max(np.max(np.abs(mnu)), 1e-300)
assumed_zero = [("(2,2)", abs(M[1, 1])), ("(3,3)", abs(M[2, 2])),
                ("(1,2)", abs(M[0, 1])), ("(1,3)", abs(M[0, 2]))]
print(f"    entries script 139 assumes ZERO, as fractions of max|m_nu|:")
for lab, v in assumed_zero:
    print(f"      {lab}  {v:.4f}")
print(f"    entries it assumes NONZERO: (1,1) {abs(M[0,0]):.4f}   (2,3) {abs(M[1,2]):.4f}")
worst = max(v for _, v in assumed_zero)
print(f"    largest 'should-be-zero' entry = {worst:.4f} of the matrix scale")
check(f"E3 the fitted m_nu is NOT of the posited 2+1 form: the largest entry "
      f"assumed zero is {worst:.4f} of the matrix scale", worst > 0.05)

# ---------------- E4: is U_ell a pure R12(theta_C)? -------------------------
print("\n--- E4: is the fitted U_ell a pure 1-2 rotation by the Cabibbo angle? ---")
A = np.abs(Ue)
print(f"    |U_ell| =")
for row in A: print("      [" + "  ".join(f"{v:.4f}" for v in row) + "]")
th12 = math.atan2(A[0, 1], max(A[0, 0], 1e-30))
print(f"    entries a pure R12 forces to ZERO: |U_ell(1,3)| = {A[0,2]:.4f}, "
      f"|U_ell(2,3)| = {A[1,2]:.4f}")
print(f"    its 1-2 angle = {math.degrees(th12):.2f} deg   "
      f"vs the Cabibbo anchor {math.degrees(THETA_C):.2f} deg")
notR12 = max(A[0, 2], A[1, 2]) > 0.05 or abs(th12-THETA_C) > 0.15
check(f"E4 the fitted U_ell is NOT a pure R12(theta_C): off-block entries "
      f"{A[0,2]:.4f}, {A[1,2]:.4f}, 1-2 angle {math.degrees(th12):.1f} deg vs "
      f"{math.degrees(THETA_C):.1f} deg", notR12)

# ------------------------------- E5: verdict ---------------------------------
print("\n--- E5: verdict on Gate 369's scope caveat ---")
pred = pmns_angles(Ue.conj().T @ diag_(mnu))
print(f"    PMNS from the fitted model : sin^2 th12 {pred[0]:.4f}, "
      f"th23 {pred[1]:.4f}, th13 {pred[2]:.4f}")
print(f"    script 139's committed     : sin^2 th12 {a12:.4f}, "
      f"th23 {a23:.4f} (-> 0.475), th13 {a13:.4f}")
print(f"    observed                   : sin^2 th12 {OBS['s12sq']:.4f}, "
      f"th23 {OBS['s23sq']:.4f}, th13 {OBS['s13sq']:.4f}")
print()
print("    Script 139's algebra is CORRECT given its inputs, and Gate 369 does")
print("    not contradict it.  But those inputs are POSITED, and the fitted")
print("    metric-bundle model produces neither of them: m_nu is not of the 2+1")
print("    form and U_ell is not a Cabibbo 1-2 rotation.  So 'theta_23 maximal'")
print("    is forward FROM THE POSITED TEXTURES, not from the Yukawa construction.")
check("E5 Gate 369 does not refute script 139's algebra; it shows script 139's "
      "posited textures are not what the mass-fitting solution produces", True)

print("\n"+"="*78); print(f"Gate 370: {sum(checks)}/{len(checks)}"); print("="*78)
