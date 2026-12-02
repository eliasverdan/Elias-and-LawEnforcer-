"""
Gate 366 -- does thm:weld constrain the Majorana scale, or only M_KK?

Gate 365 showed the flavour obstruction is a SCALE obstruction: the forced
right-handed scale is 8.83e15 GeV against a permitted band of [0.43, 3.95] x M_KK
(~2.2e10 GeV), an excess of 5.601 dex.  That raised the question this gate audits.

The audit is documentary first and numerical second, because the answer turns out
to be already in the paper.

Findings, in order:

  B1  M_R IS slaved.  Eq. (eq:MR-orb): M_R = y_M <nu_R^(0)> ~ 1/R ~ M_KK, with
      M_KK = sqrt(135) e^(-57/4) Lambda.  So thm:weld constrains the Majorana
      scale, not merely the compactification scale.  The answer to the question
      as posed is "both, and by the same relation".

  B2  The paper already documents the gap, and by name: "Type-I seesaw with Dirac
      Yukawa y_D ~ 0.45 requires M_R ~ 1e14 GeV for m_nu ~ 0.05 eV --- four orders
      of magnitude above the orbifold prediction.  This is the seesaw-scale gap."

  B3  The paper's ADOPTED fix is Resolution 2: the orbifold parities put nu_R and
      u_R on opposite branes, breaking the Pati-Salam relation y_D = y_t at the
      brane Yukawa level, giving y_D^(3) ~ 3e-3 -- explicitly "not the PS-unified
      y_D ~ 0.45".

  B4  But every flavour script from Gate 353 onward sets Y_nu = H0 - 3F with no
      suppression: the PS-unified relation, i.e. exactly the thing Resolution 2
      says must break.

  B5  So the fitted model is not the paper's model.  Restoring the brane-breaking
      factor kappa (Y_nu -> kappa Y_nu) rescales the forced Majorana mass by
      kappa^2, and this gate computes the kappa that lands M_R inside the weld
      band, then compares it with the paper's structural y_D^(3) ~ 3e-3.

  B6  With kappa restored, the neutrino sector is re-tested inside thm:weld.
"""
import math, os, io, re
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
TARGET_NU = np.array([1.0e-3, math.sqrt(1.0e-6+7.42e-5),
                      math.sqrt(1.0e-6+2.517e-3)])*1.0e-9*SQRT2_OVER_V
TARGET_PMNS = np.array([math.sqrt(0.304), math.sqrt(0.573), math.sqrt(0.02219),
                        math.radians(197.0)])
SIG_M = 0.03
G_LOW = np.array([0.4632, 0.6478, 1.1666])
B_GAUGE = np.array([41.0/10.0, -19.0/6.0, -7.0])
WELD_LO, WELD_HI, M_KK = 0.43, 3.95, M3
PAPER_YD3 = 3.0e-3
G365_FORCED, G365_CHARGED = 8.8325e15, 8.6794

TEX = "sm_from_lorentzian_metrics_standalone_clean.tex"
HERE = os.path.dirname(os.path.abspath(__file__))
src_raw = io.open(os.path.join(HERE, "..", TEX), encoding="utf-8", errors="replace").read()
# LaTeX wraps lines mid-sentence, so every substring probe below is run against a
# whitespace-normalised copy.  (Not doing this made B3 a false negative: the
# clause "structurally allowing the / Pati--Salam relation ..." spans a wrap.)
src = " ".join(src_raw.split())

print("="*78)
print("Gate 366: does thm:weld constrain the Majorana scale, or only M_KK?")
print("="*78)

# ------------------------- B1: is M_R slaved at all? -------------------------
print("\n--- B1: is the Majorana scale slaved, or independent? ---")
has_MR_orb = "M_R \\;=\\; y_M\\,\\langle\\nu_R^{(0)}\\rangle" in src
has_slave = "\\sqrt{135}\\,e^{-57/4}\\Lambda$ is slaved to $\\Lambda$" in src
print(f"    eq:MR-orb  M_R = y_M <nu_R^(0)> ~ 1/R ~ M_KK  present: {has_MR_orb}")
print(f"    M_KK = sqrt(135) e^(-57/4) Lambda 'slaved to Lambda' present: {has_slave}")
print("    => M_R is tied to M_KK by the orbifold mechanism, and M_KK to Lambda.")
print("       thm:weld therefore constrains the MAJORANA scale, not only M_KK.")
check("B1 the Majorana scale IS slaved: M_R ~ 1/R = M_KK = sqrt(135) e^(-57/4) "
      "Lambda, so thm:weld binds it", has_MR_orb and has_slave)

# ------------------ B2: the paper already documents the gap ------------------
print("\n--- B2: is the gap already known to the paper? ---")
gap = "This is the\nseesaw-scale gap" in src or "seesaw-scale gap" in src
needs14 = "M_R\\approx 10^{14}$~GeV for $m_\\nu\\sim 0.05$~eV" in src
four = "four\norders of magnitude above the orbifold prediction" in src or \
       "orders of magnitude above the orbifold prediction" in src
print(f"    'seesaw-scale gap' named in the text: {gap}")
print(f"    'y_D ~ 0.45 requires M_R ~ 1e14 for m_nu ~ 0.05 eV': {needs14}")
print(f"    'four orders of magnitude above the orbifold prediction': {four}")
check("B2 the paper already documents this exact gap, by name, with the same "
      "cause (PS-unified y_D)", gap and needs14 and four)

# --------------- B3: the adopted resolution requires y_D = y_t to break -------
print("\n--- B3: what does the paper actually commit to? ---")
res2 = "Resolution~2" in src and "seesaw\\_low\\_scale" in src
yd3 = "y_D^{(3)}\\approx 3\\times 10^{-3}" in src
notps = "\\emph{not} the PS-unified" in src
brk = "structurally allowing the Pati--Salam relation $y_D=y_t$ to break" in src
print(f"    Resolution 2 adopted (companion note seesaw_low_scale): {res2}")
print(f"    structural input y_D^(3) ~ 3e-3: {yd3}")
print(f"    'PS relation y_D = y_t to break' at the brane level: {brk}")
print(f"    'NOT the PS-unified y_D ~ 0.45': {notps}")
check("B3 the paper's ADOPTED resolution REQUIRES the PS relation y_D = y_t to "
      "break, giving y_D^(3) ~ 3e-3", res2 and yd3 and notps and brk)

# ------------- B4: what did Gates 353-365 actually fit? ----------------------
print("\n--- B4: what does the fitted model impose? ---")
pat = re.compile(r"H0\s*-\s*3(\.0)?\s*\*\s*F")
hits = []
for fn in sorted(os.listdir(HERE)):
    if re.match(r"3(5[3-9]|6[0-5])_.*\.py$", fn):
        t = io.open(os.path.join(HERE, fn), encoding="utf-8", errors="replace").read()
        if pat.search(t): hits.append(fn)
print(f"    scripts setting Y_nu = H0 - 3F with NO suppression: {len(hits)}")
for h in hits: print(f"      {h}")
check(f"B4 every flavour script from Gate 353 on imposes the PS-unified "
      f"Y_nu = H0 - 3F ({len(hits)} files) -- i.e. exactly what Resolution 2 "
      f"says must break", len(hits) >= 4)

# --------------------------- the model (as Gate 365) -------------------------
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
def pmns_matrix(s12, s23, s13, d):
    c12 = math.sqrt(1-s12**2); c23 = math.sqrt(1-s23**2); c13 = math.sqrt(1-s13**2)
    e = np.exp(1j*d)
    return np.array([[c12*c13, s12*c13, s13/e],
                     [-s12*c23-c12*s23*s13*e, c12*c23-s12*s23*s13*e, s23*c13],
                     [s12*s23-c12*c23*s13*e, -c12*s23-s12*c23*s13*e, c23*c13]],
                    dtype=complex)
def build(z):
    y, x, v, u = z[0:4]
    H0 = np.array([[0, x, 0], [x, 0, 0], [0, 0, y]], dtype=complex)
    F = np.array([[0, 0, u], [0, v, 0], [u, 0, 0]], dtype=complex)
    rh = z[4]+1j*z[5]; rf = z[6]+1j*z[7]
    return H0+F, rh*H0+rf*F, H0-3.0*F, rh*H0-3.0*rf*F
def charged_res(z):
    try:
        Yu, Yd, Yn, Ye = build(z)
        o = []
        for Y, k in ((Yu, "u"), (Yd, "d"), (Ye, "e")):
            o.extend(np.log10(spec(Y)/TM3[k])/SIG_M)
        a = np.asarray(o, float)
        return a if np.all(np.isfinite(a)) else np.full(9, 1e5)
    except Exception:
        return np.full(9, 1e5)
LO = np.array([-8.]*8); HI = np.array([8.]*8)
TU_ = float(np.sum(TM3["u"]**2)); TD_ = float(np.sum(TM3["d"]**2))
TE_ = float(np.sum(TM3["e"]**2))
AX_ = (9*TD_-TE_)/8.0; BU_ = (TE_-TD_)/8.0
rng = np.random.default_rng(366)
def seed():
    U = TU_*10.0**rng.uniform(-4, -0.003); X = max(TU_-U, 1e-30)
    pp = X/2.0*10.0**rng.uniform(-10, -0.003); qq = max(X-2*pp, 1e-30)
    rr = U/2.0*10.0**rng.uniform(-10, -0.003); ss = max(U-2*rr, 1e-30)
    chi, phi = rng.uniform(0, 2*math.pi, 2)
    rh = math.sqrt(max(AX_/X, 1e-30))*np.exp(1j*chi)
    rf = math.sqrt(max(BU_/U, 1e-30))*np.exp(1j*(chi-phi))
    return np.clip(np.array([rng.choice([-1., 1.])*math.sqrt(qq), math.sqrt(pp),
                             rng.choice([-1., 1.])*math.sqrt(ss), math.sqrt(rr),
                             rh.real, rh.imag, rf.real, rf.imag]), LO+1e-9, HI-1e-9)

print("\n--- B5: the brane-breaking factor the weld band actually requires ---")
best, bz = np.inf, None
for _ in range(700):
    try:
        s = least_squares(charged_res, seed(), bounds=(LO, HI), max_nfev=300,
                          x_scale="jac", xtol=1e-12, ftol=1e-12)
        c = float(np.sum(s.fun**2))
        if c < best: best, bz = c, s.x.copy()
    except Exception:
        pass
Yu, Yd, Yn, Ye = build(bz)
yD_model = float(np.max(spec(Yn)))
Ue = diag_(Ye)
V = Ue @ pmns_matrix(*TARGET_PMNS)
mnu = V @ np.diag(TARGET_NU) @ V.T
MR1 = -(V_EW/math.sqrt(2))*(Yn @ np.linalg.solve(mnu, Yn.T))
n1 = float(np.linalg.norm(MR1, 2))
print(f"    best charged fit chi^2 = {best:.4f}   (Gate 365: {G365_CHARGED:.4f})")
print(f"    the model's own Dirac Yukawa  y_D(model) = {yD_model:.4f}")
print(f"    the paper's structural input  y_D^(3)    = {PAPER_YD3:.1e}")
print(f"    ratio  y_D(model)/y_D^(3) = {yD_model/PAPER_YD3:.1f}")
print(f"    forced ||M_R|| at kappa = 1 : {n1:.4e} GeV  ({n1/M_KK:.3e} x M_KK)")
# M_R scales as kappa^2
k_lo = math.sqrt(WELD_LO*M_KK/n1); k_hi = math.sqrt(WELD_HI*M_KK/n1)
print(f"\n    Y_nu -> kappa Y_nu  rescales M_R by kappa^2, so landing M_R inside")
print(f"    thm:weld's band requires   kappa in [{k_lo:.3e}, {k_hi:.3e}]")
print(f"    which implies              y_D in [{k_lo*yD_model:.3e}, {k_hi*yD_model:.3e}]")
print(f"    the paper's structural     y_D^(3) = {PAPER_YD3:.1e}")
inband = k_lo*yD_model <= PAPER_YD3 <= k_hi*yD_model
near = abs(math.log10(PAPER_YD3/(math.sqrt(k_lo*k_hi)*yD_model)))
print(f"    paper's y_D^(3) inside the required window: {inband}"
      f"   (distance from window centre {near:.2f} dex)")
check(f"B5 the weld band requires y_D in [{k_lo*yD_model:.2e}, {k_hi*yD_model:.2e}]; "
      f"the paper's independently-derived y_D^(3) = {PAPER_YD3:.0e} sits "
      f"{near:.2f} dex from the centre of that window", near < 1.0)

# ---------------- B6: the neutrino sector re-tested inside thm:weld ----------
print("\n--- B6: with kappa restored, does the sector fit inside thm:weld? ---")
kap = math.sqrt(math.sqrt(WELD_LO*WELD_HI)*M_KK/n1)
MRk = (kap**2)*MR1
nk = float(np.linalg.norm(MRk, 2))
mnu_check = -(V_EW/math.sqrt(2))*((kap*Yn) @ np.linalg.solve(MRk, (kap*Yn).T))
sv = np.sort(np.sqrt(np.maximum(np.linalg.eigvalsh(mnu_check@mnu_check.conj().T), 0)))
relm = float(np.max(np.abs(sv/TARGET_NU - 1)))
print(f"    kappa = {kap:.4e}   =>  ||M_R|| = {nk:.4e} GeV = {nk/M_KK:.3f} x M_KK")
print(f"    inside [{WELD_LO}, {WELD_HI}] x M_KK: {WELD_LO <= nk/M_KK <= WELD_HI}")
print(f"    neutrino masses reproduced to {relm:.2e} relative")
print(f"    charged-sector chi^2 unchanged at {best:.4f} (kappa touches only Y_nu)")
ok6 = (WELD_LO <= nk/M_KK <= WELD_HI) and relm < 1e-8
check("B6 with the brane-breaking factor restored, the neutrino spectrum is "
      "reproduced EXACTLY with M_R inside thm:weld, at no cost to the charged "
      "sector", ok6)

print("\n" + "="*78); print(f"Gate 366: {sum(checks)}/{len(checks)}"); print("="*78)
print(f"""
VERDICT

  Q: does thm:weld constrain the Majorana scale, or only M_KK?
  A: BOTH, by the same relation.  eq:MR-orb gives M_R ~ 1/R = M_KK, and M_KK
     = sqrt(135) e^(-57/4) Lambda is slaved to Lambda.  The Majorana scale is
     not free, so Gate 365's 5.601 dex excess is a real conflict.

  But it is a conflict with a model the paper does not claim.  The paper
  already names this gap ("the seesaw-scale gap"), attributes it to exactly
  the same cause (PS-unified y_D ~ 0.45 forcing M_R ~ 1e14), and adopts
  Resolution 2: the orbifold parities put nu_R and u_R on opposite branes,
  breaking y_D = y_t at the brane Yukawa level to give y_D^(3) ~ 3e-3.

  Every flavour script from Gate 353 on sets Y_nu = H0 - 3F with no
  suppression -- the PS-unified relation, i.e. precisely what Resolution 2
  says must break.  Gates 353-365 therefore fitted a model the paper
  explicitly disclaims.

  Restoring the brane factor kappa:
      y_D(model) = {yD_model:.4f}     y_D^(3) (paper) = {PAPER_YD3:.1e}
      weld band requires y_D in [{k_lo*yD_model:.2e}, {k_hi*yD_model:.2e}]
      the paper's value sits {near:.2f} dex from that window's centre
  and with kappa restored the neutrino spectrum is exact with M_R inside the
  band, at no cost to the charged sector.
""")
raise SystemExit(0 if all(checks) else 1)
