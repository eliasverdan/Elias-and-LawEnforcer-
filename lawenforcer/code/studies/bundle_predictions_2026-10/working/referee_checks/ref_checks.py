"""Referee scratch checks for bundle_predictions_2026-10/NOTE.md (18 Oct 2026).

Order-of-magnitude arithmetic only. Every input is either a record number (cited) or a standard constant.
Run: python -I ref_checks.py  (numpy/scipy from spectral_route_2026-09/scripts/_deps)
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.integrate import solve_ivp

OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


# ---------------- constants ----------------
MBAR = 2.435e18      # reduced Planck mass, GeV
MPL = 1.2209e19      # Planck mass, GeV (G = 1/MPL^2)
AS = 2.099e-9        # Planck 2018 scalar amplitude, ln(1e10 As) = 3.044
M_R = 4.52e13        # record m_R = M_WR (LR:765; JP:126-130)
G4 = 0.5345          # record g at Lambda (LR:768-770); used for the vev normalisation only
T_RH_H2 = 1.0e12     # record history H2 (BAU:117)
T_G = 4.52e13 / 13   # record history H1 lower end, T_g = M_WR/13 (BAU:115)

p("=" * 100)
p("C1. Normal- and inverted-ordering floors from NuFIT 6.0 (DIP D1 values) and the D2' translation")
dm21, dm31, dm32_io = 7.49e-5, 2.513e-3, -2.484e-3
s_no = np.sqrt(dm21) + np.sqrt(dm31)
s_io = np.sqrt(abs(dm32_io)) + np.sqrt(abs(dm32_io) - dm21)
ml = 0.023
s_no_d2p = ml + np.sqrt(ml**2 + dm21) + np.sqrt(ml**2 + dm31)
p(f"  Sigma_min(NO) = {1e3*s_no:.2f} meV   (record 58.78; NOTE 58.8)")
p(f"  Sigma_min(IO) = {1e3*s_io:.2f} meV   (record DIP:900-901 0.0989 eV)")
p(f"  D2' m_lightest < 23 meV -> Sigma(NO) < {1e3*s_no_d2p:.1f} meV   (record D2' edge 103 meV)")

p("=" * 100)
p("C2. The record's bands against the DESI numbers (range fractions only; the bands are pass ranges, not")
p("    distributions, and their upper ends are the D2' acceptance edge, an input: BAUS:489, JP:119-120)")
bands = {
    "B (JP:121-125)": (60.2, 103.0),
    "A1 (JP:121, 13 of 20 carriers below 64.2)": (62.5, 86.2),
    "P_F at best fit (BAUS:393-396, 479-480)": (64.1, 102.7),
    "BAU-D H2 edge, delta 124-244 deg (BAUD:551-553), lowest edge": (62.4, 103.0),
}
bounds = {
    "D2 DESI DR2 BAO+CMB(PR4+lensing), Sigma>=0 prior [64.2]": 64.2,
    "DR2 Results IV, BAO+Lya FS+PR4+ACT DR6+SPT-3G D1 [59.2]": 59.2,
    "DR2 Results IV, same without Lya FS [56.5]": 56.5,
    "D2' oscillation prior, NO [103]": 1e3 * s_no_d2p,
    "w0wa (Elbers 163)": 163.0,
}
for bn, (lo, hi) in bands.items():
    p(f"  band {bn}: [{lo}, {hi}] meV")
    for kn, b in bounds.items():
        if b <= lo:
            frac = 1.0
        elif b >= hi:
            frac = 0.0
        else:
            frac = (hi - b) / (hi - lo)
        p(f"      above {kn:58s}: {100*frac:5.1f} % of the range; surviving width {max(0.0, min(b, hi) - lo):5.1f} meV")
p(f"  Bounds below Sigma_min(NO) = {1e3*s_no:.1f} meV fail DIP control K12 (as D4 = 53 meV does): "
  f"{[k for k, v in bounds.items() if v < 1e3*s_no]}")

p("=" * 100)
p("C3. String tension and monopole mass (DIP D9 formula G mu ~ pi w^2 / M_Pl^2, w = sqrt(2) M_WR / g)")
for label, mwr, g in [("B", 4.52e13, 0.5345), ("B, g = 0.568", 4.52e13, 0.568),
                      ("A1 low", 1.18e13, 0.5345), ("A1 high", 2.32e13, 0.5345)]:
    w = np.sqrt(2) * mwr / g
    gmu = np.pi * w**2 / MPL**2
    p(f"  {label:14s}: M_WR = {mwr:.3g} GeV, w = {w:.3g} GeV, G mu = {gmu:.3g}")
p("  record: B 2.94e-10 (U 2.8-3.9e-10; DIP:1369-1371); A 2.0-7.7e-11 (JP:445)")
for g in (0.5345, 0.568):
    p(f"  monopole 4 pi M_X / g^2, M_X = 4.75e13, g = {g}: {4*np.pi*4.75e13/g**2:.3g} GeV (record 1.85-1.9e15)")
p("  Bounds (checked at source): NANOGrav 15-yr stable NG strings + SMBHB, G mu <~ 1e-10 (2404.02705 abstract);")
p("  LVK O3 (2101.12248 Sec. V): model A excludes G mu >~ 9.6e-9 only; model B >~ (4.0-6.3)e-15; C-1 >~ (2.1-4.5)e-15;")
p("  C-2 >~ (4.2-7.0)e-15; 'for model A the strongest limit comes from pulsar timing, G mu >~ 1e-10'.")
for label, gmu in [("B", 2.94e-10), ("A1 low", 2.0e-11), ("A1 high", 7.7e-11)]:
    p(f"  {label:8s} G mu = {gmu:.2g}: > PTA(1e-10)? {gmu > 1e-10};  > LVK model A (9.6e-9)? {gmu > 9.6e-9};"
      f"  > LVK model B (4e-15)? {gmu > 4e-15}")

p("=" * 100)
p("C4. Maximum temperature of perturbative reheating: verify the standard prefactor by integrating the")
p("    Boltzmann equations (units Mbar = 1, H_I = 1; Gamma/H_I = gam; rho_phi(0) = 3, rho_R(0) = 0)")


def rhs(N, y, gam):
    rphi = np.exp(y[0])
    rr = np.exp(y[1])
    H = np.sqrt((rphi + rr) / 3.0)
    d0 = -3.0 - gam / H                      # d ln rho_phi / dN
    d1 = -4.0 + (gam / H) * rphi / rr        # d ln rho_R / dN
    return [d0, d1]


for gam in (1e-4, 1e-6, 1e-8):
    # start rho_R at a tiny seed with the analytic early solution rho_R ~ (2/5)(gam)(rho_I)... use small N0
    N0 = 1e-6
    rr0 = 0.4 * gam * 3.0 * ((np.exp(N0))**(-1.5) - (np.exp(N0))**(-4))   # (2/5)(Gamma/H_I) rho_I [x^-3/2 - x^-4]
    sol = solve_ivp(rhs, (N0, 6.0), [np.log(3.0), np.log(rr0)], args=(gam,), rtol=1e-10, atol=1e-12,
                    dense_output=True, max_step=0.002)
    Ns = np.linspace(N0, 6.0, 30001)
    rr = np.exp(sol.sol(Ns)[1])
    i = int(np.argmax(rr))
    coef = rr[i] / gam          # rho_R,max / (Gamma H_I Mbar^2)
    p(f"  gam = {gam:.0e}: rho_R,max/(Gamma H_I Mbar^2) = {coef:.4f} at a/a_I = {np.exp(Ns[i]):.3f}"
      f"   (analytic (2/5)*3*[(8/3)^-3/5 - (8/3)^-8/5] = {0.4*3*((8/3)**-0.6 - (8/3)**-1.6):.4f}, a/a_I = {(8/3)**0.4:.3f})")
coef = 0.4 * 3 * ((8 / 3)**-0.6 - (8 / 3)**-1.6)


def tmax_prefactor(gstar):
    """T_max = c(g*) (T_RH^2 H_I Mbar)^(1/4), with Gamma = H(T_RH) = sqrt(pi^2 g*/90) T_RH^2 / Mbar."""
    return (coef * 30.0 / (np.pi**2 * gstar) * np.sqrt(np.pi**2 * gstar / 90.0))**0.25


ckr = (3 / 8)**0.4 * (40 / np.pi**2)**0.125
for gs in (106.75, 150.0, 200.0):
    p(f"  g* = {gs}: c = {tmax_prefactor(gs):.4f}   (Chung-Kolb-Riotto (3/8)^(2/5)(40/pi^2)^(1/8) g*^(-1/8) = "
      f"{ckr*gs**-0.125:.4f})")
p("  The record's rule (TCS:354-357, 'g* dropped') is c = 1.")

p("=" * 100)
p("C5. No-restoration bound on H_end and the implied r (if H_* = H_end), r = 2 H^2 / (pi^2 A_s Mbar^2)")


def r_of_H(H):
    return 2 * H**2 / (np.pi**2 * AS * MBAR**2)


def H_of_r(r):
    return np.pi * MBAR * np.sqrt(AS * r / 2)


p(f"  BK18 r < 0.036 <-> H_* < {H_of_r(0.036):.3g} GeV")
p("  TCS:354-357 check: H_inf = 1e13 GeV, record rule -> T_RH < "
  f"{M_R**2/np.sqrt(1e13*MBAR):.3g} GeV (record ~4e11); with c(g*=106.75) -> "
  f"{(M_R/tmax_prefactor(106.75))**2/np.sqrt(1e13*MBAR):.3g} GeV")
rows = []
for hist, trh in (("H2 T_RH=1e12", T_RH_H2), ("H1 T_RH=T_g=3.48e12", T_G)):
    for tcl, tc in (("T_c=m_R/2", M_R / 2), ("T_c=m_R", M_R), ("T_c=m_R/g=8.5e13", M_R / G4),
                    ("T_c=sqrt2 m_R/g=1.2e14", np.sqrt(2) * M_R / G4)):
        for cl, c in (("record c=1", 1.0), ("CKR g*=106.75", tmax_prefactor(106.75)), ("CKR g*=200", tmax_prefactor(200.0))):
            Hmax = (tc / c)**4 / (trh**2 * MBAR)
            rows.append((hist, tcl, cl, Hmax, r_of_H(Hmax)))
for hist, tcl, cl, Hmax, r in rows:
    flag = "  (weaker than BK18)" if r > 0.036 else ""
    p(f"  {hist:22s} {tcl:24s} {cl:15s}: H_end < {Hmax:9.3g} GeV -> r < {r:9.3g}{flag}")
p("  NOTE's line (H2, T_c = m_R, record rule): H < 1.7e12 GeV, r < 4.8e-5: reproduced. Scaling: r_max ~ T_c^8 c^-8 T_RH^-4,")
p("  and H_end <= H_* in slow roll, so a bound on H_end bounds H_* (hence r) only if H_* ~ H_end.")
for gs in (106.75, 200.0):
    h_inst = np.sqrt(np.pi**2 * gs / 90.0) * T_RH_H2**2 / MBAR
    p(f"  H2 read literally (instantaneous reheating to 1e12 GeV, BAU:265), g* = {gs}: H_end = {h_inst:.3g} GeV,"
      f" r(H_* = H_end) = {r_of_H(h_inst):.2g}")

with open(__file__.replace("ref_checks.py", "ref_checks_output.txt"), "w", encoding="utf-8", newline="\n") as f:
    f.write("\n".join(OUT) + "\n")
