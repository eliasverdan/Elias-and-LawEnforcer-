# F2 check: scalon mass vs R^2 scalaron mass.  Run: py -3.11 f2_checks.py > f2_checks_output.txt
# Inputs marked [R] are read from the record (files cited in REPORT_F2.txt); [M] are from memory (literature).
import math
import numpy as np

Mbar = 2.435e18          # reduced Planck mass, GeV [M]
As = 2.1e-9              # scalar amplitude at k = 0.05/Mpc [M] (Planck 2018: ln(1e10 A_s) = 3.044 -> 2.10e-9)
mR = 4.518e13            # [R] scan s.0.2
bench = {                # [R] reheating_field_scoping_2026-11-11/working/rhf_numbers_run1_output.txt l.2, l.31
    "C1": dict(B=8.13063e-3, v=1.36337e14, MWR=5.21527e13, K=0.0195604),
    "X5": dict(B=8.04979e-3, v=1.34565e14, MWR=5.14672e13, K=0.0178407),
}

print("=" * 110)
print("PART 1. Scalon mass from the record's stored B and v:  m_s = sqrt(8 B) v")
for k, b in bench.items():
    ms = math.sqrt(8 * b["B"]) * b["v"]
    b["ms"] = ms
    print("  %s: B %.5e  v %.5e  m_s %.4e GeV = %.4f M_WR = %.4f m_R ; sqrt(B) v = %.3e ; k = M_WR/m_R = %.3f"
          % (k, b["B"], b["v"], ms, ms / b["MWR"], ms / mR, math.sqrt(b["B"]) * b["v"], b["MWR"] / mR))
print("  Spread over the record's wider families (ratios [R], products [C]):")
print("   GL-O table (SCOPING_GLI_GLO l.69-70): class I  8B 0.061-0.065, v 1.73-1.99e14 -> m_s %.2e - %.2e"
      % (math.sqrt(0.061) * 1.73e14, math.sqrt(0.065) * 1.99e14))
print("                                         class S  8B 0.065-0.069, v 1.33-1.54e14 -> m_s %.2e - %.2e"
      % (math.sqrt(0.065) * 1.33e14, math.sqrt(0.069) * 1.54e14))
print("   GL-C C3 thresholds: scalon 0.688-0.734 M_WR, M_WR 2.71e13-7.68e13 -> m_s %.2e - %.2e"
      % (0.734 * 2.7108e13, 0.688 * 7.6806e13))
print("   m_s = 0.667 M_WR with M_WR = k m_R, k in [1.11, 1.70] (GL-NR window): m_s %.2e - %.2e"
      % (0.667 * 1.11 * mR, 0.667 * 1.70 * mR))
print("   referee: one-loop radial curvature 4-5 %% below 8B -> m_s lower by 2-2.5 %%: C1 %.3e - %.3e"
      % (bench["C1"]["ms"] * math.sqrt(0.95), bench["C1"]["ms"] * math.sqrt(0.96)))

# ---------------------------------------------------------------------------------------------------------
print("=" * 110)
print("PART 2. R^2 (Starobinsky) inflation.  V = (3/4) M^2 Mbar^2 (1 - exp(-sqrt(2/3) chi/Mbar))^2")
print("  leading order: A_s = N^2 M^2/(24 pi^2 Mbar^2) -> M = sqrt(24 pi^2 A_s) Mbar/N ; n_s = 1 - 2/N ; r = 12/N^2")


def staro(N, As=As):
    a = math.sqrt(2.0 / 3.0)
    x = np.linspace(0.3, 12.0, 400001)          # chi/Mbar
    e = np.exp(-a * x)
    V = (1 - e) ** 2                            # in units (3/4) M^2 Mbar^2
    dV = 2 * a * e * (1 - e)
    d2V = 2 * a * a * e * (2 * e - 1)
    eps = 0.5 * (dV / V) ** 2
    eta = d2V / V
    iend = np.argmin(np.abs(eps - 1.0))
    integrand = V / dV
    Ncum = np.concatenate(([0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(x))))
    Nfrom = Ncum - Ncum[iend]
    i = np.argmin(np.abs(Nfrom - N))
    # A_s = V/(24 pi^2 eps Mbar^4) = (3/4) M^2 V_hat/(24 pi^2 eps Mbar^2)
    M = Mbar * math.sqrt(As * 24 * math.pi ** 2 * eps[i] / (0.75 * V[i]))
    ns = 1 - 6 * eps[i] + 2 * eta[i]
    r = 16 * eps[i]
    H = math.sqrt(0.75 * V[i] / 3.0) * M        # H = sqrt(V/3)/Mbar
    return M, ns, r, x[i], H


print("  A_s = %.3e [M], Mbar = %.4e [M]" % (As, Mbar))
print("   N   M(leading)   M(slow-roll numeric)  n_s(lead) n_s(num)  r(lead)  r(num)   chi*/Mbar  H_E      m_s(C1)/M  m_s(X5)/M")
for N in (50, 52, 55, 58, 60):
    Ml = math.sqrt(24 * math.pi ** 2 * As) * Mbar / N
    M, ns, r, x, H = staro(N)
    print("  %3d  %.3e    %.3e            %.4f    %.4f    %.5f  %.5f  %.3f     %.2e  %.3f      %.3f"
          % (N, Ml, M, 1 - 2.0 / N, ns, 12.0 / N ** 2, r, x, H, bench["C1"]["ms"] / M, bench["X5"]["ms"] / M))
for A in (2.0e-9, 2.1e-9, 2.2e-9):
    print("  A_s = %.2e: M(N=50) = %.3e, M(N=60) = %.3e (numeric)" % (A, staro(50, A)[0], staro(60, A)[0]))
print("  N for which M(numeric) = m_s:")
for k, b in bench.items():
    Ns = np.linspace(40, 70, 301)
    Ms = np.array([staro(n)[0] for n in Ns[::10]])
    Nx = np.interp(-b["ms"], -Ms, Ns[::10])
    print("   %s: m_s %.3e -> N = %.1f" % (k, b["ms"], Nx))

# ---------------------------------------------------------------------------------------------------------
print("=" * 110)
print("PART 3a. Scalon as inflaton with xi phi^2 R and the Gildener-Weinberg potential")
print("  Jordan: V_J = B phi^4 (ln(phi^2/v^2) - 1/2) + B v^4/2 ;  F = Mbar^2 + xi (phi^2 - v^2) ; V_E = Mbar^4 V_J/F^2")
print("  (dchi/dphi)^2 = Mbar^2 (F + 6 xi^2 phi^2)/F^2  (metric formalism)")


def gw_inflation(B, v, xi, Ns=(50, 55, 60), npts=600001, kappa=1.0):
    # kappa multiplies the log (kappa = 0: frozen quartic lambda = 4 B (L0 - 1/2) is handled separately)
    lphi = np.linspace(math.log(v * 1.0001), math.log(Mbar * 3e3 / math.sqrt(max(xi, 1e-6)) + 300 * Mbar), npts)
    phi = np.exp(lphi)
    L = np.log(phi ** 2 / v ** 2)
    VJ = B * phi ** 4 * (L - 0.5) + 0.5 * B * v ** 4
    dVJ = 4 * B * phi ** 3 * L
    F = Mbar ** 2 + xi * (phi ** 2 - v ** 2)
    dF = 2 * xi * phi
    VE = Mbar ** 4 * VJ / F ** 2
    dlnV = dVJ / VJ - 2 * dF / F                       # d ln V_E / d phi
    chip = Mbar * np.sqrt(F + 6 * xi ** 2 * phi ** 2) / F   # d chi / d phi
    Vchi = dlnV / chip                                  # d ln V / d chi
    eps = 0.5 * Mbar ** 2 * Vchi ** 2
    # eta = Mbar^2 V_chichi/V = Mbar^2 [ d(Vchi)/dchi + Vchi^2 ]
    dVchi = np.gradient(Vchi, phi) / chip
    eta = Mbar ** 2 * (dVchi + Vchi ** 2)
    # end of inflation: largest phi with eps >= 1 (rolling toward the minimum at v)
    idx = np.where(eps >= 1.0)[0]
    if len(idx) == 0:
        return None
    iend = idx[-1]
    integrand = chip / (Mbar ** 2 * Vchi)               # dN = V/(V_chi) dchi/Mbar^2 = chip dphi/(Mbar^2 Vchi)
    Ncum = np.concatenate(([0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(phi))))
    Nfrom = Ncum - Ncum[iend]
    out = []
    for N in Ns:
        if Nfrom[-1] < N:
            out.append(None)
            continue
        i = iend + np.argmin(np.abs(Nfrom[iend:] - N))
        A = VE[i] / (24 * math.pi ** 2 * eps[i] * Mbar ** 4)
        out.append(dict(N=N, As=A, ns=1 - 6 * eps[i] + 2 * eta[i], r=16 * eps[i], phi=phi[i], L=L[i],
                        H=math.sqrt(VE[i] / 3) / Mbar, lam=4 * B * (L[i] - 0.5)))
    return out


def solve_xi(B, v, N):
    lo, hi = 1.0, 0.999 * Mbar ** 2 / v ** 2
    f = lambda x: math.log(gw_inflation(B, v, x, (N,), 200001)[0]["As"] / As)
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0:
        return None, flo, fhi
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        fm = f(mid)
        if fm * flo > 0:
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
        if hi / lo < 1 + 1e-7:
            break
    return math.sqrt(lo * hi), flo, fhi


for k, b in bench.items():
    B, v = b["B"], b["v"]
    print("  %s (B %.4e, v %.4e, Mbar/v = %.4e, (Mbar/v)^2 = %.4e)" % (k, B, v, Mbar / v, (Mbar / v) ** 2))
    print("   scan in xi at N = 55:")
    for xi in (1e-2, 1.0, 1e2, 1e3, 1e4, 3e4, 1e5, 1e6, 1e7, 1e8, 0.999 * (Mbar / v) ** 2):
        o = gw_inflation(B, v, xi, (55,), 300001)
        if o is None or o[0] is None:
            print("    xi %.3e: no solution" % xi)
            continue
        o = o[0]
        print("    xi %.3e: A_s %.3e  n_s %.4f  r %.4f  phi* %.3e  L* %.2f  lam_eff(phi*) %.3f  H %.2e"
              % (xi, o["As"], o["ns"], o["r"], o["phi"], o["L"], o["lam"], o["H"]))
    print("   xi fixed by A_s = %.2e:" % As)
    for N in (50, 55, 60):
        xi, flo, fhi = solve_xi(B, v, N)
        if xi is None:
            print("    N %d: no xi in (1, (Mbar/v)^2) gives A_s (ln ratio at ends %.2f, %.2f)" % (N, flo, fhi))
            continue
        o = gw_inflation(B, v, xi, (N,))[0]
        Meff = math.sqrt(o["lam"] / 3.0) * Mbar / xi
        print("    N %d: xi %.4e = %.3f Mbar/v ; n_s %.4f  r %.4f  phi* %.3e (= %.1f Lambda_b[1.5e15], %.0f v)"
              % (N, xi, xi * v / Mbar, o["ns"], o["r"], o["phi"], o["phi"] / 1.5e15, o["phi"] / v))
        print("          lam_eff(phi*) %.3f ; sqrt(lam/3) Mbar/xi = %.3e ; Mbar/xi = %.3e ; Mbar/sqrt(xi) = %.3e ; H %.2e ;"
              " m_s/[sqrt(lam/3) Mbar/xi] = %.2f"
              % (o["lam"], Meff, Mbar / xi, Mbar / math.sqrt(xi), o["H"], b["ms"] / Meff))
    # sensitivity: B and v varied, xi re-fitted, does anything tie xi?
    print("   sensitivity (N = 55): xi(A_s) under B x(0.5, 2) and v x(0.5, 2):")
    for fB, fv in ((0.5, 1), (2, 1), (1, 0.5), (1, 2)):
        xi, _, _ = solve_xi(B * fB, v * fv, 55)
        o = gw_inflation(B * fB, v * fv, xi, (55,))[0]
        print("    B x%.1f v x%.1f: xi %.4e  n_s %.4f  r %.4f ; m_s x%.3f ; fitted plateau scale sqrt(lam/3) Mbar/xi = %.3e"
              % (fB, fv, xi, o["ns"], o["r"], math.sqrt(fB) * fv, math.sqrt(o["lam"] / 3) * Mbar / xi))

print("  Frozen-quartic comparison (no log tilt): V_J = lam phi^4/4, large xi: A_s = lam N^2/(72 pi^2 xi^2)")
for N in (50, 55, 60):
    print("    N %d: xi/sqrt(lam) = %.4e ; plateau scale sqrt(lam/3) Mbar/xi = %.3e (= Starobinsky M, leading order)"
          % (N, N / math.sqrt(72 * math.pi ** 2 * As), Mbar * math.sqrt(72 * math.pi ** 2 * As / 3) / N))

# reheating if the scalon is the inflaton
print("  Reheating with the record's scalon width (Gamma(s->HH), RHF s.3.1):")
for k, b in bench.items():
    G = b["K"] ** 2 * b["ms"] / (4 * math.pi * b["B"])
    for g in (106.75, 300.0):
        T = (90 / (math.pi ** 2 * g)) ** 0.25 * math.sqrt(G * Mbar)
        print("   %s: Gamma %.3e GeV (Gamma/m_s %.2e); g* %.0f: T_RH = %.2e GeV = %.1f m_R = %.1f x (0.14 v = %.2e)"
              % (k, G, G / b["ms"], g, T, T / mR, T / (0.14 * b["v"]), 0.14 * b["v"]))

# ---------------------------------------------------------------------------------------------------------
print("=" * 110)
print("PART 3b. Scale-invariant R^2 + scalon (agravity type)")
for k, b in bench.items():
    B, v, ms = b["B"], b["v"], b["ms"]
    xiP = (Mbar / v) ** 2
    print("  %s: Planck mass from the scalon needs xi = (Mbar/v)^2 = %.3e" % (k, xiP))
    # Einstein-frame potential with F = xi phi^2: U = Mbar^4 V_J/(xi^2 phi^4) = (B Mbar^4/xi^2)(L - 1/2): monotonic
    phis = v * np.array([0.3, 0.6, 1.0, 1.6, 3.0])
    U = B * Mbar ** 4 / xiP ** 2 * (np.log(phis ** 2 / v ** 2) - 0.5)
    print("    scale-invariant Einstein-frame U(phi)/(B v^4) at phi/v = 0.3, 0.6, 1, 1.6, 3: %s  (monotonic: no vacuum)"
          % np.array2string(U / (B * v ** 4), precision=3))
    print("    if a vacuum is forced by a constant (breaking scale invariance), canonical radial mass ~ sqrt(8B/(1+6 xi)) v"
          " = %.3e GeV (not %.2e)" % (math.sqrt(8 * B / (1 + 6 * xiP)) * v, ms))
    for N in (50, 55, 60):
        M = staro(N)[0]
        f0a = math.sqrt(2.0) * M / Mbar                       # M0^2 = f0^2 Mbar^2/2 (fundamental Mbar) [M]
        f0b = f0a / math.sqrt(1 + 6 * xiP)                    # M0^2 = f0^2 Mbar^2 (1+6 xi)/2 (induced Mbar) [R: QGB U2]
        print("    N %d: scalaron M %.3e needs f0 = %.3e (fundamental Mbar) or %.3e (induced Mbar, factor sqrt(1+6 xi) = %.3e);"
              % (N, M, f0a, f0b, math.sqrt(1 + 6 * xiP)))
        print("          f0 xi = %.2e or %.3f (record's perturbativity bound f0 xi <~ 5); induced case: M0 <= %.2e allowed"
              % (f0a * xiP, f0b * xiP, 5 / xiP * Mbar / math.sqrt(2) * math.sqrt(1 + 6 * xiP)))
print("  Matter-induced R^2 (one loop, [M] agravity beta function: d(1/f0^2)/dln mu = -N_s (1+6 xi)^2/(12 (4 pi)^2),")
print("  xi in agravity's sign, conformal = -1/6): 1/f0^2 needed = Mbar^2/(2 M^2)")
for N in (50, 55, 60):
    M = staro(N)[0]
    need = Mbar ** 2 / (2 * M ** 2)
    for Ns_, ln in ((248, 3.0), (128, 3.0), (248, 10.0)):
        x = math.sqrt(need * 12 * 16 * math.pi ** 2 / (Ns_ * ln))
        print("    N %d: 1/f0^2 = %.3e ; N_s %d, log %.0f: |1 + 6 xi| = %.3e -> |xi| = %.3e = %.2f Mbar/v(C1)"
              % (N, need, Ns_, ln, x, x / 6, x / 6 * bench["C1"]["v"] / Mbar))
print("  at the record's conformal coupling (1 + 6 xi = 0) the induced R^2 term vanishes.")

# ---------------------------------------------------------------------------------------------------------
print("=" * 110)
print("PART 3c. Two scalars")
print("  (i) vacuum mass matrix [[M^2, d],[d, m_s^2]]: an eigenvalue equals m_s^2 iff d = 0 (det(M2 - m_s^2 1) = -d^2).")
ms = bench["C1"]["ms"]
for M in (2.86e13, 3.43e13, 6e13):
    for frac in (0.0, 0.1, 0.3):
        d = frac * M * ms
        M2 = np.array([[M * M, d], [d, ms * ms]])
        w = np.sqrt(np.abs(np.linalg.eigvalsh(M2)))
        print("    M %.2e, d = %.1f M m_s: eigenmasses %.3e, %.3e (m_s %.3e)" % (M, frac, w[0], w[1], ms))
print("  (ii) plateau with both an R^2 term (mass M) and xi phi^2 R with quartic lam [M: mixed Higgs-R^2 model]:")
print("       A_s fixes 1/M_eff^2 = 1/M^2 + 3 xi^2/(lam Mbar^2); a one-parameter family (xi, M); the vacuum mass of phi")
print("       does not enter.  Examples at N = 55 (M_eff = %.3e):" % staro(55)[0])
Meff = staro(55)[0]
for share in (0.0, 0.25, 0.5, 0.75, 1.0):       # share of 1/M_eff^2 carried by the xi term
    if share < 1:
        M = Meff / math.sqrt(1 - share)
        s = "%.3e" % M
    else:
        s = "infinite"
    xi_over_sqrtlam = math.sqrt(share / 3.0) * Mbar / Meff
    print("        xi-share %.2f: M = %s, xi/sqrt(lam) = %.3e" % (share, s, xi_over_sqrtlam))
print("  (iii) quadratic inflation with the scalon's vacuum mass (no plateau): A_s = m^2 N^2/(6 pi^2 Mbar^2)")
for N in (50, 55, 60):
    m = math.pi * math.sqrt(6 * As) * Mbar / N
    print("    N %d: m = %.3e (= M_Starobinsky/2), r = %.3f, n_s = %.4f ; m_s/m = %.2f ; A_s with m = m_s: %.2e"
          % (N, m, 8.0 / N, 1 - 2.0 / N, ms / m, ms ** 2 * N ** 2 / (6 * math.pi ** 2 * Mbar ** 2)))

# ---------------------------------------------------------------------------------------------------------
print("=" * 110)
print("PART 4. Look-elsewhere")
C1 = bench["C1"]
masses = [                                   # (label, value GeV, source tag)
    ("m_R (SM couplings, g_L = g_R)", 4.518e13),
    ("M_WR at C1", 5.215e13),
    ("M_WR at X5", 5.147e13),
    ("scalon C1", C1["ms"]),
    ("scalon X5", bench["X5"]["ms"]),
    ("M_3 at X5", 4.17e13),
    ("M_3 at K1 (GL-JN2)", 3.851e13),
    ("M_3 at C1", 7.19e12),
    ("left triplet 0.733 M_WR (GL-NR X2 note in RHF)", 0.733 * 5.215e13),
    ("heavy scalars low edge 0.78 M_WR", 0.78 * 5.215e13),
    ("heavy scalars high edge 1.19 M_WR", 1.19 * 5.215e13),
    ("down-type doublet 0.92 M_WR", 0.92 * 5.215e13),
    ("heavy doublet 0.29 M_WR (prescription-dependent)", 0.29 * 5.215e13),
    ("heavy doublet 0.59 M_WR (GL-O prescription)", 0.59 * 5.215e13),
    ("scalar floor 0.635 M_WR (B3)", 0.635 * 5.215e13),
    ("sqrt(B) v (C1)", math.sqrt(C1["B"]) * C1["v"]),
    ("T_c = 0.14 v (C1)", 0.14 * C1["v"]),
    ("GL-I Hubble bound 0.78 sqrt(B) v (C1)", 0.78 * math.sqrt(C1["B"]) * C1["v"]),
    ("well-depth reheat 1.4e13 (RHF)", 1.4e13),
    ("mu* low (class S) 5.0e13", 5.0e13),
    ("M_3 best-fit job 22 (GL-NR)", 6.645e13),
    ("M_3 best-fit job 23 (GL-NR)", 8.069e13),
    ("M_Delta = m_R/3 (band edge)", mR / 3),
]
Mlo, Mhi = staro(60)[0], staro(50)[0]
print("  target: Starobinsky M over N = 50-60: %.3e - %.3e" % (Mlo, Mhi))
nwin = 0
nmatch = 0
for lab, val in masses:
    inwin = 1e13 <= val <= 9e13
    # match: within 20 % of M(N) for some N in [50, 60]
    match = (val >= 0.8 * Mlo) and (val <= 1.2 * Mhi)
    best = min(abs(val / Mlo - 1), abs(val / Mhi - 1)) if not (Mlo <= val <= Mhi) else 0.0
    nwin += inwin
    nmatch += match and inwin
    print("   %-50s %.3e  in [1e13, 9e13]: %-5s  within 20 %% of M(N in 50-60): %-5s (nearest edge off by %.0f %%)"
          % (lab, val, inwin, match, 100 * best))
print("  %d listed scales in the factor-3 window; %d of them match the target band to 20 %%" % (nwin, nmatch))
W = math.log(9.0)
p1 = math.log(1.2 / 0.8) / W
p2 = (math.log(1.2 / 0.8) + math.log(Mhi / Mlo)) / W
print("  log-uniform over the window (width ln 9 = %.3f): p(match one fixed target to 20 %%) = %.3f ;"
      " with the N = 50-60 band as target = %.3f" % (W, p1, p2))
for kk in (1, 3, 5, 8, 12):
    print("    k = %2d independent scales: P(at least one) = %.2f (fixed target), %.2f (N band)"
          % (kk, 1 - (1 - p1) ** kk, 1 - (1 - p2) ** kk))
print("  other inflationary targets in the same window: H_E %.2e-%.2e ; quadratic-inflation mass %.2e-%.2e ;"
      % (staro(60)[4], staro(50)[4], math.pi * math.sqrt(6 * As) * Mbar / 60, math.pi * math.sqrt(6 * As) * Mbar / 50))
print("    sqrt(24 pi^2 A_s) Mbar = %.3e (= N M) ; Mbar/xi_Higgs-type(lam=1) = %.3e"
      % (math.sqrt(24 * math.pi ** 2 * As) * Mbar, Mbar * math.sqrt(72 * math.pi ** 2 * As) / 55))
