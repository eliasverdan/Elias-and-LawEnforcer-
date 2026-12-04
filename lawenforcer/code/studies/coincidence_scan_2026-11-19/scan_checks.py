# Small checks for the coincidence scan (19 Nov 2026). Exploratory, not registered, unrefereed.
# Run: py -3.11 scan_checks.py > scan_checks_output.txt
# Inputs marked [R] are copied from the record (file named in SCAN.txt); [L] are literature values from memory.
import itertools, math, random
from collections import Counter

print("coincidence scan -- scan_checks.py -- small checks only")
print("=" * 100)

# ---------------------------------------------------------------------------------------------------------
# A. Look-elsewhere calibration: how often does a ratio of two framework integers land within 1 % of a target?
# ---------------------------------------------------------------------------------------------------------
S = [2, 3, 4, 5, 6, 9, 10, 15, 16, 21, 24, 32, 45, 64, 128]
ratios = sorted({a / b for a in S for b in S if a != b and 0.1 <= a / b <= 10})
random.seed(1)
def cover(tol, n=200000):
    hit = 0
    for _ in range(n):
        t = 10 ** random.uniform(-1, 1)
        if any(abs(r / t - 1) <= tol for r in ratios):
            hit += 1
    return hit / n
print("A. framework integers:", S)
print("   distinct ratios a/b in [0.1, 10]:", len(ratios))
for tol in (0.01, 0.005, 0.03):
    print(f"   chance that a log-uniform target in [0.1, 10] is within {100*tol:.1f} % of some ratio: {cover(tol):.2f}")

# ---------------------------------------------------------------------------------------------------------
# B. Dark matter to baryon ratio against those ratios
# ---------------------------------------------------------------------------------------------------------
oc, soc, ob, sob = 0.1200, 0.0012, 0.02237, 0.00015      # [L] Planck 2018 base LCDM, from memory
R = oc / ob
sR = R * math.hypot(soc / oc, sob / ob)
print("\nB. Omega_c/Omega_b = %.3f +- %.3f [L]" % (R, sR))
for a in S:
    for b in S:
        if a != b and abs(a / b - R) <= 2 * sR:
            print(f"   {a}/{b} = {a/b:.4f}  ({(a/b-R)/sR:+.2f} sigma)")

# ---------------------------------------------------------------------------------------------------------
# C. One-instanton weight against the cosmological constant
# ---------------------------------------------------------------------------------------------------------
h, OL = 0.674, 0.685                                      # [L]
rho_crit = 8.0992e-47 * h * h                             # GeV^4 [L]
rhoL = OL * rho_crit
Mbar, MPl = 2.435e18, 1.2209e19
print("\nC. rho_Lambda = %.3e GeV^4 = 10^%.2f ; rho^(1/4) = %.3f meV" % (rhoL, math.log10(rhoL), rhoL ** 0.25 * 1e12))
print("   rho_Lambda/Mbar^4 = 10^%.2f ; rho_Lambda/M_Pl^4 = 10^%.2f" % (math.log10(rhoL / Mbar ** 4), math.log10(rhoL / MPl ** 4)))
# [R] family_number_bound nmin_a4_run1_output.txt l.26-27 (N = 3): 1/alpha_L = 42.97 at m_R = 4.518e13, 38.14 at 1.5e15
mu1, a1, mu2, a2 = 4.518e13, 42.97, 1.5e15, 38.14
slope = (a2 - a1) / math.log(mu2 / mu1)
def ainv(mu): return a1 + slope * math.log(mu / mu1)
def f(mu, p=0): # log10 of mu^4 (2 pi/alpha)^p exp(-2 pi/alpha)
    x = 2 * math.pi * ainv(mu)
    return 4 * math.log10(mu) + p * math.log10(x) - x / math.log(10)
print("   1/alpha_L slope per e-fold (one loop, from the two record points): %.4f" % slope)
for name, mu in (("m_R", mu1), ("2-loop meeting point [R]", 1.0033e15), ("1-loop meeting point [R]", 1.0756e15),
                 ("Sigma window low [R]", 1.52e15), ("Sigma window high [R]", 2.52e15)):
    print("   mu = %.4e (%s): 1/alpha = %.2f, log10[mu^4 e^(-2pi/alpha)] = %.2f, with (2pi/alpha)^4: %.2f"
          % (mu, name, ainv(mu), f(mu), f(mu, 4)))
def solve(p):
    lo, hi = 1e12, 1e17
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if f(mid, p) < math.log10(rhoL): lo = mid
        else: hi = mid
    return lo
for p in (0, 4, 8):
    m = solve(p)
    print("   mu^4 (2pi/alpha)^%d e^(-2pi/alpha) = rho_Lambda at mu = %.3e GeV (1/alpha = %.2f)" % (p, m, ainv(m)))
for name, M in (("Mbar", Mbar), ("M_Pl", MPl)):
    need = -math.log(rhoL / M ** 4) / (2 * math.pi)
    print("   with prefactor %s^4 the weight matches at 1/alpha = %.2f" % (name, need))
print("   sensitivity: d log10(weight)/d(1/alpha) = %.3f ; d log10 f/d log10 mu = %.2f"
      % (-2 * math.pi / math.log(10), 4 - 2 * math.pi * slope))
print("   window m_R .. 1.5e15 spans log10 f = %.1f .. %.1f ; observed %.2f lies inside, so SOME scale always matches"
      % (f(mu1), f(mu2), math.log10(rhoL)))

# ---------------------------------------------------------------------------------------------------------
# D. Helicity content: the 16, and the so(4,4) + so(2) attached to a null covector
# ---------------------------------------------------------------------------------------------------------
# Helicity generator on V at a null k: weights 2 (physical plane), 1, 1 (gauge plane and its conjugate), 0, 0.
w = (2, 1, 1, 0, 0)
spin = []
for signs in itertools.product((1, -1), repeat=5):
    if signs.count(-1) % 2 == 0:
        spin.append((signs[0], sum(s * x for s, x in zip(signs, w)) / 2))
hel16 = Counter(hh for _, hh in spin)
print("\nD. helicities of the 16 at a null k:", dict(sorted(hel16.items())))
target = Counter()
for j in (2, 1):
    for m in range(-j, j + 1):
        target[float(m)] += 2
print("   equals 2 x (spin 2 + spin 1) [R: TFS section 1]:", hel16 == target)
plus = Counter(hh for s0, hh in spin if s0 == 1)
minus = Counter(hh for s0, hh in spin if s0 == -1)
print("   half with so(2)_phys charge +1/2 (an 8 of so(4,4)):", dict(sorted(plus.items())))
print("   half with so(2)_phys charge -1/2 (the other 8)    :", dict(sorted(minus.items())))
print("   the vector 8 of so(4,4) (gauge plane + conjugate) :", {-1.0: 2, 0.0: 4, 1.0: 2})
print("   -> the three 8s of so(4,4) are three different helicity multiplets; none is a copy of another")

# ---------------------------------------------------------------------------------------------------------
# E. Rotation content of some equal-dimension pairs (SO(3) characters by weight multiplicities)
# ---------------------------------------------------------------------------------------------------------
def rep(*js):
    c = Counter()
    for j in js:
        for m in range(-j, j + 1): c[m] += 1
    return c
def tensor(a, b):
    c = Counter()
    for m1, n1 in a.items():
        for m2, n2 in b.items(): c[m1 + m2] += n1 * n2
    return c
def sym2(a):
    t = tensor(a, a); c = Counter()
    for m, n in a.items(): c[2 * m] += n
    return Counter({m: (t[m] + c[m]) // 2 for m in t})
def alt2(a):
    t = tensor(a, a); c = Counter()
    for m, n in a.items(): c[2 * m] += n
    return Counter({m: (t[m] - c[m]) // 2 for m in t if t[m] - c[m]})
def decomp(c):
    c = Counter(c); out = []
    while c and max(c) >= 0 and sum(c.values()):
        j = max(m for m, n in c.items() if n > 0)
        out.append(j)
        for m in range(-j, j + 1): c[m] -= 1
        c = Counter({m: n for m, n in c.items() if n > 0})
    return sorted(out)
Vp, Vm, L2 = rep(2, 0), rep(1, 0), rep(1, 1)
print("\nE. spins under an observer's rotations")
print("   k = so(6)+so(4) = Alt2(V+) + Alt2(V-):", decomp(alt2(Vp) + alt2(Vm)), " dim 21")
print("   Sym2(Lambda^2 R^4) (curvature operators):", decomp(sym2(L2)), " dim 21")
print("   V+ :", decomp(Vp), "   Alt2(V-):", decomp(alt2(Vm)), "  (both dim 6)")
print("   16 [R]: [1, 1, 2, 2]   all forms on R^4 (Kaehler-Dirac, dim 16):", decomp(rep(0) + rep(1, 0) + L2 + rep(1, 0) + rep(0)))
print("   16 [R]: [1, 1, 2, 2]   traceless complex 3x3 matrices (dim 16 real):", decomp(rep(2, 1) + rep(2, 1)))
print("   the 24 non-compact generators V+ (x) V-:", decomp(tensor(Vp, Vm)))

# ---------------------------------------------------------------------------------------------------------
# F. Scales
# ---------------------------------------------------------------------------------------------------------
As = 2.1e-9
mR = 4.518e13                                             # [R]
print("\nF. scales (GeV unless stated)")
for N in (50, 55, 60):
    Msc = math.sqrt(24 * math.pi ** 2 * As) * Mbar / N
    r = 12 / N ** 2
    V14 = (1.5 * math.pi ** 2 * As * r) ** 0.25 * Mbar
    H = math.pi * Mbar * math.sqrt(As * r / 2)
    print("   R^2 inflation, N = %d: scalaron mass %.2e, r = %.4f, V^(1/4) = %.2e, H = %.2e ; m_R/M = %.2f, scalon 3.48e13/M = %.2f"
          % (N, Msc, r, V14, H, mR / Msc, 3.48e13 / Msc))
for r in (0.036, 0.01, 0.003, 1e-3, 2e-4):
    print("   r = %.4g: V^(1/4) = %.2e, H_inf = %.2e (m_R/H = %.2f)"
          % (r, (1.5 * math.pi ** 2 * As * r) ** 0.25 * Mbar, math.pi * Mbar * math.sqrt(As * r / 2),
             mR / (math.pi * Mbar * math.sqrt(As * r / 2))))
for mD in (60.0, 80.0, 100.0):
    print("   type I with m_D = %.0f at m_R: m_nu = %.3f eV" % (mD, mD ** 2 / mR * 1e9))
print("   G mu ~ (v_R/M_Pl)^2 for v_R = m_R: %.1e ; for v_R = 1e14: %.1e" % ((mR / MPl) ** 2, (1e14 / MPl) ** 2))
print("   (Mbar/Lambda_b)^2 for Lambda_b = 1.5e15: %.2e ; for 1e16: %.2e (species needed to lower gravity's cutoff)"
      % ((Mbar / 1.5e15) ** 2, (Mbar / 1e16) ** 2))
# lightest neutrino for a given sum (normal ordering)
d21, d31 = 7.42e-5, 2.515e-3                              # eV^2 [L]
def total(m1): return m1 + math.sqrt(m1 * m1 + d21) + math.sqrt(m1 * m1 + d31)
print("   minimal sum (m1 = 0), normal ordering: %.1f meV" % (total(0) * 1e3))
for Sig in (0.0600, 0.0641):
    lo, hi = 0.0, 0.1
    for _ in range(100):
        mid = (lo + hi) / 2
        if total(mid) < Sig: lo = mid
        else: hi = mid
    print("   sum = %.1f meV [R: record's fits 60-64.1] -> m1 = %.2f meV ; rho_Lambda^(1/4) = %.2f meV"
          % (Sig * 1e3, lo * 1e3, rhoL ** 0.25 * 1e12))
print("   m_R^2/Mbar = %.2e ; Lambda_b^2/Mbar (1.5e15) = %.2e ; v^2/m_R (v = 174) = %.2e eV"
      % (mR ** 2 / Mbar, 1.5e15 ** 2 / Mbar, 174.0 ** 2 / mR * 1e9))
print("=" * 100)
