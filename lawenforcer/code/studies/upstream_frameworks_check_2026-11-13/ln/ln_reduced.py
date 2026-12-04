"""Check LN, reduced one-coupling model and large-N / regulator / literature arithmetic (no record engine).
d lambda/dt = sum_k b_k lambda^(k+1), V = (lambda/4)(phi.phi)^2, n = 248. Protocol s.3 (reduced model), s.4, s.5.
Usage: python -E ln_reduced.py > ln_reduced_run<N>_output.txt"""
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import i0e

K16 = 16 * math.pi ** 2
n = 248
b1 = 2 * (n + 8) / K16; b2 = -12 * (3 * n + 14) / K16 ** 2
BREC = [3.242278, -0.3647632, 0.6112167, -0.5218804, 0.9886442]      # record, glw_higher_run1_output.txt (2)
# inputs from this check's saved outputs (ln_step1_run1_output.txt): L0 range, lam_eff(P) at mu*
L0 = (3.3621, 3.5186); LAMLO = 0.107
print(f'n = {n}: b1 = {b1:.6f}, b2 = {b2:.7f} (record: {BREC[0]}, {BREC[1]}); b2/b1 = {b2 / b1:.6f}; two-loop zero {-b1 / b2:.4f}')
print(f'standard O(n), V = (g/4!)(phi^2)^2: 16pi^2 dg/dt = (n+8)/3 g^2 - (3n+14)/3 g^3/16pi^2; g = 6 lambda gives '
      f'b1 = 2(n+8)/16pi^2, b2 = -12(3n+14)/(16pi^2)^2  [check: (n+8)/3*6/K16 = {(n + 8) / 3 * 6 / K16:.6f}, '
      f'-(3n+14)/3*36/K16^2 = {-(3 * n + 14) / 3 * 36 / K16 ** 2:.7f}]')


def T(K, hi, lo, bk=BREC):
    beta = lambda x: sum(b * x ** (j + 2) for j, b in enumerate(bk[:K]))
    f = lambda u: 1.0 / (u * u * beta(1.0 / u))
    return quad(f, (0.0 if hi == math.inf else 1.0 / hi), 1.0 / lo, epsabs=1e-13, epsrel=1e-12, limit=500)[0]


print('\n[A] truncations: pole-to-lambda times (e-folds); record values T(inf->1): 0.30843 (1), 0.17253 (3), 0.09031 (5)')
for K in (1, 3, 5):
    print(f'  K = {K}: T(inf -> 1) = {T(K, math.inf, 1):.5f}; T(inf -> 2) = {T(K, math.inf, 2):.5f}; '
          f'T(inf -> {LAMLO}) = {T(K, math.inf, LAMLO):.4f}; difference from one loop at {LAMLO}: '
          f'{T(K, math.inf, LAMLO) - T(1, math.inf, LAMLO):+.4f}')
print(f'  share of L spent at strong coupling at one loop: T(inf->1)/L0 = {T(1, math.inf, 1) / L0[1]:.3f}-{T(1, math.inf, 1) / L0[0]:.3f}; '
      f'T(inf->2)/L0 = {T(1, math.inf, 2) / L0[1]:.3f}-{T(1, math.inf, 2) / L0[0]:.3f}; '
      f'T(inf->8.8887)/L0 = {T(1, math.inf, 8.8887) / L0[1]:.4f}-{T(1, math.inf, 8.8887) / L0[0]:.4f}')

print('\n[B] two loops, matched start at lambda_1 (one loop above): dT = T_2(lambda_1 -> lam_lo) - T_1(same), lam_lo =', LAMLO)
lstar = -b1 / b2
for l1 in (0.5, 1, 2, 4, 8, 8.8, 8.88, 8.888):
    d = T(2, l1, LAMLO) - T(1, l1, LAMLO)
    print(f'  lambda_1 = {l1}: dT = {d:+.4f} e-fold ({100 * d / L0[1]:+.2f} to {100 * d / L0[0]:+.2f} % of L0); '
          f'two-loop/one-loop term at lambda_1 = {b2 * l1 / b1:+.3f}')
for frac in (0.25, 0.66):
    for resp, nm in ((1.0, 'response 1'), (0.55, 'response 0.55 (engine, ln_step2c)')):
        need = frac * L0[0] / resp
        f = lambda e: T(2, lstar * (1 - e), LAMLO) - T(1, lstar * (1 - e), LAMLO) - need
        try:
            e = brentq(lambda x: f(10 ** x), -300, -0.01)
            print(f'  dL = {frac:.2f} L0 ({nm}) would need the matched start within 1 - lambda_1/lambda* = 10^{e:.1f} of the two-loop zero')
        except Exception as ex:
            print(f'  dL = {frac:.2f} L0 ({nm}): no solution in (1e-300, 0.98): {ex}')
print(f'  slope of the two-loop beta at its zero: beta\'(lambda*) = {2 * b1 * lstar + 3 * b2 * lstar ** 2:.3f} per e-fold '
      f'(approach time per decade of closeness {math.log(10) / abs(2 * b1 * lstar + 3 * b2 * lstar ** 2):.4f} e-fold)')

print('\n[C] large n')
bLO = 2 * n / K16
print(f'  leading order (bubble chain): d lambda/dt = 2 n lambda^2/16pi^2 = {bLO:.6f} lambda^2 exactly; one loop {b1:.6f}; ratio {b1 / bLO:.5f} (= 1 + 8/n = {1 + 8 / n:.5f})')
print(f'  T(inf -> 1): leading {1 / bLO:.5f}, one loop {1 / b1:.5f} (record: 0.31837, 0.30843); T(inf -> {LAMLO}): {1 / (bLO * LAMLO):.4f} vs {1 / (b1 * LAMLO):.4f}, '
      f'difference {1 / (bLO * LAMLO) - 1 / (b1 * LAMLO):+.4f} e-fold ({100 * (1 / (bLO * LAMLO) - 1 / (b1 * LAMLO)) / L0[1]:+.2f} to {100 * (1 / (bLO * LAMLO) - 1 / (b1 * LAMLO)) / L0[0]:+.2f} % of L0)')
print(f"  't Hooft coupling a = 2 n lambda/16pi^2 = {2 * n / K16:.4f} lambda; two-loop/one-loop = -3(3n+14)/(n(n+8)) a = {-3 * (3 * n + 14) / (n * (n + 8)):.5f} a "
      f'(-9/n = {-9 / n:.5f}); equals -1 at a = {n * (n + 8) / (3 * (3 * n + 14)):.2f}, lambda = {lstar:.4f}; n -> infinity limit of that lambda: 16pi^2/18 = {K16 / 18:.4f}')
print('  first-order effect of the 1/n-suppressed two-loop term on T(lambda_0 -> lam_lo): dT = -(b2/b1^2) ln(lambda_0/lam_lo), coefficient '
      f'{-b2 / b1 ** 2:.5f}')
for l0 in (1, 8.8887, 1e2, 1e4, 1e8):
    d = -b2 / b1 ** 2 * math.log(l0 / LAMLO)
    print(f'    lambda_0 = {l0:g}: dT = {d:+.4f} ({100 * d / L0[1]:+.2f} to {100 * d / L0[0]:+.2f} % of L0)')
for frac in (0.25, 0.66):
    print(f'    dT = {frac} L0 at first order would need ln(lambda_0/lam_lo) = {frac * L0[0] / (-b2 / b1 ** 2):.1f}, lambda_0 = 10^{(frac * L0[0] / (-b2 / b1 ** 2) + math.log(LAMLO)) / math.log(10):.1f}')

print('\n[D] regulator constant at leading order in 1/n, infinite bare coupling: 1/lambda_eff(p) = n B(p),')
print('    B(p) = (1/16pi^2)(ln(Lambda^2/p^2) + c_reg); MS-bar: B = (1/16pi^2)(ln(mu^2/p^2) + 2), 1/lambda_MS(mu) = (n/8pi^2) ln(Lambda_MS/mu)')
print('    => Lambda_MS (the MS-bar pole, the record\'s Lambda_b) = Lambda exp(c_reg/2 - 1)')
# sharp four-momentum cutoff: angular average of 1/(k+p)^2 in 4D is 1/max(k^2,p^2) => B = (1/8pi^2)(1/2 + ln(Lambda/p)), c = 1
p = 1e-3
num = quad(lambda k: k ** 3 / (k * k * max(k * k, p * p)), 0, 1, points=[p], epsabs=1e-14)[0] / (8 * math.pi ** 2)
c_sharp = num * K16 - math.log(1 / p ** 2)
print(f'    sharp cutoff: c_reg = {c_sharp:.6f} (exact 1); Lambda_MS/Lambda_c = {math.exp(c_sharp / 2 - 1):.4f}; dL = ln(Lambda_c/Lambda_MS) = {-(c_sharp / 2 - 1):+.4f}')
# hypercubic lattice: I(m) = int d^4k/(2pi)^4 1/(khat^2 + m^2)^2 = int_0^inf dt t exp(-m^2 t) (exp(-2t) I0(2t))^4
gE = 0.5772156649015329


def I_lat(m):
    f = lambda s: math.exp(2 * s) * math.exp(-m * m * math.exp(s)) * i0e(2 * math.exp(s)) ** 4    # t = e^s, dt t = e^{2s} ds
    return quad(f, -40, math.log(60 / (m * m)), epsabs=1e-13, epsrel=1e-12, limit=2000)[0]


for m in (0.1, 0.03, 0.01, 0.003):
    v = K16 * I_lat(m) + math.log(m * m)
    print(f'    lattice, a m = {m}: 16pi^2 I + ln(a^2 m^2) = {v:.6f}; F0 = that + gamma_E = {v + gE:.6f}   [L, memory: F0 = 4.369225]')
F0 = K16 * I_lat(0.003) + math.log(0.003 ** 2) + gE
# continuum MS-bar at zero momentum with mass: (1/16pi^2)(-ln(m^2/mu^2)); the lattice differs from MS-bar by the constant
# F0 - gamma_E in ln(mu^2 a^2); massless bubble at momentum p: MS-bar constant 2 => c_reg(lattice, Lambda = 1/a) = 2 + F0 - gamma_E
c_lat = 2 + F0 - gE
r = math.exp(c_lat / 2 - 1)
print(f'    hypercubic lattice: c_reg = 2 + F0 - gamma_E = {c_lat:.4f} (Lambda = 1/a); Lambda_MS a = {r:.4f}; Lambda_MS/(pi/a) = {r / math.pi:.4f}')
dreg = {'sharp four-momentum cutoff': -(c_sharp / 2 - 1), 'lattice, cutoff = pi/a': -math.log(r / math.pi), 'lattice, cutoff = 1/a': -math.log(r)}
for k, d in dreg.items():
    print(f'    dL = ln(cutoff/Lambda_MS), {k}: {d:+.4f} ({100 * d / L0[1]:+.1f} to {100 * d / L0[0]:+.1f} % of L0)')

print('\n[E] literature numbers turned into the same quantity (inputs marked)')
# Klomfass hep-lat/9307013 (abstract read): m_R/f_pi <= 2.46 at Lambda/m_R = 2 (F4 lattice), coupling <= 2/3 of tree unitarity.
# O(4), V = (lambda/4)(phi^2 - f^2)^2: m^2 = 2 lambda f^2; one loop: 1/lambda(m) = (2(n+8)/16pi^2) ln(Lambda_pole/m), n = 4.
for mf, src in ((2.46, 'Klomfass, F4 lattice, abstract'), (2.56, 'hypercubic, about 630 GeV / 246 GeV [L, memory]')):
    lam = mf ** 2 / 2
    lnp = K16 / (24 * lam)
    print(f'    O(4), m_R/f = {mf} ({src}): lambda(m_R) = {lam:.3f}; one-loop pole at ln(Lambda_pole/m_R) = {lnp:.3f}, '
          f'Lambda_pole/m_R = {math.exp(lnp):.2f}; lattice Lambda/m_R = 2 (Lambda = 1/a [L, memory]): Lambda_pole a = {math.exp(lnp) / 2:.2f}, '
          f'Lambda_pole/(pi/a) = {math.exp(lnp) / 2 / math.pi:.2f}; dL = {math.log(2) - lnp:+.3f} (1/a), {math.log(2 * math.pi) - lnp:+.3f} (pi/a)')
print(f'    needed for readmission: dL = +{math.log(350 / 34):.3f} (350 vs 34) to +{math.log(740 / 29):.3f} (740 vs 29); as a factor 12-22: ln 12 = {math.log(12):.3f}, ln 22 = {math.log(22):.3f}; '
      f'as a fraction of L0: {100 * math.log(12) / L0[1]:.0f} to {100 * math.log(22) / L0[0]:.0f} %')
json.dump(dict(F0=F0, c_lat=c_lat, LMS_a=r, dreg=dreg), open('ln_reduced_output.json', 'w'), indent=1)
