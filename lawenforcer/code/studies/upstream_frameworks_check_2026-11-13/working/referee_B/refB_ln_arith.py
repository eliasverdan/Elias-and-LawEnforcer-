"""Referee B, Check LN: arithmetic re-derived independently (numpy only, no record engine, no ln_* import).
 [1] O(n) coefficients from the textbook result, n = 248 and n = 128; field count.
 [2] regulator constants: sharp cutoff by direct radial integration; hypercubic lattice F0 by my own Bessel integral.
 [3] the balance toy for the response, BOTH signs of the shift (time lost and time gained).
 [4] the percentage table recomputed from the saved json outputs of ln/ (read-only).
 [5] first-order 1/n term as a function of the stand-in bare coupling.
Run: python refB_ln_arith.py > refB_ln_arith_output.txt
"""
import json, math, pathlib, sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
K = 16 * math.pi ** 2
LN = pathlib.Path(__file__).resolve().parent.parent.parent / 'ln'

print('[1] coefficients. Textbook: V = (g/4!)(phi.phi)^2, O(n): dg/dt = (n+8)/3 g^2/K - (3n+14)/3 g^3/K^2, K = 16 pi^2')
print('    check n = 1: 3 g^2/K - (17/3) g^3/K^2 (the single-field values):', (1 + 8) / 3, (3 + 14) / 3)
print('    V = (lam/4)(phi.phi)^2 = (g/24)(..)  =>  g = 6 lam: dlam/dt = (1/6)[(n+8)/3 36 lam^2/K - (3n+14)/3 216 lam^3/K^2]')
for n in (248, 128):
    b1 = 2 * (n + 8) / K; b2 = -12 * (3 * n + 14) / K ** 2
    print(f'    n = {n}: b1 = {b1:.6f}, b2 = {b2:.7f}, two-loop = one-loop at lam = {-b1 / b2:.4f}; leading large-n rate 2n/K = {2 * n / K:.6f}; '
          f'T(pole -> 1) = {1 / b1:.4f}; n -> inf limit of the zero: K/18 = {K / 18:.4f}')
print('    field count: complex (10,1,3) 30 + (10,3,1) 30 + (1,2,2) 4 + (15,2,2) 60 = 124 complex = 248 real; without (15,2,2): 64 complex = 128 real')

print('\n[2] regulator constants. Leading order in 1/n at infinite bare coupling: 1/lam_eff(p) = n B(p),')
print('    B(p) = (1/K)(ln(Lambda^2/p^2) + c_reg); MS-bar: (1/K)(ln(mu^2/p^2) + 2). MS-bar pole = Lambda exp(c_reg/2 - 1).')
# sharp cutoff: angular average of 1/(k+p)^2 in four dimensions is 1/max(k^2,p^2); check that numerically, then integrate
th = np.linspace(0, math.pi, 200001)
for r in (0.3, 0.9, 2.5):
    f = np.sin(th) ** 2 / (1 + r * r + 2 * r * np.cos(th))
    avg = np.trapz(f, th) / np.trapz(np.sin(th) ** 2, th)
    print(f'    angular average of 1/(k+p)^2 at |k|/|p| = {r}: {avg:.8f} ; 1/max(k^2,p^2) = {1 / max(1, r * r):.8f}')
Lam = 1e6; p = 1.0
k = np.exp(np.linspace(math.log(1e-8), math.log(Lam), 2000001))
integrand = k ** 3 / (k * k * np.maximum(k * k, p * p)) * k          # d ln k measure
B = np.trapz(integrand, np.log(k)) / (8 * math.pi ** 2)
c_sharp = K * B - math.log(Lam ** 2 / p ** 2)
print(f'    sharp cutoff: c_reg = {c_sharp:.6f}; MS-bar pole / cutoff = {math.exp(c_sharp / 2 - 1):.4f}; ln(cutoff/pole) = {1 - c_sharp / 2:+.4f}')


def i0e(x):
    x = np.asarray(x, float); out = np.empty_like(x)
    s = x < 500
    out[s] = np.i0(x[s]) * np.exp(-x[s])
    y = x[~s]
    out[~s] = (1 + 1 / (8 * y) + 9 / (128 * y ** 2) + 225 / (3072 * y ** 3) + 11025 / (98304 * y ** 4)) / np.sqrt(2 * math.pi * y)
    return out


gam = 0.5772156649015329
for am in (0.03, 0.01, 0.003, 0.001):
    lt = np.linspace(math.log(1e-10), math.log(60 / am ** 2), 4000001)
    t = np.exp(lt)
    I = np.trapz(t * np.exp(-am * am * t) * i0e(2 * t) ** 4 * t, lt)
    F0 = K * I + math.log(am * am) + gam
    print(f'    lattice, a m = {am}: F0 = 16pi^2 I + ln(a^2 m^2) + gamma_E = {F0:.6f}')
c_lat = 2 + F0 - gam
pole_a = math.exp(c_lat / 2 - 1)
print(f'    hypercubic: c_reg = 2 + F0 - gamma_E = {c_lat:.4f}; MS-bar pole = {pole_a:.3f}/a = {pole_a / math.pi:.3f} pi/a')
L0 = (3.3621, 3.5186)
for nm, d in (('sharp cutoff', 1 - c_sharp / 2), ('lattice, cutoff pi/a', -math.log(pole_a / math.pi)), ('lattice, cutoff 1/a', -math.log(pole_a))):
    print(f'    dL = ln(cutoff/pole), {nm}: {d:+.4f} = {100 * d / L0[1]:+.1f} to {100 * d / L0[0]:+.1f} % of L0')
print('    sign: if the physical boundary is the cutoff and the record\'s Lambda_b is the MS-bar pole, then L(to the cutoff) =')
print('    L0 + ln(cutoff/pole): longer for the sharp cutoff (pole below the cutoff), shorter for the lattice (pole above).')

print('\n[3] balance toy. D5 quartic = 1/(b1 (tau - E)) - k tau, E = extra e-folds at strong coupling (E < 0: time lost).')
print('    zero: tau (tau - E) = tau0^2 ; tau = (E + sqrt(E^2 + 4 tau0^2))/2 ; d tau/dE = 1/2 at E = 0, RISING to 1 for E > 0.')
b1 = 2 * 256 / K
for tau0 in (3.4965, 3.6249):
    row = []
    for E in (-0.6168, -0.3084, -0.0003, 0.0003, 0.3084, 1.0, 2.0, 3.73, 4.92):
        tau = (E + math.sqrt(E * E + 4 * tau0 * tau0)) / 2
        row.append(f'E {E:+.4f}: dtau {tau - tau0:+.4f} resp {(tau - tau0) / E:.3f}')
    print(f'    tau0 = {tau0}: ' + '; '.join(row))
    for dL in (0.66 * 3.3621, math.log(350 / 33.7379), math.log(350 / 28.8506), math.log(740 / 33.7379), math.log(740 / 28.8506)):
        tau = tau0 + dL; E = tau - tau0 * tau0 / tau
        print(f'      dL = +{dL:.3f}: E = {E:.2f} (average response {dL / E:.3f}); E/T(pole->1) = {E * b1:.1f}; at response 1: {dL * b1:.1f}')

print('\n[4] percentage table from the saved json outputs (ln_step2, ln_step2b, ln_step2c)')
for fn in ('ln_step2_output.json', 'ln_step2b_output.json', 'ln_step2c_output.json', 'ln_step1_output.json', 'ln_reduced_output.json'):
    d = json.load(open(LN / fn))
    if isinstance(d, dict):
        print(f'  {fn}: dict keys {list(d.keys())[:12]}')
        continue
    print(f'  {fn}: {len(d)} rows; keys of row 0: {list(d[0].keys())}')
d = json.load(open(LN / 'ln_step2c_output.json'))
r = [x['resp'] for x in d]
print(f'  ln_step2c: response min {min(r):.3f}, max {max(r):.3f}; ALL dT negative (time lost): {all(x["dT"] < 0 for x in d)}; number of rows {len(d)}')
for l0 in (10.0, 2.0, 1.0, 0.5):
    v = [100 * x['dL'] / (x['L'] - x['dL']) for x in d if x['lam0'] == l0]
    print(f'    finite boundary coupling {l0}: dL/L0 = {min(v):+.2f} to {max(v):+.2f} %')

print('\n[5] the first 1/n term at first order: dT = -(b2/b1^2) ln(lam0/lam_lo), lam_lo = 0.107: depends on the stand-in bare coupling')
b2 = -12 * 758 / K ** 2
for l0 in (8.8887, 1e2, 1e4, 1e6, 1e8, 1e12, 1e20, 1e27):
    dT = -(b2 / b1 ** 2) * math.log(l0 / 0.107)
    print(f'    lam0 = {l0:g}: dT = {dT:+.3f} = {100 * dT / L0[1]:+.1f} to {100 * dT / L0[0]:+.1f} % of L0 (response 1); at response 1/2: {50 * dT / L0[1]:+.1f} to {50 * dT / L0[0]:+.1f} %')
print('    The window is defined as the limit lam0 -> infinity (1e4 is a stand-in). The first-order estimate has no limit there.')
print('    sums of rows the table treats separately (response 1): 1/n term at 1e4 (+11.3..11.8) + sharp cutoff (+14.2..14.9) =',
      f'{11.29 + 14.2:.1f} to {11.81 + 14.9:.1f} %')
