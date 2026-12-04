# -*- coding: utf-8 -*-
"""Referee checks for the B3 scoping (11 Nov 2026). Own code; imports nothing from the record or from b3_checks.py.
numpy only (hand-written RK4, bisection, quadrature). Units as the report: V4 = (lam/4)(phi.phi)^2, mass (m2/2) phi.phi.
"""
import sys, math
sys.dont_write_bytecode = True
import numpy as np
K16 = 16 * math.pi ** 2
rng = np.random.default_rng(7)

def bisect(f, a, b, n=200):
    fa = f(a)
    for _ in range(n):
        c = 0.5 * (a + b); fc = f(c)
        if (fa > 0) == (fc > 0): a, fa = c, fc
        else: b = c
    return 0.5 * (a + b)

print('=== Q4a. One-loop mass flow from 1/2 tr V\'\'^2, extracted by a polynomial fit in the field scale ===')
# F(s) = 1/2 tr V''(s phi)^2 = c0 + c2 s^2 + c4 s^4 ; the s^2 part is the flow of the mass term (1/2) phi.dM.phi
for n in (6, 40, 248):
    A = rng.normal(size=(n, n)); M = (A + A.T) / 2; lam = 0.37; phi = rng.normal(size=n)
    ss = np.array([0.5, 1.0, 1.5, 2.0])
    F = []
    for s in ss:
        p = s * phi; H = M + lam * ((p @ p) * np.eye(n) + 2 * np.outer(p, p)); F.append(0.5 * np.trace(H @ H))
    c = np.linalg.lstsq(np.vstack([ss ** 0, ss ** 2, ss ** 4]).T, np.array(F), rcond=None)[0]
    dM = 2 * lam * (np.trace(M) * np.eye(n) + 2 * M)
    print(f' n={n}: fitted s^2 coefficient {c[1]:.10g} vs (1/2) phi.[2 lam (trM + 2M)].phi = {0.5*phi@dM@phi:.10g};'
          f' s^4: {c[2]:.10g} vs (n+8)/2 lam^2 (phi^2)^2 = {0.5*(n+8)*lam**2*(phi@phi)**2:.10g}')
n = 248
print(f' exponents n=248: norm (n+2)/(n+8) = {(n+2)/(n+8):.6f}; traceless 2/(n+8) = {2/(n+8):.6f}')
# cross-check against the textbook O(N): V = lam4/4! (phi^2)^2, beta = (N+8) lam4^2/(3 K16), gamma_m2 = (N+2) lam4/(3 K16),
# lam4 = 6 lam  ->  dlam/dt = 2 (N+8) lam^2/K16, dm2/dt = 2 (N+2) lam m2/K16 : same.

print('\n=== Q4b. Own RK4 flow, three multiplets (Delta 120, Phi 8, Sigma 120), O(n) quartic + gauge/Yukawa gammas ===')
g4, gL, gR, y = 0.568090, 0.540755, 0.540755, 0.458480
C = np.array([4.5 * g4**2 + 2 * gR**2, 0.75 * (gL**2 + gR**2), 4 * g4**2 + 0.75 * (gL**2 + gR**2)])
Y2 = np.array([0.0, 4 * y**2, 0.0])
gam = Y2 - 3 * C
nv = np.array([120.0, 8.0, 120.0]); nt = nv.sum()
def run(lamN, L, m0, gauge=True, steps=3000):
    # integrate in u = ln(Lambda_b/mu) from 0 to L; variable x = 1/lam is linear, so step uniformly in u with exact lam(u)
    b = 2 * (nt + 8) / K16
    lam_of = lambda u: 1.0 / (1.0 / lamN + b * u)
    def rhs(u, m):
        lam = lam_of(u)
        d = 2 * lam * ((nv @ m) + 2 * m) + (2 * gam * m if gauge else 0.0)
        return -d / K16
    # non-uniform grid: the flow is stiff near u = 0 when lamN is large -> grid uniform in ln(1/lamN/b + u)
    eps = 1.0 / (lamN * b)
    w = np.linspace(math.log(eps), math.log(eps + L), steps + 1); us = np.exp(w) - eps
    m = np.array(m0, float)
    for i in range(steps):
        u, h = us[i], us[i + 1] - us[i]
        k1 = rhs(u, m); k2 = rhs(u + h / 2, m + h / 2 * k1); k3 = rhs(u + h / 2, m + h / 2 * k2); k4 = rhs(u + h, m + h * k3)
        m = m + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return lam_of(L), m
v2 = (math.sqrt(2) / gR) ** 2; B = 0.0085
store = {}
for ratio in (33.6, 55.8):
    L = math.log(ratio)
    for lamN in (1.0, 30.0, 1e4):
        lir, mc = run(lamN, L, [1, 1, 1]); _, mo = run(lamN, L, [1, 1, 1], gauge=False)
        _, mp = run(lamN, L, [0, 1, 0]); _, ms = run(lamN, L, [0, 0, 1])
        ana = (lir / lamN) ** ((nt + 2) / (nt + 8))
        store[(ratio, lamN)] = (lir, mc[0])
        print(f' L_b/m_R={ratio}, lamN={lamN:g}: lam(m_R)={lir:.4f}; common, O(n) only: {mo[0]:.3e} (analytic {ana:.3e});'
              f' with gauge (D,P,S): {mc[0]:.3e}, {mc[1]:.3e}, {mc[2]:.3e}')
        print(f'      Phi-only: m_P x {mp[1]:.4f}, m_D induced {mp[0]:.4f} (ratio {mp[0]/mp[1]:.4f});'
              f' Sigma-only: m_S x {ms[2]:.4f}, m_D induced {ms[0]:.4f}')
print(' e-folds lam 1e4 -> 1:', K16 / (2 * (nt + 8)) * (1 - 1e-4), '; 1 -> 0.09:', K16 / (2 * (nt + 8)) * (1 / 0.09 - 1))
print(' rates at m_R: quartic 2(n+2)lam/K16 =', [round(2 * 250 * l / K16, 3) for l in (0.0767, 0.0878)],
      '; gauge 2*3*C_Delta/K16 =', round(6 * C[0] / K16, 3))

print('\n=== Q3. GW potential V = m2 x + B x^2 (ln x - 1/2), x = rho^2/v0^2 : brute force on a grid ===')
xs = np.linspace(1e-6, 4.0, 400001)
def scan(mm):   # mm = m2/(B v0^2)
    V = mm * xs + xs ** 2 * (np.log(xs) - 0.5)          # in units of B v0^4
    dV = np.diff(V)
    idx = np.where((dV[:-1] < 0) & (dV[1:] >= 0))[0]       # interior local minima
    if len(idx) == 0: return None
    i = idx[-1] + 1
    return xs[i], V[i]
def has_min(mm): return scan(mm) is not None
m_sp = bisect(lambda mm: 1.0 if has_min(mm) else -1.0, 0.5, 1.0, 40)
m_dg = bisect(lambda mm: -scan(mm)[1], 0.3, 0.7, 40)
xsp = scan(m_sp - 1e-6)[0]; xdg = scan(m_dg)[0]
print(f' broken minimum disappears at m2 = {m_sp:.4f} B v0^2 (2/e = {2/math.e:.4f}), there x = {xsp:.3f} (1/e = {1/math.e:.3f})'
      f' -> m2 = {m_sp/xsp:.3f} B rho_vac^2')
print(f' degenerate with phi = 0 at m2 = {m_dg:.4f} B v0^2 (e^-1/2 = {math.exp(-0.5):.4f}), x = {xdg:.4f} -> m2 = {m_dg/xdg:.4f} B rho_vac^2')
for mm in (-33.4, -6.1, -1.0, -0.46, -0.1, 0.1, 0.3, 0.6):
    x, V = scan(mm) if mm > -7 else (None, None)
    if x is None:
        x = bisect(lambda z: z * math.log(z) + mm / 2, 1.0, 50.0); V = mm * x + x * x * (math.log(x) - 0.5)
    print(f'   m2 = {mm:+.2f} B v0^2: vev/v0 = {math.sqrt(x):.4f}, B_rad/B = {1 - mm/(2*x):.4f}, depth/(B v0^4/2) = {-2*V:.3f}')
print(' in physical units (actual vev v = 2.615 M_WR fixed): degenerate at m2 = B v^2 = %.4f v^2; spinodal at 2 B v^2 = %.4f v^2'
      % (B, 2 * B))
for ratio in (33.6, 55.8):
    L2 = ratio ** 2 / v2
    print(f'   Lambda_b = {ratio} M_WR: Lambda_b^2 = {L2:.1f} v^2; B v^2 = {B/L2:.2e} Lambda_b^2; 2 B v^2 = {2*B/L2:.2e} Lambda_b^2;'
          f' B v^2 = {B*v2:.4f} M_WR^2, |m| = {math.sqrt(B*v2):.3f} M_WR')
Kc, Lh = 0.045, 0.02
print(f' Higgs: lambda = 4 Lh - K^2/B_rad = {4*Lh - Kc**2/B:.4f}; d lambda/d(m2/v^2) = -K^2/(2 B^2) = {-Kc**2/(2*B*B):.2f};'
      f' finite m2=+0.1Bv0^2: B_rad {B*0.9473:.5f} -> lambda {4*Lh - Kc**2/(B*0.9473):.4f}')
sl = (125.18 - 109.4) / (0.0515 - 0.0086)
print(f'   slope {sl:.0f} GeV per unit lambda -> 1 GeV = {1/sl/(Kc**2/(2*B*B)):.2e} v^2 = {1/sl/(Kc**2/(2*B*B))/B:.3f} B v^2;'
      f' 3 GeV window = {3/sl/(Kc**2/(2*B*B))/B:.3f} B v^2')

print('\n=== Q3/Q4. Tuning numbers ===')
for ratio in (33.6, 55.8):
    L2 = ratio ** 2 / v2
    for lamN in (1.0, 30.0, 1e4):
        lir, red = store[(ratio, lamN)]
        allowed_b = B / red / L2                       # allowed m2(Lambda_b)/Lambda_b^2 (vacuum criterion, Delta row)
        nat = (nt + 2) * lamN / K16
        print(f' {ratio}, lamN={lamN:g}: allowed m2(L_b) = {allowed_b:.3e} L_b^2; loop-natural {nat:.3e} L_b^2 -> {allowed_b/nat:.2e};'
              f' if natural = 1 x L_b^2 (lam-independent): {allowed_b:.2e}; Higgs +-3 GeV criterion: x {3/sl/(Kc**2/(2*B*B))/B:.3f}')
lam_nda = K16 / (nt + 2)
for ratio in (33.6, 55.8):
    lir, m = run(lam_nda, math.log(ratio), [1, 1, 1])
    print(f' NDA-strong boundary lam_N = 16pi^2/(n+2) = {lam_nda:.3f}: reduction {m[0]:.3f}; allowed m2(L_b) = {B/m[0]/(ratio**2/v2):.2e} L_b^2 (natural ~ L_b^2)')
print(f' plain hierarchy: v^2/Lambda_b^2 = {v2/33.6**2:.2e} .. {v2/55.8**2:.2e}; tau allowed = B v^2/lam(m_R) = {B/0.0878:.3f}..{B/0.0767:.3f} v^2'
      f' -> tau/tau_nat = {B/0.0878*v2/33.6**2/(248/K16):.2e} .. {B/0.0767*v2/55.8**2/(248/K16):.2e}')
print(f' traceless: gauge-natural 3(C_D - C_S)/K16 = {3*(C[0]-C[2])/K16:.4f} L_b^2; Delta-Phi incl. Yukawa: '
      f'{(3*(C[0]-C[1]) + 2*Y2[1])/K16:.4f} L_b^2; allowed Sigma mass 1.7 B v^2 = {1.7*B*v2/33.6**2:.1e}..{1.7*B*v2/55.8**2:.1e} L_b^2')

print('\n=== Q4c. Large-n gap equation, hard cutoff, by direct quadrature (no closed form used) ===')
kk = np.linspace(0.0, 1.0, 20001)
def tad(sig):   # int d^4k/(2pi)^4 1/(k^2+sig), |k|<1 : (1/8pi^2) int k^3/(k^2+sig) dk  (trapezoid)
    f = kk ** 3 / (kk ** 2 + sig)
    return (f.sum() - 0.5 * (f[0] + f[-1])) * (kk[1] - kk[0]) / (8 * math.pi ** 2)
def gap(m02, lam0, n=248):
    f = lambda ls: math.exp(ls) - m02 - lam0 * n * tad(math.exp(ls))
    if f(-40.0) > 0: return None
    return math.exp(bisect(f, -40.0, 15.0, 70))
for lam0 in (1.0, 30.0, 1e4):
    print(f' lam0={lam0:g}: sigma(m0^2=0) = {gap(0.0, lam0):.4f} Lam^2; sigma(m0^2=+1) = {gap(1.0, lam0):.4f}')
tc = 248 / K16
for lam0 in (1.0, 30.0, 1e4):
    # bare mass needed for sigma = 1e-5 Lam^2
    m0 = bisect(lambda mm: (gap(mm, lam0) or 0.0) - 1e-5, -lam0 * tc * 1.0000001, -lam0 * tc * 0.9, 50)
    print(f' lam0={lam0:g}: sigma = 1e-5 needs m0^2 = {m0:.6g} = -lam0 x {tc:.4f} x (1 - {1 + m0/(lam0*tc):.3e})')
print(' dim-reg reading (no additive term): tau = m0^2/lam0 ; sigma = lam(sigma) m0^2/lam0 -> 0 as lam0 -> inf at fixed m0^2.')

print('\n=== Q5. Veltman sum (n+2) lam + 3 C2 - 2 Y2, boson/fermion ratio for Delta ===')
for lamN in (0.6, 1.0, 1e4):
    for f in (0.4, 0.5681, 0.95, math.sqrt(4 * math.pi)):
        Yd = 0.5 * 3 * f * f
        print(f'  lamN={lamN:g}, f={f:.3f}: boson {(nt+2)*lamN + 3*C[0]:.1f}, fermion {2*Yd:.3f}, ratio {((nt+2)*lamN + 3*C[0])/(2*Yd):.3g}')
print(f'  Phi at lamN=0: 3C - 2Y2 = {3*C[1] - 2*Y2[1]:.3f} (negative); zero at lamN = {(2*Y2[1]-3*C[1])/(nt+2):.2e}')
print(f'  Delta at lamN=0 zero needs f = {math.sqrt(3*C[0]/3):.3f} (three equal families)')
print('\n=== Q5. f2 ===')
print(f'  f2/f0 <= B v^2/(4 Lambda^2) = {B/(4*33.6**2/v2):.2e} .. {B/(4*55.8**2/v2):.2e}; cutoff at eps Lambda = {math.sqrt(B*v2/4):.3f} M_WR')
print(f'  left triplet 0.635 -> 0.2..0.3 M_WR: shift {(0.2**2-0.635**2)/v2/B:.2f} .. {(0.3**2-0.635**2)/v2/B:.2f} B v^2;'
      f' floors: sqrt(0.0595) v = {math.sqrt(0.0595*v2):.3f}, sqrt(0.042) v = {math.sqrt(0.042*v2):.3f} M_WR')
print('done')
