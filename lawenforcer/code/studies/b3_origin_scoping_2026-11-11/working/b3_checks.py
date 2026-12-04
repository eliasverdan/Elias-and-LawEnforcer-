# -*- coding: utf-8 -*-
"""B3 origin scoping (11 Nov 2026): small checks C1-C7. Own code; nothing from the record is imported.
Conventions ("W1 units"): V_4 = lambda (total complex norm)^2 = (lambda/4) (phi.phi)^2 on n real fields with canonical
kinetic terms; a common mass term m^2 x (complex norm) = (m^2/2) phi.phi, so m^2 is the mass^2 of each real field.
One-loop functional form used by the record (W1, betacore.py l.6): 16 pi^2 dV/dt = 1/2 tr V''^2 + ... + sum gamma_X
phi_X.grad_X V, gamma_X = Y2_X - 3 C2_X.
Record numbers used (read from the record's files, not recomputed): g4 = 0.568090, gL = gR = 0.540755, y = 0.458480 at
m_R = 4.518e13 GeV (W1); B = 0.0085 (GL NOTE l.457); K = 0.045, Lam_h = 0.02 (GL NOTE l.455-457); the window
Lambda_b = 33.6-55.8 m_R (b1 scoping s.4.3); v = 2.6 M_WR (GLT_PROTOCOL l.95); dM_h/dlambda from GL-T K9.
"""
import sys
sys.dont_write_bytecode = True
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

K16 = 16 * math.pi ** 2
rng = np.random.default_rng(20261111)
print('B3 scoping checks, run on python', sys.version.split()[0])

# ---------------------------------------------------------------------------------------------------------------------
print('\n=== C1. The one-loop running of mass terms at the O(n) point (identity check of 1/2 tr V\'\'^2) ===')
# V = 1/2 phi.M.phi + (lam/4)(phi.phi)^2  ->  V''_ij = M_ij + lam (phi^2 delta_ij + 2 phi_i phi_j)
# claim: 1/2 tr V''^2 = 1/2 tr M^2 + lam (tr M phi^2 + 2 phi.M.phi) + (n+8)/2 lam^2 (phi^2)^2
# hence 16pi^2 dM/dt = 2 lam (tr M 1 + 2 M):  norm mass  16pi^2 dm^2/dt = 2 (n+2) lam m^2 ;
#                                             traceless  16pi^2 dM_T/dt = 4 lam M_T ;  16pi^2 dlam/dt = 2 (n+8) lam^2.
worst = 0.0
for n in (3, 8, 128, 248):
    for _ in range(5):
        A = rng.normal(size=(n, n)); M = (A + A.T) / 2
        phi = rng.normal(size=n); lam = rng.uniform(0.1, 2.0)
        p2 = phi @ phi
        H = M + lam * (p2 * np.eye(n) + 2 * np.outer(phi, phi))
        lhs = 0.5 * np.trace(H @ H)
        rhs = 0.5 * np.trace(M @ M) + lam * (np.trace(M) * p2 + 2 * phi @ M @ phi) + 0.5 * (n + 8) * lam ** 2 * p2 ** 2
        worst = max(worst, abs(lhs - rhs) / abs(lhs))
print(f'largest relative residual of the identity over 20 random cases: {worst:.2e}')
for n in (128, 248, 272):
    print(f'n = {n}: norm-mass exponent d ln m^2/d ln lam = (n+2)/(n+8) = {(n+2)/(n+8):.6f}; '
          f'traceless-mass exponent 2/(n+8) = {2/(n+8):.6f}; invariant m^2/lam^{(n+2)/(n+8):.4f}')
n = 248
for lamN in (1.0, 30.0, 1e4):
    for lam_ir in (0.05, 0.09, 0.10):
        r = lam_ir / lamN
        print(f'  lam_N = {lamN:8.0f}, lam(m_R) = {lam_ir:.2f}: norm mass x {r**((n+2)/(n+8)):.3e}; '
              f'traceless mass x {r**(2/(n+8)):.4f}; shape quartic [4] x {r**(3/64):.4f} (GL-EB A1)')
print('  e-folds spent between lam_N and lam = 1 (pure O(248) one loop): '
      + ', '.join(f'{lamN:g}: {K16/(2*(n+8))*(1-1/lamN):.4f}' for lamN in (30.0, 1e4)))
print(f'  tree-unitarity value a0 = (n+2) lam/(16 pi) = 1/2 at lam = {8*math.pi/(n+2):.4f}; a0 = 1 at lam = {16*math.pi/(n+2):.4f}')

# ---------------------------------------------------------------------------------------------------------------------
print('\n=== C2. Three-multiplet mass flow with the record\'s gauge/Yukawa anomalous dimensions (leading log in g, y) ===')
g4, gL, gR, y = 0.568090, 0.540755, 0.540755, 0.458480
nD, nP, nS = 120, 8, 120                       # Delta_R + Delta_L (parity: one mass), Phi, Sigma: real fields
C_D = 4.5 * g4 ** 2 + 2.0 * gR ** 2            # W1 fit meta: C2 R|4 = 4.5, R|R = 2
C_P = 0.75 * (gL ** 2 + gR ** 2)
C_S = 4.0 * g4 ** 2 + 0.75 * (gL ** 2 + gR ** 2)   # W1 iv_leading_log.py l.69
Y_D, Y_P, Y_S = 0.0, 4.0 * y ** 2, 0.0          # W1: Y2 R|f = 0.5 sum f^2 (set 0 here, f small), P|y = 4
gam = np.array([Y_D - 3 * C_D, Y_P - 3 * C_P, Y_S - 3 * C_S])
nvec = np.array([nD, nP, nS]); ntot = nvec.sum()
print(f'C_Delta = {C_D:.4f}, C_Phi = {C_P:.4f}, C_Sigma = {C_S:.4f}; gamma = {gam.round(4)} ; n = {ntot}')

def flow(lamN, t_end):
    """t = ln(mu/Lambda_b) from 0 down to -t_end. State: lam, then the 3x3 response matrix R (m_X^2 at mu per unit
    m_Y^2 at Lambda_b), flattened. Only the O(n) quartic and the gauge/Yukawa gammas are kept (couplings frozen)."""
    def rhs(t, s):
        lam = s[0]; R = s[1:].reshape(3, 3)
        dlam = 2 * (ntot + 8) * lam ** 2 / K16
        # 16pi^2 dm_X^2/dt = 2 lam (sum_Y n_Y m_Y^2 + 2 m_X^2) + 2 gamma_X m_X^2
        A = 2 * lam * (np.ones((3, 1)) * nvec[None, :] + 2 * np.eye(3)) + 2 * np.diag(gam)
        return np.concatenate([[dlam], (A @ R / K16).ravel()])
    s0 = np.concatenate([[lamN], np.eye(3).ravel()])
    sol = solve_ivp(rhs, [0.0, -t_end], s0, rtol=1e-10, atol=1e-14, method='LSODA')
    return sol.y[0, -1], sol.y[1:, -1].reshape(3, 3)

for ratio in (33.6, 55.8):
    t_end = math.log(ratio)
    for lamN in (1.0, 30.0, 1e4):
        lam_ir, R = flow(lamN, t_end)
        common = R @ np.ones(3)                    # response to a common boundary mass
        # a boundary mass on Phi only, and the parity-even traceless combination Delta-up / rest-down
        print(f'Lambda_b/m_R = {ratio}: lam_N = {lamN:6g} -> lam(m_R) = {lam_ir:.4f}; '
              f'common m^2: (Delta, Phi, Sigma) x {common[0]:.3e}, {common[1]:.3e}, {common[2]:.3e}')
        print(f'      Phi-only boundary mass: m_Phi^2 x {R[1,1]:.4f}, induced m_Delta^2 x {R[0,1]:.3e};  '
              f'Sigma-only: m_Sigma^2 x {R[2,2]:.4f}, induced m_Delta^2 x {R[0,2]:.3e}')
        tr = np.array([1.0, 1.0, -(nD + nP) / nS])  # traceless: sum n_X m_X^2 = 0
        print(f'      traceless (Delta,Phi up; Sigma down): -> {(R @ tr).round(4)} (input {tr.round(4)})')
# a Phi mass declared at m_R scale but imposed at Lambda_b: what it feeds into the Delta (radial) mass
lam_ir, R = flow(1e4, math.log(33.6))
print(f'induced m_Delta^2(m_R) per unit of the FINAL m_Phi^2(m_R), strong limit, 33.6: {R[0,1]/R[1,1]:.4f}')

# ---------------------------------------------------------------------------------------------------------------------
print('\n=== C3. Large-n O(n) with a hard cutoff: the invariant and the strong limit (gap equation, symmetric phase) ===')
# V = (m0^2/2) phi^2 + (lam0/4)(phi^2)^2 at cutoff Lam = 1. Leading order in 1/n:
#   sigma = m0^2 + lam0 n I(sigma),  I = (1/16pi^2)[Lam^2 - sigma ln(1 + Lam^2/sigma)]   (sigma = mass^2 of each field)
# equivalent form: sigma/lam(sigma) = m0^2/lam0 + n Lam^2/16pi^2 =: tau  with 1/lam(sigma) = 1/lam0 + (n/16pi^2) ln(1+1/sigma)
def I(sig): return (1.0 - sig * math.log(1.0 + 1.0 / sig)) / K16
def gap_sigma(m02, lam0, n=248):
    f = lambda ls: math.exp(ls) - m02 - lam0 * n * I(math.exp(ls))
    try:
        return math.exp(brentq(f, -80.0, 20.0, xtol=1e-14))
    except ValueError:
        return float('nan')
n = 248
tau_nat = n / K16
print(f'natural value of the invariant: n Lam^2/16pi^2 = {tau_nat:.4f} Lam^2 (n = {n})')
for lam0 in (1.0, 30.0, 1e4):
    for m02 in (0.0, 1.0):
        sig = gap_sigma(m02, lam0)
        lam_s = 1.0 / (1.0 / lam0 + n / K16 * math.log(1.0 + 1.0 / sig))
        print(f'  lam0 = {lam0:6g}, m0^2 = {m02:+.1f} Lam^2: physical mass^2 sigma = {sig:.4f} Lam^2; '
              f'check sigma/lam(sigma) = {sig/lam_s:.4f} vs tau = {m02/lam0 + tau_nat:.4f}')
print('  -> at fixed bare mass the strong limit sends the mass to the cutoff, not to zero.')
# how finely must m0^2 be set to get sigma = s_target (in Lam^2)?  tau = sigma/lam(sigma)
for s_t in (1e-6, 1e-5, 1e-4):
    for lam0 in (1.0, 1e4):
        lam_s = 1.0 / (1.0 / lam0 + n / K16 * math.log(1.0 + 1.0 / s_t))
        tau = s_t / lam_s
        m0c = -lam0 * tau_nat
        print(f'  target sigma = {s_t:.0e} Lam^2, lam0 = {lam0:6g}: tau = {tau:.3e} Lam^2 = {tau/tau_nat:.3e} of natural; '
              f'm0^2 = {m0c:.4g} (1 - {tau/tau_nat:.3e}) Lam^2')

# ---------------------------------------------------------------------------------------------------------------------
print('\n=== C4. The Gildener-Weinberg potential with a common mass term ===')
# V(rho) = m2 rho^2 + B rho^4 (ln(rho^2/v0^2) - 1/2), rho = complex norm along D5, m2 = mass^2 of each real field.
B = 0.0085
def vac(m2):                                    # returns x = rho^2/v0^2 at the outer stationary point, or nan
    c = -m2 / (2 * B)                           # x ln x = c
    if c < -1 / math.e: return float('nan')
    return brentq(lambda x: x * math.log(x) - c, 1 / math.e, 1e6)
def Vat(m2, x): return m2 * x + B * x * x * (math.log(x) - 0.5)
print(f'B = {B}. Positive mass (in units of v0^2 = the GW vev^2 at m2 = 0):')
m_deg = brentq(lambda m2: Vat(m2, vac(m2)), 1e-9, 2 * B / math.e * (1 - 1e-9))
x_deg = vac(m_deg)
print(f'  degenerate with the symmetric vacuum at m2 = {m_deg/B:.4f} B v0^2 (analytic e^-1/2 = {math.exp(-0.5):.4f}); '
      f'x = {x_deg:.4f}; in units of the actual vev^2: m2 = {m_deg/(B*x_deg):.4f} B rho_vac^2')
print(f'  spinodal (no broken stationary point) at m2 = 2B v0^2/e = {2/math.e:.4f} B v0^2, x = 1/e')
print('  m2/(B v0^2)   vev/v0    B_rad/B = 1 - m2/(2 B rho^2)    depth V/(-B v0^4/2)')
for mm in (-33.0, -6.0, -2.0, -1.0, -0.5, -0.1, -0.01, 0.01, 0.1, 0.3, 0.5, m_deg / B, 0.7):
    m2 = mm * B; x = vac(m2)
    if x != x: print(f'  {mm:+8.3f}   none'); continue
    print(f'  {mm:+8.3f}     {math.sqrt(x):.4f}    {1 - m2/(2*B*x):.4f}                        {Vat(m2, x)/(-B/2):.4f}')
# the band [0.6, 1.7] m_R at fixed Lambda_b: tachyonic mass that moves the vev by 1.7 or by 1.7/0.6
for fac in (1.1, 1.7, 1.7 / 0.6):
    x = fac ** 2
    print(f'  vev x {fac:.3f}: needs m2 = -{2*x*math.log(x):.4f} B v0^2 = -{2*B*x*math.log(x):.5f} v0^2 '
          f'= -{2*B*math.log(x):.5f} rho_vac^2')

# ---------------------------------------------------------------------------------------------------------------------
print('\n=== C5. Tolerances in the record\'s units ===')
v_over_MWR = 2.6                                 # record (GLT_PROTOCOL l.95); check: sqrt2/gR
print(f'v/M_WR: record 2.6; sqrt(2)/g_R = {math.sqrt(2)/gR:.4f}')
v2 = (math.sqrt(2) / gR) ** 2                    # v^2 in M_WR^2
tolB = B                                         # |m2| <= B rho_vac^2 (degeneracy), per real field
print(f'(a/b) vacuum kept (positive mass): m2 <= B v^2 = {tolB:.4f} v^2 = {tolB*v2:.4f} M_WR^2  (|m| <= {math.sqrt(tolB*v2):.3f} M_WR)')
for ratio in (33.6, 55.8):
    L2 = ratio ** 2 / v2                          # Lambda_b^2 in v^2 (M_WR = m_R)
    print(f'   Lambda_b = {ratio} M_WR: Lambda_b^2 = {L2:.1f} v^2; m2(m_R)/Lambda_b^2 <= {tolB/L2:.3e}')
Kc, Lh = 0.045, 0.02
lam_mR = 4 * Lh - Kc ** 2 / B
dlam_dm = -(Kc ** 2 / B ** 2) / 2                # d lambda(m_R) / d(m2/rho^2), K held (GL-T: K blind to the common mass)
slope = (125.18 - 109.4) / (-0.0086 + 0.0515)    # GeV per unit lambda (GL-T K9)
print(f'(c) Higgs matching: lambda(m_R) = 4 Lam_h - K^2/B_rad = {lam_mR:.4f} at m2 = 0 (record -0.20 to -0.10); '
      f'd lambda/d(m2/v^2) = {dlam_dm:.2f}; dM_h/dlambda = {slope:.0f} GeV')
print(f'    1 GeV in M_h <-> |m2| = {1/slope/abs(dlam_dm):.2e} v^2 = {1/slope/abs(dlam_dm)/B:.4f} B v^2; '
      f'lambda(m_R) = -0.0086 (125 GeV) needs B_rad = {Kc**2/(4*Lh+0.0086):.4f}, i.e. m2 = {-2*(Kc**2/(4*Lh+0.0086)-B):.4f} v^2 '
      f'(K, Lam_h held at their GW values; GL-T: mu2 0.056 v^2 with its own K, Lam_h at lower Lambda_b)')
# invariant: tau tolerance and natural size, with lam(m_R) and the exponent
for ratio in (33.6, 55.8):
    for lamN in (1.0, 1e4):
        lam_ir, R = flow(lamN, math.log(ratio))
        red = (R @ np.ones(3))[0]
        L2 = ratio ** 2 / v2
        m2_b = tolB / red                         # allowed m2(Lambda_b) in v^2
        nat_b = (ntot + 2) * lamN / K16 * L2      # one-loop quadratic sensitivity (n+2) lam_N Lambda_b^2/16pi^2, in v^2
        print(f'   {ratio} M_WR, lam_N = {lamN:6g}: allowed m2(Lambda_b) = {m2_b:.3e} v^2 = {m2_b/L2:.3e} Lambda_b^2; '
              f'natural (n+2) lam_N Lambda_b^2/16pi^2 = {nat_b/L2:.3e} Lambda_b^2; ratio = {m2_b/nat_b:.2e}')
# parity-odd soft mass needed to bring the left triplet from 0.635 M_WR to 0.2-0.3 M_WR
for target in (0.2, 0.25, 0.3):
    d = (target ** 2 - 0.635 ** 2)
    print(f'   left triplet at {target} M_WR needs a Delta_L-only mass shift {d:.4f} M_WR^2 = {d/v2:.4f} v^2 = {d/v2/B:.2f} B v^2')

# ---------------------------------------------------------------------------------------------------------------------
print('\n=== C6. Veltman-type sum at Lambda_b: (n+2) lam + 3 C2_X - 2 Y2_X (coefficient of Lambda^2/16pi^2 in m_X^2) ===')
for (name, C, Yf) in (('Delta_R', C_D, 'f'), ('Phi', C_P, 'y'), ('Sigma', C_S, '0')):
    for lamN in (0.0, 0.6, 1.0, 1e4):
        for fmax in (0.5681, 0.95, math.sqrt(4 * math.pi)):
            if Yf == 'f': Y2 = 0.5 * 3 * fmax ** 2       # W1 meta: Y2 R|f = 0.5 x sum over families of f^2 (pattern D)
            elif Yf == 'y': Y2 = 4.0 * y ** 2
            else: Y2 = 0.0
            S = (ntot + 2) * lamN + 3 * C - 2 * Y2
            if Yf != 'f' and fmax != 0.5681: continue
            print(f'  {name:8s} lam_N = {lamN:7g}, f = {fmax:.3f}: scalar {(ntot+2)*lamN:10.1f} + gauge {3*C:6.3f} - Yukawa {2*Y2:6.3f} = {S:10.3f}')
print('  the sum is positive for every lam_N >= 0 unless sum_fam f^2 > 3 C_Delta = '
      f'{3*C_D:.3f} (f > {math.sqrt(3*C_D/3):.3f} on all three families), and then only for lam_N < {(3*4*math.pi-3*C_D)/(ntot+2):.3f}')

# ---------------------------------------------------------------------------------------------------------------------
print('\n=== C7. Spectral action: the size of f2 that B3 would need ===')
# m^2 = -4 f2 Lambda^2/f0 per real field (b1 scoping T1). For f(u) = exp(-u): f0 = 1, f2 = int f(u) u du = 1 (CC moments).
for ratio in (33.6, 55.8):
    L2 = ratio ** 2 / v2
    print(f'  Lambda = Lambda_b = {ratio} M_WR: |m^2| <= B v^2 needs f2/f0 <= {tolB/(4*L2):.3e} (in units where the cutoff function has width 1)')
print('  rescaling f(u) -> f(u/eps): f2 -> eps^2 f2, i.e. a cutoff at eps Lambda; eps <= '
      f'{math.sqrt(tolB/(4*33.6**2/v2)):.4f} to {math.sqrt(tolB/(4*55.8**2/v2)):.4f}: the cutoff would sit at or below '
      f'{math.sqrt(tolB/(4*33.6**2/v2))*33.6:.3f} M_WR')
print('\ndone')
