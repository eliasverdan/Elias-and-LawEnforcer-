# -*- coding: utf-8 -*-
"""Exploratory (not pre-registered): UV control of Kaluza-Klein isometry gauge couplings (failure F3).

Sections
  A  reproduce the kkt control numbers for N = (S5 x S3)/Z2 (flux-doubled)
  B  the universal identity (M_D l_K)^2 V_P = 2/g^2 ; symmetric-space coefficient c = h d/(4(d-1) dimG), Monte-Carlo checks
  C  alternative internal spaces (PS isometry / PS-containing), single spheres S^n, extra factors
  D  free quotients: PS-, LR-, SM-preserving; W_B Z3 lens quotient; systoles; volume (Guenther) bound
  E  warping / induced / power-law sign (numbers only where computable)
  F  Einstein point, flux factor at the Einstein point, robustness of the window statement
  G  string reading: level-k WZW match, Kac-Moody levels, conformal weights
  H  flux quanta in 12D Planck units
"""
import math, sys, itertools
import numpy as np

MB = 2.435e18                      # reduced Planck mass (GeV), as in kkt_run.py
a_c, b_c = 2.0817642254472726e-18, 1.5671203116181788e-18   # kkt central radii (1/GeV), results/kkt_run.json
NS12 = 309.0                        # kkt species count (core fields)

def vol_sphere(n, R=1.0):
    return math.exp(lvol_sphere(n)) * R ** n

def lvol_sphere(n):
    return math.log(2) + (n + 1) / 2 * math.log(math.pi) - math.lgamma((n + 1) / 2)

def Lam_fac(D, Ns):
    """Lambda_s / M_D = [(4 pi)^{D/2} Gamma(D/2) / Ns]^{1/(D-2)} (kkt convention generalised)."""
    return ((4 * math.pi) ** (D / 2) * math.gamma(D / 2) / Ns) ** (1.0 / (D - 2))

def hr(t):
    print('\n' + '=' * 110 + '\n' + t + '\n' + '=' * 110)

# ---------------------------------------------------------------------------------------------------------------
hr('A. Reproduce kkt control numbers for N (flux-doubled, central trajectory)')
K4 = (MB * a_c) ** 2 / 6; KL = (MB * b_c) ** 2 / 4
g4, gL = K4 ** -0.5, KL ** -0.5
volN = math.pi ** 5 * a_c ** 5 * b_c ** 3
M12 = (MB ** 2 / volN) ** 0.1
Ls = M12 * Lam_fac(12, NS12)
print('1/a = %.4e GeV, 1/b = %.4e GeV, a/b = %.5f' % (1 / a_c, 1 / b_c, a_c / b_c))
print('g4(tree) = %.4f, gL(tree) = %.4f, 1/g4^2 = %.4f, 1/gL^2 = %.4f, r = g4^2/gL^2 = %.4f' % (g4, gL, K4, KL, g4**2/gL**2))
print('M12 = %.4e GeV; M12 a = %.4f, M12 b = %.4f; Lambda_s/M12 = %.4f; Ls a = %.3f, Ls b = %.3f'
      % (M12, M12 * a_c, M12 * b_c, Lam_fac(12, NS12), Ls * a_c, Ls * b_c))
U = lambda L, rs: sum((L * r) ** -2 for r in rs) / len(rs)
print('U(Ls) = %.4f, U(M12) = %.4f' % (U(Ls, [a_c, b_c]), U(M12, [a_c, b_c])))

# ---------------------------------------------------------------------------------------------------------------
hr('B. Universal identity and group-theory coefficient')
# canonical generator: Tr_fund T^2 = 1/2. Average Killing norm l_K^2 = <|K_T|^2>.
# 1/g^2 = Mbar^2 * f_flux * l_K^2 / 2 and Mbar^2 = M_D^{D-2} Vol  =>  (M_D l_K)^2 * V_P * f_flux = 2/g^2, V_P = M_D^{D-4} Vol.
lK4 = math.sqrt(a_c ** 2 / 6); lKL = math.sqrt(b_c ** 2 / 4)     # no-flux averages: S5 R^2/6, S3 R^2/4
VP = M12 ** 8 * volN
for nm, lk, g in (('SU(4) on S5', lK4, g4), ('SU(2)_L on S3', lKL, gL)):
    lhs = (M12 * lk) ** 2 * VP * 2.0
    print('%-14s: M12 l_K = %.4f, V_P = %.3f, (M12 l_K)^2 V_P * 2(flux) = %.4f  vs 2/g^2 = %.4f'
          % (nm, M12 * lk, VP, lhs, 2 / g ** 2))

# Monte-Carlo check of c = <|K_T|^2> / (2 R_E^2) with R_E the Einstein radius (Ric = (d-1)/R_E^2)
rng = np.random.default_rng(12345)
def c_formula(h, d, dimG):
    return h * d / (4.0 * (d - 1) * dimG)
# S5: T in so(6) with tr_vec T^2 = 1 (T_vec/T_fund = 2)
T6 = np.zeros((6, 6)); T6[0, 1], T6[1, 0] = -1 / math.sqrt(2), 1 / math.sqrt(2)
y = rng.normal(size=(400000, 6)); y /= np.linalg.norm(y, axis=1)[:, None]
mc_S5 = np.mean(np.sum((y @ T6.T) ** 2, axis=1)) / 2.0
# S3 with SU(2)_L acting on R^4 = (2,2): tr_4 T^2 = 1
T4 = np.zeros((4, 4)); T4[0, 1], T4[1, 0], T4[2, 3], T4[3, 2] = -.5, .5, -.5, .5
y = rng.normal(size=(400000, 4)); y /= np.linalg.norm(y, axis=1)[:, None]
mc_S3 = np.mean(np.sum((y @ T4.T) ** 2, axis=1)) / 2.0
# S2 with SU(2) acting as spin 1 (tr T^2 = 2)
T3 = np.zeros((3, 3)); T3[0, 1], T3[1, 0] = -1, 1
y = rng.normal(size=(400000, 3)); y /= np.linalg.norm(y, axis=1)[:, None]
mc_S2 = np.mean(np.sum((y @ T3.T) ** 2, axis=1)) / 2.0
# CP3 (Fubini-Study, Ric = 8 => R_E^2 = 5/8): |K_X|^2 = |Tz|^2 - |z^dag T z|^2, T = diag(1,-1,0,0)/2
T = np.diag([.5, -.5, 0, 0]).astype(complex); T[0, 2] = T[2, 0] = 0
z = rng.normal(size=(400000, 4)) + 1j * rng.normal(size=(400000, 4)); z /= np.linalg.norm(z, axis=1)[:, None]
Tz = z @ T.T
kk = np.sum(np.abs(Tz) ** 2, axis=1) - np.abs(np.sum(np.conj(z) * Tz, axis=1)) ** 2
mc_CP3 = np.mean(kk) / (2 * 5 / 8)
print('\nc (1/g^2 = c Mbar^2 R_E^2, no flux):  Monte Carlo  vs  h d/(4(d-1)dimG)')
for nm, mc, (h, d, dG) in (('S5  SU(4)', mc_S5, (4, 5, 15)), ('S3  SU(2)_L', mc_S3, (2, 3, 6)),
                           ('S2  SU(2)', mc_S2, (2, 2, 3)), ('CP3 SU(4)', mc_CP3, (4, 6, 15))):
    print('  %-12s %.5f   %.5f' % (nm, mc, c_formula(h, d, dG)))
# S3's SU(2)_L: SO(4) not simple; formula with dimG = 6 and h = 2 applies by L<->R parity (checked by MC above).

# ---------------------------------------------------------------------------------------------------------------
hr('C. Alternative internal spaces at the observed couplings (g4 = %.4f, gL = gR = %.4f)' % (g4, gL))
# factor list: (name, d, c, Vhat, which coupling, flux factor)
S = lambda n: ('S%d' % n, n, 1.0 / (2 * (n + 1)), lvol_sphere(n))
CP3 = ('CP3', 6, 0.08, math.log((math.pi ** 3 / 6) / (5 / 8) ** 3))
S2 = ('S2', 2, 1.0 / 3, math.log(4 * math.pi))
def evaluate(name, factors, quot=1.0, flux=1.0, Ns=None, verbose=True):
    """factors: (fname, d, c, log Vhat, g). Radius from 1/g^2 = flux c Mbar^2 R^2. Work in units R_1 = 1 (logs)."""
    D = 4 + sum(f[1] for f in factors)
    if Ns is None:
        Ns = D * (D - 3) / 2.0
    lR = [-math.log(f[4] * MB * math.sqrt(flux * f[2])) for f in factors]           # ln R (1/GeV)
    lvol = sum(f[3] + f[1] * l for f, l in zip(factors, lR)) - math.log(quot)
    lMD = (2 * math.log(MB) - lvol) / (D - 2)
    lfac = ((D / 2) * math.log(4 * math.pi) + math.lgamma(D / 2) - math.log(Ns)) / (D - 2)
    MDR = [math.exp(lMD + l) for l in lR]
    LsR = [math.exp(lMD + lfac + l) for l in lR]
    out = dict(D=D, MDR=MDR, LsR=LsR, U=sum(x ** -2 for x in LsR) / len(LsR), UM=sum(x ** -2 for x in MDR) / len(MDR),
               VP=math.exp((D - 4) * lMD + lvol))
    if verbose:
        print('  %-40s D=%2d  M_D R = %-20s Ls R = %-18s U(Ls) = %5.1f%%  U(M_D) = %4.0f%%  V_P = %.3g'
              % (name, D, ', '.join('%.3f' % x for x in out['MDR']), ', '.join('%.2f' % x for x in out['LsR']),
                 100 * out['U'], 100 * out['UM'], out['VP']))
    return out
s5, s3 = S(5), S(3)
evaluate('N=(S5xS3)/Z2 flux-doubled [Ns=309]', [s5 + (g4,), s3 + (gL,)], quot=2, flux=2, Ns=309)
evaluate('N pure metric [Ns=309]', [s5 + (g4,), s3 + (gL,)], quot=2, flux=1, Ns=309)
evaluate('S5xS3 (no Z2) pure metric', [s5 + (g4,), s3 + (gL,)], quot=1, flux=1)
evaluate('CP3 x S3 pure metric', [CP3 + (g4,), s3 + (gL,)])
evaluate('S5 x S2 x S2 pure metric', [s5 + (g4,), S2 + (gL,), S2 + (gL,)])
evaluate('CP3 x S2 x S2 pure metric', [CP3 + (g4,), S2 + (gL,), S2 + (gL,)])
evaluate('RP5 x RP3 flux (max PS-preserving quot.)', [s5 + (g4,), s3 + (gL,)], quot=4, flux=2, Ns=309)
print('\n  single spheres S^n, SO(n+1) coupling g = 0.5 (contains PS for n >= 9), Ns = graviton dof D(D-3)/2:')
print('   n    D   c*Vhat      M_D R    Ls R    U(Ls)')
first = {}
for n in list(range(2, 12)) + [15, 20, 30, 50, 80, 120, 200, 400]:
    o = evaluate('S%d' % n, [S(n) + (0.5,)], verbose=False)
    cv = S(n)[2] * math.exp(S(n)[3])
    print('  %3d  %3d  %9.3g  %7.3f  %6.2f  %6.2f%%' % (n, o['D'], cv, o['MDR'][0], o['LsR'][0], 100 * o['U']))
for target in (1.0, 2.0, 3.0):
    n = 1
    while True:
        o = evaluate('', [S(n) + (0.5,)], verbose=False)
        if o['MDR'][0] >= target:
            break
        n += 1
    print('  smallest n with M_D R >= %.0f at g = 0.5: n = %d (D = %d)' % (target, n, n + 4))
print('  asymptotic check: M_D R ~ sqrt(n/(2 pi e)) at large n: n=400 -> %.3f' % math.sqrt(400 / (2 * math.pi * math.e)))
# extra factor Y of volume V_Y: (M_D R)^{d+2} = X / (M_D^k V_Y), X = 1/(c g^2 Vhat) of the gauge factor
print('\n  extra factor Y (dim k) multiplying N: (M_D R)^{10+k} = X_N / (M_D^k Vol_Y); X_N(a) = (M12 a)^10 = %.4f'
      % ((M12 * a_c) ** 10))
for k, VYP in ((1, 1.0), (1, 2 * math.pi), (2, (2 * math.pi) ** 2), (1, 0.1), (6, 1.0), (6, 1e-3)):
    # solve rho^{10} = X / VYP with rho = M_D a  (Vol_Y in D-dim Planck units fixed)
    rho = ((M12 * a_c) ** 10 / VYP) ** 0.1
    print('    k=%d, M_D^k Vol_Y = %8.3g  ->  M_D a = %.3f' % (k, VYP, rho))

# ---------------------------------------------------------------------------------------------------------------
hr('D. Free quotients X/Gamma: M12 R vs systole (central radii a, b fixed by the couplings)')
def planck(quot_rel_N):
    return (MB ** 2 / (volN / quot_rel_N)) ** 0.1
sys_N = math.pi * math.hypot(a_c, b_c)
print('N itself: systole = pi sqrt(a^2+b^2) = %.3f b; M12 sys = %.3f; Ls sys = %.3f'
      % (sys_N / b_c, M12 * sys_N, Ls * sys_N))

def sys_cyclic(k, s, a, b, with_Z2=True):
    """Gamma = < (2pi/k, 2pi s/k) > (x < (pi, pi) >): Clifford translations on S5 (weight a) and S3 (weight b)."""
    best = float('inf')
    eps_list = [(0.0, 0.0), (math.pi, math.pi)] if with_Z2 else [(0.0, 0.0)]
    j = np.arange(k)
    for e5, e3 in eps_list:
        t5 = (2 * math.pi * j / k + e5) % (2 * math.pi); t5 = np.minimum(t5, 2 * math.pi - t5)
        t3 = (2 * math.pi * ((j * s) % k) / k + e3) % (2 * math.pi); t3 = np.minimum(t3, 2 * math.pi - t3)
        dd = np.hypot(a * t5, b * t3)
        if e5 == 0.0 and e3 == 0.0:
            dd = dd[1:]
        if dd.size:
            best = min(best, float(dd.min()))
    return best

print('\n D1. PS-preserving: Gamma must be central in PS -> at most RP5 x RP3 (|Gamma| = 2 relative to N):')
Mq = planck(2)
sysRP = min(math.pi * a_c, math.pi * b_c)
print('     M12 a = %.3f, M12 b = %.3f (x%.4f); systole = pi b = %.3f b, M12 sys = %.3f'
      % (Mq * a_c, Mq * b_c, 2 ** 0.1, sysRP / b_c, Mq * sysRP))

print('\n D2. LR-preserving (keeps SU(3)xU(1)_{B-L}xSU(2)_LxSU(2)_R): Gamma = Z_k in the Hopf U(1)_{B-L} of S5 (x Z2).')
print('     k = 3 is the geometric W_B quotient (W_B acts on R^6 = C^3 as the scalar omega: free).')
print('     k     |G|/|Z2|   M12 a    M12 b    sys/b     M12 sys   Ls sys    Ls b')
for k in (1, 2, 3, 4, 6, 10, 30, 100, 1000, 10 ** 4, 10 ** 5, 10 ** 6):
    Mq = planck(k)
    sy = sys_cyclic(k, 0, a_c, b_c) if k <= 10 ** 5 else min(2 * math.pi * a_c / k, math.hypot(math.pi * a_c / k, math.pi * b_c))
    Lq = Mq * Lam_fac(12, NS12)
    print('  %7d  %7d   %6.3f   %6.3f   %7.4f   %7.4f   %7.3f   %6.2f' % (k, k, Mq * a_c, Mq * b_c, sy / b_c, Mq * sy,
                                                                      Lq * sy, Lq * b_c))

print('\n D3. SM-preserving (SU(2)_R -> U(1)_R allowed): Gamma cyclic in U(1)_H(S5) x U(1)_R(S3), best s per k:')
print('     k        best s    M12 a    M12 b    sys/b      M12 sys    Ls sys   hexagonal estimate sys/b')
A_tor = (2 * math.pi * a_c) * (2 * math.pi * b_c)
for k in (2, 3, 5, 7, 10, 30, 100, 300, 1000, 3000, 10000, 30000):
    best_s, best = 0, -1
    cand = range(0, k) if k <= 3000 else sorted(set(np.random.default_rng(k).integers(1, k, 3000).tolist()))
    for s in cand:
        sy = sys_cyclic(k, s, a_c, b_c)
        if sy > best:
            best, best_s = sy, s
    Mq = planck(k); Lq = Mq * Lam_fac(12, NS12)
    hexs = math.sqrt(2 * A_tor / (2 * k) / math.sqrt(3))       # |Gamma| = 2k points on the torus (Z2 included)
    print('  %7d  %7d   %6.3f   %6.3f   %8.5f   %8.5f   %7.4f   %8.5f' % (k, best_s, Mq * a_c, Mq * b_c, best / b_c,
                                                                     Mq * best, Lq * best, hexs / b_c))

print('\n D4. Any free isometric Gamma (gauge group ignored): Guenther/volume bound sys <= 2 (Vol(N)/(|G| omega_8))^{1/8}')
om8 = math.pi ** 4 / math.gamma(5)
print('     |G|/2        M12 a    M12 b    sys_max/b   M12 sys_max   min(M12 b, M12 sys_max)')
bestmin = (0, None)
for e in np.arange(0, 8.01, 0.5):
    q = 10 ** e
    Mq = planck(q)
    smax = 2 * (volN / q / om8) ** 0.125
    smax = min(smax, sys_N)
    mn = min(Mq * b_c, Mq * smax)
    if mn > bestmin[0]:
        bestmin = (mn, q)
    print('  %10.3g   %6.3f   %6.3f   %8.4f     %8.4f      %.4f' % (q, Mq * a_c, Mq * b_c, smax / b_c, Mq * smax, mn))
# fine optimisation
qs = np.logspace(0, 8, 4001)
vals = [min(planck(q) * b_c, planck(q) * min(2 * (volN / q / om8) ** 0.125, sys_N)) for q in qs]
i = int(np.argmax(vals))
print('  optimum of min(M12 b, M12 sys_max) over |G|: %.4f at |G|/2 = %.3g (M12 a there %.3f)'
      % (vals[i], qs[i], planck(qs[i]) * a_c))
# requirement for M12 b >= L:
for Lt in (1, 2, 3):
    q = (Lt / (M12 * b_c)) ** 10
    smax = 2 * (volN / q / om8) ** 0.125
    print('  M12 b >= %d needs |G|/2 >= %.3g ; then sys_max = %.4f b, M12 sys_max = %.3f' % (Lt, q, smax / b_c, Lt * smax / b_c))

# ---------------------------------------------------------------------------------------------------------------
hr('E. Induced / threshold contributions: (M_D l_K)^2 V_P f = 2 (1/g^2 - delta_g), independent of Mbar')
for frac in (-1.37, -0.5, 0.0, 0.5, 0.9):
    fac = (1 - frac) ** 0.1
    print('  delta_g = %+5.2f /g^2  ->  M12 a scales by %.3f  (M12 a = %.3f)' % (frac, fac, fac * M12 * a_c))
P4, PL = -5.74572624135284, -4.557717577204094       # kkt T3 power-law terms at Ls a = 3.53 (1/g^2 units)
print('  kkt power-law terms at Lambda_s: P4 = %.3f, PL = %.3f vs K4 = %.3f, KL = %.3f: |P4|/K4 = %.2f, |PL|/KL = %.2f'
      % (P4, PL, K4, KL, abs(P4) / K4, abs(PL) / KL))
print('  if the tree term must absorb them: K4 -> %.3f (x%.2f), a -> a x %.3f, M12 a -> x %.3f'
      % (K4 - P4, (K4 - P4) / K4, math.sqrt((K4 - P4) / K4), ((K4 - P4) / K4) ** 0.1))
print('  species: Lambda_s/M_D = (..)^{1/10}: N_s = 309 -> %.3f ; N_s = 3090 -> %.3f ; N_s = 30900 -> %.3f'
      % (Lam_fac(12, 309), Lam_fac(12, 3090), Lam_fac(12, 30900)))

# ---------------------------------------------------------------------------------------------------------------
hr('F. Einstein point, flux factor, robustness of the scale/window statements')
# flux factor per sphere: 1 + q^2/lambda_K with lambda_K = 2(n-1)/R^2 (form norm). Common F8 flux q:
for q2 in (0.0, 1.0, 4.0):
    b1 = 1.0; a1 = math.sqrt(2) * b1
    f5 = 1 + q2 / (8 / a1 ** 2); f3 = 1 + q2 / (4 / b1 ** 2)
    r = (12 / (f5 * a1 ** 2)) / (8 / (f3 * b1 ** 2))
    print('  common flux q^2 b^2 = %.1f at a = sqrt2 b: f5 = %.3f, f3 = %.3f, r = g4^2/gL^2 = %.4f' % (q2, f5, f3, r))
bE = 2.0 / (gL * MB); aE = math.sqrt(2) * bE        # flux-doubled S3 relation fixes b
volE = math.pi ** 5 * aE ** 5 * bE ** 3
M12E = (MB ** 2 / volE) ** 0.1; LsE = M12E * Lam_fac(12, NS12)
print('  Einstein point (flux-doubled, b from gL): 1/a = %.3e, 1/b = %.3e; M12 a = %.3f, M12 b = %.3f, Ls a = %.2f, '
      'Ls b = %.2f, U(Ls) = %.3f' % (1 / aE, 1 / bE, M12E * aE, M12E * bE, LsE * aE, LsE * bE, U(LsE, [aE, bE])))
rE_data = 0.8582; rE_pred = 0.75
print('  Einstein: data r = %.4f (ndk, 10^17.504) vs 3/4: deviation %.1f%% ; in units of U(Ls): %.2f'
      % (rE_data, 100 * (rE_data / rE_pred - 1), (rE_data / rE_pred - 1) / U(LsE, [aE, bE])))
print('  Equal radii: data 0.8513 vs 3/2: deviation %.1f%% = %.1f U' % (100 * (1 - 0.8513 / 1.5), (1 - 0.8513 / 1.5) / U(Ls, [a_c, b_c])))
# alpha^-1 units needed to close the Einstein gap and the level-1 gap at fixed gL
aL = 4 * math.pi / 0.52482 ** 2
for rp, lab in ((0.75, 'Einstein 3/4'), (1.0, 'level-1 string r = 1')):
    need = aL * (1 / 0.8582 - 1 / rp) if rp != 1.0 else aL * (1 / 0.8582 - 1)
    print('  %-22s : Delta(alpha_4^-1) needed = %.2f units (alpha_L^-1 = %.2f)' % (lab, need, aL))
for Uv in (0.035, 0.111, 1.37):
    print('  a fractional uncertainty %.3f in 1/g^2 moves log10(1/R) by +-%.3f decades' % (Uv, 0.5 * math.log10(1 + Uv)))
print('  1/b = 10^%.3f vs window edge 10^17.77: excess %.3f decades' % (math.log10(1 / b_c), math.log10(1 / b_c) - 17.77))

# ---------------------------------------------------------------------------------------------------------------
hr('G. String reading: level-k current algebra')
print('  Ginsparg: g_i^2 k_i = g_s^2 = 4 kappa^2/alpha\'  ->  1/g_i^2 = k_i alpha\' Mbar^2 / 4.')
print('  SU(2)_k WZW radius b^2 = k alpha\'  ->  1/gL^2 = Mbar^2 b^2/4 : identical to the flux-doubled KK formula (c_L f = 1/4).')
print('  => 1/b = gL Mbar/2 = %.4e GeV (kkt fitted 1/b = %.4e); M_s = sqrt(kL) * that.' % (gL * MB / 2, 1 / b_c))
def h_rep(C2, k, hv):
    return C2 / (k + hv)
C2_4, C2_10, C2_6, C2_15 = 15 / 8, 4.5, 2.5, 4.0
C2_2, C2_3 = 0.75, 2.0
print('\n  (k4, kL=kR): r = kL/k4 ; h(10,1,3) = C2(10)/(k4+4) + 2/(kR+2) (needs k4>=2, kR>=2 integrable) ; '
      'c = 15k4/(k4+4) + 2*3kL/(kL+2)')
rows = []
for k4 in range(1, 13):
    for kL in range(1, 13):
        r = kL / k4
        integ = k4 >= 2 and kL >= 2
        h10 = h_rep(C2_10, k4, 4) + h_rep(C2_3, kL, 2) if integ else float('nan')
        h16 = h_rep(C2_4, k4, 4) + h_rep(C2_2, kL, 2)
        hbid = 2 * h_rep(C2_2, kL, 2)
        c = 15 * k4 / (k4 + 4) + 2 * 3 * kL / (kL + 2)
        rows.append((abs(r - 0.855), k4, kL, r, integ, h10, h16, hbid, c))
rows.sort()
print('   k4 kL    r      (10,1,3) h   16 h    (1,2,2) h   c_gauge   massless (10,1,3)?')
for row in rows[:14]:
    _, k4, kL, r, integ, h10, h16, hbid, c = row
    print('  %3d %3d  %.4f   %8s   %.3f   %.3f      %.2f     %s' % (k4, kL, r, ('%.3f' % h10) if integ else 'n.i.',
                                                                   h16, hbid, c, 'yes' if integ and h10 <= 1 and c <= 22 else 'no'))
print('  level (1,1): r = 1, 16 and bidoublet massless, (10,1,3) NOT integrable at level 1.')
ok = [(k4, kL) for (_, k4, kL, r, integ, h10, h16, hbid, c) in rows if integ and h10 <= 1 and c <= 22]
print('  smallest levels with a massless (10,1,3) and c <= 22: %s' % sorted(ok, key=lambda t: t[0] + t[1])[:6])
rs = sorted(set(round(kL / k4, 6) for k4 in range(1, 9) for kL in range(1, 9)))
near = [x for x in rs if 0.75 <= x <= 1.0]
print('  distinct ratios kL/k4 in [0.75, 1] with levels <= 8: %d values, mean spacing %.3f' % (len(near), 0.25 / max(1, len(near) - 1)))

# ---------------------------------------------------------------------------------------------------------------
hr('H. Flux quanta in 12D Planck units (flux vacuum q_n^2 = 2(n-1)/R^2), before any charge-quantum normalisation')
Phi5 = 2 * math.sqrt(2) / a_c * vol_sphere(5, a_c)      # q5 Vol(S5_a)
Phi3 = 2 / b_c * vol_sphere(3, b_c)                     # q3 Vol(S3_b)
print('  Phi5 M12^4 = 2 sqrt2 pi^3 (M12 a)^4 = %.2f ; Phi3 M12^2 = 4 pi^2 (M12 b)^2 = %.2f' % (Phi5 * M12 ** 4, Phi3 * M12 ** 2))
print('  a ~ N5^{1/4}, b ~ N3^{1/2} in units of the (unknown) charge quanta; a^4/b^2 = (N5 Q5/N3 Q3) (4pi^2)/(2 sqrt2 pi^3)')
print('  scaling at fixed M12, b: doubling N5 raises M12 a by 2^{1/4} = %.3f but g4^2 = 6/(Mbar a)^2 ~ a^-7 drops by 2^{-7/4} = %.3f'
      % (2 ** 0.25, 2 ** -1.75))
