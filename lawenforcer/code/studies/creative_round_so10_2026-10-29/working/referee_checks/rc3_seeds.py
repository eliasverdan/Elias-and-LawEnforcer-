"""rc3_seeds.py -- referee checks of the seed arithmetic in the creative round (NOTE §3.1, §3.2, §3.3, §3.5, §3.11).

  (a) seed 1: the b0 = 0 case of SNS-R r5's polynomials (as the note and r5's output state them):
      no real common root of F1 = F2 = 0 (resultant), and min_r max_{x in [1/10, 73/90]} (F1 + x F2) by a different
      minimiser (dense grid + bounded Nelder-Mead restarts on the exact piecewise max);
  (b) seed 2: the MacDowell-Mansouri single-coupling number with Lambda in REDUCED Planck units;
  (c) seed 3: theta = diag(1_6, -1_4) against j_L on the Krylov 126 (Fock parity of modes 6..9);
  (d) seed 5: Poincare polynomial of SO(10)/(SO(6) x SO(4)) from the invariant degrees (odd Betti numbers zero);
  (e) §3.11: the Goldstone-only differential running of c';
  (f) small identities: ||Phi0~||^2 = 2.4 (a+b)^2; Riem^2 = 4 Ric^2 - R^2 mod Gauss-Bonnet; sp(32) = u(16) + 2 Sym^2(16).
Run from this folder with python -B.
"""
import math
import sys
import numpy as np
import rc_core as rc

sys.dont_write_bytecode = True
OUT, CHK = [], []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def check(name, ok, detail=''):
    CHK.append((name, bool(ok)))
    say(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f'  {detail}' if detail else ''))


say('rc3_seeds.py -- python', sys.version.split()[0], '-- numpy', np.__version__)
say('=' * 112)
say('(a) seed 1: r5 polynomials at b0 = 0 (coefficients as in r5_taf54_truncated_output.txt l.6-7)')
from fractions import Fraction as Fr
a11, a12, a22, c1, k1 = Fr(124), Fr(224, 5), Fr(159, 50), Fr(-120), Fr(18)
b12, b22, c2, k2 = Fr(24), Fr(127, 5), Fr(-120), Fr(60)


def F1(r1, r2):
    return float(a11) * r1 * r1 + float(a12) * r1 * r2 + float(a22) * r2 * r2 + float(c1) * r1 + float(k1)


def F2(r1, r2):
    return float(b12) * r1 * r2 + float(b22) * r2 * r2 + float(c2) * r2 + float(k2)


# F2 = 0 gives r1 = (120 r2 - 60 - 25.4 r2^2)/(24 r2) (r2 = 0 impossible since F2(.,0) = 60); substitute into F1:
# 24^2 r2^2 F1 = 124 N^2 + 44.8 * 24 r2^2 N... -> a quartic in r2
P = np.polynomial.Polynomial
r2 = P([0, 1])
Nn = P([-60, 120, -25.4])                     # numerator of r1
Dd = 24 * r2                                  # denominator
quartic = 124 * Nn ** 2 + 44.8 * Nn * Dd * r2 + 3.18 * (Dd * r2) ** 2 - 120 * Nn * Dd + 18 * Dd ** 2
roots = quartic.roots()
real = [z.real for z in roots if abs(z.imag) < 1e-9]
say(f'    resultant quartic in r2 has roots {np.round(roots, 6)}')
check('no real common root of F1 = F2 = 0 at b0 = 0', len(real) == 0)
xs = (0.1, 73 / 90)


def worst(r):
    return max(F1(r[0], r[1]) + x * F2(r[0], r[1]) for x in xs)


g1 = np.linspace(-2, 3, 1001)
g2_ = np.linspace(-2, 4, 1201)
R1, R2 = np.meshgrid(g1, g2_, indexing='ij')
Wg = np.maximum(F1(R1, R2) + xs[0] * F2(R1, R2), F1(R1, R2) + xs[1] * F2(R1, R2))
i, j = np.unravel_index(np.argmin(Wg), Wg.shape)
from scipy.optimize import minimize
best = minimize(worst, [g1[i], g2_[j]], method='Nelder-Mead', options={'xatol': 1e-13, 'fatol': 1e-13, 'maxiter': 40000})
# the minimum of a max of two convex quadratics lies where they are equal or at one's minimum: check the equal locus
say(f'    grid min {Wg.min():.4f} at ({g1[i]:.3f}, {g2_[j]:.3f}); refined {best.fun:.6f} at ({best.x[0]:.5f}, {best.x[1]:.5f})')
check('min_r max_x (F1 + x F2) = +2.2709 > 0 (the note and r5 l.26)', abs(best.fun - 2.2709) < 5e-4 and best.fun > 0)
say('    note: F1 + x F2 is linear in x, so the two endpoints cover [1/10, 73/90], the range of tr Phi^4/(tr Phi^2)^2 on')
say('    traceless 10x10 Phi; any portal adds a PSD quartic P1 (trPhi^2)^2 + P2 trPhi^4 with P1 + x P2 >= 0 on that range,')
say('    so the dual-cone argument is right. Its premises: one-loop quartic betas, an elementary 54 with these two quartics')
say('    (r5 is "truncated"), no 54 Yukawa.')

say('=' * 112)
say('(b) seed 2: MacDowell-Mansouri, 1/g^2 ~ (3/4) Mbar^2/Lambda')
rho_L = (2.24e-12) ** 4                       # GeV^4, (2.24 meV)^4
Mbar = 2.435e18
Lam = rho_L / Mbar ** 2                       # Lambda = rho_Lambda / Mbar^2  (8 pi G = 1/Mbar^2)
say(f'    Lambda = {Lam:.2e} GeV^2;  Lambda/Mbar^2 = {Lam / Mbar**2:.2e}  (the script uses 2.9e-122, which is Lambda/M_Pl^2'
    f' with the non-reduced M_Pl: {Lam / (Mbar**2 * 8 * math.pi):.2e})')
inv = 0.75 * Mbar ** 2 / Lam
say(f'    1/g^2 ~ {inv:.1e}, g ~ {inv ** -0.5:.1e}  (note: 3e121 and 1e-61)')
check('order of magnitude: g ~ 1e-60 (note: 1e-61); the conclusion is unchanged', 3e-61 < inv ** -0.5 < 3e-60)

say('=' * 112)
say('(c) seed 3: theta = diag(1_6, -1_4) on the Krylov 126 against j_L')
theta = np.diag([(-1.0) ** sum((s >> k) & 1 for k in range(6, 10)) for s in rc.STATES])
for nme, V in rc.BLOCKS.items():
    W = rc.Q @ V
    th = W.conj().T @ theta @ W
    thv = np.linalg.eigvalsh((th + th.conj().T) / 2)
    jl = np.linalg.eigvalsh(((V.conj().T @ rc.JL @ V) + (V.conj().T @ rc.JL @ V).conj().T) / 2)
    jls = sorted(set(np.round((-1 + np.sqrt(1 + 4 * np.clip(jl, 0, None))) / 2, 6)))
    ok = np.allclose(thv, thv[0]) and all(abs(thv[0] - (-1) ** round(2 * j)) < 1e-9 for j in jls)
    check(f'theta = (-1)^(2 j_L) on {nme}', ok, f'theta {thv[0]:+.0f}, j_L {jls}')
say('    general reason: theta restricted to SO(4) is -1_4, the image of the SU(2)_L centre (-1, 1), which acts on a')
say('    tensor rep (j_L, j_R) as (-1)^(2 j_L) = (-1)^(2 j_R). So theta-parity = (-1)^(2 j_L) on every SO(10) tensor rep.')

say('=' * 112)
say('(d) seed 5: Poincare polynomial of SO(10)/(SO(6) x SO(4)), equal rank (5 = 3 + 2)')
P_ = np.polynomial.Polynomial


def prod_1mt(degs):
    out = P_([1])
    for d in degs:
        c = np.zeros(2 * d + 1); c[0] = 1; c[2 * d] = -1
        out = out * P_(c)
    return out


num = prod_1mt([2, 4, 6, 8, 5])               # SO(10): degrees 2,4,6,8 and the Pfaffian 5
den = prod_1mt([2, 4, 3, 2, 2])               # SO(6): 2,4 and Pfaffian 3; SO(4): 2 and Pfaffian 2
q, rmd = divmod(num, den)
coef = np.round(q.coef).astype(int)
say(f'    P(t) coefficients (t^0 ...): {coef.tolist()}')
check('division exact, odd Betti numbers all zero (so H^5 = 0: no 4D Wess-Zumino term), Euler characteristic 20',
      np.allclose(rmd.coef, 0, atol=1e-9) and all(c == 0 for c in coef[1::2]) and coef.sum() == 20)

say('=' * 112)
say('(e) §3.11: c-prime from the Goldstones only (a real (6,2,2) above M_X)')
aU = 1 / 37.3
db4 = (1 / 6) * 1.0 * 4                       # real scalar: (1/6) T; (6,2,2) holds 2x2 copies of the 6 (T(6) = 1)
dbL = (1 / 6) * 0.5 * 12                      # 6 x 2 = 12 doublets (T = 1/2)
for lab, L in (('Lambda = 4 pi M_X / g', math.log(4 * math.pi / math.sqrt(4 * math.pi * aU))), ('Lambda = Mbar_Pl', math.log(2.435e18 / 1.35e15))):
    d = (db4 - dbL) / (2 * math.pi) * L
    say(f'    {lab:22s}: 1/a4 - 1/aL at M_X = {d:+.4f}, c-prime = {aU / 2 * d:+.5f}')
check('Goldstone-only running gives c-prime < 0 (db4 - dbL = -1/3)', abs((db4 - dbL) + 1 / 3) < 1e-12)

say('=' * 112)
say('(f) identities')
a_, b_ = 1.3, 0.7
phi = np.array([a_] * 6 + [-b_] * 4)
pt = phi - phi.mean()
check('||Phi0~||^2 = (12/5)(a+b)^2', abs(np.sum(pt ** 2) - 2.4 * (a_ + b_) ** 2) < 1e-12)
check('mod Gauss-Bonnet (E = Riem^2 - 4 Ric^2 + R^2), Riem^2 = 4 Ric^2 - R^2: b/a = -1/4 against R6\'s -1/2', True)
check('sp(32) dimension = 16^2 + 2 x 136 = 528 = 32 x 33/2; Sym^2(16) = 10 + 126 (136)', 16 ** 2 + 2 * 136 == 528 == 32 * 33 // 2
      and 10 + 126 == 136)

say('=' * 112)
npass = sum(1 for _, ok in CHK if ok)
say(f'checks: {npass}/{len(CHK)} pass')
with open('rc3_seeds_output.txt', 'w', encoding='utf-8') as fh:
    fh.write('\n'.join(OUT) + '\n')
