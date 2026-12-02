"""Post-hoc check of W4 N3 after Workstream 5's referee (working/referee_w5.txt): the majorant-healed boosts of class N
do not run like compact SO(10) X bosons. The PS-boost-boost vertex flips sign, the spin coupling cancels, and the
dimension-4 boost step is (-2, -3, -3) for (SU(4), SU(2)_L, SU(2)_R) instead of (14, 21, 21); a sigma-model operator
of the same order is not computed (W5 referee: "the net is uncomputed").
This script repeats W4 N3 (w4_scales.py) with that dimension-4 step, and also scans an additive step c x (4, 6, 6)/2
to show where a self-consistent M_b exists. Not part of any frozen protocol: a correction check."""
import sys, math, json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
PI = math.pi; KK = 16 * PI * PI
# below M_b: the same two-loop PS running as w4_scales.py (coefficients copied from its run: b = (14/3, -11/3, -11/3))
from fractions import Fraction as F
exec(open('w4_scales.py', encoding='utf-8').read().split("out = {}")[0])      # reuse its RG functions verbatim
MU2, gU = MU(2)
print(f'control: two-loop M_U = {MU2:.4e} GeV (W3/W4 8.6312e14)')
adj = {'4': F(44, 3), 'L': F(22, 3)}; ferm = F(-4); scal = {'4': F(-6), 'L': F(-7)}
def b_above(step4, stepL):
    return (adj['4'] + step4 + ferm + scal['4'], adj['L'] + stepL + ferm + scal['L'])
cases = {'W4 as run (compact SO(10) step 14, 21)': b_above(F(14), F(21)),
         'healed, dimension-4 step (-2, -3)': b_above(F(-2), F(-3))}
def mismatch(lnMb, ba):
    Mb = math.exp(lnMb); g4, gL, gR = at(Mb, 2)
    g = math.sqrt(0.5 * (g4 ** 2 + gL ** 2)); f = math.sqrt(2) * Mb / g; Lam = 4 * PI * f; L = math.log(Lam / Mb)
    return (4 * PI / g4 ** 2 + float(ba[0]) / (2 * PI) * L) - (4 * PI / gL ** 2 + float(ba[1]) / (2 * PI) * L)
out = {}
for name, ba in cases.items():
    grid = np.linspace(math.log(MR * 1.0001), math.log(5e17), 400)
    vals = [mismatch(x, ba) for x in grid]
    roots = []
    for x0, x1, v0, v1 in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
        if v0 * v1 < 0: roots.append(math.exp(brentq(lambda x: mismatch(x, ba), x0, x1, xtol=1e-12)))
    print(f'{name:42s}: b_above (4, L) = ({float(ba[0]):+.3f}, {float(ba[1]):+.3f}); mismatch at M_b = m_R: {vals[0]:+.3f}, '
          f'at M_U: {mismatch(math.log(MU2), ba):+.3f}; self-consistent M_b in [m_R, 5e17]: {[f"{r:.3e}" for r in roots] or "none"}')
    out[name] = {'b_above': [float(ba[0]), float(ba[1])], 'roots': roots}
# where would a solution appear? additive step c x (T_4, T_L)/2 = c x (2, 3) on top of the dimension-4 value
print('scan of an extra (uncomputed) sigma-model contribution c x (2, 3) added to the healed step:')
for c in (-1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0):
    ba = b_above(F(-2) + F(c).limit_denominator() * 2, F(-3) + F(c).limit_denominator() * 3)
    grid = np.linspace(math.log(MR * 1.0001), math.log(5e17), 300); vals = [mismatch(x, ba) for x in grid]
    roots = [math.exp(brentq(lambda x: mismatch(x, ba), x0, x1, xtol=1e-12)) for x0, x1, v0, v1 in
             zip(grid[:-1], grid[1:], vals[:-1], vals[1:]) if v0 * v1 < 0]
    print(f'   c = {c:+.1f}: b_above = ({float(ba[0]):+.3f}, {float(ba[1]):+.3f}); M_b roots: {[f"{r:.3e}" for r in roots] or "none"}')
    out[f'c={c}'] = roots
json.dump(out, open('w4_scales_healed_check_output.json', 'w'), indent=1, default=float)
