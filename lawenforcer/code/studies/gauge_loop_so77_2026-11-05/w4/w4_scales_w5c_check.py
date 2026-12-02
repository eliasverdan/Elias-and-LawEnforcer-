"""Quick check (not frozen) of W4 N3 with the class-N boost step that another session's W5C computed (c = -5/2 per
unit T_real, step (-10, -15) for (SU(4), SU(2)_L); working/W5C_PROTOCOL.txt). Matching at 4 pi f and at the large-N
cutoff 4 pi f/sqrt24. Run 1 (w4_scales_w5c_check_run1_output.txt) was executed from an identical inline copy."""
import math
import numpy as np
from fractions import Fraction as F
from scipy.optimize import brentq
src = open('w4_scales.py', encoding='utf-8').read().split("out = {}")[0]
exec(src)                                                    # the two-loop PS running of w4_scales.py, verbatim
PI = math.pi
adj = (F(44, 3), F(22, 3)); ferm = F(-4); scal = (F(-6), F(-7))
def mism(lnMb, step, nda):
    Mb = math.exp(lnMb); g4, gL, gR = at(Mb, 2)
    g = math.sqrt(0.5 * (g4**2 + gL**2)); f = math.sqrt(2) * Mb / g
    Lam = 4 * PI * f / (math.sqrt(24) if nda else 1.0); L = math.log(Lam / Mb)
    b4 = adj[0] + step[0] + ferm + scal[0]; bL = adj[1] + step[1] + ferm + scal[1]
    return (4*PI/g4**2 + float(b4)/(2*PI)*L) - (4*PI/gL**2 + float(bL)/(2*PI)*L)
for name, step in (('compact (14, 21)', (F(14), F(21))), ('dim-4 healed (-2, -3)', (F(-2), F(-3))), ('W5C class N (-10, -15)', (F(-10), F(-15)))):
    for nda in (False, True):
        grid = np.linspace(math.log(MR * 1.0001), math.log(5e17), 600); v = [mism(x, step, nda) for x in grid]
        roots = [math.exp(brentq(lambda x: mism(x, step, nda), a, b, xtol=1e-12)) for a, b, va, vb in zip(grid[:-1], grid[1:], v[:-1], v[1:]) if va * vb < 0]
        print(f'{name:24s} cutoff {"4pi f/sqrt24" if nda else "4pi f      "}: min |mismatch| on grid {min(abs(x) for x in v):.3f}; roots {[f"{r:.3e}" for r in roots] or "none"}')
