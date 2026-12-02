"""Referee W5, item 1 (consequence for the inputs S3, S4): W4's N3 construction (relation kappa_6 = kappa_4 imposed at
the sigma-model cutoff, one loop above M_b, two-loop PS running below, f = sqrt2 M_b/g, Lambda = 4 pi f or
4 pi f/sqrt24) redone with own code, for three boost threshold coefficients: the compact-parent value (14, 21, 21)
(must reproduce S3 = 5.0417e14 and S4 = 6.4512e14), zero, and the healthy-noncompact dimension-4 estimate (-2,-3,-3).
No quartic runs. Below M_b: own two-loop B (ref_common), y_t with W4's simplified beta (as w4_scales.py)."""
import sys, json, math, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
from fractions import Fraction as Fr
PI = math.pi; KK = 16 * PI * PI
MR, G0, YT = 4.518000e13, np.array([0.568090, 0.540755, 0.540755]), 0.458480
# own coefficients (same formulas as ref_common, recomputed here to keep this script free of the W1 engine)
b = np.array([14 / 3, -11 / 3, -11 / 3])
B = np.array([[1759 / 6, 153 / 2, 153 / 2], [765 / 2, 584 / 3, 3.0], [765 / 2, 3.0, 584 / 3]])
def rhs(t, y):
    g = y[:3]; yt = y[3]; g2 = g * g
    dg = -b * g ** 3 / KK + g ** 3 * (B @ g2 - 4.0 * yt * yt) / KK ** 2
    dyt = yt * (4.5 * yt * yt - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / KK
    return np.array([*dg, dyt])
sol = solve_ivp(rhs, (math.log(MR), math.log(1e16)), [*G0, YT], method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True)
def at(mu): return sol.sol(math.log(mu))[:3]
MU = math.exp(brentq(lambda t: sol.sol(t)[0] - sol.sol(t)[1], math.log(MR), math.log(5e15), xtol=1e-13))
print(f'control: two-loop M_U (g4 = gL) = {MU:.5e} GeV (W3/W4: 8.6312e14)')
# b_above for the W1 scalars: b + Delta b (PS one-loop b already contains gauge, fermions and W1 scalars)
OUT = {'M_U': MU}
for name, db in (('compact (14,21,21)', (14.0, 21.0)), ('zero', (0.0, 0.0)), ('noncompact dim-4 (-2,-3,-3)', (-2.0, -3.0))):
    ba = (b[0] + db[0], b[1] + db[1])
    for nda in (False, True):
        def mis(x):
            Mb = math.exp(x); g4, gL, gR = at(Mb); g = math.sqrt(0.5 * (g4 ** 2 + gL ** 2)); f = math.sqrt(2) * Mb / g
            Lam = 4 * PI * f / (math.sqrt(24) if nda else 1.0); L = math.log(Lam / Mb)
            return (4 * PI / g4 ** 2 + ba[0] / (2 * PI) * L) - (4 * PI / gL ** 2 + ba[1] / (2 * PI) * L), Lam
        lo, hi = math.log(MR), math.log(MU)
        tag = f'{name}, {"4 pi f/sqrt24" if nda else "4 pi f"}'
        if mis(lo)[0] * mis(hi)[0] > 0:
            print(f'{tag:46s}: b_above = ({ba[0]:.3f}, {ba[1]:.3f}); no self-consistent M_b in [m_R, M_U] '
                  f'(mismatch at m_R {mis(lo)[0]:+.3f}, at M_U {mis(hi)[0]:+.3f})')
            OUT[tag] = None; continue
        x = brentq(lambda x: mis(x)[0], lo, hi, xtol=1e-12); Mb = math.exp(x); Lam = mis(x)[1]
        print(f'{tag:46s}: b_above = ({ba[0]:.3f}, {ba[1]:.3f}); M_b = {Mb:.5e} GeV, Lambda = {Lam:.4e} GeV')
        OUT[tag] = dict(M_b=Mb, Lambda=Lam)
json.dump(OUT, open(HERE / 'ref_s34_output.json', 'w'), indent=1)
print('done')
