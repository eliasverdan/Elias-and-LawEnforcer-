"""Referee W5, item 1 (self-consistent version of the sensitivity): Delta b = c T(6,2,2), T = (4, 6, 6), with c = 3.5 the
compact-parent value (11/3 - 1/6) and c = -0.5 the healthy-noncompact dimension-4 estimate. For each c, W4's N3 point
with the relation at the 4 pi f cutoff (W5's S3) is recomputed (as ref_s34.py), and M_WR^inf (lambda_N = 300) is
evaluated there with the same c, for the two extreme cases. 8-10 quartic runs."""
import sys, json, math, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_common as rc
PI = math.pi; KK = 16 * PI * PI
T = np.array([4.0, 6.0, 6.0])
def rhs(t, y):
    g = y[:3]; yt = y[3]; g2 = g * g
    dg = -rc.B1 * g ** 3 / KK + g ** 3 * (rc.B2 @ g2 - 4.0 * yt * yt) / KK ** 2
    dyt = yt * (4.5 * yt * yt - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / KK
    return np.array([*dg, dyt])
sol = solve_ivp(rhs, (rc.T0, math.log(1e16)), [*rc.G0, rc.Y3], method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True)
MU = math.exp(brentq(lambda t: sol.sol(t)[0] - sol.sol(t)[1], rc.T0, math.log(5e15), xtol=1e-13))
def s3_of(c, nda=False):
    ba = rc.B1 + c * T
    def mis(x):
        Mb = math.exp(x); g4, gL, gR = sol.sol(x)[:3]; g = math.sqrt(0.5 * (g4 ** 2 + gL ** 2)); f = math.sqrt(2) * Mb / g
        Lam = 4 * PI * f / (math.sqrt(24) if nda else 1.0); L = math.log(Lam / Mb)
        return (4 * PI / g4 ** 2 + ba[0] / (2 * PI) * L) - (4 * PI / gL ** 2 + ba[1] / (2 * PI) * L), Lam
    lo, hi = rc.T0, math.log(MU)
    if mis(lo)[0] * mis(hi)[0] > 0:
        return None
    x = brentq(lambda x: mis(x)[0], lo, hi, xtol=1e-12)
    return math.exp(x), mis(x)[1]
OUT = {}
for c in (3.5, 3.25, 3.0, 2.75, 2.5, 2.0, 1.5, 1.0, 0.63, 0.0, -0.5):   # run 2 adds 3.25, 2.75 and M_WR at 3.0
    p = s3_of(c)
    if p is None:
        print(f'c = {c:+.2f}: Delta b = {np.round(c * T, 3).tolist()}; no 4 pi f point with M_b in [m_R, M_U]'); OUT[c] = None; continue
    Mb, Lam = p; row = dict(M_b=Mb, Lambda=Lam)
    if c in (3.5, 3.25, 3.0, 2.75, 2.5):
        for case in ((1e-5, 'H'), (0.5681, 'D')):
            up = rc.UpRun(rc.f0_of(*case), Mb=Mb, db=c * T)
            r = rc.flow(up, Lam, 300.0)
            row[f'{case[0]:g}|{case[1]}'] = None if not r['crossing'] else r['MWR']['mu*'] / rc.MR
    OUT[c] = row
    extra = ''.join(f'; {k}: ' + ('no crossing' if v is None else f'{v:.4f} m_R' + ('*' if 0.6 <= v <= 1.7 else ''))
                    for k, v in row.items() if '|' in k)
    print(f'c = {c:+.2f}: Delta b = {np.round(c * T, 3).tolist()}; S3(c) = (M_b {Mb:.4e}, Lambda {Lam:.4e}){extra}')
json.dump({str(k): v for k, v in OUT.items()}, open(HERE / 'ref_s3c_output.json', 'w'), indent=1)
print('done')
