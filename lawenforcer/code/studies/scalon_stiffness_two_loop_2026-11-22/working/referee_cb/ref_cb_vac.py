"""Referee check R2 (CB): is 'no two-loop D5 vacuum at 4 mu_m' robust?

At point k and 4 mu_m (cb_run's setup, read-only use of cb_run / cb_lib):
 (a) V(s, 0) = V0 + V1 + V2 (matching mode, cb_run's one-loop m_t^2) on a wider grid, s/s1 in [0.5, 2.5], with
     F = V / s^4 and the most negative heavy scalar m^2 (clipped in V2).
 (b) The scan in cb_run uses the one-loop m_t^2 for every s. A two-loop vacuum at s0 != s1 would come with a retuned
     m_t^2. At 2 mu_m the retuned value followed m_t2_1 (s0/s1)^2 closely (point 0: -0.1261 x 0.7757^2 = -0.0759 against
     -0.0793). So here, for each candidate s0 = f s1, m_t^2 = kappa m_t2_1 f^2 with kappa in (0.7, 1.0, 1.3), and the sign
     of dV/ds at s0 (central difference, +-0.3 %). A vacuum needs dV/ds = 0 somewhere.
 (c) Sensitivity to deviation D3 at h = 0: V2 in full mode (tree masses for every state, light-heavy mixing kept, no
     light subtraction) against the matching mode, and both s-slopes, at f = 0.8, 1.0, 1.2.
Usage: py -3.11 ref_cb_vac.py <k>    (stdout only)

EXPECTED OUTCOME (written before the first run): (a) V rises monotonically over [0.5, 2.5] s1; (b) dV/ds > 0 at every
candidate and kappa where no heavy scalar is tachyonic; (c) full and matching V2 slopes agree to ~20 %, so D3 does not
create the no-vacuum result.
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import cb_run as RUN   # noqa: E402  (asserts PROTOCOL_CB's prefix; builds the engine)

L = RUN.L
t0 = time.time()
k = int(sys.argv[1]); fac = 4.0
sol = RUN.pick(k); rec = sol['rec']; st, lN = RUN.setting_of(sol)
rr = RUN.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
mu, c, g, fam, r, E, v_ext, dl_mf = RUN.scale_setup(rr, rec, st, fac)
P = L.PlanePotential(RUN.cp, c, g, fam, r, E, 0.0, two_loop=True)
P.state = 0
one = RUN.one_loop(P, v_ext / mu, mu, dl_mf)
s1 = one['s0']; mt2_1 = P.mt2
print(f'R2 point {k}, mu = 4 mend: s1 {s1:.8f}, m_t2_1 {mt2_1:+.6e}, B1 {one["B_eff"]:.6f}, a0 = v4[0] {P.v4[0]:+.6f}'
      f' (Goldstone tree m^2/s^2 = 4 a0 = {4 * P.v4[0]:.4f}; scalon 12 a0 = {12 * P.v4[0]:.4f})  ({time.time() - t0:.0f} s)',
      flush=True)


def Vparts(s, mt2, full=False):
    P.mt2 = mt2
    v0 = P.V0(s, 0.0); v1 = P.V1(s, 0.0)
    v2, parts = P.V2g(s, 0.0, parts=True, full=full)
    return v0, v1, v2, parts['tachyon_min_m2']


print('(a) profile at m_t2_1 (matching mode):', flush=True)
prev = None
for f in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4, 1.7, 2.0, 2.5):
    s = f * s1
    v0, v1, v2, tach = Vparts(s, mt2_1)
    V = v0 + v1 + v2
    mono = '' if prev is None else ('  rising' if V > prev else '  FALLING')
    prev = V
    print(f'   s/s1 {f:.2f}: V0 {v0:+.6e}  V1 {v1:+.6e}  V2 {v2:+.6e}  V {V:+.6e}  F = V/s^4 {V / s ** 4:+.6e}'
          f'  min heavy m^2 {tach:+.2e}{mono}  ({time.time() - t0:.0f} s)', flush=True)

print('(b) dV/ds at s0 = f s1 with m_t^2 = kappa m_t2_1 f^2:', flush=True)
for f in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3):
    s = f * s1
    row = []
    for kap in (0.7, 1.0, 1.3):
        mt2 = kap * mt2_1 * f * f
        ds = 3e-3 * s
        vp = sum(Vparts(s + ds, mt2)[:3]); vm = sum(Vparts(s - ds, mt2)[:3])
        P.mt2 = mt2
        wh = np.linalg.eigvalsh(P.Qs.T @ P.Ms(s, 0.0) @ P.Qs)
        row.append((kap, (vp - vm) / (2 * ds), float(wh.min())))
    print(f'   f {f:.2f}: ' + '   '.join(f'kappa {kap:.1f}: dV/ds {d:+.4e} (min heavy m^2 {t_:+.2e})' for kap, d, t_ in row)
          + f'  ({time.time() - t0:.0f} s)', flush=True)

print('(c) D3 sensitivity at h = 0, m_t2_1: V2 full mode vs matching mode', flush=True)
for f in (0.8, 1.0, 1.2):
    s = f * s1
    ds = 3e-3 * s
    out = {}
    for full in (False, True):
        vp = Vparts(s + ds, mt2_1, full)[2]; vm = Vparts(s - ds, mt2_1, full)[2]
        v0, v1, v2, tach = Vparts(s, mt2_1, full)
        out[full] = (v2, (vp - vm) / (2 * ds), tach)
    P.mt2 = mt2_1
    d01 = ((P.V0(s + ds, 0) + P.V1(s + ds, 0)) - (P.V0(s - ds, 0) + P.V1(s - ds, 0))) / (2 * ds)
    print(f'   s/s1 {f:.2f}: V2 match {out[False][0]:+.6e} (dV2/ds {out[False][1]:+.4e})  V2 full {out[True][0]:+.6e}'
          f' (dV2/ds {out[True][1]:+.4e}; tree tachyon {out[True][2]:+.2e});  d(V0+V1)/ds {d01:+.4e};'
          f'  dV/ds match {d01 + out[False][1]:+.4e}  full {d01 + out[True][1]:+.4e}  ({time.time() - t0:.0f} s)', flush=True)
print(f'done ({time.time() - t0:.0f} s)', flush=True)
