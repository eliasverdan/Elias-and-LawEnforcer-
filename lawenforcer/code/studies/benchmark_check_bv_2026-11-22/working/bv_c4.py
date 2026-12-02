"""Check BV, control BV-C4 (PROTOCOL_BV s.3): computation CB's control V3 on GL-HE's 191 model, at K1's couplings at
mu = x m_R (x from the command line; run 1 used x = 1):
    (mu d_mu)^2 V2 = beta1.d_c[STr M^4/(32 pi^2)] - gamma1 phi.d_phi[STr M^4/(32 pi^2)],
with V2 the full two-loop potential (no light subtraction; cb_lib V2g, full=True), m_t^2 = 0, E inside the couplings
(so their running is in the 191 betas), at the first tachyon-free point of the plane among (s, h) = (1, 0), (1, 0.1),
(1, 0.2), (1, 0.3); (mu d_mu)^2 V2 by the exact second difference in ln Q (dimensional rescaling of the fields).

EXPECTED OUTCOME (written before the first run): the relation holds to 1e-4 relative.
RUN 1 RESULT (x = 1; bv_c4_run1_output.txt, out/bv_c4_run1_at_mR.json): NOT RUN. No candidate point is tachyon-free at
 m_R (min m_S^2 -3.9e-3 to -9.3e-3): the tree D5 quartic is -3.2e-4 there (diagnostic D-T, bv_tachyon.py).
RUN 2 (deviation D1, DEVIATIONS_BV.txt): x = 2, where the D5 point is tachyon-free. EXPECTED OUTCOME (written before
 it): the relation holds to 1e-4 relative at the first candidate point, (1, 0).
RUN 2 RESULT (bv_c4_run2_output.txt, out/bv_c4.json): every candidate point tachyon-free (min m_S^2 +0.045 to +0.050);
 at (1, 0): (mu d_mu)^2 V2 = +9.4813996906e-03 = RHS (beta part +6.49e-3, gamma part +2.99e-3), rel 6.3e-12: PASS.

Usage: py -3.11 bv_c4.py <x>    Output: bv_c4_run<N>_output.txt (stdout), out/bv_c4.json.
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bv_common as Bc   # noqa: E402
import bv_flow as BF   # noqa: E402

t0 = time.time()
X = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
assert X >= 1.0, 'the engine down-run covers x >= 1'
hs = Bc.hs
pt = Bc.point(1)
r = pt['r']
tt = math.log(X * Bc.MR)
c = np.array(r['sd'].sol(tt), float)
v = np.array(r['su'].sol(tt), float)
g, fam = hs.unpack(v)
sc = Bc.at_scale(pt, X)
rdir = sc['rdir']
dcs = float(np.abs(c - sc['c']).max() / np.abs(c).max())
P = Bc.CBL.PlanePotential(Bc.cp, c, g, fam, rdir, np.zeros((2, 2), complex), 0.0, two_loop=True)
P.state = 0
print(f'plane built at x = {X} ({time.time() - t0:.0f} s); couplings vs own_matching {dcs:.1e}; plane V0 coefficients '
      + ', '.join(f'{a:+.6e}' for a in P.v4), flush=True)
chosen = None
for (s, h) in ((1.0, 0.0), (1.0, 0.1), (1.0, 0.2), (1.0, 0.3)):
    w = np.linalg.eigvalsh(P.Ms(s, h))
    print(f'  (s, h) = ({s}, {h}): min m_S^2 {w.min():+.3e} (max {w.max():.3e})', flush=True)
    if chosen is None and w.min() >= -1e-12 * abs(w).max():
        chosen = (s, h)
out = dict()
if chosen is None:
    out['verdict'] = 'NOT RUN: no tachyon-free candidate point'
    print(out['verdict'], flush=True)
else:
    s, h = chosen
    phi = s * P.n + h * P.r
    dc, dv = BF.flow(hs, c, v)
    Gam, gam = BF.gamma_vector(hs, v)
    eps = 0.05
    vals = []
    for j in (-1, 0, 1):
        Q2 = math.exp(2 * eps * j)
        vals.append(P.V2g(s / math.sqrt(Q2), h / math.sqrt(Q2), full=True) * Q2 ** 2)
        print(f'  Q2 = {Q2:.4f}: V2 {vals[-1]:+.12e}  ({time.time() - t0:.0f} s)', flush=True)
    D2 = (vals[2] - 2 * vals[1] + vals[0]) / eps ** 2
    e = 1e-3
    b1 = (BF.strM4(hs, c + e * dc, *hs.unpack(v + e * dv), phi) - BF.strM4(hs, c - e * dc, *hs.unpack(v - e * dv), phi)) / (2 * e)
    de = 1e-4
    g1 = (BF.strM4(hs, c, g, fam, phi + de * Gam * phi) - BF.strM4(hs, c, g, fam, phi - de * Gam * phi)) / (2 * de)
    rhs = (b1 - g1) / (32 * math.pi ** 2)
    rel = abs(D2 - rhs) / abs(rhs)
    out = dict(x=X, point=chosen, D2V2=D2, rhs=rhs, beta_part=b1 / (32 * math.pi ** 2), gamma_part=-g1 / (32 * math.pi ** 2),
               rel=rel, gamma1=gam, verdict='PASS' if rel <= 1e-4 else 'FAIL')
    print(f'BV-C4 at {chosen}: (mu d_mu)^2 V2 {D2:+.10e}  RHS {rhs:+.10e} (beta {b1 / (32 * math.pi ** 2):+.6e}, gamma '
          f'{-g1 / (32 * math.pi ** 2):+.6e}); rel {rel:.2e} -> {out["verdict"]}  ({time.time() - t0:.0f} s)', flush=True)
Bc.EN.restore_setting()
(HERE / 'out' / 'bv_c4.json').write_text(json.dumps(Bc.clean(out), indent=1), encoding='utf-8')
