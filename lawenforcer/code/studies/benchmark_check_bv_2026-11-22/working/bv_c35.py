"""Check BV, controls BV-C3 and BV-C5 (PROTOCOL_BV s.3), at K1, x = 1.
 - BV-C3: the heavy-only V1 of computation CB's PlanePotential (on GL-HE's 191 model, E inside the couplings) equals GL-JN's
   referee OwnW 'proj' at the same doublet shift (-lam_h v^2, v the engine's GW vev), at (a, b) = (1, 0) and (1, 0.03)
   (field v (a n + b r)). The plane potential works in units of mu, OwnW in GeV: V1_plane x mu^4 against OwnW's sum.
 - BV-C5: at K1's one-loop vacuum (bv_lib.one_loop: the direct method), V2g = V2 (per state) in the matching mode, at
   h = 0 and h = 0.02 s0.

EXPECTED OUTCOME (written before the first run): BV-C3 to 1e-10 relative; BV-C5 to 1e-10 relative.

Usage: py -3.11 bv_c35.py    Output: bv_c35_run<N>_output.txt (stdout), out/bv_c35.json.
"""
import json
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bv_common as Bc   # noqa: E402
import bv_lib as BL   # noqa: E402

t0 = time.time()
pt = Bc.point(1)
sc = Bc.at_scale(pt, 1.0)
mu = sc['mu']; v = pt['r']['gw']['v']
P = Bc.CBL.PlanePotential(Bc.cp, sc['c'], sc['g'], sc['fam'], sc['rdir'], np.zeros((2, 2), complex), 0.0, two_loop=True)
P.state = 0
print(f'plane potential built ({time.time() - t0:.0f} s); mu {mu:.6e}, v {v:.6e}, v/mu {v / mu:.6f}, lam_h {sc["lam_h"]:.8f}',
      flush=True)
W = Bc.RF.OwnW(Bc.R, sc['c'], sc['g'], sc['fam'], v, sc['rdir'], sc['lam_h'], mu)
sv = v / mu
P.mt2 = -sc['lam_h'] * sv * sv
BL.set_vacuum(P, sv)
res = dict(c3=[])
worst3 = 0.0
for b in (0.0, 0.03):
    mine = P.V1(sv, b * sv) * mu ** 4
    ref = float(W.parts(1.0, b, 'proj').sum())
    rel = abs(mine - ref) / abs(ref)
    worst3 = max(worst3, rel)
    res['c3'].append(dict(b=b, plane=mine, ownW=ref, rel=rel))
    print(f'BV-C3 (a, b) = (1, {b}): plane V1 x mu^4 {mine:+.12e}  OwnW {ref:+.12e}  rel {rel:.2e}', flush=True)
res['c3_worst'] = worst3; res['c3_verdict'] = 'PASS' if worst3 <= 1e-10 else 'FAIL'
one = BL.one_loop(P, Bc.v_ext_over_mu(sc), mu, sc['dl_mf'], Bc.RF.mh_of)
s1 = one['s0']
print(f'one-loop vacuum s0 {s1:.8f} (v/mu {sv:.6f}); direct one-loop lambda {one["lam"]:+.6f}, M_h {one["Mh"]}  '
      f'({time.time() - t0:.0f} s)', flush=True)
res['c5'] = []
worst5 = 0.0
for h in (0.0, 0.02 * s1):
    t1 = time.time(); a = P.V2(s1, h); ta = time.time() - t1
    t1 = time.time(); b_ = P.V2g(s1, h); tb = time.time() - t1
    rel = abs(a - b_) / abs(a)
    worst5 = max(worst5, rel)
    res['c5'].append(dict(h=h, V2=a, V2g=b_, rel=rel, sec_V2=ta, sec_V2g=tb))
    print(f'BV-C5 h = {h:.5f}: V2 {a:+.12e} ({ta:.1f} s)  V2g {b_:+.12e} ({tb:.1f} s)  rel {rel:.2e}', flush=True)
res['c5_worst'] = worst5; res['c5_verdict'] = 'PASS' if worst5 <= 1e-10 else 'FAIL'
res['one_loop_x1'] = one
print(f'BV-C3 {res["c3_verdict"]} ({worst3:.1e}); BV-C5 {res["c5_verdict"]} ({worst5:.1e})  ({time.time() - t0:.0f} s)', flush=True)
Bc.EN.restore_setting()
(HERE / 'out' / 'bv_c35.json').write_text(json.dumps(Bc.clean(res), indent=1), encoding='utf-8')
