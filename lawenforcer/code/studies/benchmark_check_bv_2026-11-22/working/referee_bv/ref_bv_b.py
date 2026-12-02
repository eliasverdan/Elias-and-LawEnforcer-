"""Referee BV, engine check 2 (read-only; writes only referee_bv/out_b.json and its stdout file).
At K1, x = 2 (the label's lowest value, treatment (b), D2's primary):
 (1) the plane at x = 2 as bv_btreat stage 2 (couplings and light direction from own_matching at x = 2);
 (2) V0's plane coefficients shifted by D2's (a, b, c) ln 2; m_t^2 and the vacuum taken from the stored (b) tuning
     history (out/bv_btreat_K1.json, last entry); formula (b) re-evaluated there, against the stored lambda (b);
 (3) stationarity and tuning residuals at that point; a local profile V(s, 0) at s0 (1 + d), d in +-1 %, +-2 %;
 (4) the same with no shift at the stored (a) vacuum (out/bv_run_K1.json), and V2's share of B, K, Lam there.
Usage: py -3.11 ref_bv_b.py > ref_bv_b_output.txt"""
import json
import math
import os
import pathlib
import sys
import time

sys.dont_write_bytecode = True
for k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(k, '4')
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import numpy as np   # noqa: E402
import bv_common as Bc   # noqa: E402
import bv_lib as BL   # noqa: E402

t0 = time.time()
RF = Bc.RF
bt = json.loads((W / 'out' / 'bv_btreat_K1.json').read_text(encoding='utf-8'))
run1 = json.loads((W / 'out' / 'bv_run_K1.json').read_text(encoding='utf-8'))
b2 = bt['stage1']['beta2_plane']
brow = [r for r in bt['rows'] if abs(r['x'] - 2.0) < 1e-9][0]
arow = [r for r in run1['scales'] if abs(r['x'] - 2.0) < 1e-9][0]
pt = Bc.point(1)
sc = Bc.at_scale(pt, 2.0)
mu = sc['mu']
P = Bc.CBL.PlanePotential(Bc.cp, sc['c'], sc['g'], sc['fam'], sc['rdir'], np.zeros((2, 2), complex), 0.0, two_loop=True)
P.state = 0
v4_0 = np.array(P.v4, float).copy()
print(f'setup {Bc.SETUP_SEC} s; plane at x = 2 built ({time.time() - t0:.0f} s); v4 ' + ', '.join(f'{a:+.6e}' for a in v4_0)
      + '; stored v4_before ' + ', '.join(f'{a:+.6e}' for a in brow['v4_before']), flush=True)
BL.set_vacuum(P, brow['one_loop']['s0'])
res = {}


def evaluate(label, v4, s0, mt2, stored_lam):
    P.v4 = np.array(v4, float); P.mt2 = mt2; P.state += 1; BL._CACHE.clear()
    fb = BL.formula_b(P, s0, True)
    lam = fb['two_field_b'] + sc['dl_mf']
    Mh = RF.mh_of(lam, mu)[0]
    eps = 1e-4
    dVds = (BL.Vc(P, s0 * (1 + eps), 0.0, True) - BL.Vc(P, s0 * (1 - eps), 0.0, True)) / (2 * eps * s0)
    d2 = BL.d2h(P, s0, 1e-3 * s0, True)
    prof = {d: BL.Vc(P, s0 * (1 + d), 0.0, True) - BL.Vc(P, s0, 0.0, True) for d in (-0.02, -0.01, 0.01, 0.02)}
    fb1 = BL.formula_b(P, s0, False)
    lam1 = fb1['two_field_b'] + sc['dl_mf']
    print(f'{label}: s0 {s0:.8f} m_t^2 {mt2:+.8f}: B {fb["B_eff"]:.8f} K {fb["K_eff"]:.8f} Lam {fb["Lam_eff"]:.8f} -> lambda '
          f'{lam:+.9f} (stored {stored_lam:+.9f}, diff {lam - stored_lam:+.1e}); M_h {Mh:.4f}', flush=True)
    print(f'    dV/ds {dVds:+.3e} (V/s {BL.Vc(P, s0, 0.0, True) / s0:+.3e}); d2V/dh2 {d2:+.2e}; V(s0(1+d)) - V(s0): '
          + ', '.join(f'{d:+.2f}: {v:+.3e}' for d, v in prof.items()), flush=True)
    print(f'    V2 off at the same point: B {fb1["B_eff"]:.8f} K {fb1["K_eff"]:.8f} Lam {fb1["Lam_eff"]:.8f} -> lambda {lam1:+.6f}; '
          f'V2 share dB {100 * (fb["B_eff"] / fb1["B_eff"] - 1):+.1f} %, dK {fb["K_eff"] - fb1["K_eff"]:+.2e}, '
          f'dLam {fb["Lam_eff"] - fb1["Lam_eff"]:+.2e}, dlambda {lam - lam1:+.5f}  ({time.time() - t0:.0f} s)', flush=True)
    return dict(s0=s0, mt2=mt2, fb=fb, lam=lam, Mh=Mh, dVds=dVds, d2h=d2, profile=prof, fb_V2off=fb1, lam_V2off=lam1,
                stored_lam=stored_lam)


Lg = math.log(2.0)
v4b = v4_0.copy(); v4b[0] += b2['s4'] * Lg; v4b[2] += b2['s2h2'] * Lg; v4b[4] += b2['h4'] * Lg
last = brow['tuning'][-1]
res['b'] = evaluate('(b) x = 2, stored vacuum', v4b, brow['s0'], last['mt2'], brow['lam_b'])
res['b']['v4_after_stored'] = brow['v4_after']; res['b']['v4_after_mine'] = [float(a) for a in v4b]
lasta = arow['two']['tuning'][-1]
res['a'] = evaluate('(a) x = 2, stored vacuum', v4_0, arow['two']['s0'], lasta['mt2'], arow['two']['lam'])
Bc.EN.restore_setting()
(HERE / 'out_b.json').write_text(json.dumps(Bc.clean(res), indent=1), encoding='utf-8')
print(f'done ({time.time() - t0:.0f} s)', flush=True)
