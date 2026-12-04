"""Referee check r4 (E3F check 3c): the (rho_M, c) reduction of A3, spot-checked at full-tensor level.

The basis is solved here from the stored engine tensors of P-H, B(0), A(1), A(0.5) (not from SCRATCH/A3_basis):
  P = rho^2 A0 + c^2 Bp + V + rho C0  ->  P_pred(target) = sum_k w_k P_k,  w = (rho^2, c^2, 1, rho)_target M^-1;
  Q = rho^2 A1 + rho C1 (from P-H, A(1));  R = rho^2 R_PH;  spec = rho spec_PH;  X = rho X_PH;  portal = c portal_PH;
  B_rs (r, s in 10, 6) = rho X_rs + Y_rs (from P-H, A(1)), for B0 and dB.
Targets: A(0.375) (a path-A bisection texture, computed by the engine after A3's basis run, so outside A3's own check),
B(0.5) (universal Dirac shape, rho_D = 1/3) and T2(0.023) (complex F); full 5184 x 5184 tensors, max |pred - stored| /
max |stored|. (rho, c) from the referee's own texture code (r_common.own_texture).
Usage: python r4_a3_reduction_spot.py <run_id>
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r_common as R  # noqa: E402
import numpy as np  # noqa: E402

T0 = time.time()
RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
OUT = dict(numpy=np.__version__, targets={})
BASIS = ['P-H', 'B(0)', 'A(1)', 'A(0.5)']
TARGETS = ['A(0.375)', 'B(0.5)', 'T2(0.023)']


def log(s):
    print(f'{s}  [{time.time() - T0:.0f} s]', flush=True)


def rc_(n):
    f, rho, c = R.own_texture(n)
    return rho, c


def load(n, fn):
    return np.load(R.E3F/R.SUB[n]/fn)


rcb = {n: rc_(n) for n in BASIS}
M = np.array([[rcb[n][0]**2, rcb[n][1]**2, 1.0, rcb[n][0]] for n in BASIS])
Minv = np.linalg.inv(M)
M2 = np.array([[rcb['P-H'][0]**2, rcb['P-H'][0]], [rcb['A(1)'][0]**2, rcb['A(1)'][0]]])
M2inv = np.linalg.inv(M2)
log(f'basis (rho, c): {rcb}; cond {np.linalg.cond(M):.1f}')
for tgt in TARGETS:
    rho, c = rc_(tgt)
    rec = dict(rho_M=rho, c=c)
    # P
    w = np.array([rho**2, c**2, 1.0, rho]) @ Minv
    pred = None
    for wk, n in zip(w, BASIS):
        A = load(n, 'P_H.npy')
        pred = wk*A if pred is None else pred + wk*A
        del A
    st = load(tgt, 'P_H.npy')
    rec['P'] = float(np.max(np.abs(pred - st))/np.max(np.abs(st)))
    del pred, st
    # Q
    wq = np.array([rho**2, rho]) @ M2inv
    pred = wq[0]*load('P-H', 'Q_H.npy')
    pred += wq[1]*load('A(1)', 'Q_H.npy')
    st = load(tgt, 'Q_H.npy')
    rec['Q'] = float(np.max(np.abs(pred - st))/np.max(np.abs(st)))
    del pred, st
    # R, spec, X
    for key, fn, fac in (('R', 'R_H.npy', rho**2), ('spec', 'spec_H.npy', rho), ('X', 'X_H.npy', rho)):
        pred = fac*load('P-H', fn)
        st = load(tgt, fn)
        rec[key] = float(np.max(np.abs(pred - st))/np.max(np.abs(st)))
        del pred, st
    pt = load(tgt, 'portal.npy')
    rec['portal'] = float(np.max(np.abs(c*load('P-H', 'portal.npy') - pt))/np.max(np.abs(pt)))
    # mass factors
    B0h, dBh = R.engine_B('P-H')
    B0a, dBa = R.engine_B('A(1)')
    B0t, dBt = R.engine_B(tgt)
    rh, ra = rcb['P-H'][0], rcb['A(1)'][0]
    dev = 0.0
    for Bh, Ba, Bt in ((B0h, B0a, B0t), (dBh, dBa, dBt)):
        X = (Bh[:2, :2] - Ba[:2, :2])/(rh - ra)
        Y = Bh[:2, :2] - rh*X
        dev = max(dev, float(np.max(np.abs(rho*X + Y - Bt[:2, :2]))))
    rec['B_rs_linear_in_rho_maxabs'] = dev
    OUT['targets'][tgt] = rec
    log(f'{tgt} (rho {rho:.6f}, c {c:.6f}): full-tensor max rel dev: P {rec["P"]:.1e}, Q {rec["Q"]:.1e}, R {rec["R"]:.1e}, '
        f'spec {rec["spec"]:.1e}, X {rec["X"]:.1e}, portal {rec["portal"]:.1e}; B_rs(10,6) linear in rho: max abs {dev:.1e}')
    (HERE/f'r4_a3_reduction_spot_run{RUN}.json').write_text(json.dumps(OUT, indent=1), encoding='utf-8')
ok = all(max(v for k, v in r.items() if k not in ('rho_M', 'c')) < 1e-10 for r in OUT['targets'].values())
OUT['PASS'] = bool(ok)
(HERE/f'r4_a3_reduction_spot_run{RUN}.json').write_text(json.dumps(OUT, indent=1), encoding='utf-8')
log(f'r4 overall: {"PASS" if ok else "FAIL"}')
