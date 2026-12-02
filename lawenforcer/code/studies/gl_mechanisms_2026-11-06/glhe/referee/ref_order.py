import sys, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import glhe_lib as E
print('hash', E.assert_frozen(), flush=True)
gr = E.gr
A = json.load(open(E.HERE / 'out' / 'A.json'))
R = E.make_HR('191')
b = np.zeros(108)
for k, v in A['b_nonzero'].items(): b[int(k) - 83] = v
c0 = E.c0_L1(R, E.P134, b)
t = time.time()
lf, r = E.fixed_point(R, c0, 1, A['y'], A['s'], tol=1e-11)
print('fp', lf['y'], lf['s'], lf['RG'], time.time() - t, flush=True)
rec = E.full_record(R, c0, 1, lf['y'], lf['s'], 'ref', nrand=16, seed=2027)
m = rec['match']
print('S3', rec['S3'], 'ORDER16', rec['ORDER'], 'band', rec['band'], rec['MWR_over_mR'], flush=True)
print('Mh', m['Mh'], 'lam', m['lam_mR'], 'K', m['K'], 'K_lamh2', m['K_lamh2'], 'C4', rec['C4'], 'all', rec['all'], flush=True)
print('tilt_D5', rec['tilt_D5'], 'grad_D5_charged', rec['grad_D5_charged'], 'Enorm', rec['Enorm'], 'Lh_min', rec['Lh_min'], flush=True)
r2 = E.evaluate(R, c0, lf['y'], lf['s'], want_gw=True)
ce = np.asarray(r2['gw']['c_e'])
print('charged c_e max', np.abs(ce[83:]).max(), flush=True)
for seed in (11, 12):
    ff, _ = gr.flat_first(R.S, ce, nrand=32, seed=seed)
    print('flat_first 32 seed', seed, ff['minV'], ff['isD5'], ff['second'], ff['nstarts'], flush=True)
# exaggerated charged couplings: does ORDER hold with b x 3 at the same c_e neutral part?
ce3 = ce.copy(); ce3[83:] *= 3
ff, _ = gr.flat_first(R.S, ce3, nrand=16, seed=13)
print('flat_first charged x3', ff['minV'], ff['isD5'], flush=True)
json.dump(E.clean(rec) if hasattr(E, 'clean') else {}, open(pathlib.Path(__file__).parent / 'ref_order_rec.json', 'w'), default=str)
