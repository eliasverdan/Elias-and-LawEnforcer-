"""GL-HE exploratory (protocol D2; cannot change the verdict): the two-number PQ family at idx 134. Only b84 (RR~PP,
E_phi-phi) and b86 (RR~PS, E_phi_u-sigma_d) nonzero. For b86 = t x b86(A), b84 is solved for RG = 0 (scan + brentq on
the fixed point), then the full C1-C4 record. Usage: python glhe_two.py -> out/two.jsonl"""
import sys, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhe_lib as E
HASH = E.assert_frozen()
OUT = HERE / 'out'
log = lambda *a: print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)
R = E.make_HR('191'); n = E.NN; p = E.P134; sig = 1
A = json.load(open(OUT / 'A.json'))
b84A, b86A = A['b_nonzero']['84'], A['b_nonzero']['86']
st = dict(ys=(A['y'], A['s']))


def RG(b84, b86):
    b = np.zeros(E.KTOT - n); b[84 - n] = b84; b[86 - n] = b86
    lf, r = E.fixed_point(R, E.c0_L1(R, p, b), sig, *st['ys'])
    if lf is None:
        lf, r = E.fixed_point(R, E.c0_L1(R, p, b), sig, A['y'], A['s'])
    if lf is None:
        return None
    st['ys'] = (lf['y'], lf['s'])
    return lf['RG']


for t in (1.0, 0.85, 0.7, 0.55, 1.15, 1.3, 1.6, 2.0):
    t0 = time.time(); b86 = t * b86A; st['ys'] = (A['y'], A['s'])
    grid = b84A * np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0])
    vals = [(g, RG(g, b86)) for g in grid]
    log(f't {t}: scan', [(round(g, 6), None if v is None else round(v, 5)) for g, v in vals])
    line = dict(t=t, b86=b86, scan=vals, rec=None)
    for (g1, v1), (g2, v2) in zip(vals[:-1], vals[1:]):
        if v1 is not None and v2 is not None and v1 * v2 < 0:
            b84 = brentq(lambda g: RG(g, b86), g1, g2, xtol=1e-12, rtol=1e-12)
            b = np.zeros(E.KTOT - n); b[84 - n] = b84; b[86 - n] = b86
            c0 = E.c0_L1(R, p, b)
            lf, r = E.fixed_point(R, c0, sig, *st['ys'], tol=1e-11)
            rec = E.full_record(R, c0, sig, lf['y'], lf['s'], f'two{t}')
            rec['b84'] = b84; rec['b86'] = b86
            line['rec'] = rec
            m = rec.get('match', {})
            log(f't {t}: b84 {b84:.6e} y {rec["y"]:.5f} tb {rec["tb"]:.4f} |E| {rec["Enorm"]:.5f} S3 {rec["S3"]} '
                f'ORDER {rec.get("ORDER")} band {rec["band"]} MWR {rec["MWR_over_mR"]} Mh {m.get("Mh")} all {rec["all"]}')
            break
    line['sec'] = time.time() - t0
    with open(OUT / 'two.jsonl', 'a') as f:
        f.write(json.dumps(E.clean(line)) + '\n')
