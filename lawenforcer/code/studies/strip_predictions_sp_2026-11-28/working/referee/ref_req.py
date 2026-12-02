"""Referee (Test SP): probe IH-R's M_h,req bracket at (0.33, 1.0) k = 1 (stored: brentq 'different signs') and at
(0.2, 1.0) k = 1 (stored: TypeError, H_max above grid), with Check IH's ih_sm_lib (read-only), same calls as the riders'
inf_score.py l.43-48, l.98. Writes only referee/ref_req_out.json. Usage: py -3.11 -B ref_req.py"""
import sys, os, json, math, pathlib, time
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
H = pathlib.Path(__file__).resolve().parents[1]
NOTES = H.parents[1]
sys.path.insert(0, str(NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'))
import ih_common as IC   # noqa
import ih_sm_lib as SL   # noqa
H_K1 = 1.3494e10 / 2
out = {}
MS = {'f0330_s1000': (127.25, 127.5), 'f0200_s1000': (122.0, 123.0, 124.0, 125.2, 126.0, 127.5)}
for P in sys.argv[1:] or ('f0330_s1000', 'f0200_s1000'):
    e = json.loads((H / 'inflation' / f'inputs_{P}_F.json').read_text(encoding='utf-8'))['IHR']['1']
    xe = IC.XI_CONF * (1 - e['K2B']) + e['delta_thr']
    rows = []
    for m in MS[P]:
        t0 = time.time()
        try:
            sc = SL.H_scan(SL.Profile(e['x'], xe, 'ii', Mh=m), 1.0, True, 180)
        except Exception as ex:
            rows.append(dict(Mh=m, error=str(ex))); print(P, rows[-1], flush=True); continue
        h = sc['H_max']
        rows.append(dict(Mh=m, H_max=h, ratio=(h / H_K1 if h else None), flags=sc['flags'],
                         lnratio=(math.log(h / H_K1) if h else None), sec=round(time.time() - t0, 1)))
        print(P, rows[-1], flush=True)
    out[P] = dict(x=e['x'], xi=xe, rows=rows)
(H / 'referee' / 'ref_req_out.json').write_text(json.dumps(out, indent=1, default=str), encoding='utf-8')
