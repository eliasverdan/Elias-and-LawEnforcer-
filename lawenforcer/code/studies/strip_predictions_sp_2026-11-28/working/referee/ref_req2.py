"""Referee (Test SP): IH-R's M_h,req at k = 1 where the stored brentq failed ((0.2, 1.0), (0.2, 1.4): H_max None at the
127.5 end; (0.33, 1.0): inner stationary-point brentq error at 127.5), with the riders' function (inf_score.py l.98)
bracketed on [124.0, 127.0] instead of [124.0, 127.5]. Writes only referee/ref_req2_out.json."""
import sys, os, json, math, pathlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
H = pathlib.Path(__file__).resolve().parents[1]
NOTES = H.parents[1]
sys.path.insert(0, str(NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'))
import ih_common as IC   # noqa
import ih_sm_lib as SL   # noqa
from scipy.optimize import brentq  # noqa
H_K1 = 1.3494e10 / 2
out = {}
for P in ('f0200_s1000', 'f0200_s1400', 'f0330_s1000'):
    e = json.loads((H / 'inflation' / f'inputs_{P}_F.json').read_text(encoding='utf-8'))['IHR']['1']
    xe = IC.XI_CONF * (1 - e['K2B']) + e['delta_thr']
    f = lambda m: math.log(SL.H_scan(SL.Profile(e['x'], xe, 'ii', Mh=m), 1.0, True, 180)['H_max'] / H_K1)
    try:
        r = brentq(f, 124.0, 127.0, xtol=1e-3)
    except Exception as ex:
        r = str(ex)
    out[P] = dict(x=e['x'], xi=xe, Mh_req_k1=r, Mh_matched_k1=e['Mh'])
    print(P, out[P], flush=True)
(H / 'referee' / 'ref_req2_out.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
