"""Rider INF: the frozen IH and IH-R label cases at one point (PROTOCOL_IH s.2.5 cases, PROTOCOL_IHR s.2.3-2.4, labels
s.4 of each, unchanged), from an inputs file inputs_<POINT>.json assembled from Part A (out/inf_xi_*.json) and the
two-loop rider's outputs (each entry carries its source and tag [C]/[R]/[E]).

inputs_<POINT>.json:
 {"H_K1": ..., "IH": {"two_x1": {"x":1, "K2B":..., "delta_thr":..., "lam":...}, "one_x1": {...}, "b_x0.5": {...},
  "b_x2": {...}}, "IHR": {"0.5": {"x":..., "K2B":..., "delta_thr":..., "lam":...}, "1": {...}, "2": {...}}}
 Missing cases are skipped and reported. Usage: py -3.11 -u inf_score.py POINT   Output: out/inf_score_<POINT>.json"""
import json
import math
import os
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
IHW = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'
sys.path.insert(0, str(IHW))
t0 = time.time()
import ih_common as IC   # noqa: E402
import ih_sm_lib as SL   # noqa: E402
from scipy.optimize import brentq   # noqa: E402

P = sys.argv[1]
INP = json.loads((HERE / f'inputs_{P}.json').read_text(encoding='utf-8'))
H_K1 = float(INP.get('H_K1', IC.H_K1))
fn = HERE / 'out' / f'inf_score_{P}.json'


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def xi_of(e, thr=True):
    return IC.XI_CONF * (1 - e['K2B']) + (e['delta_thr'] if thr else 0.0)


def run(prof, kmu2=1.0, curved=True, N=60):
    sc = SL.H_scan(prof, kmu2, curved, 3 * N)
    h = sc['H_max']
    ok = (h is not None and h >= H_K1) or ('H_max above grid' in sc['flags'])
    return dict(H_max=h, H_cl=sc['H_cl'], ratio=(h / H_K1 if h else None), passes=bool(ok), flags=sc['flags'],
                Mh=prof.Mh, xi_x=prof.xi_x, lam_x=prof.lam_x)


out = dict(point=P, H_K1=H_K1, inputs=INP, IH={}, IHR={})
ih = INP.get('IH', {})
if 'two_x1' in ih:
    c = ih['two_x1']
    XE = xi_of(c)
    cases = dict(
        central=(lambda: SL.Profile(1.0, XE, 'i', lam_x=c['lam']), {}),
        V1=(lambda: SL.Profile(1.0, XE, 'ii', Mt=172.28, Mh=IC.MH_OBS), {}),
        V2=(lambda: SL.Profile(1.0, XE, 'ii', Mt=172.86, Mh=IC.MH_OBS), {}),
        V3=(lambda: SL.Profile(1.0, XE, 'ii', als=0.1171, Mh=IC.MH_OBS), {}),
        V4=(lambda: SL.Profile(1.0, XE, 'ii', als=0.1189, Mh=IC.MH_OBS), {}),
        V5=(lambda: SL.Profile(1.0, XE, 'ii', Mh=IC.MH_OBS), {}),
        V9=(lambda: SL.Profile(1.0, xi_of(c, False), 'i', lam_x=c['lam']), {}),
        V10=(lambda: SL.Profile(1.0, XE, 'i', lam_x=c['lam']), dict(kmu2=0.25)),
        V11=(lambda: SL.Profile(1.0, XE, 'i', lam_x=c['lam']), dict(kmu2=4.0)),
        V12=(lambda: SL.Profile(1.0, XE, 'i', lam_x=c['lam']), dict(curved=False)),
        V13=(lambda: SL.Profile(1.0, XE, 'i', lam_x=c['lam']), dict(N=50)),
        V14=(lambda: SL.Profile(1.0, XE, 'i', lam_x=c['lam']), dict(N=70)),
    )
    for nm, key in (('V6', 'one_x1'), ('V7', 'b_x0.5'), ('V8', 'b_x2')):
        if key in ih:
            e = ih[key]
            cases[nm] = ((lambda e=e: SL.Profile(e['x'], xi_of(e), 'i', lam_x=e['lam'])), {})
    for nm, (pf, kw) in cases.items():
        r = run(pf(), **kw)
        out['IH'][nm] = r
        log(f'IH {nm}: M_h {r["Mh"]:.3f}, xi {r["xi_x"]:+.5f}; H_max {r["H_max"]}, ratio {r["ratio"]}; passes {r["passes"]}'
            f' {r["flags"]}')
        IC.save(fn, out)
    allc = ['central'] + [f'V{i}' for i in range(1, 15)]
    have = [k for k in allc if k in out['IH']]
    p = [out['IH'][k]['passes'] for k in have]
    lab = 'IH-SAFE' if all(p) else ('IH-VIOLATED' if not any(p) else 'IH-MARGINAL')
    out['IH_label'] = dict(label=lab, cases_run=have, missing=[k for k in allc if k not in have])
    log(f'IH label at {P}: {lab}; missing {out["IH_label"]["missing"]}')
    # M_h,req at x = 1 with this xi_eff (central inputs)
    f = lambda m: math.log(run(SL.Profile(1.0, XE, 'ii', Mh=m))['H_max'] / H_K1)
    try:
        out['IH_Mh_req'] = brentq(f, 124.0, 127.5, xtol=1e-3)
    except Exception as ex:
        out['IH_Mh_req'] = str(ex)
    log(f'IH M_h,req at {P} (xi {XE:+.5f}): {out["IH_Mh_req"]}')
    IC.save(fn, out)

for k, e in INP.get('IHR', {}).items():
    xe = xi_of(e)
    r = run(SL.Profile(e['x'], xe, 'i', lam_x=e['lam']))
    f = lambda m: math.log(run(SL.Profile(e['x'], xe, 'ii', Mh=m))['H_max'] / H_K1)
    try:
        r['Mh_req'] = brentq(f, 124.0, 127.5, xtol=1e-3)
    except Exception as ex:
        r['Mh_req'] = str(ex)
    out['IHR'][k] = r
    log(f'IH-R k {k}: x {e["x"]:.4f}, M_h {r["Mh"]:.3f}, xi {xe:+.5f}; H_max {r["H_max"]}, ratio {r["ratio"]}; passes '
        f'{r["passes"]}; M_h,req {r["Mh_req"]}')
    IC.save(fn, out)
if all(k in out['IHR'] for k in ('0.5', '1', '2')):
    p = {k: out['IHR'][k]['passes'] for k in ('0.5', '1', '2')}
    lab = 'IHR-FAILS' if not p['1'] else ('IHR-HOLDS' if all(p.values()) else 'IHR-MARGINAL')
    out['IHR_label'] = lab
    log(f'IH-R label at {P}: {lab}')
out['sec'] = round(time.time() - t0, 1)
IC.save(fn, out)
log('done')
