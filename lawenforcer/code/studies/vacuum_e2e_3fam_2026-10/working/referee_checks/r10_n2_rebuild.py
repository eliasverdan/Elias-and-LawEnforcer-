"""Referee check r10 (second pass): the N2 ray criteria rebuilt with the referee's own N2 potential (r_n2.py) from the
stored N2 flow tensors, against E3F's N2 band files:
  - kappa_ref (the node, n_RK4 = 2) for all 14 record-class textures, F5's D5 scale (e3f_bands_N2_R_kref_run1.json; P-H
    and P-U from e3f_bands_N2_R_run2.json) and Q8's scale r_w = w/(sqrt8 g) (e3f_bands_N2_R_alt_kref_run1.json);
  - P-H's direct edge flows 1.0085, 1.0105, 1.0645, 1.0665 (e3f_bands_N2_R_direct_run1.json) and B(0)'s 1.0765, 1.0805
    (..._direct_run2.json).
Reported per point: m0^2, d2, V_D5, V(0), V_D5 - V(0), RC, and the bidoublet's mass u_phi m0^2 (its sign: the four phi
components without a portal mass are tachyonic at D5 when it is negative); max relative deviation from E3F.
Usage: python r10_n2_rebuild.py <run_id>
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r_common as R  # noqa: E402
import r_n2 as N  # noqa: E402
import numpy as np  # noqa: E402

T0 = time.time()
RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
JS = HERE/f'r10_n2_rebuild_run{RUN}.json'
OUT = dict(numpy=np.__version__, points=[])
FL = N.flows()


def log(s):
    print(f'{s}  [{time.time() - T0:.0f} s]', flush=True)


def ref_of(fname, tex, k):
    d = json.loads((R.WORK/fname).read_text(encoding='utf-8'))['textures']
    return d[tex]['points'][f'{k:.7f}']


def compare(mine, ref):
    pairs = dict(m0sq=(mine['m0sq'], ref['tune']['m0sq']), d2=(mine['d2'], ref['tune']['d2']),
                 V_D5=(mine['V_D5'], ref['tune']['V_D5']), V0=(mine['V0'], ref['V0']), dV0=(mine['dV0'], ref['dV0']))
    for k in R.RAYS:
        pairs[f'min_{k}'] = (mine['mins'][k][0], ref['ray_mins'][k]['V'])
    return max(abs(a - b)/max(abs(b), 1e-300) for a, b in pairs.values())


REC = ['P-H', 'P-U', 'A(0.1)', 'A(0.25)', 'A(0.28125)', 'A(0.296875)', 'A(0.3125)', 'A(0.375)', 'A(0.5)', 'A(1)', 'B(0)',
       'B(0.5)', 'T2(0)', 'T2(0.023)']
w = R.CFG['R'][1]
r_alt = w/(np.sqrt(8)*R.g)
jobs = []
for tex in REC:
    src = 'e3f_bands_N2_R_run2.json' if tex in ('P-H', 'P-U') else 'e3f_bands_N2_R_kref_run1.json'
    jobs.append((tex, 1.07, 'F5', src, None))
    jobs.append((tex, 1.07, 'Q8', 'e3f_bands_N2_R_alt_kref_run1.json', r_alt))
for k in (1.0085, 1.0105, 1.0645, 1.0665):
    jobs.append(('P-H', k, 'F5', 'e3f_bands_N2_R_direct_run1.json', None))
for k in (1.0765, 1.0805):
    jobs.append(('B(0)', k, 'F5', 'e3f_bands_N2_R_direct_run2.json', None))
worst = 0.0
for tex, k, scale, src, rw in jobs:
    key = f'k{k:.4f}_n2'
    fl = FL[tex][key]
    mine = N.rc_n2(tex, key, fl, r_w=rw)
    ref = ref_of(src, tex, k)
    dev = compare(mine, ref)
    worst = max(worst, dev)
    rec = dict(texture=tex, kappa=k, scale=scale, source=src, flow=fl['source'], mine=mine, RC_e3f=ref['RC'],
               rel_dev=dev, u_e3f=ref.get('u'))
    OUT['points'].append(rec)
    log(f"{tex:11s} k={k:.4f} {scale}: own m0^2 {mine['m0sq']:+.6e} (e3f {ref['tune']['m0sq']:+.6e}), d2 {mine['d2']:+.4e}, "
        f"V_D5-V(0) {mine['dV0']:+.4e} (e3f {ref['dV0']:+.4e}); RC own {mine['RC']} / e3f {ref['RC']}; u_phi m0^2 "
        f"{mine['mphi2']:+.3e} ({'tachyonic phi' if mine['mphi2'] < 0 else 'no tachyon'}); roots {len(mine['roots'])}; "
        f"max rel dev {dev:.1e}")
    JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
OUT['worst_rel_dev'] = worst
OUT['all_RC_agree'] = all(p['mine']['RC'] == p['RC_e3f'] for p in OUT['points'])
JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log(f"r10: {len(OUT['points'])} points; RC agrees everywhere: {OUT['all_RC_agree']}; worst relative deviation {worst:.1e}")
