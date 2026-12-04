"""Referee check r14 (second pass): where N2's D5 point sits. N2 keeps F5's r_w = w/yhat_max with the MATCHING-scale
yhat (inherited from the one-family r7, which Q1i reproduces), while its fermion loop uses the run yhat(w); so at N2
the heaviest heavy neutrino at D5 is at (yhat_max(w)/yhat_max(mu0)) w, not at w. Here: the N2 ray criteria at kappa_ref
with r_w = w/yhat_max(w) (the heaviest RUN nu_R exactly at w), for all 14 record-class textures, own N2 potential
(r_n2.py), against the frozen-convention values (r10).
Usage: python r14_n2_run_d5_scale.py <run_id>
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
JS = HERE/f'r14_n2_run_d5_scale_run{RUN}.json'
OUT = dict(numpy=np.__version__, rows=[])
FL = N.flows()
REC = ['P-H', 'P-U', 'A(0.1)', 'A(0.25)', 'A(0.28125)', 'A(0.296875)', 'A(0.3125)', 'A(0.375)', 'A(0.5)', 'A(1)', 'B(0)',
       'B(0.5)', 'T2(0)', 'T2(0.023)']
w = R.CFG['R'][1]


def log(s):
    print(f'{s}  [{time.time() - T0:.0f} s]', flush=True)


for tex in REC:
    fl = FL[tex]['k1.0700_n2']
    f0 = R.own_texture(tex)[0]
    y0 = np.sqrt(8)*R.g*f0.max()
    yw = float(np.max(fl['yhat_w']))
    frozen = N.rc_n2(tex, 'k1.0700_n2', fl)
    run = N.rc_n2(tex, 'k1.0700_n2', fl, r_w=w/yw)
    OUT['rows'].append(dict(texture=tex, heaviest_at_frozen_over_w=yw/y0, RC_frozen=frozen['RC'], dV0_frozen=frozen['dV0'],
                            RC_run=run['RC'], dV0_run=run['dV0'], m0sq_run=run['m0sq'], fail_run=run.get('fail')))
    log(f"{tex:11s}: frozen r_w puts the heaviest run nu_R at {yw/y0:.4f} w; RC frozen {frozen['RC']} (V_D5-V(0) "
        f"{frozen['dV0']:+.3e}); with r_w = w/yhat_max(w): RC {run['RC']} (V_D5-V(0) {run['dV0']:+.3e}, m0^2 "
        f"{run['m0sq']:+.3e}) {(run.get('fail') or '')[:40]}")
    JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
flips = [r['texture'] for r in OUT['rows'] if r['RC_frozen'] != r['RC_run']]
OUT['flips'] = flips
JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log(f'verdict changes at kappa_ref: {flips if flips else "none"}')
