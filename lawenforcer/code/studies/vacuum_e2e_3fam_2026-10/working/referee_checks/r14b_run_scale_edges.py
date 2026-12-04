"""Referee check r14b: P-H's and B(0)'s direct N2 edge flows with the heaviest RUN nu_R at w (r_w = w/yhat_max(w)),
own N2 potential; companion to r14. Usage: python r14b_run_scale_edges.py <run_id>"""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r_common as R  # noqa: E402
import r_n2 as N  # noqa: E402
import numpy as np  # noqa: E402

RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
FL = N.flows()
w = R.CFG['R'][1]
out = []
for tex, ks in (('P-H', (1.0645, 1.0665, 1.07)), ('B(0)', (1.07, 1.0765, 1.0805))):
    for k in ks:
        key = f'k{k:.4f}_n2'
        fl = FL[tex][key]
        rw = w/float(np.max(fl['yhat_w']))
        a = N.rc_n2(tex, key, fl)
        b = N.rc_n2(tex, key, fl, r_w=rw)
        out.append(dict(texture=tex, kappa=k, RC_frozen=a['RC'], dV0_frozen=a['dV0'], m0_frozen=a['m0sq'], RC_run=b['RC'],
                        dV0_run=b['dV0'], m0_run=b['m0sq']))
        print(f"{tex:5s} k={k:.4f}: frozen RC {a['RC']} dV0 {a['dV0']:+.3e} m0^2 {a['m0sq']:+.3e} | run-scale D5: RC {b['RC']} "
              f"dV0 {b['dV0']:+.3e} m0^2 {b['m0sq']:+.3e}", flush=True)
(HERE/f'r14b_run_scale_edges_run{RUN}.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
