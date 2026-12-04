"""Referee check r7: the D5-scale convention for the spread textures (E3F F5 against Q8's alternative).

F5 puts the heaviest heavy neutrino at w (r_w = w/yhat_max). Q8's alternative, r_w = w/(sqrt8 g), keeps the D5 vector
masses (the W_R scale) equal to P-H's and puts the heaviest nu_R at w fhat_max. E3F ran the alternative for P-U only
([0.9981, 1.0716]). Here, with the referee's own N1 potential (r_common.py; mu = w in V_1 as Q8), the N1 ray band and
RC(1.07) at the alternative scale for P-U (check against Q8) and for the other textures that admit kappa_ref at N1.
Usage: python r7_d5_scale.py <run_id> <texture> [...]
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r_common as R  # noqa: E402
import numpy as np  # noqa: E402

R.RAY_N = 200
T0 = time.time()
RUN = sys.argv[1]
TEX = sys.argv[2:]
JS = HERE/f'r7_d5_scale_run{RUN}.json'
OUT = json.loads(JS.read_text(encoding='utf-8')) if JS.exists() else dict(numpy=np.__version__, textures={})


def log(s):
    print(f'{s}  [{time.time() - T0:.0f} s]', flush=True)


w = R.CFG['R'][1]
r_alt = w/(np.sqrt(8)*R.g)
for tex in TEX:
    if tex in OUT['textures']:
        continue
    contr = R.contractions(tex)
    B0, dB = R.engine_B(tex)
    f, rho, c = R.own_texture(tex)
    isl, res = R.band(tex, 'R', contr, B0, dB, lo=0.97, hi=1.12, step=0.005, tol=2e-4, r_w=r_alt)
    bnd = max(isl, key=lambda x: x['high'] - x['low']) if isl else None
    k107 = res.get(1.07) or R.rc(tex, 'R', 1.07, contr, B0, dB, r_w=r_alt)
    OUT['textures'][tex] = dict(rho_M=rho, c=c, fhat_max=float(f.max()), r_alt_over_rw=float(r_alt*np.sqrt(8*R.g2)*f.max()/w),
                                islands=isl, RC_kref=k107['RC'], fail_kref=k107.get('fail'), dV0_kref=k107.get('dV0'))
    log(f"{tex}: alternative D5 scale (r_w = w/sqrt8 g; heaviest nu_R at {f.max():.4f} w): N1 ray band(s) "
        f"{[(round(x['low'], 4), round(x['high'], 4)) for x in isl]}; RC(1.07) {k107['RC']} {(k107.get('fail') or '')[:50]}")
    JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
