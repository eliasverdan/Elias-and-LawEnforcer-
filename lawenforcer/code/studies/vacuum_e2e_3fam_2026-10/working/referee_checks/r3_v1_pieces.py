"""Referee check r3 (E3F section 6, the mechanism): which pieces of the threshold V_1(w) move the N1 upper edge, per
texture, with the referee's own N1 potential (r_common.py).

For each texture the upper edge kappa_hi of the N1 ray band (RC on all eight named directions; scan 1.02-1.13, step
0.005, the last RC True -> False transition bisected to 1e-4) is computed
  - with no V_1 at all (the leading-log tree; it must equal the LL-only edge Q_D5 = 0 of NOTE section 5),
  - with the full V_1(w) (N1),
  - with V_1(w) minus one piece (H loop, vectors, fermions, bidoublet), and with the LL tree plus one piece only.
Usage: python r3_v1_pieces.py <run_id> <texture> [<texture> ...]
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r_common as R  # noqa: E402
import numpy as np  # noqa: E402

R.RAY_N = 200          # 200 log-spaced points per ray, then a bounded Brent search (E3F: 60)
T0 = time.time()
RUN = sys.argv[1]
TEX = sys.argv[2:]
JS = HERE/f'r3_v1_pieces_run{RUN}.json'
OUT = json.loads(JS.read_text(encoding='utf-8')) if JS.exists() else dict(numpy=np.__version__, textures={})
ALL = ('hloop', 'vec', 'ferm', 'phi', 'wall')
VARIANTS = {'LL tree only': ('wall',), 'N1 (full V_1)': ALL}
for pc in ('hloop', 'vec', 'ferm', 'phi'):
    VARIANTS[f'N1 without {pc}'] = tuple(x for x in ALL if x != pc)
    VARIANTS[f'LL tree + {pc} only'] = (pc, 'wall')


def log(s):
    print(f'{s}  [{time.time() - T0:.0f} s]', flush=True)


def upper_edge(tex, contr, B0, dB, pieces):
    ks = [round(1.02 + 0.005*i, 6) for i in range(23)]
    res = {}
    for k in ks:
        res[k] = R.rc(tex, 'R', k, contr, B0, dB, pieces)
    tr = [(ks[i], ks[i + 1]) for i in range(len(ks) - 1) if res[ks[i]]['RC'] and not res[ks[i + 1]]['RC']]
    if not tr:
        return None, None, res
    a, b_ = tr[-1]
    while b_ - a > 1e-4:
        m = (a + b_)/2
        r = R.rc(tex, 'R', m, contr, B0, dB, pieces)
        res[m] = r
        if r['RC']:
            a = m
        else:
            b_ = m
    return a, res[b_]['fail'], res


for tex in TEX:
    contr = R.contractions(tex)
    B0, dB = R.engine_B(tex)
    rec = OUT['textures'].setdefault(tex, {})
    if 'LL tree only, full band' not in rec:
        # the LL-only band with all eight rays (NOTE section 5 quotes Q_D5 = 0 and Q_D5 = Q_C4 only)
        isl, res = R.band(tex, 'R', contr, B0, dB, pieces=('wall',), lo=0.95, hi=1.15, step=0.005, tol=1e-4)
        rec['LL tree only, full band'] = dict(islands=isl)
        log(f"{tex:7s} LL tree only, all rays: band(s) {[(round(x['low'], 5), round(x['high'], 5)) for x in isl]}; "
            f"below: {[x['why_below'] for x in isl]}")
        JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
    for lab, pcs in VARIANTS.items():
        if lab in rec:
            continue
        ke, why, res = upper_edge(tex, contr, B0, dB, pcs)
        r107 = res.get(1.07) or R.rc(tex, 'R', 1.07, contr, B0, dB, pcs)
        rec[lab] = dict(upper_edge=ke, fail_above=why, RC_at_kref=r107['RC'],
                        dV0_at_kref=r107.get('dV0'), d2_at_kref=r107.get('d2'))
        log(f"{tex:7s} {lab:24s}: upper edge {ke if ke is None else round(ke, 5)} ({(why or '')[:45]}); at 1.07: RC "
            f"{r107['RC']}, V_D5 - V(0) {r107.get('dV0', float('nan')):+.3e}, d2 {r107.get('d2', float('nan')):+.3e}")
        JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log('done')
