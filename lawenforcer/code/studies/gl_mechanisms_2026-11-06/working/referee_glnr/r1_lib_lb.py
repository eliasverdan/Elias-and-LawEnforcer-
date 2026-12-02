"""r1_lib_lb.py -- referee helper: the gauge-loop window's Lambda_b as a function of k = M_WR/m_R, read from
glw/glw_windows.json (36 combos; points pt_LO, pt_Lc, pt_HI and the grid points inside each window; k = M_WR/4.518e13).
Same code as in r1_bestfit.py."""
import json
import math
import pathlib
import numpy as np

NOTE = pathlib.Path(__file__).resolve().parent.parent.parent
GLW = json.loads((NOTE / 'glw' / 'glw_windows.json').read_text(encoding='utf-8'))
MR_W1 = 4.518e13


def lb_curves():
    cur = []
    for r in GLW['rows']:
        w = r['window']
        pts = [(w[p]['MWR'] / MR_W1, w[p]['Lb']) for p in ('pt_LO', 'pt_Lc', 'pt_HI') if p in w]
        pts += [(q['MWR'] / MR_W1, q['Lb']) for q in r.get('inside', [])]
        cur.append((tuple(r['case']), r['fit'], sorted(pts)))
    return cur


CURVES = lb_curves()


def lb_range(k):
    vals = []
    for case, fit, pts in CURVES:
        ks = [p[0] for p in pts]
        if not (ks[0] - 1e-9 <= k <= ks[-1] + 2e-3):
            continue
        kk = min(max(k, ks[0]), ks[-1])
        vals.append(math.exp(float(np.interp(math.log(kk), [math.log(x) for x in ks],
                                             [math.log(p[1]) for p in pts]))))
    return (min(vals), max(vals)) if vals else None
