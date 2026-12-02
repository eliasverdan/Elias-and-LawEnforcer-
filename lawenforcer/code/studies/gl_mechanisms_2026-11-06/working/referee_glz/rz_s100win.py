"""Z-A S F(0.5) at the reference (lambda_N 1e4, F_UV 100): M_WR(Lambda_b) is not monotone once the hidden D5 zeros are
found (rz_ladder_S100). All crossings of the band edges 0.6 and 1.7 m_R, with direction, by brentq on my own point
evaluations between the grid points of rz_ladder_S100.json; the in-band intervals; GL-M's word for each; B and the
lowest probe at a point inside each interval."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
import sys, math, json, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import brentq
import rz_common as R
import rz_point as P

job = sys.argv[1] if len(sys.argv) > 1 else 'S100'
spec = {'S100': ('S', 0.5, 100.0, 1e4), 'S40': ('S', 0.5, 40.0, 1e4), 'S07': ('S', 0.7, 100.0, 1e4),
        'S08': ('S', 0.8, 100.0, 1e4), 'S20': ('S', 0.5, 20.0, 1e4), 'S4pi': ('S', 0.5, 4 * math.pi, 1e4)}[job]
pat, sin2, FUV, lN = spec
ctx = P.Ctx(); fit = R.gr.fit_F(sin2)
d = json.load(open(HERE / f'rz_ladder_{job}.json'))
cache = {}


def ev(Lb):
    k = round(math.log(Lb), 9)
    if k not in cache:
        tr = P.traj_ZA(ctx, Lb, pat, fit, FUV)
        p, _ = P.gw(ctx, tr, Lb, lN)
        cache[k] = p
    return cache[k]


def lnM(x):
    p = ev(math.exp(x))
    return math.log(p['MWR']) if p.get('w1') else None


recs = [r for r in d['recs'] if r.get('traj_ok')]
xs = [math.log(r['Lb']) for r in recs]
ms = [math.log(r['MWR']) if r.get('w1') else None for r in recs]
edges = []
for e, nm in ((math.log(R.BAND[0]), 0.6), (math.log(R.BAND[1]), 1.7)):
    for i in range(len(xs) - 1):
        if ms[i] is None or ms[i + 1] is None:
            continue
        if (ms[i] - e) * (ms[i + 1] - e) < 0:
            xr = brentq(lambda x: lnM(x) - e, xs[i], xs[i + 1], xtol=1e-5)
            edges.append((xr, nm, 'up' if ms[i + 1] > ms[i] else 'down'))
edges.sort()
# in-band intervals from the edges and the run ends (a run ends where the W1 value stops)
inb = lambda m: m is not None and math.log(R.BAND[0]) <= m <= math.log(R.BAND[1])
wins = []; cur = None
pts = sorted([(x, 'grid', m) for x, m in zip(xs, ms)] + [(x, f'edge {nm} {dr}', None) for x, nm, dr in edges])
state = inb(ms[0])
if state:
    cur = xs[0]
for x, kind, m in pts:
    if kind.startswith('edge'):
        entering = (kind.endswith('up') and '0.6' in kind) or (kind.endswith('down') and '1.7' in kind)
        if entering and cur is None:
            cur = x
        elif (not entering) and cur is not None:
            wins.append((math.exp(cur), math.exp(x))); cur = None
    elif m is None and cur is not None:
        wins.append((math.exp(cur), math.exp(x))); cur = None
if cur is not None:
    wins.append((math.exp(cur), math.exp(xs[-1])))
out = dict(job=job, edges=[(math.exp(x), nm, dr) for x, nm, dr in edges], windows=[])
for lo, hi in wins:
    w = R.G.compare(lo, hi, R.FB)
    mid = math.sqrt(lo * hi)
    p = ev(mid)
    out['windows'].append(dict(L_lo=lo, L_hi=hi, word=w, mid=mid, B_mid=p.get('B'), probe_min_mid=p.get('probe_min'),
                               mustar_over_Lb_mid=p.get('mustar_over_Lb'), stop_mid=p.get('stop_over_Lb')))
    print(f'{job}: W1 window [{lo:.4e}, {hi:.4e}] -> {w}; at its centre {mid:.3e}: B {p.get("B")}, lowest probe '
          f'{p.get("probe_min")}, zero {p.get("mustar_over_Lb")} Lambda_b, stop {p.get("stop_over_Lb")}', flush=True)
print(f'{job}: band-edge crossings {out["edges"]}', flush=True)
json.dump(out, open(HERE / f'rz_s100win_{job}.json', 'w'), indent=1, default=float)
