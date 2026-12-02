"""Test B1T, check added after the freeze (R6): is eps_min over the 64 frozen directions close to the minimum over ALL directions?
A boundary that is locally a half-space, n.e = d, gives eps*(+-e_i) = d / max(0, +-n_i) on the basis directions, so the 40 basis
results estimate n/d and the worst direction n/|n|, with predicted eps* = 1 / sqrt(sum_i (1/eps*_i)^2).
Two estimates at W: (a) from the basis directions whose first failure is the pure bidoublet (label PHI); (b) from all basis
directions with a first failure of any kind (the tighter sign for each i). The tolerance is then MEASURED along each estimated
direction and its opposite, with the same test as the main run but five bisections.
Usage: python b1t_worstdir.py [<set>]   (default W)  -> worstdir_<set>.json"""
import sys, json, glob, math
import numpy as np
from b1t_lib import B1T, SETS, HERE

sys.stdout.reconfigure(encoding='utf-8')
name = sys.argv[1] if len(sys.argv) > 1 else 'W'
b = B1T().setup_metric(); lamN, fm, pat = SETS[name]
rows = {}
for f in sorted(glob.glob(str(HERE / f'tol_{name}_w*.jsonl'))):
    for l in open(f, encoding='utf-8'):
        if l.strip():
            r = json.loads(l); rows[r['dir']] = r
nb = len(b.basis)


def boundary(r):
    """geometric mean of the last pass and the first failure"""
    return math.sqrt(r['eps_star'] * r['first_fail']['eps'])


def estimate(keep):
    a = np.zeros(nb)
    for i in range(nb):
        best = None
        for sgn, tag in ((1.0, f'+e{i + 1}'), (-1.0, f'-e{i + 1}')):
            r = rows[tag]
            if r['eps_star'] is None or r['first_fail'] is None or not keep(r):
                continue
            x = boundary(r)
            if best is None or x < best[1]:
                best = (sgn, x)
        if best:
            a[i] = best[0] / best[1]
    return a


def scan(e, rng):
    carried = []; lo = hi = None; eps = 1e-5; trail = []
    while eps <= 10.0:
        o = b.outcome(lamN, e, eps, fm, pat, carried, rng); trail.append((eps, o['out']))
        if o['out'] == 'D5-FIRST':
            lo = (eps, o); eps *= 10.0
        else:
            hi = (eps, o); break
    if lo is None or hi is None:
        return dict(eps_star=None, trail=trail, first_fail=(None if hi is None else hi[1].get('label', hi[1]['out'])))
    x, y = math.log(lo[0]), math.log(hi[0])
    for _ in range(5):
        mid = math.exp(0.5 * (x + y)); o = b.outcome(lamN, e, mid, fm, pat, carried, rng); trail.append((mid, o['out']))
        if o['out'] == 'D5-FIRST':
            x = math.log(mid); lo = (mid, o)
        else:
            y = math.log(mid); hi = (mid, o)
    return dict(eps_star=lo[0], first_fail_eps=hi[0], first_fail=(hi[1]['out'] if hi[1]['out'] != 'NOT-D5' else f"{hi[1].get('label')} {hi[1].get('sig')}"),
                mustar_last_pass=lo[1].get('mustar'), trail=trail)


es = np.array([r['eps_star'] for r in rows.values() if r['eps_star']])
print(f'{name}: eps_min over the 64 frozen directions {es.min():.4e}', flush=True)
out = {}; rng = np.random.default_rng(31)
for tag, keep in (('bidoublet', lambda r: r['first_fail'].get('label') == 'PHI'), ('all kinds', lambda r: True)):
    a = estimate(keep); nz = int((a != 0).sum()); pred = 1.0 / np.linalg.norm(a)
    comp = sorted([(abs(a[i]) / np.linalg.norm(a), ('+' if a[i] > 0 else '-') + f'e{i + 1}') for i in range(nb) if a[i] != 0], reverse=True)[:6]
    e = sum(a[i] * b.basis[i] for i in range(nb)) / np.linalg.norm(a)
    assert abs(e @ b.M @ e - 1) < 1e-8
    print(f'({tag}) basis directions used {nz}; predicted eps* along the estimated normal {pred:.3e}; largest components '
          + ', '.join(f'{n} {v:.2f}' for v, n in comp), flush=True)
    for sgn in (1.0, -1.0):
        s = scan(sgn * e, rng)
        print(f"   measured along {'+' if sgn > 0 else '-'}normal: eps* {s['eps_star']}; first failure {s.get('first_fail')} at {s.get('first_fail_eps')}; "
              f"mu* at the last pass {s.get('mustar_last_pass')}; runs {len(s['trail'])}", flush=True)
        out[f"{tag} {'+' if sgn > 0 else '-'}"] = dict(pred=float(pred), coeffs=[float(z) for z in a / np.linalg.norm(a)], **s)
json.dump(out, open(HERE / f'worstdir_{name}.json', 'w'))
m = min(v['eps_star'] for v in out.values() if v['eps_star'])
print(f'smallest measured eps* along the estimated normals: {m:.4e}; ratio to eps_min over the 64 directions: {m / es.min():.3f}')
