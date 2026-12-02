# Referee Q, item 3: independent read of the NuFIT 6.1 normal-ordering tables. Paths are ARGUMENTS (untrusted data).
# usage: py -3.11 -P rq_nufit.py PATH_TByes PATH_TBoff
import sys, lzma
import numpy as np


def load(path):
    sec = {}; name = None; heads = []
    with lzma.open(path, 'rt', errors='replace') as f:
        for line in f:
            if line.startswith('#'):
                heads.append(line.rstrip()[:100])
                if 'projection' in line:
                    name = line[1:].split('projection')[0].strip(); sec[name] = []
                continue
            if name and line.strip():
                try:
                    sec[name].append([float(v) for v in line.split()])
                except ValueError:
                    pass
    return {k: np.array(v) for k, v in sec.items()}, heads


def interp2(P, x, y):
    """bilinear interpolation on the regular grid of a 2-D projection (x = col 0, y = col 1, value = col 2)"""
    xs = np.unique(P[:, 0]); ys = np.unique(P[:, 1])
    Z = np.full((len(xs), len(ys)), np.nan)
    Z[np.searchsorted(xs, P[:, 0]), np.searchsorted(ys, P[:, 1])] = P[:, 2]
    i = np.clip(np.searchsorted(xs, x) - 1, 0, len(xs) - 2); j = np.clip(np.searchsorted(ys, y) - 1, 0, len(ys) - 2)
    tx = (x - xs[i]) / (xs[i + 1] - xs[i]); ty = (y - ys[j]) / (ys[j + 1] - ys[j])
    return ((1 - tx) * (1 - ty) * Z[i, j] + tx * (1 - ty) * Z[i + 1, j] + (1 - tx) * ty * Z[i, j + 1]
            + tx * ty * Z[i + 1, j + 1]), xs, ys, Z


for path in sys.argv[1:3]:
    S, heads = load(path)
    print('=' * 110)
    print('file:', path.replace('\\', '/').split('/')[-1])
    print('  header lines (first 100 chars each, as data):')
    for h in heads[:14]:
        print('    |', h)
    print('  sections:', {k: v.shape for k, v in S.items()})
    for k in ('T12', 'T13', 'T23', 'DCP'):
        if k in S:
            a = S[k]; i = np.argmin(a[:, 1])
            print(f'  {k}: best {a[i,0]:.5g} (chi2 {a[i,1]:.3f}); range of x [{a[:,0].min():.5g}, {a[:,0].max():.5g}]')
    d = S['DCP']
    for t in (0, 180, -40, 40, -150):
        k = np.argmin(np.abs(((d[:, 0] - t + 180) % 360) - 180))
        print(f'  1-D Delta chi2 at delta = {t}: {d[k,1]:.2f} (grid {d[k,0]})')
    key = 'T23/DCP'
    P = S[key]; m0 = P[:, 2].min(); ib = np.argmin(P[:, 2])
    print(f'  projection "{key}": min {m0:.3f} at s23^2 {P[ib,0]}, delta {P[ib,1]}; grid steps',
          np.diff(np.unique(P[:, 0]))[:1], np.diff(np.unique(P[:, 1]))[:1])
    for (x, y) in ((0.456, 0.0), (0.4544, 0.0), (0.457, 0.0), (0.465, -40.0), (0.465, -35.0), (0.47, -40.0), (0.47, 180.0),
                   (0.44, -40.0), (0.50, -20.0)):
        v, xs, ys, Z = interp2(P, x, y)
        print(f'    (s23^2 {x}, delta {y}): Delta chi2 = {v - m0:.2f}')
    # minimum over texture regions; the texture is symmetric under delta -> -delta
    for nm, f in (('|delta|<=40, s23^2<=0.47', lambda a: (np.abs(a[:, 1]) <= 40) & (a[:, 0] <= 0.47)),
                  ('|delta|<=30, s23^2<=0.47', lambda a: (np.abs(a[:, 1]) <= 30) & (a[:, 0] <= 0.47)),
                  ('|delta|<=20, s23^2<=0.50', lambda a: (np.abs(a[:, 1]) <= 20) & (a[:, 0] <= 0.50)),
                  ('|delta|<=45, s23^2<=0.50', lambda a: (np.abs(a[:, 1]) <= 45) & (a[:, 0] <= 0.50)),
                  ('delta = 0 exactly, any s23^2', lambda a: (np.abs(a[:, 1]) < 1e-9)),
                  ('delta in [170,180] or [-180,-170]', lambda a: (np.abs(a[:, 1]) >= 170))):
        b = P[f(P)]
        if len(b) == 0:
            continue
        i = np.argmin(b[:, 2])
        print(f'    region {nm}: min Delta chi2 {b[i,2]-m0:.2f} at s23^2 {b[i,0]}, delta {b[i,1]}')
    key2 = 'T13/T12'
    Q = S[key2]; q0 = Q[:, 2].min()
    print(f'  projection "{key2}": columns x range [{Q[:,0].min():.4g},{Q[:,0].max():.4g}] y range [{Q[:,1].min():.4g},{Q[:,1].max():.4g}]')
    for (s13, s12) in ((0.02219, 0.308), (0.02215, 0.308), (0.02236, 0.310), (0.0217, 0.304)):
        v = interp2(Q, s13, s12)[0]
        print(f'    (s13^2 {s13}, s12^2 {s12}): Delta chi2 = {v - q0:.2f}')
