"""SO(10) 126: map the convex hull of the achievable channel weights p = (p54, p1050, p4125, p2772) of H (x) H,
by maximising random linear functionals; then test candidate facet inequalities through the highest-weight vertex."""
import sys
import numpy as np
sys.path.insert(0, '.')
import c2_126_explore as m
from crossing import F_direct

rng = np.random.default_rng(77)
np.set_printoptions(precision=6, suppress=True, linewidth=160)
verts = []


def record(H, tag):
    p = m.pvec(H)
    F, M = F_direct(H, m.Ts)
    ev = np.sort(np.linalg.eigvalsh(M))[::-1]
    nz = ev[ev > 1e-6]
    vals, counts = np.unique(np.round(nz, 4), return_counts=True)
    spec = ', '.join(f'{c}x{v:g}' for v, c in sorted(zip(vals, counts), reverse=True))
    new = all(np.abs(p - q).max() > 2e-4 for q in verts)
    if new:
        verts.append(p)
    print(f'{tag}: p = {p}  F = {F:.5f}  unbroken = {45 - len(nz)}  spectrum: {spec}  {"NEW" if new else ""}', flush=True)


record(m.hw, 'hw')
dirs = [np.array(v, float) for v in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (-1, 0, 0, 0), (0, -1, 0, 0), (0, 0, -1, 0),
                                      (0, 0, 0, -1), (1, 1, 0, 0), (1, 0, 1, 0), (0, 1, 1, 0), (1, -1, 0, 0), (1, 0, -1, 0),
                                      (0, 1, -1, 0), (-1, -1, 0, 0), (-1, 0, -1, 0), (0, -1, -1, 0), (165, 21, -3, 45),
                                      (165, 21, -3, 0), (10, 1, -1.2, 0), (10, -1, -1.2, 0), (10, -1, -1, 0), (5, 1, -1, 0)]]
for _ in range(14):
    dirs.append(np.concatenate([rng.normal(size=3), [0.0]]))
for i, c in enumerate(dirs):
    res = m.maximise(c, nstart=3)
    record(res[0][1], f'dir {i:2d} c = {np.round(c, 3)} max = {res[0][0]:.6f} (ends {np.round([r[0] for r in res], 5)})')
print('\nDistinct extreme points found:')
V = np.array(verts)
print(V)
print('\nCandidate facets through hw:  p54 <= a p1050 + b p4125;  max over found points of p54 - a p1050 - b p4125:')
for a, b in [(0.2, 0.4), (0.1, 0.12), (0.1, 0.4), (0.2, 0.12), (0.12, 0.12), (0.1, 0.2), (0.15, 0.15)]:
    print(f'  a = {a}, b = {b}:  {np.max(V[:, 0] - a * V[:, 1] - b * V[:, 2]):+.6f}')
for a, b in [(0.1, 0.12), (0.12, 0.14), (0.15, 0.2), (0.1, 0.2), (0.2, 0.12)]:
    res = m.maximise(np.array([1.0, -a, -b, 0.0]), nstart=4, seeds=[m.hw])
    print(f'direct: max of p54 - {a} p1050 - {b} p4125 = {res[0][0]:+.8f}  at p = {m.pvec(res[0][1])}', flush=True)
