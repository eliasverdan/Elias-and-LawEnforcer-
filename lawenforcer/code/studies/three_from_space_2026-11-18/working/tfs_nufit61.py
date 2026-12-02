# 19 Nov 2026, main session. The ring texture's lepton predictions against the public NuFIT 6.1 Delta chi^2 tables
# (www.nu-fit.org, v6.1, normal ordering; files downloaded 19 Nov with the author's approval into nufit61_data/).
# Run from working/:  py -3.11 -I tfs_nufit61.py > tfs_nufit61_output.txt
# TByes = with the tabulated SK/IC atmospheric chi^2; TBoff = without.
# Uses the two-dimensional projections (each marginalised over the other parameters). Sums of two projections ignore
# the correlations between the two pairs; they are stated as approximations.
import lzma, os, numpy as np
from scipy.optimize import least_squares
here = os.path.dirname(os.path.abspath(__file__))
def load(tag):
    sec = {}; name = None
    with lzma.open(os.path.join(here, 'nufit61_data', f'v61.release-{tag}-NO.txt.xz'), 'rt') as f:
        for line in f:
            if line.startswith('#'):
                if 'projection' in line: name = line[1:].split('projection')[0].strip(); sec[name] = []
                continue
            if name and line.strip(): sec[name].append([float(x) for x in line.split()])
    return {k: np.array(v) for k, v in sec.items()}
def one_d(a):
    i = np.argmin(a[:, 1]); x0 = a[i, 0]; ok = a[a[:, 1] <= a[i, 1] + 1.0, 0]; ok3 = a[a[:, 1] <= a[i, 1] + 9.0, 0]
    return x0, ok.min(), ok.max(), ok3.min(), ok3.max(), a[i, 1]
def at(a, x, y):          # nearest grid point of a 2-D projection
    d = ((a[:, 0] - x) / np.ptp(a[:, 0]))**2 + ((a[:, 1] - y) / np.ptp(a[:, 1]))**2
    i = np.argmin(d); return a[i, 2], a[i, 0], a[i, 1]
def box_min(a, xlo, xhi, ylo, yhi):
    m = (a[:, 0] >= xlo) & (a[:, 0] <= xhi) & (a[:, 1] >= ylo) & (a[:, 1] <= yhi)
    b = a[m]; i = np.argmin(b[:, 2]); return b[i, 2], b[i, 0], b[i, 1]
# the real texture solution as a function of s12^2 (the surviving branch), independent re-solve
def T(a): return np.array([[a[2], a[1], a[0]], [a[1], a[0], 0.0], [a[0], 0.0, 0.0]])
def diag(M):
    w, W = np.linalg.eigh(M); o = np.argsort(np.abs(w)); return np.abs(w[o]), W[:, o]
We = diag(T([-0.026289, 0.190528, 1.0]))[1]
def real_solution(s12t, r):
    def g(x):
        m, W = diag(T([x[0], x[1], 1.0])); A = (We.T @ W)**2
        return [np.log(((m[1]**2 - m[0]**2) / (m[2]**2 - m[0]**2)) / r), A[0, 1] / (1 - A[0, 2]) - s12t]
    s = least_squares(g, [0.3245, -0.7279], xtol=1e-14, ftol=1e-14, gtol=1e-14)
    m, W = diag(T([s.x[0], s.x[1], 1.0])); A = (We.T @ W)**2
    return A[0, 2], A[1, 2] / (1 - A[0, 2]), float(np.sum(np.array(s.fun)**2))
for tag, label in (('TByes', 'WITH tabulated atmospheric data'), ('TBoff', 'WITHOUT tabulated atmospheric data')):
    S = load(tag)
    print('=' * 100); print('NuFIT 6.1, normal ordering,', label)
    print('  minimum Delta chi^2 in this file (0 means normal ordering is the global best fit): %.3f' % min(v[:, -1].min() for v in S.values()))
    for k in ('T12', 'T13', 'T23', 'DCP', 'DMS', 'DMA'):
        x0, lo, hi, lo3, hi3, m = one_d(S[k]); print(f'  {k}: best {x0:.5g}  1 sigma [{lo:.5g}, {hi:.5g}]  3 sigma [{lo3:.5g}, {hi3:.5g}]')
    dms = 10 ** one_d(S['DMS'])[0]; dma = one_d(S['DMA'])[0] * 1e-3; r = dms / dma
    print(f'  r = dm21/dm31 at best fit: {r:.5f}')
    d1 = S['DCP']; print('  one-dimensional Delta chi^2 at delta = 0: %.2f; at 180: %.2f; at -40: %.2f; at +40: %.2f' % tuple(
        d1[np.argmin(np.abs(((d1[:, 0] - t + 180) % 360) - 180)), 1] for t in (0, 180, -40, 40)))
    P = S['T23/DCP']; m0 = P[:, 2].min()
    v, x, y = at(P, 0.456, 0.0); print(f'  (s23^2, delta) projection, minimum {m0:.2f}; at the real solution (0.456, 0): {v - m0:.2f}  [grid point {x}, {y}]')
    for name, (xlo, xhi, ylo, yhi) in {'|delta| <= 20, s23^2 <= 0.50': (0.40, 0.50, -20, 20), '|delta| <= 40, s23^2 <= 0.47': (0.40, 0.47, -40, 40),
                                       '|delta| <= 40, s23^2 <= 0.44': (0.40, 0.44, -40, 40)}.items():
        v, x, y = box_min(P, xlo, xhi, ylo, yhi); print(f'  best point of the texture region {name}: Delta chi^2 {v - m0:.2f} at s23^2 {x}, delta {y}')
    v, x, y = box_min(P, 0.25, 0.75, 170, 180); print(f'  for comparison, best point with delta in [170, 180]: {v - m0:.2f} at s23^2 {x}')
    # the real texture: scan s12^2, sum of the (s13, s12) projection and the (s23, delta = 0) projection
    Q = S['T13/T12']; q0 = Q[:, 2].min(); best = None
    for s12 in np.arange(0.270, 0.3451, 0.001):
        s13, s23, err = real_solution(s12, r)
        if err > 1e-12: continue
        tot = (at(Q, s13, s12)[0] - q0) + (at(P, s23, 0.0)[0] - m0)
        if best is None or tot < best[0]: best = (tot, s12, s13, s23, at(Q, s13, s12)[0] - q0, at(P, s23, 0.0)[0] - m0)
    print('  REAL texture (delta = 0), best over s12^2: total Delta chi^2 %.2f at s12^2 %.3f -> s13^2 %.5f, s23^2 %.4f'
          '  [angles (s13,s12): %.2f; (s23, delta=0): %.2f]' % best)
    s13, s23, err = real_solution(one_d(S['T12'])[0], r)
    print('  at the best-fit s12^2 the real texture gives s13^2 %.5f (measured %.5f), s23^2 %.4f' % (s13, one_d(S['T13'])[0], s23))
