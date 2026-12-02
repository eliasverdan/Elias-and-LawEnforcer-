"""W3: the degeneracy and mirror checks of the mixed sector (first run inline on 6 Nov; saved as a file after the
referee read, S1). Uses the evaluator of w3_gravity.py (the part before its main block).
Checks: rank of the algebraic mixed form at chosen (tV, f^2), including the referee's degeneracy locus
(the line tV = -1/8 + f^2/32 and the plane f^2 = 12, in units M = 1); and Q(V-) = -Q(V+) term by term."""
import sys
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
src = open('w3_gravity.py', encoding='utf-8').read(); head = src.split('out = {}')[0]
ns = {}; exec(compile(head, 'w3g_head', 'exec'), ns)
Sector, quads, combine = ns['Sector'], ns['quads'], ns['combine']
pts = [(-0.125, 0.0), (-0.12, 0.0), (0.0, 0.0), (-0.125, 0.5), (-0.109375, 0.5), (-0.0625, 2.0), (-0.09375, 1.0),
       (0.3, 12.0), (-1.0, 12.0)]
for I, lab in ((4, 'V+'), (10, 'V-')):
    sec = Sector([('w', a, I, mu) for a in range(4) for mu in range(4)]); Q = quads(sec)
    for tV, f2 in pts:
        A = combine(Q, {'sP': -1.0, 'tV': tV, 'f2': f2})[:16, :16]; e = np.linalg.eigvalsh(A)
        print(f'{lab} tV = {tV:+.6f}, f2 = {f2:5.2f}: rank {int((np.abs(e) > 1e-9).sum())}/16, smallest |eigenvalue| {np.abs(e).min():.3e}')
sec_p = Sector([('w', a, 4, mu) for a in range(4) for mu in range(4)]); sec_m = Sector([('w', a, 10, mu) for a in range(4) for mu in range(4)])
Qp, Qm = quads(sec_p), quads(sec_m)
print('mirror Q(V-) = -Q(V+) per term (max |Q(V+) + Q(V-)|):', {k: float(np.abs(Qp[k] + Qm[k]).max()) for k in Qp})
