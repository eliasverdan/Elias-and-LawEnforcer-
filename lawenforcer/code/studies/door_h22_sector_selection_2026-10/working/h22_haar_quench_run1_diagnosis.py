"""h22_haar_quench_run1_diagnosis.py -- why run 1's grid column was biased (post hoc, 14 Oct 2026; referee M3).

Run 1 used an unshifted midpoint grid (k + 0.5)/N, N = 120, on the SU(4) torus. This script uses the classification
functions of h22_haar_quench.py (classify_killing, classify_chordal and vdm2 are unchanged since run 1) on every 7th
slice of that grid and counts exact ties (two classes at equal distance, to 1e-12), which argmin breaks towards the
lower class index; and it checks the theta -> -theta symmetry of the assignments (B <-> B^-1). The run-1 code itself
was edited in place for run 2, so run 1 is not reproducible from the present script; its log is kept.
Output: h22_haar_quench_run1_diagnosis_output.txt beside this file.
"""
import os
import sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import h22_haar_quench as H          # noqa: E402
import numpy as np                   # noqa: E402

N = 120
g = (np.arange(N) + 0.5) / N
conj = np.array([0, 2, 1, 3, 4])     # A, B, Binv, C, D under theta -> -theta
ties = viol = tot = 0
wtie = wtot = 0.0
for a in g[::7]:
    t2, t3 = np.meshgrid(g, g, indexing='ij')
    th3 = np.stack([np.full(t2.size, a), t2.ravel(), t3.ravel()], axis=1)
    th = np.concatenate([th3, -th3.sum(axis=1, keepdims=True)], axis=1)
    k1, d1 = H.classify_killing(th)
    k2, _ = H.classify_killing(-th)
    s = np.sort(d1, axis=1)
    tk = (s[:, 1] - s[:, 0]) < 1e-12
    w = H.vdm2(np.exp(2j * np.pi * th))
    ties += int(tk.sum())
    wtie += float(w[tk].sum())
    wtot += float(w.sum())
    viol += int((conj[k1] != k2).sum())
    tot += len(th)
lines = ['h22_haar_quench_run1_diagnosis.py (post hoc)',
         'grid points checked (every 7th slice of N = 120): %d' % tot,
         'exact ties (Killing metric): %d (%.2f %% of points; %.2f %% of the Haar weight on these slices)'
         % (ties, 100.0 * ties / tot, 100.0 * wtie / wtot),
         'theta -> -theta violations of the assignment: %d' % viol]
for l in lines:
    print(l)
with open(os.path.join(HERE, 'h22_haar_quench_run1_diagnosis_output.txt'), 'w', newline='\n', encoding='utf-8') as fh:
    fh.write('\n'.join(lines) + '\n')
