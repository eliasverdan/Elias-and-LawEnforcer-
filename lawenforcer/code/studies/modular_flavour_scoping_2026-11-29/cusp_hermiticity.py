"""cusp_hermiticity.py -- near the cusp, are the light states of M_d and M_e still 'Hermitian-like' (left and right singular
vectors coinciding up to a phase, as for a Hermitian matrix, where Test SR0's no-go applies)? For random W4 (no tilde)
points binned by Im tau: median of 1 - |<u_i, conj(v_i)>|-type overlap for the lightest state, and |thetabar|.
Convention: M = U diag(s) V^dag; for Hermitian M, |<u_i, v_i>| = 1."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / 'scripts'))
import ty_common as T
import mf_common as M
import numpy as np
rng = np.random.default_rng(29)
m = M.ModelMF(form='W4', tilde=False)
def defect(A):
    U, s, Vh = np.linalg.svd(A)
    V = Vh.conj().T
    return 1 - abs(np.vdot(U[:, 2], V[:, 2])), 1 - abs(np.vdot(U[:, 0], V[:, 0]))   # lightest, heaviest
rows = []
for _ in range(4000):
    x = M.start(m, rng)
    mm = m.matrices(x)
    dl, dh = defect(mm['Md'])
    el, eh = defect(mm['Me'])
    rows.append((x[m.i_tau + 1], abs(mm['thbar']), dl, el, dh))
a = np.array(rows)
for lo, hi in ((0.5, 1.0), (1.0, 2.0), (2.0, 3.0), (3.0, 4.0)):
    s = a[(a[:, 0] >= lo) & (a[:, 0] < hi)]
    print('Im tau [%.1f,%.1f): n=%4d median|thetabar| %.1e ; light-state L/R defect: M_d %.2e, M_e %.2e ; heavy-state M_d %.1e'
          % (lo, hi, len(s), np.median(s[:, 1]), np.median(s[:, 2]), np.median(s[:, 3]), np.median(s[:, 4])))
