"""P3 step 2 (named in PROTOCOL_P3 as the later physical-coefficient check; written after run 1).
One-loop torsion/determinant factors depend on the field only through its spin type and statistics: on L(3,1) every
twisted character (w or wbar) gives the same spectrum (DN R1 proof). So c_f = (twisted-component weight of its spin
type). Tie: one c_V for all gauge fields (absorbs the (g^2R)^{dimH/2} factor, since dim H = 21 - t_adj), one c_S for
all scalars; content E adds c_F for fermion-like reps if declared fermionic. Scan both spin assignments for E."""
import numpy as np
from scipy.optimize import linprog
import p3_run as R

GAUGE = ['(15,1,1)', '(1,3,1)', '(1,1,3)']


def tied_lp(groups, sign=1):
    others = [s for s in R.SECT if s != R.BII]
    A, b = [], []
    for s in others:
        dt = [sign * sum(R.t(f, *R.BII) - R.t(f, *s) for f in g) for g in groups]
        dv = sign * (R.LV[R.BII] - R.LV[s])
        A.append([-x for x in dt] + [1.0]); b.append(-dv)
    r = linprog(c=[0.0] * len(groups) + [-1.0], A_ub=A, b_ub=b, bounds=[(-1e6, 1e6)] * len(groups) + [(None, 1.0)],
                method='highs')
    return -r.fun, r.x


cases = {
    'P: gauge | scalars X_R, X_L, (1,2,2)': [GAUGE, ['X_R(4b,1,2)', 'X_L(4,2,1)', '(1,2,2)']],
    'P: gauge | X_R, X_L as fermions | (1,2,2) scalar': [GAUGE, ['X_R(4b,1,2)', 'X_L(4,2,1)'], ['(1,2,2)']],
    'E: gauge | all scalars': [GAUGE, ['X_R(4b,1,2)', 'X_L(4,2,1)', '(1,2,2)', '(15,2,2)', '(10,1,3)', '(6,1,1)']],
    'E: gauge | scalars (1,2,2),(15,2,2),(10,1,3),(6,1,1) | fermions X_R, X_L': [GAUGE, ['(1,2,2)', '(15,2,2)', '(10,1,3)', '(6,1,1)'], ['X_R(4b,1,2)', 'X_L(4,2,1)']],
}
for k, g in cases.items():
    dmax, x = tied_lp(g)
    dmin, _ = tied_lp(g, sign=-1)
    print('%-80s max delta %+.4e %s ; as minimiser %+.4e' % (k, dmax, ('c = %s' % np.round(x[:-1], 3)) if dmax > 1e-9 else '', dmin))
