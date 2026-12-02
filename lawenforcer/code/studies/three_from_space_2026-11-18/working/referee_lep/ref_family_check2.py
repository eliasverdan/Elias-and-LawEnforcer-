# Referee, 19 Nov 2026. Control for ref_family_check.py: does the same global minimiser FIND the charged solution on
# textures known to have one (the ring texture and five other classes with solutions)? If not, its "no solution"
# statements are worthless. Run: py -3.11 ref_family_check2.py > ref_family_check2_output.txt
import numpy as np
from scipy.optimize import differential_evolution
from ref_family import make_basis, M_of, ME
t1, t2 = np.log(ME[0] / ME[1]), np.log(ME[1] / ME[2])
for spec in ((3, 2, 1, 1, 0, 0), (0, 0, 1, 2, 3, 1), (0, 1, 1, 0, 2, 3), (0, 1, 2, 2, 2, 3), (1, 0, 2, -1, 2, 3), (2, 0, 1, 1, 2, 3)):
    B = make_basis(spec)
    def f(x):
        p = np.sinh(np.array(x)); w = np.sort(np.abs(np.linalg.eigvalsh(M_of(B, p)))) + 1e-300
        return (np.log(w[0] / w[1]) - t1)**2 + (np.log(w[1] / w[2]) - t2)**2
    res = [differential_evolution(f, [(-12, 12)] * 3, seed=s, tol=1e-14, atol=1e-16, popsize=40, maxiter=600, polish=True).fun for s in (1, 2, 3)]
    print('  spec %s (has charged solutions): minima over 3 seeds %s -> %s' % (spec, np.array2string(np.array(res), precision=2), 'found' if min(res) < 1e-6 else 'CONTROL FAILS'))
