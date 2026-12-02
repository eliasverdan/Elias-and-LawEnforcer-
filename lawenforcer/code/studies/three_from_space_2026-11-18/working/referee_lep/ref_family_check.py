# Referee, 19 Nov 2026. Independent check of the classes reported with NO charged-lepton solution in
# ref_family_output.txt / ref_family2_output.txt (the multi-start Newton search there could have missed solutions).
# Method: global minimisation (differential evolution, 3 seeds) of the squared log-mismatch of the two charged mass
# ratios over the direction of the three parameters. Minimum > 1e-6 => no real solution (numerical statement).
# Run: py -3.11 ref_family_check.py > ref_family_check_output.txt
import re, ast, sys
import numpy as np
from scipy.optimize import differential_evolution
from ref_family import make_basis, M_of, ME
t1, t2 = np.log(ME[0] / ME[1]), np.log(ME[1] / ME[2])
specs = []
for fn in ('ref_family_output.txt', 'ref_family2_output.txt'):
    for line in open(fn):
        m = re.search(r'class\s+\d+\s+spec (\([^)]*\)).*charged sols\s+0 ', line)
        if m:
            s = ast.literal_eval(m.group(1))
            if s not in specs: specs.append(s)
print('classes reported with no charged solution:', len(specs))
nbad = 0
for spec in specs:
    B = make_basis(spec)
    def f(x):
        # direction with a wide dynamic range: p_k = sign * 10^u_k
        p = np.array([np.sinh(x[0]), np.sinh(x[1]), np.sinh(x[2])])
        w = np.sort(np.abs(np.linalg.eigvalsh(M_of(B, p)))) + 1e-300
        return (np.log(w[0] / w[1]) - t1)**2 + (np.log(w[1] / w[2]) - t2)**2
    best = min(differential_evolution(f, [(-12, 12)] * 3, seed=s, tol=1e-14, atol=1e-16, popsize=40, maxiter=600, polish=True).fun for s in (1, 2, 3))
    flag = 'no solution confirmed' if best > 1e-6 else 'SOLUTION EXISTS: the family search MISSED it'
    nbad += best <= 1e-6
    print('  spec %s: global minimum of the mismatch %.3e  -> %s' % (spec, best, flag)); sys.stdout.flush()
print('classes where the family search missed a charged solution:', nbad)
