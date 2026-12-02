"""rc11_estimate.py -- second pass: REPORT sec. 10's registered asymptotic estimate, recomputed.
One class (4,1,j) + (4bar,1,j), N copies each, coupled to Delta_R; alphahat = (0,0,1).
cap = (c/3) 6c / (1/60 + 1/(2dN)), |b1_RR| = 584/3 + (4dcN/3)(c + 10/3), c = j(j+1), d = 4(2j+1).
Integer j needs N >= 2 (the spin-1 part of j x j is antisymmetric). Also checks the formulas against the referee's
exact b1 (rc_lib.exact_b) for a few (j, N).
Run:  python -u rc11_estimate.py > rc11_estimate_out.txt
"""
from fractions import Fraction as Fr

import rc_lib as L

fam = [(('4', 2, 1), 3), (('4b', 1, 2), 3)]
B0S = [(('10', 1, 3), 2), (('10b', 3, 1), 2), (('1', 2, 2), 2)]


def ratio(j2, N):
    j = Fr(j2, 2)
    c = j * (j + 1)
    d = 4 * (j2 + 1)
    cap = (c / 3) * 6 * c / (Fr(1, 60) + Fr(1, 2 * d * N))
    b = Fr(584, 3) + Fr(4 * d * N, 3) * c * (c + Fr(10, 3))
    return float(cap / b), b


for j2, N in ((3, 1), (5, 2), (8, 3)):         # formula for |b1_RR| against exact_b with the class added
    dR = j2 + 1
    b0, b1 = L.exact_b(fam + [(('4', 1, dR), N), (('4b', 1, dR), N)], B0S)
    print(f'check j = {j2}/2, N = {N}: formula |b1_RR| = {float(ratio(j2, N)[1]):.4f}, exact {float(-b1[("R", "R")]):.4f}')
for j2 in range(1, 16):
    Ns = range(1, 201) if j2 % 2 == 1 else range(2, 201)
    best = max((ratio(j2, N)[0], N) for N in Ns)
    print(f'spin {j2}/2: max ratio cap/|b1_RR| = {best[0]:.3f} at N = {best[1]}   (11.25/j = {11.25 / (j2 / 2):.2f})')
