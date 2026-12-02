"""Referee: O(248) boundary numbers with the correct conversion (ref_fg.py printed b_k with a wrong power of 16 pi^2;
this script supersedes that part). d lambda_N/dt = sum_j 2 c_j 6^j/(16pi^2)^j lambda_N^(j+1), g = 6 lambda_N."""
import sys, math
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import quad
sys.path.append(r'..\..\glw')
import glw_lib as WL
K16 = 16 * math.pi ** 2
for n in (128, 248):
    c = WL.on_coeffs(n)
    b = [2 * c[j] * 6 ** (j + 1) / K16 ** (j + 1) for j in range(5)]
    print(f'n = {n}: b_k {[round(x, 6) for x in b]}')
    for k in range(1, 6):
        rts = np.roots(np.array(b[:k][::-1])) if k > 1 else []
        pos = sorted(r.real for r in rts if abs(r.imag) < 1e-12 and r.real > 0)
        T = None
        if not pos:
            f = lambda x: 1 / sum(b[j] * x ** (j + 2) for j in range(k))
            T = quad(f, 1.0, 50.0, limit=200)[0] + quad(lambda y: f(1 / y) / y ** 2, 1e-12, 1 / 50, limit=200)[0]
        print(f'   {k} loops: UV fixed points {[round(float(x), 4) for x in pos]}; T(inf -> 1) {None if T is None else round(T, 4)} e-fold')
    print(f'   relative size at lambda_N = 1: {[round(b[j] / b[0], 4) for j in range(5)]}; at 0.5: {[round(b[j] * 0.5 ** j / b[0], 4) for j in range(5)]}')
    print(f'   leading large n: T = 8 pi^2/n = {8 * math.pi ** 2 / n:.4f}')
