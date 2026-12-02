"""r5_constant_twist_fields.py -- informative referee checks (one-dimensional finite space, gamma_F = +1, H = 0):
(i) the exact A1 potential of a constant twist scalar S = s and of a constant twisted vector X_1 = y (the unscanned
    Lorentz-violating side branch), V = int d^4xi [tr f(D^2) - tr f(xi^2)], positive overall constants dropped;
(ii) which twisted-vector components enter the A4 operator K = P_-R R D P_R (R = gamma^4).
Run: python r5_constant_twist_fields.py > r5_constant_twist_fields_output.txt
"""
import numpy as np
from r_common import GAM, G5, I4, FCUT

rng = np.random.default_rng(777005)


def slash(x):
    return sum(x[m] * GAM[m] for m in range(4))


# eigenvalue formulas, checked on random momenta
ok_s, ok_y = True, True
for _ in range(5):
    xi = rng.normal(size=4); s, y = 0.7, 1.3
    ev = np.sort(np.linalg.eigvalsh((slash(xi) + s * I4) @ (slash(xi) + s * I4)))
    pr = np.sort([(np.linalg.norm(xi) + s) ** 2] * 2 + [(np.linalg.norm(xi) - s) ** 2] * 2)
    ok_s &= np.allclose(ev, pr)
    Dy = slash(xi) - 1j * y * GAM[0] @ G5
    ev = np.sort(np.linalg.eigvalsh(Dy @ Dy))
    perp = np.linalg.norm(xi[1:])
    pr = np.sort([xi[0] ** 2 + (perp + y) ** 2] * 2 + [xi[0] ** 2 + (perp - y) ** 2] * 2)
    ok_y &= np.allclose(ev, pr)
print(f'eigenvalues: (slash xi + s)^2 -> (|xi| +- s)^2: {ok_s}; (slash xi - i y gamma^1 gamma5)^2 -> xi_1^2 + (|xi_perp| +- y)^2: {ok_y}')

r = np.linspace(0, 14, 7001)[1:]
x1 = np.linspace(-9, 9, 1801)
RR, XX = np.meshgrid(r, x1, indexing='ij')
for name in ('exp', 'pow3'):
    f = FCUT[name]
    rowS, rowY = [], []
    for amp in (0.1, 0.3, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0):
        VS = np.trapezoid(2 * np.pi ** 2 * r ** 3 * 2 * (f((r + amp) ** 2) + f((r - amp) ** 2) - 2 * f(r ** 2)), r)
        integ = 4 * np.pi * RR ** 2 * 2 * (f(XX ** 2 + (RR + amp) ** 2) + f(XX ** 2 + (RR - amp) ** 2) - 2 * f(XX ** 2 + RR ** 2))
        VY = np.trapezoid(np.trapezoid(integ, x1, axis=1), r)
        rowS.append(VS); rowY.append(VY)
    print(f'[{name}] constant S = s:   V(s) at s = 0.1..5: {[f"{v:+.3e}" for v in rowS]}')
    print(f'[{name}] constant X_1 = y: V(y) at y = 0.1..5: {[f"{v:+.3e}" for v in rowY]}')

# (ii) A4: which components survive the compression P_-R R (.) P_R with R = gamma^4
R = GAM[3]
PR, PmR = (I4 + R) / 2, (I4 - R) / 2
for lab, op in [('xi_4 gamma^4 (time momentum)', GAM[3]), ('xi_1 gamma^1 (spatial momentum)', GAM[0]),
                ('S (spin scalar)', I4), ('gamma5 P', G5), ('-i gamma^4 gamma5 X_4 (twisted vector, time comp.)', -1j * GAM[3] @ G5),
                ('-i gamma^1 gamma5 X_1 (twisted vector, spatial comp.)', -1j * GAM[0] @ G5),
                ('-i gamma^1 A_1 (ordinary gauge field, spatial)', -1j * GAM[0]), ('-i gamma^4 A_4 (ordinary gauge field, time)', -1j * GAM[3])]:
    K = PmR @ R @ op @ PR
    print(f'  A4 compression keeps {lab:52s}: {np.linalg.norm(K) > 1e-12}')
