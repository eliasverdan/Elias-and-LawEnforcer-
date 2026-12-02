"""r_de1b_euler_ratio.py -- clean numerical companion to r_de1_takagi.py part (b) (31 Oct 2026).
The 6 x 6 Jacobian of (s1, s2, theta, psi, chi, alpha) -> H = U diag(s1, s2) U^T (U in U(2), Euler coordinates),
derivatives taken symbolically (sympy), evaluated numerically at random parameter points; prints
det J / [s1 s2 (s1^2 - s2^2) sin(theta) cos(theta)], which must be one constant.
Writes r_de1b_euler_ratio_output.txt.
"""
import os
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
s1, s2, th, ps, ch, al = sp.symbols('s1 s2 theta psi chi alpha', real=True)
U = sp.exp(sp.I * al) * sp.Matrix([[sp.exp(sp.I * ps) * sp.cos(th), sp.exp(sp.I * ch) * sp.sin(th)],
                                   [-sp.exp(-sp.I * ch) * sp.sin(th), sp.exp(-sp.I * ps) * sp.cos(th)]])
Hs = U * sp.diag(s1, s2) * U.T
params = [s1, s2, th, ps, ch, al]
entries = [Hs[0, 0], Hs[0, 1], Hs[1, 1]]
dfun = sp.lambdify(params, [[sp.diff(e, p) for p in params] for e in entries], 'numpy')
rng = np.random.default_rng(7311)
lines = []
for _ in range(8):
    v = [rng.uniform(0.2, 3), rng.uniform(0.2, 3), rng.uniform(0.05, 1.5), rng.uniform(0, 6.28), rng.uniform(0, 6.28),
         rng.uniform(0, 6.28)]
    d = np.array(dfun(*v), dtype=complex)                  # 3 x 6 complex
    J = np.vstack([d.real[0], d.imag[0], d.real[1], d.imag[1], d.real[2], d.imag[2]])
    ratio = np.linalg.det(J) / (v[0] * v[1] * (v[0] ** 2 - v[1] ** 2) * np.sin(v[2]) * np.cos(v[2]))
    lines.append(f'  s1 = {v[0]:.3f}, s2 = {v[1]:.3f}, theta = {v[2]:.3f}: det J / [s1 s2 (s1^2 - s2^2) sin cos] = {ratio:.12f}')
lines.append('  (coordinates Re H11, Im H11, Re H12, Im H12, Re H22, Im H22; constant ratio => density in (s1, s2) ~ '
             's1 s2 |s1^2 - s2^2|, i.e. ~ |x1 - x2| in x = s^2)')
out = '=== n = 2, Euler coordinates of U(2): Jacobian ratio\n' + '\n'.join(lines) + '\n'
open(os.path.join(HERE, 'r_de1b_euler_ratio_output.txt'), 'w', encoding='utf-8').write(out)
print(out)
