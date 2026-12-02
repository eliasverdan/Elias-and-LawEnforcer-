# 19 Nov 2026, main session. What the ring texture IS, in invariant terms (author: "check whether they point to
# anything"). Run: py -3.11 tfs_texture_form.py > tfs_texture_form_output.txt
# Claim checked: on a real three-dimensional space with the form g = P (anti-diagonal ones), of signature (2,1),
#   T(a) = a0 g + a1 (l (x) m + m (x) l) + a2 l (x) l,
# with l a NULL covector and m a unit covector orthogonal to it. So the texture is the metric plus the gauge directions
# l (.) xi with xi orthogonal to l. And g^-1 T(a) is one Jordan block with the single eigenvalue a0.
import numpy as np, sympy as sp
g = np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]], float)
print('signature of g (eigenvalues):', np.round(np.linalg.eigvalsh(g), 3))
l = np.array([1.0, 0, 0]); m = np.array([0, 1.0, 0]); n = np.array([0, 0, 1.0])      # covectors in the basis e1,e2,e3
gi = np.linalg.inv(g)
print('g^-1(l,l) =', l @ gi @ l, '  g^-1(l,m) =', l @ gi @ m, '  g^-1(m,m) =', m @ gi @ m, '  g^-1(l,n) =', l @ gi @ n)
rng = np.random.default_rng(0); ok = True
for _ in range(10):
    a = rng.normal(size=3)
    T = np.array([[a[2], a[1], a[0]], [a[1], a[0], 0], [a[0], 0, 0]])
    ok &= np.allclose(T, a[0] * g + a[1] * (np.outer(l, m) + np.outer(m, l)) + a[2] * np.outer(l, l))
print('T(a) = a0 g + a1 (l m + m l) + a2 l l :', bool(ok))
a0, a1, a2 = sp.symbols('a0 a1 a2')
L = sp.Matrix(gi.astype(int)) * sp.Matrix([[a2, a1, a0], [a1, a0, 0], [a0, 0, 0]])
P, J = L.jordan_form()
print('Jordan form of g^-1 T(a):'); sp.pprint(J)
# the gauge plane of l in Sym^2: l (.) xi, xi any covector (dimension 3); the texture uses xi = l and xi = m only
basis = {'l(.)l': np.outer(l, l) * 2, 'l(.)m': np.outer(l, m) + np.outer(m, l), 'l(.)n': np.outer(l, n) + np.outer(n, l)}
for k, h in basis.items():
    div = gi @ h @ gi @ l - 0.5 * np.trace(gi @ h) * (gi @ l)      # de Donder functional at l, as a vector
    print(f'{k}: trace {np.trace(gi @ h):+.0f}, de Donder at l: {np.round(div, 3)}')
print('texture = span{g, l(.)l, l(.)m} : the metric and the gauge directions l(.)xi with xi orthogonal to l')
