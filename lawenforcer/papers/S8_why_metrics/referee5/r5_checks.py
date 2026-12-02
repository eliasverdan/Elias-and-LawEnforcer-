# Referee 5 of S8 (18 Nov 2026): small checks for the text added on 18 Nov.  Run: py -3.11 r5_checks.py > r5_checks_output.txt
import itertools, numpy as np
from fractions import Fraction as Fr
from collections import Counter

# ---- (1) the volume element of Cl(6,4), the Z_4 and the mass terms
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0])
def kron(*a):
    m = np.eye(1)
    for x in a: m = np.kron(m, x)
    return m
E = []
for k in range(5):
    E.append(kron(*([sz] * k + [sx] + [s0] * (4 - k)))); E.append(kron(*([sz] * k + [sy] + [s0] * (4 - k))))
G = E[:6] + [1j * g for g in E[6:]]                       # Cl(6,4): six squares +1, four squares -1
print('(1) signature of the generators:', [int(round((g @ g)[0, 0].real)) for g in G])
om6 = np.linalg.multi_dot(G[:6]); om4 = np.linalg.multi_dot(G[6:]); om = om6 @ om4
print('    omega_6^2 = -1:', np.allclose(om6 @ om6, -np.eye(32)), '  omega_4^2 = +1:', np.allclose(om4 @ om4, np.eye(32)),
      '  omega^2 = -1:', np.allclose(om @ om, -np.eye(32)))
print('    omega_6 is a product of six unit vectors of the positive block (in Spin(6)); omega_4 of four of the negative block (in Spin(4))')
print('    omega central in the even algebra:', all(np.allclose(om @ G[a] @ G[b], G[a] @ G[b] @ om) for a in range(10) for b in range(a)))
chi = kron(sz, sz, sz, sz, sz); P = np.diag(chi) > 0
omS = om[np.ix_(P, P)]
print('    omega on S+ :', 'scalar' if np.allclose(omS, omS[0, 0] * np.eye(16)) else 'NOT scalar', np.round(omS[0, 0], 6))
# mass terms: symmetric bilinears M with omega^T M omega = M ; omega = c*1 gives c^2 M = M
c = omS[0, 0]
print('    factor on every bilinear psi psi:', np.round(c * c, 6), ' -> number of invariant mass terms among 136:', 136 if abs(c * c - 1) < 1e-9 else 0)

# ---- (2) the eight frame-associated structures and the flux lemma
# real representations of SO(3): dimension 6 from spins {2+0, 1+1, 1+0+0+0, 0^6}; dimension 4 from {1+0, 0^4}
def planes(spins):                                        # rotation weights on the planes of the real representation
    w = []
    for j in spins: w += list(range(1, j + 1))
    return w
six = {'2+0': [2, 0], '1+1': [1, 1], '1+0^3': [1, 0, 0, 0], '0^6': [0] * 6}
four = {'1+0': [1, 0], '0^4': [0] * 4}
print('(2) structure (V6 | V4): class (a,b), a+b, spins of the 16 (weights of the rotation on S+)')
nflux = 0
for n6, s6 in six.items():
    for n4, s4 in four.items():
        w6 = planes(s6) + [0] * (3 - len(planes(s6))); w4 = planes(s4) + [0] * (2 - len(planes(s4)))
        a, b = sum(w6) % 2, sum(w4) % 2
        w = w6 + w4
        wts = Counter(sum(Fr(e * x, 2) for e, x in zip(eps, w)) for eps in itertools.product((1, -1), repeat=5)
                      if np.prod(eps) > 0)
        frac = {x % 1 for x in wts}
        ok = frac == {Fr((a + b) % 2, 2)}
        nflux += (a + b) % 2
        print(f'    {n6:6s} | {n4:4s}: ({a},{b})  a+b = {(a + b) % 2}   weights mod 1 = {sorted(frac)}   lemma holds: {ok}')
print('    structures with a+b odd (carry the flux coefficient):', nflux, 'of 8')

# ---- (3) the closure remark on SU(2) examples (multiplicities from J_3 weights)
def su2_content(plane_weights, n_trivial_planes, chirality=+1):
    w = list(plane_weights) + [Fr(0)] * n_trivial_planes
    wts = Counter()
    for eps in itertools.product((1, -1), repeat=len(w)):
        if np.prod(eps) == chirality: wts[sum(Fr(e) * Fr(x) / 2 for e, x in zip(eps, w))] += 1
    out = {}
    for j in sorted([x for x in wts if x >= 0], reverse=True):
        m = wts[j] - wts.get(j + 1, 0)
        if m: out[j] = m
    return out
def mass_term_for_all(content):                           # SU(2): every irreducible self-dual; half-integer spin is symplectic
    return all(m % 2 == 0 for j, m in content.items() if j.denominator == 2)
print('(3) S+(W) under SU(2); "full mass term" = nondegenerate invariant symmetric form exists')
ex = {'W1 = doublet (R^4), weights (1/2,1/2)': [Fr(1, 2), Fr(1, 2)],
      'W1 = spin1 + spin3 (R^10), weights (1,3,2,1,0)': [1, 3, 2, 1, 0],
      'W1 = adjoint x R^4 (vectors alone), weights (1,1,1,1,0,0)': [1, 1, 1, 1, 0, 0]}
for lab, w in ex.items():
    for m in (0, 1, 2, 5):
        cont = su2_content(w, m)
        dim = sum(int(2 * j + 1) * mu for j, mu in cont.items())
        print(f'    {lab:58s} m = {m}: dim {dim:5d}  content {{spin: mult}} = { {str(j): mu for j, mu in cont.items()} }  full mass term: {mass_term_for_all(cont)}')
