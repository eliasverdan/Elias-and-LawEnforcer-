"""Referee check 2 (REPORT_OP s.3 Q2 and Q5).  py -3.11 ref2_flows_reflections_average.py > ref2_flows_reflections_average_output.txt
Own construction: V = Sym^2(R^4) in the UNNORMALISED basis E_ii, E_ij + E_ji (not the report's orthonormal one), so every
statement below is made with the Gram matrix G and never assumes G^2 = 1.
(a) centralisers of single elements of so(6,4): the complex structures J_-, J_+, a boost, a rotation; exp(pi J_-).
(b) every reflection class of O(1,3) acting on V: dimension and G-signature of the odd space; is any a Cartan involution?
    The wedge reflection as a group element: is it the rotation by pi about the wedge axis, and does it lie in K?
(c) the boosted majorant: growth with rapidity, the eigenvalue pattern of a boost on V, the invariant average, and
    whether an average of two majorants is a majorant at all."""
import itertools, math
import numpy as np
from scipy.linalg import expm, null_space

np.set_printoptions(precision=4, suppress=True, linewidth=160)
eta = np.diag([-1.0, 1, 1, 1])
idx = [(i, i) for i in range(4)] + [(i, j) for i in range(4) for j in range(i + 1, 4)]
E = []
for (i, j) in idx:
    h = np.zeros((4, 4)); h[i, j] = h[j, i] = 1; E.append(h)
Emat = np.array([e.ravel() for e in E]).T                      # 16 x 10
Epinv = np.linalg.pinv(Emat)


def Gf(h, k):
    return np.trace(eta @ h @ eta @ k) - 0.5 * np.trace(eta @ h) * np.trace(eta @ k)


G = np.array([[Gf(a, b) for b in E] for a in E])
Gi = np.linalg.inv(G)


def sig(B):
    w = np.linalg.eigvalsh(0.5 * (B + B.T))
    return int((w > 1e-9).sum()), int((w < -1e-9).sum())


print('DeWitt form, lambda = -1/2, basis E_ii, E_ij+E_ji: signature', sig(G), ' det', round(np.linalg.det(G), 6))


def rep(L):
    """h -> L^T h L as a matrix on coefficient vectors."""
    return np.array([Epinv @ (L.T @ e @ L).ravel() for e in E]).T


def drep(A):
    return np.array([Epinv @ (A.T @ e + e @ A).ravel() for e in E]).T


# observer e_0: delta = eta + 2 u u = identity; majorant P(h,k) = tr(h k)
P = np.array([[np.trace(a @ b) for b in E] for a in E])
print('majorant of the observer e_0 (Frobenius norm): P G^-1 P - G =', np.abs(P @ Gi @ P - G).max(), ' positive:', sig(P))
S = Gi @ P                                                      # the involution of V: +1 on V_+, -1 on V_-
assert np.abs(S @ S - np.eye(10)).max() < 1e-12
ev, EV = np.linalg.eig(S)
Vm = EV[:, np.abs(ev + 1) < 1e-9].real; Vp = EV[:, np.abs(ev - 1) < 1e-9].real
print('V_-: dim', Vm.shape[1], 'G signature', sig(Vm.T @ G @ Vm), '; V_+: dim', Vp.shape[1], 'G signature', sig(Vp.T @ G @ Vp))
gvec = Epinv @ eta.ravel()
print('the conformal mode h = eta lies in V_-:', np.abs(S @ gvec + gvec).max() < 1e-12)


def so_basis():
    """basis of so(V,G): X with X^T G + G X = 0."""
    n = 10; rows = []
    for a in range(n):
        for b in range(a, n):
            r = np.zeros((n, n))
            # condition (X^T G + G X)[a,b] = 0 as a linear functional of X
            for c in range(n):
                r[c, a] += G[c, b]; r[c, b] += G[a, c]
            rows.append(r.ravel())
    ns = null_space(np.array(rows), rcond=1e-10)
    return [v.reshape(n, n) for v in ns.T]


SO = so_basis()
print('dim so(V,G) =', len(SO))


def centraliser(X):
    M = np.array([(B @ X - X @ B).ravel() for B in SO]).T
    ns = null_space(M, rcond=1e-9)
    C = [sum(c * B for c, B in zip(v, SO)) for v in ns.T]
    if not C:
        return 0, (0, 0), 0
    T = np.array([[np.trace(a @ b) for b in C] for a in C]); w = np.linalg.eigvalsh(0.5 * (T + T.T))
    centre = null_space(np.array([[(a @ b - b @ a).ravel() for b in C] for a in C]).transpose(0, 2, 1).reshape(-1, len(C)), rcond=1e-9).shape[1]
    return len(C), (int((w < -1e-9).sum()), int((w > 1e-9).sum())), centre


# complex structures on V_- and V_+ (G-orthonormal frames)
def onb(Vs, sgn):
    Q = Vs.copy(); out = []
    for v in Q.T:
        for o in out:
            v = v - sgn * (o @ G @ v) * o
        v = v / math.sqrt(sgn * (v @ G @ v)); out.append(v)
    return np.array(out).T


Om = onb(Vm, -1); Op = onb(Vp, +1)


def rot(O, a, b, sgn):
    """generator rotating O[:,a] into O[:,b] inside a G-definite subspace."""
    return sgn * (np.outer(O[:, b], O[:, a] @ G) - np.outer(O[:, a], O[:, b] @ G))


Jm = rot(Om, 0, 1, -1) + rot(Om, 2, 3, -1)
Jp = rot(Op, 0, 1, 1) + rot(Op, 2, 3, 1) + rot(Op, 4, 5, 1)
for X in (Jm, Jp):
    assert np.abs(X.T @ G + G @ X).max() < 1e-10
print('\n(a) centralisers in so(6,4): dimension, (compact, non-compact) directions, dimension of the centre')
print('    k = so(6)+so(4) would be: 21, (21, 0), centre 0')
K1 = drep(np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0.]]))
R23 = drep(np.array([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0.]]))
for nm, X in (('J_- (complex structure on V_-)', Jm), ('J_+ (complex structure on V_+)', Jp), ('J_+ + J_-', Jp + Jm),
              ('wedge boost rho(K_1) (the Bisognano-Wichmann flow)', K1), ('rotation rho(R_23)', R23)):
    d, cn, z = centraliser(X)
    print(f'    {nm:52s}: dim {d:2d}, (compact, non-compact) = {cn}, centre {z}')
rng = np.random.default_rng(7)
dims = []
for _ in range(200):
    X = sum(c * B for c, B in zip(rng.normal(size=45), SO))
    dims.append(centraliser(X)[0])
print('    200 random elements: centraliser dimensions', sorted(set(dims)), '(the rank is 5)')
g = expm(math.pi * Jm)
print('    exp(pi J_-) = the involution S = G^-1 P (+1 on V_+, -1 on V_-):', np.abs(g - S).max() < 1e-9,
      '; exp(pi J_+) = -S:', np.abs(expm(math.pi * Jp) + S).max() < 1e-9)
print('    [a centraliser always contains its own element in its centre; k has centre 0: no element has k as centraliser]')

print('\n(b) reflections of O(1,3) acting on V = Sym^2 (h -> R^T h R): odd space dim, G signature on odd / even')
seen = {}
for signs in itertools.product((1, -1), repeat=4):
    R = np.diag(signs).astype(float); M = rep(R)
    odd = null_space(M + np.eye(10)); even = null_space(M - np.eye(10))
    key = (odd.shape[1], sig(odd.T @ G @ odd) if odd.shape[1] else (0, 0), sig(even.T @ G @ even))
    seen.setdefault(key, []).append(signs)
for key, v in sorted(seen.items()):
    cartan = key[0] == 4 and key[1] == (0, 4)
    print(f'    odd dim {key[0]}, G on odd {key[1]}, G on even {key[2]}: Cartan involution: {cartan};  diag signs {v}')
Rw = np.diag([-1.0, -1, 1, 1]); Rrot = np.diag([1.0, 1, -1, -1])
print('    wedge reflection diag(-,-,+,+) acts on V exactly as the rotation by pi in the 2-3 plane diag(+,+,-,-):',
      np.abs(rep(Rw) - rep(Rrot)).max() < 1e-12)
print('    it commutes with S (lies in K = the stabiliser of the observer\'s involution):', np.abs(rep(Rw) @ S - S @ rep(Rw)).max() < 1e-12)
print('    time reflection diag(-,+,+,+): det on V =', round(np.linalg.det(rep(np.diag([-1.0, 1, 1, 1])))),
      '; on V_-: det', round(np.linalg.det(np.linalg.lstsq(Vm, rep(np.diag([-1.0, 1, 1, 1])) @ Vm, rcond=None)[0])),
      '(reverses the orientation of V_-: outside SO(6,4), it exchanges the two su(2) factors)')

print('\n(c) boosts')
ev = np.sort(np.linalg.eigvals(K1).real)
print('    eigenvalues of the boost generator rho(K_1) on V:', ev)
print('    rapidity, largest eigenvalue of the boosted majorant, exp(4 eta), ratio; trace/exp(4 eta)')
for e in (0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0):
    g = expm(e * K1); gi = np.linalg.inv(g)
    Pe = gi.T @ P @ gi
    assert np.abs(Pe @ Gi @ Pe - G).max() < 1e-6 * np.abs(Pe).max() ** 2
    # eigenvalues relative to the rest-frame majorant
    w = np.linalg.eigvals(np.linalg.inv(P) @ Pe).real
    print(f'    {e:3.1f}  {w.max():16.4f}  {math.exp(4 * e):16.4f}  {w.max() / math.exp(4 * e):.6f}   {w.sum() / math.exp(4 * e):.6f}')
print('    invariant measure on the hyperboloid: sinh^2(eta) d eta d Omega ~ exp(2 eta)/4, so the integrand grows as exp(6 eta).')
e = 1.0
g = expm(e * K1); gi = np.linalg.inv(g); Pa = gi.T @ P @ gi; Pb = g.T @ P @ g
Pavg = 0.5 * (Pa + Pb)
print('    average of the majorants of two observers (rapidity +1 and -1): defect of P G^-1 P = G:',
      f'{np.abs(Pavg @ Gi @ Pavg - G).max():.3f} (relative {np.abs(Pavg @ Gi @ Pavg - G).max() / np.abs(G).max():.3f})')
print('    => a linear average of majorants is not a majorant (the majorants are not a convex set); a weight over observers')
print('       defines an involution only through a centre of mass in the symmetric space, which is a point of the hyperboloid.')
