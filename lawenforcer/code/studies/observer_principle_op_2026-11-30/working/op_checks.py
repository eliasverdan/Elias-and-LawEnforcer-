"""Scoping OP (seed 2), small checks on the fibre at one point.  py -3.11 working/op_checks.py > working/op_checks_output.txt
V = Sym^2(R^4) (ten metric perturbations h at the Minkowski metric eta), DeWitt form
    G(h, k) = tr(eta^-1 h eta^-1 k) + lam tr(eta^-1 h) tr(eta^-1 k),  lam = -1/2   (signature (6,4)).
The Lorentz group acts by h -> L^T h L and preserves G: its image lies in SO(V, G) = SO(6,4).
An observer u = e_0 gives the Euclidean metric delta = eta + 2 u u and with it a majorant P of G (P G^-1 P = G), the
splitting V = V_+ + V_- and the Cartan involution theta(X) = -P^-1 X^T P of so(V, G).
Checks: (1) signature; (2) rotations lie in k, boosts in p (so changing observer is a non-compact rotation);
(3) the time reflection and the wedge reflection as involutions of V: are their eigenspaces the cones of G?
(4) the family of observer majorants is 3-dimensional inside the 24-dimensional space of all majorants;
(5) the boosted majorant grows like exp(4 eta): no invariant average over observers."""
import itertools, math
import numpy as np
from scipy.linalg import expm

np.set_printoptions(precision=4, suppress=True, linewidth=150)
eta = np.diag([-1.0, 1, 1, 1]); lam = -0.5
pairs = [(i, j) for i in range(4) for j in range(i, 4)]


def basis():
    B = []
    for (i, j) in pairs:
        h = np.zeros((4, 4))
        if i == j:
            h[i, i] = 1.0
        else:
            h[i, j] = h[j, i] = 1 / math.sqrt(2)
        B.append(h)
    return B


B = basis()                                   # orthonormal for the Frobenius (delta) inner product
ei = np.linalg.inv(eta)


def Gform(h, k):
    return np.trace(ei @ h @ ei @ k) + lam * np.trace(ei @ h) * np.trace(ei @ k)


G = np.array([[Gform(a, b) for b in B] for a in B])
w, U = np.linalg.eigh(G)
print('(1) DeWitt form at eta, lambda = -1/2: eigenvalues', w, ' signature (+,-) =', (int((w > 0).sum()), int((w < 0).sum())))
# majorant of the observer e_0: |G| in the delta-orthonormal basis (commutes with G, P G^-1 P = G)
P = U @ np.diag(np.abs(w)) @ U.T
print('    majorant P = |G|: P G^-1 P = G to', np.abs(P @ np.linalg.inv(G) @ P - G).max())
Vp = U[:, w > 0]; Vm = U[:, w < 0]


def content(vecs, name):
    print(f'    {name}: dimension {vecs.shape[1]}; weight on (h00, h0i, hij-traceless, spatial trace):', end=' ')
    for v in vecs.T:
        h = sum(c * b for c, b in zip(v, B))
        h00 = h[0, 0] ** 2; h0i = 2 * sum(h[0, i] ** 2 for i in (1, 2, 3))
        sp = h[1:, 1:]; tr = np.trace(sp); tl = sp - np.eye(3) * tr / 3
        print(f'[{h00:.2f} {h0i:.2f} {np.sum(tl ** 2):.2f} {tr ** 2 / 3:.2f}]', end=' ')
    print()


content(Vm, 'V_-'); content(Vp, 'V_+')


def rep(L):
    """matrix of h -> L^T h L in the basis B."""
    return np.array([[np.sum(b * (L.T @ c @ L)) for c in B] for b in B])


def gen(A):
    """derivative of rep(exp(t A)) at t = 0: h -> A^T h + h A."""
    return np.array([[np.sum(b * (A.T @ c + c @ A)) for c in B] for b in B])


def lor(i, j):
    A = np.zeros((4, 4))
    if i == 0:                                 # boost in direction j
        A[0, j] = A[j, 0] = 1.0
    else:                                      # rotation
        A[i, j] = 1.0; A[j, i] = -1.0
    return A


Pi = np.linalg.inv(P)
theta = lambda X: -Pi @ X.T @ P
print('\n(2) Lorentz generators inside so(6,4): part in k (theta-even) and in p (theta-odd), Frobenius norms')
for nm, (i, j) in (('rotation 12', (1, 2)), ('rotation 13', (1, 3)), ('rotation 23', (2, 3)), ('boost 1', (0, 1)),
                   ('boost 2', (0, 2)), ('boost 3', (0, 3))):
    X = gen(lor(i, j))
    assert np.abs(X.T @ G + G @ X).max() < 1e-12            # in so(V, G)
    Xk = 0.5 * (X + theta(X)); Xp = 0.5 * (X - theta(X))
    # where does the p part map: V_+ <-> V_-
    print(f'    {nm}: |k part| {np.linalg.norm(Xk):.4f}  |p part| {np.linalg.norm(Xp):.4f}')
dimp = Vp.shape[1] * Vm.shape[1]
print(f'    dim p = {dimp} (the (6,2,2)); the three boosts span {np.linalg.matrix_rank(np.array([(0.5 * (gen(lor(0, j)) - theta(gen(lor(0, j))))).ravel() for j in (1, 2, 3)]))} of them')

print('\n(3) reflections as involutions of V: signature of G on the -1 and +1 eigenspaces')
for nm, R in (('time reflection diag(-,+,+,+)', np.diag([-1.0, 1, 1, 1])), ('wedge reflection diag(-,-,+,+)', np.diag([-1.0, -1, 1, 1])),
              ('space reflection diag(+,-,-,-)', np.diag([1.0, -1, -1, -1])), ('one axis diag(+,-,+,+)', np.diag([1.0, -1, 1, 1]))):
    M = rep(R); ev, EV = np.linalg.eigh(0.5 * (M + M.T))
    out = []
    for s in (-1, 1):
        E = EV[:, np.abs(ev - s) < 1e-9]
        g = E.T @ G @ E; e2 = np.linalg.eigvalsh(g) if E.shape[1] else np.array([])
        out.append(f'{"odd" if s < 0 else "even"}: dim {E.shape[1]}, G signature ({int((e2 > 0).sum())},{int((e2 < 0).sum())})')
    isC = np.abs(M @ P - P @ M).max() < 1e-12 and False
    print(f'    {nm}: ' + '; '.join(out))
print('    a Cartan involution of the pair (V, G) needs: odd space = 4 dimensions, G negative definite on it.')

print('\n(4) observer majorants inside all majorants')
tang = []
for X in [gen(lor(i, j)) for (i, j) in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))]:
    tang.append((-(X.T @ P + P @ X)).ravel())             # d/dt of the majorant of the moved observer
print(f'    tangent directions of the Lorentz orbit of P: rank {np.linalg.matrix_rank(np.array(tang), tol=1e-9)} (of {dimp} for all majorants of G)')

print('\n(5) the boosted majorant: largest eigenvalue of P_eta = S^T P S, S = rep(boost(eta))^-1, against exp(4 eta)')
for e in (0.0, 0.5, 1.0, 2.0, 3.0, 4.0):
    S = np.linalg.inv(rep(expm(e * lor(0, 1))))
    Pe = S.T @ P @ S
    assert np.abs(Pe @ np.linalg.inv(G) @ Pe - G).max() < 1e-6 * np.abs(Pe).max() ** 2
    print(f'    eta {e:3.1f}: max eigenvalue {np.linalg.eigvalsh(Pe).max():12.3f}   exp(4 eta) {math.exp(4 * e):12.3f}   trace {np.trace(Pe):12.3f}')
print('    invariant measure on the observers (hyperboloid): sinh^2(eta) d eta ~ exp(2 eta)/4: the average of P_eta diverges like exp(6 eta).')
