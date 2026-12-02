"""V1_f2_kinetic.py -- verifier V1, item 2 (finding F-2).

Independent derivation of the scalar kinetic normalisation of the spectral action for D = D_M (x) 1 + gamma5 (x) Phi.
D^2 = -(nabla^2 + E) with E = -1 (x) Phi^2 - i gamma^mu gamma5 (x) D_mu Phi (flat, gauge curvature dropped).
a4 contains (4 pi)^-2 (1/360) * 180 tr E^2 = (1/2)(4 pi)^-2 tr E^2, and Tr f(D^2/Lambda^2) ~ ... + f0 a4.
Claim to test: (1/2) tr E^2 = 2 Tr Phi^4 + 2 sum_mu Tr (D_mu Phi)^2 (no cross term), so
  kinetic = c4 Tr (D_mu Phi)^2 = 2 c4 K with K = (1/2) Tr (D_mu Phi)^2, quartic = c4 Tr Phi^4, c4 = 2 f0/16 pi^2.
Checks
 (1) explicit Euclidean gammas, random Hermitian Phi and four random Hermitian D_mu Phi on a 6-dim finite space;
 (2) the kinetic/quartic ratio is the same for every block of a structured D_F: Dirac block B (L <-> R), Majorana
     block H (R <-> R^c), and a 'Sigma-like' block inside B, i.e. the factor 2 c4 is sector-independent;
 (3) CONTROLS that must fail: gamma5 -> 1 (cross term survives / kinetic sign flips), and dropping the i.
 (4) Consequence: generalized eigenvalues of (Hess V, G) with G = Tr(dD)^2 (the record's K-convention) versus
     (Hess V, 2 c4 G) (spectral) on the record's rank-one cone point, one-family image of RA sec3b:
     V = c4 (32 u^2 + 8 u z^2 + 2 p2^2) - c2 (32 u + 2 z^2); shape path X = e4 e0^T + eps e1 e1^T.
"""
import numpy as np
rng = np.random.default_rng(20261030)

# Euclidean gamma matrices (chiral basis), {g_mu, g_nu} = 2 delta
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.])
Z2 = np.zeros((2, 2))
def blk(a, b, c, d): return np.block([[a, b], [c, d]])
g = [blk(Z2, -1j * s, 1j * s, Z2) for s in (sx, sy, sz)] + [blk(Z2, s0, s0, Z2)]
g5 = g[0] @ g[1] @ g[2] @ g[3]
for m in range(4):
    for n in range(4):
        assert np.allclose(g[m] @ g[n] + g[n] @ g[m], 2 * (m == n) * np.eye(4))
assert np.allclose(g5 @ g5, np.eye(4)) and np.allclose(g5, g5.conj().T)

def herm(n):
    a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return (a + a.conj().T) / 2

def trE2(Phi, dPhi, g5use=g5, ifac=1j):
    n = Phi.shape[0]
    E = -np.kron(np.eye(4), Phi @ Phi)
    for mu in range(4):
        E = E - ifac * np.kron(g[mu] @ g5use, dPhi[mu])
    return np.trace(E @ E).real

def report(label, Phi, dPhi, **kw):
    lhs = 0.5 * trE2(Phi, dPhi, **kw)
    q = np.trace(np.linalg.matrix_power(Phi, 4)).real
    k = sum(np.trace(d @ d).real for d in dPhi)
    # solve lhs = a q + b k by also evaluating with dPhi scaled (separates the two)
    lhs2 = 0.5 * trE2(Phi, [2 * d for d in dPhi], **kw)
    b = (lhs2 - lhs) / (3 * k)
    a = (lhs - b * k) / q
    return a, b, lhs

n = 6
Phi = herm(n); dPhi = [herm(n) for _ in range(4)]
a, b, _ = report('generic', Phi, dPhi)
print('(1) generic Hermitian Phi: (1/2) tr E^2 = %.12f Tr Phi^4 + %.12f Tr (dPhi)^2   [expect 2, 2]' % (a, b))
ok1 = abs(a - 2) < 1e-10 and abs(b - 2) < 1e-10
print('    PASS' if ok1 else '    FAIL')

# (2) structured D_F: basis (L, R, Rc, Lc) blocks of size 2: Dirac B: L<->R and Lc<->Rc ; Majorana H: R<->Rc
def DF(B, H):
    Zb = np.zeros((2, 2), complex)
    return np.block([[Zb, B, Zb, Zb],
                     [B.conj().T, Zb, H, Zb],
                     [Zb, H.conj().T, Zb, B.conj()],
                     [Zb, Zb, B.T, Zb]])
B0 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
H0 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); H0 = (H0 + H0.T) / 2
Phi = DF(B0, H0)
for lab, dB, dH in [('Dirac block only', 1, 0), ('Majorana block only', 0, 1), ('both', 1, 1)]:
    dPhi = []
    for mu in range(4):
        b_ = (rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))) * dB
        h_ = (rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))) * dH; h_ = (h_ + h_.T) / 2
        dPhi.append(DF(b_, h_))
    a, b, _ = report(lab, Phi, dPhi)
    G = sum(np.trace(d @ d).real for d in dPhi)
    print('(2) %-20s quartic coeff %.10f  kinetic coeff %.10f  (ratio %.10f; G = Tr(dD)^2 = %.4f)' % (lab, a, b, b / a, G))
# Sigma-like: a direction inside the Dirac block that is a product S (x) F of two fields: still a direction of dD
print('    (a Sigma direction S (x) F enters dD linearly inside B, so it is covered by "Dirac block only")')

# (3) controls
a, b, _ = report('ctrl', DF(B0, H0), [DF(rng.normal(size=(2, 2)) + 0j, np.zeros((2, 2))) for _ in range(4)], g5use=np.eye(4))
print('(3) CONTROL gamma5 -> 1: kinetic coeff %.6f (expect != 2: rejected)  ->  %s' % (b, 'FAILS as it must' if abs(b - 2) > 1e-3 else 'DID NOT FAIL'))
a, b, _ = report('ctrl', DF(B0, H0), [DF(rng.normal(size=(2, 2)) + 0j, np.zeros((2, 2))) for _ in range(4)], ifac=1.0)
print('    CONTROL drop the i: kinetic coeff %.6f (expect != 2: rejected)  ->  %s' % (b, 'FAILS as it must' if abs(b - 2) > 1e-3 else 'DID NOT FAIL'))

# (4) masses on the record's rank-one point, K-convention versus spectral normalisation, along the shape path
c2, c4 = 2.0, 1.0       # RA's illustrative values
def V_shape(eps):
    # X = e4 e0^T + eps e1 e1^T, phi = 0: z = 1 + eps^2, p2 = 1 + eps^4 (Q = X^* X diagonal (1, eps^2))
    z = 1 + eps ** 2; p2 = 1 + eps ** 4; u = 0.0
    return c4 * (32 * u * u + 8 * u * z * z + 2 * p2 * p2) - c2 * (32 * u + 2 * z * z)
h = 1e-4
Vpp = (V_shape(h) - 2 * V_shape(0) + V_shape(-h)) / h ** 2
# K = 2 z tr(dX^* dX) + 2 |tr X^* dX|^2 at unit rank one: dX = d eps e1 e1^T -> K = 2 deps^2 -> G = 4
Gm = 4.0
print('(4) shape path: V\'\' = %.6f (RA: -16 at c2=2,c4=1); K-metric G = %.1f' % (Vpp, Gm))
print('    K-convention mass^2 = V\'\'/G = %.6f (= -2 c2 = %.1f);  spectral (kinetic 2 c4 K) mass^2 = V\'\'/(2 c4 G) = %.6f (= -c2/c4)'
      % (Vpp / Gm, -2 * c2, Vpp / (2 * c4 * Gm)))
r4 = c2 / (2 * c4)
print('    at the stationary point r^4 = c2/(2 c4) = M_R^2 = %.3f: physical shape mass^2 = -2 M_R^2 = %.3f for any (c2, c4)'
      % (r4, -2 * r4))
for gval in (0.531,):
    c4s = 1.0 / (16 * gval ** 2)     # c4 = f0/8 pi^2 with g^2 = pi^2/(2 f0) (N_f = 3)
    print('    spectral c4 at g = %.3f (three families): %.4f -> the K-unit value understates |physical m^2| by the factor 2 c4: '
          'K-value -2c2 = %.3f M_R^2 vs physical -2 M_R^2 (ratio 2c4 = %.3f)' % (gval, c4s, -4 * c4s, 2 * c4s))
