# kindex_hhat.py -- the second component of the stabiliser H^ = S(O(2) x O(4)) of an unoriented two-plane.
# 19 Nov 2026, sub-agent.  Run: py -3.11 kindex_hhat.py > kindex_hhat_output.txt
#
# Claim to be checked (used in the report to pass from Q4 to X = Gr_2(R^6)):
#   every element g of the non-identity component of H^ has eigenvalue +1 on the tangent space m = R^2 (x) R^4, so
#     (a) det(1 - g | m) = 0                      -> the Euler-graded character of the forms vanishes at g;
#     (b) the supertrace of g on the spinors S+ - S- of m vanishes   (|str|^2 = det(1 - g));
#     (c) trace(* g) on Lambda^4 m vanishes        -> the Hodge-graded (signature) character vanishes at g.
#   Hence for every H^-module E:  index_X(D x E) = (1/2) index_Q4(D x E|H0)   as K-characters.
# Expectation (pre-registered in kindex_main.py, same session): all three vanish to rounding.
import itertools, numpy as np
rng = np.random.default_rng(20261119)

def rand_skew(n):
    a = rng.normal(size=(n, n)); return a - a.T
def expm_skew(A):
    w, V = np.linalg.eigh(1j * A)                 # A = -i H
    return (V * np.exp(-1j * w)) @ V.conj().T
def rand_SO(n): return expm_skew(rand_skew(n)).real

# gamma matrices of Cl(8), Hermitian, 16 x 16
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0]).astype(complex)
def kron(*ms):
    out = np.eye(1)
    for m in ms: out = np.kron(out, m)
    return out
gam = []
for k in range(4):
    gam.append(kron(*([sz] * k + [sx] + [s0] * (3 - k))))
    gam.append(kron(*([sz] * k + [sy] + [s0] * (3 - k))))
G9 = kron(sz, sz, sz, sz)
for a in range(8):
    for b in range(8):
        assert np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * (a == b) * np.eye(16))
    assert np.allclose(G9 @ gam[a] + gam[a] @ G9, 0)
def spin_lift_exp(A):
    """lift of exp(A), A in so(8): exp( (1/4) A_ab gamma_a gamma_b )"""
    X = sum(0.25 * A[a, b] * gam[a] @ gam[b] for a in range(8) for b in range(8))
    w, V = np.linalg.eigh(1j * X)
    return (V * np.exp(-1j * w)) @ V.conj().T
# check the lift convention on a random element: U gamma_a U^-1 = gamma_b R_ba
A = rand_skew(8); R = expm_skew(A).real; U = spin_lift_exp(A)
err = max(np.abs(U @ gam[a] @ U.conj().T - sum(gam[b] * R[b, a] for b in range(8))).max() for a in range(8))
print('spin lift covers the rotation: max error %.1e' % err)
print('identity-component check |str_S(g)|^2 = det(1-g): %.6f vs %.6f' % (abs(np.trace(G9 @ U)) ** 2, np.linalg.det(np.eye(8) - R)))

# Lambda^4 of R^8 and the Hodge star
idx4 = list(itertools.combinations(range(8), 4))
def compound4(g):
    M = np.empty((70, 70))
    for i, I in enumerate(idx4):
        for j, J in enumerate(idx4):
            M[i, j] = np.linalg.det(g[np.ix_(I, J)])
    return M
def perm_sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]: s = -s
    return s
STAR = np.zeros((70, 70))
for j, J in enumerate(idx4):
    Jc = tuple(k for k in range(8) if k not in J)
    STAR[idx4.index(Jc), j] = perm_sign(J + Jc)
assert np.allclose(STAR @ STAR, np.eye(70))
R4 = compound4(R)
print('sanity: * commutes with Lambda^4 of a rotation: %.1e' % np.abs(STAR @ R4 - R4 @ STAR).max())

def embed(r2, s4):
    """action on m = R^2 (x) R^4 (basis e_i (x) f_j, index 4 i + j)"""
    return np.kron(r2, s4)
r0 = np.diag([1.0, -1.0]); s0_ = np.diag([1.0, 1.0, 1.0, -1.0])
g0 = embed(r0, s0_)                                         # a fixed element of the non-identity component
neg = [a for a in range(8) if g0[a, a] < 0]
assert len(neg) == 4
U0 = gam[neg[0]] @ gam[neg[1]] @ gam[neg[2]] @ gam[neg[3]]  # lift of g0: product of the four reflections
err = max(np.abs(U0 @ gam[a] @ np.linalg.inv(U0) - gam[a] * g0[a, a]).max() for a in range(8))
print('lift of the base element g0 of the second component: max error %.1e;  commutes with chirality: %s'
      % (err, np.allclose(U0 @ G9, G9 @ U0)))
print('det g0 on m = %+.0f (orientation preserved: X is orientable)' % np.linalg.det(g0))

print()
print('random elements g = g0 . h, h in SO(2) x SO(4)  (these exhaust the non-identity component)')
print('   min |eig - 1|     det(1-g|m)      |str_S(g)|      tr(* g | Lambda^4)    sum_k (-1)^k tr Lambda^k g')
worst = 0
for trial in range(12):
    a2 = rand_skew(2); a4 = rand_skew(4)
    A = np.kron(a2, np.eye(4)) + np.kron(np.eye(2), a4)      # Lie algebra of SO(2) x SO(4) on m
    h = expm_skew(A).real; g = g0 @ h
    assert np.allclose(h, embed(expm_skew(a2).real, expm_skew(a4).real))
    U = U0 @ spin_lift_exp(A)
    ev = np.linalg.eigvals(g)
    d = np.linalg.det(np.eye(8) - g); st = abs(np.trace(G9 @ U)); hs = np.trace(STAR @ compound4(g))
    eul = np.poly(g)                                         # characteristic polynomial; det(1 - g) = sum (-1)^k tr Lambda^k
    e = sum(eul)
    print('   %.2e        %+.2e       %.2e        %+.2e             %+.2e' % (np.abs(ev - 1).min(), d, st, hs, e))
    worst = max(worst, abs(d), st, abs(hs), abs(e))
print('largest value found: %.2e   -> all three graded characters vanish on the second component: %s' % (worst, worst < 1e-8))

print()
print('contrast, identity component (random h): the same three quantities are NOT zero')
for trial in range(3):
    a2 = rand_skew(2); a4 = rand_skew(4); A = np.kron(a2, np.eye(4)) + np.kron(np.eye(2), a4)
    h = expm_skew(A).real; U = spin_lift_exp(A)
    print('   det(1-h) = %+.4f   |str_S|^2 = %.4f   tr(* h | Lambda^4) = %+.4f' %
          (np.linalg.det(np.eye(8) - h), abs(np.trace(G9 @ U)) ** 2, np.trace(STAR @ compound4(h))))

print()
print('Stiefel-Whitney check that X is spin (hand formula, evaluated): T + gamma(x)gamma = 6 gamma;')
print('   w(6 gamma) = (1+w1+w2)^6 -> w1 = 0, w2 = 15 w1^2 = w1^2 (mod 2);  w(gamma(x)gamma) = (1+w1)^2 = 1 + w1^2')
print('   -> w1(T) = 0, w2(T) = w1^2 - w1^2 = 0: orientable and spin; pi_1 = Z2 gives two spin structures, which differ')
print('      by the flat line bundle det(gamma); twisting by it does not change any index below (same half-sum).')
