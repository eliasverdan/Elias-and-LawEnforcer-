# Referee A, script 3. Cl(10) built explicitly; the Weyl 16; so(6)+so(4) (compact) and the 24 mixed generators.
# so(6,4) in the 16 = real span of { S_ij (both indices in 1..6 or both in 7..10), i S_ij (mixed) }, S_ij = [g_i,g_j]/4.
# Tests: (1) X = g7 g8 g9 g10 on the 16; (2) which U = diag(e^{i alpha} on X=+1, e^{i beta} on X=-1) normalise
# so(6,4), so(10), and the compact subalgebra alone; (3) the commutant of the compact algebra (so that diag phases are
# ALL unitaries commuting with Pati-Salam); (4) the 0.866.
import numpy as np, itertools
from math import pi
np.set_printoptions(linewidth=150, precision=4, suppress=True)
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0]).astype(complex)
def kron(*a):
    out = np.eye(1)
    for m in a: out = np.kron(out, m)
    return out
gam = []
for k in range(5):
    gam.append(kron(*([sz] * k + [sx] + [s0] * (4 - k))))
    gam.append(kron(*([sz] * k + [sy] + [s0] * (4 - k))))
for i in range(10):
    for j in range(10):
        assert np.allclose(gam[i] @ gam[j] + gam[j] @ gam[i], 2 * (i == j) * np.eye(32))
chir = np.eye(32, dtype=complex)
for g in gam: chir = chir @ g
chir = chir * (1j) ** 5 * (-1)        # make it Hermitian with eigenvalues +-1 (phase fixed below)
ev = np.linalg.eigvals(chir)
if not np.allclose(np.abs(ev.imag), 0, atol=1e-9): chir = chir * 1j
w, v = np.linalg.eigh((chir + chir.conj().T) / 2)
P16 = v[:, w > 0]                     # 32 x 16
assert P16.shape == (32, 16)
def r16(M): return P16.conj().T @ M @ P16
S = {}
for i in range(10):
    for j in range(i + 1, 10):
        S[(i, j)] = r16((gam[i] @ gam[j] - gam[j] @ gam[i]) / 4)
comp = [S[k] for k in S if (k[0] < 6) == (k[1] < 6)]
mixed = [S[k] for k in S if (k[0] < 6) != (k[1] < 6)]
assert len(comp) == 21 and len(mixed) == 24
so64 = comp + [1j * m for m in mixed]
so10 = comp + mixed
X = r16(gam[6] @ gam[7] @ gam[8] @ gam[9])
print('X = g7 g8 g9 g10 on the 16: Hermitian %s ; eigenvalues %s' % (np.allclose(X, X.conj().T),
      dict(zip(*np.unique(np.round(np.linalg.eigvalsh(X)).astype(int), return_counts=True)))))
print('max |[X, compact]| = %.1e ; max |{X, mixed}| = %.1e' % (max(np.abs(X @ T - T @ X).max() for T in comp),
                                                              max(np.abs(X @ T + T @ X).max() for T in mixed)))
# commutant of the compact algebra on the 16
rows = []
for T in comp:
    rows.append(np.kron(T, np.eye(16)) - np.kron(np.eye(16), T.T))
sv = np.linalg.svd(np.vstack(rows), compute_uv=False)
print('dimension of the commutant of so(6)+so(4) on the 16: %d  (so every unitary commuting with Pati-Salam is'
      ' diag(e^{i alpha}, e^{i beta}) on the two X-eigenspaces)' % int((sv < 1e-9).sum()))
Pp = (np.eye(16) + X) / 2; Pm = (np.eye(16) - X) / 2
# Casimirs to label the halves
C6 = -sum(S[k] @ S[k] for k in S if k[1] < 6)
suL = None
print('so(6) Casimir on X=+1: %s ; on X=-1: %s' % (np.unique(np.round(np.linalg.eigvalsh(Pp @ C6 @ Pp), 6))[-1:],
                                                   np.unique(np.round(np.linalg.eigvalsh(Pm @ C6 @ Pm), 6))[-1:]))

def real_span_residual(basis, M):
    """relative distance of M from the REAL span of basis (Frobenius)."""
    Bm = np.array([np.concatenate([b.real.ravel(), b.imag.ravel()]) for b in basis]).T
    y = np.concatenate([M.real.ravel(), M.imag.ravel()])
    c, *_ = np.linalg.lstsq(Bm, y, rcond=None)
    return np.linalg.norm(Bm @ c - y) / np.linalg.norm(y)

def worst(basis, U, test):
    Ui = U.conj().T
    return max(real_span_residual(basis, U @ T @ Ui) for T in test)

def U(al, be): return np.exp(1j * al) * Pp + np.exp(1j * be) * Pm

print()
print('NORMALISER TEST: worst relative residual of U T U^-1 from the real span, over T in the stated set.')
print('   (alpha, beta)            | so(6,4): boosts | so(6,4): all 45 | so(10): all 45 | compact only (21) | |sin(alpha-beta)|')
cases = [('(2pi/3, 2pi/3) uniform Z3', 2 * pi / 3, 2 * pi / 3), ('(2pi/3,-2pi/3) X-type Z3', 2 * pi / 3, -2 * pi / 3),
         ('(pi/2, -pi/2) SU(4) centre', pi / 2, -pi / 2), ('(pi, 0) SU(2)_L centre', pi, 0.0), ('(0, pi) SU(2)_R centre', 0.0, pi),
         ('(2pi/3, 0) class (1,0)', 2 * pi / 3, 0.0), ('(0, 2pi/3) class (0,1)', 0.0, 2 * pi / 3),
         ('(pi/6, -pi/6) X/12 gen.', pi / 6, -pi / 6), ('(pi/4, -pi/4)', pi / 4, -pi / 4), ('(2pi/9, 2pi/9) uniform Z9', 2 * pi / 9, 2 * pi / 9),
         ('(pi/3, 4pi/3) uniform x cL', pi / 3, 4 * pi / 3), ('(0.37, 1.91) generic', 0.37, 1.91)]
for nm, al, be in cases:
    u = U(al, be)
    print('   %-26s | %.3f | %.3f | %.3f | %.1e | %.3f' % (nm, worst(so64, u, so64[21:]), worst(so64, u, so64),
                                                           worst(so10, u, so10), worst(comp, u, comp), abs(np.sin(al - be))))
print()
print('GRID: alpha, beta in (2 pi/24) Z (576 points). Normalising (residual < 1e-9) iff alpha - beta in pi Z ?')
ok = True; nnorm = 0
for a in range(24):
    for b in range(24):
        al, be = 2 * pi * a / 24, 2 * pi * b / 24
        res = worst(so64, U(al, be), so64[21:])
        norm = res < 1e-9
        nnorm += norm
        if norm != ((a - b) % 12 == 0): ok = False
        if abs(res - abs(np.sin(al - be))) > 1e-9: ok = False
print('   claim holds on the grid, and residual = |sin(alpha-beta)| everywhere: %s ; normalising points: %d (= 24 x 2)' % (ok, nnorm))
print('   order-3 points (alpha, beta in (2pi/3)Z) that normalise:',
      [(a, b) for a in range(3) for b in range(3) if worst(so64, U(2 * pi * a / 3, 2 * pi * b / 3), so64[21:]) < 1e-9])
print()
u = U(2 * pi / 3, 2 * pi / 3)
print('The uniform Z3 is the scalar exp(2 pi i/3) 1_16: |U - w 1| = %.1e ; it commutes with EVERY operator on the 16,' %
      np.abs(u - np.exp(2j * pi / 3) * np.eye(16)).max())
print('so it normalises every subalgebra of gl(16,C): so(6,4), so(10), su(16), anything. Its conjugation action is trivial.')
print()
print('0.866: residual at the X-type Z3 with 20 random Pati-Salam twists g U T U^-1 g^-1:')
rng = np.random.default_rng(7)
from numpy.linalg import matrix_power
def expm(A):
    w, v = np.linalg.eig(A); return v @ np.diag(np.exp(w)) @ np.linalg.inv(v)
vals = []
for t in range(20):
    g = expm(sum(rng.normal() * T for T in comp))
    u = g @ U(2 * pi / 3, -2 * pi / 3)
    vals.append(worst(so64, u, so64[21:]))
print('   min %.4f max %.4f   (sin(4 pi/3) = %.4f)' % (min(vals), max(vals), abs(np.sin(4 * pi / 3))))
