"""Stage 3 (Krein lens) common definitions.
Copied (definitions only, no prints, no corpus import) from stage2/p1_graded.py, which re-implements the conventions of
SR/scripts/dynamics_model_III.py.  One-family H_F = 32 = particle(16) + antiparticle(16); inside each 16 the index is
4*colour + weak with weak slots (L1, L2, R1, R2); colour index 3 = lepton.  Sectors pL, pR, aL, aR.
Adds: J (antiparticle conjugation), the gradings gamma_F, chi_+, chi_-, the Lorentzian finite operator D_L = chi_- D_E.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

def kron(*a):
    out = np.array([[1.0+0j]])
    for x in a: out = np.kron(out, x)
    return out
def dag(A): return A.conj().T
def E(n, i, j):
    M = np.zeros((n, n), complex); M[i, j] = 1; return M

T = np.zeros((16, 8), complex)
for i in range(4):
    for a in range(2):
        T[4*i+2+a, 2*i+a] = 1

def composite(X):  # H_(ia),(jb) = X_(j a) X_(i b)   (index 2*i+a)
    H = np.zeros((8, 8), complex)
    for i in range(4):
        for a in range(2):
            for j in range(4):
                for b in range(2):
                    H[2*i+a, 2*j+b] = X[j, a]*X[i, b]
    return H

def DE(phi, H, phi15=None):
    """Euclidean one-family finite Dirac operator. phi: 2x2 colour-universal bidoublet (1,2,2);
    optional phi15: 4x4 (colour) x 2x2 (weak) array, general (1+15,2,2) Dirac block given as a 16x... map.
    H: 8x8 symmetric Majorana block on the R slots (colour x R-weak)."""
    h = np.block([[np.zeros((2, 2)), phi], [dag(phi), np.zeros((2, 2))]])
    A = kron(np.eye(4), h)
    if phi15 is not None:
        A = A + phi15
    M = T @ H @ T.T
    return np.block([[A, M], [dag(M), A.conj()]])

def sun(n):
    g = []
    for i in range(n):
        for j in range(i+1, n):
            g.append(E(n, i, j) - E(n, j, i)); g.append(1j*(E(n, i, j) + E(n, j, i)))
    for i in range(n-1):
        g.append(1j*(E(n, i, i) - E(n, i+1, i+1)))
    return g

def finitegen(c, l, r):
    p = kron(c, np.eye(4)) + kron(np.eye(4), np.block([[l, np.zeros((2, 2))], [np.zeros((2, 2)), r]]))
    return np.block([[p, np.zeros_like(p)], [np.zeros_like(p), p.conj()]])

Z2, Z4 = np.zeros((2, 2)), np.zeros((4, 4))
G4 = [finitegen(a, Z2, Z2) for a in sun(4)]
GL = [finitegen(Z4, a, Z2) for a in sun(2)]
GR = [finitegen(Z4, Z2, a) for a in sun(2)]
GALL = G4 + GL + GR

def sector_proj():
    out = {}
    for name, (blk, wk) in {'pL': (0, (0, 1)), 'pR': (0, (2, 3)), 'aL': (1, (0, 1)), 'aR': (1, (2, 3))}.items():
        v = np.zeros(32)
        for i in range(4):
            for w in wk:
                v[blk*16 + 4*i + w] = 1
        out[name] = np.diag(v).astype(complex)
    return out
SP = sector_proj()
NAMES = ['pL', 'pR', 'aL', 'aR']
def grading(w):
    return sum(w[k]*SP[n] for k, n in enumerate(NAMES))
GAMMA_F = grading((1, -1, -1, 1))
CHI_P = grading((1, 1, -1, -1))     # particle / antiparticle
CHI_M = grading((1, -1, 1, -1))     # L / R  (SO(4)_- chirality = Pin lift of R_n, reading A's eta_F)
ONE = np.eye(32, dtype=complex)

# antilinear J: J psi = C psi^*,  C swaps particle and antiparticle
Cswap = np.block([[np.zeros((16, 16)), np.eye(16)], [np.eye(16), np.zeros((16, 16))]]).astype(complex)
def J_conj(A):
    """J A J^{-1} for an operator A (J antilinear): C A^* C"""
    return Cswap @ A.conj() @ Cswap

def DL_from_DE(D):
    return CHI_M @ D

def cone_X(x, y):
    X = np.zeros((4, 2), complex); X[3, 0] = x; X[0, 1] = y; return X

def fit_shape(fun, rng, n=14):
    rows, vals = [], []
    for _ in range(n):
        x, y = rng.uniform(0.3, 1.4, 2)
        zz, d = x*x + y*y, x*x*y*y
        rows.append([zz**4, zz*zz*d, d*d]); vals.append(fun(x, y))
    sol, *_ = np.linalg.lstsq(np.array(rows), np.array(vals), rcond=None)
    res = np.max(np.abs(np.array(rows) @ sol - np.array(vals)))
    return sol, res

def fit_quad_shape(fun, rng, n=10):
    """fit f = c * z^2 on the cone slice (a2-type term); returns c and residual"""
    rows, vals = [], []
    for _ in range(n):
        x, y = rng.uniform(0.3, 1.4, 2)
        zz = x*x + y*y
        rows.append([zz**2]); vals.append(fun(x, y))
    sol, *_ = np.linalg.lstsq(np.array(rows), np.array(vals), rcond=None)
    res = np.max(np.abs(np.array(rows) @ sol - np.array(vals)))
    return sol[0], res

NU_R = 6   # H index of (colour 3 = lepton, R-weak 0 = up-type / nu_R)
def Hnu(w=1.0):
    return composite(cone_X(w, 0))
