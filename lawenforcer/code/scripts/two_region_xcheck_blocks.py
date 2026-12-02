"""xcheck helpers: per-mode block reductions (exact symmetry reductions), PS generators, the tangential F^2 weight
for the smooth step.  Definitions only.

Symmetry reductions [proved in the report, checked numerically in two_region_xcheck_phys1.py, section A]:
  * P_b: the 1D problem is invariant under U(8) acting as U (x) 1_{L/R} on particles and conj on antiparticles,
    H -> U H U^T.  By Takagi, H = U diag(sigma) U^T, so I(H) = sum_{i=1..8} w_b(sigma_i) with the 4x4 block
    (pL, pR, aL, aR):  D_in = nu(0, sigma),  P_b -> nu(1, 0).
  * P_a, P_c: invariant under O(8) (U U^T = 1).  For REAL symmetric H = O diag(mu) O^T:
    I(H) = sum_i w(mu_i) with D_in = nu(0, mu), P_a -> nu(0, 1), P_c -> nu(1, 1).
  nu(m, M) = [[0,m,0,0],[m,0,0,M],[0,0,0,m],[0,M,m,0]]  (Dirac m on pL-pR and aL-aR, Majorana M on pR-aR).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[2]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
sys.path.insert(0, str(_REPO / "code/scripts"))
import numpy as np
from math import gamma, pi, sqrt
from two_region_xcheck_engine import *

def nu(m, Mj):
    return np.array([[0, m, 0, 0], [m, 0, 0, Mj], [0, 0, 0, m], [0, Mj, m, 0]], complex)

PBLK = {'P_a': nu(0, 1.0), 'P_b': nu(1.0, 0), 'P_c': nu(1.0, 1.0)}
P32 = {'P_a': P_A, 'P_b': P_B, 'P_c': P_C}

# ---- tangential F^2 weight for general f:  Psi_f(y) = Phi_f''(y) = -(2/sqrt(pi)) Int_0^inf f'(v^2 + y) dv  (> 0)
_gx, _gw = np.polynomial.legendre.leggauss(400)
def psi_smooth(y, eps=EPS_SS, mu=1.0):
    y = complex(y)
    Vmax = np.sqrt(max(mu - y.real, 0.0) + 60*eps) + 0.5
    v = 0.5*Vmax*(_gx + 1.0); wv = 0.5*Vmax*_gw
    a = (v*v + y - mu)/eps
    ar = np.clip(a.real, -700, 700)
    ea = np.exp(ar)*np.exp(1j*a.imag)
    fp = np.where(a.real > 700, 0.0, -(1.0/eps)*ea/(1.0 + ea)**2)
    return -(2.0/np.sqrt(pi))*np.sum(wv*fp)

def interface_value(Din, P, var, M, t, cutoff='heat', weights=None, fine=False):
    """I for D_in -> (O1: D_in + M P | O2: M P); M = np.inf uses the analytic bag limit (variant-independent)."""
    if np.isinf(M):
        obj = InterfaceInf(Din, P, weights=weights)
    else:
        Dout = Din + M*P if var == 'O1' else M*P
        obj = Interface(Din, Dout, weights=weights)
    if cutoff == 'heat':
        r = heat_parabola(obj, t, 0.6, 20) if fine else heat_parabola(obj, t)
    elif cutoff == 'smooth':
        r = strip_contour(obj, t, phi_smooth, h=0.10, panel=0.025, ng=20) if fine else strip_contour(obj, t, phi_smooth, h=0.15, panel=0.05)
    elif cutoff == 'smoothF2':
        r = strip_contour(obj, t, psi_smooth, h=0.15, panel=0.05)
    else:
        raise ValueError(cutoff)
    return r[0] if weights is not None else r[0][0]

_cache = {}
def block_value(Pname, mu, var, M, t, cutoff='heat'):
    """per-mode block value w_P(mu) (see module docstring)."""
    key = (Pname, round(float(np.real(mu)), 14), round(float(np.imag(mu)), 14), var, M, t, cutoff)
    if key not in _cache:
        _cache[key] = interface_value(nu(0, mu), PBLK[Pname], var, M, t, cutoff)
    return _cache[key]

def block_sum(Pname, mus, var, M, t, cutoff='heat', nmodes=8):
    mus = list(mus) + [0.0]*(nmodes - len(mus))
    return sum(block_value(Pname, m, var, M, t, cutoff) for m in mus)

def cone_modes(delta, signed=True):
    """cone delta-family with x^2+y^2 = 1: eigenvalues of the real H (signed) or Takagi values (unsigned)."""
    s = sqrt(max(0.0, 1 - 4*delta)); x2 = (1 + s)/2; y2 = (1 - s)/2; xy = sqrt(x2*y2)
    return [x2, y2, xy, -xy] if signed else [x2, y2, xy, xy]

# ---- Pati-Salam generators on H_F (particle T, antiparticle -conj(T))
def gellmann(n):
    L = []
    for j in range(n):
        for k in range(j + 1, n):
            A = np.zeros((n, n), complex); A[j, k] = A[k, j] = 1; L.append(('S%d%d' % (j, k), A))
            A = np.zeros((n, n), complex); A[j, k] = -1j; A[k, j] = 1j; L.append(('A%d%d' % (j, k), A))
    for d in range(1, n):
        A = np.zeros((n, n), complex)
        for q in range(d):
            A[q, q] = 1
        A[d, d] = -d
        A *= np.sqrt(2.0/(d*(d + 1))); L.append(('D%d' % d, A))
    return L

def ps_generators():
    tau = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
    out = []
    for nm, lam in gellmann(4):
        out.append(('su4_' + nm, np.kron(lam/2, np.eye(4))))
    for a, tt in enumerate(tau):
        out.append(('L%d' % (a + 1), np.kron(np.eye(4), np.block([[tt/2, np.zeros((2, 2))], [np.zeros((2, 2)), np.zeros((2, 2))]]))))
    for a, tt in enumerate(tau):
        out.append(('R%d' % (a + 1), np.kron(np.eye(4), np.block([[np.zeros((2, 2)), np.zeros((2, 2))], [np.zeros((2, 2)), tt/2]]))))
    gens = []
    for nm, T16 in out:
        T32 = np.block([[T16, np.zeros((16, 16))], [np.zeros((16, 16)), -T16.conj()]])
        gens.append((nm, T32))
    return gens

def unbroken_basis(gens, Ds, tol=1e-9):
    """orthonormal (w.r.t. tr T_A T_B / 4) coefficient vectors of generators commuting with every D in Ds."""
    cols = []
    for nm, T in gens:
        cols.append(np.concatenate([(T @ D - D @ T).ravel() for D in Ds]))
    A = np.array(cols).T
    u, s, vh = np.linalg.svd(A, full_matrices=True)
    rank = int(np.sum(s > tol))
    N = vh[rank:].conj().T            # null space (21 x k)
    return N
