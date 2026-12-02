"""B2: boundary heat trace for a MIXED boundary chirality (part of D_F active, part inert), e.g. the J-compatible
chi_F = chi_- (reading A's Krein form) in the gamma5 frame: Majorana block active, Dirac/bidoublet block inert.

Method (independent of any second-order boundary condition): P1 finite elements for the quadratic form
Q(psi) = || D psi ||^2,  D = i sigma_x d_x + sigma_y (x) D_F   on [0, L],
form domain = { Pi_- psi(0) = 0, Pi'_- psi(L) = 0 },  Pi_-(0) = (1 - chi)/2, chi = -sigma_z (x) chi_F  (chi_M = i gamma^n gamma5),
at x = L the inward normal is reversed: chi' = +sigma_z (x) chi_F, Pi'_- = (1 - chi')/2.
Lumped mass -> standard banded symmetric eigenproblem. Boundary trace per end b(t) = Tr(L) - Tr(2L)/2.
Validation: all-active single pair against the exact 1 - e^{-t lam^2}.
Physics: nu block (nu_L, nu_R, nu_L^c, nu_R^c) of the PS D_F at the nu_R Majorana vacuum, bidoublet up entry m;
e block (e_L, e_R, e_L^c, e_R^c) with down entry m. Output: boundary doublet mass^2 coefficient c(t) = d b / d(m^2).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys; sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.linalg import eig_banded, null_space
from b_common import *

sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0]).astype(complex)

def fem_eigs(DF, chiF, L, h):
    nf = DF.shape[0]; nc = 2*nf
    A = np.kron(1j*sx, np.eye(nf)); B = np.kron(sy, DF)
    N = int(round(L/h)); h = L/N
    # element matrices of int_e |A psi' + B psi|^2 with psi linear: psi = psi_i (1-s) + psi_{i+1} s
    AA = dag(A)@A; BB = dag(B)@B; AB = dag(A)@B
    # int_0^1 (1-s)^2 = 1/3, s(1-s) = 1/6, s^2 = 1/3
    K11 = AA/h + BB*h/3 - AB/2 - dag(AB)/2
    K22 = AA/h + BB*h/3 + AB/2 + dag(AB)/2
    K12 = -AA/h + BB*h/6 + (AB/2 - dag(AB)/2)
    # careful derivation: psi' = (p2 - p1)/h ; |A psi' + B psi|^2 integrated:
    # d/dp1^dag d/dp1: AA/h + BB h/3 + (-dag(A)B/2 - dag(B)A/2)  (cross: int (A(-1/h))^dag B (1-s) h ds = -AB/2)
    # d/dp2^dag d/dp2: AA/h + BB h/3 + (AB/2 + dag(AB)/2)
    # d/dp1^dag d/dp2: -AA/h + BB h/6 + (-dag(A) B/2 * ... ) computed numerically below instead
    # -> build element matrix numerically by exact Gauss quadrature to avoid sign slips
    gs, gw = np.polynomial.legendre.leggauss(4); gs = 0.5*(gs + 1); gw = 0.5*gw
    Ke = np.zeros((2*nc, 2*nc), complex)
    for s, w in zip(gs, gw):
        # row operator mapping (p1, p2) -> A psi' + B psi
        R = np.hstack([-A/h + B*(1 - s), A/h + B*s])
        Ke += w*h*dag(R)@R
    chi0 = -np.kron(sz, chiF); chiL = np.kron(sz, chiF)
    V0 = null_space(0.5*(np.eye(nc) - chi0)); VL = null_space(0.5*(np.eye(nc) - chiL))  # bases of ker Pi_-
    # global dof ordering: node 0 reduced (k0), nodes 1..N-1 full (nc), node N reduced (kL)
    k0, kL = V0.shape[1], VL.shape[1]
    ndof = k0 + (N-1)*nc + kL
    def node_map(i):
        if i == 0: return np.arange(k0), V0
        if i == N: return k0 + (N-1)*nc + np.arange(kL), VL
        return k0 + (i-1)*nc + np.arange(nc), np.eye(nc)
    Kg = np.zeros((ndof, ndof), complex)
    Mg = np.zeros(ndof)
    for i in range(N):
        ia, Va = node_map(i); ib, Vb = node_map(i+1)
        T_ = np.block([[Va, np.zeros((nc, Vb.shape[1]))], [np.zeros((nc, Va.shape[1])), Vb]])
        Kloc = dag(T_)@Ke@T_
        idx = np.concatenate([ia, ib])
        Kg[np.ix_(idx, idx)] += Kloc
        Mg[ia] += h/2; Mg[ib] += h/2
    S = 1/np.sqrt(Mg)
    Ks = (S[:, None]*Kg)*S[None, :]
    Ks = 0.5*(Ks + dag(Ks))
    bw = 2*nc + 2
    ab = np.zeros((bw+1, ndof), complex)
    for d in range(bw+1):
        ab[bw-d, d:] = np.diagonal(Ks, d)
    ev = eig_banded(ab, lower=False, eigvals_only=True)
    return ev

def bdy_trace(DF, chiF, L, h, ts):
    e1 = fem_eigs(DF, chiF, L, h); e2 = fem_eigs(DF, chiF, 2*L, h)
    return np.array([np.sum(np.exp(-t*e1)) - 0.5*np.sum(np.exp(-t*e2)) for t in ts])

if __name__ == "__main__":
    ts = (0.3, 1.0, 3.0)
    L, h = 12.0, 0.03
    # validation: one active pair lam (D_F = [[0,lam],[lam,0]], chi_F = 1) -> per end, 2-comp: 1 - e^{-t lam^2}
    for lam in (0.7, 1.5):
        DF = np.array([[0, lam], [lam, 0]], complex)
        b = bdy_trace(DF, np.eye(2), L, h, ts)
        print(f"VALIDATION active pair lam={lam}: FEM b(t) = {np.round(b, 5)}  exact = {np.round([1 - np.exp(-t*lam*lam) for t in ts], 5)}")
        b = bdy_trace(DF, np.diag([1.0, -1.0]), L, h, ts)
        print(f"VALIDATION inert pair  lam={lam}: FEM b(t) = {np.round(b, 5)}  exact = 0")
    # PS blocks from the 32-dim D_E
    Hnu = composite(cone_X(1, 0))
    nu = [12, 14, 28, 30]; el = [13, 15, 29, 31]
    for w2 in (1.0,):
        for chiname, chiW in (('chi_F = 1 (all active)', (1, 1, 1, 1)), ('chi_F = chi_- (Majorana active, Dirac inert)', (1, -1, 1, -1)),
                              ('chi_F = gamma_F (all inert, CC-type)', (1, -1, -1, 1))):
            chiF_full = sector_diag(chiW)
            out = {}
            for nm, idx, col in (('up', nu, 0), ('down', el, 1)):
                bs = []
                for m in (0.0, 0.15, 0.3):
                    p = np.zeros((2, 2), complex); p[col, col] = m
                    D = DE(p, w2*Hnu)
                    Db = D[np.ix_(idx, idx)]
                    rest = np.delete(D[idx, :], idx, axis=1)
                    assert np.allclose(rest, 0), "block not closed"
                    bs.append(bdy_trace(Db, chiF_full[np.ix_(idx, idx)], L, h, ts))
                bs = np.array(bs)
                # fit b = b0 + c m^2 + d m^4 from m = 0, 0.15, 0.3
                c = (16*(bs[1]-bs[0]) - (bs[2]-bs[0]))/(12*0.15**2)
                out[nm] = (bs[0], c)
            print(f"\n{chiname}, Majorana w^2={w2}:  t = {ts}")
            print(f"   b_nu-block(m=0) = {np.round(out['up'][0], 5)}   (pure Majorana pair: exact all-active 1-e^(-t w^4)... per end)")
            print(f"   boundary mass^2 coefficient  up: {np.round(out['up'][1], 4)}   down: {np.round(out['down'][1], 4)}")
    print("\n(all-active analytic: up 2t e^(-t w^4)*(|lam1|^2 slope) -> compare; down 2t; units: per end, 2-comp reduced spinor)")
