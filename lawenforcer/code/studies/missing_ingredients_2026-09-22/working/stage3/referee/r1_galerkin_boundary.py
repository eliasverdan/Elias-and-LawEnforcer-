"""Referee R1(a)+(c): independent re-derivation of B's boundary heat traces.

Method (different from B's h-FEM and shooting): p-version Legendre-Galerkin for the quadratic form ||D psi||^2 on [0, L],
    D = -i sigma_x d_x (x) 1 + sigma_y (x) D_F           (my sign convention; B used +i sigma_x)
with ESSENTIAL boundary conditions only (Pi_- psi = 0 at both ends; the second-order condition is natural).
    chi(0) = -sigma_z (x) chi_F  (chi_M = i gamma^n gamma5 with gamma^n -> sigma_x, gamma5 -> sigma_y),
    chi(L) = +sigma_z (x) chi_F  (inward normal reversed),  Pi_- = (1 - chi)/2.
Boundary part per end: b(t) = [ sum exp(-t mu) - L rho_bulk(t) ] / 2, rho_bulk = 2 (4 pi t)^(-1/2) sum_j exp(-t lam_j^2).
Finite blocks written from scratch (no b_common import):
    nu block (nu_L, nu_R, nu_L^c, nu_R^c) = (pL, pR, aL, aR): Dirac m on pL-pR and aL-aR, Majorana M on pR-aR;
    e  block (e_L, e_R, e_L^c, e_R^c): Dirac m only.
Gradings on (pL, pR, aL, aR): gamma_F = (+,-,-,+), chi_- = (+,-,+,-), chi_+ = (+,+,-,-).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[6]  # public repository root
import sys; sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh, null_space

sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1.0, -1.0]).astype(complex)

def leg_tables(Np, nq):
    xq, wq = Lg.leggauss(nq)
    V = np.zeros((nq, Np+1)); Vd = np.zeros((nq, Np+1))
    for k in range(Np+1):
        c = np.zeros(Np+1); c[k] = 1
        V[:, k] = Lg.legval(xq, c); Vd[:, k] = Lg.legval(xq, Lg.legder(c))
    return V, Vd, wq

def spectrum(DF, chiF, L, Np):
    nf = DF.shape[0]; nc = 2*nf
    V, Vd, w = leg_tables(Np, Np+6)
    A = np.kron(-1j*sx, np.eye(nf)); B = np.kron(sy, DF)
    s = 2.0/L
    G_dd = Vd.T @ (w[:, None]*Vd); G_d0 = Vd.T @ (w[:, None]*V); G_00 = V.T @ (w[:, None]*V)
    K = (L/2)*(s*s*np.kron(G_dd, A.conj().T@A) + s*np.kron(G_d0, A.conj().T@B) + s*np.kron(G_d0.T, B.conj().T@A)
               + np.kron(G_00, B.conj().T@B))
    Mm = (L/2)*np.kron(G_00, np.eye(nc))
    chi0 = -np.kron(sz, chiF); chiL = np.kron(sz, chiF)
    # range of Pi_- = eigenspace chi = -1
    e0, U0 = np.linalg.eigh(chi0); Q0 = U0[:, e0 < 0]
    eL, UL = np.linalg.eigh(chiL); QL = UL[:, eL < 0]
    left = np.array([(-1.0)**k for k in range(Np+1)]); right = np.ones(Np+1)
    C = np.vstack([np.kron(left[None, :], Q0.conj().T), np.kron(right[None, :], QL.conj().T)])
    Z = null_space(C)
    Kr = Z.conj().T @ K @ Z; Mr = Z.conj().T @ Mm @ Z
    Kr = 0.5*(Kr + Kr.conj().T); Mr = 0.5*(Mr + Mr.conj().T)
    return eigh(Kr, Mr, eigvals_only=True)

def bdy(DF, chiF, L, Np, ts):
    mu = spectrum(DF, chiF, L, Np)
    lam2 = np.linalg.eigvalsh(DF @ DF)
    out = []
    for t in ts:
        rho = 2*(4*np.pi*t)**-0.5*np.sum(np.exp(-t*lam2))
        out.append(0.5*(np.sum(np.exp(-t*mu)) - L*rho))
    return np.array(out)

def nu_block(m, M):
    return np.array([[0, m, 0, 0], [m, 0, 0, M], [0, 0, 0, m], [0, M, m, 0]], complex)

G = {'1': np.diag([1, 1, 1, 1.0]).astype(complex), 'chi_-': np.diag([1, -1, 1, -1.0]).astype(complex),
     'gamma_F': np.diag([1, -1, -1, 1.0]).astype(complex), 'chi_+': np.diag([1, 1, -1, -1.0]).astype(complex)}

if __name__ == "__main__":
    ts = (0.3, 1.0, 3.0)
    L = 12.0
    print("A. single active / inert pair, 2x2 finite block [[0,lam],[lam,0]]")
    for lam in (0.7, 1.5):
        DF = np.array([[0, lam], [lam, 0]], complex)
        for Np in (90, 130):
            ba = bdy(DF, np.eye(2, dtype=complex), L, Np, ts)
            bi = bdy(DF, np.diag([1, -1.0]).astype(complex), L, Np, ts)
            print(f"  lam={lam} Np={Np}: active b = {np.round(ba, 6)}  exact 1-e^(-t lam^2) = {np.round([1-np.exp(-t*lam*lam) for t in ts], 6)};  inert b = {np.round(bi, 6)}")
    print("\n   check with Tr(L) - Tr(2L)/2 instead of bulk subtraction (lam=0.7, active, Np=130/230):")
    DF = np.array([[0, 0.7], [0.7, 0]], complex)
    m1 = spectrum(DF, np.eye(2, dtype=complex), L, 130); m2 = spectrum(DF, np.eye(2, dtype=complex), 2*L, 230)
    print("   ", np.round([np.sum(np.exp(-t*m1)) - 0.5*np.sum(np.exp(-t*m2)) for t in ts], 6))

    print("\nB. concavity of the exact boundary function b(lam^2) (heat kernel, per active pair): second differences")
    for t in (0.5, 1.0):
        xs = np.linspace(0.1, 3.0, 7)
        bs = np.array([bdy(np.array([[0, np.sqrt(x)], [np.sqrt(x), 0]], complex), np.eye(2, dtype=complex), L, 110, (t,))[0] for x in xs])
        print(f"   t={t}: b = {np.round(bs, 5)}; second differences = {np.round(np.diff(bs, 2), 6)} (all < 0 => concave)")

    print("\nC. doublet mass^2 coefficient c(t) = d b / d(m^2) at m = 0, Majorana M = 1 (per end, reduced 2-comp spinor)")
    ms = np.array([0.0, 0.05, 0.1, 0.15, 0.2, 0.25])
    for name in ('1', 'chi_-', 'gamma_F', 'chi_+'):
        for blk in ('up (nu block)', 'down (e block)'):
            Mmaj = 1.0 if blk.startswith('up') else 0.0
            for Np in (110, 150):
                bs = np.array([bdy(nu_block(m, Mmaj), G[name], L, Np, ts) for m in ms])
                # least-squares fit b = b0 + c m^2 + d m^4
                Amat = np.vstack([np.ones_like(ms), ms**2, ms**4]).T
                coef = np.linalg.lstsq(Amat, bs, rcond=None)[0]
                print(f"   chi_F={name:8s} {blk:15s} Np={Np}: b0 = {np.round(coef[0], 5)}  c(t) = {np.round(coef[1], 4)}")
    print("   analytic all-active: up 2 t e^(-t) =", np.round([2*t*np.exp(-t) for t in ts], 4), "; down 2t =", [2*t for t in ts])
    print("   B's chi_- numbers (b4/b4b): up -0.1137 -0.8667 -3.2124, down 0")

    print("\nD. L-dependence check for chi_- up coefficient (Np scaled with L)")
    for L2, Np in ((8.0, 100), (16.0, 190)):
        bs = np.array([bdy(nu_block(m, 1.0), G['chi_-'], L2, Np, ts) for m in ms])
        Amat = np.vstack([np.ones_like(ms), ms**2, ms**4]).T
        coef = np.linalg.lstsq(Amat, bs, rcond=None)[0]
        print(f"   L={L2}: c(t) = {np.round(coef[1], 4)}")
