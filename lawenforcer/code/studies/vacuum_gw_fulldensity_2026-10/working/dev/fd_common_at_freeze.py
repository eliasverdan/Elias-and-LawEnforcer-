"""Full-density exchange test, step 1 (S1_FROZEN.txt): common module.

Import-safe apart from one check: once S1_SHA is pinned, importing verifies the frozen prefix's sha256 and refuses to
continue on a mismatch. Nothing heavy is built on import.

Canonical units, mu0 = 1. Fields x in R^80 as in bd_common (x[:72] = q for H, x[72:] the complex bidoublet with
Phi = sum_A x[72+A] Cb_A). M(x) = sum_A x_A Y0[A] is the 16 x 16 Weyl mass matrix (rows/columns 0-7 the left-handed
fields, 8-15 the conjugates of the right-handed ones). With S_AB = (Y_A^dag Y_B + Y_B^dag Y_A)/2, M^dag M = sum x_A x_B
S_AB, and a quartic form sum T[A,B,C,D] x_A x_B x_C x_D with T[A,B,C,D] = Re Tr(K_AB K_CD) has the tensor
lam = 8 three_channels(T) in the engine's convention V_4 = lam(x,x,x,x)/24 (S1 F3, F4).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import pathlib
import hashlib
HERE = pathlib.Path(__file__).resolve().parent
BD = HERE.parents[1] / 'vacuum_gw_bidoublet_2026-10' / 'working'
if str(BD) not in sys.path:
    sys.path.insert(0, str(BD))
os.environ.setdefault('GW_SCRATCH', str(_REPO / "scratch/fd_tensors"))
import bd_common as BC  # noqa: E402  (unchanged; it verifies BD_FROZEN.txt and, through gw_common, GW_FROZEN.txt)
import numpy as np  # noqa: E402
import gw_common as GC  # noqa: E402  (unchanged)
import e2e_common as EC  # noqa: E402  (unchanged)
from ro_common import Engine  # noqa: E402  (unchanged record engine module)

S1_PROTOCOL = HERE / 'S1_FROZEN.txt'
S1_SHA = '5c07ed976d260c47f6cf88a0a27f5b8dbeba53c9f5cd8fc6aecea56e79313362'
MARKER = b'\n=== END OF FROZEN PREFIX ===\n'


def prefix_sha(path):
    b = pathlib.Path(path).read_bytes()
    j = b.index(MARKER) + len(MARKER)
    return hashlib.sha256(b[:j]).hexdigest()


S1_FROZEN = S1_SHA != 'PLACEHOLDER'
S1_SHA_NOW = prefix_sha(S1_PROTOCOL) if S1_PROTOCOL.exists() else None
if S1_FROZEN and S1_SHA_NOW != S1_SHA:
    raise RuntimeError(f'S1_FROZEN.txt frozen prefix sha256 {S1_SHA_NOW} != pinned {S1_SHA}')

B = EC.B                                   # b = 1/(8 g^2)
KAP_REF = 1.07
KAP_TOP = 8/7
SCR = pathlib.Path(os.environ['GW_SCRATCH'])
QD5 = BC.QD5                                # unit T
PHI_U = [72 + i for i in (0, 1, 4, 5)]      # Cb_A = E(2, a, 0) and i E(2, a, 0): the column Phi[:, 0] (R up)
PHI_D = [72 + i for i in (2, 3, 6, 7)]      # the column Phi[:, 1] (R down)


# ---------------------------------------------------------------- the blocks of M^dag M (S1 F1, F2)
def sym_blocks(Y):
    """S_AB = (Y_A^dag Y_B + Y_B^dag Y_A)/2, shape (n, n, 16, 16)."""
    Yd = np.conj(np.swapaxes(Y, 1, 2))
    P = np.einsum('aij,bjk->abik', Yd, Y)
    return (P + np.swapaxes(P, 0, 1))/2


def trace_form(K1, K2=None, dagger=False):
    """T[A,B,C,D] = Re Tr(K1_AB K2_CD) (dagger=False) or Re Tr(K1_AB K2_CD^dag) (dagger=True), as (n, n, n, n)."""
    if K2 is None:
        K2 = K1
    n = K1.shape[0]
    r, c = K1.shape[2], K1.shape[3]
    A = K1.reshape(n*n, r*c)
    if dagger:
        Bm = np.conj(K2).reshape(n*n, r*c)                      # Re Tr(X Z^dag) = Re sum X_ij conj(Z_ij)
    else:
        Bm = np.swapaxes(K2, 2, 3).reshape(n*n, c*r)            # Tr(X Z) = sum X_ij Z_ji
    Ar, Ai = np.ascontiguousarray(A.real), np.ascontiguousarray(A.imag)
    Br, Bi = np.ascontiguousarray(Bm.real), np.ascontiguousarray(Bm.imag)
    out = Ar @ Br.T                                             # Re(A B^T) = Ar Br^T - Ai Bi^T (real GEMMs)
    out -= Ai @ Bi.T
    return out.reshape(n, n, n, n)


def tc(T):
    return Engine.three_channels(T)


def step1_forms(Y):
    """The quartic forms of S1 F3-F4: T_full (Tr (M^dag M)^2), T_J (Tr J^2), T_JL (Tr J_L^2), T_O (Tr O O^dag, so the
    full trace has 2 T_O) and T_t (t (x) t with t_AB = Re Tr K_AB, K_AB = S_AB[8:, 8:])."""
    S = sym_blocks(Y)
    out = dict(T_full=trace_form(S))
    KJ = np.ascontiguousarray(S[:, :, 8:, 8:])
    out['T_J'] = trace_form(KJ)
    out['T_JL'] = trace_form(np.ascontiguousarray(S[:, :, :8, :8]))
    out['T_O'] = trace_form(np.ascontiguousarray(S[:, :, :8, 8:]), dagger=True)
    t = np.real(np.einsum('abii->ab', KJ))
    out['t'] = t
    out['T_t'] = np.einsum('ab,cd->abcd', t, t)
    return out


def lam_of_form(T, coef):
    """The tensor of the quartic coef * T(x,x,x,x): lam = 8 coef three_channels(T)."""
    return 8*coef*tc(T)


def lam_XF(F):
    """S1 F4: the full-density exchange per unit kappa, W_F = -b [Tr J^2 - (Tr J)^2/8]."""
    return lam_of_form(F['T_J'], -B) + lam_of_form(F['T_t'], B/8)


# ---------------------------------------------------------------- direct matrix evaluations (K2, K4)
def MdM(x, Y):
    M = np.tensordot(x, Y, axes=(0, 0))
    return M.conj().T @ M


def W_F_direct(x, Y):
    """-b [Tr J^2 - (Tr J)^2/8] from the matrices."""
    J = MdM(x, Y)[8:, 8:]
    return float(-B*(np.real(np.trace(J @ J)) - np.real(np.trace(J))**2/8))


def trace_pieces_direct(x, Y):
    """(Tr (M^dag M)^2, Tr J^2, Tr J_L^2, 2 Tr O O^dag) from the matrices."""
    P = MdM(x, Y)
    J, JL, O = P[8:, 8:], P[:8, :8], P[:8, 8:]
    f = lambda Z: float(np.real(np.trace(Z @ Z)))  # noqa: E731
    return f(P), f(J), f(JL), float(2*np.real(np.trace(O @ O.conj().T)))


def V4(lam, x):
    n = x.shape[0]
    xx = np.kron(x, x)
    return float(xx @ (np.ascontiguousarray(lam).reshape(n*n, n*n) @ xx))/24


def form_value(T, x):
    return float(np.einsum('abcd,a,b,c,d->', T, x, x, x, x))


# ---------------------------------------------------------------- the portal at D5 (S1 F5-F7)
def K_phi(lam, q=None):
    """K_phi = lam[phi, phi, H, H].(q q)/2 (8 x 8), q = QD5 (unit T) by default."""
    q = QD5 if q is None else q
    blk = np.ascontiguousarray(lam[72:, 72:, :72, :72]).reshape(64, 5184)
    return (blk @ np.kron(q, q)).reshape(8, 8)/2


def portal_summary(K):
    """k_u, k_d (Rayleigh quotients on the phi_u, phi_d subspaces), their spread, and the mixing."""
    iu = [i - 72 for i in PHI_U]
    idd = [i - 72 for i in PHI_D]
    Ku, Kd, Kx = K[np.ix_(iu, iu)], K[np.ix_(idd, idd)], K[np.ix_(iu, idd)]
    eu, ed = np.linalg.eigvalsh(Ku), np.linalg.eigvalsh(Kd)
    mx = max(float(np.max(np.abs(K))), 1e-300)
    return dict(k_u=float(np.mean(eu)), k_d=float(np.mean(ed)), k_u_spread=float(eu.max() - eu.min()),
                k_d_spread=float(ed.max() - ed.min()), mixing_rel=float(np.max(np.abs(Kx)))/mx,
                eig_all=np.linalg.eigvalsh(K).tolist())


# ---------------------------------------------------------------- the bidoublet's own quartic (S1 F8)
def phi_quartic_min(lam, n_starts=2000, seed=20261023, iters=600, n_polish=20):
    """Minimum of V_4(0, phi) on the phi unit sphere: projected descent of n_starts Gaussian starts, L-BFGS-B polish
    of the n_polish lowest."""
    from scipy.optimize import minimize
    L4 = np.ascontiguousarray(lam[72:, 72:, 72:, 72:]).reshape(64, 64)

    def vg(P):
        PP = (P[:, None, :]*P[None, :, :]).reshape(64, -1)
        LP = L4 @ PP
        return np.sum(PP*LP, axis=0)/24, np.einsum('abn,bn->an', LP.reshape(8, 8, -1), P)/6
    rng = np.random.default_rng(seed)
    P = rng.normal(size=(8, n_starts))
    P /= np.linalg.norm(P, axis=0)
    V, G = vg(P)
    eta = np.full(n_starts, 1.0)
    for _ in range(iters):
        RG = G - np.sum(G*P, axis=0)*P
        Pn = P - eta*RG
        Pn /= np.linalg.norm(Pn, axis=0)
        Vn, Gn = vg(Pn)
        acc = Vn <= V
        P[:, acc] = Pn[:, acc]
        V[acc] = Vn[acc]
        G[:, acc] = Gn[:, acc]
        eta = np.where(acc, eta*1.3, eta*0.4)
    best = None
    for i in np.argsort(V)[:n_polish]:
        def fun(p):
            n2 = float(p @ p)
            v, g = vg(p[:, None])
            v, g = float(v[0]), g[:, 0]
            return v/n2**2, g/n2**2 - 4*v*p/n2**3
        r = minimize(fun, P[:, i], jac=True, method='L-BFGS-B', options=dict(maxiter=2000, ftol=1e-15, gtol=1e-13))
        p = r.x/np.linalg.norm(r.x)
        val = float(vg(p[:, None])[0][0])
        if best is None or val < best[0]:
            best = (val, p)
    return dict(min=best[0], argmin=best[1].tolist(), descended_min=float(V.min()),
                Phi_sv=np.linalg.svd(np.tensordot(best[1], BC.CB, axes=(0, 0)), compute_uv=False).tolist())


def phi_quartic_named(lam):
    """V_4 along phi_u alone, phi_d alone and Phi proportional to the identity (unit |phi|)."""
    def unit(idx, w):
        p = np.zeros(80)
        p[idx] = w
        return p/np.linalg.norm(p)
    pu = unit([PHI_U[0]], [1.0])
    pd = unit([PHI_D[0]], [1.0])
    pI = np.zeros(80)
    pI[72 + 0] = 1.0            # E(2, 0, 0)
    pI[72 + 6] = 1.0            # E(2, 1, 1)
    pI /= np.linalg.norm(pI)
    return dict(phi_u=V4(lam, pu), phi_d=V4(lam, pd), unitary=V4(lam, pI))
