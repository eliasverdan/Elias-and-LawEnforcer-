"""bnl_common.py -- shared helpers for Test BNL Agent A runs: data, textures, Majorana matrices, sectors, read-outs,
the exact (heat-kernel) II-3F box."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
import bnl_lib as L

AUD_REF = pathlib.Path(str(_REPO / "code/studies/requirements_audit_2026-11-13/working/REF_A"))
sys.path.insert(0, str(AUD_REF))
import r_data as Dt            # read-only import of the referee's data module (no edits)

NF = 3
YT = Dt.YT
YB = Dt.MASS['b'] / Dt.VH
YTAU = Dt.MASS['tau'] / Dt.VH


def majorana_matrices():
    rngF = np.random.default_rng(777)
    Zr = rngF.standard_normal((3, 3)) + 1j * rngF.standard_normal((3, 3))
    Qh, Rh = np.linalg.qr(Zr)
    Wh = Qh * (np.diag(Rh) / np.abs(np.diag(Rh)))
    F_rand = Wh @ np.diag([0.03, 0.2, 0.9]) @ Wh.T
    return [('F1_seesaw', np.diag([0.01, 0.1, 1.0]).astype(complex)),
            ('F2_random', F_rand),
            ('F3_quasideg', np.diag([0.8, 0.9, 1.0]).astype(complex))]


def textures():
    return Dt.textures()


def base_yukawas():
    return Dt.base_yukawas()


# ---------------------------------------------------------------- colour sectors and hypercharge (a_lib index order)
def colour_ops(nf=NF):
    out = []
    for T in L.su(3):
        T4 = np.zeros((4, 4), complex); T4[:3, :3] = T
        out.append(np.kron(T4, np.kron(L.I2, np.eye(nf))))
    return out


def casimir_su3(Ks, nf=NF):
    n = len(Ks)
    C = np.zeros((n, n))
    for T in colour_ops(nf):
        A = np.einsum('ij,ajk->aik', T, Ks) - np.einsum('aij,jk->aik', Ks, T)
        C += L.gram(A)
    return 0.5 * (C + C.T)


def hyper_matrix(nf=NF):
    yR, yL = np.zeros(8 * nf), np.zeros(8 * nf)
    for c in range(4):
        bl = 1 / 3 if c < 3 else -1.0
        for w in range(2):
            t3 = 0.5 if w == 0 else -0.5
            for f in range(nf):
                yR[L.kidx(c, w, f, nf)] = t3 + bl / 2
                yL[L.kidx(c, w, f, nf)] = bl / 2
    return yR[:, None] - yL[None, :]


def kernel_of(Ks, mask):
    """Real subspace of span(Ks) whose entries vanish on mask."""
    A = np.array([np.concatenate([k[mask].real, k[mask].imag]) for k in Ks]).T
    if A.shape[0] == 0:
        return Ks
    U, s, Vt = np.linalg.svd(A, full_matrices=True)
    r = int(np.sum(s > 1e-9 * s[0])) if len(s) and s[0] > 0 else 0
    return L.orthoK(np.tensordot(Vt[r:], Ks, axes=1)) if len(Vt[r:]) else Ks[:0]


def sectors(KB, nf=NF):
    """Return dict of coefficient matrices (rows = new basis in terms of KB) for singlet, octet, triplet, lq76."""
    C = casimir_su3(KB, nf)
    ev, U = np.linalg.eigh(C)
    out = {}
    for val, name in ((0.0, 'singlet'), (4 / 3, 'triplet'), (3.0, 'octet')):
        sel = np.abs(ev - val) < 1e-8
        out[name] = U[:, sel].T
    YC = hyper_matrix(nf)
    mask_not7 = np.abs(np.abs(YC) - 7 / 6) > 1e-9
    trip = np.tensordot(out['triplet'], KB, axes=1)
    A = np.array([np.concatenate([k[mask_not7].real, k[mask_not7].imag]) for k in trip]).T
    U2, s2, Vt2 = np.linalg.svd(A, full_matrices=True)
    r = int(np.sum(s2 > 1e-9 * s2[0]))
    out['lq76'] = Vt2[r:] @ out['triplet']
    out['casimir_values'] = sorted(set(np.round(ev, 6)))
    return out


# ---------------------------------------------------------------- couplings
def couplings_of(K):
    """Canonical Yukawas of a G-unit K (y = 2 g_R x, II-3F convention): complex y_tt, y_bb (mass basis), y_tautau."""
    nf = NF
    t = 2 * Dt.G_R * K[L.kidx(0, 0, 2, nf), L.kidx(0, 0, 2, nf)]
    rows = [L.kidx(0, 1, f, nf) for f in range(nf)]
    dn = 2 * Dt.G_R * K[np.ix_(rows, rows)]
    b = (Dt.VCKM.conj().T @ dn @ Dt.VCKM)[2, 2]
    rows = [L.kidx(3, 1, f, nf) for f in range(nf)]
    tau = 2 * Dt.G_R * K[np.ix_(rows, rows)][2, 2]
    return t, b, tau


def cluster_couplings(Ks):
    """Max |y| over unit vectors of the real span of the G-orthonormal cluster Ks."""
    vals = np.array([couplings_of(k) for k in Ks])            # (n, 3) complex
    out = []
    for j in range(3):
        A = np.vstack([vals[:, j].real, vals[:, j].imag])
        out.append(float(np.linalg.svd(A, compute_uv=False)[0]))
    return out


def levels(Mat, KB, coef, tol, rtol=0.0):
    """Eigen-levels of the symmetric matrix Mat (in the KB coordinates) restricted to the rows coef (orthonormal);
    clusters within tol + rtol max(1, |level|); for each: level, multiplicity, (ytt, ybb, ytautau) max over the
    cluster, eigvecs (KB coords)."""
    Ms = coef @ Mat @ coef.T
    ev, Z = np.linalg.eigh(0.5 * (Ms + Ms.T))
    out = []
    i = 0
    while i < len(ev):
        j = i + 1
        while j < len(ev) and abs(ev[j] - ev[i]) <= tol + rtol * max(1.0, abs(ev[i])):
            j += 1
        vecs = (coef.T @ Z[:, i:j]).T                        # rows in KB coordinates
        Ks = np.tensordot(vecs, KB, axes=1)
        yt, yb, ytau = cluster_couplings(Ks)
        out.append(dict(level=float(np.mean(ev[i:j])), mult=j - i, ytt=yt, ybb=yb, ytautau=ytau, vecs=vecs))
        i = j
    return out


# ---------------------------------------------------------------- the exact II-3F box (heat kernel, w/Lambda = 0.1)
def heat_box(KB, F, w=0.1, nf=NF):
    """Box = Hessian of rho = (1/4pi^2) sum exp(-lambda^2) at D_M minus at 0, on the unit K directions KB
    (Daleckii-Krein on the full operator), MR = w kron(zz^T, F) (II-3F's convention, F not normalised)."""
    z = np.zeros(8); z[6] = 1.0
    MR = w * np.kron(np.outer(z, z), F)
    D0 = L.operator(nf, M=MR)

    def hess(Dm):
        lam, U = np.linalg.eigh(Dm)
        gp = lambda x: -2 * x * np.exp(-x * x)
        gpp = lambda x: (-2 + 4 * x * x) * np.exp(-x * x)
        L1, L2 = np.meshgrid(lam, lam, indexing='ij')
        diff = L1 - L2
        W = np.empty_like(L1)
        close = np.abs(diff) < 1e-7
        W[~close] = (gp(L1[~close]) - gp(L2[~close])) / diff[~close]
        W[close] = gpp(0.5 * (L1[close] + L2[close]))
        Xs = L.operator(nf, K=KB)
        Xt = np.einsum('ij,ajk,kl->ail', U.conj().T, Xs, U)
        flat = Xt.reshape(len(KB), -1)
        return np.real((flat * W.reshape(-1)[None, :]) @ flat.conj().T) / (4 * math.pi ** 2)
    H1 = hess(D0)
    H0 = hess(np.zeros_like(D0))
    B = H1 - H0
    return 0.5 * (B + B.T), H0
