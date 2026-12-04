"""Second referee (K11): an independent construction of the (10,1,3) light-mode indicator, with analytic gradients.

Deliberate differences from hg_checks.py (K11) and from rc_common.py:
  * su(4): a RANDOM orthogonal rotation of an orthonormal basis (Tr T_a T_b = delta/2), so that only basis-invariant
    sums can survive; the 10 uses a RANDOM orthonormal basis of complex symmetric 4x4 matrices (QR of random symmetric
    matrices); SU(2)_R acts on a Cartesian triplet that is also randomly rotated;
  * everything is done on the REAL 60-dim field psi = (Re v, Im v), v in C^30 (|v| = |psi|), with real generators
    R_a = [[Re T, -Im T], [Im T, Re T]] (symmetric for hermitian T), so that
        mu_a = psi.R_a.psi,  r_a = R_a psi,  G_ab = r_a.r_b,
        V_D (unit coupling) = 1/2 sum_a mu_a^2,
        vector mass^2 (unit coupling) = v^dag {T_a,T_b} v = 2 G,          Tr m_V^4 = 4 sum G_ab^2,
        scalar mass^2 of V_D for CANONICAL real fields Phi = sqrt2 psi:  H = 2 sum_a r_a r_a^T + sum_a mu_a R_a,
    which are re-derived in rc6a and checked by finite differences there;
  * the Majorana map Delta -> M(Delta) (8x8 symmetric, on Psi_R in (4bar,1,2)) is built as an intertwiner by a null
    space (not by writing sigma_m eps), and normalised by m_N(D5) = |Delta| (the note's convention m_N(D5) = f|Delta|);
    S_F = sum of the fourth powers of its singular values (Takagi values = Majorana masses), at |Delta| = 1.
Every function returns the value and the gradient with respect to psi (R^60).
"""
import numpy as np
from scipy.linalg import null_space

RNG0 = np.random.default_rng(6060)


# ---------------------------------------------------------------- su(4), randomly rotated
def _su4_standard():
    gens = []
    for i in range(4):
        for j in range(i + 1, 4):
            m = np.zeros((4, 4), complex); m[i, j] = m[j, i] = 0.5; gens.append(m)
            m = np.zeros((4, 4), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; gens.append(m)
    for k in range(1, 4):
        m = np.zeros((4, 4), complex)
        m[:k, :k] = np.eye(k)
        m[k, k] = -k
        gens.append(m / np.sqrt(2 * k * (k + 1)))
    return np.array(gens)


_O15, _ = np.linalg.qr(RNG0.normal(size=(15, 15)))
T4 = np.einsum('ab,bij->aij', _O15, _su4_standard())
for a in range(15):
    for b in range(15):
        assert abs(np.trace(T4[a] @ T4[b]) - 0.5 * (a == b)) < 1e-12

# ---------------------------------------------------------------- the 10: random orthonormal basis of Sym^2(C^4)
_raw = []
for _ in range(10):
    X = RNG0.normal(size=(4, 4)) + 1j * RNG0.normal(size=(4, 4))
    _raw.append((X + X.T).reshape(16))
_Q, _ = np.linalg.qr(np.array(_raw).T)          # 16 x 10, orthonormal columns, symmetric matrices
E10 = np.array([_Q[:, k].reshape(4, 4) for k in range(10)])
for k in range(10):
    assert np.allclose(E10[k], E10[k].T)
    for l in range(10):
        assert abs(np.vdot(E10[k], E10[l]) - (k == l)) < 1e-12


def colour_of(S):
    """coordinates of a symmetric 4x4 matrix in the E10 basis."""
    return np.array([np.vdot(E10[k], S) for k in range(10)])


def rep10(T):
    return np.array([[np.vdot(E10[k], T @ E10[l] + E10[l] @ T.T) for l in range(10)] for k in range(10)])


T10 = np.array([rep10(T) for T in T4])

# ---------------------------------------------------------------- SU(2)_R on a randomly rotated Cartesian triplet
_eps = np.zeros((3, 3, 3))
for (i, j, k), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
    _eps[i, j, k] = s
_O3, _ = np.linalg.qr(RNG0.normal(size=(3, 3)))
if np.linalg.det(_O3) < 0:
    _O3[:, 0] *= -1
_Lcart = np.array([-1j * _eps[k] for k in range(3)])
L3 = np.einsum('kl,lij->kij', _O3, _Lcart)       # rotated generator basis (still -i eps in a rotated frame)
assert np.allclose(sum(l @ l for l in L3), 2 * np.eye(3))
for a in range(3):
    assert np.allclose(L3[a], L3[a].conj().T)

GEN = np.array([np.kron(t, np.eye(3)) for t in T10] + [np.kron(np.eye(10), l) for l in L3])   # (18, 30, 30)
NG = len(GEN)
RG = np.array([np.block([[g.real, -g.imag], [g.imag, g.real]]) for g in GEN])                  # (18, 60, 60)
for R in RG:
    assert np.allclose(R, R.T)


def triplet_from_cart(t_cart):
    """a triplet vector given in the UNROTATED Cartesian frame (where L_k = -i eps_k) -> coordinates in our frame.
    Our generators are L3[a] = sum_k O3[a,k] Lcart[k]; a vector field t transforms the same way in any frame since the
    rep matrices -i eps are O(3)-covariant: we simply use t itself, and the isotropy/reality of t is frame-free."""
    return np.asarray(t_cart, complex)


def config(A, t):
    """Delta = A (x) t, A symmetric 4x4, t a triplet; returns unit psi in R^60."""
    v = np.kron(colour_of(np.asarray(A, complex)), triplet_from_cart(t))
    v = v / np.linalg.norm(v)
    return np.concatenate([v.real, v.imag])


def to_complex(psi):
    return psi[:30] + 1j * psi[30:]


# ---------------------------------------------------------------- Majorana intertwiner (10,1,3) -> Sym^2(C^4 x C^2)
# colour: M -> T M + M T^T (the 10 acting on the bilinear's matrix); SU(2): find tau: C^3 -> Sym^2(C^2) with
# tau(L_k t) = s_k tau(t) + tau(t) s_k^T, s_k = sigma_k/2 (the doublet).
_s = [np.array([[0, 1], [1, 0]], complex) / 2, np.array([[0, -1j], [1j, 0]], complex) / 2,
      np.array([[1, 0], [0, -1]], complex) / 2]
# the SU(2)_R generators L3[a] are a rotation of Lcart; pair them with the same rotation of the doublet generators
_sd = np.einsum('kl,lij->kij', _O3, np.array(_s))
_rows = []
for k in range(3):
    Lk = np.kron(np.eye(2), _sd[k]) + np.kron(_sd[k], np.eye(2))       # vec(X) row-major: s X + X s^T
    _rows.append(np.kron(L3[k].T, np.eye(4)) - np.kron(np.eye(3), Lk))  # P L_k = Lk P, P = 4x3 (col-major vec)
_ns = null_space(np.vstack(_rows))
assert _ns.shape[1] == 1, _ns.shape
_P = _ns[:, 0].reshape(3, 4).T
TAU = np.array([_P[:, m].reshape(2, 2) for m in range(3)])
for t in TAU:
    assert np.allclose(t, t.T)
BMAJ = np.array([np.kron(E10[c], TAU[m]) for c in range(10) for m in range(3)])  # (30, 8, 8), index c*3 + m

# ---------------------------------------------------------------- reference orbits
e = np.eye(4)
A1 = np.outer(e[3], e[3]).astype(complex)
A4 = np.eye(4, dtype=complex) / 2
A2 = (np.outer(e[2], e[2]) + np.outer(e[3], e[3])).astype(complex) / np.sqrt(2)
A3 = (np.eye(4) - np.outer(e[3], e[3])).astype(complex) / np.sqrt(3)


def _isotropic_with_T3_plus1():
    """the triplet t with L3[2] t = +t (isotropic); any eigenvector of a generator with eigenvalue +1."""
    w, U = np.linalg.eigh(L3[2])
    return U[:, np.argmax(w)]


def _real_triplet():
    """a real triplet vector (zero moment map): the eigenvector of L3[2] with eigenvalue 0, made real."""
    w, U = np.linalg.eigh(L3[2])
    u = U[:, np.argmin(np.abs(w))]
    u = u / u[np.argmax(np.abs(u))]
    return u / np.linalg.norm(u)


t_iso = _isotropic_with_T3_plus1()
t_real = _real_triplet()
assert np.allclose(np.imag(t_real * np.exp(-1j * np.angle(t_real[np.argmax(np.abs(t_real))]))), 0, atol=1e-12)

ORB = {"D5": config(A1, t_iso), "CB": config(A1, t_real), "KB": config(A4, t_iso), "KB-real": config(A4, t_real),
       "rank-2": config(A2, t_iso), "rank-2-real": config(A2, t_real)}

def locked_rank2(i=2, j=3):
    """LK: the colour-SU(2)_R locked rank-two orbit. Embed C^2 as the (e_i, e_j) colour block; Sym^2 of it is the triplet
    of the colour SU(2)_{ij}; LK = sum_m tau_m^{(ij)} (x) e_m, the singlet of the diagonal of SU(2)_{ij} x SU(2)_R
    (tau = the intertwiner TAU, so the diagonal generators sd_k (x) 1 + 1 (x) L3[k] annihilate it)."""
    blocks = []
    for m in range(3):
        A = np.zeros((4, 4), complex)
        A[np.ix_([i, j], [i, j])] = TAU[m]
        blocks.append(A)
    v = sum(np.kron(colour_of(blocks[m]), np.eye(3)[m]) for m in range(3))
    v = v / np.linalg.norm(v)
    return np.concatenate([v.real, v.imag])


# normalise the Majorana map so that m_N(D5) = |Delta|
_sv = np.linalg.svd(np.einsum('k,kij->ij', to_complex(ORB["D5"]), BMAJ), compute_uv=False)
assert np.sum(_sv > 1e-9) == 1
BMAJ = BMAJ / _sv[0]


# ---------------------------------------------------------------- the four quartic pieces, with gradients
def pieces(psi, need=("VD", "TV", "SF", "TS", "B2")):
    """returns dict name -> (value, gradient wrt psi) for the quartic forms at psi (NOT normalised)."""
    out = {}
    r = RG @ psi                                   # (18, 60)
    mu = r @ psi                                   # (18,)
    if "VD" in need:
        out["VD"] = (0.5 * mu @ mu, 2 * mu @ r)
    if "TV" in need:
        G = r @ r.T
        out["TV"] = (4 * np.sum(G * G), 16 * np.einsum('ab,aij,bj->i', G, RG, r, optimize=True))
    if "SF" in need:
        v = to_complex(psi)
        M = np.einsum('k,kij->ij', v, BMAJ)
        MM = M @ M.conj().T
        HF = MM @ M
        val = float(np.real(np.trace(MM @ MM)))
        w = 2 * np.einsum('kij,ij->k', BMAJ.conj(), HF)          # dSF/dconj(v_k)
        out["SF"] = (val, np.concatenate([2 * w.real, 2 * w.imag]))
    if "TS" in need:
        H = 2 * r.T @ r + np.einsum('a,aij->ij', mu, RG)
        HR = np.einsum('ij,ajk->aik', H, RG)                     # H R_a
        trHR = np.einsum('aii->a', HR)
        g = 8 * np.einsum('aij,jk,ak->i', RG, H, r, optimize=True) + 4 * trHR @ r
        out["TS"] = (float(np.sum(H * H)), g)
    if "B2" in need:                                             # sum_ab mu_a mu_b Tr(R_a R_b) = sum_a k_a mu_a^2
        out["B2"] = (float(KR @ mu ** 2), 4 * (KR * mu) @ r)
    return out


KR = np.einsum('aij,aji->a', RG, RG)          # Tr R_a^2 (= 2 x 9 for su(4), 2 x 20 for su(2)_R on the (10,1,3))
assert np.allclose(KR[:15], 18) and np.allclose(KR[15:], 40)


def scalar_hessian(psi):
    r = RG @ psi
    mu = r @ psi
    return 2 * r.T @ r + np.einsum('a,aij->ij', mu, RG)


def vector_m2(psi):
    r = RG @ psi
    return 2 * r @ r.T


def majorana_sv(psi):
    return np.linalg.svd(np.einsum('k,kij->ij', to_complex(psi), BMAJ), compute_uv=False)


def table(psi):
    p = pieces(psi)
    return {k: v[0] for k, v in p.items()} | {"TrS2": float(np.trace(scalar_hessian(psi))),
                                              "TrV2": float(np.trace(vector_m2(psi)))}


# ---------------------------------------------------------------- the indicator and its fixed-norm minimisation
def cos4(x):
    return ((1 + np.sqrt(x)) / 2) ** 2


class Indicator:
    """I = x g2 V_D - c g2^2 [3 Tr m_V^4 - 2 nf r^4 C4 S_F + s x^2 Tr m_S^4] + extra quartics,
    c = L/(64 pi^2); C4 = cos^4(theta) (default ((1+sqrt x)/2)^2). Optional 'tH' (units of ln mu^2) makes the running
    two-stage: over the top tH units (M_s -> M_H) the scalar term is the FULL (Delta, Delta-bar) D-term Hessian on the
    light direction, Tr H_full^2 = Tr m_V^4 + x (Tr H_chi^2 - Tr m_V^4 + B2) (derived and checked in rc6a), with weight sH;
    below M_H only the light mode runs (x^2 Tr H_chi^2, weight s)."""

    def __init__(self, x, g2=0.5, fg=1.0, nf=3, s=1, L=None, C4=None, tH=0.0, sH=None):
        self.x, self.g2, self.fg, self.nf, self.s = x, g2, fg, nf, s
        self.L = L if L is not None else 2 * np.log(5e17 / 4.43e13)
        self.C4 = cos4(x) if C4 is None else C4
        self.tH = tH
        self.sH = s if sH is None else sH

    def coeffs(self):
        c = self.L / (64 * np.pi ** 2)
        cH = self.tH / (64 * np.pi ** 2)
        cl = c - cH                                  # light-mode-only running
        g4 = self.g2 ** 2
        a_VD = self.x * self.g2
        a_TV = -(c * 3) * g4 - self.sH * cH * (1 - self.x) * g4
        a_SF = c * 2 * self.nf * self.fg ** 4 * self.C4 * g4
        a_TS = -(self.s * cl * self.x ** 2 + self.sH * cH * self.x) * g4
        a_B2 = -(self.sH * cH * self.x) * g4
        return {"VD": a_VD, "TV": a_TV, "SF": a_SF, "TS": a_TS, "B2": a_B2}

    def value_grad(self, psi):
        co = self.coeffs()
        need = tuple(k for k, a in co.items() if a != 0)
        p = pieces(psi, need)
        val = sum(co[k] * p[k][0] for k in need)
        grad = sum(co[k] * p[k][1] for k in need)
        return val, grad

    def __call__(self, psi):
        return self.value_grad(psi / np.linalg.norm(psi))[0]


def fixed_norm(fun_vg):
    """wrap a quartic value_grad into the homogeneous ratio F(psi)/|psi|^4 with its gradient."""
    def f(psi):
        n2 = psi @ psi
        v, g = fun_vg(psi)
        return v / n2 ** 2, g / n2 ** 2 - 4 * v * psi / n2 ** 3
    return f


def random_psi(rng):
    p = rng.normal(size=60)
    return p / np.linalg.norm(p)


def stabiliser(psi, tol=1e-6):
    """dimension of the stabiliser in su(4)+su(2)_R and a basis (18-dim coefficient vectors)."""
    r = RG @ psi                                   # rows: R_a psi
    u, s, vt = np.linalg.svd(r.T)                  # 60 x 18
    s_full = np.zeros(NG); s_full[:len(s)] = s
    ker = vt[s_full < tol]
    return len(ker), ker, np.sort(s_full)


def moment_norms(psi):
    r = RG @ psi
    mu = r @ psi
    return float(mu[:15] @ mu[:15]), float(mu[15:] @ mu[15:])


def colour_gram_spectrum(psi):
    v = to_complex(psi).reshape(10, 3)
    S = [np.einsum('k,kij->ij', v[:, m], E10) for m in range(3)]
    K = sum(Sm @ Sm.conj().T for Sm in S)
    Gm = np.array([[np.trace(S[m] @ S[n].conj().T) for n in range(3)] for m in range(3)])
    return np.sort(np.linalg.eigvalsh(K))[::-1], np.sort(np.linalg.eigvalsh(Gm))[::-1]


# charge Q = T3R + (B-L)/2: spectra on the 4 and on the 3 (up to an overall sign)
Q4_SPEC = np.sort(np.array([1 / 6, 1 / 6, 1 / 6, -1 / 2]))
Q3_SPEC = np.array([-1.0, 0.0, 1.0])


def charge_test(psi, ntry=60, rng=None, tol=1e-6):
    """Is some G-conjugate of Q = T3R + (B-L)/2 in the stabiliser? Minimise the spectral distance of X in stab
    (colour part on the 4, SU(2)_R part on the 3) to Q's spectra. Returns the minimum distance (0 => charge kept)."""
    from scipy.optimize import minimize
    rng = rng or np.random.default_rng(7)
    d, ker, _ = stabiliser(psi)
    if d == 0:
        return np.inf, d
    T4ker = np.einsum('ka,aij->kij', ker[:, :15], T4)          # colour parts of the basis elements
    L3ker = np.einsum('ka,aij->kij', ker[:, 15:], L3)

    def dist(c, sgn):
        X4 = np.einsum('k,kij->ij', c, T4ker)
        X3 = np.einsum('k,kij->ij', c, L3ker)
        e4 = np.sort(np.linalg.eigvalsh(X4))
        e3 = np.sort(np.linalg.eigvalsh(X3))
        return np.sum((e4 - sgn * Q4_SPEC[::(1 if sgn > 0 else -1)]) ** 2) + np.sum((e3 - Q3_SPEC) ** 2)

    best = np.inf
    for sgn in (1, -1):
        for _ in range(ntry):
            res = minimize(dist, rng.normal(size=d), args=(sgn,), method="Nelder-Mead",
                           options={"xatol": 1e-12, "fatol": 1e-14, "maxiter": 20000})
            best = min(best, res.fun)
    return best, d
