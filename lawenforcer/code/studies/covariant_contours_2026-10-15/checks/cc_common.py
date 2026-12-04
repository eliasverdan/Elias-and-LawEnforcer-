"""Shared helpers for the covariant-contour checks CC01-CC05 (15 Oct 2026).

Conventions are those of the 13 Oct signature-transition study (../../signature_transition_2026-10-13/
checks/st_common.py), so that numbers can be compared directly:
- KSW path g_theta = diag(e^{i theta}, 1, 1, 1), theta in [0, pi]: Euclidean at 0, Lorentzian (mostly
  plus) at pi.  A path that rotates another time direction is Lam^T g_theta Lam with Lam a real Lorentz
  transformation (same Lorentzian endpoint, different Euclidean start).
- sqrt(det g_theta) = e^{i theta/2} (continuous branch; unchanged by real unimodular Lam).
- DeWitt form G_lam(h,k) = tr(g^-1 h g^-1 k) + lam tr(g^-1 h) tr(g^-1 k); lam = -1/2 unless stated.
- Fierz-Pauli symbol Q_k(h1,h2): ST06's fp_symbol, equal to the gauge-metric paper's Q_k.
- Gauge-fixing functional v_beta(h) = h g^-1 k - beta k tr(g^-1 h) (covector).  Action symbol, as in ST06.h:
      S_{alpha,beta}(k; h1, h2) = -sqrt(g) [ Q_k(h1,h2) - (1/alpha) v(h1) g^-1 v(h2) ].
  (alpha, beta) = (1, 1/2) is Feynman-de Donder, where S = 1/2 c(k) sqrt(g) G_{-1/2}, c(k) = g^ab k_a k_b.
- For a real 10-plane Gamma with real basis b_a, the mode pair (k, -k) converges iff Re[S(k; b_a, b_b)] is
  positive definite (13 Oct referee 1.1).  Gamma may now depend on k ("per-k contour"); Gamma_{-k} = Gamma_k.
- Real gauge directions at a real covector k: N_k^R = { k (.) (g xi) : xi in R^4 } (real diffeomorphisms,
  delta h_ab = k_a xi_b + k_b xi_a with xi_b = g_bc xi^c).
- The per-k (LMS-transported) contour:
      Gamma_k(theta) = N_k^R  (+)  lift_beta( C_k(theta) ),
      C_k(theta) = { A sigma A : sigma real symmetric traceless 3x3 } (+) i R gamma   in Sym^2(ker k),
  with P a delta_ref-orthonormal real basis of ker k (delta_ref = the Euclidean start of the path),
  gamma = P^T g P, A the principal square root of gamma (symmetric), and lift_beta(s) the unique h with
  P^T h P = s and v_beta(h) = 0 (beta != 1, c(k) != 0).  At theta = 0 this is the LMS rule: gauge
  directions real, k-transverse traceless real, k-transverse trace rotated by i.
"""
from __future__ import annotations

import itertools
import json
import math
import platform
import sys
from dataclasses import dataclass, field, asdict
from pathlib import Path

import numpy as np
import scipy
import scipy.linalg as sla

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
ST_DIR = HERE.parents[1] / "signature_transition_2026-10-13" / "checks"

# ---------------------------------------------------------------- record keeping (st_common style)


@dataclass
class Check:
    cid: str
    statement: str
    tier: str
    passed: bool
    measured: str
    tolerance: str


@dataclass
class Recorder:
    script: str
    checks: list = field(default_factory=list)

    def add(self, cid, statement, tier, passed, measured="", tolerance=""):
        c = Check(cid, statement, tier, bool(passed), str(measured), str(tolerance))
        self.checks.append(c)
        flag = "PASS" if c.passed else "FAIL"
        print(f"[{flag}] {cid} ({tier}) {statement}")
        if measured:
            print(f"        measured: {measured}   tolerance: {tolerance}")
        sys.stdout.flush()
        return c.passed

    def finish(self):
        n = len(self.checks)
        k = sum(c.passed for c in self.checks)
        print(f"\n{self.script}: {k}/{n} checks passed")
        payload = {"script": self.script, "python": sys.version.split()[0], "numpy": np.__version__,
                   "scipy": scipy.__version__, "platform": platform.platform(), "passed": k, "total": n,
                   "checks": [asdict(c) for c in self.checks]}
        (OUT / f"{self.script}.json").write_bytes(json.dumps(payload, indent=1, ensure_ascii=False).encode("utf-8"))
        return k == n


def banner(title):
    line = "=" * 78
    print(line)
    print(title)
    print(f"python {sys.version.split()[0]}  numpy {np.__version__}  scipy {scipy.__version__}")
    print(line)


# ---------------------------------------------------------------- base path and forms

ETA = np.diag([-1.0, 1.0, 1.0, 1.0]).astype(complex)


def g_path(theta, Lam=None):
    g = np.diag([np.exp(1j * theta), 1.0, 1.0, 1.0]).astype(complex)
    if Lam is not None:
        g = Lam.T @ g @ Lam
    return g


def sqrt_det(theta):
    return np.exp(0.5j * theta)


def boost(rapidity, axis=1):
    """Real Lorentz boost Lam (Lam^T eta Lam = eta) mixing t with spatial axis `axis`."""
    L = np.eye(4)
    ch, sh = math.cosh(rapidity), math.sinh(rapidity)
    L[0, 0] = L[axis, axis] = ch
    L[0, axis] = L[axis, 0] = sh
    return L


def odot(k, x):
    return np.outer(k, x) + np.outer(x, k)


def G_form(g, h1, h2, lam=-0.5):
    gi = np.linalg.inv(g)
    return np.trace(gi @ h1 @ gi @ h2) + lam * np.trace(gi @ h1) * np.trace(gi @ h2)


def cfac(g, k):
    return k @ np.linalg.inv(g) @ k


def fp(g, k, h1, h2):
    """Fierz-Pauli symbol (ST06 fp_symbol): -1/2<k,k>(tr H1H2 - t1 t2) + <kh1,kh2> - 1/2(t1 h2(k,k) + t2 h1(k,k))."""
    gi = np.linalg.inv(g)
    k2 = k @ gi @ k
    hh = np.trace(gi @ h1 @ gi @ h2)
    kh1, kh2 = h1 @ gi @ k, h2 @ gi @ k
    t1, t2 = np.trace(gi @ h1), np.trace(gi @ h2)
    kkh1, kkh2 = k @ gi @ h1 @ gi @ k, k @ gi @ h2 @ gi @ k
    return -0.5 * k2 * hh + kh1 @ gi @ kh2 - 0.5 * (kkh1 * t2 + kkh2 * t1) + 0.5 * k2 * t1 * t2


def vgf(g, k, h, beta):
    gi = np.linalg.inv(g)
    return h @ gi @ k - beta * k * np.trace(gi @ h)


def S_sym(g, sq, k, h1, h2, alpha, beta):
    gi = np.linalg.inv(g)
    return -sq * (fp(g, k, h1, h2) - (vgf(g, k, h1, beta) @ gi @ vgf(g, k, h2, beta)) / alpha)


def gram(fun, basis):
    n = len(basis)
    M = np.zeros((n, n), dtype=complex)
    for a in range(n):
        for b in range(a, n):
            M[a, b] = M[b, a] = fun(basis[a], basis[b])
    return M


def S_gram(g, sq, k, basis, alpha=1.0, beta=0.5):
    return gram(lambda h1, h2: S_sym(g, sq, k, h1, h2, alpha, beta), basis)


def min_re_eig(M):
    return float(np.linalg.eigvalsh(0.5 * (M.real + M.real.T)).min())


def inertia(S, tol=1e-9):
    w = np.linalg.eigvalsh(0.5 * (S + S.T))
    sc = max(1.0, float(np.max(np.abs(w))))
    return (int(np.sum(w > tol * sc)), int(np.sum(w < -tol * sc)), int(np.sum(np.abs(w) <= tol * sc)))


# ---------------------------------------------------------------- the per-k contour


def ker_basis(k, ref=None):
    """Basis P (4x3) of ker k = {v : k.v = 0}, orthonormal for ref (real k: real P with P^T ref P = 1;
    complex k: the bilinear analogue P^T P = 1, a holomorphic choice)."""
    k = np.asarray(k)
    Nb = sla.null_space(k.reshape(1, -1))
    if np.iscomplexobj(k) and np.max(np.abs(k.imag)) > 0:
        # bilinear (not Hermitian) orthonormalisation for complex k
        Nb = sla.null_space(k.reshape(1, -1))
        Gm = Nb.T @ Nb
        return Nb @ np.linalg.inv(sym_sqrtm(Gm))
    Nb = Nb.real
    R = np.eye(4) if ref is None else np.asarray(ref, dtype=float)
    Gm = Nb.T @ R @ Nb
    w, V = np.linalg.eigh(Gm)
    return Nb @ V @ np.diag(w ** -0.5) @ V.T


def sym_sqrtm(M):
    A = sla.sqrtm(M)
    return 0.5 * (A + A.T)


def sigma_basis():
    """6 matrices: 5 real traceless (orthonormal for tr(s s')) and i I / sqrt(6) (ADM norm +1)."""
    out = []
    for (i, j) in [(0, 1), (0, 2), (1, 2)]:
        m = np.zeros((3, 3), dtype=complex)
        m[i, j] = m[j, i] = 1 / math.sqrt(2)
        out.append(m)
    out.append(np.diag([1, -1, 0]).astype(complex) / math.sqrt(2))
    out.append(np.diag([1, 1, -2]).astype(complex) / math.sqrt(6))
    out.append(1j * np.eye(3) / math.sqrt(6))
    return out


def quotient_frame(g, k, ref=None):
    """(P, gamma_P, A) with A^2 = gamma_P = P^T g P, A the principal (symmetric) square root."""
    P = ker_basis(k, ref)
    gam = P.T @ g @ P
    A = sym_sqrtm(gam)
    return P, gam, A


def lift_matrix(g, k, P, beta):
    """The 10 x 10 linear map h -> (P^T h P (upper triangle), v_beta(h)); invertible iff beta != 1 and c(k) != 0."""
    idx = [(i, j) for i in range(4) for j in range(i, 4)]
    gi = np.linalg.inv(g)
    cols = []
    for (i, j) in idx:
        E = np.zeros((4, 4), dtype=complex)
        E[i, j] = E[j, i] = 1.0
        r = P.T @ E @ P
        v = E @ gi @ k - beta * k * np.trace(gi @ E)
        cols.append(np.concatenate([[r[p, q] for p in range(3) for q in range(p, 3)], v]))
    return np.array(cols).T


def lift(g, k, P, sP, beta):
    """The unique symmetric h with P^T h P = sP and v_beta(h) = 0 (10 complex linear equations)."""
    idx = [(i, j) for i in range(4) for j in range(i, 4)]
    Mat = lift_matrix(g, k, P, beta)
    rhs = np.concatenate([[sP[p, q] for p in range(3) for q in range(p, 3)], np.zeros(4)])
    x = np.linalg.solve(Mat, rhs)
    h = np.zeros((4, 4), dtype=complex)
    for x_, (i, j) in zip(x, idx):
        h[i, j] = h[j, i] = x_
    return h


def gauge_basis(g, k):
    """Real gauge directions k (.) (g e_a), a = 0..3 (real diffeomorphisms)."""
    return [odot(k, g @ np.eye(4)[a]) for a in range(4)]


def per_k_contour(theta, k, beta=0.5, Lam=None, sigmas=None):
    """Returns (gauge_basis[4], physical_basis[6], data) for the per-k contour on the path Lam^T g_theta Lam."""
    g = g_path(theta, Lam)
    ref = None if Lam is None else (Lam.T @ Lam)
    P, gam, A = quotient_frame(g, k, ref)
    sig = sigma_basis() if sigmas is None else sigmas
    sPs = [A @ s @ A for s in sig]
    phys = [lift(g, k, P, sP, beta) for sP in sPs]
    return gauge_basis(g, k), phys, {"g": g, "P": P, "gamma": gam, "A": A, "sP": sPs}


def rand_real_k(rng, kind=None):
    """Random real covector; kind in {None, 'timelike', 'spacelike'} refers to the Lorentzian end."""
    while True:
        k = rng.normal(size=4)
        q = -k[0] ** 2 + k[1:] @ k[1:]
        if kind is None or (kind == "timelike" and q < -0.05) or (kind == "spacelike" and q > 0.05):
            return k / np.linalg.norm(k)


# ---------------------------------------------------------------- planes in Sym^2(C^4) = C^10 = R^20

IDX10 = [(i, j) for i in range(4) for j in range(i, 4)]


def coords(h):
    return np.array([h[i, j] for (i, j) in IDX10])


def plane_Q(basis):
    """Orthonormal basis (20 x m, real) of the real span of `basis` inside R^20."""
    Z = np.array([coords(b) for b in basis]).T
    R20 = np.vstack([Z.real, Z.imag])
    Q, Rr = np.linalg.qr(R20)
    return Q, Rr


def principal_angles(b1, b2):
    Q1, _ = plane_Q(b1)
    Q2, _ = plane_Q(b2)
    sv = np.clip(np.linalg.svd(Q1.T @ Q2, compute_uv=False), 0.0, 1.0)
    return np.sort(np.arccos(sv))[::-1]


def real_rank(basis, tol=1e-9):
    """rank of the real span of `basis` inside R^20 (SVD; unpivoted QR is not rank-revealing)."""
    Z = np.array([coords(b) for b in basis]).T
    s = np.linalg.svd(np.vstack([Z.real, Z.imag]), compute_uv=False)
    return int(np.sum(s > tol * max(1.0, s[0])))


def complex_cholesky_T(M):
    """T with T^T M T = 1 for a complex symmetric M (bilinear Cholesky M = L L^T, T = L^-T); generic pivots."""
    n = M.shape[0]
    L = np.zeros((n, n), dtype=complex)
    for j in range(n):
        L[j, j] = np.sqrt(M[j, j] - np.sum(L[j, :j] ** 2))
        for i in range(j + 1, n):
            L[i, j] = (M[i, j] - np.sum(L[i, :j] * L[j, :j])) / L[j, j]
    return np.linalg.inv(L).T


def theta_reflect(n_vec):
    """time reflection in the observer n (vector, eta(n,n) = -1): v -> v + 2 eta(n,v) n, acting on covariant
    2-tensors as h -> Th^T h Th with Th the same map (it is an eta-isometry and an involution)."""
    n_vec = np.asarray(n_vec, dtype=float)
    return np.eye(4) + 2 * np.outer(n_vec, ETA.real @ n_vec)


# ---------------------------------------------------------------- the 13 Oct slices (imported read-only)


def st_slices():
    """frame_slice (tetrad contour), pencil_slice, geometric_slice from the 13 Oct st_common."""
    sys.path.insert(0, str(ST_DIR))
    import st_common as stc          # noqa: E402  (no side effects beyond its own out/ folder)
    return stc


# ---------------------------------------------------------------- KO class of Cl(p, q), even p + q


def _paulis():
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    return s1, s2, s3, np.eye(2, dtype=complex)


def clifford_hermitian(d):
    s1, s2, s3, I2 = _paulis()
    m = d // 2
    out = []
    for j in range(m):
        for s in (s1, s2):
            mats = [s3] * j + [s] + [I2] * (m - 1 - j)
            M = np.array([[1.0 + 0j]])
            for x in mats:
                M = np.kron(M, x)
            out.append(M)
    return out


def ko_class(p, q, eta=+1, seed=0):
    """KO dimension of Cl(p,q) (gamma(v)^2 = +Q(v,v), J gamma J^-1 = eta gamma), from the signs (J^2, J chi J^-1),
    exactly as ST04.ko_of but for any even p + q.  Returns (ko, eps, eps'', rank_ratio)."""
    d = p + q
    H = clifford_hermitian(d)
    gs = [H[a] if a < p else 1j * H[a] for a in range(d)]
    Nn = gs[0].shape[0]
    idxs = [c for r in range(d + 1) for c in itertools.combinations(range(d), r)]

    def mono(idx):
        M = np.eye(Nn, dtype=complex)
        for a in idx:
            M = M @ gs[a]
        return M
    monos = [mono(i) for i in idxs]
    signs = [eta ** len(i) for i in idxs]
    rng = np.random.default_rng(seed)
    sols = []
    for _ in range(3):
        X = rng.normal(size=(Nn, Nn)) + 1j * rng.normal(size=(Nn, Nn))
        C = sum(s * m @ X @ np.linalg.inv(np.conj(m)) for m, s in zip(monos, signs)) / len(monos)
        sols.append(C)
    sv = np.linalg.svd(np.array([c.ravel() for c in sols]), compute_uv=False)
    C = sols[0] / np.sqrt(np.trace(sols[0] @ sols[0].conj().T).real / Nn)
    J2 = C @ np.conj(C)
    eps = 1 if np.allclose(J2, np.eye(Nn), atol=1e-9) else (-1 if np.allclose(J2, -np.eye(Nn), atol=1e-9) else 0)
    vol = mono(tuple(range(d)))
    chi = vol / np.sqrt((vol @ vol)[0, 0])
    tw = C @ np.conj(chi) @ np.linalg.inv(C)
    epp = 1 if np.allclose(tw, chi, atol=1e-9) else (-1 if np.allclose(tw, -chi, atol=1e-9) else 0)
    table = {(1, 1): 0, (-1, -1): 2, (-1, 1): 4, (1, -1): 6}
    return table.get((eps, epp)), eps, epp, float(sv[1] / sv[0])
