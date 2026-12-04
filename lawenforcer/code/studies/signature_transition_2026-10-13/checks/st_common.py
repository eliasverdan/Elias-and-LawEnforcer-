"""Shared helpers for the signature-transition checks (ST01-ST09), 13 Oct 2026.

Conventions (stated once, used everywhere):
- Base indices 0..3, index 0 = time.  The KSW path is g_theta = diag(e^{i theta}, 1, 1, 1),
  theta in [0, pi]: Euclidean at theta = 0, Lorentzian (mostly plus) at theta = pi.
- Fibre form (trace-reversed DeWitt, lambda = -1/2), complex BILINEAR (no conjugation):
      G_g(h, k) = tr(g^-1 h g^-1 k) - 1/2 tr(g^-1 h) tr(g^-1 k).
- Weighted form F = sqrt(det g) * G with the branch sqrt(det g_theta) = e^{i theta/2}
  (continuous from +1 at theta = 0).
- A "slice" is a real 10-dimensional subspace Gamma of Sym^2(C^4), given by a list of
  10 complex symmetric 4x4 matrices (a real basis of Gamma).  F restricted to Gamma is
  the complex symmetric 10x10 Gram matrix F_ab = F(b_a, b_b).
- Allowable (fibre level): Re(F|Gamma) positive definite.

Every check records (id, statement, tier, passed, measured, tolerance).  Tiers:
  proved     = exact/analytic (sympy or an exact identity), numerics only illustrate;
  verified   = numerical with the stated tolerance;
  conditional= holds under a stated condition;
  conjectural= not established.
"""
from __future__ import annotations

import json
import math
import platform
import sys
from dataclasses import dataclass, field, asdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)

# ---------------------------------------------------------------- record keeping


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
        return c.passed

    def finish(self):
        n = len(self.checks)
        k = sum(c.passed for c in self.checks)
        print(f"\n{self.script}: {k}/{n} checks passed")
        payload = {
            "script": self.script,
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "platform": platform.platform(),
            "passed": k,
            "total": n,
            "checks": [asdict(c) for c in self.checks],
        }
        (OUT / f"{self.script}.json").write_bytes(
            json.dumps(payload, indent=1, ensure_ascii=False).encode("utf-8"))
        return k == n


# ---------------------------------------------------------------- linear algebra


def sym(i, j, n=4):
    """Real symmetric matrix unit (E_ij + E_ji)/sqrt2 for i != j, E_ii for i == j."""
    m = np.zeros((n, n), dtype=complex)
    if i == j:
        m[i, i] = 1.0
    else:
        m[i, j] = m[j, i] = 1.0 / math.sqrt(2.0)
    return m


def g_theta(theta):
    return np.diag([np.exp(1j * theta), 1.0, 1.0, 1.0]).astype(complex)


def sqrt_det_g(theta):
    """Continuous branch of sqrt(det g_theta), +1 at theta = 0."""
    return np.exp(0.5j * theta)


def G_form(g, h, k):
    gi = np.linalg.inv(g)
    return np.trace(gi @ h @ gi @ k) - 0.5 * np.trace(gi @ h) * np.trace(gi @ k)


def gram(g, basis, weight=1.0):
    n = len(basis)
    M = np.zeros((n, n), dtype=complex)
    for a in range(n):
        for b in range(a, n):
            M[a, b] = M[b, a] = weight * G_form(g, basis[a], basis[b])
    return M


def inertia(S, tol=1e-10):
    """(n_plus, n_minus, n_zero) of a real symmetric matrix."""
    w = np.linalg.eigvalsh(0.5 * (S + S.T))
    scale = max(1.0, float(np.max(np.abs(w))))
    return (int(np.sum(w > tol * scale)), int(np.sum(w < -tol * scale)),
            int(np.sum(np.abs(w) <= tol * scale)))


def is_pos_def(S, tol=1e-12):
    w = np.linalg.eigvalsh(0.5 * (S + S.T))
    return bool(np.min(w) > tol), float(np.min(w))


# ---------------------------------------------------------------- the standard bases

STATIC_NAMES = ["h12", "h13", "h23", "d1", "d2"]
SHIFT_NAMES = ["h01", "h02", "h03"]


def static_modes():
    d1 = np.diag([0, 1, -1, 0]).astype(complex) / math.sqrt(2)
    d2 = np.diag([0, 1, 1, -2]).astype(complex) / math.sqrt(6)
    return [sym(1, 2), sym(1, 3), sym(2, 3), d1, d2]


def shift_modes():
    return [sym(0, 1), sym(0, 2), sym(0, 3)]


def geometric_slice():
    """Coordinate-real basis of Sym^2(R^4): 5 static, 3 shifts, E00, s/3 (s = spatial trace).

    The (E00, s/3) normalisation is the one in which the 2D-block determinants of the brief
    come out as -cos^4(theta/2)/3 and -sin^4(theta/2)/3."""
    e00 = np.zeros((4, 4), dtype=complex)
    e00[0, 0] = 1
    s3 = np.diag([0, 1, 1, 1]).astype(complex) / 3.0
    return static_modes() + shift_modes() + [e00, s3]


def ell_mode(theta):
    """g_theta-traceless lapse mode: frame components diag(3,-1,-1,-1)/sqrt12, i.e. coordinate
    components diag(3 e^{i theta}, -1, -1, -1)/sqrt12."""
    return np.diag([3 * np.exp(1j * theta), -1, -1, -1]).astype(complex) / math.sqrt(12.0)


def conformal_mode(theta, chi):
    """e^{i chi} g_theta / 2: the conformal (trace) direction rotated by the contour angle chi."""
    return np.exp(1j * chi) * g_theta(theta) / 2.0


def chi_item3(theta):
    """Contour angle of the conformal mode fixed by 'conformal norm phase = shift norm phase'."""
    return 0.5 * (math.pi - theta)


def pencil_slice(theta, chi=None):
    """The brief's Result-3 contour: static and shifts coordinate-real, ell_theta, rotated g."""
    if chi is None:
        chi = chi_item3(theta)
    return static_modes() + shift_modes() + [ell_mode(theta), conformal_mode(theta, chi)]


def frame_slice(theta, chi=0.5 * math.pi):
    """Tetrad-real slice: components real in the g_theta-orthonormal frame
    e_0 = e^{-i theta/2} d_0, e_i = d_i; conformal mode rotated by chi (GHP: pi/2).

    h_coord(d_mu, d_nu) = e^{i theta n/2} h_frame(e_mu, e_nu), n = number of time indices."""
    ph = np.exp(0.5j * theta)
    shifts = [ph * m for m in shift_modes()]
    return static_modes() + shifts + [ell_mode(theta), conformal_mode(theta, chi)]


V_PLUS = list(range(5)) + [8]      # static + ell  (indices in pencil/frame slices)
V_MINUS = [5, 6, 7, 9]             # shifts + conformal


def F_on(slice_basis, theta):
    return gram(g_theta(theta), slice_basis, weight=sqrt_det_g(theta))


def real_stabiliser_dim(F, tol=1e-9):
    """dim of {X in gl(n,R): X^T F + F X = 0} for complex symmetric F (as real conditions)."""
    n = F.shape[0]
    A, B = F.real, F.imag
    rows = []
    for M in (A, B):
        # linear map X -> X^T M + M X, vectorised
        L = np.zeros((n * n, n * n))
        for p in range(n):
            for q in range(n):
                X = np.zeros((n, n))
                X[p, q] = 1.0
                L[:, p * n + q] = (X.T @ M + M @ X).ravel()
        rows.append(L)
    L = np.vstack(rows)
    s = np.linalg.svd(L, compute_uv=False)
    return int(np.sum(s < tol * max(1.0, s[0])))


def eigenphases_definite(F):
    """Eigen-phases (mod 2pi, in (-pi, pi]) of a complex symmetric form F = A + iB on R^n
    whose pencil is definite after some rotation.  Returns sorted phases or None if no
    rotation e^{-i psi} F has positive definite real part (scan of psi)."""
    best = None
    for psi in np.linspace(-math.pi, math.pi, 721):
        R = (np.exp(-1j * psi) * F).real
        ok, mn = is_pos_def(R, tol=1e-12)
        if ok and (best is None or mn > best[1]):
            best = (psi, mn)
    if best is None:
        return None
    psi = best[0]
    Fr = np.exp(-1j * psi) * F
    A, B = Fr.real, Fr.imag
    Lc = np.linalg.cholesky(0.5 * (A + A.T))
    Li = np.linalg.inv(Lc)
    T = Li @ (0.5 * (B + B.T)) @ Li.T
    t = np.linalg.eigvalsh(T)
    ph = np.angle(np.exp(1j * (psi + np.arctan(t))))
    return np.sort(ph)


def phase_multiset_distance(p, q):
    """Minimal max-distance on the circle between two equal-size multisets of phases
    (optimal matching via sorting on the circle; brute force over cyclic shifts)."""
    p = np.sort(np.mod(p, 2 * math.pi))
    q = np.sort(np.mod(q, 2 * math.pi))
    n = len(p)
    best = 1e9
    for s in range(n):
        qq = np.roll(q, s)
        d = np.abs(np.angle(np.exp(1j * (p - qq))))
        best = min(best, float(np.max(d)))
    return best


def banner(title):
    line = "=" * 78
    print(line)
    print(title)
    print(f"python {sys.version.split()[0]}  numpy {np.__version__}")
    print(line)
