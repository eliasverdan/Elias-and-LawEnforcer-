#!/usr/bin/env python3
"""Exact lattice quadratic action for the Gate 761B gauge sector, second certificate: the mode-space blocks are
checked against the position-space action order by order in eps, a Hermitisation error in the first certificate
is found and corrected, and the kinetic residue zeta_1 is re-extracted with an assembly fast enough for four
meshes and the full momentum quadrature.

WHAT WAS WRONG IN THE FIRST CERTIFICATE (GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_CERTIFICATE.py).  The
action of that certificate is right: its position-space form is exactly gauge invariant at finite amplitude, and
that check is repeated here.  Its MODE-SPACE blocks are not the quadratic form of that action.  Two of the
curvature terms are not perfect squares,

    C1 = (h/2) < phi_F ad(M45) a5 , d_x a5 >_{m1}          C3 = < phi_F ad(M45) a5 , U R a_x >_{m1},

and a bilinear form that lands in the mode block (n, m) has to be completed by the adjoint of the block (m, n):

    H^{(n,m)} = ( X^{(n,m)} + X^{(m,n)}^dag ) / 2                                                       (correct)

The first certificate completed each block with its OWN adjoint, X^{(n,m)} + X^{(n,m)}^dag.  For n = m and for
even couplings the two agree, but phi_F^{(+1)} = -phi_F^{(-1)} is odd in the mode shift, so for the (0, +-1)
blocks the two prescriptions differ in sign and by a factor two, the assembled Hessian is not Hermitian
(H^{(1,0)} != H^{(0,1)}^dag by the whole C1 + C3 contribution, 2e-4 to 7e-4 of the largest block entry), and the
quadratic form misses the action at order eps k.  Every check of the first certificate was blind to this: T1
lives at k = 0 where phi_F vanishes, the eps = 0 check has no phi_F, and the position-space Ward identity never
touches the mode blocks.  The error feeds the O(k^2) coefficient directly: the second-order integrand changes
sign in the ultraviolet tail and by factors between 0.07 and 40 at low momentum, so the kinetic residue, the
tail coefficient, the subtracted value and the Nielsen sum-rule test of the first round are all superseded by
this certificate.

THE ASSEMBLY.  Every eps-independent matrix product (the transverse masses, the covariant-gradient products
Q_i^T m1 Q_j, the curvature products, the gauge-fixing products, the ghost products) is formed once per mesh and
angle; each mode block is then a scalar combination of these matrices, collected directly into eps-order buckets
through the monomial expansion of cos(kx) and cos^2(kx).  No five-point stencil, no dense product at assembly
time.  In legacy mode the class reproduces the first certificate's blocks to rounding (check ii), which is how
the two are tied together; the corrected mode differs from it only in the Hermitisation of C1 and C3.

VERIFICATION (all in this certificate):
 (i)   the position-space action is exactly gauge invariant at finite amplitude (as in the first certificate);
 (ii)  legacy mode reproduces the first certificate's blocks and its second-order value to rounding;
 (iii) THE NEW CHECK: on real three-mode configurations, with and without perpendicular momentum, the eps^0,
       eps^1 and eps^2 coefficients of the position-space action equal sum_{n,m} v_n^dag H_o^{(n,m)} v_m of the
       corrected blocks to the stencil error (1e-7), while the legacy blocks miss the eps^1 and eps^2
       coefficients by 1e-3 to 7e-2 and are not Hermitian;
 (iv)  at eps = 0 the functional equals the derived consistent quartet of the junction-boundary certificate and
       is exactly xi-independent;
 (v)   T1: gamma_2(0) = V''/4 pointwise and exactly xi-independent;
 (vi)  the size of the correction on the second-order integrand, point by point, legacy against corrected;
 (vii) the phi_F sign convention of the pair formula for the neighbour at p - k: the connected form is evaluated
       in the mode-label convention of the first certificate and in the momentum-shift convention, and the two
       integrated k^2 coefficients are compared (they differ by a surface term of the sharp cutoff only).
then zeta_1 in the connected shift-invariant form on four meshes, continuum-first, with the ultraviolet
asymptote subtracted at mu* = 1/L, at xi = 1 and xi = 3, the family point W = 4 W_0 and the combination with
the fermion pilot.  Progress is printed and every completed (theta_0, xi) block is checkpointed.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

AUDIT_DIR = Path(__file__).resolve().parent
V1_PATH = AUDIT_DIR / "GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_CERTIFICATE.py"
DERIVATION_PATH = AUDIT_DIR / "GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_CERTIFICATE.py"
FERMION_RESULT = AUDIT_DIR / "GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_RESULT.json"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_RESULT.json"
EXPECTED = {
    "GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_CERTIFICATE.py": "1DDC22123E407D9A362468D62C949326C2218AF08FC3B9C10AE28EE02C905D25",
    "GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_CERTIFICATE.py": "98631CFA658CCEB18978917A1F2B4ADBC9D572767987E258628472646B9FB061",
}
SUPERSEDED = {
    "GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_RESULT.json": "9959DB2087EC9AD93F8BC5FA4EB23C73E828768F1E12874E5653A5CA70AC4B5C",
    "GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_CERTIFICATE.py": None,
    "GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_RESULT.json": None,
}
K_HAT = np.array([1.0, 0.0, 0.0, 0.0])
MODES = (-1, 0, 1)
LRANGE = (-2, -1, 0, 1, 2)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


for _name, _expected in EXPECTED.items():
    if sha256(AUDIT_DIR / _name) != _expected:
        raise AssertionError(f"{_name} changed")
v1 = load_module("gate761b_exact_v1", V1_PATH)          # hash-pinned first certificate: action, position space, pilot module
gp = v1.gp
node_pickers, link_block, PositionSpace = v1.node_pickers, v1.link_block, v1.PositionSpace


def cj(d: int) -> tuple:
    """Monomial expansion of the background Fourier coefficient at mode shift d: (basis index j, eps power, value).

    U(x) = u0 + eps cos(kx) u1 + eps^2 cos^2(kx) u2; cos = (e^{ikx} + e^{-ikx})/2, cos^2 = 1/2 + (e^{2ikx} + e^{-2ikx})/4.
    """
    if d == 0:
        return ((0, 0, 1.0), (2, 2, 0.5))
    if abs(d) == 1:
        return ((1, 1, 0.5),)
    if abs(d) == 2:
        return ((2, 2, 0.25),)
    return ()


def _acc(cur: Any, mat: np.ndarray) -> np.ndarray:
    return mat if cur is None else cur + mat


class FastExactAction:
    """The exact quadratic action in mode space from precomputed eps-independent products.

    Blocks are in the convention S = sum_{n,m} v_n^dag H^{(n,m)} v_m for a field sum_n v_n e^{i p_n . x} on the
    background theta(x) = theta_0 + eps cos(kx).  legacy=True reproduces the first certificate's blocks (C1 and C3
    completed within the block); legacy=False assembles the raw bilinear forms and completes them across the block
    pair, H^{(n,m)} = (X^{(n,m)} + X^{(m,n)}^dag)/2, the unique Hermitian form that reproduces the action.
    """

    def __init__(self, mesh: Any, theta0: float, xi: float = 1.0, legacy: bool = False, cache_size: int = 12):
        self.mesh, self.theta0, self.xi, self.legacy = mesh, theta0, xi, legacy
        self.L, self.h = mesh.L, mesh.L / mesh.nl
        left, right = node_pickers(mesh)
        left_h, right_h = node_pickers(mesh, scale=True)
        ad = link_block(mesh, mesh.adM)
        m1, E, E0, pen = mesh.m1, mesh.ltrans, mesh.e0, mesh.penalty
        self.m1, self.pen = m1, pen
        self.nt, self.n1, self.n0 = E.shape[1], mesh.n_links, E0.shape[1]
        self.dim = 4 * self.nt + self.n1
        self.sl_a = [slice(mu * self.nt, (mu + 1) * self.nt) for mu in range(4)]
        self.sl_5 = slice(4 * self.nt, self.dim)
        u0 = gp.matrix_exp(self.h * theta0 / self.L * mesh.adM).real
        u1 = (self.h / self.L) * (u0 @ mesh.adM)
        u2 = 0.5 * (self.h / self.L) ** 2 * (u0 @ mesh.adM @ mesh.adM)
        ul = [link_block(mesh, u0, short_identity=True), link_block(mesh, u1), link_block(mesh, u2)]
        zero = [np.zeros((mesh.dim_l, mesh.dim_l))] * mesh.nl
        mz = mesh.covariant_mass(zero)
        lam = [mesh.covariant_mass([u] * mesh.nl) - mz for u in (u0, u1, u2)]
        B = [ul[0] @ right_h - left_h, ul[1] @ right_h, ul[2] @ right_h]     # covariant gradient P, eps-expanded
        Lam = [mz + lam[0], lam[1], lam[2]]                                    # covariant consistent mass, eps-expanded
        Om = np.linalg.inv(E0.T @ Lam[0] @ E0)                               # fixed Omega = M0(eps = 0)^-1
        QB = [b @ E for b in B]
        self.Mt = [E.T @ l @ E for l in Lam]
        self.M0 = [E0.T @ l @ E0 for l in Lam]
        Wa = [E0.T @ l @ E for l in Lam]
        W5 = [E0.T @ b.T @ m1 for b in B]
        self.QQ = [[QB[i].T @ m1 @ QB[j] for j in range(3)] for i in range(3)]
        self.QM = [QB[i].T @ m1 for i in range(3)]
        self.QMA = [QB[i].T @ m1 @ ad for i in range(3)]
        self.AURE = [ad.T @ m1 @ ul[j] @ right @ E for j in range(3)]
        self.WaWa = [[Wa[i].T @ Om @ Wa[j] for j in range(3)] for i in range(3)]
        self.WaW5 = [[Wa[i].T @ Om @ W5[j] for j in range(3)] for i in range(3)]
        self.W5W5 = [[W5[i].T @ Om @ W5[j] for j in range(3)] for i in range(3)]
        self.KK = [[E0.T @ B[i].T @ m1 @ B[j] @ E0 for j in range(3)] for i in range(3)]
        self.M1AD, self.ADTM1, self.ADTM1AD = m1 @ ad, ad.T @ m1, ad.T @ m1 @ ad
        self.cache_size = cache_size
        self._inv_cache: dict = {}
        self._pair_cache: dict = {}

    def pf(self, d: int, k: float):
        """Fourier coefficient of phi_F = -eps k sin(kx)/L at mode shift d: (eps power, value); only d = +-1."""
        if d == 1:
            return (1, 1j * k / (2.0 * self.L))
        if d == -1:
            return (1, -1j * k / (2.0 * self.L))
        return None

    # ------------------------------------------------------------------ raw blocks
    def bosonic_orders(self, momenta: dict, n: int, m: int, k: float, xi: float | None = None,
                       include_gf: bool = True, lrange: tuple = LRANGE) -> dict:
        """eps^0, eps^1, eps^2 coefficients of the raw block X^{(n,m)} (legacy: the first certificate's block)."""
        xi = self.xi if xi is None else xi
        h = self.h
        pn, pm = momenta[n], momenta[m]
        aa = {o: [[None] * 4 for _ in range(4)] for o in (0, 1, 2)}
        cross = {o: [None] * 4 for o in (0, 1, 2)}      # (a_mu, a5)
        cross_t = {o: [None] * 4 for o in (0, 1, 2)}    # (a5, a_mu)
        fifth: dict = {o: None for o in (0, 1, 2)}

        # (mu nu) sector with the covariant consistent mass, plus the junction penalty
        pdot = float(pn @ pm)
        for (j, pw, v) in cj(n - m):
            for rho in range(4):
                for sig in range(4):
                    coef = 0.5 * ((pdot if rho == sig else 0.0) - pm[rho] * pn[sig])
                    if coef != 0.0:
                        aa[pw][rho][sig] = _acc(aa[pw][rho][sig], coef * v * self.Mt[j])
        if n == m:
            for rho in range(4):
                aa[0][rho][rho] = _acc(aa[0][rho][rho], 0.5 * self.pen)

        # 1/2 |F^(1)|^2 summed over the field-strength mode l;  F^(1)_l = sum_n G^{(l,n)} v_n
        for l in lrange:
            cn, cm = cj(l - n), cj(l - m)
            for (i, pi, vi) in cn:
                for (j, pj, vj) in cm:
                    o = pi + pj
                    if o <= 2:
                        blk = 0.5 * vi * vj * self.QQ[i][j]
                        for rho in range(4):
                            aa[o][rho][rho] = _acc(aa[o][rho][rho], blk)
            pfn, pfm = self.pf(l - n, k), self.pf(l - m, k)
            for mu in range(4):
                sn, sm = [], []                      # a5 columns of G_mu^{(l,n)}, G_mu^{(l,m)}: (power, value, kind)
                if l == n:
                    sn.append((0, 1j * momenta[l][mu], "I"))
                if mu == 0 and pfn is not None:
                    sn.append((pfn[0], -h * pfn[1], "AD"))       # h [a5, F^bg]
                if l == m:
                    sm.append((0, 1j * momenta[l][mu], "I"))
                if mu == 0 and pfm is not None:
                    sm.append((pfm[0], -h * pfm[1], "AD"))
                for (i, pi, vi) in cn:
                    for (pw, val, kind) in sm:
                        o = pi + pw
                        if o <= 2:
                            cross[o][mu] = _acc(cross[o][mu], 0.5 * vi * val * (self.QM[i] if kind == "I" else self.QMA[i]))
                for (pw, val, kind) in sn:
                    for (j, pj, vj) in cm:
                        o = pw + pj
                        if o <= 2:
                            cross_t[o][mu] = _acc(cross_t[o][mu], 0.5 * np.conj(val) * vj * (self.QM[j].T if kind == "I" else self.QMA[j].T))
                for (pw1, v1_, k1) in sn:
                    for (pw2, v2_, k2) in sm:
                        o = pw1 + pw2
                        if o <= 2:
                            base = {("I", "I"): self.m1, ("I", "AD"): self.M1AD, ("AD", "I"): self.ADTM1, ("AD", "AD"): self.ADTM1AD}[(k1, k2)]
                            fifth[o] = _acc(fifth[o], 0.5 * np.conj(v1_) * v2_ * base)

        # <F^bg, F^(2)>.  C1 = (h/2) <phi_F ad a5, d_x a5>: raw (5,5) entry of the block (n, m)
        c = self.pf(m - n, k)
        if c is not None:
            x5 = 0.5 * h * np.conj(c[1]) * 1j * pm[0] * self.ADTM1
            fifth[c[0]] = _acc(fifth[c[0]], (x5 + x5.conj().T) if self.legacy else x5)
        # C2 = -(h^2/2) |[a5, F^bg]|^2: a perfect square, Hermitian as it stands
        acc = 0.0
        for l in LRANGE:
            a_, b_ = self.pf(l - n, k), self.pf(l - m, k)
            if a_ is not None and b_ is not None:
                acc += np.conj(a_[1]) * b_[1]
        if acc != 0.0:
            fifth[2] = _acc(fifth[2], -0.5 * h * h * acc * self.ADTM1AD)
        # C3 = <phi_F ad a5, U R a_x>: raw (a5, a_x) entry of the block (n, m)
        for l in LRANGE:
            cc = self.pf(l - n, k)
            if cc is None:
                continue
            for (j, pj, vj) in cj(l - m):
                o = cc[0] + pj
                if o <= 2:
                    blk = np.conj(cc[1]) * vj * self.AURE[j]
                    cross_t[o][0] = _acc(cross_t[o][0], blk)
                    if self.legacy:
                        cross[o][0] = _acc(cross[o][0], blk.conj().T)

        # gauge fixing (1/2 xi) G^dag Omega G, G_l = i p_l . <a>_l + P^T m1 a5 |_l : a perfect square
        if include_gf:
            for l in lrange:
                if l not in momenta:
                    continue                      # modes l = +-2 enter only at eps order >= 3
                cn, cm = cj(l - n), cj(l - m)
                pl = momenta[l]
                for (i, pi, vi) in cn:
                    for (j, pj, vj) in cm:
                        o = pi + pj
                        if o > 2:
                            continue
                        f = (0.5 / xi) * vi * vj
                        for rho in range(4):
                            for sig in range(4):
                                if pl[rho] != 0.0 and pl[sig] != 0.0:
                                    aa[o][rho][sig] = _acc(aa[o][rho][sig], f * pl[rho] * pl[sig] * self.WaWa[i][j])
                            if pl[rho] != 0.0:
                                cross[o][rho] = _acc(cross[o][rho], f * (-1j * pl[rho]) * self.WaW5[i][j])
                                cross_t[o][rho] = _acc(cross_t[o][rho], f * (1j * pl[rho]) * self.WaW5[j][i].T)
                        fifth[o] = _acc(fifth[o], f * self.W5W5[i][j])

        out = {}
        for o in (0, 1, 2):
            H = np.zeros((self.dim, self.dim), dtype=complex)
            for rho in range(4):
                for sig in range(4):
                    if aa[o][rho][sig] is not None:
                        H[self.sl_a[rho], self.sl_a[sig]] = aa[o][rho][sig]
                if cross[o][rho] is not None:
                    H[self.sl_a[rho], self.sl_5] = cross[o][rho]
                if cross_t[o][rho] is not None:
                    H[self.sl_5, self.sl_a[rho]] = cross_t[o][rho]
            if fifth[o] is not None:
                H[self.sl_5, self.sl_5] = fifth[o]
            out[o] = H
        return out

    def blocks_h(self, momenta: dict, n: int, m: int, k: float, xi: float | None = None,
                 include_gf: bool = True, lrange: tuple = LRANGE) -> dict:
        """The block H^{(n,m)} order by order: legacy as the first certificate, else (X^{(n,m)} + X^{(m,n)}^dag)/2."""
        x_nm = self.bosonic_orders(momenta, n, m, k, xi, include_gf, lrange)
        if self.legacy:
            return x_nm
        if n == m:
            return {o: 0.5 * (x_nm[o] + x_nm[o].conj().T) for o in (0, 1, 2)}
        x_mn = self.bosonic_orders(momenta, m, n, k, xi, include_gf, lrange)
        return {o: 0.5 * (x_nm[o] + x_mn[o].conj().T) for o in (0, 1, 2)}

    def ghost_orders(self, momenta: dict, n: int, m: int) -> dict:
        """K_gh = K5(eps) + p^2 M0(eps): a perfect square, Hermitian block by block."""
        out = {o: np.zeros((self.n0, self.n0), dtype=complex) for o in (0, 1, 2)}
        for d1 in LRANGE:
            for (i, pi, vi) in cj(d1):
                for (j, pj, vj) in cj((n - m) - d1):
                    o = pi + pj
                    if o <= 2:
                        out[o] += vi * vj * self.KK[i][j]
        pdot = float(momenta[n] @ momenta[m])
        for (j, pj, vj) in cj(n - m):
            out[pj] += pdot * vj * self.M0[j]
        return out

    # ------------------------------------------------------------------ second-order machinery (formulas of the first certificate)
    def _inv(self, kind: str, p: np.ndarray, xi: float) -> np.ndarray:
        key = (kind, round(float(p[0]), 12), round(float(p[1]), 12), xi)
        hit = self._inv_cache.get(key)
        if hit is None:
            momenta = {-1: p, 0: p, 1: p}
            if kind == "bos":
                hit = np.linalg.inv(self.blocks_h(momenta, 0, 0, 0.0, xi)[0])       # H0^{(0,0)} does not depend on k
            else:
                hit = np.linalg.inv(self.ghost_orders(momenta, 0, 0)[0])
            if len(self._inv_cache) >= self.cache_size:
                self._inv_cache.pop(next(iter(self._inv_cache)))
            self._inv_cache[key] = hit
        return hit

    def pair_value(self, pa: np.ndarray, pb: np.ndarray, k: float, xi: float | None = None, sign: int = 1) -> complex:
        """F(pa, pb): centre mode at pa, neighbour mode at pb, background wavenumber sign*k in phi_F.

        In the mode-label convention (sign = +1, the first certificate) the neighbour always carries phi_F^{(+1)};
        sign = -1 gives the momentum-shift convention for a neighbour at pa - k.
        """
        xi = self.xi if xi is None else xi
        key = (round(float(pa[0]), 12), round(float(pa[1]), 12), round(float(pb[0]), 12), round(float(pb[1]), 12), round(sign * k, 12), xi)
        hit = self._pair_cache.get(key)
        if hit is not None:
            return hit
        momenta = {-1: pb, 0: pa, 1: pb}
        ks = sign * k
        value = 0.0
        for kind, weight in (("bos", 0.5), ("gh", -1.0)):
            if kind == "bos":
                c00 = self.blocks_h(momenta, 0, 0, ks, xi)
                c0p = self.blocks_h(momenta, 0, 1, ks, xi)[1]
                cp0 = self.blocks_h(momenta, 1, 0, ks, xi)[1] if self.legacy else c0p.conj().T
            else:
                c00 = self.ghost_orders(momenta, 0, 0)
                c0p = self.ghost_orders(momenta, 0, 1)[1]
                cp0 = self.ghost_orders(momenta, 1, 0)[1]
            inv0, invn = self._inv(kind, pa, xi), self._inv(kind, pb, xi)
            centre = np.sum(inv0 * c00[2].T)                                   # trace(inv0 @ H2)
            link = -0.5 * np.sum((inv0 @ c0p) * (invn @ cp0).T)               # -1/2 trace(inv0 H1 invn H1')
            value += weight * (0.5 * centre + link)
        self._pair_cache[key] = complex(value)
        return complex(value)

    def second_order(self, p: np.ndarray, k: float, xi: float | None = None, convention: str = "label") -> dict:
        """eps^2 coefficient of the effective action at momentum p in the connected shift-invariant form."""
        modes = {0: p, 1: p + k * K_HAT, -1: p - k * K_HAT}
        if k == 0.0:
            f00 = self.pair_value(p, p, 0.0, xi)
            total = naive = 2.0 * f00
        elif convention == "label":
            f00 = self.pair_value(p, p, k, xi)
            naive = self.pair_value(p, modes[1], k, xi) + self.pair_value(p, modes[-1], k, xi)
            total = 2.0 * f00
            for n in (1, -1):
                total += 0.5 * (self.pair_value(p, modes[n], k, xi) + self.pair_value(modes[n], p, k, xi)
                                - f00 - self.pair_value(modes[n], modes[n], k, xi))
        else:   # momentum-shift convention: the n = -1 family is the k -> -k mirror of the n = +1 family
            total = self.pair_value(p, p, k, xi, 1) + self.pair_value(p, p, k, xi, -1)
            naive = self.pair_value(p, modes[1], k, xi, 1) + self.pair_value(p, modes[-1], k, xi, -1)
            for n in (1, -1):
                total += 0.5 * (self.pair_value(p, modes[n], k, xi, n) + self.pair_value(modes[n], p, k, xi, n)
                                - self.pair_value(p, p, k, xi, n) - self.pair_value(modes[n], modes[n], k, xi, n))
        return {"total": float(np.real(total)), "total_naive": float(np.real(naive)), "imaginary": float(abs(np.imag(total)))}

    def constant_functional(self, p: np.ndarray, xi: float | None = None) -> float:
        xi = self.xi if xi is None else xi
        momenta = {-1: p, 0: p, 1: p}
        hb = self.blocks_h(momenta, 0, 0, 0.0, xi)[0]
        kg = self.ghost_orders(momenta, 0, 0)[0]
        return float(0.5 * np.linalg.slogdet(hb)[1] - np.linalg.slogdet(kg)[1])


# ---------------------------------------------------------------------- helpers
def hermitian_defect(blocks: dict) -> float:
    """max over blocks and orders of |H^{(n,m)} - H^{(m,n)}^dag| relative to the largest block entry."""
    scale = max(np.abs(b[o]).max() for b in blocks.values() for o in (0, 1, 2))
    return float(max(np.abs(blocks[(n, m)][o] - blocks[(m, n)][o].conj().T).max() for (n, m) in blocks for o in (0, 1, 2)) / scale)


def mode_versus_position(mesh: Any, theta0: float, k: float, q: float, xi: float, legacy: bool,
                         d: float = 1e-2, seed: int = 5) -> dict:
    """Check (iii): eps^o coefficients of the position-space action on a real three-mode configuration against
    sum_{n,m} v_n^dag H_o^{(n,m)} v_m.  q is the perpendicular momentum (y-direction); the field is
    sum_n v_n e^{i(nkx + qy)} + c.c., whose mode set is {(nk, q)} with amplitudes v_n and {(nk, -q)} with
    amplitudes conj(v_{-n}); for q = 0 the single set with v_0 real and v_{-1} = conj(v_1)."""
    ny = 1 if q == 0.0 else 8
    ps = PositionSpace(mesh, theta0, k, nx=32, ny=ny, qy=(q if q != 0.0 else 1.0))
    rng = np.random.default_rng(seed)
    xs = ps.x.reshape(-1, 1, 1)
    ys = ps.y.reshape(1, -1, 1)

    def cfg(shape: tuple) -> tuple:
        v = {n: 0.3 * (rng.normal(size=shape) + 1j * rng.normal(size=shape)) for n in MODES}
        if q == 0.0:
            v[0] = v[0].real.astype(complex)
            v[-1] = np.conj(v[1])
            f = sum(np.real(v[n] * np.exp(1j * n * k * xs)) for n in MODES)
        else:
            f = 2.0 * sum(np.real(v[n] * np.exp(1j * (n * k * xs + q * ys))) for n in MODES)
        return f, v

    drawn = [cfg((ps.nt,)) for _ in range(4)]
    ahat = np.stack([f for f, _ in drawn])
    amodes = [v for _, v in drawn]
    a5_x, a5modes = cfg((ps.n1,))

    def vec(n: int) -> np.ndarray:
        return np.concatenate([amodes[mu][n] for mu in range(4)] + [a5modes[n]])

    fast = FastExactAction(mesh, theta0, xi, legacy=legacy)

    def mode_sum(qsign: float, vecs: dict) -> tuple:
        momenta = {n: np.array([n * k, qsign * q, 0.0, 0.0]) for n in MODES}
        blocks = {(n, m): fast.blocks_h(momenta, n, m, k, xi, include_gf=False) for n in MODES for m in MODES}
        return ({o: sum(np.vdot(vecs[n], blocks[(n, m)][o] @ vecs[m]) for (n, m) in blocks) for o in (0, 1, 2)},
                hermitian_defect(blocks))

    if q == 0.0:
        mode, defect = mode_sum(0.0, {n: vec(n) for n in MODES})
    else:
        plus, d1 = mode_sum(+1.0, {n: vec(n) for n in MODES})
        minus, d2 = mode_sum(-1.0, {n: np.conj(vec(-n)) for n in MODES})
        mode, defect = {o: plus[o] + minus[o] for o in (0, 1, 2)}, max(d1, d2)
    f = {e: ps.action(ahat, a5_x, e * d) for e in (-2, -1, 0, 1, 2)}
    pos = {0: f[0],
           1: (f[-2] - 8 * f[-1] + 8 * f[1] - f[2]) / (12 * d),
           2: 0.5 * (-f[-2] + 16 * f[-1] - 30 * f[0] + 16 * f[1] - f[2]) / (12 * d * d)}
    return {"theta0": theta0, "k": k, "q_perp": q, "xi": xi, "legacy": legacy,
            "position_space": {str(o): float(pos[o]) for o in (0, 1, 2)},
            "mode_space": {str(o): float(mode[o].real) for o in (0, 1, 2)},
            "mode_space_imaginary": float(max(abs(mode[o].imag) for o in (0, 1, 2))),
            "relative_difference": {str(o): float(abs(pos[o] - mode[o].real) / max(abs(pos[o]), 1e-300)) for o in (0, 1, 2)},
            "hermiticity_defect": defect}


def extrapolations(by_mesh: dict, weights: np.ndarray) -> dict:
    """Continuum-first extrapolations of a pointwise table: Richardson in h^2 on each adjacent mesh pair, the
    three-point a + b/n^2 + c/n^4 fit on the three finest meshes, and the headline (Richardson on the two finest,
    the rule of the first certificate)."""
    meshes = sorted(by_mesh)
    out: dict = {"integrate_first_by_mesh": {str(nl): float(weights @ by_mesh[nl]) for nl in meshes}}
    for a, b in zip(meshes[:-1], meshes[1:]):
        out[f"richardson_{a}_{b}"] = float(weights @ ((by_mesh[b] * b * b - by_mesh[a] * a * a) / (b * b - a * a)))
    if len(meshes) >= 3:
        n = np.array(meshes[-3:], dtype=float)
        V = np.vstack([np.ones(3), n ** -2, n ** -4]).T
        coef = np.linalg.solve(V, np.stack([by_mesh[m_] for m_ in meshes[-3:]]))
        out["three_point_h2_h4"] = float(weights @ coef[0])
    if len(meshes) >= 2:
        out["continuum_first"] = out[f"richardson_{meshes[-2]}_{meshes[-1]}"]
    else:
        out["continuum_first"] = out["integrate_first_by_mesh"][str(meshes[-1])]
    return out


def richardson_scalar(values: dict) -> float:
    return v1.richardson(values)


# ---------------------------------------------------------------------- main
def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    parser.add_argument("--meshes", type=int, nargs="+", default=[6, 12, 18, 24])
    parser.add_argument("--thetas", type=float, nargs="+", default=[0.71, 1.37])
    parser.add_argument("--ks", type=float, nargs="+", default=[0.1, 0.2])
    parser.add_argument("--xis", type=float, nargs="+", default=[1.0, 3.0])
    parser.add_argument("--radial", type=int, default=5, help="radial Gauss nodes per panel of the momentum quadrature")
    parser.add_argument("--angular", type=int, default=4, help="angular Gauss nodes of the momentum quadrature")
    parser.add_argument("--resume", action="store_true", help="reuse completed (theta_0, xi) blocks from the checkpoint file")
    parser.add_argument("--dev", action="store_true", help="development pass: one legacy-equivalence point, no family point")
    arguments = parser.parse_args()
    started = time.perf_counter()
    for name, expected in EXPECTED.items():
        if sha256(AUDIT_DIR / name) != expected:
            raise AssertionError(f"{name} changed")
    derivation = load_module("gate761b_exact_v2_derivation", DERIVATION_PATH)
    base = gp.load_module("gate761b_exact_v2_base", gp.BASE_PATH)
    transverse = gp.load_module("gate761b_exact_v2_transverse", gp.ASSEMBLY_PATH)
    family = gp.load_module("gate761b_exact_v2_family", gp.FAMILY_CERT)
    card = json.loads(gp.CARD_PATH.read_text(encoding="utf-8"))
    package = json.loads(gp.PACKAGE_PATH.read_text(encoding="utf-8"))
    L = float(card["geometry"]["long_length"])
    ns, nl0 = 2, arguments.meshes[0]
    checks: dict[str, Any] = {}
    checkpoint = arguments.output.with_name(arguments.output.stem + ".partial.json")

    def mesh_of(nl: int, card_: dict = card, twist: float = 0.0) -> Any:
        return gp.Mesh(base, transverse, card_, package, ns, nl, twist=twist)

    def log(msg: str) -> None:
        print(f"[{time.perf_counter() - started:8.1f}s] {msg}", flush=True)

    mesh6 = mesh_of(nl0)

    # ---- (i) exact gauge invariance of the position-space action at finite amplitude (as in the first certificate)
    log("check (i): position-space gauge invariance")
    rng = np.random.default_rng(11)
    ward_rows, worst_ward = {}, 0.0
    for kk, qy in ((0.37, 0.8), (0.1, 0.8), (1.0, 2.5)):
        ps = PositionSpace(mesh6, 0.71, kk, nx=32, ny=8, qy=qy)

        def band(shape: tuple) -> np.ndarray:
            f = np.zeros((ps.nx, ps.ny) + shape)
            xs = ps.x.reshape((-1, 1) + (1,) * len(shape))
            ys = ps.y.reshape((1, -1) + (1,) * len(shape))
            for n_ in (-2, -1, 0, 1, 2):
                for m_ in (-1, 0, 1):
                    f = f + np.cos(n_ * kk * xs + m_ * qy * ys) * (rng.normal(size=shape) * 0.25)
                    f = f + np.sin(n_ * kk * xs + m_ * qy * ys) * (rng.normal(size=shape) * 0.25)
            return f

        ahat = np.stack([band((ps.nt,)) for _ in range(4)])
        a5 = band((ps.n1,))
        phihat = band((ps.n0,))
        for e in (0.05, 0.23, 0.6):
            d1a, d1a5 = ps.delta1(phihat, e)
            cross = ps.action(ahat + d1a, a5 + d1a5, e) - ps.action(ahat, a5, e) - ps.action(d1a, d1a5, e)
            nterm = ps.linear_of_delta2(ahat, a5, phihat, e)
            lin1 = ps.linear(np.einsum('ij,xyj->xyi', ps.E, d1a[0]), d1a5, e)
            rel = abs(cross + nterm) / max(max(abs(cross), abs(nterm)), 1e-300)
            worst_ward = max(worst_ward, rel)
            ward_rows[f"k={kk:g}|qy={qy:g}|eps={e:g}"] = {"S2_cross": cross, "S1_delta2": nterm, "sum": cross + nterm,
                                                        "relative": rel, "S1_of_delta1_phi": lin1}
    checks["position_space_ward_identity"] = {"rows": ward_rows, "worst_relative": worst_ward}

    # ---- (ii) legacy mode reproduces the first certificate's blocks and second-order value
    log("check (ii): legacy fast assembly against the first certificate's blocks")
    eq_rows, worst_eq = {}, 0.0
    combos = ((0.8, 0.7, 1.0),) if arguments.dev else ((0.8, 0.7, 1.0), (3.0, 1.9, 3.0))
    k_eq = arguments.ks[0]
    slow_action = v1.ExactAction(mesh6, arguments.thetas[0], 1.0)
    fast_legacy = FastExactAction(mesh6, arguments.thetas[0], 1.0, legacy=True)
    for pm, ang, xi_ in combos:
        pa = pm * np.array([math.cos(ang), math.sin(ang), 0.0, 0.0])
        pb = pa + k_eq * K_HAT
        sb = slow_action.blocks(pa, pb, k_eq, xi_)
        momenta = {-1: pb, 0: pa, 1: pb}
        worst = 0.0
        for tag, n, m, orders in (("00", 0, 0, (0, 1, 2)), ("0p", 0, 1, (1,)), ("p0", 1, 0, (1,)), ("pp", 1, 1, (0,))):
            fb = fast_legacy.blocks_h(momenta, n, m, k_eq, xi_, lrange=MODES)
            fg = fast_legacy.ghost_orders(momenta, n, m)
            for o in orders:
                worst = max(worst, np.abs(sb["bos_" + tag][o] - fb[o]).max() / max(1.0, np.abs(sb["bos_" + tag][o]).max()),
                            np.abs(sb["gh_" + tag][o] - fg[o]).max() / max(1.0, np.abs(sb["gh_" + tag][o]).max()))
        s_slow = slow_action.second_order(pa, k_eq, xi_)["total"]
        s_fast = fast_legacy.second_order(pa, k_eq, xi_)["total"]
        rel_so = abs(s_slow - s_fast) / max(abs(s_slow), 1e-300)
        worst_eq = max(worst_eq, worst, rel_so)
        eq_rows[f"p={pm:g}|xi={xi_:g}"] = {"worst_block_relative": worst, "second_order_first_certificate": s_slow,
                                         "second_order_fast_legacy": s_fast, "second_order_relative": rel_so}
    checks["legacy_equivalence_with_first_certificate"] = {"rows": eq_rows, "worst_relative": worst_eq}

    # ---- (iii) THE NEW CHECK: mode-space blocks against the position-space action, order by order in eps
    log("check (iii): mode-space blocks against the position-space action")
    mvp_rows, worst_corrected, worst_legacy, worst_defect_corrected, worst_defect_legacy = [], 0.0, 0.0, 0.0, 0.0
    for th, kk, q in ((0.71, 0.1, 0.0), (0.71, 0.37, 0.0), (1.37, 0.2, 0.0), (0.71, 0.2, 0.8), (1.37, 0.37, 2.5)):
        for legacy in (True, False):
            row = mode_versus_position(mesh6, th, kk, q, 1.0, legacy)
            mvp_rows.append(row)
            worst_o12 = max(row["relative_difference"]["1"], row["relative_difference"]["2"])
            if legacy:
                worst_legacy = max(worst_legacy, worst_o12)
                worst_defect_legacy = max(worst_defect_legacy, row["hermiticity_defect"])
            else:
                worst_corrected = max(worst_corrected, worst_o12, row["relative_difference"]["0"])
                worst_defect_corrected = max(worst_defect_corrected, row["hermiticity_defect"])
            log(f"   theta0={th} k={kk} q={q} {'legacy   ' if legacy else 'corrected'}: rel diff eps^1 {row['relative_difference']['1']:.2e} "
                f"eps^2 {row['relative_difference']['2']:.2e}  hermiticity defect {row['hermiticity_defect']:.2e}")
    checks["mode_space_equals_position_space"] = {
        "rows": mvp_rows, "worst_relative_corrected": worst_corrected, "worst_relative_legacy_orders_1_2": worst_legacy,
        "worst_hermiticity_defect_corrected": worst_defect_corrected, "worst_hermiticity_defect_legacy": worst_defect_legacy,
        "stencil": "five-point, step 1e-2 in eps, error O(1e-8) on the eps^2 coefficient"}

    # ---- (iv) eps = 0 against the derived consistent quartet, and exact xi-independence
    log("check (iv): eps = 0 against the derived quartet")
    eps0, worst_eps0, worst_xi0 = {}, 0.0, 0.0
    for theta in (arguments.thetas[0], 2.5):
        qt = derivation.ConsistentQuartet(mesh_of(nl0, twist=theta))
        q0 = derivation.ConsistentQuartet(mesh_of(nl0, twist=0.0))
        ct, c0 = FastExactAction(mesh6, theta), FastExactAction(mesh6, 0.0)
        for pm in (0.5, 2.0, 6.0):
            p = pm * np.array([math.cos(0.7), math.sin(0.7), 0.0, 0.0])
            ref = qt.gamma_consistent(pm, 1.0) - q0.gamma_consistent(pm, 1.0)
            vals = {f"{xi:g}": ct.constant_functional(p, xi) - c0.constant_functional(p, xi) for xi in (1.0, 3.0, 0.5)}
            worst_eps0 = max(worst_eps0, abs(ref - vals["1"]) / max(1.0, abs(ref)))
            worst_xi0 = max(worst_xi0, max(vals.values()) - min(vals.values()))
            eps0[f"theta={theta:g}|p={pm:g}"] = {"derivation_certificate": ref, "exact_action_by_xi": vals}
    checks["eps0_versus_derivation_and_xi_independence"] = {"rows": eps0, "worst_relative_difference": worst_eps0, "worst_xi_spread": worst_xi0}

    # ---- (v) T1: gamma_2(0) = V''/4 pointwise and exactly xi-independent
    log("check (v): T1")
    t1, worst_t1_xi, worst_t1_v = {}, 0.0, 0.0
    d = 1e-3
    for theta in arguments.thetas:
        acts = {s: FastExactAction(mesh6, theta + s * d) for s in (-1, 0, 1)}
        for pm in (0.5, 2.0, 6.0):
            p = pm * np.array([math.cos(0.7), math.sin(0.7), 0.0, 0.0])
            g2, vpp = {}, {}
            for xi in (1.0, 3.0, 0.5):
                g2[f"{xi:g}"] = acts[0].second_order(p, 0.0, xi)["total"]
                vpp[f"{xi:g}"] = (acts[1].constant_functional(p, xi) - 2 * acts[0].constant_functional(p, xi)
                                  + acts[-1].constant_functional(p, xi)) / d ** 2 / 4.0
            worst_t1_xi = max(worst_t1_xi, max(g2.values()) - min(g2.values()))
            worst_t1_v = max(worst_t1_v, max(abs(g2[s] - vpp[s]) for s in g2))
            t1[f"theta={theta:g}|p={pm:g}"] = {"gamma_2_at_k0_by_xi": g2, "V_second_derivative_over_4_by_xi": vpp}
    checks["T1_gamma2_at_k0_equals_Vpp_over_4"] = {
        "rows": t1, "worst_xi_spread": worst_t1_xi, "worst_difference_from_Vpp_over_4": worst_t1_v,
        "note": "the constant-angle background is a solution, so this must hold exactly; the residual against V''/4 is the O(d^2) finite-difference error of V''"}

    # ---- (vi) the size of the correction on the second-order integrand
    log("check (vi): legacy against corrected second-order integrand")
    lvc = []
    for th in arguments.thetas:
        fl, fc = FastExactAction(mesh6, th, 1.0, legacy=True), FastExactAction(mesh6, th, 1.0)
        for pm in (0.8, 3.0, 8.0):
            p = pm * np.array([math.cos(0.7), math.sin(0.7), 0.0, 0.0])
            for kk in arguments.ks:
                for xi_ in arguments.xis:
                    a, b = fl.second_order(p, kk, xi_)["total"], fc.second_order(p, kk, xi_)["total"]
                    lvc.append({"theta0": th, "p": pm, "k": kk, "xi": xi_, "legacy": a, "corrected": b})
    checks["legacy_versus_corrected_second_order"] = {"rows": lvc, "mesh": nl0}

    # ---- (vii) the phi_F sign convention for the neighbour at p - k, integrated over the grid
    points, weights = gp.momentum_grid(arguments.radial, arguments.angular)
    log(f"check (vii): pair-formula sign convention over the {len(points)}-point grid")
    conv_rows = {}
    fc = FastExactAction(mesh6, arguments.thetas[0], 1.0)
    g0 = float(weights @ np.array([fc.second_order(pt, 0.0, 1.0)["total"] for pt in points]))
    for kk in arguments.ks:
        lab = np.array([fc.second_order(pt, kk, 1.0)["total"] for pt in points])
        neg = np.array([fc.second_order(pt, -kk, 1.0)["total"] for pt in points])
        shf = np.array([fc.second_order(pt, kk, 1.0, convention="shift")["total"] for pt in points])
        conv_rows[f"k={kk:g}"] = {
            "integrated_label_convention_minus_k0": float(weights @ lab) - g0,
            "integrated_shift_convention_minus_k0": float(weights @ shf) - g0,
            "relative_difference_of_conventions": float(abs(weights @ (lab - shf)) / max(abs(weights @ lab - g0), 1e-300)),
            "pointwise_evenness_in_k_max_relative": float(np.abs(lab - neg).max() / max(np.abs(lab).max(), 1e-300)),
            "integrated_odd_part": float(weights @ (lab - neg)) / 2.0}
        fc._pair_cache.clear()
    checks["pair_formula_sign_convention"] = {
        "rows": conv_rows, "mesh": nl0, "theta0": arguments.thetas[0], "xi": 1.0,
        "note": "label = the first certificate's convention (the neighbour always carries phi_F^{(+1)}); shift = phi_F sign follows the momentum shift; the odd cross terms cancel pointwise in the label convention and only after integration in the shift convention, so the two differ by a surface term of the sharp cutoff"}

    # ---- main tables
    results: dict[str, Any] = {}
    if arguments.resume and checkpoint.exists():
        results = json.loads(checkpoint.read_text(encoding="utf-8"))["results"]
        log(f"resumed {len(results)} completed block(s) from {checkpoint.name}")
    zeta_tree = 2.0 * float(card["bulk_gauge"]["long"]["coefficients"]["Spin5"])
    for theta0 in arguments.thetas:
        for xi in arguments.xis:
            key = f"{theta0:.6f}|xi={xi:g}"
            if key in results:
                continue
            actions = {nl: FastExactAction(mesh_of(nl), theta0, xi) for nl in arguments.meshes}
            kset = [0.0] + list(arguments.ks)
            tables = {k: {nl: np.zeros(len(points)) for nl in arguments.meshes} for k in kset}
            naive_tables = {k: {nl: np.zeros(len(points)) for nl in arguments.meshes} for k in kset}
            timings = {}
            for nl, act in actions.items():
                t0 = time.perf_counter()
                for i, pt in enumerate(points):
                    for k in kset:
                        so = act.second_order(pt, k, xi)
                        tables[k][nl][i] = so["total"]
                        naive_tables[k][nl][i] = so["total_naive"]
                    if (i + 1) % 10 == 0 or i + 1 == len(points):
                        log(f"   theta0={theta0} xi={xi:g} nl={nl}: {i + 1}/{len(points)} points, {time.perf_counter() - t0:.0f}s")
                timings[f"nl={nl}"] = time.perf_counter() - t0
                act._pair_cache.clear()
            per_k = {f"{k:.6f}": extrapolations(tables[k], weights) for k in kset}
            g20 = per_k["0.000000"]
            variants = [v_ for v_ in g20 if v_ != "integrate_first_by_mesh"]
            zetas = {kk: 4.0 * L * L * (v_["continuum_first"] - g20["continuum_first"]) / float(kk) ** 2 for kk, v_ in per_k.items() if float(kk) > 0}
            zetas_by_variant = {var: {kk: 4.0 * L * L * (v_[var] - g20[var]) / float(kk) ** 2 for kk, v_ in per_k.items() if float(kk) > 0} for var in variants}
            zetas_by_mesh = {str(nl): {kk: 4.0 * L * L * (v_["integrate_first_by_mesh"][str(nl)] - g20["integrate_first_by_mesh"][str(nl)]) / float(kk) ** 2
                                       for kk, v_ in per_k.items() if float(kk) > 0} for nl in arguments.meshes}
            naive_cf = {k: extrapolations(naive_tables[k], weights)["continuum_first"] for k in kset}
            zetas_naive = {f"{k:.6f}": 4.0 * L * L * (v_ - naive_cf[0.0]) / k ** 2 for k, v_ in naive_cf.items() if k > 0}
            ks_sorted = sorted(zetas, key=float)
            k1, k2 = float(ks_sorted[0]), float(ks_sorted[1])
            zeta_k0 = (zetas[ks_sorted[0]] * k2 ** 2 - zetas[ks_sorted[1]] * k1 ** 2) / (k2 ** 2 - k1 ** 2)
            # ultraviolet asymptote of the k-dependent coefficient
            k_ref = min(arguments.ks)
            rows = []
            for pm in (4.0, 6.0, 8.0, 10.0, 13.0):
                pt = pm * np.array([math.cos(0.7), math.sin(0.7), 0.0, 0.0])
                by_mesh = {nl: act.second_order(pt, k_ref, xi)["total"] - act.second_order(pt, 0.0, xi)["total"] for nl, act in actions.items()}
                dc = richardson_scalar(by_mesh)
                rows.append({"p": pm, "d_times_p3_over_k2": dc * pm ** 3 / k_ref ** 2,
                             "by_mesh": {str(nl): v_ * pm ** 3 / k_ref ** 2 for nl, v_ in by_mesh.items()}})
            plateau = [r_["d_times_p3_over_k2"] for r_ in rows if r_["p"] >= 8.0]
            c_asym = float(np.mean(plateau))
            a_lin = 4.0 * L * L * c_asym / (8.0 * math.pi ** 2)
            p_max = float(max(np.linalg.norm(pt) for pt in points))
            zeta_sub = zeta_k0 - a_lin * (p_max - 1.0 / L)
            results[key] = {
                "theta0": theta0, "xi": xi, "by_k": per_k, "zeta_1_by_k": zetas, "zeta_1_by_k_and_extrapolation": zetas_by_variant,
                "zeta_1_by_k_integrate_first_by_mesh": zetas_by_mesh,
                "zeta_1_k_to_0": zeta_k0, "zeta_1_naive_routing_by_k": zetas_naive,
                "ultraviolet_asymptote": {"rows": rows, "c_plateau_p_ge_8": c_asym, "plateau_spread": float(max(plateau) - min(plateau)),
                                          "linear_coefficient_per_unit_cutoff": a_lin, "grid_cutoff_p_max": p_max,
                                          "matching_scale_mu_star": 1.0 / L, "zeta_1_subtracted_at_matching_scale": zeta_sub},
                "timings_seconds": timings}
            checkpoint.write_text(json.dumps({"results": results}, indent=1, default=float) + chr(10), encoding="utf-8")
            log(f"block {key}: raw zeta_1 {zeta_k0:+.4f}, tail c {c_asym:+.4f}, subtracted {zeta_sub:+.4f}")
            del actions

    # ---- family point at xi = 1
    family_row: Any = None
    if not arguments.dev:
        log("family point W = 4 W_0")
        card_W, s_family = family.instantiate(card, 8.0 * math.pi)
        acts_W = {nl: FastExactAction(mesh_of(nl, card_W), arguments.thetas[0], 1.0) for nl in arguments.meshes}
        k_small = min(arguments.ks)
        g2w = {}
        for k in (0.0, k_small):
            by_mesh = {nl: np.asarray([a.second_order(pt, k, 1.0)["total"] for pt in points]) for nl, a in acts_W.items()}
            g2w[k] = extrapolations(by_mesh, weights)["continuum_first"]
        family_row = {"s": s_family, "zeta_1_at_smallest_k": 4.0 * L * L * (g2w[k_small] - g2w[0.0]) / k_small ** 2}
        del acts_W

    fermion = json.loads(FERMION_RESULT.read_text(encoding="utf-8")) if FERMION_RESULT.exists() else None
    combined, xi_dep = {}, {}
    for key, r_ in results.items():
        th = key.split("|")[0]
        g_sub = r_["ultraviolet_asymptote"]["zeta_1_subtracted_at_matching_scale"]
        f_sub = (fermion["results_by_theta0"][th]["ultraviolet_asymptote"]["zeta_1_subtracted_at_matching_scale"]
                 if fermion and th in fermion.get("results_by_theta0", {}) else None)
        combined[key] = {"gauge_subtracted": g_sub, "fermion_subtracted": f_sub,
                         "zeta_H_total_subtracted": (zeta_tree + g_sub + f_sub) if f_sub is not None else None}
    for theta0 in arguments.thetas:
        raw = {f"{xi:g}": results[f"{theta0:.6f}|xi={xi:g}"]["zeta_1_k_to_0"] for xi in arguments.xis}
        sub = {f"{xi:g}": results[f"{theta0:.6f}|xi={xi:g}"]["ultraviolet_asymptote"]["zeta_1_subtracted_at_matching_scale"] for xi in arguments.xis}
        xi_dep[f"{theta0:.6f}"] = {"zeta_1_raw_by_xi": raw, "zeta_1_subtracted_by_xi": sub,
                                   "raw_spread": max(raw.values()) - min(raw.values()),
                                   "subtracted_spread": max(sub.values()) - min(sub.values())}

    ward_ok = worst_ward < 1e-8
    eq_ok = worst_eq < 1e-10
    mvp_ok = worst_corrected < 1e-6 and worst_defect_corrected < 1e-12
    eps0_ok = worst_eps0 < 1e-9 and worst_xi0 < 1e-9
    t1_ok = worst_t1_xi < 1e-9 and worst_t1_v < 1e-5
    overall = bool(ward_ok and eq_ok and mvp_ok and eps0_ok and t1_ok)
    payload = {
        "result": ("PASS_EXACT_LATTICE_QUADRATIC_ACTION_V2__MODE-SPACE-BLOCKS-EQUAL-THE-POSITION-SPACE-ACTION-ORDER-BY-ORDER__"
                   "FIRST-CERTIFICATE-C1-C3-HERMITISATION-DEFECT-FOUND-AND-CORRECTED__FAST-ASSEMBLY-EQUALS-FIRST-CERTIFICATE-IN-LEGACY-MODE__"
                   f"WARD-EPS0-T1-EXACT__ZETA1-RE-EXTRACTED-ON-{len(arguments.meshes)}-MESHES-FULL-QUADRATURE" if overall else "FAIL_EXACT_LATTICE_QUADRATIC_ACTION_V2"),
        "defect_in_first_certificate": {
            "statement": "the curvature bilinears C1 = (h/2)<phi_F ad a5, d_x a5> and C3 = <phi_F ad a5, U R a_x> were completed within each mode block as X^{(n,m)} + X^{(n,m)}^dag; the quadratic form of the action requires (X^{(n,m)} + X^{(m,n)}^dag)/2",
            "why_invisible_before": "phi_F is odd in the mode shift, so the two prescriptions agree for n = m; T1 lives at k = 0 where phi_F = 0, the eps = 0 check has no phi_F, and the position-space Ward identity never touches the mode blocks",
            "measured": {"hermiticity_defect_of_the_first_certificate_blocks": worst_defect_legacy,
                         "relative_error_of_the_first_certificate_at_orders_eps1_eps2": worst_legacy,
                         "corrected_blocks_against_position_space": worst_corrected,
                         "corrected_blocks_hermiticity_defect": worst_defect_corrected},
            "affected": ["raw and subtracted zeta_1 of the first certificate", "its ultraviolet tail coefficient",
                         "the Nielsen circle sum-rule certificate, which imported those blocks"]},
        "construction": {
            "action": "unchanged from the first certificate: one gauge-invariant 5D Yang-Mills lattice action, h F_{mu5} = (d_mu V)V^-1 + Ad(V)a_mu^R - a_mu^L, V = exp(h a5) Vbar",
            "assembly": "all eps-independent products precomputed once per mesh and angle; blocks are scalar combinations collected into eps-order buckets through the monomial expansion of cos(kx), cos^2(kx); Hermitian completion across the block pair",
            "gauge_fixing": "G = i p.<a> + P^T m1 a5, weight (1/2 xi) G^dag Omega G with fixed Omega = M0(eps=0)^-1; ghost K_gh = K5(eps) + p^2 M0(eps)",
            "expansion": "exact second order in eps; connected shift-invariant form in the mode-label convention of the first certificate; continuum-first Richardson on the two finest meshes with the adjacent-pair and three-point extrapolations reported; asymptote subtracted at mu* = 1/L",
            "meshes": arguments.meshes, "xis": arguments.xis, "quadrature": {"radial": arguments.radial, "angular": arguments.angular, "points": len(points)}},
        "checks": checks,
        "results_by_theta0_and_xi": results,
        "gauge_parameter_dependence": xi_dep,
        "family_point_W_4W0_xi1": family_row,
        "zeta_tree": zeta_tree,
        "combined_with_fermion_pilot": combined,
        "interpretation": {
            "xi_independent": "the one-loop potential V(theta) at every theta, hence gamma_2(0) = V''/4 (check v)",
            "xi_dependent": "zeta_1 itself, through the Nielsen identity xi d(zeta_1)/dxi = -2 zeta_tree dX_0/dtheta on the classically flat direction",
            "physical_mass": "m_H^2 = L^2 V''(theta*)/(zeta_tree + zeta_1) with V'' of one-loop order; zeta_1 enters at relative one-loop order and the leading-order mass is exactly xi-independent"},
        "supersedes": {name: (sha256(AUDIT_DIR / name) if (AUDIT_DIR / name).exists() else None) for name in SUPERSEDED},
        "freeze": {"canonical_edits": 0, "card_changes": 0, "frozen_files_edited": 0},
        "hashes": {**{n: sha256(AUDIT_DIR / n) for n in EXPECTED},
                   gp.BASE_PATH.name: sha256(gp.BASE_PATH), gp.ASSEMBLY_PATH.name: sha256(gp.ASSEMBLY_PATH),
                   gp.CARD_PATH.name: sha256(gp.CARD_PATH), gp.PACKAGE_PATH.name: sha256(gp.PACKAGE_PATH),
                   gp.FAMILY_CERT.name: sha256(gp.FAMILY_CERT),
                   FERMION_RESULT.name: sha256(FERMION_RESULT) if FERMION_RESULT.exists() else None,
                   Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "elapsed_seconds": time.perf_counter() - started},
    }
    arguments.output.write_text(json.dumps(payload, indent=2, allow_nan=False, default=float) + chr(10), encoding="utf-8")
    print(json.dumps({"result": payload["result"], "ward_worst": worst_ward, "legacy_equivalence_worst": worst_eq,
                      "mode_vs_position_corrected": worst_corrected, "mode_vs_position_legacy": worst_legacy,
                      "hermiticity_defect_legacy": worst_defect_legacy, "hermiticity_defect_corrected": worst_defect_corrected,
                      "eps0_worst": worst_eps0, "eps0_xi_spread": worst_xi0, "T1_xi_spread": worst_t1_xi, "T1_vs_Vpp": worst_t1_v,
                      "sign_convention": conv_rows,
                      "zeta_1": {k: {"raw": v_["zeta_1_k_to_0"], "by_k": v_["zeta_1_by_k"], "by_extrapolation": v_["zeta_1_by_k_and_extrapolation"],
                                     "by_mesh": v_["zeta_1_by_k_integrate_first_by_mesh"], "naive": v_["zeta_1_naive_routing_by_k"],
                                     "sub": v_["ultraviolet_asymptote"]["zeta_1_subtracted_at_matching_scale"],
                                     "c": v_["ultraviolet_asymptote"]["c_plateau_p_ge_8"],
                                     "c_by_mesh": [r_["by_mesh"] for r_ in v_["ultraviolet_asymptote"]["rows"] if r_["p"] >= 8.0]} for k, v_ in results.items()},
                      "xi_dependence": xi_dep, "family": family_row, "combined": combined,
                      "elapsed": payload["runtime"]["elapsed_seconds"]}, indent=1, default=float))
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
