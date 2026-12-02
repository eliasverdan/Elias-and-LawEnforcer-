#!/usr/bin/env python3
"""Fermion derivative-background pilot: neutral, charged and coloured sectors with theta(x) = theta_0 + epsilon cos(k x).

The gauge derivative-background pilot extracted the one-loop correction to the
Wilson-angle kinetic residue from the electroweak gauge quartet.  The same
quantity receives fermion-loop contributions.  This certificate computes them
for every fermion sector of the assembly protocol (eq. 2: Xi_F = -2 R_e
- 6 R_u - 6 R_d - R_N) under the v2 boundary sign convention, with the frozen
engines' structure transcribed exactly:

* the Wilson background is carried in the bulk of the long edge, as the
  covariant derivative D_5 = d_5 - A_5 J on the (d, s) doublet with
  J = [[0, 1/2], [-1/2, 0]] and A_5 = theta(x)/L; for constant theta_0 this is
  exactly equivalent to the frozen far-end rotation exp(theta_0 J) (verified
  to machine precision, which also fixes the sign convention), and for
  theta(x) it couples Fourier modes p, p +- k in the constant-coefficient
  transfer exp(L G(epsilon)) of each family;
* the far Wentzell term, the junction kinetic term and the high edge are
  x-local and carry the mode momentum |p_n|;
* the neutral sector uses the chart-free 24 x 24 Nambu block with the v2
  all-left polarizations (Pf Khat = det X24), the charged and the two coloured
  sectors use the matching matrix in the L/R frame (frozen polarizations,
  Wentzell-signed coefficients), the coloured configurations being the frozen
  coloured engine's aliases of the Q=-1 API;
* the second order in epsilon is exact: the long-edge transfer is carried to
  its exact second Taylor order by the block-triangular (Frechet) exponential
  and A1, A2 are extracted from the three-mode operator as exact polynomial
  coefficients; the four-momentum integral is continuum (no fifth-direction
  mesh);
* Gamma_2(k) - Gamma_2(0) is evaluated in the connected form
  (1/2) sum_n [F(q0,qn) + F(qn,q0) - F(q0,q0) - F(qn,qn)], which is the exact
  second-order coefficient under any shift-invariant regularization and
  removes identically the routing-dependent O(Lambda^3 k^2) surface artefact
  that the |p|-growing far-end Wentzell pieces produce under a sharp
  four-momentum cutoff (the naive form is recorded for comparison);
* the ultraviolet asymptote of the k-dependent coefficient is measured and
  subtracted above the Card matching scale mu* = 1/L in the same scheme as
  the gauge pilot (regulator contract clause B').

Also certified here: the coloured characteristics are zero-free for q > 0
under v2 (kernel inertia (6,6) with a positive gap, no determinant sign
change), closing the "coloured sectors not run" gap of the spectral gate.
"""

from __future__ import annotations

import argparse
import copy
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
REPO_ROOT = AUDIT_DIR.parent
LOCAL_DEPS = REPO_ROOT / "tmp" / "gate761a_interval_deps"
if LOCAL_DEPS.exists():
    sys.path.insert(0, str(LOCAL_DEPS))
sys.path.insert(0, str(AUDIT_DIR))

CORE_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
COLOURED_PATH = AUDIT_DIR / "GATE761A_COLOURED_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
CONVENTION_PATH = AUDIT_DIR / "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py"
FAMILY_CERT = AUDIT_DIR / "GATE761B_NOFIT_LARGE_W_SCALING_FAMILY_CERTIFICATE.py"
GAUGE_RESULT = AUDIT_DIR / "GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_RESULT.json"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_RESULT.json"

EXPECTED_HASHES = {
    "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
    "GATE761A_SYNTHETIC_VALIDATION_CARD.json": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py": "4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07",
}
WEIGHTS = {"neutral": -1.0, "charged": -2.0, "up": -6.0, "down": -6.0}     # protocol eq. 2: Xi_F = -2 R_e - 6 R_u - 6 R_d - R_N
NM = 3          # modes -1, 0, +1
MODES = (-1, 0, 1)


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


def matrix_exp(a: np.ndarray) -> np.ndarray:
    """Scaling-and-squaring Taylor exponential (robust for defective matrices such as the Frechet block-triangular form)."""
    a = np.asarray(a, dtype=complex)
    norm = np.linalg.norm(a, 1)
    s = max(0, int(math.ceil(math.log2(norm / 0.25))) if norm > 0.25 else 0)
    b = a / (2.0 ** s)
    term = np.eye(a.shape[0], dtype=complex)
    out = term.copy()
    for k in range(1, 30):
        term = term @ b / k
        out += term
        if np.abs(term).max() < 1e-20 * max(1.0, np.abs(out).max()):
            break
    for _ in range(s):
        out = out @ out
    return out


def frechet_taylor(g0: np.ndarray, g1: np.ndarray, scale: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """T0, T1, T2 with exp(scale (g0 + eps g1)) = T0 + eps T1 + eps^2 T2 + O(eps^3), exactly via the block-triangular exponential."""
    n = g0.shape[0]
    z = np.zeros_like(g0)
    big = np.block([[g0, g1, z], [z, g0, g1], [z, z, g0]]) * scale
    e = matrix_exp(big)
    return e[:n, :n], e[:n, n:2 * n], e[:n, 2 * n:3 * n]


def bdiag(*blocks: np.ndarray) -> np.ndarray:
    n = sum(b.shape[0] for b in blocks)
    m = sum(b.shape[1] for b in blocks)
    out = np.zeros((n, m), dtype=complex)
    r = c = 0
    for b in blocks:
        out[r:r + b.shape[0], c:c + b.shape[1]] = b
        r += b.shape[0]
        c += b.shape[1]
    return out


def mode_diag(blocks: list[np.ndarray]) -> np.ndarray:
    return bdiag(*blocks)


def kron_modes(a: np.ndarray) -> np.ndarray:
    return np.kron(np.eye(NM), np.asarray(a, dtype=complex))


def to_mode_major(a: np.ndarray, groups: int, group_size: int) -> np.ndarray:
    """Reorder a (group, mode, slot)-indexed operator to (mode, group, slot), so the centre mode is the contiguous block 1."""
    perm = np.zeros(groups * NM * group_size, dtype=int)
    for mode in range(NM):
        for g in range(groups):
            for s in range(group_size):
                perm[mode * groups * group_size + g * group_size + s] = g * NM * group_size + mode * group_size + s
    return a[np.ix_(perm, perm)]


# --------------------------------------------------------------------------- polarizations (frozen constants)
def pol_left(eps: int) -> np.ndarray:
    return np.block([[np.eye(3), np.zeros((3, 3))], [np.zeros((3, 3)), eps * np.eye(3)]]).astype(complex)


def pol_right(eps: int, v2: bool) -> np.ndarray:
    sign = eps if v2 else -eps
    return np.block([[np.zeros((3, 3)), np.eye(3)], [sign * np.eye(3), np.zeros((3, 3))]]).astype(complex)


def long_polarizations(v2: bool) -> tuple[np.ndarray, np.ndarray]:
    e, z = np.eye(3), np.zeros((3, 3))
    if v2:
        pj = np.block([[z, z, e, z], [z, e, z, z], [-e, z, z, z], [z, z, z, -e]])
        pf = np.block([[e, z, z, z], [z, z, z, e], [z, z, e, z], [z, e, z, z]])
    else:
        pj = np.block([[z, z, e, z], [z, e, z, z], [e, z, z, z], [z, z, z, -e]])
        pf = np.block([[e, z, z, z], [z, z, z, e], [z, z, e, z], [z, -e, z, z]])
    return pj.astype(complex), pf.astype(complex)


def wilson_far(theta: float) -> np.ndarray:
    c, s = math.cos(theta / 2), math.sin(theta / 2)
    e = np.eye(3)
    u = np.block([[c * e, s * e], [-s * e, c * e]])
    return bdiag(u, u)


# --------------------------------------------------------------------------- transfers
def high_nd(q: float, cfg: dict[str, Any], v2: bool) -> tuple[np.ndarray, np.ndarray]:
    """Frozen high-edge N, D (6 x 6) at momentum q, mode-diagonal object."""
    ns, ds = [], []
    ell = float(cfg["short_length"])
    for species, chir, far_key in (("Psi_L", "L", "Z_short_PsiL"), ("Psi_R", "R", "Z_short_PsiR")):
        masses = np.diag(np.asarray(cfg[f"M_{species}"])).real
        c_m, ms_m, ps_m = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
        for f, m in enumerate(masses):
            kappa = math.sqrt(q * q + m * m)
            c = math.cosh(kappa * ell)
            s = math.sinh(kappa * ell) / kappa if kappa > 0 else ell
            c_m[f, f], ms_m[f, f], ps_m[f, f] = c, m * s, q * s
        raw = np.block([[c_m + ms_m, ps_m], [ps_m, c_m - ms_m]]).astype(complex)
        pj, pf = (pol_left(-1), pol_left(+1)) if chir == "L" else (pol_right(-1, v2), pol_right(+1, v2))
        pol = pf @ raw @ pj.conj().T
        z = np.asarray(cfg[far_key], dtype=complex)
        ns.append(q * z @ pol[:3, :3] + pol[3:, :3])
        ds.append(q * z @ pol[:3, 3:] + pol[3:, 3:])
    return bdiag(*ns), bdiag(*ds)


def long_nd_modes(q_modes: dict[int, float], theta0: float, eps: float, cfg: dict[str, Any], v2: bool, sign: float, far_theta: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """Mode-coupled long-edge N, D (18 x 18 each, mode-major over (mode, 6 slots)) with A_5 = (theta0 + eps cos kx)/L in the bulk.

    ``far_theta`` applies the frozen far rotation (used only for the equivalence check with eps = 0).
    """
    L = float(cfg["long_length"])
    masses = np.diag(np.asarray(cfg["M_Lm"])).real
    J = np.array([[0.0, 0.5], [-0.5, 0.0]])          # on (d, s)
    # per family: basis (chir in {L, R}) x (ds in {d, s}) x (mode) -> 12
    a5_0 = (theta0 / L) * np.eye(NM)                                    # constant part of A_5 in mode space
    a5_1 = (1.0 / (2.0 * L)) * (np.eye(NM, k=1) + np.eye(NM, k=-1))    # coefficient of eps (cos kx shifts modes by +-1 with weight 1/2)
    raw = np.zeros((NM * 12, NM * 12), dtype=complex)   # frozen ordering per mode: (L_d f, L_s f, R_d f, R_s f)
    for f, m in enumerate(masses):
        g0 = np.zeros((12, 12))
        g1 = np.zeros((12, 12))
        for i, n in enumerate(MODES):
            q = q_modes[n]
            a_flat = np.array([[m, q], [q, -m]])
            for chir_o in range(2):
                for chir_i in range(2):
                    for ds in range(2):
                        g0[(chir_o * 2 + ds) * NM + i, (chir_i * 2 + ds) * NM + i] += a_flat[chir_o, chir_i]
        for i, n in enumerate(MODES):
            for jm, mm in enumerate(MODES):
                for chir in range(2):
                    for ds_o in range(2):
                        for ds_i in range(2):
                            g0[(chir * 2 + ds_o) * NM + i, (chir * 2 + ds_i) * NM + jm] += -sign * a5_0[i, jm] * J[ds_o, ds_i]
                            g1[(chir * 2 + ds_o) * NM + i, (chir * 2 + ds_i) * NM + jm] += -sign * a5_1[i, jm] * J[ds_o, ds_i]
        # exact Taylor coefficients of the transfer through second order in eps (the second order of log det is exact with these)
        t0, t1, t2 = frechet_taylor(g0, g1, L)
        t = t0 + eps * t1 + eps * eps * t2
        for i, n in enumerate(MODES):
            for jm, mm in enumerate(MODES):
                for chir_o in range(2):
                    for ds_o in range(2):
                        for chir_i in range(2):
                            for ds_i in range(2):
                                row = i * 12 + chir_o * 6 + ds_o * 3 + f
                                col = jm * 12 + chir_i * 6 + ds_i * 3 + f
                                raw[row, col] = t[(chir_o * 2 + ds_o) * NM + i, (chir_i * 2 + ds_i) * NM + jm]
    pj, pf_bare = long_polarizations(v2)
    pf = pf_bare @ wilson_far(far_theta)
    pol = kron_modes(pf) @ raw @ kron_modes(pj).conj().T
    z_far = bdiag(np.asarray(cfg["Z_long_Lm_2_1"], dtype=complex), np.asarray(cfg["Z_long_Lm_1_2"], dtype=complex))
    qz = mode_diag([q_modes[n] * z_far for n in MODES])
    # chirality blocks of the 12-slot polarized transfer, per mode pair
    def block(rows: slice, cols: slice) -> np.ndarray:
        out = np.zeros((NM * 6, NM * 6), dtype=complex)
        for i in range(NM):
            for jm in range(NM):
                out[i * 6:(i + 1) * 6, jm * 6:(jm + 1) * 6] = pol[i * 12 + rows.start:i * 12 + rows.stop, jm * 12 + cols.start:jm * 12 + cols.stop]
        return out
    t11, t12, t21, t22 = block(slice(0, 6), slice(0, 6)), block(slice(0, 6), slice(6, 12)), block(slice(6, 12), slice(0, 6)), block(slice(6, 12), slice(6, 12))
    return qz @ t11 + t21, qz @ t12 + t22


def edge_nd_modes(q_modes: dict[int, float], theta0: float, eps: float, cfg: dict[str, Any], v2: bool, sign: float, far_theta: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """Full 12-slot N, D as mode-major (mode, slot) matrices, 36 x 36: high slots 0:6 (mode-diagonal), long slots 6:12 (mode-coupled)."""
    nl, dl = long_nd_modes(q_modes, theta0, eps, cfg, v2, sign, far_theta)
    n = np.zeros((NM * 12, NM * 12), dtype=complex)
    d = np.zeros_like(n)
    for i, mode in enumerate(MODES):
        nh, dh = high_nd(q_modes[mode], cfg, v2)
        n[i * 12:i * 12 + 6, i * 12:i * 12 + 6] = nh
        d[i * 12:i * 12 + 6, i * 12:i * 12 + 6] = dh
        for jm in range(NM):
            n[i * 12 + 6:(i + 1) * 12, jm * 12 + 6:(jm + 1) * 12] = nl[i * 6:(i + 1) * 6, jm * 6:(jm + 1) * 6]
            d[i * 12 + 6:(i + 1) * 12, jm * 12 + 6:(jm + 1) * 12] = dl[i * 6:(i + 1) * 6, jm * 6:(jm + 1) * 6]
    return n, d


def neutral_x24_modes(q_modes: dict[int, float], theta0: float, eps: float, cfg: dict[str, Any], core: Any, sign: float, far_theta: float = 0.0) -> np.ndarray:
    """Chart-free neutral block in mode space (72 x 72), frozen formula with mode-block matrices."""
    n, d = edge_nd_modes(q_modes, theta0, eps, cfg, True, sign, far_theta)
    p_np = np.zeros((12, 12))
    p_np[3:9, 3:9] = np.eye(6)
    p, qq = kron_modes(p_np), kron_modes(np.eye(12) - p_np)
    dt = d.T
    r11, r12, r21, r22 = qq + p @ dt @ p, p @ dt @ qq, qq @ dt @ p, p + qq @ dt @ qq
    r1 = np.block([[r11, r12], [r21, r22]])
    r2 = np.block([[r11, -r12], [-r21, r22]])
    s1 = np.block([[qq, p], [p, qq]])
    s2 = np.block([[qq, -p], [-p, qq]])
    k0 = core.local_kinetic_base(cfg)
    kin = mode_diag([q_modes[m] * k0 for m in MODES])
    mass = kron_modes(core.local_mass(cfg))
    xj = np.block([[mass, -kin.T], [kin, mass.conj()]])
    bulk = np.block([[np.zeros_like(n), n.T], [-n, np.zeros_like(n)]])
    return to_mode_major(s1.T @ bulk @ s2 + r1.T @ xj @ r2, 2, 12)


def charged_matching_modes(q_modes: dict[int, float], theta0: float, eps: float, cfg: dict[str, Any], sign: float, far_theta: float = 0.0) -> np.ndarray:
    """L/R-frame matching matrix in mode space (72 x 72) with Wentzell-signed configuration."""
    n, d = edge_nd_modes(q_modes, theta0, eps, cfg, False, sign, far_theta)
    nh = np.zeros((NM * 6, NM * 6), dtype=complex)
    dh = np.zeros_like(nh)
    nl = np.zeros_like(nh)
    dl = np.zeros_like(nh)
    for i in range(NM):
        nh[i * 6:(i + 1) * 6, i * 6:(i + 1) * 6] = n[i * 12:i * 12 + 6, i * 12:i * 12 + 6]
        dh[i * 6:(i + 1) * 6, i * 6:(i + 1) * 6] = d[i * 12:i * 12 + 6, i * 12:i * 12 + 6]
        for jm in range(NM):
            nl[i * 6:(i + 1) * 6, jm * 6:(jm + 1) * 6] = n[i * 12 + 6:(i + 1) * 12, jm * 12 + 6:(jm + 1) * 12]
            dl[i * 6:(i + 1) * 6, jm * 6:(jm + 1) * 6] = d[i * 12 + 6:(i + 1) * 12, jm * 12 + 6:(jm + 1) * 12]
    zh = bdiag(np.asarray(cfg["Z_junction_high_ell"], dtype=complex), np.asarray(cfg["Z_junction_high_e"], dtype=complex))
    zl = bdiag(np.asarray(cfg["Z_junction_long_ell"], dtype=complex), np.asarray(cfg["Z_junction_long_e"], dtype=complex))
    bh = mode_diag([q_modes[m] * zh for m in MODES])
    bl = mode_diag([q_modes[m] * zl for m in MODES])
    br = kron_modes(bdiag(np.asarray(cfg["lambda_ell"], dtype=complex), np.asarray(cfg["lambda_e"], dtype=complex)))
    zero, eye = np.zeros((NM * 6, NM * 6), dtype=complex), np.eye(NM * 6, dtype=complex)
    return to_mode_major(np.block([[nh, zero, dh, zero], [zero, nl, zero, dl], [bh, br, eye, zero], [br.conj().T, bl, zero, eye]]), 4, 6)


# --------------------------------------------------------------------------- second order in epsilon
def second_order_logdet(builder, dim: int) -> tuple[float, float]:
    """Centre-mode second-order coefficient of log det A(eps) from the three-mode operator; returns (coefficient, imaginary part).

    The builders are polynomials of degree <= 4 in eps (the transfer is carried to its exact second Taylor order and the
    assembly is at most quadratic in the edge data), so the five-point stencil with unit step extracts A1 and A2 exactly.
    """
    centre, links = second_order_pieces(builder, dim)
    total = centre + links[-1] + links[1]
    return float(np.real(total)), float(abs(np.imag(total)))


def second_order_pieces(builder, dim: int) -> tuple[complex, dict[int, complex]]:
    """Centre-mode second-order pieces: the bulk two-hop term tr(A0^-1 A2) and the boundary links -1/2 tr(A0^-1 A1 A0(n)^-1 A1) per neighbour."""
    a0 = builder(0.0)
    ap1, am1, ap2, am2 = builder(1.0), builder(-1.0), builder(2.0), builder(-2.0)
    a1 = (8.0 * (ap1 - am1) - (ap2 - am2)) / 12.0
    a2 = (16.0 * (ap1 + am1) - (ap2 + am2) - 30.0 * a0) / 24.0
    c = slice(dim, 2 * dim)
    blocks = {n: slice(i * dim, (i + 1) * dim) for i, n in enumerate(MODES)}
    inv0 = np.linalg.inv(a0[c, c])
    centre = complex(np.trace(inv0 @ a2[c, c]))
    links = {}
    for n in (-1, 1):
        s = blocks[n]
        links[n] = complex(-0.5 * np.trace(inv0 @ a1[c, s] @ np.linalg.inv(a0[s, s]) @ a1[s, c]))
    return centre, links


def momentum_grid(nodes_p: int = 5, nodes_a: int = 4) -> tuple[list[np.ndarray], np.ndarray]:
    xn, wn = np.polynomial.legendre.leggauss(nodes_p)
    an, aw = np.polynomial.legendre.leggauss(nodes_a)
    points, weights = [], []
    for a, b in ((0.0, 0.1), (0.1, 0.3), (0.3, 0.6), (0.6, 0.93)):
        for xi, wi in zip(xn, wn):
            t = 0.5 * (b - a) * xi + 0.5 * (a + b)
            pm = t / (1.0 - t)
            jac = 0.5 * (b - a) * wi / (1.0 - t) ** 2
            for ai, awi in zip(an, aw):
                alpha = 0.5 * math.pi * (ai + 1.0)
                w_alpha = 0.5 * math.pi * awi * 4.0 * math.pi * math.sin(alpha) ** 2
                points.append(pm * np.array([math.cos(alpha), math.sin(alpha), 0.0, 0.0]))
                weights.append(pm ** 3 * jac * w_alpha / (2.0 * math.pi) ** 4)
    return points, np.asarray(weights)


class FermionPilot:
    def __init__(self, core: Any, sectors: dict[str, dict[str, Any]], theta0: float, sign: float):
        self.core, self.sectors, self.theta0, self.sign = core, sectors, theta0, sign

    @staticmethod
    def mode_momenta(p_vec: np.ndarray, k: float) -> dict[int, float]:
        k_hat = np.array([1.0, 0.0, 0.0, 0.0])
        return {n: float(np.linalg.norm(p_vec + n * k * k_hat)) for n in MODES}

    def builder_q(self, name: str, q_modes: dict[int, float]):
        cfg = self.sectors[name]
        if name == "neutral":
            return lambda eps: neutral_x24_modes(q_modes, self.theta0, eps, cfg, self.core, self.sign)
        return lambda eps: charged_matching_modes(q_modes, self.theta0, eps, cfg, self.sign)

    def builder(self, name: str, p_vec: np.ndarray, k: float):
        return self.builder_q(name, self.mode_momenta(p_vec, k)), 24

    def pair_value(self, name: str, a: float, b: float) -> complex:
        """F(a, b): second-order contribution to the centre mode at momentum a from one neighbour mode at momentum b
        (half of the bulk two-hop term with both neighbours at b, plus the boundary link)."""
        centre, links = second_order_pieces(self.builder_q(name, {-1: b, 0: a, 1: b}), 24)
        return 0.5 * centre + links[1]

    def second_order_naive(self, p_vec: np.ndarray, k: float) -> dict[str, float]:
        """Routing-dependent form Gamma_2 = sum_n F(q_0, q_n) with the sharp four-momentum cutoff (recorded for comparison only)."""
        out, imag = {}, 0.0
        for name in self.sectors:
            b, dim = self.builder(name, p_vec, k)
            val, im = second_order_logdet(b, dim)
            out[name] = WEIGHTS[name] * val
            imag = max(imag, im)
        out["total"] = sum(out[n] for n in self.sectors)
        out["imaginary"] = imag
        return out

    def second_order(self, p_vec: np.ndarray, k: float) -> dict[str, float]:
        """Shift-invariant (connected) form.

        Per unit volume the exact second-order coefficient is Gamma_2(0) + int d^4p sum_n [F(q_0, q_n) - F(q_0, q_0)]; under any
        shift-invariant regularization the same integral equals (1/2) int d^4p sum_n F_c(q_0, q_n) with
        F_c(a, b) = F(a, b) + F(b, a) - F(a, a) - F(b, b), which kills every additive single-momentum piece f(a) + g(b).  The
        far-end Wentzell terms make such pieces grow like |p|, and with a sharp cutoff on |p| their routing-dependent surface
        term is O(Lambda^3 k^2); the connected form removes it identically, leaving the genuine k^2 coefficient.
        """
        out, imag = {}, 0.0
        q = self.mode_momenta(p_vec, k)
        for name in self.sectors:
            f00 = self.pair_value(name, q[0], q[0])
            total = 2.0 * f00
            if k > 0.0:
                for n in (-1, 1):
                    total += 0.5 * (self.pair_value(name, q[0], q[n]) + self.pair_value(name, q[n], q[0]) - f00 - self.pair_value(name, q[n], q[n]))
            out[name] = WEIGHTS[name] * float(np.real(total))
            imag = max(imag, float(abs(np.imag(total))))
        out["total"] = sum(out[n] for n in self.sectors)
        out["imaginary"] = imag
        return out

    def constant_xi_f(self, q: float) -> float:
        """Constant-angle fermion integrand Xi_F(q) = sum_s w_s log|det_s(q, theta0)| (mode-diagonal, centre block)."""
        q_modes = {n: q for n in MODES}
        total = 0.0
        for name, cfg in self.sectors.items():
            if name == "neutral":
                a = neutral_x24_modes(q_modes, self.theta0, 0.0, cfg, self.core, self.sign)
            else:
                a = charged_matching_modes(q_modes, self.theta0, 0.0, cfg, self.sign)
            c = slice(24, 48)
            total += WEIGHTS[name] * np.linalg.slogdet(a[c, c])[1]
        return float(total)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    parser.add_argument("--thetas", type=float, nargs="+", default=[0.71, 1.37])
    parser.add_argument("--ks", type=float, nargs="+", default=[0.1, 0.2])
    arguments = parser.parse_args()
    started = time.perf_counter()
    actual = {name: sha256(AUDIT_DIR / name) for name in EXPECTED_HASHES}
    mismatched = [name for name in EXPECTED_HASHES if actual[name] != EXPECTED_HASHES[name]]
    if mismatched:
        raise AssertionError(f"frozen inputs changed: {mismatched}")
    core = load_module("gate761b_fp_core", CORE_PATH)
    core.iv.dps = 40
    convention = load_module("gate761b_fp_convention", CONVENTION_PATH)
    neutral = load_module("gate761b_fp_neutral", NEUTRAL_PATH)
    parent = load_module("gate761b_fp_parent", PARENT_PATH)
    coloured = load_module("GATE761A_COLOURED_BOUNDARY_RESPONSE_ENGINE", COLOURED_PATH)
    family = load_module("gate761b_fp_family", FAMILY_CERT)
    card = json.loads(CARD_PATH.read_text(encoding="utf-8"))
    L = float(card["geometry"]["long_length"])

    def sign_charged_only(configuration: dict[str, Any]) -> dict[str, Any]:
        """The charged L/R-frame realization of the v2 rule for configurations without a neutral block (coloured aliases)."""
        signed = copy.deepcopy(configuration)
        for key in convention.RIGHT_HANDED_WENTZELL_KEYS:
            signed[key] = -np.asarray(configuration[key])
        return signed

    def sectors_for(card_: dict) -> dict[str, dict[str, Any]]:
        cfg = neutral.load_configuration(card_, parent)
        col = coloured.load_coloured_configurations(card_)
        return {"neutral": cfg, "charged": convention.wentzell_signed(cfg),
                "up": sign_charged_only(col["Q=+2/3"]), "down": sign_charged_only(col["Q=-1/3"])}

    sectors = sectors_for(card)

    # ---- (i) transcription check at eps = 0 against the frozen engines (v2 installed core for the neutral block; frozen parent for the charged)
    core_v2 = load_module("gate761b_fp_core_v2", CORE_PATH)
    core_v2.iv.dps = 40
    convention.install_neutral(core_v2)
    trans_err = 0.0
    for q, th in ((0.3, 0.7), (2.0, 2.5), (7.5, math.pi)):
        ref = core_v2.chart_free_x_ball(core_v2.Box(q, q, th, th, 0), sectors["neutral"]).c
        mine = neutral_x24_modes({n: q for n in MODES}, 0.0, 0.0, sectors["neutral"], core, +1.0, far_theta=th)[24:48, 24:48]
        trans_err = max(trans_err, float(np.abs(ref - mine).max() / max(1.0, np.abs(ref).max())))
        refc = parent.matching_parts(q, th, sectors["charged"])[0]
        minec = charged_matching_modes({n: q for n in MODES}, 0.0, 0.0, sectors["charged"], +1.0, far_theta=th)[24:48, 24:48]
        trans_err = max(trans_err, float(np.abs(refc - minec).max() / max(1.0, np.abs(refc).max())))

    # ---- (ii) exact equivalence: bulk A5 = theta0/L with untwisted far end == frozen far rotation exp(theta0 J); fixes the sign
    equivalence = {}
    best_sign = None
    for sign in (+1.0, -1.0):
        worst = 0.0
        for th in arguments.thetas:
            for q in (0.3, 2.0, 6.0):
                qm = {n: q for n in MODES}
                for name, cfg in sectors.items():
                    if name == "neutral":
                        a = neutral_x24_modes(qm, th, 0.0, cfg, core, sign)[24:48, 24:48]
                        b = neutral_x24_modes(qm, 0.0, 0.0, cfg, core, sign, far_theta=th)[24:48, 24:48]
                    else:
                        a = charged_matching_modes(qm, th, 0.0, cfg, sign)[24:48, 24:48]
                        b = charged_matching_modes(qm, 0.0, 0.0, cfg, sign, far_theta=th)[24:48, 24:48]
                    la, lb = np.linalg.slogdet(a)[1], np.linalg.slogdet(b)[1]
                    worst = max(worst, abs(la - lb) / max(1.0, abs(lb)))
        equivalence[f"{sign:+g}"] = worst
        if best_sign is None or worst < equivalence[f"{best_sign:+g}"]:
            best_sign = sign
    sign = best_sign

    # ---- (iii) coloured zero-freeness under v2: kernel inertia (6,6), positive gap, no sign change of det on a grid
    coloured_checks = {}
    for name in ("up", "down"):
        cfg = sectors[name]
        inertia, gap, signs, imag = set(), math.inf, set(), 0.0
        for th in (0.0, 0.71, 1.37, math.pi, 2.5):
            for q in np.concatenate([np.linspace(0.01, 1.0, 25), np.linspace(1.2, 12.0, 30)]):
                qm = {n: float(q) for n in MODES}
                m = charged_matching_modes(qm, 0.0, 0.0, cfg, sign, far_theta=th)[24:48, 24:48]
                det = complex(np.linalg.det(m))
                signs.add(int(np.sign(det.real)))
                imag = max(imag, abs(det.imag) / abs(det))
                nh, dh = m[:6, 12:18], m[:6, 12:18]
                # kernel pencil: [[b_h + Omega_h, br], [br^dag, b_l + Omega_l]] with Omega = -D^-1 N
                n_h, d_h = m[0:6, 0:6], m[0:6, 12:18]
                n_l, d_l = m[6:12, 6:12], m[6:12, 18:24]
                b_h, br, b_l = m[12:18, 0:6], m[12:18, 6:12], m[18:24, 6:12]
                # the kernel pencil needs the response chart D^-1 N, which has isolated poles; the matching determinant itself is pole-free
                if min(np.linalg.cond(d_h), np.linalg.cond(d_l)) < 1e12:
                    kern = np.block([[b_h - np.linalg.solve(d_h, n_h), br], [br.conj().T, b_l - np.linalg.solve(d_l, n_l)]])
                    eig = np.linalg.eigvalsh(0.5 * (kern + kern.conj().T))
                    inertia.add(int(np.sum(eig < 0)))
                    gap = min(gap, float(np.abs(eig).min()))
                else:
                    poles = coloured_checks.setdefault("_chart_poles_skipped", [])
                    poles.append((name, th, float(q)))
        gap_value = gap if math.isfinite(gap) else None
        coloured_checks[name] = {"det_signs": sorted(signs), "det_relative_imaginary_max": imag, "kernel_negative_counts": sorted(inertia), "kernel_gap_min": gap_value,
                                 "zero_free": len(signs) == 1 and inertia == {6} and gap_value is not None and gap_value > 0.0}

    # ---- main: second order per sector, continuum four-momentum integral, k -> 0, asymptote and subtraction
    points, weights = momentum_grid()
    results = {}
    for theta0 in arguments.thetas:
        pil = FermionPilot(core, sectors, theta0, sign)
        by_k = {}
        imag_max = 0.0
        for k in [0.0] + list(arguments.ks):
            table = {name: np.zeros(len(points)) for name in list(sectors) + ["total"]}
            for i, pt in enumerate(points):
                so = pil.second_order(pt, k)
                imag_max = max(imag_max, so["imaginary"])
                for name in table:
                    table[name][i] = so[name]
            by_k[f"{k:.6f}"] = {name: float(np.dot(weights, v)) for name, v in table.items()}
        g20 = by_k["0.000000"]["total"]
        zetas = {kk: 4.0 * L * L * (v["total"] - g20) / float(kk) ** 2 for kk, v in by_k.items() if float(kk) > 0}
        per_sector_zeta = {name: {kk: 4.0 * L * L * (v[name] - by_k["0.000000"][name]) / float(kk) ** 2 for kk, v in by_k.items() if float(kk) > 0} for name in sectors}
        ks_sorted = sorted(zetas, key=float)
        k1, k2 = float(ks_sorted[0]), float(ks_sorted[1])
        zeta_k0 = (zetas[ks_sorted[0]] * k2 ** 2 - zetas[ks_sorted[1]] * k1 ** 2) / (k2 ** 2 - k1 ** 2)
        # curvature check: gamma_2(0) versus (1/4) d^2/dtheta^2 of the constant-angle integral of Xi_F
        d = 1e-3
        def vconst(th: float) -> float:
            q = FermionPilot(core, sectors, th, sign)
            return float(np.dot(weights, [q.constant_xi_f(float(np.linalg.norm(pt))) for pt in points]))
        vpp = (vconst(theta0 + d) - 2.0 * vconst(theta0) + vconst(theta0 - d)) / d ** 2
        # ultraviolet asymptote of the k-dependent coefficient: c k^2 / p^3 plateau on p >= 8
        k_ref = min(arguments.ks)
        rows = []
        for pm in (4.0, 6.0, 8.0, 10.0, 13.0):
            pt = pm * np.array([math.cos(0.7), math.sin(0.7), 0.0, 0.0])
            dd = pil.second_order(pt, k_ref)["total"] - pil.second_order(pt, 0.0)["total"]
            dd_naive = pil.second_order_naive(pt, k_ref)["total"] - pil.second_order_naive(pt, 0.0)["total"]
            rows.append({"p": pm, "d": dd, "d_times_p3_over_k2": dd * pm ** 3 / k_ref ** 2, "naive_routing_d_times_p3_over_k2": dd_naive * pm ** 3 / k_ref ** 2})
        plateau = [r_["d_times_p3_over_k2"] for r_ in rows if r_["p"] >= 8.0]
        c_asym = float(np.mean(plateau))
        a_lin = 4.0 * L * L * c_asym / (8.0 * math.pi ** 2)
        p_max = float(max(np.linalg.norm(pt) for pt in points))
        zeta_sub = zeta_k0 - a_lin * (p_max - 1.0 / L)
        results[f"{theta0:.6f}"] = {"gamma_2_by_k": by_k, "zeta_1_by_k": zetas, "zeta_1_k_to_0_raw": zeta_k0, "zeta_1_by_sector_and_k": per_sector_zeta,
                                    "curvature_check": {"gamma_2_at_k0": g20, "V_second_derivative_over_4": vpp / 4.0, "relative_difference": abs(g20 - vpp / 4.0) / max(1e-12, abs(vpp / 4.0))},
                                    "ultraviolet_asymptote": {"rows": rows, "c_plateau_p_ge_8": c_asym, "plateau_spread": float(max(plateau) - min(plateau)),
                                                              "linear_coefficient_per_unit_cutoff": a_lin, "grid_cutoff_p_max": p_max, "zeta_1_subtracted_at_matching_scale": zeta_sub},
                                    "imaginary_max": imag_max}

    # ---- family point W = 4 W_0 at the first angle
    card_W, s = family.instantiate(card, 8.0 * math.pi)
    pil_W = FermionPilot(core, sectors_for(card_W), arguments.thetas[0], sign)
    k_small = min(arguments.ks)
    g2w = {k: float(np.dot(weights, [pil_W.second_order(pt, k)["total"] for pt in points])) for k in (0.0, k_small)}
    family_row = {"s": s, "zeta_1_raw_at_smallest_k": 4.0 * L * L * (g2w[k_small] - g2w[0.0]) / k_small ** 2}

    gauge = json.loads(GAUGE_RESULT.read_text(encoding="utf-8")) if GAUGE_RESULT.exists() else None
    theta_keys = list(results)
    c_values = [results[k]["ultraviolet_asymptote"]["c_plateau_p_ge_8"] for k in theta_keys]
    theta_blind = float(max(c_values) - min(c_values)) / max(1e-30, abs(float(np.mean(c_values))))
    combined = {}
    if gauge is not None and "ultraviolet_structure" in gauge:
        g_sub = gauge["ultraviolet_structure"]["zeta_1_subtracted_at_matching_scale"]
        for k in theta_keys:
            gk = [v for gk_, v in g_sub.items() if gk_.startswith(k) and ("xi=1" in gk_ or "|" not in gk_)]
            if gk:
                combined[k] = {"gauge_xi1_subtracted": gk[0], "fermion_subtracted": results[k]["ultraviolet_asymptote"]["zeta_1_subtracted_at_matching_scale"],
                               "zeta_H_total_subtracted": gauge["zeta_tree"] + gk[0] + results[k]["ultraviolet_asymptote"]["zeta_1_subtracted_at_matching_scale"]}
    curv_ok = all(v["curvature_check"]["relative_difference"] < 5e-2 for v in results.values())
    eq_ok = equivalence[f"{sign:+g}"] < 1e-9
    col_ok = all(v["zero_free"] for k_, v in coloured_checks.items() if not k_.startswith("_"))
    imag_ok = all(v["imaginary_max"] < 1e-8 for v in results.values())
    overall = bool(trans_err < 1e-9 and eq_ok and col_ok and curv_ok and imag_ok)
    payload = {
        "result": ("PASS_FERMION_DERIVATIVE_BACKGROUND_PILOT__EXACT-BULK-TWIST-EQUIVALENCE__COLOURED-SECTORS-ZERO-FREE-UNDER-V2__CURVATURE-CHECK__ZETA1-F-EXTRACTED"
                   if overall else "FAIL_FERMION_DERIVATIVE_BACKGROUND_PILOT"),
        "construction": {"sectors": {"neutral": "chart-free Nambu block, v2 all-left frame, weight -1", "charged": "Q=-1 matching matrix, L/R frame Wentzell-signed, weight -2",
                                     "up": "Q=+2/3 coloured alias of the Q=-1 API, weight -6", "down": "Q=-1/3 coloured alias, weight -6"},
                         "background": "A_5 = theta(x)/L on the (d,s) doublet of the long edge, generator J = [[0,1/2],[-1/2,0]], carried in the bulk; far end untwisted; sign fixed by the equivalence check",
                         "modes": "p, p+-k; exact second order: Frechet Taylor coefficients of the long-edge transfer and exact polynomial extraction of A1, A2 from the three-mode operator",
                         "momentum_integral": "continuum, 20 radial x 4 angular Gauss nodes, |p| <= 10.7/L; asymptote subtracted above mu* = 1/L (contract clause B')",
                         "shift_invariance": "Gamma_2(k) - Gamma_2(0) evaluated in the connected form (1/2) sum_n [F(q0,qn) + F(qn,q0) - F(q0,q0) - F(qn,qn)], exact under shift-invariant regularization; the naive routing-dependent form is recorded in the asymptote rows and carries a theta-blind O(Lambda^3 k^2) surface artefact from the |p|-growing far-end Wentzell pieces"},
        "checks": {"transcription_relative_error_eps0": trans_err, "equivalence_by_sign": equivalence, "sign_used": sign, "coloured_zero_freeness_v2": coloured_checks},
        "results_by_theta0": results,
        "ultraviolet": {"c_by_theta0": {k: results[k]["ultraviolet_asymptote"]["c_plateau_p_ge_8"] for k in theta_keys}, "theta_blindness": theta_blind},
        "family_point_W_4W0": family_row,
        "combined_with_gauge_pilot": combined,
        "not_done": ["Nielsen control is a gauge-sector notion; fermion loops are gauge-parameter independent at one loop", "higher orders in epsilon and k", "the coloured sectors' own atlas (only the inertia argument and grid checks here)"],
        "freeze": {"canonical_edits": 0, "card_changes": 0, "threshold_changes": 0, "frozen_files_edited": 0},
        "hashes": {**actual, COLOURED_PATH.name: sha256(COLOURED_PATH), FAMILY_CERT.name: sha256(FAMILY_CERT), Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "elapsed_seconds": time.perf_counter() - started},
    }
    def sanitize(obj):
        if isinstance(obj, dict):
            return {k_: sanitize(v_) for k_, v_ in obj.items()}
        if isinstance(obj, (list, tuple)):
            return [sanitize(v_) for v_ in obj]
        if isinstance(obj, (float, np.floating)):
            return float(obj) if math.isfinite(float(obj)) else None
        if isinstance(obj, np.bool_):
            return bool(obj)
        if isinstance(obj, np.integer):
            return int(obj)
        return obj

    arguments.output.write_text(json.dumps(sanitize(payload), indent=2, allow_nan=False) + chr(10), encoding="utf-8")
    print(json.dumps({"result": payload["result"], "transcription": trans_err, "equivalence": equivalence, "sign": sign, "coloured": coloured_checks,
                      "zeta_1": {k: {"raw": v["zeta_1_k_to_0_raw"], "by_k": v["zeta_1_by_k"], "sub": v["ultraviolet_asymptote"]["zeta_1_subtracted_at_matching_scale"],
                                     "c": v["ultraviolet_asymptote"]["c_plateau_p_ge_8"], "a_lin": v["ultraviolet_asymptote"]["linear_coefficient_per_unit_cutoff"],
                                     "by_sector": {s_: list(d.values())[0] for s_, d in v["zeta_1_by_sector_and_k"].items()}, "curvature": v["curvature_check"]} for k, v in results.items()},
                      "family": family_row, "combined": combined, "elapsed": payload["runtime"]["elapsed_seconds"]}, indent=2, default=str))
    if not overall:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
