#!/usr/bin/env python3
"""Exact and convergent certificate for the action-derived physical Q cap.

The exact part uses Fraction arithmetic.  It checks the finite Gaussian
determinant identity on every semidefinite Z-rank pair in a coupled
two-channel model and on four rational SO(2) Wilson rotations.  The floating
part uses a standard linear finite-element bulk action and checks convergence
to the continuum outward-conormal transfer formula.

No observed data or fitted coefficient enters this script.
"""

from __future__ import annotations

from fractions import Fraction as F
import hashlib
import json
from pathlib import Path

import numpy as np


def zmat(rows: int, cols: int) -> list[list[F]]:
    return [[F(0) for _ in range(cols)] for _ in range(rows)]


def eye(n: int) -> list[list[F]]:
    out = zmat(n, n)
    for i in range(n):
        out[i][i] = F(1)
    return out


def tr(a: list[list[F]]) -> list[list[F]]:
    if not a:
        return []
    return [list(row) for row in zip(*a)]


def mm(a: list[list[F]], b: list[list[F]]) -> list[list[F]]:
    if not a:
        return []
    if not b:
        return [[] for _ in range(len(a))]
    bt = tr(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def madd(a: list[list[F]], b: list[list[F]]) -> list[list[F]]:
    return [[x + y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def msub(a: list[list[F]], b: list[list[F]]) -> list[list[F]]:
    return [[x - y for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def smul(s: F, a: list[list[F]]) -> list[list[F]]:
    return [[s * x for x in row] for row in a]


def hstack(parts: list[list[list[F]]]) -> list[list[F]]:
    if not parts:
        return []
    rows = len(parts[0])
    return [sum((part[i] for part in parts), []) for i in range(rows)]


def vstack(parts: list[list[list[F]]]) -> list[list[F]]:
    out: list[list[F]] = []
    for part in parts:
        out.extend(part)
    return out


def diag(values: list[F]) -> list[list[F]]:
    out = zmat(len(values), len(values))
    for i, value in enumerate(values):
        out[i][i] = value
    return out


def cols(a: list[list[F]], indices: list[int]) -> list[list[F]]:
    return [[row[i] for i in indices] for row in a]


def det(a: list[list[F]]) -> F:
    n = len(a)
    if n == 0:
        return F(1)
    work = [row[:] for row in a]
    result = F(1)
    sign = 1
    for col in range(n):
        pivot = next((row for row in range(col, n) if work[row][col]), None)
        if pivot is None:
            return F(0)
        if pivot != col:
            work[col], work[pivot] = work[pivot], work[col]
            sign *= -1
        value = work[col][col]
        result *= value
        for row in range(col + 1, n):
            factor = work[row][col] / value
            for j in range(col + 1, n):
                work[row][j] -= factor * work[col][j]
    return result if sign > 0 else -result


def inv(a: list[list[F]]) -> list[list[F]]:
    n = len(a)
    aug = [row[:] + ident[:] for row, ident in zip(a, eye(n))]
    for col in range(n):
        pivot = next((row for row in range(col, n) if aug[row][col]), None)
        if pivot is None:
            raise ValueError("singular exact matrix")
        aug[col], aug[pivot] = aug[pivot], aug[col]
        scale = aug[col][col]
        aug[col] = [x / scale for x in aug[col]]
        for row in range(n):
            if row == col:
                continue
            factor = aug[row][col]
            if factor:
                aug[row] = [x - factor * y for x, y in zip(aug[row], aug[col])]
    return [row[n:] for row in aug]


def block_diag(a: list[list[F]], b: list[list[F]]) -> list[list[F]]:
    na = len(a)
    nb = len(b)
    out = zmat(na + nb, na + nb)
    for i in range(na):
        for j in range(na):
            out[i][j] = a[i][j]
    for i in range(nb):
        for j in range(nb):
            out[na + i][na + j] = b[i][j]
    return out


def rotation(c: F, s: F) -> list[list[F]]:
    assert c * c + s * s == 1
    return [[c, -s], [s, c]]


def frame_and_values(rank: int, base: list[list[F]], values: list[F]):
    if rank == 0:
        return zmat(2, 0), [], zmat(2, 2), base
    r = cols(base, list(range(rank)))
    nframe = cols(base, list(range(rank, 2)))
    vals = values[:rank]
    z = mm(mm(r, diag(vals)), tr(r))
    return r, vals, z, nframe


def exact_case(rank_j: int, rank_f: int, rot: list[list[F]]) -> dict[str, F]:
    n = 2
    u = 1
    wdim = n - u
    q2 = F(4, 9)
    k = [[F(3, 5)]]
    a = diag([F(4), F(5)])
    b = diag([F(1), F(2)])
    cbulk = diag([F(6), F(7)])
    d_bulk = vstack([hstack([a, smul(F(-1), b)]), hstack([smul(F(-1), tr(b)), cbulk])])

    # The source Z frame is fixed.  The far Z frame, U and W are transported
    # together.  The rank-one Z direction is deliberately not aligned with U.
    base_j = rotation(F(5, 13), F(12, 13))
    base_f = rotation(F(3, 5), F(4, 5))
    rj, zj_vals, zj, nj = frame_and_values(rank_j, base_j, [F(2, 5), F(7, 10)])
    rf0, zf_vals, zf0, nf0 = frame_and_values(rank_f, base_f, [F(1, 2), F(4, 5)])
    rf = mm(rot, rf0)
    nf = mm(rot, nf0)
    zf = mm(mm(rot, zf0), tr(rot))
    j = cols(rot, [0])
    w = cols(rot, [1])

    # Fixed Q_J=0 constrained coordinates:
    # f_J=-R_J s_J, f_f=j eta-R_f s_f.
    top = hstack([smul(F(-1), rj), zmat(n, u), zmat(n, rank_f)])
    bottom = hstack([zmat(n, rank_j), j, smul(F(-1), rf)])
    lmap = vstack([top, bottom])
    hess = mm(mm(tr(lmap), d_bulk), lmap)
    pvals = [1 / z for z in zj_vals] + [q2 * k[0][0]] + [1 / z for z in zf_vals]
    hess = madd(hess, diag(pvals))

    # Far action-normalized frame in (Q_f,E_f), with E_f outward.
    qf = hstack([j, zmat(n, wdim)])
    ef = hstack([smul(-q2 * k[0][0], j), w])
    ff = msub(qf, mm(zf, ef))
    # E_f=C f_f-B^T f_J, hence f_J=(B^T)^-1(C f_f-E_f).
    fj = mm(inv(tr(b)), msub(mm(cbulk, ff), ef))
    ej = msub(mm(a, fj), mm(b, ff))
    fq = madd(fj, mm(zj, ej))

    pdet_j = np.prod(zj_vals, dtype=object) if zj_vals else F(1)
    pdet_f = np.prod(zf_vals, dtype=object) if zf_vals else F(1)
    jacobian = F((-1) ** wdim) * det(tr(b)) / (pdet_j * pdet_f)
    assert det(hess) == jacobian * det(fq)

    # Normalized hard-constraint measure: delta(Az) dz equals flat d(eta)ds
    # in these orthonormal independent coordinates.  This is the exact Gram
    # identity det(L^T L)=det(A A^T).
    embed = vstack([hstack([j, smul(F(-1), rf)]), hstack([eye(u), zmat(u, rank_f)])])
    kernel_rank = len(nf[0]) if nf else 0
    acon = (
        hstack([smul(F(-1), tr(nf)), mm(tr(nf), j)])
        if kernel_rank
        else []
    )
    gram_embed = det(mm(tr(embed), embed))
    gram_constraint = det(mm(acon, tr(acon))) if acon else F(1)
    assert gram_embed == gram_constraint

    # Wrong near sign sentinel: Q_J=f_J-Z_J E_J is not the outward-conormal
    # physical source and must differ in a nontrivial Z_J case.
    fq_wrong = msub(fj, mm(zj, ej))
    return {
        "det_hessian": det(hess),
        "det_fq": det(fq),
        "jacobian": jacobian,
        "measure_gram": gram_embed,
        "wrong_det_fq": det(fq_wrong),
    }


def np_frames(rank: int, base: np.ndarray, values: np.ndarray):
    r = base[:, :rank]
    vals = values[:rank]
    z = r @ np.diag(vals) @ r.T if rank else np.zeros((2, 2))
    return r, vals, z


def boundary_objects_np(
    a: np.ndarray,
    b: np.ndarray,
    cbulk: np.ndarray,
    theta: float,
    rank_j: int = 1,
    rank_f: int = 1,
):
    n = 2
    q2 = 0.49
    k = np.array([[0.61]])
    rot = np.array([[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]])
    base_j = np.array([[5.0 / 13.0, -12.0 / 13.0], [12.0 / 13.0, 5.0 / 13.0]])
    base_f = np.array([[3.0 / 5.0, -4.0 / 5.0], [4.0 / 5.0, 3.0 / 5.0]])
    rj, zjv, zj = np_frames(rank_j, base_j, np.array([0.4, 0.7]))
    rf0, zfv, zf0 = np_frames(rank_f, base_f, np.array([0.5, 0.8]))
    rf = rot @ rf0
    zf = rot @ zf0 @ rot.T
    j = rot[:, :1]
    w = rot[:, 1:]

    lmap = np.block(
        [
            [-rj, np.zeros((n, 1)), np.zeros((n, rank_f))],
            [np.zeros((n, rank_j)), j, -rf],
        ]
    )
    dbulk = np.block([[a, -b], [-b.T, cbulk]])
    p = np.zeros((rank_j + 1 + rank_f, rank_j + 1 + rank_f))
    if rank_j:
        p[:rank_j, :rank_j] = np.diag(1.0 / zjv)
    p[rank_j : rank_j + 1, rank_j : rank_j + 1] = q2 * k
    if rank_f:
        p[rank_j + 1 :, rank_j + 1 :] = np.diag(1.0 / zfv)
    hess = lmap.T @ dbulk @ lmap + p

    qf = np.hstack((j, np.zeros((n, 1))))
    ef = np.hstack((-j @ (q2 * k), w))
    ff = qf - zf @ ef
    fj = np.linalg.solve(b.T, cbulk @ ff - ef)
    ej = a @ fj - b @ ff
    fq = fj + zj @ ej
    return hess, fq


def fem_dtn(elements: int, masses: np.ndarray, length: float = 1.0):
    channels = len(masses)
    a = np.zeros((channels, channels))
    b = np.zeros((channels, channels))
    c = np.zeros((channels, channels))
    h = length / elements
    for channel, mass in enumerate(masses):
        size = elements + 1
        stiffness = np.zeros((size, size))
        local = (
            np.array([[1.0, -1.0], [-1.0, 1.0]]) / h
            + h * mass * mass * np.array([[2.0, 1.0], [1.0, 2.0]]) / 6.0
        )
        for cell in range(elements):
            ix = np.array([cell, cell + 1])
            stiffness[np.ix_(ix, ix)] += local
        boundary = np.array([0, elements])
        interior = np.arange(1, elements)
        if len(interior):
            dtn = stiffness[np.ix_(boundary, boundary)] - (
                stiffness[np.ix_(boundary, interior)]
                @ np.linalg.solve(
                    stiffness[np.ix_(interior, interior)],
                    stiffness[np.ix_(interior, boundary)],
                )
            )
        else:
            dtn = stiffness
        a[channel, channel] = dtn[0, 0]
        b[channel, channel] = -dtn[0, 1]
        c[channel, channel] = dtn[1, 1]
    return a, b, c


def continuum_dtn(masses: np.ndarray, length: float = 1.0):
    a = np.diag(masses / np.tanh(masses * length))
    b = np.diag(masses / np.sinh(masses * length))
    return a, b, a.copy()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    rotations = [
        rotation(F(1), F(0)),
        rotation(F(3, 5), F(4, 5)),
        rotation(F(5, 13), F(12, 13)),
        rotation(F(-7, 25), F(24, 25)),
    ]
    exact_checks = 0
    ratio_checks = 0
    measure_checks = 0
    wrong_sign_witnesses = 0
    for rank_j in range(3):
        for rank_f in range(3):
            base = exact_case(rank_j, rank_f, rotations[0])
            for rot in rotations:
                trial = exact_case(rank_j, rank_f, rot)
                exact_checks += 1
                measure_checks += 1
                assert trial["det_hessian"] * base["det_fq"] == (
                    base["det_hessian"] * trial["det_fq"]
                )
                ratio_checks += 1
                if rank_j and trial["wrong_det_fq"] != trial["det_fq"]:
                    wrong_sign_witnesses += 1

    masses = np.array([0.73, 1.31])
    theta = 0.83
    ac, bc, cc = continuum_dtn(masses)
    _, fc0 = boundary_objects_np(ac, bc, cc, 0.0)
    _, fct = boundary_objects_np(ac, bc, cc, theta)
    continuum_ratio = np.linalg.det(fct) / np.linalg.det(fc0)
    mesh_rows = []
    previous_error = None
    max_finite_identity_error = 0.0
    for elements in (4, 8, 16, 32, 64, 128):
        ah, bh, ch = fem_dtn(elements, masses)
        hh0, fh0 = boundary_objects_np(ah, bh, ch, 0.0)
        hht, fht = boundary_objects_np(ah, bh, ch, theta)
        gaussian_ratio = np.linalg.det(hht) / np.linalg.det(hh0)
        cap_ratio = np.linalg.det(fht) / np.linalg.det(fh0)
        identity_error = abs(gaussian_ratio - cap_ratio)
        max_finite_identity_error = max(max_finite_identity_error, identity_error)
        continuum_error = abs(cap_ratio - continuum_ratio)
        mesh_rows.append(
            {
                "elements": elements,
                "gaussian_ratio": gaussian_ratio,
                "cap_ratio": cap_ratio,
                "finite_identity_error": identity_error,
                "continuum_error": continuum_error,
            }
        )
        if previous_error is not None:
            assert continuum_error < previous_error
        previous_error = continuum_error
    assert max_finite_identity_error < 2.0e-12
    assert mesh_rows[-1]["continuum_error"] < 2.0e-6
    assert wrong_sign_witnesses > 0

    script_path = Path(__file__).resolve()
    payload = {
        "scope": {
            "exact_fraction_arithmetic": True,
            "all_Z_rank_pairs_checked_for_n2": True,
            "outward_conormal_action": True,
            "normalized_hard_constraint_measure": True,
            "no_observed_data_used": True,
            "canonical_files_changed": False,
        },
        "exact_checks": {
            "hessian_cap_jacobian_identities": exact_checks,
            "relative_theta_ratio_identities": ratio_checks,
            "constraint_measure_gram_identities": measure_checks,
            "wrong_near_sign_witnesses": wrong_sign_witnesses,
            "identity": "det H_Q=0 = (-1)^dim(W) det(B^T)/(pdet Z_J pdet Z_f) det F_Q",
        },
        "continuum_check": {
            "continuum_cap_ratio": continuum_ratio,
            "maximum_finite_mesh_identity_error": max_finite_identity_error,
            "mesh_sequence": mesh_rows,
        },
        "interpretation": {
            "finite_regulator": "PASS exactly",
            "lattice_relative_continuum_limit": "numerical PASS for the declared two-channel interval; generic pointwise result conditional on DtN convergence and angle-independent normalization",
            "absolute_constant": "mesh/source-measure dependent; theta independent under exact gauge-covariant coherent transport",
            "augmented_Wentzell_zeta_identification": "conditional on a common fixed-rank Forman/contour normalization",
        },
        "result": "PASS ACTION-DERIVED RELATIVE Q-CAP IN THE DECLARED LATTICE REGULATOR",
        "script_sha256": sha256(script_path),
    }
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
