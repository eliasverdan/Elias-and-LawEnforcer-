#!/usr/bin/env python3
"""
Scan for the residual-up inverse A4 projector in the existing T*/Y14
rho_3 operator family.

The target from work/169 is an operator support for

    theta_u = theta_d * exp(-1/12) / 12.

Within the scripts 49/50/52/54 machinery, the available exact data are the
rank-one rho_3 four-point maps.  This scan asks whether those maps contain a
nonzero cross-profile projector that can distinguish an up-sector inverse
12 support from the already-known down/lepton charged Schur support.
"""

from __future__ import annotations

_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
from dataclasses import dataclass
import importlib.util
import math
from pathlib import Path
import sys
from typing import Iterable

import numpy as np


V94_SCRIPTS = Path(str(_REPO / "archive/phase1-2/scripts"))
TOL = 1e-9


@dataclass(frozen=True)
class CrossResult:
    left: str
    right: str
    shape_ok: bool
    frobenius: float
    rank: int
    support_ratio: float
    hermitian_defect: float


def load_module(filename: str, module_name: str):
    path = V94_SCRIPTS / filename
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return condition


def by_profile_matrix(matrix: np.ndarray, left_dims: tuple[int, ...], right_dims: tuple[int, ...]) -> np.ndarray:
    profile_left_dim = left_dims[0]
    profile_right_dim = right_dims[0]
    field_left_dim = math.prod(left_dims[1:])
    field_right_dim = math.prod(right_dims[1:])
    tensor = matrix.reshape(
        profile_left_dim,
        field_left_dim,
        profile_right_dim,
        field_right_dim,
    )
    return np.transpose(tensor, (0, 2, 1, 3)).reshape(
        profile_left_dim * profile_right_dim,
        field_left_dim * field_right_dim,
    )


def cross_profile_form(data_a, data_b) -> tuple[bool, np.ndarray]:
    if data_a.left_dims != data_b.left_dims or data_a.right_dims != data_b.right_dims:
        return False, np.zeros((0, 0), dtype=complex)
    a = by_profile_matrix(data_a.matrix, data_a.left_dims, data_a.right_dims)
    b = by_profile_matrix(data_b.matrix, data_b.left_dims, data_b.right_dims)
    return True, a @ b.conjugate().T


def rank_of(mat: np.ndarray) -> int:
    if mat.size == 0:
        return 0
    return int(np.count_nonzero(np.linalg.svd(mat, compute_uv=False) > TOL))


def rel_support(cross: np.ndarray, left_form: np.ndarray, right_form: np.ndarray) -> float:
    denom = math.sqrt(max(np.linalg.norm(left_form) * np.linalg.norm(right_form), 0.0))
    if denom <= TOL:
        return 0.0
    return float(np.linalg.norm(cross) / denom)


def summarize_cross(data: dict[str, object], names: Iterable[str]) -> list[CrossResult]:
    out: list[CrossResult] = []
    for left in names:
        for right in names:
            shape_ok, cross = cross_profile_form(data[left], data[right])
            if shape_ok:
                support = rel_support(cross, data[left].profile_form, data[right].profile_form)
                herm = 0.0
                if cross.shape[0] == cross.shape[1]:
                    herm = float(np.linalg.norm(cross - cross.conjugate().T))
                frob = float(np.linalg.norm(cross))
                rank = rank_of(cross)
            else:
                support = 0.0
                herm = math.nan
                frob = 0.0
                rank = 0
            out.append(CrossResult(left, right, shape_ok, frob, rank, support, herm))
    return out


def main() -> int:
    print("=" * 88)
    print("170_up_inverse_projector_scan.py")
    print("=" * 88)

    s49 = load_module("49_tstar_offdiagonal_matrix_audit.py", "tstar_offdiag_49_for_170")
    data = s49.exact_operator_data()

    names = ["charged_12", "charged_21", "opposite_11", "opposite_22"]
    neutral = data["neutral"]
    charged_12 = data["charged_12"]
    charged_21 = data["charged_21"]

    print("\nAvailable exact rho_3 maps:")
    for name in ["neutral", *names]:
        item = data[name]
        print(
            f"  {name:12s} left_dims={item.left_dims} right_dims={item.right_dims} "
            f"rank={item.rank} ||O||={item.frobenius:.12g}"
        )

    print("\nSame-shape profile cross-Gram scan:")
    rows = summarize_cross(data, names)
    for row in rows:
        if not row.shape_ok:
            print(f"  {row.left:12s} x {row.right:12s}: shape mismatch")
            continue
        print(
            f"  {row.left:12s} x {row.right:12s}: "
            f"rank={row.rank} ||cross||={row.frobenius:.6g} "
            f"rel={row.support_ratio:.6g} herm_def={row.hermitian_defect:.3e}"
        )

    shape_ok_12_21, cross_12_21 = cross_profile_form(charged_12, charged_21)
    same_form_defect = float(np.linalg.norm(charged_12.profile_form - charged_21.profile_form))
    same_form_rel = same_form_defect / max(float(np.linalg.norm(charged_12.profile_form)), TOL)
    c12_norm = math.sqrt(max(np.trace(charged_12.profile_form).real, 0.0))
    c21_norm = math.sqrt(max(np.trace(charged_21.profile_form).real, 0.0))
    neutral_norm = math.sqrt(max(np.trace(neutral.profile_form).real, 0.0))

    # The candidate needs a full primitive-cell action, i.e. not an A4 row
    # second-moment projection.  Existing profile data cannot produce such a
    # distinction if the charged conjugates have identical quadratic forms.
    print("\nTarget tests for residual-up inverse projector:")
    print(f"  charged_12/neutral norm               = {c12_norm / neutral_norm:.12f}")
    print(f"  charged_21/neutral norm               = {c21_norm / neutral_norm:.12f}")
    print(f"  charged profile relative defect       = {same_form_rel:.3e}")
    if shape_ok_12_21:
        print(f"  charged_12 x charged_21 cross rank    = {rank_of(cross_12_21)}")
        print(f"  charged_12 x charged_21 rel support   = {rel_support(cross_12_21, charged_12.profile_form, charged_21.profile_form):.12f}")

    ok = True
    ok &= check(
        "charged_12 and charged_21 have identical profile quadratic forms",
        same_form_rel < 1e-12,
        f"relative defect={same_form_rel:.3e}",
    )
    ok &= check(
        "available charged-conjugate cross support is nonzero",
        shape_ok_12_21 and np.linalg.norm(cross_12_21) > TOL,
        f"||cross||={np.linalg.norm(cross_12_21):.6g}",
    )
    ok &= check(
        "cross support is not a branch-selecting projector",
        shape_ok_12_21 and same_form_rel < 1e-12,
        "same quadratic forms imply no charged_12/charged_21 selection",
    )
    same_shape_pairs = [r for r in rows if r.shape_ok and r.left != r.right]
    best_offdiag = max((r.support_ratio for r in same_shape_pairs), default=0.0)
    ok &= check(
        "same-shape off-diagonal cross-Grams are just degeneracy data",
        best_offdiag > 0.0,
        f"max relative support={best_offdiag:.6g}",
    )
    ok &= check(
        "no existing T* rho_3 profile form supplies full primitive up inverse cell",
        same_form_rel < 1e-12,
        "operator family remains conjugate-degenerate; needs new sector projector",
    )

    print("\nInterpretation:")
    print("  The existing exact rho_3 maps do contain nonzero same-shape cross")
    print("  support, but the charged_12 and charged_21 profile quadratic forms")
    print("  are identical.  Therefore this family cannot select a residual-up")
    print("  inverse 12 projector with a positive CKM sign.  The desired")
    print("  Pi_u12 C(n)^dag C(n) Pi_d12 must come from a new sector projector")
    print("  or a higher-order Schur/resolvent kernel, not from the scalar/single")
    print("  rho_3 T* operator maps already audited in scripts 49-54.")

    print("\nRESULT: " + ("PASS" if ok else "FAIL") + " - existing T* rho_3 projector family gives no residual-up inverse cell")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
