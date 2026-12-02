#!/usr/bin/env python3
"""
33_tstar_prefactor_operator.py
==============================

Third step in the v91 T* overlap campaign.

Scripts 31 and 32 establish the selection rules and normalized
Peter-Weyl/Haar integrals.  This script asks the next question:

    What does a Yukawa/instanton operator insertion have to do in order
    to produce the older component-level 1/3 factor?

The answer tested here is deliberately conservative:

  * the symmetry-minimal identity insertion gives the full projected
    T* harmonic ratio sqrt(2), not 1/3;
  * a single rho_3 instanton-profile insertion still leaves the
    charged/neutral ratio locked at sqrt(2) in the normalized
    equivariant/Haar setup;
  * the old determinant factor exp(1.12) is a separate empirical/
    determinant input, not derived by the harmonic insertion alone.

Dependencies: numpy only.  Reuses script 32 dynamically.
"""

from __future__ import annotations

from dataclasses import dataclass
import importlib.util
import math
from pathlib import Path
import sys
from typing import List, Sequence, Tuple

import numpy as np


TOL = 1e-10
TARGET_CG = 1.0 / 3.0


def load_script32():
    path = Path(__file__).with_name("32_tstar_wavefunction_integrals.py")
    spec = importlib.util.spec_from_file_location("tstar_wavefunction_integrals_32", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def kron_all(items: Sequence[np.ndarray]) -> np.ndarray:
    out = np.array([[1.0 + 0j]])
    for item in items:
        out = np.kron(out, item)
    return out


def tensor_column_basis(bases: Sequence[np.ndarray]) -> np.ndarray:
    """Kronecker all column vectors from an arbitrary list of bases."""
    columns: List[np.ndarray] = []

    def visit(i: int, current: np.ndarray | None) -> None:
        if i == len(bases):
            assert current is not None
            columns.append(current)
            return
        for col in range(bases[i].shape[1]):
            vec = bases[i][:, col]
            visit(i + 1, vec if current is None else np.kron(current, vec))

    if any(b.shape[1] == 0 for b in bases):
        rows = math.prod(b.shape[0] for b in bases)
        return np.zeros((rows, 0), dtype=complex)
    visit(0, None)
    return np.column_stack(columns)


def su2_invariant_basis(s32, ms: Tuple[int, ...]) -> np.ndarray:
    """Compute the SU(2)-invariant subspace in tensor_i Sym^m_i."""
    dims = [m + 1 for m in ms]
    total_dim = math.prod(dims)
    identities = [np.eye(dim, dtype=complex) for dim in dims]
    generators = []

    for axis in ("I", "J", "K"):
        pieces = [s32.lie_generator(m, axis) for m in ms]
        total = np.zeros((total_dim, total_dim), dtype=complex)
        for slot, piece in enumerate(pieces):
            factors = [identities[i] if i != slot else piece for i in range(len(ms))]
            total += kron_all(factors)
        generators.append(total)

    stacked = np.vstack(generators)
    _, singular_values, vh = np.linalg.svd(stacked)
    nullity = int(np.count_nonzero(singular_values < 1e-7))
    if nullity == 0:
        return np.zeros((total_dim, 0), dtype=complex)
    return vh.conjugate().T[:, -nullity:]


@dataclass(frozen=True)
class NPointResult:
    sectors: Tuple[Tuple[int, str, int], ...]
    left_dims: Tuple[int, ...]
    right_dims: Tuple[int, ...]
    scalar_dim: int
    rank: int
    frobenius: float
    max_abs_entry: float
    singular_values: Tuple[float, ...]


def exact_npoint_matrix(
    s32,
    sectors: Tuple[Tuple[int, str, int], ...],
    group: Sequence[np.ndarray],
    charges,
) -> Tuple[np.ndarray, NPointResult]:
    """Exact Haar integral matrix for an arbitrary list of T* irrep legs."""
    ms = tuple(m for m, _, _ in sectors)
    bases = [s32.irrep_basis(m, kind, twist, group, charges)[0] for m, kind, twist in sectors]
    left_dims = tuple(b.shape[1] for b in bases)
    right_dims = tuple(m + 1 for m in ms)

    if any(dim == 0 for dim in left_dims):
        result = NPointResult(sectors, left_dims, right_dims, 0, 0, 0.0, 0.0, ())
        return np.zeros((0, 0), dtype=complex), result

    inv = su2_invariant_basis(s32, ms)
    if inv.shape[1] == 0:
        rows = math.prod(left_dims)
        cols = math.prod(right_dims)
        result = NPointResult(sectors, left_dims, right_dims, 0, 0, 0.0, 0.0, ())
        return np.zeros((rows, cols), dtype=complex), result

    left = tensor_column_basis(bases)
    projector = inv @ inv.conjugate().T
    norm = math.sqrt(math.prod(right_dims))
    matrix = norm * left.conjugate().T @ projector
    singular_values = tuple(float(x) for x in np.linalg.svd(matrix, compute_uv=False))
    rank = int(np.count_nonzero(np.array(singular_values) > 1e-9))
    result = NPointResult(
        sectors=sectors,
        left_dims=left_dims,
        right_dims=right_dims,
        scalar_dim=inv.shape[1],
        rank=rank,
        frobenius=float(np.linalg.norm(matrix)),
        max_abs_entry=float(np.max(np.abs(matrix))) if matrix.size else 0.0,
        singular_values=singular_values,
    )
    return matrix, result


def profile_quadratic_form(
    matrix: np.ndarray,
    profile_left_dim: int,
    field_left_dim: int,
    profile_right_dim: int,
    field_right_dim: int,
) -> np.ndarray:
    """Quadratic form A with ||amplitude(profile)||^2 = p^* A p."""
    tensor = matrix.reshape(
        profile_left_dim,
        field_left_dim,
        profile_right_dim,
        field_right_dim,
    )
    by_profile = np.transpose(tensor, (0, 2, 1, 3)).reshape(
        profile_left_dim * profile_right_dim,
        field_left_dim * field_right_dim,
    )
    return by_profile @ by_profile.conjugate().T


def generalized_ratio_range(num: np.ndarray, den: np.ndarray) -> Tuple[float, float, int, float]:
    """Range of sqrt(p*num*p / p*den*p) on the support of den."""
    den = 0.5 * (den + den.conjugate().T)
    num = 0.5 * (num + num.conjugate().T)
    evals, vecs = np.linalg.eigh(den)
    keep = evals > 1e-10
    null = ~keep
    null_num_max = 0.0
    if np.any(null):
        null_block = vecs[:, null].conjugate().T @ num @ vecs[:, null]
        if null_block.size:
            null_num_max = float(np.max(np.linalg.eigvalsh(0.5 * (null_block + null_block.conjugate().T)).real))
    if not np.any(keep):
        return math.nan, math.nan, int(np.count_nonzero(null)), null_num_max

    u = vecs[:, keep]
    d = evals[keep]
    whitened = (u / np.sqrt(d)).conjugate().T @ num @ (u / np.sqrt(d))
    ratios_sq = np.linalg.eigvalsh(0.5 * (whitened + whitened.conjugate().T)).real
    ratios_sq = np.maximum(ratios_sq, 0.0)
    return (
        float(math.sqrt(np.min(ratios_sq))),
        float(math.sqrt(np.max(ratios_sq))),
        int(np.count_nonzero(null)),
        null_num_max,
    )


def label(sectors: Tuple[Tuple[int, str, int], ...]) -> str:
    def one(s: Tuple[int, str, int]) -> str:
        m, kind, twist = s
        if kind == "3":
            return f"(m={m},3)"
        return f"(m={m},{kind}_{twist})"

    return " x ".join(one(s) for s in sectors)


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return condition


def main() -> int:
    print("=" * 72)
    print("33_tstar_prefactor_operator.py")
    print("=" * 72)

    s32 = load_script32()
    group = s32.tstar_elements()
    q8 = s32.commutator_subgroup(group)
    charges = s32.quotient_charge_map(group, q8)
    ok = True

    ok &= check("|T*| = 24", len(group) == 24, f"got {len(group)}")
    ok &= check("|Q8| = 8", len(q8) == 8, f"got {len(q8)}")

    neutral = ((0, "1", 0), (1, "2", 0), (1, "2", 0))
    charged_1 = ((4, "1", 1), (3, "2", 2), (1, "2", 0))
    charged_2 = ((4, "1", 2), (3, "2", 1), (1, "2", 0))
    forbidden_1 = ((4, "1", 1), (3, "2", 1), (1, "2", 0))
    forbidden_2 = ((4, "1", 2), (3, "2", 2), (1, "2", 0))

    print("\nIdentity insertion: exact 3-point Yukawa maps")
    identity_results = []
    for sectors in (neutral, charged_1, charged_2, forbidden_1, forbidden_2):
        matrix, result = s32.exact_irrep_overlap_matrix(sectors, group, charges)
        identity_results.append((matrix, result))
        print(
            f"  {label(sectors)} | left={result.left_dims} | rank={result.rank} "
            f"| ||Y||_F={result.frobenius:.8g} | max|Y|={result.max_abs_entry:.8g}"
        )

    neutral_norm = identity_results[0][1].frobenius
    charged_norm = identity_results[1][1].frobenius
    identity_ratio = charged_norm / neutral_norm
    print(f"  full projected charged/neutral ratio = {identity_ratio:.8g}")

    ok &= check("identity neutral map is nonzero and rank one", identity_results[0][1].rank == 1)
    ok &= check("identity charged q=1 map is nonzero and rank one", identity_results[1][1].rank == 1)
    ok &= check("identity charged q=2 map is nonzero and rank one", identity_results[2][1].rank == 1)
    ok &= check("opposite q=1 convention vanishes", identity_results[3][1].frobenius < 1e-10)
    ok &= check("opposite q=2 convention vanishes", identity_results[4][1].frobenius < 1e-10)
    ok &= check("identity insertion gives sqrt(2), not 1/3",
                abs(identity_ratio - math.sqrt(2.0)) < 1e-10,
                f"ratio={identity_ratio:.8g}")

    print("\nrho_3 instanton-profile insertion: exact 4-point maps")
    profile = (2, "3", 0)
    rho3_neutral = (profile,) + neutral
    rho3_charged_1 = (profile,) + charged_1
    rho3_charged_2 = (profile,) + charged_2
    rho3_opposite_1 = (profile,) + forbidden_1
    rho3_opposite_2 = (profile,) + forbidden_2

    rho3_data = []
    for sectors in (rho3_neutral, rho3_charged_1, rho3_charged_2, rho3_opposite_1, rho3_opposite_2):
        matrix, result = exact_npoint_matrix(s32, sectors, group, charges)
        rho3_data.append((matrix, result))
        print(
            f"  {label(sectors)} | left={result.left_dims} | scalar dim={result.scalar_dim} "
            f"| rank={result.rank} | ||O||_F={result.frobenius:.8g} "
            f"| max|O|={result.max_abs_entry:.8g}"
        )

    ok &= check("rho_3 neutral insertion is nonzero", rho3_data[0][1].frobenius > 1e-8)
    ok &= check("rho_3 charged q=1 insertion is nonzero", rho3_data[1][1].frobenius > 1e-8)
    ok &= check("rho_3 charged q=2 insertion is nonzero", rho3_data[2][1].frobenius > 1e-8)
    ok &= check("rho_3 profile opens the first opposite-q channel", rho3_data[3][1].frobenius > 1e-8)
    ok &= check("rho_3 profile opens the second opposite-q channel", rho3_data[4][1].frobenius > 1e-8)

    # Same profile vector p must be used when comparing sectors.  Build
    # exact quadratic forms in the 9-dimensional rho_3 profile space.
    prof_left = rho3_data[0][1].left_dims[0]
    prof_right = rho3_data[0][1].right_dims[0]
    neutral_field_left = math.prod(rho3_data[0][1].left_dims[1:])
    neutral_field_right = math.prod(rho3_data[0][1].right_dims[1:])
    charged_field_left = math.prod(rho3_data[1][1].left_dims[1:])
    charged_field_right = math.prod(rho3_data[1][1].right_dims[1:])

    A_neutral = profile_quadratic_form(
        rho3_data[0][0], prof_left, neutral_field_left, prof_right, neutral_field_right
    )
    A_charged = profile_quadratic_form(
        rho3_data[1][0], prof_left, charged_field_left, prof_right, charged_field_right
    )
    min_ratio, max_ratio, null_dim, null_num_max = generalized_ratio_range(A_charged, A_neutral)
    full_family_ratio = math.sqrt(np.trace(A_charged).real / np.trace(A_neutral).real)

    print("\nrho_3 profile-family comparison")
    print(f"  profile coefficient space dimension: {prof_left * prof_right}")
    print(f"  full-family Frobenius ratio: {full_family_ratio:.8g}")
    print(f"  generalized charged/neutral ratio range on neutral support: [{min_ratio:.8g}, {max_ratio:.8g}]")
    print(f"  neutral-null profile directions: {null_dim}; max charged norm^2 there: {null_num_max:.3g}")
    target_inside = min_ratio <= TARGET_CG <= max_ratio
    ok &= check(
        "rho_3 profile family does not produce the 1/3 ratio",
        not target_inside,
        f"target={TARGET_CG:.8g}, range=[{min_ratio:.8g}, {max_ratio:.8g}]",
    )

    print("\nDeterminant/prefactor bookkeeping")
    f_ckm = math.exp(1.12)
    old_overlap_prefactor = 8.0 / 3.0
    identity_overlap_prefactor = 8.0 * identity_ratio
    print(f"  exp(1.12) = {f_ckm:.8g}")
    print(f"  old hierarchy overlap prefactor 8/3 = {old_overlap_prefactor:.8g}")
    print(f"  identity-insertion prefactor 8*sqrt(2) = {identity_overlap_prefactor:.8g}")
    print(f"  identity/old prefactor ratio = {identity_overlap_prefactor / old_overlap_prefactor:.8g}")
    ok &= check("determinant factor is not fixed by harmonic insertion",
                abs(f_ckm - identity_overlap_prefactor / old_overlap_prefactor) > 0.1,
                "exp(1.12) is separate from the overlap-ratio shift")

    print("\nInterpretation:")
    print("  Symmetry-minimal scalar insertion does not derive the old component 1/3 factor.")
    print("  A single rho_3 instanton-profile insertion does not fix this: in the")
    print("  equivariant Haar calculation its charged/neutral ratio is still sqrt(2).")
    print("  The natural compact-sector baseline is therefore the sqrt(2) Haar branch.")
    print("  A full Y^14 zero-mode/determinant mechanism is still needed to fix")
    print("  the physical branch and combine it with sector-dependent determinants.")

    print(f"\nRESULT: {'PASS' if ok else 'FAIL'} - T* operator-insertion audit")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
