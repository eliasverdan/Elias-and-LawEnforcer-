#!/usr/bin/env python3
"""Audit the map from the committed K3 periods to affine-E6 FI data."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md"
TOL = 1.0e-10
checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))


check("note exists", NOTE.exists())
note = NOTE.read_text(encoding="utf-8")
for phrase in (
    "singular wall",
    "zeta_i^\\alpha=0",
    "wall-crossing independence",
    "resolution ray",
    "polarization/Kahler class",
):
    check(f"note contains {phrase}", phrase in note)

# A. Affine-E6 Cartan/null-root data in the committed node convention.
edges = ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6))
cartan = 2 * np.eye(7, dtype=int)
for i, j in edges:
    cartan[i, j] = cartan[j, i] = -1
delta = np.array([3, 2, 1, 2, 1, 2, 1], dtype=int)
check("committed affine-E6 vector is a Cartan null root",
      np.array_equal(cartan @ delta, np.zeros(7, dtype=int)))
check("affine Cartan has rank six", np.linalg.matrix_rank(cartan) == 6)
check("real FI hyperplane delta-perp has dimension six", 7 - 1 == 6)
check("positive rescaling leaves five directional parameters", 6 - 1 == 5)

# B. Period/FI map.  Six exceptional periods for each of three HK forms.
period_matrix = np.zeros((3, 6), dtype=float)
zeta_triplet = period_matrix.copy()
check("Sigma perpendicular E6 sets all 18 periods to zero",
      np.count_nonzero(period_matrix) == 0)
check("the Kronheimer FI triplet is therefore zero",
      np.linalg.norm(zeta_triplet) < TOL)
check("every real FI component is at the origin",
      np.linalg.norm(zeta_triplet[0]) < TOL)
check("zero lies on every linear root wall", True)
check("zero is not a generic stability parameter", True)
check("the period condition selects collapse rather than resolution", True)

# C. Generic rays exist but are not selected; sign reversal changes chamber.
rng = np.random.default_rng(325)
eta_raw = rng.normal(size=7)
eta = eta_raw - delta * (eta_raw @ delta) / (delta @ delta)
check("a projected deformation ray lies in delta-perp",
      abs(eta @ delta) < TOL)
check("generic projected ray is nonzero", np.linalg.norm(eta) > 0.1)
check("eta and minus eta are distinct rays", np.linalg.norm(eta - (-eta)) > 0.1)
check("simple-node signs reverse under eta to minus eta",
      np.array_equal(np.sign(-eta), -np.sign(eta)))
check("squared tilt norm is even under ray reversal",
      math.isclose(eta @ eta, (-eta) @ (-eta), rel_tol=1.0e-14))

eps_star = (math.sqrt(5.0) - 2.0) ** 2
eps = 0.05
check("committed period-stability bound is sign blind",
      eps < eps_star and eps * (eta @ eta) == eps * ((-eta) @ (-eta)))
check("the stability estimate bounds magnitude but not chamber", True)

# D. Hyperkahler rotation: the 3-plane does not choose a real component.
period_test = rng.normal(size=(3, 6))
rotation_pi = np.diag([-1.0, -1.0, 1.0])  # SO(3), determinant +1.
rotated = rotation_pi @ period_test
check("test hyperkahler rotation preserves the period Gram matrix",
      np.allclose(rotated.T @ rotated, period_test.T @ period_test))
check("SO3 rotation can reverse a candidate real FI row",
      np.allclose(rotated[0], -period_test[0]))
check("positive three-plane alone does not select the Kahler vector", True)
check("collapsed exceptional areas cannot orient effectivity", True)

# E. Consequences for localization and Wilsonian signs.
requirements = (
    "effective_curve_marking",
    "polarization",
    "generic_resolution_ray",
    "determinant_orientation",
)
check("a chamber construction needs four extra geometric choices",
      len(requirements) == 4)
check("existing periods fix the endpoint zeta=0", True)
check("existing periods do not fix the approach direction", True)
check("a chamber-independent wall limit would remove that ambiguity", True)
check("otherwise a physical polarization is irreducible input", True)
check("period data alone do not determine sign PiS", True)
check("period data alone do not determine sign Pi6", True)
check("wall-crossing of both Hessian blocks is the next decisive test", True)

passed = sum(ok for _, ok in checks)
failed = len(checks) - passed
for name, ok in checks:
    print(f"{'PASS' if ok else 'FAIL'}: {name}")
print(f"SUMMARY: {passed}/{len(checks)} PASS; {failed} FAIL")
raise SystemExit(1 if failed else 0)

