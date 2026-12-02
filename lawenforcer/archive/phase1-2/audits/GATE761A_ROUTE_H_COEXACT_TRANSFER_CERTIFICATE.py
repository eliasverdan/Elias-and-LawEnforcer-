#!/usr/bin/env python3
"""Dependency-free certificate for the noncanonical Route-H audit.

This checks only finite boundary-transfer identities.  It deliberately does
not claim a mixed-order strong-ellipticity theorem for the full gauge/BFV
operator.
"""

from __future__ import annotations

from fractions import Fraction as F
from itertools import permutations
import json
import math


def det(matrix):
    """Exact determinant for a small square matrix."""
    n = len(matrix)
    total = matrix[0][0] * 0
    for perm in permutations(range(n)):
        inversions = sum(
            perm[i] > perm[j] for i in range(n) for j in range(i + 1, n)
        )
        term = matrix[0][perm[0]]
        for row in range(1, n):
            term *= matrix[row][perm[row]]
        total += (-1 if inversions % 2 else 1) * term
    return total


def shared_identity(A, B, C, kappa, beta):
    delta = A * C - B * B
    assert delta > 0 and A > 0 and kappa > 0
    d_ww = kappa * kappa * A / delta
    matrix = [
        [A, B, F(0)],
        [beta * B, F(1) + beta * C, -beta * kappa],
        [F(0), -kappa, d_ww],
    ]
    lhs = det(matrix)
    rhs = A * d_ww
    assert lhs == rhs
    rho_t = A + beta * delta
    return {
        "det_longitudinal_A5": str(lhs),
        "expected_beta_independent": str(rhs),
        "rho_transverse": str(rho_t),
        "delta": str(delta),
    }


def broken_scalar_identity(c, s, k, z):
    matrix = [
        [c - z * k * s, z * s / k],
        [k * k * c, -c],
    ]
    lhs = det(matrix)
    rhs = -(c * c)
    assert lhs == rhs
    return {"det_longitudinal_A5": str(lhs), "expected": str(rhs)}


def broken_two_copy_identity():
    # Exact, deliberately noncommuting diagonal transfer data and symmetric Z.
    c1, c2 = F(2, 3), F(5, 7)
    s1, s2 = F(3, 5), F(4, 9)
    k = F(7, 6)
    z11, z12, z22 = F(4, 5), F(2, 7), F(3, 4)
    C = [[c1, F(0)], [F(0), c2]]
    S = [[s1, F(0)], [F(0), s2]]
    Z = [[z11, z12], [z12, z22]]

    def mmul(x, y):
        return [
            [sum(x[i][m] * y[m][j] for m in range(len(y))) for j in range(len(y[0]))]
            for i in range(len(x))
        ]

    ZS = mmul(Z, S)
    top_left = [[C[i][j] - k * ZS[i][j] for j in range(2)] for i in range(2)]
    top_right = [[ZS[i][j] / k for j in range(2)] for i in range(2)]
    lower_left = [[k * k * C[i][j] for j in range(2)] for i in range(2)]
    lower_right = [[-C[i][j] for j in range(2)] for i in range(2)]
    matrix = [
        top_left[0] + top_right[0],
        top_left[1] + top_right[1],
        lower_left[0] + lower_right[0],
        lower_left[1] + lower_right[1],
    ]
    lhs = det(matrix)
    rhs = (c1 * c2) ** 2
    assert lhs == rhs
    return {"det_longitudinal_A5": str(lhs), "expected_det_C_squared": str(rhs)}


def bisect(function, lo, hi, iterations=100):
    flo, fhi = function(lo), function(hi)
    assert flo * fhi < 0
    for _ in range(iterations):
        mid = (lo + hi) / 2.0
        fmid = function(mid)
        if flo * fmid <= 0:
            hi, fhi = mid, fmid
        else:
            lo, flo = mid, fmid
    return (lo + hi) / 2.0


def positivity_checks():
    ell = 1.0
    positive_z = 0.4
    positive_samples = [
        math.cosh(k * ell) + positive_z * k * math.sinh(k * ell)
        for k in (0.1, 0.5, 1.0, 2.0, 5.0)
    ]
    assert min(positive_samples) > 0.0

    negative_z = -0.4
    equation = lambda k: 1.0 + negative_z * k * math.tanh(k * ell)
    root = bisect(equation, 2.0, 4.0)
    assert abs(equation(root)) < 1.0e-12
    return {
        "positive_z": positive_z,
        "minimum_sampled_hyperbolic_characteristic": min(positive_samples),
        "negative_z": negative_z,
        "forbidden_decaying_root_kappa": root,
    }


def main():
    shared = shared_identity(F(5, 3), F(2, 5), F(7, 4), F(3, 2), F(11, 13))
    broken = broken_scalar_identity(F(2, 3), F(3, 5), F(7, 6), F(4, 5))
    broken_cross = broken_two_copy_identity()

    # If the gauge condition is shifted naively to g+kappa*Z*e in U while
    # a,e remain in W, the restricted Green form contains
    # -kappa*beta*(a*e' - e*a').  This witness is nonzero for beta != 0.
    kappa, beta = F(3, 2), F(5, 7)
    a, e, a_prime, e_prime = F(1), F(0), F(0), F(1)
    non_lagrangian_witness = -kappa * beta * (a * e_prime - e * a_prime)
    assert non_lagrangian_witness != 0

    # Ordinary homogeneous boundary-order test.  The full determinant at
    # lambda=0 is r, but its principal mixed-order part is -z*lambda=0.
    z, tangential_norm, spectral_lambda = 0.4, 2.0, 0.0
    r = math.sqrt(tangential_norm**2 - spectral_lambda)
    full_boundary_determinant = r - z * spectral_lambda
    homogeneous_principal_determinant = -z * spectral_lambda
    assert full_boundary_determinant > 0.0
    assert homogeneous_principal_determinant == 0.0

    report = {
        "certificate": "GATE761A_ROUTE_H_COEXACT_TRANSFER",
        "status": "finite identities pass; full mixed-order strong ellipticity not certified",
        "shared_exact_rational_check": shared,
        "broken_scalar_exact_rational_check": broken,
        "broken_two_copy_noncommuting_check": broken_cross,
        "positivity_cone_check": positivity_checks(),
        "naive_Q_gauge_plane": {
            "restricted_Green_form_witness": str(non_lagrangian_witness),
            "is_lagrangian_for_nonzero_beta": False,
        },
        "ordinary_principal_boundary_symbol": {
            "full_det_at_lambda_zero": full_boundary_determinant,
            "homogeneous_principal_det_at_lambda_zero": homogeneous_principal_determinant,
            "standard_strong_ellipticity_certified": False,
        },
    }
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
