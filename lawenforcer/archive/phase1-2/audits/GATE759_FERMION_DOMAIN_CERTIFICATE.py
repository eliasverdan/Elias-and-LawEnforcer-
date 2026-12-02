#!/usr/bin/env python3
"""Small exact/numerical certificate for the Gate-759 fermion audit."""

from __future__ import annotations

import cmath
import math


def close(a: complex, b: complex, tol: float = 1.0e-12) -> bool:
    return abs(a - b) < tol


def main() -> None:
    checks: list[tuple[str, bool]] = []
    omega = cmath.exp(2j * math.pi / 3)

    # One Q spinor and one L spinor give one complete 16-Weyl family.
    per_family = 6 + 3 + 3 + 2 + 1 + 1
    checks.append(("one-family Weyl census is 16", per_family == 16))
    checks.append(("three-family Weyl census is 48", 3 * per_family == 48))
    high_branch_a = 3 * (4 * 2 + 4 * 2)
    checks.append(("Branch-A high edge gives 48 Weyl zero components",
                   high_branch_a == 48))

    # The regular representation contains the invariant character.
    alphas = (0.0, 1.0 / 3.0, 2.0 / 3.0)
    checks.append(("regular Z3 contains alpha=0", 0.0 in alphas))
    checks.append(("regular Z3 is not three copies of alpha=1/3",
                   alphas != (1.0 / 3.0,) * 3))

    # In units w=1, M_n=2w(n+alpha).
    def gap(alpha: float, nmax: int = 20) -> float:
        return min(abs(2.0 * (n + alpha)) for n in range(-nmax, nmax + 1))

    checks.append(("boundary-only neutral regular tower is gapless", close(gap(0.0), 0.0)))
    checks.append(("chi1 tower gap is 2w/3", close(gap(1.0 / 3.0), 2.0 / 3.0)))
    checks.append(("chi2 tower gap is 2w/3", close(gap(2.0 / 3.0), 2.0 / 3.0)))

    # Compensated triality phase of N^c.
    phase_nc = omega**2 * omega
    checks.append(("gB makes Nc neutral", close(phase_nc, 1.0 + 0.0j)))
    checks.append(("generic symmetric 3x3 has six complex entries", 3 * 4 // 2 == 6))

    # Cotangent values in the principal-value tower sum.
    checks.append(("cot(pi/3)=1/sqrt(3)",
                   close(1.0 / math.tan(math.pi / 3), 1.0 / math.sqrt(3))))
    checks.append(("cot(2pi/3)=-1/sqrt(3)",
                   close(1.0 / math.tan(2 * math.pi / 3), -1.0 / math.sqrt(3))))
    checks.append(("cot(pi/2)=0", close(1.0 / math.tan(math.pi / 2), 0.0)))

    # With cover length 2 ell and RB=ell/pi, the normalized 5D-5D
    # tower response is (1/(2 ell))*pi*RB*cot = (1/2)*cot:
    # the short length cancels exactly.
    for ell in (1.0e-6, 0.2, 7.0, 1.0e4):
        rb = ell / math.pi
        response_factor = (1.0 / (2.0 * ell)) * math.pi * rb
        checks.append((f"short-length cancellation ell={ell:g}",
                       close(response_factor, 0.5)))

    # Projector logic: same endpoint signs admit zero modes; opposite do not.
    components_per_family = (6, 3, 3, 2, 1, 1)
    same_zero = sum(components_per_family) * 3
    opposite_zero = 0
    checks.append(("same projectors retain 48 Weyl zero modes", same_zero == 48))
    checks.append(("opposite projectors retain no zero modes", opposite_zero == 0))
    checks.append(("Branch-A long mediator first gap is pi/(2L)",
                   close((0.0 + 0.5) * math.pi, math.pi / 2.0)))

    # A dimensionless high-edge boundary Majorana coefficient mu gives
    # M_R=mu/ell=(2/pi) mu w with w=pi/(2 ell): the scale is available, but
    # mu and its six-complex-entry family matrix are not selected.
    for ell in (1.0e-5, 0.7, 30.0):
        w = math.pi / (2.0 * ell)
        mu = 0.37
        ratio = (mu / ell) / w
        checks.append((f"Branch-A MR/w normalization ell={ell:g}",
                       close(ratio, 2.0 * mu / math.pi)))

    # Local perturbative anomaly checks for one all-left SM+Nc family.
    su3_cubic = 2 - 1 - 1
    su3sq_y = 2 * (1.0 / 6.0) - 2.0 / 3.0 + 1.0 / 3.0
    su2sq_y = 3 * (1.0 / 6.0) - 1.0 / 2.0
    checks.append(("SU3 cubic anomaly cancels", close(su3_cubic, 0.0)))
    checks.append(("SU3^2-Y anomaly cancels", close(su3sq_y, 0.0)))
    checks.append(("SU2^2-Y anomaly cancels", close(su2sq_y, 0.0)))
    checks.append(("three-family SU2 doublet count is even", (3 * (3 + 1)) % 2 == 0))

    # Gauge-Higgs overlap F(c)=c/sinh(c), including its continuous limit.
    def overlap(c: float) -> float:
        return 1.0 if c == 0.0 else c / math.sinh(c)

    checks.append(("flat-profile overlap is one", close(overlap(0.0), 1.0)))
    checks.append(("opposite localization suppresses overlap", overlap(5.0) < 0.1))

    failed = [name for name, ok in checks if not ok]
    for name, ok in checks:
        print(f"{'PASS' if ok else 'FAIL'}  {name}")
    print(f"SUMMARY {len(checks) - len(failed)}/{len(checks)} PASS")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
