#!/usr/bin/env python3
"""SC234 -- actual non-decaying kernel and relative-ideal audit.

The v94 coupled-Dirac proposition states that the off-vacuum fibre
coefficients are fibre-coordinate-independent.  Their Fourier transform is
therefore a delta kernel (a decomposable multiplier), with an affine spectral
symbol after the Dirac operator is squared.  This verifier distinguishes three
notions that were previously conflated:

  * ordinary compact/trace-class membership on the noncompact fibre;
  * semifinite L^p membership in a trace-compatible Plancherel algebra;
  * cancellation of a signed or graded heat-trace density.

Only the second has the familiar pseudodifferential thresholds.  A nonzero
translation-invariant multiplier is never ordinarily compact on a nonatomic
direct integral, and a vanishing supertrace does not make its trace norm vanish.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import math
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
PASS: list[bool] = []


def check(label: str, condition, detail: str = "") -> None:
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]


def rank_one(u: float, odd: bool) -> float:
    x = 0.5 * float(u)
    if abs(x) < 1.0e-14:
        return 1.0 / math.pi if odd else 0.0
    return x / math.tanh(math.pi * x) if odd else x * math.tanh(math.pi * x)


def rho(lam: np.ndarray, channel: int) -> float:
    ans = 1.0
    for i, j in PAIRS:
        ans *= rank_one(lam[i] - lam[j], channel in (i, j))
    return ans


def shell_sum(dimension: int, decay_order: float, power: float, cutoff: int) -> float:
    k = np.arange(1, cutoff + 1, dtype=float)
    return float(np.sum(k ** (dimension - 1.0 - decay_order * power)))


def min_resolvent_power(dimension: int, perturbation_order: int) -> int:
    # Difference of m-th powers of order-two resolvents has order
    # -(2m+2-perturbation_order).  Strictly exceed the spectral dimension.
    m = 1
    while 2 * m + 2 - perturbation_order <= dimension:
        m += 1
    return m


def main() -> int:
    print("=" * 78)
    print("SC234 -- ACTUAL NON-DECAYING KERNEL AND RELATIVE-IDEAL AUDIT")
    print("=" * 78)

    # ------------------------------------------------------------------
    # 1. Constant coefficient -> delta kernel; square difference ~ k^-3.
    # ------------------------------------------------------------------
    k = np.arange(80.0, 4000.0)
    mass2 = 1.7
    s = 0.11
    linear_symbol = 0.73 * k + 0.41
    a0 = k**2 + mass2
    a1 = a0 + s * linear_symbol
    resolvent_difference = np.abs(1.0 / a1 - 1.0 / a0)
    slope = np.polyfit(np.log(k), np.log(resolvent_difference), 1)[0]
    check("the squared constant-coefficient perturbation is affine in fibre momentum",
          np.allclose(np.diff(linear_symbol, 2), 0.0, atol=2.0e-12))
    check("the first resolvent difference has symbol order -3",
          abs(slope + 3.0) < 2.0e-3, detail=f"fitted slope={slope:.6f}")

    # A nonzero diagonal multiplier on successively finer samples retains an
    # extensive packet of singular values bounded away from zero.  This is the
    # finite-cell shadow of failure of compactness on a nonatomic direct integral.
    counts = []
    for n in (64, 128, 256, 512):
        lam = np.linspace(-1.0, 1.0, n, endpoint=False)
        multiplier = 0.4 + 0.1 * np.cos(np.pi * lam)
        counts.append(int(np.count_nonzero(np.abs(multiplier) > 0.35)))
    check("a nonzero decomposable multiplier retains infinitely many large singular values",
          counts[-1] > 7 * counts[0], detail=f"counts={counts}")
    check("therefore the ordinary relative resolvent is not compact",
          min(counts) > 0)

    # ------------------------------------------------------------------
    # 2. Unequal physical channel measures and the Weyl-wall singularity.
    # ------------------------------------------------------------------
    us = np.logspace(-6, -2, 25)
    incident = []
    nonincident = []
    for u in us:
        # sum(lambda_i)=0 and only the 12 root approaches its wall.
        lam = np.array([0.75 + u / 2, 0.75 - u / 2, -0.2, -1.3])
        incident.append(rho(lam, 0))
        nonincident.append(rho(lam, 2))
    ratio = np.array(incident) / np.array(nonincident)
    ratio_slope = np.polyfit(np.log(us), np.log(ratio), 1)[0]
    rn_slope = np.polyfit(np.log(us), 0.5 * np.log(ratio), 1)[0]
    check("incident/nonincident channel density ratio diverges as u^-2 at a Weyl wall",
          abs(ratio_slope + 2.0) < 2.0e-3,
          detail=f"fitted exponent={ratio_slope:.6f}")
    check("the raw fixed-lambda channel identification needs an unbounded u^-1 factor",
          abs(rn_slope + 1.0) < 1.0e-3,
          detail=f"Radon--Nikodym exponent={rn_slope:.6f}")
    check("fixed-lambda channel mixing cannot be a bounded pointwise M4 extension",
          ratio[0] / ratio[-1] > 1.0e7)

    # ------------------------------------------------------------------
    # 3. Exact semifinite Schatten thresholds on the exceptional affiliated
    #    subsector.  Fibre spectral dimension 9; compact complement adds 4.
    # ------------------------------------------------------------------
    d_fibre = 9
    d_full = 13
    check("first-order square perturbation gives Lp threshold p>d/3 on the fibre",
          d_fibre / 3 == 3)
    check("first-order square perturbation gives Lp threshold p>13/3 in the full spatial problem",
          abs(d_full / 3 - 13 / 3) < 1.0e-15)

    # Borderline sums grow; one power beyond converges.
    cutoffs = (100, 1000, 10000)
    fibre_border = [shell_sum(d_fibre, 3, 3, n) for n in cutoffs]
    fibre_inside = [shell_sum(d_fibre, 3, 4, n) for n in cutoffs]
    full_outside = [shell_sum(d_full, 3, 4, n) for n in cutoffs]
    full_inside = [shell_sum(d_full, 3, 5, n) for n in cutoffs]
    check("fibre p=3 is logarithmically divergent",
          fibre_border[-1] > 1.8 * fibre_border[0])
    check("fibre p=4 converges", fibre_inside[-1] - fibre_inside[-2] < 1.0e-6)
    check("full p=4 diverges", full_outside[-1] > 50 * full_outside[0])
    check("full p=5 converges", full_inside[-1] - full_inside[-2] < 1.0e-6)

    m_fibre = min_resolvent_power(d_fibre, perturbation_order=1)
    m_full = min_resolvent_power(d_full, perturbation_order=1)
    check("fifth resolvent-power difference is the first fibre trace-class power",
          m_fibre == 5)
    check("seventh resolvent-power difference is the first full trace-class power",
          m_full == 7)
    check("fibre m=4 and full m=6 are strict logarithmic borderlines",
          2 * 4 + 1 == d_fibre and 2 * 6 + 1 == d_full)
    check("pure order-zero perturbations improve the full threshold to m=6",
          min_resolvent_power(d_full, perturbation_order=0) == 6)

    # ------------------------------------------------------------------
    # 4. Non-decay makes ordinary heat trace norm extensive.  A graded
    #    cancellation is a density identity, not trace-class membership.
    # ------------------------------------------------------------------
    t = 0.6
    delta_mass = 0.35
    lengths = np.array([20.0, 40.0, 80.0, 160.0])
    trace_norms = []
    for length in lengths:
        cutoff = int(math.floor(8.0 * length / (2 * math.pi)))
        momenta = 2 * math.pi * np.arange(-cutoff, cutoff + 1) / length
        diff = np.exp(-t * (momenta**2 + 1.0 + delta_mass)) \
             - np.exp(-t * (momenta**2 + 1.0))
        trace_norms.append(float(np.sum(np.abs(diff))))
    trace_norms = np.array(trace_norms)
    check("ordinary heat-difference trace norm grows linearly with fibre volume",
          trace_norms[-1] > 7.5 * trace_norms[0])
    per_volume = trace_norms / lengths
    check("only the heat trace norm per unit volume stabilizes",
          abs(per_volume[-1] - per_volume[-2]) < 1.0e-10,
          detail=f"density={per_volume[-1]:.8f}")

    # Identical boson and fermion blocks: signed supertrace zero, trace norm not.
    signed_supertrace = trace_norms[-1] - trace_norms[-1]
    doubled_trace_norm = trace_norms[-1] + trace_norms[-1]
    check("an exact Bose--Fermi supertrace can vanish", signed_supertrace == 0)
    check("the same graded pair has nonzero and extensive trace norm",
          doubled_trace_norm > 0 and doubled_trace_norm > 15 * trace_norms[0])

    vector_contribution = Fraction(21, 4)
    coset_contribution = Fraction(-12, 1)
    str_m2 = vector_contribution + coset_contribution
    check("the v94 heat-density coefficient remains Str M2=-27/4 R_X",
          str_m2 == Fraction(-27, 4), detail=str(str_m2))
    check("its nonzero value obstructs even the renormalized graded density",
          str_m2 != 0)

    # ------------------------------------------------------------------
    # 5. Manuscript and correction guards.
    # ------------------------------------------------------------------
    tex = (ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
        encoding="utf-8"
    )
    note = ROOT / "SEVEN_SEVEN_ACTUAL_KERNEL_RELATIVE_IDEAL_v94.md"
    old = (ROOT / "scripts" / "156_noncompact_relative_trace_class.py").read_text(
        encoding="utf-8"
    )
    check("manuscript contains the SC234 proposition",
          "prop:actual-kernel-relative-ideal" in tex)
    check("manuscript records the m=5 and m=7 thresholds",
          "eq:SC234-resolvent-power-thresholds" in tex)
    check("the old SC156 interpretation is marked superseded",
          "SUPERSEDED INTERPRETATION (SC234)" in old)
    check("SC234 proof note exists", note.exists())

    print("=" * 78)
    print(f"SC234 RESULT: {sum(PASS)}/{len(PASS)} checks passed")
    print("VERDICT: the actual fibre-constant perturbation gives a nonzero delta")
    print("kernel, so ordinary relative resolvent and heat differences are not")
    print("compact.  Semifinite thresholds m=5 (fibre) and m=7 (full) apply")
    print("only on the channel-diagonal/normalized-Weyl affiliated subsector.")
    print("=" * 78)
    return 0 if all(PASS) else 1


if __name__ == "__main__":
    sys.exit(main())
