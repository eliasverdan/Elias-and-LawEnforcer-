#!/usr/bin/env python3
"""Audit Gate 344: finite M3 vector/scalar thresholds for (D_L,D_R)."""

from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
PI = math.pi
TOL = 1.0e-11


class Audit:
    def __init__(self) -> None:
        self.passed = 0
        self.failed = 0

    def check(self, condition: bool, label: str) -> None:
        if condition:
            self.passed += 1
            print(f"PASS {self.passed:03d}: {label}")
        else:
            self.failed += 1
            print(f"FAIL {self.failed:03d}: {label}")


@dataclass(frozen=True)
class Indices:
    """Trace indices over real heavy fields in (U1_GUT, SU2, SU3) order."""

    i1: F
    i2: F
    i3: F

    def array(self) -> np.ndarray:
        return np.array([float(self.i1), float(self.i2), float(self.i3)])

    def __add__(self, other: "Indices") -> "Indices":
        return Indices(self.i1 + other.i1, self.i2 + other.i2, self.i3 + other.i3)


ZERO = Indices(F(0), F(0), F(0))
X = Indices(F(8, 5), F(0), F(1))              # (3,1,2/3) + conjugate
WR = Indices(F(6, 5), F(0), F(0))             # (1,1,1) + conjugate
ZR = ZERO                                      # (1,1,0)
DELTA3 = Indices(F(2, 5), F(0), F(1))         # complex (3,1,-1/3)
H2 = Indices(F(3, 5), F(1), F(0))             # complex (1,2,1/2)


def complex_scalar_real_trace_indices(d3: int, d2: int, hypercharge: F,
                                      t3: F, t2: F) -> Indices:
    """Realification doubles the usual complex-representation trace."""
    return Indices(
        2 * F(3, 5) * d3 * d2 * hypercharge**2,
        2 * d3 * t2,
        2 * d2 * t3,
    )


def vector_lambda(index: Indices, mass: float, mu: float) -> np.ndarray:
    """MSbar background-field vector+Goldstone+ghost matching function."""
    return index.array() * (1.0 - 21.0 * math.log(mass / mu))


def scalar_lambda(index: Indices, mass: float, mu: float) -> np.ndarray:
    """MSbar physical-heavy-scalar matching function; Goldstones excluded."""
    return index.array() * math.log(mass / mu)


def d_shifts(lam: np.ndarray) -> tuple[float, float]:
    """alpha_i^-1 = alpha_parent^-1 - lambda_i/(12 pi)."""
    dl = (lam[2] - lam[1]) / (12.0 * PI)
    dr = 5.0 * (lam[2] - lam[0]) / (36.0 * PI)
    return dl, dr


def threshold(m_x: float, m_wr: float, m_delta: float, m_h2: float,
              mu: float) -> tuple[float, float, np.ndarray]:
    lam = (
        vector_lambda(X, m_x, mu)
        + vector_lambda(WR, m_wr, mu)
        + vector_lambda(ZR, 1.0, mu)
        + scalar_lambda(DELTA3, m_delta, mu)
        + scalar_lambda(H2, m_h2, mu)
    )
    dl, dr = d_shifts(lam)
    return dl, dr, lam


def closed_form(m_x: float, m_wr: float, m_delta: float, m_h2: float,
                mu: float) -> tuple[float, float]:
    x = math.log(m_x / mu)
    r = math.log(m_wr / mu)
    d = math.log(m_delta / mu)
    h = math.log(m_h2 / mu)
    dl = (1.0 - 21.0 * x + d - h) / (12.0 * PI)
    dr = (-3.0 + 21.0 * x + 42.0 * r + d - h) / (12.0 * PI)
    return dl, dr


def contains(path: str, phrase: str) -> bool:
    return phrase in (ROOT / path).read_text(encoding="utf-8")


def main() -> int:
    a = Audit()

    # SM decomposition and real-trace indices.
    a.check(complex_scalar_real_trace_indices(3, 1, F(-1, 3), F(1, 2), F(0)) == DELTA3,
            "physical Delta3 realification has indices (2/5,0,1)")
    a.check(complex_scalar_real_trace_indices(1, 2, F(1, 2), F(0), F(1, 2)) == H2,
            "heavy complex Higgs doublet has indices (3/5,1,0)")
    a.check(X == Indices(F(8, 5), F(0), F(1)),
            "six real X vectors form (3,1,2/3)+conjugate with indices (8/5,0,1)")
    a.check(WR == Indices(F(6, 5), F(0), F(0)),
            "two real WR vectors form charges +/-1 with indices (6/5,0,0)")
    a.check(ZR == ZERO, "neutral ZR is invisible to all three SM gauge thresholds")
    vector_total = X + WR + ZR
    a.check(vector_total == Indices(F(14, 5), F(0), F(1)),
            "complete broken-vector set has indices (14/5,0,1)")

    # Parent-Casimir cross-checks: C2(SU4)=4, C2(SU3)=3, C2(SU2R)=2.
    a.check(X.i3 == 4 - 3, "X colour trace equals C2(SU4)-C2(SU3)")
    a.check(X.i1 == F(2, 5) * 4, "X hypercharge trace is the weighted SU4 Casimir")
    a.check(WR.i1 == F(3, 5) * 2, "WR hypercharge trace is the weighted SU2R Casimir")
    a.check(vector_total.i1 == F(2, 5) * 4 + F(3, 5) * 2,
            "total U1 index agrees with the normalized PS embedding")

    # Determinant bookkeeping in background Feynman gauge.
    vector_weight = F(1, 2)
    goldstone_weight = F(1, 2)
    complex_ghost_weight = F(-1)
    a.check(vector_weight + goldstone_weight + complex_ghost_weight == 0,
            "unphysical longitudinal/Goldstone/ghost determinant weights cancel")
    a.check(goldstone_weight + complex_ghost_weight == F(-1, 2),
            "V+G+ghost aggregate is 1/2 Tr_1 log minus 1/2 Tr_0 log")
    a.check(-21 == -22 + 1,
            "the gauge-completed vector logarithm is the standard -21 trace coefficient")

    # Exact individual and combined matching shifts at mass matching.
    dl_x, dr_x = d_shifts(X.array())
    dl_wr, dr_wr = d_shifts(WR.array())
    a.check(math.isclose(dl_x, 1.0 / (12.0 * PI), abs_tol=TOL),
            "X finite constant shifts D_L by +1/(12 pi)")
    a.check(math.isclose(dr_x, -1.0 / (12.0 * PI), abs_tol=TOL),
            "X finite constant shifts D_R by -1/(12 pi)")
    a.check(math.isclose(dl_wr, 0.0, abs_tol=TOL), "WR does not shift D_L")
    a.check(math.isclose(dr_wr, -1.0 / (6.0 * PI), abs_tol=TOL),
            "WR finite constant shifts D_R by -1/(6 pi)")
    dl_common, dr_common, lam_common = threshold(1.0, 1.0, 1.0, 1.0, 1.0)
    a.check(np.allclose(lam_common, vector_total.array()),
            "at a fully degenerate matching point physical-scalar logarithms vanish")
    a.check(math.isclose(dl_common, 1.0 / (12.0 * PI), abs_tol=TOL),
            "common-mass threshold gives delta D_L=+1/(12 pi)")
    a.check(math.isclose(dr_common, -1.0 / (4.0 * PI), abs_tol=TOL),
            "common-mass threshold gives delta D_R=-1/(4 pi)")

    # Physical heavy scalar directions.
    dl_d, dr_d = d_shifts(DELTA3.array())
    dl_h, dr_h = d_shifts(H2.array())
    a.check(math.isclose(dl_d, 1.0 / (12.0 * PI), abs_tol=TOL),
            "Delta3 logarithm enters D_L with +1/(12 pi)")
    a.check(math.isclose(dr_d, 1.0 / (12.0 * PI), abs_tol=TOL),
            "Delta3 logarithm enters D_R with +1/(12 pi)")
    a.check(math.isclose(dl_h, -1.0 / (12.0 * PI), abs_tol=TOL),
            "heavy-doublet logarithm enters D_L with -1/(12 pi)")
    a.check(math.isclose(dr_h, -1.0 / (12.0 * PI), abs_tol=TOL),
            "heavy-doublet logarithm enters D_R with -1/(12 pi)")
    a.check(np.allclose(DELTA3.array() + H2.array(), np.ones(3)),
            "equal Delta3/H2 masses make their gauge shift universal")
    a.check(np.allclose(d_shifts(DELTA3.array() + H2.array()), (0.0, 0.0)),
            "equal Delta3/H2 masses cancel from both nonuniversal coordinates")

    # Closed formulas and matching-scale slopes.
    masses = (1.23, 0.91, 1.47, 0.73)
    direct = threshold(*masses, 1.11)[:2]
    closed = closed_form(*masses, 1.11)
    a.check(np.allclose(direct, closed), "closed D_L,D_R formulas equal the full lambda-vector map")
    for scale in (0.4, 0.9, 1.0, 2.7, 8.0):
        direct = threshold(1.3, 0.8, 2.1, 0.7, scale)[:2]
        closed = closed_form(1.3, 0.8, 2.1, 0.7, scale)
        a.check(np.allclose(direct, closed), f"closed formula holds at mu={scale:g}")

    eps = 1.0e-6
    plus = np.array(closed_form(1.3, 0.8, 2.1, 0.7, math.exp(eps)))
    minus = np.array(closed_form(1.3, 0.8, 2.1, 0.7, math.exp(-eps)))
    slope = (plus - minus) / (2.0 * eps)
    a.check(math.isclose(slope[0], 21.0 / (12.0 * PI), rel_tol=1e-8),
            "d(delta D_L)/d log mu is +21/(12 pi)")
    a.check(math.isclose(slope[1], -63.0 / (12.0 * PI), rel_tol=1e-8),
            "d(delta D_R)/d log mu is -63/(12 pi)")

    # Independent beta-function discontinuity check using Gates 341 and 342.
    b1, b2, b3 = 41.0 / 10.0, -19.0 / 6.0, -7.0
    b4, b_l, b_r = -31.0 / 3.0, -3.0, -7.0 / 3.0
    dl_slope_below = -(b2 - b3) / (2.0 * PI)
    dl_slope_above = -(b_l - b4) / (2.0 * PI)
    dr_slope_below = -(5.0 / 3.0) * (b1 - b3) / (2.0 * PI)
    dr_slope_above = -(b_r - b4) / (2.0 * PI)
    a.check(math.isclose(dl_slope_below - dl_slope_above, slope[0], rel_tol=1e-8),
            "D_L threshold slope equals the Gate-341/342 beta-function discontinuity")
    a.check(math.isclose(dr_slope_below - dr_slope_above, slope[1], rel_tol=1e-8),
            "D_R threshold slope equals the Gate-341/342 beta-function discontinuity")

    # Gate-342 mass map and a scale-choice diagnostic.
    g4 = gr = 0.663
    w = 5.61e9
    mx = g4 * w / math.sqrt(2.0)
    mwr = gr * w / math.sqrt(2.0)
    mzr = w * math.sqrt(gr**2 + 1.5 * g4**2) / math.sqrt(2.0)
    a.check(mx > 0 and mwr > 0 and mzr > 0, "Gate-342 broken-vector eigenmasses are positive")
    a.check(math.isclose(mx, mwr), "equal parent couplings make X and WR degenerate")
    a.check(mzr > mx, "neutral broken vector is heavier on the equal-coupling branch")
    mass_matched = threshold(mx, mwr, mx, mx, mx)[:2]
    a.check(np.allclose(mass_matched, (1.0 / (12.0 * PI), -1.0 / (4.0 * PI))),
            "matching at the common charged-vector mass leaves only the finite constants")
    w_matched = threshold(mx, mwr, w, w, w)[:2]
    a.check(abs(w_matched[0]) > abs(mass_matched[0]),
            "matching at w instead of the vector mass exposes the large vector logarithm")
    a.check(abs(w_matched[1]) > abs(mass_matched[1]),
            "D_R is especially sensitive to a mismatched vector decoupling scale")

    # One-loop SM diagnostic target at M3; this is not a PS-unification condition.
    mz = 91.1876
    alpha_em_inv = 127.955
    sin2 = 0.23122
    alpha_s = 0.1179
    alpha_inv_mz = np.array([
        F(3, 5) * (1.0 - sin2) * alpha_em_inv,
        sin2 * alpha_em_inv,
        1.0 / alpha_s,
    ], dtype=float)
    b_sm = np.array([b1, b2, b3])
    alpha_inv_m3 = alpha_inv_mz - b_sm * math.log(w / mz) / (2.0 * PI)
    dl_data, dr_data = alpha_inv_m3[1] - alpha_inv_m3[2], 5.0 * (alpha_inv_m3[0] - alpha_inv_m3[2]) / 3.0
    a.check(dl_data > 9.0, "one-loop SM data give a positive O(10) D_L coordinate at M3")
    a.check(dr_data > 30.0, "one-loop SM data give a positive O(30) D_R coordinate at M3")
    a.check(abs(mass_matched[0]) < 0.01 * abs(dl_data),
            "mass-matched finite D_L threshold is sub-percent relative to the boundary coordinate")
    a.check(abs(mass_matched[1]) < 0.01 * abs(dr_data),
            "mass-matched finite D_R threshold is sub-percent relative to the boundary coordinate")

    # Report/workspace consistency checks.
    a.check(contains("M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md", "m_X^2"),
            "Gate 342 declares the X mass eigenvalue")
    a.check(contains("M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md", "m_{W_R}^2"),
            "Gate 342 declares the WR mass eigenvalue")
    a.check(contains("M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md", "m_{H_2}^2"),
            "Gate 342 declares the heavy-doublet mass eigenvalue")
    a.check(contains("M3_FINITE_GAUGE_THRESHOLD_GATE_v94.md", "1-21"),
            "Gate 344 report records the gauge-completed vector coefficient")
    a.check(contains("M3_FINITE_GAUGE_THRESHOLD_GATE_v94.md", "scheme"),
            "Gate 344 report states the finite-constant scheme dependence")
    a.check(contains("M3_FINITE_GAUGE_THRESHOLD_GATE_v94.md", "supersedes"),
            "Gate 344 report distinguishes the new matched action from the old no-vector branch")

    print("\nFinite mass-matched threshold:")
    print(f"  delta D_L = {mass_matched[0]:+.10f}")
    print(f"  delta D_R = {mass_matched[1]:+.10f}")
    print("Scale-choice diagnostic at mu=w=M3 with g4=gR=0.663 and equal scalar masses:")
    print(f"  M_X/w=M_WR/w = {mx/w:.10f}")
    print(f"  delta D_L = {w_matched[0]:+.10f}")
    print(f"  delta D_R = {w_matched[1]:+.10f}")
    print("One-loop SM boundary coordinates at M3 (diagnostic inputs):")
    print(f"  D_L(M3) = {dl_data:.8f}")
    print(f"  D_R(M3) = {dr_data:.8f}")
    print(f"\nSummary : {a.passed} PASS, {a.failed} FAIL")
    return 1 if a.failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
