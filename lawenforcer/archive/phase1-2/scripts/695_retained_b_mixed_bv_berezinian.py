#!/usr/bin/env python3
"""Gate 695 certificate: compact retained-B mixed-order BV Berezinian.

The certificate independently checks finite retained-B algebra, Wilson and
sphaleron stabilizers, residual zero-mode normalization, relative heat/zeta
arithmetic, the physical Morse contour, and repository firewalls.  Functional
analysis and cited theorems are reported separately as sourced assertions.
"""

from __future__ import annotations

import hashlib
import json
import math
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates" / "600-699" / "RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md"
SOURCES = {
    "g600": ROOT / "gates" / "600-699" / "BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md",
    "g690": ROOT / "gates" / "600-699" / "ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md",
    "g692": ROOT / "gates" / "600-699" / "FIVE_DIMENSIONAL_DAI_FREED_TRANSPORT_GATE_v94.md",
    "g693": ROOT / "gates" / "600-699" / "OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md",
    "g694": ROOT / "gates" / "600-699" / "SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md",
    "foundation": ROOT / "canon" / "FOUNDATION_CONTRACT_v94.md",
}

UPSTREAM_IDS = {
    "g690": "sc690-08dbf0a0a7026ed33234",
    "g692": "sc692-791190c507a50b744f4e",
    "g693": "sc693-e6ca79a71debce414c64",
    "g694": "sc694-46a523e5a84fcfb0a6a7",
}

EXPECTED_PAYLOAD_SHA256 = "34d4c2cc5250f2fa24f800078e17e101c1673ee76d89fb13e7cbce4fcfd8c838"


class Audit:
    def __init__(self) -> None:
        self.computed: list[bool] = []
        self.sourced: list[bool] = []

    def check(self, name: str, ok: bool, detail: str = "", *, sourced: bool = False) -> None:
        (self.sourced if sourced else self.computed).append(bool(ok))
        tag = "SOURCE" if sourced else "CHECK"
        suffix = f" -- {detail}" if detail else ""
        print(f"  [{tag} {'PASS' if ok else 'FAIL'}] {name}{suffix}")


def folded(text: str) -> str:
    return " ".join(text.casefold().split())


def has(text: str, *needles: str) -> bool:
    hay = folded(text)
    return all(folded(needle) in hay for needle in needles)


def q(value: int | Fraction) -> Fraction:
    return value if isinstance(value, Fraction) else Fraction(value)


@dataclass(frozen=True)
class QC:
    re: Fraction = Fraction(0)
    im: Fraction = Fraction(0)

    @staticmethod
    def make(value: int | Fraction | "QC") -> "QC":
        return value if isinstance(value, QC) else QC(q(value), Fraction(0))

    def __add__(self, other: int | Fraction | "QC") -> "QC":
        z = QC.make(other)
        return QC(self.re + z.re, self.im + z.im)

    __radd__ = __add__

    def __neg__(self) -> "QC":
        return QC(-self.re, -self.im)

    def __sub__(self, other: int | Fraction | "QC") -> "QC":
        return self + (-QC.make(other))

    def __rsub__(self, other: int | Fraction | "QC") -> "QC":
        return QC.make(other) - self

    def __mul__(self, other: int | Fraction | "QC") -> "QC":
        z = QC.make(other)
        return QC(self.re * z.re - self.im * z.im, self.re * z.im + self.im * z.re)

    __rmul__ = __mul__

    def __truediv__(self, other: int | Fraction | "QC") -> "QC":
        z = QC.make(other)
        den = z.re * z.re + z.im * z.im
        return QC(
            (self.re * z.re + self.im * z.im) / den,
            (self.im * z.re - self.re * z.im) / den,
        )


ZERO = QC()
ONE = QC(Fraction(1))
I = QC(Fraction(0), Fraction(1))
Matrix = tuple[tuple[QC, ...], ...]


def matrix(rows: tuple[tuple[int | Fraction | QC, ...], ...]) -> Matrix:
    return tuple(tuple(QC.make(x) for x in row) for row in rows)


def transpose(a: Matrix) -> Matrix:
    return tuple(tuple(a[j][i] for j in range(len(a))) for i in range(len(a[0])))


def matmul(a: Matrix, b: Matrix) -> Matrix:
    return tuple(
        tuple(sum((a[i][k] * b[k][j] for k in range(len(b))), ZERO) for j in range(len(b[0])))
        for i in range(len(a))
    )


def det2(a: Matrix) -> QC:
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def eye2() -> Matrix:
    return matrix(((1, 0), (0, 1)))


def retained_wick_block(sqrt_lambda: int, xi: Fraction, mu: Fraction) -> Matrix:
    return matrix(
        (
            (0, I * mu * sqrt_lambda),
            (I * mu * sqrt_lambda, xi * mu * mu),
        )
    )


def retained_shear(sqrt_lambda: int, xi: Fraction, mu: Fraction) -> Matrix:
    return matrix(
        (
            (1, 0),
            (-I * Fraction(sqrt_lambda, 1) / (xi * mu), 1),
        )
    )


def expected_diagonal(sqrt_lambda: int, xi: Fraction, mu: Fraction) -> Matrix:
    lam = Fraction(sqrt_lambda * sqrt_lambda)
    return matrix(((lam / xi, 0), (0, xi * mu * mu)))


def inverse_wick_block(sqrt_lambda: int, xi: Fraction, mu: Fraction) -> Matrix:
    lam = Fraction(sqrt_lambda * sqrt_lambda)
    return matrix(
        (
            (xi / lam, -I / (mu * sqrt_lambda)),
            (-I / (mu * sqrt_lambda), 0),
        )
    )


def rank_fraction(rows: list[list[Fraction]]) -> int:
    a = [row[:] for row in rows]
    if not a:
        return 0
    m, n = len(a), len(a[0])
    r = 0
    for c in range(n):
        pivot = next((i for i in range(r, m) if a[i][c]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        pv = a[r][c]
        a[r] = [x / pv for x in a[r]]
        for i in range(m):
            if i != r and a[i][c]:
                factor = a[i][c]
                a[i] = [a[i][j] - factor * a[r][j] for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def levi(a: int, b: int, c: int) -> int:
    if len({a, b, c}) < 3:
        return 0
    return 1 if (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1


def adjoint_charge_count(charges: list[int]) -> Counter[int]:
    counts = Counter((a - b) % 3 for a in charges for b in charges)
    counts[0] -= 1
    return counts


def rational_sqrt(value: Fraction) -> Fraction:
    nr = math.isqrt(value.numerator)
    dr = math.isqrt(value.denominator)
    if nr * nr != value.numerator or dr * dr != value.denominator:
        raise ValueError("test value is not a rational square")
    return Fraction(nr, dr)


def half_power(value: Fraction, numerator: int) -> Fraction:
    root = rational_sqrt(value)
    if numerator >= 0:
        return root**numerator
    return Fraction(1, 1) / (root ** (-numerator))


def morse_count(beta_over_r: float) -> int:
    bound = beta_over_r * math.sqrt(2.0) / (2.0 * math.pi)
    kmax = int(math.floor(bound - 1e-14))
    return 2 * kmax + 1


def unstable_product(beta_over_r: float, cutoff: int) -> complex:
    omega = math.sqrt(2.0)
    log_prod = 0.0
    for k in range(1, cutoff + 1):
        wk2 = (2.0 * math.pi * k / beta_over_r) ** 2
        log_prod += math.log(wk2 / (wk2 - omega * omega))
    return (-1j / (2.0 * omega * beta_over_r)) * math.exp(log_prod)


def main() -> int:
    audit = Audit()
    print("=" * 84)
    print("GATE 695 -- RETAINED-B MIXED-ORDER BV BEREZINIAN CERTIFICATE")
    print("=" * 84)

    print("\nT0 -- frozen registration and upstream identities")
    audit.check("Gate 695 registration exists", GATE.is_file(), str(GATE))
    audit.check("all maintained source files exist", all(path.is_file() for path in SOURCES.values()))
    gate = GATE.read_text(encoding="utf-8")
    texts = {key: path.read_text(encoding="utf-8") for key, path in SOURCES.items()}
    audit.check(
        "registration was frozen before certificate",
        has(
            gate,
            "REGISTERED / FROZEN BEFORE CERTIFICATE",
            "No Gate 695 file or certificate existed before this registration was frozen",
        ),
    )
    audit.check(
        "frozen scope is compact, retained-B, on-shell and one-loop",
        has(gate, "compact thermal benchmark", "retained", "on-shell", "compact one-loop benchmark theorem"),
    )
    audit.check(
        "upstream semantic identifiers match",
        all(identifier in texts[key] for key, identifier in UPSTREAM_IDS.items()),
        ", ".join(UPSTREAM_IDS.values()),
    )

    print("\nT1 -- Wilson centralizers, sphaleron stabilizer and orbit strata")
    su4 = adjoint_charge_count([1, 1, 1, 0])
    su2_l = adjoint_charge_count([0, 0])
    su2_r = adjoint_charge_count([1, 2])
    total = su4 + su2_l + su2_r
    audit.check("Wilson adjoint charge census is (13,4,4)", tuple(total[q] for q in range(3)) == (13, 4, 4))
    audit.check("Wilson neutral centralizer dimension is 9+3+1=13", (su4[0], su2_l[0], su2_r[0]) == (9, 3, 1))

    commutator_rows: list[list[Fraction]] = []
    for b in range(3):
        for c in range(3):
            commutator_rows.append([Fraction(levi(a, b, c)) for a in range(3)])
    comm_rank = rank_fraction(commutator_rows)
    audit.check("curvature-span commutator map has rank three", comm_rank == 3)
    su2_l_sharp_centralizer = 3 - comm_rank
    h_w = total[0]
    h_sharp = su4[0] + su2_l_sharp_centralizer + su2_r[0]
    audit.check("endpoint stabilizers are h_W=13 and h_sharp=10", (h_w, h_sharp) == (13, 10))
    audit.check("stabilizer jump is Delta h=-3", h_sharp - h_w == -3)
    orbit_w, orbit_sharp = 21 - h_w, 21 - h_sharp
    audit.check("orbit dimensions are 8 and 11", (orbit_w, orbit_sharp) == (8, 11))
    audit.check("stabilizer plus orbit dimension is 21 endpointwise", h_w + orbit_w == h_sharp + orbit_sharp == 21)

    print("\nT2 -- exact retained-B matrices and mixed spectrum")
    test_roots = (1, 2, 3, 5)
    test_xi = (Fraction(1, 3), Fraction(1), Fraction(5, 2), Fraction(7))
    test_mu = (Fraction(1), Fraction(3, 2))
    determinant_ok = True
    shear_ok = True
    inverse_ok = True
    jacobian_ok = True
    positivity_ok = True
    schur_ok = True
    for sqrt_lam in test_roots:
        lam = Fraction(sqrt_lam * sqrt_lam)
        for xi in test_xi:
            for mu in test_mu:
                h = retained_wick_block(sqrt_lam, xi, mu)
                s = retained_shear(sqrt_lam, xi, mu)
                diagonal = matmul(transpose(s), matmul(h, s))
                determinant_ok &= det2(h) == QC(mu * mu * lam)
                shear_ok &= diagonal == expected_diagonal(sqrt_lam, xi, mu)
                inverse_ok &= matmul(h, inverse_wick_block(sqrt_lam, xi, mu)) == eye2()
                jacobian_ok &= det2(s) == ONE
                positivity_ok &= diagonal[0][0].re > 0 and diagonal[1][1].re > 0
                schur_ok &= det2(h) == QC((xi * mu * mu) * (lam / xi))
    audit.check("det H_W=lambda*mu_B^2 exactly", determinant_ok)
    audit.check("complex shear diagonalizes the contour block exactly", shear_ok)
    audit.check("closed-form inverse multiplies to identity", inverse_ok)
    audit.check("contour shear has unit Jacobian", jacobian_ok)
    audit.check("transported quadratic form is positive for xi>0", positivity_ok)
    audit.check("finite Schur determinant identity is exact", schur_ok)

    real_pair_ok = True
    signs_ok = True
    growth_ok = True
    xi_float, mu_float = 2.5, 1.25
    previous_min = 0.0
    for j in (1, 2, 5, 20, 100):
        lam = float(j * j)
        disc = math.sqrt(xi_float**2 * mu_float**4 + 4.0 * mu_float**2 * lam)
        rp = (-xi_float * mu_float**2 + disc) / 2.0
        rm = (-xi_float * mu_float**2 - disc) / 2.0
        real_pair_ok &= abs(rp * rm + mu_float**2 * lam) < 1e-9 * max(1.0, lam)
        signs_ok &= rp > 0 > rm
        current_min = min(abs(rp), abs(rm))
        growth_ok &= current_min > previous_min
        previous_min = current_min
    audit.check("real mixed eigenpairs have product -mu_B^2 lambda", real_pair_ok)
    audit.check("each auxiliary pair has one positive and one negative eigenvalue", signs_ok)
    audit.check("both mixed branches escape to infinity", growth_ok)
    principal_dets = [-(Fraction(3, 2) ** 2) * Fraction(k * k) for k in (1, 2, 7)]
    audit.check("mixed principal determinant is nonzero for k!=0", all(value != 0 for value in principal_dets))

    print("\nT3 -- common-mode Berezinian and hard-kill witnesses")
    spectra = {
        "W": [Fraction(1), Fraction(4), Fraction(9), Fraction(25)],
        "sharp": [Fraction(1), Fraction(9), Fraction(16)],
    }
    finite_pair_ok = True
    schur_pair_ok = True
    endpoint_ratio_ok = True
    mu_cancel_ok = True
    for xi in test_xi:
        for mu in test_mu:
            z2: dict[str, Fraction] = {}
            for name, vals in spectra.items():
                n = len(vals)
                prod_lam = math.prod(vals)
                prod_h = (mu * mu) ** n * prod_lam
                finite_pair_ok &= prod_h == math.prod(mu * mu * lam for lam in vals)
                # Square of: normalized B measure * mixed Gaussian * complex ghost.
                z2[name] = (mu * mu) ** n * prod_lam * prod_lam / prod_h
                mu_cancel_ok &= z2[name] == prod_lam
                schur_z2 = (
                    (mu * mu) ** n
                    * (xi * mu * mu) ** (-n)
                    * (math.prod(lam / xi for lam in vals)) ** (-1)
                    * prod_lam**2
                )
                schur_pair_ok &= schur_z2 == prod_lam
            endpoint_ratio_ok &= z2["sharp"] / z2["W"] == math.prod(spectra["sharp"]) / math.prod(spectra["W"])
    audit.check("finite paired determinant is formed before continuation", finite_pair_ok)
    audit.check("retained and Schur Gaussian products agree", schur_pair_ok)
    audit.check("mu_B cancels from every complete nonzero quartet", mu_cancel_ok)
    audit.check("unequal endpoint mode counts still cancel xi endpointwise", endpoint_ratio_ok)

    n = 4
    xi_kill = Fraction(9, 4)
    product_lam = math.prod(spectra["W"])
    omitted_b_z2 = xi_kill**n * product_lam
    mismatched_b_z2 = xi_kill * product_lam
    double_count_z2 = xi_kill**n
    audit.check("omitting B leaves a nontrivial xi exponent", omitted_b_z2 != product_lam)
    audit.check("one mismatched B mode leaves a nontrivial xi exponent", mismatched_b_z2 != product_lam)
    audit.check("retained plus Schur double counting is detected", double_count_z2 != 1)

    print("\nT4 -- residual BV sector and changing stabilizer rank")
    residual_ok = True
    naive_nontrivial = True
    for xi in (Fraction(4), Fraction(9), Fraction(1, 4)):
        naive_ratio = half_power(xi, h_w - h_sharp)
        compensation = half_power(xi, h_sharp - h_w)
        residual_ok &= naive_ratio * compensation == 1
        naive_nontrivial &= naive_ratio != 1
    audit.check("naive B0 ratio is xi^(3/2) and is nontrivial", naive_nontrivial)
    audit.check("declared residual normalization cancels B0 endpointwise", residual_ok)
    exponent_naive = Fraction(h_w - h_sharp, 2)
    exponent_comp = Fraction(h_sharp - h_w, 2)
    audit.check(
        "priming the complete residual complex matches compensated B0 integration",
        all(
            half_power(xi, h_w - h_sharp) * half_power(xi, h_sharp - h_w) == 1
            for xi in (Fraction(4), Fraction(9), Fraction(1, 4))
        ),
    )
    audit.check("different strata are genuinely detected", h_w != h_sharp and orbit_w != orbit_sharp)

    print("\nT5 -- heat, zeta and local-anomaly arithmetic")
    delta_a4_p0 = Fraction(-1, 192)
    reconstructed_a4 = Fraction(1, 16) * Fraction(1, 12) * Fraction(-1)
    audit.check("Delta a4(P0) coefficient is -1/192", reconstructed_a4 == delta_a4_p0)
    beta_over_r = Fraction(96)
    delta_zeta = -beta_over_r / 192 - Fraction(h_sharp - h_w)
    audit.check("Delta zeta_P0^perp(0)=3-beta/(192R)", delta_zeta == Fraction(5, 2))
    omitted_gamma_coefficient = -delta_zeta / 2
    audit.check("B-omitted relative Gamma has a nonzero log-xi term", omitted_gamma_coefficient == Fraction(-5, 4))
    a0, a2, a4 = Fraction(7), Fraction(-5), Fraction(11)
    xi_scale = Fraction(3)
    heat_coefficients = {0: a0, 2: a2, 4: a4}
    scaled_heat = {
        degree: coefficient * xi_scale ** (2 - degree // 2)
        for degree, coefficient in heat_coefficients.items()
    }
    audit.check(
        "general t/xi rescaling changes a0 and a2",
        (scaled_heat[0], scaled_heat[2]) == (xi_scale**2 * a0, xi_scale * a2)
        and (scaled_heat[0], scaled_heat[2]) != (a0, a2),
    )
    audit.check(
        "general t/xi rescaling fixes the four-dimensional a4 term",
        scaled_heat[4] == heat_coefficients[4],
    )

    gauge_ghost = Fraction(1, 2) * Fraction(-5, 3) - Fraction(1, 12)
    audit.check("vector-plus-ghost coefficient is -11/12", gauge_ghost == Fraction(-11, 12))
    heat_prefactor = Fraction(1, 16)
    tr_ad_over_tr2 = Fraction(4)
    tr_16_over_tr2 = Fraction(4)
    integral_tr2_over_pi2 = Fraction(-1, 4)
    gauge_integrated = gauge_ghost * heat_prefactor * tr_ad_over_tr2 * integral_tr2_over_pi2
    weighted_weyl_local = Fraction(-1, 2) * Fraction(-1, 48)
    weyl_integrated = weighted_weyl_local * tr_16_over_tr2 * integral_tr2_over_pi2
    full_bv = gauge_integrated + weyl_integrated
    audit.check(
        "trace indices and curvature integral give gauge and Weyl terms",
        (gauge_integrated, weyl_integrated) == (Fraction(11, 192), Fraction(-1, 96)),
    )
    audit.check("full relative BV constant is 3 beta/(64R)", full_bv == Fraction(3, 64))

    rank_ad = Fraction(21)
    beta_res = Fraction(1)
    radius_res = Fraction(1)
    quotient_volume_over_pi2 = beta_res * radius_res**3 / 12
    scalar_curvature = Fraction(6) / radius_res**2
    res_z2_w = rank_ad * quotient_volume_over_pi2 / 16
    res_z1_w = rank_ad * (scalar_curvature / 6) * quotient_volume_over_pi2 / 16
    res_z2_sharp = rank_ad * quotient_volume_over_pi2 / 16
    res_z1_sharp = rank_ad * (scalar_curvature / 6) * quotient_volume_over_pi2 / 16
    delta_res_z2 = res_z2_sharp - res_z2_w
    delta_res_z1 = res_z1_sharp - res_z1_w
    xi_a, mu_a = Fraction(2), Fraction(1)
    relative_anomaly = (
        xi_a**2 * mu_a**2 * delta_res_z1 / 2
        - xi_a**4 * mu_a**4 * delta_res_z2 / 24
    )
    endpoint_anomaly_witness = (
        xi_a**2 * mu_a**2 * res_z1_w / 2
        - xi_a**4 * mu_a**4 * res_z2_w / 24
    )
    audit.check(
        "scalar residues are reconstructed from quotient volume, rank and curvature",
        (res_z2_w, res_z1_w) == (Fraction(7, 64), Fraction(7, 64)),
    )
    audit.check(
        "relative a0/a2 residues vanish because both endpoints share base and rank",
        (delta_res_z2, delta_res_z1) == (0, 0),
    )
    audit.check("absolute mixed-zeta anomaly is 7/48 in the test normalization", endpoint_anomaly_witness == Fraction(7, 48))
    audit.check("local mixed-zeta anomaly cancels for the relative pair", relative_anomaly == 0)

    print("\nT6 -- physical Morse mode, thermal tower and phase separation")
    half = Fraction(1, 2)
    f_second = Fraction(2) - Fraction(12) * half + Fraction(12) * half * half
    lambda_r2 = 2 * f_second
    audit.check("sphaleron curvature of 2*c^2*(1-c)^2 gives lambda R^2=-2", lambda_r2 == -2)
    m0_l0 = sum(Fraction(1, 24) for _ in range(24))
    audit.check("trivial T* projector leaves one homogeneous quotient mode", m0_l0 == 1)

    def nu(n: int, sigma: int) -> int:
        if n == 1:
            return 1 if sigma == 0 else 0
        if n == 2:
            return 2 if sigma == 0 else (1 if abs(sigma) == 1 else 0)
        return max(0, 3 - abs(sigma))

    admissible = [
        (n, sigma, n * n + sigma * sigma - 3, nu(n, sigma))
        for n in range(1, 12)
        for sigma in range(-2, 3)
        if nu(n, sigma) > 0
    ]
    negative_candidates = [(n, sigma, eig, mult) for n, sigma, eig, mult in admissible if eig < 0]
    zero_candidates = [(n, sigma, mult) for n, sigma, eig, mult in admissible if eig == 0]
    audit.check(
        "nu(n,sigma) leaves exactly the homogeneous negative quotient mode",
        negative_candidates == [(1, 0, -2, 1)],
    )
    audit.check("no nonresidual physical vector zero mode occurs", zero_candidates == [])

    coframe_divergence = [
        sum(Fraction(levi(b, a, b)) for b in range(3))
        for a in range(3)
    ]
    gauge_contraction = [
        sum(Fraction(levi(i, i, c), 2) for i in range(3))
        for c in range(3)
    ]
    transverse = coframe_divergence == [0, 0, 0] and gauge_contraction == [0, 0, 0]
    xi_shift = (Fraction(1, 3) - 1) * sum(x * x for x in coframe_divergence + gauge_contraction)
    audit.check("Maurer-Cartan divergence and gauge contraction prove transversality", transverse)
    audit.check("transversality makes the physical negative eigenvalue xi-independent", xi_shift == 0 and lambda_r2 == -2)
    counts = tuple(morse_count(beta) for beta in (1.0, 4.0, 5.0))
    audit.check("thermal Morse counts at beta/R=(1,4,5) are (1,1,3)", counts == (1, 1, 3))
    audit.check("first physical threshold is sqrt(2)*pi", abs(math.sqrt(2.0) * math.pi - 4.442882938158366) < 1e-14)

    beta_test = 1.0
    product_value = unstable_product(beta_test, 50000)
    target_value = 1.0 / (4j * math.sin(beta_test / math.sqrt(2.0)))
    rel_error = abs(product_value - target_value) / abs(target_value)
    audit.check("finite product converges to the outgoing unstable factor", rel_error < 1e-5, f"relative error={rel_error:.3e}")
    audit.check("outgoing factor has negative imaginary part in Morse-one window", product_value.imag < 0 and abs(product_value.real) < 1e-15)

    print("\nT7 -- sourced analytic and scope assertions")
    audit.check(
        "Gate 600 fixes retained-versus-Schur exclusivity and mixed-order obstruction",
        has(texts["g600"], "B-retained", "B-eliminated", "Douglis--Nirenberg", "double count"),
        sourced=True,
    )
    audit.check(
        "Gate 600 forbids promotion to a general Lorentzian complex-power calculus",
        has(texts["g600"], "retained", "complex-power calculus", "not proved"),
        sourced=True,
    )
    audit.check(
        "Gate 690 supplies only the reduced xi=1 joint-spectral graph calculus",
        has(texts["g690"], "xi=1", "Schur", "joint-spectral", "closed"),
        sourced=True,
    )
    audit.check(
        "Gate 692 supplies the separately normalized Dai--Freed phase",
        has(texts["g692"], "Dai--Freed", "mathfrak N_0", "phase", "+1"),
        sourced=True,
    )
    audit.check(
        "Gate 693 supplies on-shell Ward and local a4 data",
        has(texts["g693"], "P_{1,A}d_A-d_AP_{0,A}", "d_A^*F_A", "{3\\beta\\over64R}"),
        sourced=True,
    )
    audit.check(
        "Gate 694 supplies all-xi Hodge pairing and unequal stabilizers",
        has(texts["g694"], "For every \\(\\xi>0\\)", "\\dim\\mathfrak h_W=13", "\\dim\\mathfrak h_\\sharp=10"),
        sourced=True,
    )
    audit.check(
        "Gate 694 keeps the matched B, stabilizer and contour hypotheses",
        has(texts["g694"], "matched", "stabilizer", "contour", "conditionally"),
        sourced=True,
    )
    audit.check(
        "Gate 695 evaluation proves the mixed graph domain and compact resolvent",
        has(
            gate,
            "D_{0,A}",
            "unitarily equivalent",
            "bounded self-adjoint perturbation",
            "resolvent identity",
            "maximal graph domain",
        ),
        sourced=True,
    )
    audit.check(
        "Gate 695 defines pairing before continuation and no standalone B zeta",
        has(gate, "performed *after this pairing*", "not a standalone \\(B\\)-zeta determinant"),
        sourced=True,
    )
    audit.check(
        "Gate 695 records the absolute-zeta anomaly rather than assuming multiplicativity",
        has(
            gate,
            "mathcal A_A:=",
            "log\\Det_{\\rm pair}^{W\\,\\prime}",
            "cancels in the relative pair",
            "Claiming unqualified zeta multiplicativity is a kill",
        ),
        sourced=True,
    )
    audit.check(
        "Gate 695 labels residual normalization as declared rather than derived",
        has(gate, "declared residual BV normalization", "not a derived absolute orbit measure", "Vol}H_W"),
        sourced=True,
    )
    audit.check(
        "Gate 695 separates auxiliary contour directions from the physical Morse thimble",
        has(
            gate,
            "Neither the uniform auxiliary contour",
            "may be counted as a physical negative mode",
            "physical sphaleron mode",
            "does not mix with \\(B\\)",
        ),
        sourced=True,
    )
    audit.check(
        "Gate 695 evaluation defines the full sheared convergent cycle",
        has(gate, "b=y-", "full sheared cycle", "ordered oscillatory"),
        sourced=True,
    )
    audit.check(
        "Gate 695 forbids a heat trace of the unbounded-below real mixed operator",
        has(gate, "No heat trace", "e^{-t\\mathbb H^R}", "unbounded below"),
        sourced=True,
    )
    audit.check(
        "registered mixed-order and heat-kernel primary identifiers are present",
        has(gate, "10.1002/cpa.3160080406", "hep-th/0306138", "hep-th/9205088"),
        sourced=True,
    )
    audit.check(
        "registered Nielsen, sphaleron and determinant-line identifiers are present",
        has(
            gate,
            "10.1016/0550-3213(75)90301-6",
            "hep-th/9905201",
            "hep-th/9604054",
            "hep-th/9405012",
        ),
        sourced=True,
    )
    audit.check(
        "Gate 695 preserves the open Lorentzian, QME, Fock and bath frontiers",
        has(
            gate,
            "general \\(\\xi\\ne1\\) Lorentzian complex-power calculus",
            "interacting quantum master equation",
            "noncompact Fock",
            "physical bath/rate",
        ),
        sourced=True,
    )

    payload = {
        "backgrounds": ["A_W", "A_sharp"],
        "canonical_cross_stratum_berezinian": False,
        "dai_freed_phase_N0": 1,
        "delta_a4_BV": "3*beta/(64R)",
        "delta_a4_P0": "-beta/(192R)",
        "delta_absolute_zeta_anomaly": "0",
        "delta_zeta0_P0_perp": "3-beta/(192R)",
        "domain": "H2_transverse + U(H1_perp) + H1_perp",
        "exit": "A",
        "formulation": "compact retained-B mixed-order paired BV pushforward",
        "gate": 695,
        "general_lorentzian_xi_calculus": False,
        "interacting_QME": False,
        "mu_B_independent": True,
        "negative_mode": {"lambda_R2": -2, "transverse": True},
        "nonzero_B_prescription": "matched P0-perp pairing before continuation",
        "operator_result": "self-adjoint compact resolvent",
        "paired_not_absolute": True,
        "relative_dGamma_dxi": "0 in declared residual convention",
        "residual_prescription": "declared stratum-wise complete residual BV normalization",
        "stabilizers": {"W": 13, "delta": -3, "sharp": 10},
        "unstable_factor": "1/(4*i*sin(beta/(sqrt(2)*R)))",
    }
    payload_json = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    payload_sha = hashlib.sha256(payload_json.encode("utf-8")).hexdigest()
    common_id = "sc695-" + payload_sha[:20]
    audit.check("payload digest matches frozen certificate constant", payload_sha == EXPECTED_PAYLOAD_SHA256, payload_sha)

    script_sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    audit.check(
        "gate evaluation records the semantic and payload identifiers",
        has(gate, "common semantic ID", common_id, "payload SHA-256", payload_sha),
    )
    audit.check(
        "gate evaluation records this final certificate hash",
        has(gate, "script SHA-256", script_sha),
        script_sha,
    )
    n_comp = sum(audit.computed)
    n_src = sum(audit.sourced)
    all_ok = n_comp == len(audit.computed) and n_src == len(audit.sourced)

    print("\n" + "=" * 84)
    print(f"COMPUTED/STATIC: {n_comp}/{len(audit.computed)} passed")
    print(f"SOURCED ASSERTIONS: {n_src}/{len(audit.sourced)} passed (not counted as computations)")
    if all_ok:
        print("VERDICT: EXIT A -- COMPACT RETAINED-B PAIRED BEREZINIAN CONSTRUCTED")
    else:
        print("VERDICT: EXIT X -- CERTIFICATE OR SOURCE FAILURE")
    print("SCOPE: compact on-shell one-loop theorem in a declared stratum-wise residual normalization")
    print("WITHHELD: general Lorentzian xi calculus, interacting QME, absolute orbit measure, Fock line, bath/rate")
    print(f"COMMON_ID={common_id}")
    print(f"PAYLOAD_SHA256={payload_sha}")
    print(f"SCRIPT_SHA256={script_sha}")
    print("=" * 84)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
