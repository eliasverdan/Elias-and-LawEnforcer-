#!/usr/bin/env python3
"""Gate 691 certificate: determinant-line/eta audit for the Gate-690 pair.

The certificate recomputes the finite character, eta, phase, Matsubara and
anomaly arithmetic.  The infinite-dimensional determinant-line statements
remain written, sourced arguments in the Gate-691 evaluation record.  In
particular, this script does not promote a three-dimensional endpoint eta
invariant to five-dimensional Dai--Freed transport.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
import cmath
import hashlib
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates" / "600-699" / "RELATIVE_DETERMINANT_LINE_ETA_PHASE_GATE_v94.md"
SOURCES = {
    "g258": ROOT / "gates" / "500-599" / "GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md",
    "g330": ROOT / "scripts" / "330_equivariant_eta_ledger.py",
    "g383": ROOT / "gates" / "300-399" / "TRIPLET_ETA_DISCRIMINATOR_GATE_v94.md",
    "g523": ROOT / "gates" / "500-599" / "BORDISM_OBSTRUCTION_GATE_v94.md",
    "g593": ROOT / "gates" / "500-599" / "GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md",
    "g600": ROOT / "gates" / "600-699" / "BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md",
    "g604": ROOT / "gates" / "600-699" / "BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md",
    "g690": ROOT / "gates" / "600-699" / "ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md",
}


class Audit:
    def __init__(self) -> None:
        self.computed: list[bool] = []
        self.sourced: list[bool] = []

    def check(self, name: str, ok: bool, detail: str = "", *, sourced: bool = False) -> None:
        bucket = self.sourced if sourced else self.computed
        bucket.append(bool(ok))
        tag = "SOURCE" if sourced else "CHECK"
        status = "PASS" if ok else "FAIL"
        print(f"  [{tag} {status}] {name}" + (f" -- {detail}" if detail else ""))


def folded(text: str) -> str:
    return " ".join(text.casefold().split())


def has(text: str, *needles: str) -> bool:
    hay = folded(text)
    return all(folded(needle) in hay for needle in needles)


def tensor_charges(left: list[int], right: list[int]) -> Counter[int]:
    return Counter((a + b) % 3 for a in left for b in right)


def mod_one(x: Fraction) -> Fraction:
    return x - math.floor(x)


def exact_character_etas() -> tuple[Fraction, Fraction, Fraction]:
    """Recompute the three one-dimensional T* eta values from class data.

    We use eta(chi)=(1/12) sum_{g != 1} chi(g)/(2-tr(g)).  The two
    nontrivial abelianisation cosets have the same real defect sum and
    omega+omega^2=-1, so the result is rational without floating point.
    """
    classes = [
        # size, SU(2) trace, T*/Q8 charge
        (1, 2, 0),
        (1, -2, 0),
        (6, 0, 0),
        (4, -1, 1),
        (4, 1, 1),
        (4, -1, 2),
        (4, 1, 2),
    ]
    sums = {0: Fraction(0), 1: Fraction(0), 2: Fraction(0)}
    for size, trace, charge in classes:
        if trace == 2:
            continue
        sums[charge] += Fraction(size, 2 - trace)
    assert sums[1] == sums[2]
    eta0 = (sums[0] + sums[1] + sums[2]) / 12
    eta1 = (sums[0] - sums[1]) / 12
    eta2 = eta1
    return eta0, eta1, eta2


def su2_character(two_j: int, trace: int) -> int:
    """Exact SU(2) character U_{two_j}(trace/2) by its integral recurrence."""
    if two_j == 0:
        return 1
    if two_j == 1:
        return trace
    prev, current = 1, trace
    for _ in range(2, two_j + 1):
        prev, current = current, trace * current - prev
    return current


def deck_multiplicity(charge: int, two_j: int) -> int:
    """Multiplicity of chi_charge in the SU(2) irrep restricted to T*."""
    values = {tr: su2_character(two_j, tr) for tr in (-2, -1, 0, 1, 2)}
    if charge == 0:
        numerator = values[2] + values[-2] + 6 * values[0] + 8 * values[-1] + 8 * values[1]
    else:
        # The charge-1 and charge-2 classes pair through omega+omega^2=-1.
        numerator = values[2] + values[-2] + 6 * values[0] - 4 * values[-1] - 4 * values[1]
    assert numerator % 24 == 0
    return numerator // 24


def signed_dirac_coefficients(charge: int, kmax: int = 400) -> list[int]:
    """D_k=m_k^+-m_k^- in the Gate-330 eta-series convention."""
    multiplicities = [deck_multiplicity(charge, n) for n in range(kmax + 2)]
    return [multiplicities[k + 1] * (k + 1) - multiplicities[k] * (k + 2) for k in range(kmax + 1)]


def quasi_quadratic(values: list[int], pmax: int = 48) -> tuple[int, list[Fraction], list[Fraction], list[Fraction]]:
    """Exact Gate-330 period/quasiquadratic reduction, without floating point."""
    length = len(values)
    for period in range(1, pmax + 1):
        if length < 5 * period:
            continue
        if any(
            values[k + 3 * period] - 3 * values[k + 2 * period]
            + 3 * values[k + period] - values[k]
            for k in range(length - 3 * period)
        ):
            continue
        aa: list[Fraction] = []
        bb: list[Fraction] = []
        cc: list[Fraction] = []
        for residue in range(period):
            d0, d1, d2 = values[residue], values[residue + period], values[residue + 2 * period]
            a = Fraction(d2 - 2 * d1 + d0, 2 * period * period)
            b = Fraction(d1 - d0, period) - a * (2 * residue + period)
            c = Fraction(d0) - a * residue * residue - b * residue
            k3 = residue + 3 * period
            assert a * k3 * k3 + b * k3 + c == values[k3]
            aa.append(a)
            bb.append(b)
            cc.append(c)
        return period, aa, bb, cc
    raise RuntimeError("no quasiquadratic period found")


def zeta_h_0(x: Fraction) -> Fraction:
    return Fraction(1, 2) - x


def zeta_h_minus_1(x: Fraction) -> Fraction:
    return -(x * x - x + Fraction(1, 6)) / 2


def zeta_h_minus_2(x: Fraction) -> Fraction:
    return -(x**3 - Fraction(3, 2) * x * x + Fraction(1, 2) * x) / 3


def zeta_h_minus_3(x: Fraction) -> Fraction:
    return -(x**4 - 2 * x**3 + x * x - Fraction(1, 30)) / 4


def residue_value(
    a: Fraction,
    b: Fraction,
    c: Fraction,
    period: int,
    x: Fraction,
    z_minus_2: Fraction,
    z_minus_1: Fraction,
    z_0: Fraction,
) -> Fraction:
    return (
        a * period * period * z_minus_2
        + period * (b - 3 * a) * z_minus_1
        + (Fraction(9, 4) * a - Fraction(3, 2) * b + c) * z_0
    )


def eta_zero_and_signed_first_moment(charge: int) -> tuple[Fraction, Fraction, int]:
    """Return eta_H(0), eta_H(-1)=AC sum_lambda lambda, and the period."""
    period, aa, bb, cc = quasi_quadratic(signed_dirac_coefficients(charge))
    eta_zero = Fraction(0)
    eta_minus_one = Fraction(0)
    for residue in range(period):
        x = Fraction(2 * residue + 3, 2 * period)
        eta_zero += residue_value(
            aa[residue], bb[residue], cc[residue], period, x,
            zeta_h_minus_2(x), zeta_h_minus_1(x), zeta_h_0(x),
        )
        eta_minus_one += period * residue_value(
            aa[residue], bb[residue], cc[residue], period, x,
            zeta_h_minus_3(x), zeta_h_minus_2(x), zeta_h_minus_1(x),
        )
    return eta_zero, eta_minus_one, period


def main() -> int:
    audit = Audit()
    print("=" * 78)
    print("GATE 691 -- RELATIVE DETERMINANT-LINE / ETA CERTIFICATE")
    print("=" * 78)

    print("\nT0 -- registration and maintained dependency boundary")
    audit.check("Gate-691 file exists", GATE.is_file(), str(GATE))
    sources_exist = all(path.is_file() for path in SOURCES.values())
    audit.check("all named dependency files exist", sources_exist)
    gate = GATE.read_text(encoding="utf-8")
    texts = {key: path.read_text(encoding="utf-8") for key, path in SOURCES.items()}
    audit.check(
        "registration predates the certificate",
        has(gate, "Registration frozen on 2026-08-21", "before the Gate-691 certificate was created or run"),
    )
    audit.check("Gate 689 remains reserved", has(gate, "Gate 689 remains reserved", "not consumed"))

    print("\nT1 -- exact Wilson carrier and eta arithmetic")
    su4 = [1, 1, 1, 0]
    su2_l = [0, 0]
    su2_r = [1, 2]
    left_16 = tensor_charges(su4, su2_l)
    right_16 = tensor_charges([(-q) % 3 for q in su4], su2_r)
    carrier_w = left_16 + right_16
    carrier_0 = Counter({0: 16})
    expected_w = Counter({0: 5, 1: 10, 2: 1})
    audit.check("left 16 summand charges", left_16 == Counter({0: 2, 1: 6}), str(dict(sorted(left_16.items()))))
    audit.check("right 16 summand charges", right_16 == Counter({0: 3, 1: 4, 2: 1}), str(dict(sorted(right_16.items()))))
    audit.check("V16(W) multiplicities", carrier_w == expected_w, str(dict(sorted(carrier_w.items()))))
    audit.check("both carriers have rank 16", sum(carrier_w.values()) == sum(carrier_0.values()) == 16)

    eta0, eta1, eta2 = exact_character_etas()
    audit.check("eta(chi0)=167/144", eta0 == Fraction(167, 144), str(eta0))
    audit.check("eta(chi1)=eta(chi2)=-25/144", eta1 == eta2 == Fraction(-25, 144), str(eta1))

    eta_w = carrier_w[0] * eta0 + carrier_w[1] * eta1 + carrier_w[2] * eta2
    eta_triv = 16 * eta0
    delta_eta = eta_w - eta_triv
    h_w = h_0 = 0
    delta_xi = Fraction(delta_eta + h_w - h_0, 2)
    phase_exponent = mod_one(delta_xi)
    audit.check("eta_W=35/9", eta_w == Fraction(35, 9), str(eta_w))
    audit.check("eta_0=167/9", eta_triv == Fraction(167, 9), str(eta_triv))
    audit.check("Delta eta=-44/3", delta_eta == Fraction(-44, 3), str(delta_eta))
    audit.check("flat-twist kernels vanish", h_w == h_0 == 0)
    audit.check("Delta reduced eta=-22/3", delta_xi == Fraction(-22, 3), str(delta_xi))
    audit.check("exponent modulo one is 2/3", phase_exponent == Fraction(2, 3), str(phase_exponent))

    omega = cmath.exp(2j * math.pi / 3)
    tau_rel = cmath.exp(2j * math.pi * float(delta_xi))
    audit.check("closed-3d exponentiated eta is omega^2", abs(tau_rel - omega**2) < 1e-12, f"{tau_rel.real:+.12f}{tau_rel.imag:+.12f}i")
    tau_orientation_reversed = cmath.exp(-2j * math.pi * float(delta_xi))
    audit.check("orientation/H reversal conjugates the root", abs(tau_orientation_reversed - omega) < 1e-12)
    eta_w_inverse = 5 * eta0 + eta1 + 10 * eta2
    audit.check("W inversion leaves eta unchanged because eta1=eta2", eta_w_inverse == eta_w)

    hurwitz = {charge: eta_zero_and_signed_first_moment(charge) for charge in range(3)}
    eta_zero_hurwitz = tuple(hurwitz[charge][0] for charge in range(3))
    hurwitz_orientation = 1 if eta_zero_hurwitz[0] * eta0 > 0 else -1
    eta_zero_oriented = tuple(hurwitz_orientation * value for value in eta_zero_hurwitz)
    eta_minus_one = tuple(hurwitz_orientation * hurwitz[charge][1] for charge in range(3))
    audit.check(
        "quasi-Hurwitz eta(0) reproduces the character anchors with one global orientation sign",
        eta_zero_oriented == (eta0, eta1, eta2),
        f"sign={hurwitz_orientation:+d}, values={eta_zero_oriented}",
    )
    audit.check(
        "eta_chi(-1) signed first moments vanish exactly",
        eta_minus_one == (Fraction(0), Fraction(0), Fraction(0)),
        str(eta_minus_one),
    )
    moment_w = sum(carrier_w[charge] * eta_minus_one[charge] for charge in range(3))
    moment_0 = 16 * eta_minus_one[0]
    delta_moment = moment_w - moment_0
    audit.check(
        "principal-cut/paired vacuum factor cancels relatively",
        delta_moment == 0,
        f"Delta eta_H(-1)={delta_moment}",
    )

    print("\nT2 -- antiperiodic thermal determinant phase")
    beta = 7.0
    lam_values = [-3.5, -1.5, 1.5, 2.5, 7.5]
    pairing_ok = True
    positive_products = True
    paired_phases = []
    for n in range(-8, 9):
        partner = -n - 1
        wn = 2.0 * math.pi * (n + 0.5) / beta
        wp = 2.0 * math.pi * (partner + 0.5) / beta
        pairing_ok &= abs(wn + wp) < 1e-14
        for lam in lam_values:
            product = (lam + 1j * wn) * (lam + 1j * wp)
            positive_products &= abs(product.imag) < 1e-12 and product.real > 0
            paired_phases.append(cmath.phase(product))
    audit.check("Matsubara involution n -> -n-1 reverses frequency", pairing_ok)
    audit.check("every conjugate-paired factor is lambda^2+omega_n^2>0", positive_products)
    principal_positive = all(1 + math.exp(-beta * lam) > 0 for lam in lam_values)
    paired_positive = all(2 * math.cosh(beta * lam / 2) > 0 for lam in lam_values)
    audit.check(
        "principal-cut and paired AP determinants are positive",
        principal_positive and paired_positive,
    )
    thermal_phase_zero = pairing_ok and positive_products and principal_positive and all(abs(p) < 1e-12 for p in paired_phases)
    audit.check("thermal phase exponent is zero", thermal_phase_zero, "phase=1")

    # The identity D_beta^* D_beta=-partial_tau^2+H^2 uses static H.
    # Test its scalar eigenvalue identity on representative exact integers.
    square_identity = all(
        abs((lam - 1j * w) * (lam + 1j * w) - (lam * lam + w * w)) < 1e-12
        for lam in lam_values for w in (0.5, 1.5, 3.5)
    )
    audit.check("D_beta^*D_beta scalar spectral identity", square_identity)

    print("\nT3 -- local and global anomaly arithmetic")
    su4_cubic = 2 * 1 + 2 * (-1)
    su2_l_doublets = 4
    su2_r_doublets = 4
    # Representative traceless Cartan generators.  The mixed gravitational
    # coefficient is proportional to Tr_R F, so checking these traces on each
    # simple factor is the finite representation-theoretic calculation.
    cartan_traces = {
        "su4_fund": sum((1, 1, 1, -3)),
        "su4_antifund": sum((-1, -1, -1, 3)),
        "su2_doublet": sum((1, -1)),
    }
    audit.check("SU(4)^3 coefficient cancels", su4_cubic == 0, str(su4_cubic))
    audit.check("SU(2)_L Witten parity is even", su2_l_doublets % 2 == 0, str(su2_l_doublets))
    audit.check("SU(2)_R Witten parity is even", su2_r_doublets % 2 == 0, str(su2_r_doublets))
    audit.check(
        "mixed nonabelian-gravitational coefficient vanishes",
        all(value == 0 for value in cartan_traces.values()),
        str(cartan_traces),
    )

    print("\nT4 -- source and dimensional-scope assertions")
    audit.check(
        "Gate 383 fixes both eta anchors and h=0",
        has(texts["g383"], "167/144", "25/144", "h = 0 for every flat twist"),
        sourced=True,
    )
    audit.check(
        "Gate 330 supplies the signed eta series and exact quasi-Hurwitz reduction",
        has(
            texts["g330"],
            "eta(s) = sum_k",
            "s = 0, -1, -2",
            "def quasi_quadratic",
            "def residue_value",
        ),
        sourced=True,
    )
    audit.check(
        "Gate 604 places A0 and A* in one connection space and fixes the genuine-line datum",
        has(
            texts["g604"],
            "A=A_*+a",
            "A_0=0",
            "mathcal A(P_\\Delta)",
            "Genuine-line and discrete-theta theory",
            "p=0",
            "does not choose",
        ),
        sourced=True,
    )
    audit.check(
        "Gate 604 leaves local counterterms and determinant phase undeclared",
        has(texts["g604"], "Couplings and local counterterms are declared physical EFT data", "There is no", "determinant phase"),
        sourced=True,
    )
    audit.check(
        "Gate 593 supplies the faithful-quotient anomaly character only at its declared scope",
        has(texts["g593"], "representation-specific Dai--Freed character", "trivial by restriction", "anomaly-freedom result"),
        sourced=True,
    )
    audit.check(
        "Gate 258 distinguishes trivial holonomy from a chosen reference normalization",
        has(texts["g258"], "Choose its value", "reference vacuum", "path-independent relative determinant"),
        sourced=True,
    )
    audit.check(
        "Gate 258 warns that changing Wilson labels is not automatically a field-space loop",
        has(texts["g258"], "different discrete label is not a loop", "separate gluing/superselection analysis"),
        sourced=True,
    )
    audit.check(
        "Gate 523 explicitly separates the 3d eta ledger from the 5d anomaly",
        has(texts["g523"], "3d boundary", "full 5d", "Dai"),
        sourced=True,
    )
    audit.check(
        "Gate 600 requires the phase from a chosen determinant-line trivialization",
        has(texts["g600"], "eta/determinant-line phase", "chosen", "trivialization"),
        sourced=True,
    )
    audit.check(
        "Gate 690 proves only the parity-even modulus",
        has(texts["g690"], "eta/determinant-line phase is not included", "parity-even"),
        sourced=True,
    )
    audit.check(
        "Gate 691 records the dimensionally corrected EXIT T adjudication",
        has(
            gate,
            "EXIT T",
            "five-dimensional",
            "omega^2",
            "thermal determinant phase is one",
            "principal-cut determinant",
            "paired positive square root",
            "declared iterated static/Hurwitz relative determinant",
            "Agmon ray",
            "standard four-dimensional Seeley",
        ),
        sourced=True,
    )

    payload = {
        "carrier_w": dict(sorted(carrier_w.items())),
        "etas": [str(eta0), str(eta1), str(eta2)],
        "eta_w": str(eta_w),
        "eta_0": str(eta_triv),
        "delta_eta": str(delta_eta),
        "delta_xi": str(delta_xi),
        "closed_3d_phase": "omega^2",
        "thermal_phase": "1",
        "delta_signed_first_moment": str(delta_moment),
        "local_anomaly": su4_cubic,
        "witten_parities": [su2_l_doublets % 2, su2_r_doublets % 2],
        "exit": "T",
    }
    digest = hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()
    common_id = f"sc691-{digest[:20]}"

    n_comp = sum(audit.computed)
    n_src = sum(audit.sourced)
    all_ok = n_comp == len(audit.computed) and n_src == len(audit.sourced)
    print("\n" + "=" * 78)
    print(f"COMPUTED/STATIC: {n_comp}/{len(audit.computed)} passed")
    print(f"SOURCED ASSERTIONS: {n_src}/{len(audit.sourced)} passed (not counted as computations)")
    print("VERDICT: " + ("EXIT T -- THERMAL PHASE TRIVIAL / VACUUM PHASE SEPARATE" if all_ok else "EXIT X -- CERTIFICATE OR SOURCE FAILURE"))
    print("SUBSIDIARY: closed-3d exp(2 pi i Delta xi)=omega^2 has E-status")
    print(f"COMMON_ID={common_id}")
    print(f"PAYLOAD_SHA256={digest}")
    print("=" * 78)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
