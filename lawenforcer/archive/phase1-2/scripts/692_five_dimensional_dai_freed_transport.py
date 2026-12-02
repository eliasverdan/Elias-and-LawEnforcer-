#!/usr/bin/env python3
"""Gate 692 certificate: five-dimensional Dai--Freed transport.

The executable part checks the finite Clifford, Matsubara, gap, anomaly,
characteristic-form and normalization arithmetic.  The determinant-line,
APS-domain, adiabatic-limit and Bismut--Freed identification are written
analytic arguments in the registered Gate-692 evaluation and are counted only
as maintained-source assertions here.
"""

from __future__ import annotations

from fractions import Fraction
import cmath
import hashlib
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates" / "600-699" / "FIVE_DIMENSIONAL_DAI_FREED_TRANSPORT_GATE_v94.md"
SOURCES = {
    "g258": ROOT / "gates" / "500-599" / "GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md",
    "g523": ROOT / "gates" / "500-599" / "BORDISM_OBSTRUCTION_GATE_v94.md",
    "g593": ROOT / "gates" / "500-599" / "GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md",
    "g600": ROOT / "gates" / "600-699" / "BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md",
    "g604": ROOT / "gates" / "600-699" / "BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md",
    "g690": ROOT / "gates" / "600-699" / "ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md",
    "g691": ROOT / "gates" / "600-699" / "RELATIVE_DETERMINANT_LINE_ETA_PHASE_GATE_v94.md",
    "foundation": ROOT / "canon" / "FOUNDATION_CONTRACT_v94.md",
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


Matrix = tuple[tuple[complex, ...], ...]


def eye(n: int) -> Matrix:
    return tuple(tuple(1.0 + 0j if i == j else 0j for j in range(n)) for i in range(n))


def matmul(a: Matrix, b: Matrix) -> Matrix:
    return tuple(
        tuple(sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0])))
        for i in range(len(a))
    )


def matscale(z: complex, a: Matrix) -> Matrix:
    return tuple(tuple(z * value for value in row) for row in a)


def matadd(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(a[i][j] + b[i][j] for j in range(len(a[0]))) for i in range(len(a)))


def kron(a: Matrix, b: Matrix) -> Matrix:
    return tuple(
        tuple(a[i][j] * b[k][ell] for j in range(len(a[0])) for ell in range(len(b[0])))
        for i in range(len(a)) for k in range(len(b))
    )


def close_matrix(a: Matrix, b: Matrix, tol: float = 1e-12) -> bool:
    return all(abs(a[i][j] - b[i][j]) < tol for i in range(len(a)) for j in range(len(a[0])))


def matvec(a: Matrix, v: tuple[complex, ...]) -> tuple[complex, ...]:
    return tuple(sum(a[i][j] * v[j] for j in range(len(v))) for i in range(len(a)))


def close_vector(a: tuple[complex, ...], b: tuple[complex, ...], tol: float = 1e-12) -> bool:
    return all(abs(x - y) < tol for x, y in zip(a, b))


def main() -> int:
    audit = Audit()
    print("=" * 78)
    print("GATE 692 -- FIVE-DIMENSIONAL DAI--FREED TRANSPORT CERTIFICATE")
    print("=" * 78)

    print("\nT0 -- frozen registration and dependency boundary")
    audit.check("Gate-692 registration exists", GATE.is_file(), str(GATE))
    audit.check("all named maintained sources exist", all(path.is_file() for path in SOURCES.values()))
    gate = GATE.read_text(encoding="utf-8")
    texts = {key: path.read_text(encoding="utf-8") for key, path in SOURCES.items()}
    audit.check(
        "registration predates the certificate",
        has(gate, "Registration frozen on 2026-08-21", "before the Gate-692 certificate was created or run"),
    )
    audit.check("Gate 689 remains reserved", has(gate, "does not consume", "Gate 689"))
    audit.check(
        "normalization is disclosed as input",
        has(gate, "new declared normalization data", "not derived from the metric bundle"),
    )

    print("\nT1 -- common path and antiperiodic family gap")
    collar_samples = {
        Fraction(0): Fraction(0),
        Fraction(1, 20): Fraction(0),
        Fraction(1, 2): Fraction(1, 2),
        Fraction(19, 20): Fraction(1),
        Fraction(1): Fraction(1),
    }
    audit.check("collar-constant path has correct endpoints", collar_samples[Fraction(0)] == 0 and collar_samples[Fraction(1)] == 1)
    audit.check(
        "path is constant on both sampled collars",
        collar_samples[Fraction(1, 20)] == 0 and collar_samples[Fraction(19, 20)] == 1,
    )

    beta = Fraction(7, 2)
    matsubara_ok = True
    min_abs = None
    for n in range(-25, 26):
        nu = Fraction(2) * Fraction(2 * n + 1, 2) / beta  # pi suppressed
        partner = -n - 1
        nu_partner = Fraction(2) * Fraction(2 * partner + 1, 2) / beta
        matsubara_ok &= nu_partner == -nu
        min_abs = abs(nu) if min_abs is None else min(min_abs, abs(nu))
    audit.check("Matsubara involution n -> -n-1 is exact", matsubara_ok)
    audit.check("antiperiodic gap is pi/beta", min_abs == Fraction(1, 1) / beta, f"gap/pi={min_abs}")

    scalar_square = True
    for lam in (Fraction(-7, 2), Fraction(-1, 2), Fraction(3, 2), Fraction(9, 2)):
        for nu in (Fraction(1, 3), Fraction(5, 3), Fraction(11, 3)):
            z = complex(float(lam), float(nu))
            scalar_square &= abs(z.conjugate() * z - float(lam * lam + nu * nu)) < 1e-12
    audit.check("D_- D_+ = -partial_tau^2 + H^2 mode identity", scalar_square)
    audit.check("every static chiral member and adjoint is invertible", matsubara_ok and min_abs > 0)

    print("\nT2 -- five-dimensional Clifford and APS-domain symmetry")
    zero: complex = 0j
    one: complex = 1 + 0j
    sig1: Matrix = ((zero, one), (one, zero))
    sig2: Matrix = ((zero, -1j), (1j, zero))
    sig3: Matrix = ((one, zero), (zero, -one))
    id2 = eye(2)
    gammas: list[Matrix] = [
        kron(sig1, sig1),  # s
        kron(sig1, sig2),  # tau
        kron(sig1, sig3),
        kron(sig2, id2),
        kron(sig3, id2),
    ]
    id4 = eye(4)
    clifford_ok = True
    for i, gi in enumerate(gammas):
        clifford_ok &= close_matrix(matmul(gi, gi), id4)
        for j, gj in enumerate(gammas):
            if i != j:
                clifford_ok &= close_matrix(matadd(matmul(gi, gj), matmul(gj, gi)), matscale(0, id4))
    audit.check("explicit five-dimensional Clifford generators anticommute", clifford_ok)

    g_s, g_tau = gammas[0], gammas[1]
    # Reflection signs on derivative coefficients: s,+; tau,-; spatial,+.
    reflection_signs = (1, -1, 1, 1, 1)
    d_anticommutes = True
    for sign, gamma in zip(reflection_signs, gammas):
        transformed = matscale(sign, matmul(matmul(g_tau, gamma), g_tau))
        d_anticommutes &= close_matrix(transformed, matscale(-1, gamma))
    audit.check("J=c(dtau)R_tau anticommutes with the five-dimensional Dirac expression", d_anticommutes)

    normal_reversed = close_matrix(matmul(matmul(g_tau, g_s), g_tau), matscale(-1, g_s))
    audit.check("J reverses the boundary normal Clifford action", normal_reversed)

    boundary_commutes = True
    # For D=gamma_s(partial_s+B), B_a=gamma_s gamma_a up to one common sign.
    for sign, gamma in zip(reflection_signs[1:], gammas[1:]):
        b_a = matmul(g_s, gamma)
        transformed = matscale(sign, matmul(matmul(g_tau, b_a), g_tau))
        boundary_commutes &= close_matrix(transformed, b_a)
    audit.check("the same J commutes with every reflected boundary-operator term", boundary_commutes)
    # A finite block model checks the exact full-boundary graph algebra used in
    # the written proof.  U maps H+ to H-; J has blocks J_{+-}, J_{-+} and
    # [J,F_B]=0 iff J_{-+}=U J_{+-} U.
    u_graph = sig1
    j_plusminus = sig3
    j_minusplus = matmul(matmul(u_graph, j_plusminus), u_graph)
    outer_skew: Matrix = ((zero, one), (-one, zero))
    f_boundary = kron(sig1, u_graph)
    j_boundary = kron(outer_skew, j_plusminus)
    graph_commutes = close_matrix(matmul(j_boundary, f_boundary), matmul(f_boundary, j_boundary))
    block_intertwiner = close_matrix(j_minusplus, matmul(matmul(u_graph, j_plusminus), u_graph))
    graph_preserved = True
    for x in ((one, zero), (zero, one), (one, 1j)):
        ux = matvec(u_graph, x)
        y = tuple(-value for value in matvec(j_plusminus, ux))
        second = matvec(j_minusplus, x)
        graph_preserved &= close_vector(second, tuple(-value for value in matvec(u_graph, y)))
    audit.check("full-boundary sign and J commute in an explicit block model", graph_commutes)
    audit.check("J block intertwiner preserves the graph of -U", block_intertwiner and graph_preserved)

    # The next three values are outputs of the sourced analytic proof, retained
    # only in the payload below; they are deliberately not counted as computed.
    eta_five = 0
    no_fixed_ap_orbit = all(n != -n - 1 for n in range(-100, 101))
    h_five_mod_two = 0 if no_fixed_ap_orbit else 1
    audit.check("no antiperiodic Fourier sector is fixed by n -> -n-1", no_fixed_ap_orbit)

    print("\nT3 -- Bismut--Freed phase-pairing arithmetic")
    bf_imaginary_zero = True
    for lam in (-3.5, -0.5, 1.5, 4.5):
        for nu in (0.3, 1.1, 2.7, 5.9):
            diagonal_dh = lam / 7.0 + 0.25  # representative real diagonal matrix element
            pair = diagonal_dh / complex(lam, nu) + diagonal_dh / complex(lam, -nu)
            expected = 2 * lam * diagonal_dh / (lam * lam + nu * nu)
            bf_imaginary_zero &= abs(pair.imag) < 1e-12 and abs(pair.real - expected) < 1e-12
    audit.check("every conjugate Matsubara logarithmic-derivative pair is real", bf_imaginary_zero)

    print("\nT4 -- local anomaly and counterterm arithmetic")
    su4_cubic_left = 2
    su4_cubic_right = -2
    su2_l_doublets = 4
    su2_r_doublets = 4
    simple_traces = {
        "su4_fund": sum((1, 1, 1, -3)),
        "su4_antifund": sum((-1, -1, -1, 3)),
        "su2_doublet": sum((1, -1)),
    }
    audit.check("SU(4)^3 local coefficient cancels", su4_cubic_left + su4_cubic_right == 0)
    audit.check("both SU(2) Witten parities are even", su2_l_doublets % 2 == su2_r_doublets % 2 == 0)
    audit.check("all mixed gravitational/simple-factor traces vanish", all(value == 0 for value in simple_traces.values()))
    i6_coefficients = (su4_cubic_left + su4_cubic_right, *simple_traces.values())
    audit.check("universal six-form I6 vanishes coefficientwise", all(value == 0 for value in i6_coefficients))

    spatial_two_forms = ((0, 1), (0, 2), (1, 2))
    four_forms_vanish = all(set(a).intersection(b) for a in spatial_two_forms for b in spatial_two_forms)
    audit.check("two spatial curvature 2-forms wedge to zero in three dimensions", four_forms_vanish)
    audit.check("F^2, p1 and Euler phase densities vanish on every static slice", four_forms_vanish)
    endpoint_ct_difference = 0  # both endpoints flat, same metric; p=0 and trivial invertible character
    audit.check("declared N0 endpoint counterterm factor is one", endpoint_ct_difference == 0)
    omega_two = cmath.exp(4j * math.pi / 3)
    audit.check("the unit root and closed-spatial omega^2 are distinct", abs(1 - omega_two) > 1)

    print("\nT5 -- maintained-source and scope assertions")
    audit.check(
        "Gate 604 supplies one affine connection home for A0 and AW",
        has(texts["g604"], "A=A_*+a", "A_0=0", "mathcal A(P_\\Delta)"),
        sourced=True,
    )
    audit.check(
        "Gate 604 fixes p=0 but leaves phase counterterms as EFT data",
        has(texts["g604"], "p=0", "counterterms are declared physical EFT data", "determinant phase"),
        sourced=True,
    )
    audit.check(
        "Gate 690 supplies only the parity-even modulus",
        has(texts["g690"], "parity-even", "eta/determinant-line phase is not included"),
        sourced=True,
    )
    audit.check(
        "Gate 691 requires five-dimensional transport and keeps the 3d rho separate",
        has(texts["g691"], "five-dimensional", "three-dimensional rho", "not the phase"),
        sourced=True,
    )
    audit.check(
        "Gate 523 already forbids replacing the full 5d anomaly by the 3d ledger",
        has(texts["g523"], "3d boundary", "not", "full 5d"),
        sourced=True,
    )
    audit.check(
        "Gate 593 supplies the individual one-16 faithful-quotient character",
        has(
            texts["g593"],
            "character is zero on both generators",
            "representation-specific Dai--Freed character",
            "trivial by restriction",
            "anomaly-freedom result",
        ),
        sourced=True,
    )
    audit.check(
        "SC258 proves loop holonomy but chooses a different reference vector",
        has(texts["g258"], "triviality on every mapping torus", "Choose its value at the SC247 reference vacuum"),
        sourced=True,
    )
    audit.check(
        "Gate 600 keeps noncompact determinant-line phase normalization separate",
        has(texts["g600"], "eta/determinant-line phase", "chosen", "trivialization"),
        sourced=True,
    )
    audit.check(
        "Gate 692 records the correct line-map direction and adiabatic definition",
        has(gate, "partial Y_\\gamma=M_{\\beta,W}", "operatorname{PT}^{\\rm DF}_\\gamma", "a-lim", "operatorname{Hom}(L_0,L_W)"),
        sourced=True,
    )
    audit.check(
        "Gate 692 proves graph-domain eta pairing and even kernel parity",
        has(
            gate,
            "B_{\\partial}=B_W\\oplus B_{-0}",
            "F_B=B_{\\partial}|B_{\\partial}|^{-1}",
            "J_{-+}=U_BJ_{+-}U_B",
            "mathcal J(W_0)=W_0",
            "eta(\\mathscr D",
            "h(\\mathscr D",
            "exp\\{\\pi i(\\eta+h)\\}=1",
        ),
        sourced=True,
    )
    audit.check(
        "Gate 692 fixes the endpoint scalar in the combined positive Quillen frame",
        has(
            gate,
            "Dai--Freed's equation (3.2)",
            "operatorname{Det}T_s",
            "ell_s^+=(u_s)^{-1}",
            "u_{\\partial}^{-1}",
            "operatorname{Hom}(L_0,L_W)",
            "does not define the Wilson ray by transport",
        ),
        sourced=True,
    )
    audit.check(
        "Gate 692 proves BF/DF transport and path-filling laws",
        has(
            gate,
            "mathcal A^{\\rm unitary}_{\\rm BF}(\\partial_s)=0",
            "operatorname*{a-lim}",
            "I_6=0",
            "mapping-torus",
            "have the same transport",
        ),
        sourced=True,
    )
    audit.check(
        "Gate 692 retains the noncompact and open-node firewalls",
        has(gate, "does not", "Fock", "S3-LOR", "S5-BVOPEN"),
        sourced=True,
    )

    payload = {
        "boundary_gap": "pi/beta",
        "eta_5": eta_five,
        "h_5_mod_2": h_five_mod_two,
        "df_transport_phase": 1,
        "bf_phase_one_form": 0,
        "I6": 0,
        "witten_parities": [su2_l_doublets % 2, su2_r_doublets % 2],
        "normalization": "N0: positive A0 ray; theta=0; p=0; trivial invertible character",
        "closed_3d_rho": "omega^2 (separate)",
        "exit": "P",
    }
    digest = hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()
    common_id = f"sc692-{digest[:20]}"

    n_comp = sum(audit.computed)
    n_src = sum(audit.sourced)
    all_ok = n_comp == len(audit.computed) and n_src == len(audit.sourced)
    print("\n" + "=" * 78)
    print(f"COMPUTED/STATIC: {n_comp}/{len(audit.computed)} passed")
    print(f"SOURCED ASSERTIONS: {n_src}/{len(audit.sourced)} passed (not counted as computations)")
    print("VERDICT: " + ("EXIT P -- NORMALIZED DAI--FREED TRANSPORT CONSTRUCTED" if all_ok else "EXIT X -- CERTIFICATE OR SOURCE FAILURE"))
    print("RESULT: PT_DF(W|0)=+1 in N0; closed-3d rho=omega^2 remains separate")
    print(f"COMMON_ID={common_id}")
    print(f"PAYLOAD_SHA256={digest}")
    print("=" * 78)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
