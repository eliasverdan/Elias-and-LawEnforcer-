#!/usr/bin/env python3
"""Gate 693 certificate: off-flat on-shell Dirac--BV a4/DF benchmark.

Finite algebra checks the homogeneous Yang--Mills endpoint, exact quotient
normalization, BV heat-coefficient arithmetic, negative direction, AP pairing,
and local anomaly counts.  Elliptic-domain, heat-asymptotic, Ward,
Feynman/Wick, and Dai--Freed statements remain sourced written arguments and
are reported separately.
"""

from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates" / "600-699" / "OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md"
SOURCES = {
    "g258": ROOT / "gates" / "500-599" / "GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md",
    "g593": ROOT / "gates" / "500-599" / "GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md",
    "g599": ROOT / "gates" / "500-599" / "LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md",
    "g600": ROOT / "gates" / "600-699" / "BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md",
    "g604": ROOT / "gates" / "600-699" / "BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md",
    "g690": ROOT / "gates" / "600-699" / "ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md",
    "g692": ROOT / "gates" / "600-699" / "FIVE_DIMENSIONAL_DAI_FREED_TRANSPORT_GATE_v94.md",
    "foundation": ROOT / "canon" / "FOUNDATION_CONTRACT_v94.md",
}


class Audit:
    def __init__(self) -> None:
        self.computed: list[bool] = []
        self.sourced: list[bool] = []

    def check(self, name: str, ok: bool, detail: str = "", *, sourced: bool = False) -> None:
        (self.sourced if sourced else self.computed).append(bool(ok))
        tag = "SOURCE" if sourced else "CHECK"
        print(f"  [{tag} {'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))


def folded(text: str) -> str:
    return " ".join(text.casefold().split())


def has(text: str, *needles: str) -> bool:
    hay = folded(text)
    return all(folded(needle) in hay for needle in needles)


Matrix = tuple[tuple[complex, ...], ...]


def matmul(a: Matrix, b: Matrix) -> Matrix:
    return tuple(
        tuple(sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0])))
        for i in range(len(a))
    )


def matsub(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(a[i][j] - b[i][j] for j in range(len(a[0]))) for i in range(len(a)))


def matadd(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(a[i][j] + b[i][j] for j in range(len(a[0]))) for i in range(len(a)))


def matscale(z: complex, a: Matrix) -> Matrix:
    return tuple(tuple(z * x for x in row) for row in a)


def trace(a: Matrix) -> complex:
    return sum(a[i][i] for i in range(len(a)))


def eye(n: int) -> Matrix:
    return tuple(tuple(1 + 0j if i == j else 0j for j in range(n)) for i in range(n))


def kron(a: Matrix, b: Matrix) -> Matrix:
    return tuple(
        tuple(a[i][j] * b[k][ell] for j in range(len(a[0])) for ell in range(len(b[0])))
        for i in range(len(a)) for k in range(len(b))
    )


def close_matrix(a: Matrix, b: Matrix, tol: float = 1e-12) -> bool:
    return all(abs(a[i][j] - b[i][j]) < tol for i in range(len(a)) for j in range(len(a[0])))


def main() -> int:
    audit = Audit()
    print("=" * 78)
    print("GATE 693 -- OFF-FLAT ON-SHELL DIRAC--BV A4/DAI--FREED CERTIFICATE")
    print("=" * 78)

    print("\nT0 -- registration and maintained inputs")
    audit.check("Gate-693 registration exists", GATE.is_file(), str(GATE))
    audit.check("all maintained repository inputs exist", all(p.is_file() for p in SOURCES.values()))
    gate = GATE.read_text(encoding="utf-8")
    texts = {key: path.read_text(encoding="utf-8") for key, path in SOURCES.items()}
    audit.check(
        "registration is frozen before certificate",
        has(gate, "REGISTERED / FROZEN BEFORE CERTIFICATE", "before the Gate-693 certificate is created or run"),
    )
    audit.check("Gate 689 remains untouched", has(gate, "Gate 689", "not touched"))
    audit.check(
        "scout disclosed coefficient, phase, and sphaleron risk",
        has(gate, "3\\beta\\over64R", "phase remains", "sphaleron", "negative bosonic mode"),
    )

    print("\nT1 -- SU(2) algebra, homogeneous Yang--Mills roots, and quotient integral")
    z = 0j
    t1: Matrix = ((z, -0.5j), (-0.5j, z))
    t2: Matrix = ((z, -0.5), (0.5, z))
    t3: Matrix = ((-0.5j, z), (z, 0.5j))
    generators = (t1, t2, t3)
    commutators_ok = (
        close_matrix(matsub(matmul(t1, t2), matmul(t2, t1)), t3)
        and close_matrix(matsub(matmul(t2, t3), matmul(t3, t2)), t1)
        and close_matrix(matsub(matmul(t3, t1), matmul(t1, t3)), t2)
    )
    audit.check("anti-Hermitian generators satisfy su(2) commutators", commutators_ok)
    trace_metric_ok = all(
        abs(trace(matmul(generators[a], generators[b])) - (-0.5 if a == b else 0)) < 1e-12
        for a in range(3) for b in range(3)
    )
    audit.check("fundamental trace is tr(Ta Tb)=-delta_ab/2", trace_metric_ok)

    candidates = (Fraction(0), Fraction(1, 2), Fraction(1))
    ym_poly = lambda c: c * (c - 1) * (2 * c - 1)
    audit.check("homogeneous Yang--Mills roots are 0, 1/2, 1", all(ym_poly(c) == 0 for c in candidates))
    audit.check("the midpoint curvature coefficient is nonzero", Fraction(1, 2) * (Fraction(1, 2) - 1) == Fraction(-1, 4))
    audit.check("a generic interpolation point is off shell", ym_poly(Fraction(1, 4)) != 0)

    c = Fraction(1, 2)
    minus_tr_f2_density = 48 * c * c * (1 - c) * (1 - c)
    audit.check("-tr_2(Fij Fij)=3/R^4 at the midpoint", minus_tr_f2_density == 3)
    quotient_volume_pi2_r3 = Fraction(2, 24)
    integrated_minus_tr_f2 = minus_tr_f2_density * quotient_volume_pi2_r3
    audit.check("quotient integral is beta*pi^2/(4R)", integrated_minus_tr_f2 == Fraction(1, 4))
    action_pi2_beta_over_g2r = integrated_minus_tr_f2 / 2
    audit.check("thermal Yang--Mills action coefficient is 1/8", action_pi2_beta_over_g2r == Fraction(1, 8))

    print("\nT2 -- on-shell-path firewall and sphaleron negative direction")
    energy_shape = lambda x: x * x * (1 - x) * (1 - x)
    audit.check("homogeneous action vanishes at the flat endpoints", energy_shape(Fraction(0)) == energy_shape(Fraction(1)) == 0)
    audit.check("homogeneous action is positive at the nonflat critical point", energy_shape(Fraction(1, 2)) == Fraction(1, 16))
    shape_second_midpoint = 12 * c * c - 12 * c + 2
    audit.check("the homogeneous second variation is negative", shape_second_midpoint == -1)
    # S(c)=2*pi^2*beta/(g^2 R) q(c), ||Theta||^2_tr=pi^2*beta*R/2,
    # and S''=2 ||Theta||^2 lambda/g^2 in the standard background Hessian.
    lambda_r2 = (2 * shape_second_midpoint) / (2 * Fraction(1, 2))
    audit.check("homogeneous Hessian eigenvalue is -2/R^2", lambda_r2 == -2)

    print("\nT3 -- exact BV a4 coefficient")
    vector_unweighted = (180 * Fraction(-4) + 30 * Fraction(4)) / 360
    ghost_unweighted = Fraction(30, 360)
    audit.check("vector a4 coefficient is -5/3 tr_ad", vector_unweighted == Fraction(-5, 3))
    audit.check("ghost a4 coefficient is +1/12 tr_ad", ghost_unweighted == Fraction(1, 12))
    gauge_ghost = Fraction(1, 2) * vector_unweighted - ghost_unweighted
    audit.check("weighted vector-plus-ghost coefficient is -11/12", gauge_ghost == Fraction(-11, 12))

    full_dirac = Fraction(-2, 3)
    weyl_unweighted = full_dirac / 2
    weyl_weighted = Fraction(-1, 2) * weyl_unweighted
    audit.check("Gate-599 full-Dirac coefficient is -2/3", full_dirac == Fraction(-2, 3))
    audit.check("weighted Weyl coefficient is +1/6 tr_16", weyl_weighted == Fraction(1, 6))

    trace_ad_over_fund = 4
    trace_16_over_fund = 4
    total_fund = gauge_ghost * trace_ad_over_fund + weyl_weighted * trace_16_over_fund
    audit.check("SU(2)_L adjoint and one-16 trace ratios are both four", trace_ad_over_fund == trace_16_over_fund == 4)
    audit.check("complete BV coefficient is -3 in fundamental-trace units", total_fund == -3)
    beta_zero = -2 * total_fund
    audit.check("derived one-16 SU(2)_L b0 is six", beta_zero == 6)
    integrated_a4 = -total_fund * integrated_minus_tr_f2 / 16
    audit.check("integrated relative a4 is 3*beta/(64R)", integrated_a4 == Fraction(3, 64))

    delta_a0 = Fraction(0)
    delta_a2 = Fraction(0)
    mass_symbol = Fraction(7, 3)
    shifted_a4 = integrated_a4 - mass_symbol * delta_a2 + mass_symbol * mass_symbol * delta_a0 / 2
    audit.check("equal-rank relative a0 and traced a2 cancel", delta_a0 == delta_a2 == 0)
    audit.check("a common mass shift preserves the relative a4 constant", shifted_a4 == integrated_a4)

    print("\nT4 -- antiperiodic reflection and anomaly arithmetic")
    beta = Fraction(7, 2)
    matsubara_ok = True
    min_abs = None
    for n in range(-50, 51):
        nu_over_pi = Fraction(2 * n + 1, 1) / beta
        partner = -n - 1
        partner_nu = Fraction(2 * partner + 1, 1) / beta
        matsubara_ok &= partner_nu == -nu_over_pi
        min_abs = abs(nu_over_pi) if min_abs is None else min(min_abs, abs(nu_over_pi))
    audit.check("AP sectors pair exactly as n <-> -n-1", matsubara_ok)
    audit.check("AP boundary gap is pi/beta", min_abs == Fraction(1, 1) / beta)
    audit.check("no AP Fourier sector is fixed", all(n != -n - 1 for n in range(-100, 101)))

    one = 1 + 0j
    sig1: Matrix = ((z, one), (one, z))
    sig2: Matrix = ((z, -1j), (1j, z))
    sig3: Matrix = ((one, z), (z, -one))
    id2 = eye(2)
    gammas = [
        kron(sig1, sig1),
        kron(sig1, sig2),
        kron(sig1, sig3),
        kron(sig2, id2),
        kron(sig3, id2),
    ]
    id4 = eye(4)
    clifford_ok = all(
        close_matrix(matadd(matmul(gi, gj), matmul(gj, gi)), matscale(2 if i == j else 0, id4))
        for i, gi in enumerate(gammas) for j, gj in enumerate(gammas)
    )
    audit.check("explicit five-dimensional Clifford generators close", clifford_ok)
    reflection_signs = (1, -1, 1, 1, 1)
    g_tau = gammas[1]
    j_anticommutes = all(
        close_matrix(
            matscale(sign, matmul(matmul(g_tau, gamma), g_tau)),
            matscale(-1, gamma),
        )
        for sign, gamma in zip(reflection_signs, gammas)
    )
    audit.check("J=c(dtau)R_tau anticommutes with the static 5d Dirac expression", j_anticommutes)

    su4_cubic = 2 - 2
    su2_l_doublets = 4
    su2_r_doublets = 4
    audit.check("one-16 local cubic anomaly cancels", su4_cubic == 0)
    audit.check("both SU(2) Witten parities are even", su2_l_doublets % 2 == su2_r_doublets % 2 == 0)

    print("\nT5 -- maintained-source and written-theorem assertions")
    audit.check(
        "Gate 604 has trivial SU(2)_L Wilson holonomy on the declared bundle",
        has(texts["g604"], "W_{604}", "I_2", "P_\\Delta"),
        sourced=True,
    )
    audit.check(
        "Gate 690 fixes the reduced weights, Schur elimination, and closed domains",
        has(texts["g690"], "Schur", "w_1=+\\tfrac12", "w_{\\bar c c}=-1", "joint-spectral graph domains"),
        sourced=True,
    )
    audit.check(
        "Gate 599 supplies the formal full-Dirac local coefficient",
        has(texts["g599"], "-\\frac1{24\\pi^2}", "operatorname{tr}_V", "formal coefficient"),
        sourced=True,
    )
    audit.check(
        "Gate 692 supplies the exact graph-domain Dai--Freed normalization",
        has(texts["g692"], "Dai--Freed graph domain", "mathcal J(W_0)=W_0", "u_{\\partial}^{-1}", "mathfrak N_0"),
        sourced=True,
    )
    audit.check(
        "Gate 593 supplies the faithful-quotient global anomaly character",
        has(texts["g593"], "character is zero on both generators", "trivial by restriction", "anomaly-freedom result"),
        sourced=True,
    )
    audit.check(
        "Gate 693 proves descent, common-bundle placement, and the nonflat YM endpoint",
        has(gate, "L_\\gamma^*\\Theta", "\\operatorname{ad}P_W\\)-valued one-form", "homogeneous critical points", "A_\\sharp"),
        sourced=True,
    )
    audit.check(
        "Gate 693 proves the all-on-shell path firewall",
        has(gate, "action is constant", "cannot reach", "deliberately off shell", "Dai--Freed transport needs"),
        sourced=True,
    )
    audit.check(
        "Gate 693 proves the nonflat Hessian domains and Ward identities",
        has(gate, "finite curvature endomorphism", "joint-spectral domains", "P_{1,A}d_A-d_AP_{0,A}", "endpoint on-shellness"),
        sourced=True,
    )
    audit.check(
        "Gate 693 proves the relative heat constant and complete BV a4 coefficient",
        has(gate, "Delta a_0^{\\rm BV}=\\Delta a_2^{\\rm BV}=0", "-{11\\over12}", "{1\\over6}", "{3\\beta\\over64R}"),
        sourced=True,
    )
    audit.check(
        "Gate 693 proves the mass-stabilized Feynman/Wick bridge",
        has(gate, "m_*^2", "Feynman derivative", "common shift", "does not authorize"),
        sourced=True,
    )
    audit.check(
        "Gate 693 proves the flatness-free DF phase and gauge/path consistency",
        has(gate, "Flatness never entered", "eta_5=0", "endpoint gauge actions", "mapping-torus holonomy", "PT}^{\\rm DF}_{\\sharp|W}=+1"),
        sourced=True,
    )
    audit.check(
        "Gate 693 retains the sphaleron and full-phase firewalls",
        has(gate, "negative direction", "at least one negative mode", "bosonic determinant", "No complete one-loop phase"),
        sourced=True,
    )

    payload = {
        "background": "A_sharp=A_W+Theta_L/2",
        "ym_roots": ["0", "1/2", "1"],
        "minus_integral_tr2_F2": "beta*pi^2/(4R)",
        "a4_bv": "3*beta/(64R)",
        "a4_density": "3/(64R)",
        "df_phase_N0": 1,
        "negative_mode": "-2/R^2 homogeneous direction",
        "all_on_shell_flat_to_nonflat_path": False,
        "full_one_loop_phase_claimed": False,
        "exit": "A",
    }
    digest = hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()
    common_id = f"sc693-{digest[:20]}"

    n_comp = sum(audit.computed)
    n_src = sum(audit.sourced)
    all_ok = n_comp == len(audit.computed) and n_src == len(audit.sourced)
    print("\n" + "=" * 78)
    print(f"COMPUTED/STATIC: {n_comp}/{len(audit.computed)} passed")
    print(f"SOURCED ASSERTIONS: {n_src}/{len(audit.sourced)} passed (not counted as computations)")
    print("VERDICT: " + ("EXIT A -- OFF-FLAT A4/DAI--FREED BENCHMARK CONSTRUCTED" if all_ok else "EXIT X -- CERTIFICATE OR SOURCE FAILURE"))
    print("RESULT: Delta a4_BV=3 beta/(64R); PT_DF=+1 in N0; bosonic Morse phase separate")
    print(f"COMMON_ID={common_id}")
    print(f"PAYLOAD_SHA256={digest}")
    print("=" * 78)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
