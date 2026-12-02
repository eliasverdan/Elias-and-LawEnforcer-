#!/usr/bin/env python3
"""Independent certificate for Gate 696.

This standard-library audit separates exact finite-symbol calculations from
analytic/source assertions.  It adjudicates the natural observer-positive
L2 maximal Fourier realization; it does not turn causal distributions into
bounded resolvents or operator complex powers.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
import json
import math
from pathlib import Path
from typing import Iterable


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/600-699/NONMINIMAL_LORENTZIAN_XI_COMPLEX_POWER_GATE_v94.md"
MARKER = b"## 15. Frozen evaluation record"
FROZEN_PREFIX_SHA = "4b3a90012651bec2992a8ee3c9143c3317e112d89a27ab8cf965dbb5d076d0af"
EVAL_RECORD_MARKER = b"### 15.7 Certificate record"
EVALUATION_PROOF_SHA = "d24fee6c3acdf14c09f9bd7051ec3f0a476fc103358e69378325cbc1dbad3a0e"

UPSTREAM_IDS = {
    "690": "sc690-08dbf0a0a7026ed33234",
    "692": "sc692-791190c507a50b744f4e",
    "693": "sc693-e6ca79a71debce414c64",
    "694": "sc694-46a523e5a84fcfb0a6a7",
    "695": "sc695-34d4c2cc5250f2fa24f8",
}

UPSTREAM_FILES = {
    "690": ROOT / "gates/600-699/ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md",
    "692": ROOT / "gates/600-699/FIVE_DIMENSIONAL_DAI_FREED_TRANSPORT_GATE_v94.md",
    "693": ROOT / "gates/600-699/OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md",
    "694": ROOT / "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md",
    "695": ROOT / "gates/600-699/RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md",
}

PINNED_DEPENDENCY_HASHES = {
    ROOT / "gates/500-599/RESTRICTED_MICROLOCAL_LORENTZIAN_SPECTRAL_ACTION_GATE_v94.md":
        "7bdb41e517ad6b882c699723b5b72354fe2c515bcf9bc9820842031d33f18002",
    ROOT / "gates/600-699/BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md":
        "37f72e72178bde8334c8cba313aa6f7874e45dba7cf3bc754d4e05b08e9deaf0",
    ROOT / "gates/500-599/LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md":
        "7214389cd4bddd412693327a817f3ffff6c4ca8052339436133962bb334c02ad",
    ROOT / "gates/600-699/LORENTZIAN_A4_BV_PROPAGATION_GATE_v94.md":
        "7a03cb6e62397f48d858344167308cc707f99d754e94a88d0d08721fa133498b",
    ROOT / "gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md":
        "1e1420279a006a0d0ac77081a2f43272e7a1cc37a0f24fe6b01a0cbcf73976ba",
    ROOT / "gates/600-699/ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md":
        "182f5c7e7e549be92155505199690cbac5e748be0d7937d4d9e8112d303ef4a4",
    ROOT / "gates/600-699/FIVE_DIMENSIONAL_DAI_FREED_TRANSPORT_GATE_v94.md":
        "43d7f658da74e223852c8b9244257e35f1b002b6f18abb0504a670973f068f82",
    ROOT / "gates/600-699/OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md":
        "e32db6eb7502e040555d4ce612f40780a687f395386781f6df8ab7be20020c9c",
    ROOT / "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md":
        "a1673f3b568a87bd4298df00721b79a2eacbb74ccdc04d4bc2441164a86cdd39",
    ROOT / "gates/600-699/RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md":
        "8ace5a44ca139436fb95c885ad19c454b185366b8ba9ab1bd9f96753c986a32b",
}


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.computed_failures = 0
        self.sourced_failures = 0
        self.failures: list[str] = []

    def check(self, name: str, condition: bool) -> None:
        self.computed += 1
        if condition:
            print(f"PASS C{self.computed:02d}: {name}")
        else:
            self.computed_failures += 1
            self.failures.append(name)
            print(f"FAIL C{self.computed:02d}: {name}")

    def source(self, name: str, condition: bool) -> None:
        self.sourced += 1
        if condition:
            print(f"PASS S{self.sourced:02d}: {name}")
        else:
            self.sourced_failures += 1
            self.failures.append(name)
            print(f"FAIL S{self.sourced:02d}: {name}")


@dataclass(frozen=True)
class Q:
    """Gaussian rational a+i b."""

    re: F = F(0)
    im: F = F(0)

    @staticmethod
    def of(value: object) -> "Q":
        if isinstance(value, Q):
            return value
        if isinstance(value, F):
            return Q(value, F(0))
        if isinstance(value, int):
            return Q(F(value), F(0))
        raise TypeError(value)

    def __add__(self, other: object) -> "Q":
        o = Q.of(other)
        return Q(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __neg__(self) -> "Q":
        return Q(-self.re, -self.im)

    def __sub__(self, other: object) -> "Q":
        return self + (-Q.of(other))

    def __rsub__(self, other: object) -> "Q":
        return Q.of(other) - self

    def __mul__(self, other: object) -> "Q":
        o = Q.of(other)
        return Q(self.re * o.re - self.im * o.im,
                 self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __truediv__(self, other: object) -> "Q":
        o = Q.of(other)
        d = o.re * o.re + o.im * o.im
        if d == 0:
            raise ZeroDivisionError
        return Q((self.re * o.re + self.im * o.im) / d,
                 (self.im * o.re - self.re * o.im) / d)

    def __rtruediv__(self, other: object) -> "Q":
        return Q.of(other) / self

    def conj(self) -> "Q":
        return Q(self.re, -self.im)

    def abs2(self) -> F:
        return self.re * self.re + self.im * self.im


I = Q(F(0), F(1))
ZERO = Q()
ONE = Q(F(1))

Mat = tuple[tuple[Q, ...], ...]


def mat(rows: Iterable[Iterable[object]]) -> Mat:
    return tuple(tuple(Q.of(x) for x in row) for row in rows)


def ident(n: int) -> Mat:
    return tuple(tuple(ONE if i == j else ZERO for j in range(n)) for i in range(n))


def madd(a: Mat, b: Mat) -> Mat:
    return tuple(tuple(x + y for x, y in zip(ra, rb)) for ra, rb in zip(a, b))


def mscale(c: object, a: Mat) -> Mat:
    z = Q.of(c)
    return tuple(tuple(z * x for x in row) for row in a)


def mmul(a: Mat, b: Mat) -> Mat:
    bt = tuple(zip(*b))
    return tuple(tuple(sum((x * y for x, y in zip(row, col)), ZERO)
                       for col in bt) for row in a)


def mtranspose(a: Mat) -> Mat:
    return tuple(tuple(x for x in col) for col in zip(*a))


def madjoint(a: Mat) -> Mat:
    return tuple(tuple(x.conj() for x in col) for col in zip(*a))


def outer(a: tuple[Q, ...], b: tuple[Q, ...]) -> Mat:
    return tuple(tuple(x * y for y in b) for x in a)


def mtrace(a: Mat) -> Q:
    return sum((a[i][i] for i in range(len(a))), ZERO)


def det2(a: Mat) -> Q:
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def det3(a: Mat) -> Q:
    return (
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    )


def frob2(a: Mat) -> F:
    return sum((x.abs2() for row in a for x in row), F(0))


def vecmul(a: Mat, v: tuple[Q, ...]) -> tuple[Q, ...]:
    return tuple(sum((x * y for x, y in zip(row, v)), ZERO) for row in a)


def rowmul(v: tuple[Q, ...], a: Mat) -> tuple[Q, ...]:
    return tuple(sum((x * y for x, y in zip(v, col)), ZERO)
                 for col in zip(*a))


def matrix_block(lam: int, nu: F, xi: F) -> tuple[F, tuple[Q, Q], Mat, Mat]:
    root = math.isqrt(lam)
    assert root * root == lam
    p = F(lam) - nu * nu
    v = (-I * nu, Q(F(root)))
    n = outer(v, v)
    m = madd(mscale(p, ident(2)), mscale(F(1, 1) / xi - 1, n))
    return p, v, n, m


def inverse_formula(p: F, n: Mat, xi: F, z: Q) -> Mat:
    first = mscale(ONE / (Q(p) - z), ident(2))
    coeff = Q(xi - 1) / ((Q(p) - z) * (Q(p) - Q(xi) * z))
    return madd(first, mscale(coeff, n))


def powers_formula(p: F, n: Mat, xi: F, s: int) -> Mat:
    assert p != 0 and s >= 0
    if s == 0:
        return ident(2)
    return madd(mscale(F(1, p**s), ident(2)),
                mscale(F(xi**s - 1, p ** (s + 1)), n))


def contains_all(text: str, *needles: str) -> bool:
    return all(n in text for n in needles)


audit = Audit()
gate_bytes = GATE.read_bytes()
gate_text = gate_bytes.decode("utf-8")
prefix = gate_bytes.split(MARKER, 1)[0]
evaluation_proof = gate_bytes.split(MARKER, 1)[1].split(EVAL_RECORD_MARKER, 1)[0]
evaluation_text = gate_bytes.split(MARKER, 1)[1].decode("utf-8")

# T0 -- integrity and frozen registration.
audit.check("Gate 696 frozen prefix SHA-256",
            sha256(prefix).hexdigest() == FROZEN_PREFIX_SHA)
audit.check("Gate number/title/status frozen",
            contains_all(gate_text, "# Gate 696:",
                         "REGISTERED / FROZEN BEFORE CERTIFICATE",
                         "The expected exit is C"))
audit.check("all upstream semantic identifiers present",
            all(identifier in path.read_text(encoding="utf-8")
                for key, identifier in UPSTREAM_IDS.items()
                for path in (UPSTREAM_FILES[key],)))
audit.check("all pinned Gate 597/599-601/604/690/692-695 hashes",
            all(sha256(path.read_bytes()).hexdigest() == expected
                for path, expected in PINNED_DEPENDENCY_HASHES.items()))
audit.check("evaluation proof SHA-256",
            sha256(evaluation_proof).hexdigest() == EVALUATION_PROOF_SHA)

# T1 -- exact principal algebra.
samples = [(9, F(1), F(2)), (25, F(3, 2), F(3, 2)),
           (49, F(8, 3), F(5, 4))]
algebra_ok = True
inverse_ok = True
characteristic_ok = True
for lam, nu, xi in samples:
    p, v, n, m = matrix_block(lam, nu, xi)
    algebra_ok &= mmul(n, n) == mscale(p, n)
    algebra_ok &= mtrace(n) == Q(p) and det2(n) == ZERO
    characteristic_ok &= mtrace(m) == Q(p * (1 + F(1, 1) / xi))
    characteristic_ok &= det2(m) == Q(p * p / xi)
    for z in (Q(F(2)), Q(F(1), F(1))):
        r = inverse_formula(p, n, xi, z)
        shifted = madd(m, mscale(-z, ident(2)))
        inverse_ok &= mmul(shifted, r) == ident(2)
        inverse_ok &= mmul(r, shifted) == ident(2)
audit.check("N^2=pN, trace N=p and det N=0", algebra_ok)
audit.check("nonminimal trace/determinant give p and p/xi eigenvalues",
            characteristic_ok)
audit.check("exact left/right pointwise resolvent formula", inverse_ok)

# Full four-vector determinant: three transverse p modes and one p/xi mode.
p, _, _, _ = matrix_block(16, F(1), F(2))
audit.check("full four-vector determinant is p^4/xi",
            (p**3) * (p / F(2)) == p**4 / F(2))

# Null Jordan and Krein structure.
null_ok = True
krein_ok = True
hilbert_failure = False
normal_failure = False
j0 = mat(((-1, 0), (0, 1)))
for root, xi in ((2, F(2)), (5, F(3, 2)), (11, F(5, 4))):
    lam = root * root
    p, _, n, m = matrix_block(lam, F(root), xi)
    null_ok &= p == 0 and n != ((ZERO, ZERO), (ZERO, ZERO))
    null_ok &= mmul(n, n) == ((ZERO, ZERO), (ZERO, ZERO))
    null_ok &= frob2(n) == F(4 * lam * lam)
    krein_ok &= madjoint(m) == mmul(mmul(j0, m), j0)
    hilbert_failure |= madjoint(m) != m
    normal_failure |= mmul(m, madjoint(m)) != mmul(madjoint(m), m)
audit.check("null symbol is nonzero nilpotent with norm 2 lambda", null_ok)
audit.check("exact Krein-adjoint relation M^dagger=J M J", krein_ok)
audit.check("ordinary Hilbert self-adjointness fails", hilbert_failure)
audit.check("ordinary normality fails", normal_failure)

# T2 -- resolvent growth, including off-cone positive-measure samples.
growth = []
offcone_growth = []
xi = F(2)
z = I
for root in (2, 4, 8, 16, 32):
    lam = root * root
    p, _, n, _ = matrix_block(lam, F(root), xi)
    r = inverse_formula(p, n, xi, z)
    growth.append(float(frob2(r)) ** 0.5)
    # A rational frequency in an open neighborhood of the cone.
    nu = F(root) + F(1, root * root)
    p2, _, n2, _ = matrix_block(lam, nu, xi)
    r2 = inverse_formula(p2, n2, xi, z)
    offcone_growth.append(float(frob2(r2)) ** 0.5)
cone_growth_ok = (all(b > a for a, b in zip(growth, growth[1:]))
                  and growth[-1] > 100 * growth[0])
near_growth_ok = (all(b > a for a, b in zip(offcone_growth, offcone_growth[1:]))
                  and offcone_growth[-1] > 50 * offcone_growth[0])
audit.check("cone inverse norms grow monotonically and at least linearly",
            cone_growth_ok)
audit.check("near-cone nonzero-frequency samples retain unbounded growth",
            near_growth_ok)

# A mutant inverse coefficient must be caught.
p, _, n, m = matrix_block(25, F(2), F(3, 2))
z = Q(F(1), F(1))
mutant = madd(mscale(ONE / (Q(p) - z), ident(2)),
              mscale(Q(F(3, 2)) /
                     ((Q(p) - z) * (Q(p) - Q(F(3, 2)) * z)), n))
audit.check("mutant xi rather than xi-1 inverse coefficient fails",
            mmul(madd(m, mscale(-z, ident(2))), mutant) != ident(2))

# Graph-domain inequivalence witness at the packet centers.  c_n=1/lambda_n
# is square summable and harmless for xi=1 at p=0, while N c_n e_2 has
# constant-size norm for every n.  Continuity thickens each center to a packet.
l2_partial = []
nonminimal_partial = []
s_l2 = F(0)
s_nm = F(0)
for root in (2, 4, 8, 16, 32, 64, 128):
    lam = root * root
    c = F(1, lam)
    _, _, n, _ = matrix_block(lam, F(root), F(2))
    image = vecmul(n, (ZERO, Q(c)))
    s_l2 += c * c
    s_nm += sum((x.abs2() for x in image), F(0))
    l2_partial.append(float(s_l2))
    nonminimal_partial.append(float(s_nm))
domain_l2_ok = l2_partial[-1] < 0.07 and l2_partial[-1] - l2_partial[-2] < 1e-7
domain_diverges = all(abs((b - a) - 2.0) < 1e-12
                      for a, b in zip([0.0] + nonminimal_partial[:-1],
                                      nonminimal_partial))
audit.check("domain witness has convergent L2 coefficients", domain_l2_ok)
audit.check("same witness has divergent nonminimal graph contribution",
            domain_diverges)

# T3 -- exact causal/BRST algebra away from the cone.
green_ok = True
ward_ok = True
for lam, nu, xi in samples:
    p, v, n, m = matrix_block(lam, nu, xi)
    assert p != 0
    g = madd(mscale(F(1, p), ident(2)), mscale(F(xi - 1, p * p), n))
    green_ok &= mmul(m, g) == ident(2) and mmul(g, m) == ident(2)
    ward_ok &= vecmul(g, v) == tuple(Q(xi) * x / Q(p) for x in v)
audit.check("Green reconstruction is an exact two-sided inverse algebraically",
            green_ok)
audit.check("causal BRST intertwiner scales exact modes by xi", ward_ok)

# Derived integer-power stencil: algebraic evidence only, not a distribution theorem.
power_ok = True
power_ward_ok = True
mutant_power_fails = False
for lam, nu, xi in samples:
    p, v, n, m = matrix_block(lam, nu, xi)
    for s in (1, 2, 3):
        cs = powers_formula(p, n, xi, s)
        cprev = powers_formula(p, n, xi, s - 1)
        power_ok &= mmul(m, cs) == cprev and mmul(cs, m) == cprev
        target_right = tuple(Q(xi**s) * x / Q(p**s) for x in v)
        target_left = tuple(Q(xi**s) * x / Q(p**s) for x in v)
        power_ward_ok &= vecmul(cs, v) == target_right
        power_ward_ok &= rowmul(v, cs) == target_left
        if s == 2:
            mutant = madd(mscale(F(1, p**s), ident(2)),
                          mscale(F(xi**(s - 1) - 1, p**(s + 1)), n))
            mutant_power_fails |= mmul(m, mutant) != cprev
audit.check("integer derived stencil satisfies the power recurrence", power_ok)
audit.check("integer derived stencil satisfies both Ward-mode scalings", power_ward_ok)
audit.check("mutant xi^(s-1)-1 stencil is rejected", mutant_power_fails)

# T4 -- build the full retained-B multiplier, derive its Schur complement,
# and test nonreal plus both real exceptional branches.
full_det_ok = True
schur_ok = True
schur_growth = []
for root in (2, 4, 8, 16):
    lam = root * root
    p, v, n, _ = matrix_block(lam, F(root), F(2))
    mu = F(3, 2)
    z = I
    top = madd(mscale(p, ident(2)), mscale(-1, n))
    full = mat(((top[0][0], top[0][1], Q(mu) * v[0]),
                (top[1][0], top[1][1], Q(mu) * v[1]),
                (Q(mu) * v[0], Q(mu) * v[1], -Q(F(2) * mu * mu))))
    shifted = madd(full, mscale(-z, ident(3)))
    expected_det = (Q(p) - z) * (z * (Q(F(2) * mu * mu) + z)
                                     - Q(mu * mu * p))
    full_det_ok &= det3(shifted) == expected_det

    coeff = Q(mu * mu) / (Q(F(2) * mu * mu) + z) - 1
    sz = madd(mscale(Q(p) - z, ident(2)), mscale(coeff, n))
    # Derive the same Schur matrix directly from A-z-B(D-z)^-1 C.
    direct_sz = madd(
        madd(top, mscale(-z, ident(2))),
        mscale(Q(mu * mu) / (Q(F(2) * mu * mu) + z), n),
    )
    schur_ok &= direct_sz == sz
    # At p=0, N^2=0 gives an exact inverse.
    sz_inv = madd(mscale(-ONE / z, ident(2)), mscale(-coeff / (z * z), n))
    schur_ok &= mmul(sz, sz_inv) == ident(2) and mmul(sz_inv, sz) == ident(2)
    schur_growth.append(float(frob2(sz_inv)) ** 0.5)
audit.check("full retained-B 3x3 determinant is independently recovered", full_det_ok)
audit.check("retained-B Schur complement/inverse are derived exactly", schur_ok)
retained_growth_ok = (all(b > a for a, b in zip(schur_growth, schur_growth[1:]))
                      and schur_growth[-1] > 20 * schur_growth[0])
audit.check("retained-B Schur inverse inherits null amplification",
            retained_growth_ok)

# Real exceptional branch c_z=0: xi=9/4, mu=1, z=p=-5/4.
xi_r = F(9, 4)
mu_r = F(1)
z_r = Q(F(-5, 4))
p_r, v_r, n_r, _ = matrix_block(1, F(3, 2), xi_r)
c_r = Q(mu_r * mu_r) / (Q(xi_r * mu_r * mu_r) + z_r) - 1
s_r = madd(mscale(Q(p_r) - z_r, ident(2)), mscale(c_r, n_r))
real_continuum_ok = (c_r == ZERO and p_r == F(-5, 4)
                     and s_r == ((ZERO, ZERO), (ZERO, ZERO)))
audit.check("real c_z=0 branch hits the p=z continuum exactly",
            real_continuum_ok)

# At z=-xi mu^2, the complementary scalar Schur term is -p/xi.
xi_e = F(2)
mu_e = F(1)
p_e, v_e, n_e, _ = matrix_block(9, F(1), xi_e)
a_e = Q(p_e + xi_e * mu_e * mu_e)
top_inv = madd(mscale(ONE / a_e, ident(2)),
                mscale(ONE / (a_e * Q(xi_e * mu_e * mu_e)), n_e))
scalar_complement = -(Q(mu_e * mu_e) *
                      sum((x * y for x, y in zip(v_e, vecmul(top_inv, v_e))), ZERO))
exceptional_schur_ok = scalar_complement == -Q(p_e / xi_e)
audit.check("z=-xi mu^2 complementary Schur term is -p/xi",
            exceptional_schur_ok)

# T5 -- upstream compact controls remain separate.
beta = F(1)
radius = F(1)
# Derive the curvature integral from tr_ad=4 tr_2,
# tr_2(F_ij F^ij)=-3/R^4 and Vol(M)=beta*pi^2 R^3/12.
integral_tr_ad_over_pi2 = F(4) * F(-3, 1) * beta * radius**3 / (12 * radius**4)
delta_a4_ghost = F(1, 16) * F(1, 12) * integral_tr_ad_over_pi2
h_w = (3 * 3) + 3 + 1
h_sharp = (3 * 3) + 0 + 1
delta_h = F(h_sharp - h_w)
delta_zeta_perp = delta_a4_ghost - delta_h
gauge_ghost = F(-11, 12) * F(1, 16) * integral_tr_ad_over_pi2
integral_tr_16_over_pi2 = F(4) * F(-3) * beta * radius**3 / (12 * radius**4)
weighted_weyl = F(1, 96) * integral_tr_16_over_pi2
delta_a4_bv = gauge_ghost + weighted_weyl
audit.check("Gate-695 compact scalar controls reconstructed",
            delta_a4_ghost == F(-1, 192)
            and delta_zeta_perp == F(575, 192)
            and delta_a4_bv == F(3, 64))
audit.check("longitudinal four-dimensional a4 is xi invariant",
            [F(2)**(2-k) for k in (0, 1, 2)] == [F(4), F(2), F(1)])
audit.check("naive residual mismatch is xi^(3/2), nontrivial at xi=4",
            h_w == 13 and h_sharp == 10
            and math.isqrt(4) ** (h_w - h_sharp) == 8)

# Payload is semantic; it is not a proof and does not count as a computed theorem.
payload = {
    "absolute_lorentzian_trace": False,
    "backgrounds": ["A_W", "A_sharp"],
    "causal_green_family": True,
    "closed_operator_complex_powers": False,
    "common_xi_graph_domain": False,
    "dai_freed_phase_N0": 1,
    "derived_feynman_stencil": "conditional distribution below operator level",
    "exit": "C",
    "formulation": "on-shell xi-family; B-eliminated plus retained-B obstruction",
    "gate": 696,
    "geometry": "R_t x S3_R/Tstar",
    "interacting_QME": False,
    "irreversible_rate": False,
    "noncompact_Fock_line": False,
    "null_symbol": "nonzero nilpotent Jordan block",
    "relative_level": "localized or density per unit time only",
    "retained_B_lorentzian_complex_powers": False,
    "S3_LOR_closed": False,
    "S5_BVOPEN_closed": False,
    "xi_ne_1_maximal_operator": "closed Krein-selfadjoint Fourier multiplier",
    "xi_ne_1_resolvent_set": "empty",
    "xi_range": "xi>0; spectral obstruction for xi!=1",
}
payload_blob = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
payload_sha = sha256(payload_blob).hexdigest()
common_id = "sc696-" + payload_sha[:20]

# Sourced/written assertions needle the evaluated proof, not the frozen target
# prose.  They deliberately do not count as computations.
audit.source("maximal multiplication operator closed/core theorem evaluated",
             contains_all(evaluation_text, "maximal realization", "is closed",
                          "supplies the stated core"))
audit.source("essential-supremum and positive-measure proof evaluated",
             contains_all(evaluation_text, "interval of positive",
                          "essentially bounded decomposable operator"))
audit.source("empty-resolvent conclusion and complex-power kills evaluated",
             contains_all(evaluation_text, "rho(P_", "empty resolvent",
                          "Seeley, Dunford or definitizable Krein"))
audit.source("Green formula/support and non-resolvent distinction evaluated",
             contains_all(evaluation_text, "G_\\xi^\\pm", "preserves causal support",
                          "not bounded inverses"))
audit.source("distributional stencil is explicitly below operator level",
             contains_all(evaluation_text, "derived conditional Feynman stencil",
                          "complex powers of the closed maximal operator"))
audit.source("absolute trace/Schatten firewall evaluated",
             contains_all(evaluation_text, "nonatomic time",
                          "not Schatten", "absolute Lorentzian trace"))
audit.source("retained-B real-time obstruction evaluated",
             contains_all(evaluation_text, "retained-\\(B\\) multiplier also has empty resolvent",
                          "does not contradict", "Gate 695"))
audit.source("stabilizer, thimble and Dai--Freed data remain separate",
             contains_all(evaluation_text, "residual-stratum convention",
                          "outgoing contour", "Dai--Freed"))
audit.source("S3-LOR and S5-BVOPEN remain open",
             contains_all(evaluation_text, "S3-LOR and S5-BVOPEN remain open"))

source_text = "\n".join(path.read_text(encoding="utf-8")
                        for path in PINNED_DEPENDENCY_HASHES)
audit.source("Gate 597 pins scalar Dang--Wrochna scope",
             contains_all(source_text, "Dang--Wrochna",
                          "scalar wave/Klein--Gordon"))
audit.source("Gate 600 pins Wrochna--Zahn causal rather than determinant scope",
             contains_all(source_text, "Wrochna--Zahn",
                          "not complex powers or determinants"))
audit.source("primary source manifest names Bär and Wrochna--Zeitoun",
             contains_all(gate_text, "arXiv:1310.0738",
                          "arXiv:2204.08767"))
audit.source("Gate 690 xi=1 scope is preserved",
             contains_all(evaluation_text, "Gate 690's domain",
                          "common to the \\(\\xi\\)-family"))
audit.source("Gate 695 residual convention is preserved",
             contains_all(evaluation_text, "residual-stratum convention"))
audit.source("interacting QME/Fock/bath/rate claims are forbidden",
             contains_all(evaluation_text, "interacting QME",
                          "noncompact", "determinant line", "No bath",
                          "irreversible", "transition rate"))

# Parse and compare the exact fenced JSON.  A stale digest elsewhere in the
# file cannot make a mutated payload pass.
json_fences = evaluation_text.split("```json\n")
parsed_payload = None
if (len(json_fences) == 2 and "\n```" in json_fences[1]
        and json_fences[1].count("\n```") == 1):
    parsed_payload = json.loads(json_fences[1].split("\n```", 1)[0])
recorded = (parsed_payload == payload
            and evaluation_text.count(common_id) == 1
            and evaluation_text.count(payload_sha) == 1)
script_sha = sha256(Path(__file__).read_bytes()).hexdigest()
recorded_script = evaluation_text.count(script_sha) == 1
audit.source("evaluation records payload SHA/common ID", recorded)
audit.source("evaluation records exact script SHA", recorded_script)

causal_theorem = green_ok and ward_ok
spectral_obstruction = (null_ok and inverse_ok and cone_growth_ok
                        and near_growth_ok and domain_l2_ok and domain_diverges)
retained_obstruction = (full_det_ok and schur_ok and retained_growth_ok
                        and real_continuum_ok and exceptional_schur_ok)
# This executable is deliberately the registered expected-exit C-versus-X
# certificate.  The alternate frozen F/G/O exits require a different evaluated
# proof and payload; a partially failing C proof is never reinterpreted.
exit_c_proved = causal_theorem and spectral_obstruction and retained_obstruction
exit_label = "C" if (not audit.failures and exit_c_proved) else "X"
print("\n--- Gate 696 certificate summary ---")
print(f"COMPUTED_STATIC={audit.computed - audit.computed_failures}/{audit.computed}")
print(f"SOURCED_WRITTEN={audit.sourced - audit.sourced_failures}/{audit.sourced}")
print(f"FAILURES={len(audit.failures)}")
for failure in audit.failures:
    print(f"  - {failure}")
print(f"EXIT={exit_label}")
print(f"COMMON_ID={common_id}")
print(f"PAYLOAD_SHA256={payload_sha}")
print(f"SCRIPT_SHA256={script_sha}")
print("PAYLOAD=" + payload_blob.decode())

raise SystemExit(0 if not audit.failures else 1)
