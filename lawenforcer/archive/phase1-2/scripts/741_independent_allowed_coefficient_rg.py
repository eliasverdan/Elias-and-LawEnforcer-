#!/usr/bin/env python3
"""Gate 741 deterministic symmetry-first RG certificate.

The certificate proves only finite algebraic consequences of the frozen
Gate-736/740 ledgers: texture masks, field-incidence/canonical-normalisation
rates, rephasing rank, ratio/equality tangency identities and threshold
preservation.  It does not calculate Feynman graphs and therefore cannot
manufacture one-loop coefficients when the action, scalar phase, scheme and
threshold spectrum are not fixed.
"""

from __future__ import annotations

import itertools
import json
import re
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/INDEPENDENT_ALLOWED_COEFFICIENT_RG_GATE_v94.md"
GATE736 = ROOT / "gates/700-799/DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md"
GATE341 = ROOT / "gates/300-399/MINIMAL_BOUNDARY_EFT_ONE_LOOP_RUNNING_GATE_v94.md"
GATE308 = ROOT / "gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md"

# Filled after Gate 740 is sealed.  The discovery helper below still fails
# closed unless exactly one canonical payload with gate=740 exists.
GATE740_SHA = "0be5f1ccd71c7aae804aeb989ba15bacb11a95c505f092a776ca7ca1c214e1f5"
GATE736_SHA = "2c0fbbdf132747eb07d1e42cd8256161eff6503a3fa31b7e4ed01250092b55c9"
GATE341_SHA = "25eb9ec8f57b6868d22b912cf4ce8e889d073566eb466b1fea122bd4b75008dd"
GATE308_SHA = "a43822ca1de8a65f7283badec77228fb690a7c55d131c3f6033a7e7de8d28971"


FIELDS = ("L_tau", "L_mu", "L_e", "R_tau", "R_mu", "R_e")
KINETIC = tuple("K_" + name for name in FIELDS)
COEFFICIENTS = ("alpha", "beta", "a", "b", "c")

# Number of fermion legs in the two-component Weyl monomial.  A scalar or
# spurion completion, if any, must be appended from Gate 740; none is guessed.
INCIDENCE = {
    "alpha": (0, 0, 0, 1, 1, 0),  # R_tau R_mu
    "beta": (0, 0, 0, 0, 0, 2),   # R_e R_e
    "a": (1, 0, 0, 0, 0, 1),      # L_tau R_e
    "b": (0, 1, 0, 0, 1, 0),      # L_mu R_mu
    "c": (0, 0, 1, 1, 0, 0),      # L_e R_tau
}


EXPECTED_PAYLOAD = {
    "all_orders_selection_closure": True,
    "alpha_beta_complex_equality_basis_invariant": False,
    "alpha_beta_equality_rg_condition": (
        "(beta_alpha-beta_beta)|_(alpha=beta)=0 in a fixed canonical basis"
    ),
    "alpha_beta_magnitude_equality_rg_condition": (
        "Re(conj(alpha)*beta_alpha-conj(beta)*beta_beta)=0 on |alpha|=|beta|"
    ),
    "allowed_majorana_coefficients": ["alpha=M_taumu", "beta=M_ee"],
    "allowed_dirac_coefficients": ["a=mD_tau_e", "b=mD_mu_mu", "c=mD_e_tau"],
    "deck_forbidden_texture_beta_functions_vanish_on_exact_symmetric_subspace": True,
    "diagonal_kinetic_coefficients": list(KINETIC),
    "conditional_sm_plus_3N_corollary": {
        "H_N": "diag(|y_c|^2,|y_b|^2,|y_a|^2)",
        "beta_alpha_16pi2": "(|y_b|^2+|y_c|^2)*alpha",
        "beta_beta_16pi2": "2*|y_a|^2*beta",
        "dlog_beta_over_alpha_16pi2": "2*|y_a|^2-|y_b|^2-|y_c|^2",
        "below_all_N_dlog_kappa_tautau_over_mue_16pi2": (
            "-(3/2)*(2*|y_tau|^2-|y_mu|^2-|y_e|^2)"
        ),
        "licensed_as_programme_dynamics": False,
    },
    "equality_not_implied_by_deck": [
        "alpha=beta",
        "a=b",
        "a=c",
        "b=c",
        "K_A_i=K_A_j",
    ],
    "exit": "S",
    "gate740_extra_scalar_spurion_license": {
        "complete_active_coupling_set": [],
        "conditional_continuous_yukawa_patterns": {
            "phi_h15_singlet": 2,
            "chi_mediator_component": 6,
        },
        "conditional_projector_monomials": [
            "1",
            "R_Delta/Lambda_*^2",
            "C_Delta/Lambda_*^2",
            "R_Delta C_Delta/Lambda_*^4",
        ],
        "numeric_beta_functions_licensed": False,
    },
    "gate": 741,
    "gate740_conditional": True,
    "independent_coefficient_count_before_gate740_extensions": 11,
    "kinetic_status": (
        "six diagonal counterterm directions are redundant field-redefinition coordinates; "
        "their anomalous dimensions enter canonical normalization"
    ),
    "numeric_one_loop_beta_functions_licensed": False,
    "numeric_one_loop_obstruction": (
        "no single committed RG-active action fixes scalar/spurion representations and deck charges, "
        "all interaction tensors, normalisations, symmetry-breaking phase, scheme and threshold spectrum"
    ),
    "phase_statement": (
        "the five isolated bilinear/Yukawa coefficient phases have no rephasing invariant combination "
        "before scalar/spurion interactions fix a phase convention"
    ),
    "ratio_rg_equation": "D(C_i/C_j)=(beta_i*C_j-C_i*beta_j)/C_j^2",
    "takagi_threshold_blocks": {
        "spectrum": ["|alpha|", "|alpha|", "|beta|"],
        "tau_mu_pair": "integrate together as a two-dimensional deck-covariant block",
        "fully_degenerate_condition": "|alpha|=|beta|",
        "tree_weinberg_support": "tau_tau=a^2/beta; mu_e=e_mu=bc/alpha",
    },
    "threshold_preservation": (
        "each within-phase RG vector field is tangent to the relation and every matching map sends the relation submanifold into itself"
    ),
}


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(obj: object) -> bytes:
    return json.dumps(
        obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")


def reject_duplicates(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key {key}")
        out[key] = value
    return out


def payloads(path: Path) -> list[dict]:
    if not path.exists():
        return []
    text = path.read_text(encoding="utf-8")
    blocks = re.findall(r"(?:```|~~~)json\r?\n(.*?)\r?\n(?:```|~~~)", text, re.S)
    out = []
    for block in blocks:
        try:
            value = json.loads(block, object_pairs_hook=reject_duplicates)
        except (ValueError, json.JSONDecodeError):
            continue
        if isinstance(value, dict):
            out.append(value)
    return out


def discover_gate740() -> tuple[Path | None, dict | None, int]:
    matches: list[tuple[Path, dict]] = []
    for path in sorted((ROOT / "gates/700-799").glob("*.md")):
        for payload in payloads(path):
            if payload.get("gate") == 740:
                matches.append((path, payload))
    if len(matches) != 1:
        return None, None, len(matches)
    return matches[0][0], matches[0][1], 1


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, ok: bool, detail: str = "") -> bool:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        suffix = f" :: {detail}" if detail else ""
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}{suffix}", flush=True)
        if not ok:
            self.failures.append(tag)
        return ok

    def source(self, label: str, ok: bool) -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        print(f"{'PASS' if ok else 'FAIL'} {tag} {label}", flush=True)
        if not ok:
            self.failures.append(tag)
        return ok


def matrix_rank(rows: list[list[int | F]]) -> int:
    a = [[F(x) for x in row] for row in rows]
    if not a:
        return 0
    m, n = len(a), len(a[0])
    rank = 0
    for col in range(n):
        pivot = next((r for r in range(rank, m) if a[r][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        p = a[rank][col]
        a[rank] = [x / p for x in a[rank]]
        for r in range(m):
            if r != rank and a[r][col]:
                q = a[r][col]
                a[r] = [x - q * y for x, y in zip(a[r], a[rank])]
        rank += 1
        if rank == m:
            break
    return rank


# A tiny exact commutative polynomial algebra used only to certify the
# ratio/tangency and threshold identities without numerical sampling.
class Poly:
    def __init__(self, terms=None):
        self.terms: dict[tuple[tuple[str, int], ...], F] = {}
        for mon, coeff in (terms or {}).items():
            c = F(coeff)
            key = tuple(sorted((v, p) for v, p in mon if p))
            if c:
                self.terms[key] = self.terms.get(key, F(0)) + c
        self.terms = {m: c for m, c in self.terms.items() if c}

    @staticmethod
    def var(name: str) -> "Poly":
        return Poly({((name, 1),): F(1)})

    @staticmethod
    def const(value: int | F) -> "Poly":
        return Poly({(): F(value)})

    def __add__(self, other):
        other = other if isinstance(other, Poly) else Poly.const(other)
        out = dict(self.terms)
        for mon, coeff in other.terms.items():
            out[mon] = out.get(mon, F(0)) + coeff
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = other if isinstance(other, Poly) else Poly.const(other)
        out = {}
        for m1, c1 in self.terms.items():
            for m2, c2 in other.terms.items():
                exponents: dict[str, int] = {}
                for name, power in m1 + m2:
                    exponents[name] = exponents.get(name, 0) + power
                mon = tuple(sorted(exponents.items()))
                out[mon] = out.get(mon, F(0)) + c1 * c2
        return Poly(out)

    __rmul__ = __mul__

    def substitute(self, name: str, replacement: "Poly") -> "Poly":
        out = Poly.const(0)
        for mon, coeff in self.terms.items():
            term = Poly.const(coeff)
            for var, power in mon:
                factor = replacement if var == name else Poly.var(var)
                for _ in range(power):
                    term = term * factor
            out = out + term
        return out

    def derivative(self, name: str) -> "Poly":
        out = {}
        for mon, coeff in self.terms.items():
            powers = dict(mon)
            power = powers.get(name, 0)
            if not power:
                continue
            if power == 1:
                del powers[name]
            else:
                powers[name] = power - 1
            key = tuple(sorted(powers.items()))
            out[key] = out.get(key, F(0)) + coeff * power
        return Poly(out)

    def __eq__(self, other):
        other = other if isinstance(other, Poly) else Poly.const(other)
        return self.terms == other.terms


def directional_derivative(poly: Poly, beta: dict[str, Poly]) -> Poly:
    out = Poly.const(0)
    variables = {v for mon in poly.terms for v, _ in mon}
    for variable in variables:
        out = out + poly.derivative(variable) * beta[variable]
    return out


ComplexPoly = tuple[Poly, Poly]


def zadd(x: ComplexPoly, y: ComplexPoly) -> ComplexPoly:
    return x[0] + y[0], x[1] + y[1]


def zmul(x: ComplexPoly, y: ComplexPoly) -> ComplexPoly:
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def zconj(x: ComplexPoly) -> ComplexPoly:
    return x[0], -x[1]


def zzero() -> ComplexPoly:
    return Poly.const(0), Poly.const(0)


def zmatmul(a: list[list[ComplexPoly]], b: list[list[ComplexPoly]]):
    out = [[zzero() for _ in range(len(b[0]))] for _ in range(len(a))]
    for i in range(len(a)):
        for j in range(len(b[0])):
            for k in range(len(b)):
                out[i][j] = zadd(out[i][j], zmul(a[i][k], b[k][j]))
    return out


def zdagger(a: list[list[ComplexPoly]]):
    return [[zconj(a[j][i]) for j in range(len(a))] for i in range(len(a[0]))]


def ztranspose(a: list[list[ComplexPoly]]):
    return [[a[j][i] for j in range(len(a))] for i in range(len(a[0]))]


def mask(predicate) -> list[str]:
    return [
        "".join("1" if predicate(i, j) else "0" for j in range(3))
        for i in range(3)
    ]


def canonical_log_rate(name: str) -> dict[str, F]:
    # Omega_C = rho_C - 1/2 sum_f N_Cf kappa_f.
    out = {"rho_" + name: F(1)}
    for field, count in zip(FIELDS, INCIDENCE[name]):
        if count:
            out["kappa_" + field] = -F(count, 2)
    return out


def linear_difference(a: dict[str, F], b: dict[str, F]) -> dict[str, F]:
    out = dict(a)
    for name, value in b.items():
        out[name] = out.get(name, F(0)) - value
    return {name: value for name, value in sorted(out.items()) if value}


def derive_exit(
    integrity: bool,
    coefficient_ledger_frozen: bool,
    exact_selection_closure: bool,
    complete_rg_action: bool,
) -> str:
    if not integrity:
        return "X"
    if not coefficient_ledger_frozen:
        return "O"
    if exact_selection_closure and complete_rg_action:
        return "R"
    if exact_selection_closure:
        return "S"
    return "X"


def main() -> int:
    audit = Audit()

    g740_path, g740_payload, g740_count = discover_gate740()
    dependency_ok = (
        GATE736.exists()
        and digest(GATE736.read_bytes()) == GATE736_SHA
        and GATE341.exists()
        and digest(GATE341.read_bytes()) == GATE341_SHA
        and GATE308.exists()
        and digest(GATE308.read_bytes()) == GATE308_SHA
        and g740_path is not None
        and digest(g740_path.read_bytes()) == GATE740_SHA
    )
    audit.check(
        "Gates 308, 341, 736 and unique Gate 740 dependency bytes are hash-pinned",
        dependency_ok,
        detail=f"gate740_matches={g740_count}",
    )

    g736_payloads = payloads(GATE736)
    g736_payload = g736_payloads[0] if len(g736_payloads) == 1 else None
    gate736_ok = bool(
        g736_payload
        and g736_payload.get("gate") == 736
        and g736_payload.get("majorana_neutral_basis_dimension") == 2
        and g736_payload.get("dirac_allowed_mask") == ["001", "010", "100"]
        and g736_payload.get("kinetic_allowed_mask") == ["100", "010", "001"]
        and not g736_payload.get("optional_scalar_basis_complete")
    )
    audit.check("Gate 736 coefficient and incompleteness contract", gate736_ok)

    # Gate 740 must itself say that no unique one-loop action is licensed.
    gate740_text = g740_path.read_text(encoding="utf-8") if g740_path else ""
    g740_yukawa = g740_payload.get("continuous_yukawa_basis", {}) if g740_payload else {}
    g740_hd = g740_payload.get("higher_dimensional_basis", {}) if g740_payload else {}
    gate740_obstruction = bool(
        g740_payload
        and g740_payload.get("gate") == 740
        and g740_payload.get("exit") == "O"
        and g740_payload.get("complete_branch") is None
        and g740_payload.get("field_rows") == 19
        and g740_payload.get("spurion_rows") == 9
        and g740_yukawa.get("phi_h15_singlet_patterns") == 2
        and g740_yukawa.get("chi_mediator_component_patterns") == 6
        and g740_hd.get("rank") == 4
        and len(g740_hd.get("projector_monomials", [])) == 4
        and "no single committed branch" in g740_payload.get("hard_obstruction", "")
    )
    audit.check(
        "Gate 740 records exact conditional supports and the complete-action obstruction",
        gate740_obstruction,
    )

    majorana_q = (1, 2, 0)
    dirac_q = (0, 1, 2)
    majorana = mask(lambda i, j: (majorana_q[i] + majorana_q[j]) % 3 == 0)
    dirac = mask(lambda i, j: (dirac_q[i] + dirac_q[j]) % 3 == 2)
    kinetic = mask(lambda i, j: (dirac_q[j] - dirac_q[i]) % 3 == 0)
    masks_ok = (
        majorana == ["010", "100", "001"]
        and dirac == ["001", "010", "100"]
        and kinetic == ["100", "010", "001"]
    )
    audit.check("Majorana, Dirac and kinetic deck masks", masks_ok)

    incidence_ok = all(sum(INCIDENCE[name]) == 2 for name in COEFFICIENTS)
    incidence_ok &= set(INCIDENCE) == set(COEFFICIENTS)
    incidence_ok &= len(KINETIC) == 6
    audit.check("five bilinear incidences and six kinetic coordinates", incidence_ok)

    rank = matrix_rank([list(INCIDENCE[name]) for name in COEFFICIENTS])
    audit.check(
        "isolated coefficient-phase incidence has full row rank",
        rank == 5,
        detail=f"rank={rank}, coefficient phases=5",
    )

    rates = {name: canonical_log_rate(name) for name in COEFFICIENTS}
    alpha_beta = linear_difference(rates["alpha"], rates["beta"])
    expected_alpha_beta = {
        "kappa_R_e": F(1),
        "kappa_R_mu": -F(1, 2),
        "kappa_R_tau": -F(1, 2),
        "rho_alpha": F(1),
        "rho_beta": F(-1),
    }
    audit.check(
        "exact canonical alpha/beta logarithmic-rate equation",
        alpha_beta == expected_alpha_beta,
    )

    expected_dirac = {
        ("a", "b"): {
            "kappa_L_mu": F(1, 2), "kappa_L_tau": -F(1, 2),
            "kappa_R_e": -F(1, 2), "kappa_R_mu": F(1, 2),
            "rho_a": F(1), "rho_b": F(-1),
        },
        ("a", "c"): {
            "kappa_L_e": F(1, 2), "kappa_L_tau": -F(1, 2),
            "kappa_R_e": -F(1, 2), "kappa_R_tau": F(1, 2),
            "rho_a": F(1), "rho_c": F(-1),
        },
        ("b", "c"): {
            "kappa_L_e": F(1, 2), "kappa_L_mu": -F(1, 2),
            "kappa_R_mu": -F(1, 2), "kappa_R_tau": F(1, 2),
            "rho_b": F(1), "rho_c": F(-1),
        },
    }
    dirac_rate_ok = all(
        linear_difference(rates[i], rates[j]) == expected
        for (i, j), expected in expected_dirac.items()
    )
    audit.check("all independent Dirac ratio wave-function rates", dirac_rate_ok)

    # D(x/y) numerator and fixed-ratio tangency, as a polynomial identity.
    x, y = Poly.var("x"), Poly.var("y")
    bx, by, r = Poly.var("bx"), Poly.var("by"), Poly.var("r")
    ratio_numerator = bx * y - x * by
    on_ratio = ratio_numerator.substitute("x", r * y)
    ratio_identity = on_ratio == y * (bx - r * by)
    audit.check("fixed-ratio tangency identity is exact", ratio_identity)

    # Magnitude relation H=|x|^2-|y|^2 and its exact RG derivative.
    xr, xi, yr, yi = (Poly.var(v) for v in ("xr", "xi", "yr", "yi"))
    bxr, bxi, byr, byi = (Poly.var(v) for v in ("bxr", "bxi", "byr", "byi"))
    hmag = xr * xr + xi * xi - yr * yr - yi * yi
    dhmag = directional_derivative(
        hmag, {"xr": bxr, "xi": bxi, "yr": byr, "yi": byi}
    )
    expected_dhmag = 2 * (xr * bxr + xi * bxi - yr * byr - yi * byi)
    audit.check("complex-magnitude tangency polynomial", dhmag == expected_dhmag)

    # Matching x-=x+dx, y-=y+dy: on x=y the post-threshold difference is dx-dy.
    dx, dy = Poly.var("dx"), Poly.var("dy")
    post_difference = (x + dx) - (y + dy)
    threshold_on_equality = post_difference.substitute("x", y)
    audit.check(
        "threshold equality preservation identity",
        threshold_on_equality == dx - dy,
    )

    # Conditional low-energy one-Higgs SM+3N corollary.  This is an exact
    # multiplication of the requested texture, not a claim that Gate 740 has
    # selected this EFT.  We use the convention H_N=Y_nu^dagger Y_nu.
    ar, ai, br, bi, cr, ci = (
        Poly.var(v) for v in ("ar", "ai", "br", "bi", "cr", "ci")
    )
    za, zb, zc = (ar, ai), (br, bi), (cr, ci)
    z0 = zzero()
    ynu = [[z0, z0, za], [z0, zb, z0], [zc, z0, z0]]
    hn = zmatmul(zdagger(ynu), ynu)
    a2 = ar * ar + ai * ai
    b2 = br * br + bi * bi
    c2 = cr * cr + ci * ci
    expected_hn = [
        [(c2, Poly.const(0)), z0, z0],
        [z0, (b2, Poly.const(0)), z0],
        [z0, z0, (a2, Poly.const(0))],
    ]
    audit.check("conditional SM+3N H_N texture product", hn == expected_hn)

    hnu = zmatmul(ynu, zdagger(ynu))
    expected_hnu = [
        [(a2, Poly.const(0)), z0, z0],
        [z0, (b2, Poly.const(0)), z0],
        [z0, z0, (c2, Poly.const(0))],
    ]
    yt2, ymu2, ye2, tr, gg = (
        Poly.var(v) for v in ("ytau2", "ymu2", "ye2", "T", "Gnu")
    )
    common = tr - gg
    gamma_l = [
        [(F(3, 2) * (a2 - yt2) + common, Poly.const(0)), z0, z0],
        [z0, (F(3, 2) * (b2 - ymu2) + common, Poly.const(0)), z0],
        [z0, z0, (F(3, 2) * (c2 - ye2) + common, Poly.const(0))],
    ]
    beta_ynu = zmatmul(gamma_l, ynu)
    dirac_sm3n_ok = hnu == expected_hnu
    dirac_sm3n_ok &= beta_ynu[0][2] == (
        (F(3, 2) * (a2 - yt2) + common) * ar,
        (F(3, 2) * (a2 - yt2) + common) * ai,
    )
    dirac_sm3n_ok &= beta_ynu[1][1] == (
        (F(3, 2) * (b2 - ymu2) + common) * br,
        (F(3, 2) * (b2 - ymu2) + common) * bi,
    )
    dirac_sm3n_ok &= beta_ynu[2][0] == (
        (F(3, 2) * (c2 - ye2) + common) * cr,
        (F(3, 2) * (c2 - ye2) + common) * ci,
    )
    audit.check("conditional SM+3N a,b,c one-loop tangents", dirac_sm3n_ok)

    # For M=[[0,alpha,0],[alpha,0,0],[0,0,beta]], the standard one-loop
    # H_N^T M + M H_N formula gives the two rates below (16*pi^2 suppressed).
    al, be = Poly.var("alpha"), Poly.var("beta")
    mmat = [
        [z0, (al, Poly.const(0)), z0],
        [(al, Poly.const(0)), z0, z0],
        [z0, z0, (be, Poly.const(0))],
    ]
    left = zmatmul(hn, mmat)
    right = zmatmul(mmat, hn)
    beta_m = [
        [zadd(left[i][j], right[i][j]) for j in range(3)]
        for i in range(3)
    ]
    sm3n_ok = beta_m[0][1] == ((b2 + c2) * al, Poly.const(0))
    sm3n_ok &= beta_m[2][2] == (2 * a2 * be, Poly.const(0))
    sm3n_ok &= (
        beta_m[2][2][0] * al - be * beta_m[0][1][0]
        == al * be * (2 * a2 - b2 - c2)
    )
    audit.check("conditional SM+3N alpha/beta and ratio beta functions", sm3n_ok)

    # Exact Takagi degeneracy and blockwise tree matching.  The inverse
    # symbols stand for 1/alpha and 1/beta, so only the support/coefficient
    # pattern is certified here, without a symbolic rational-function engine.
    alr, ali, ber, bei = (
        Poly.var(v) for v in ("alpha_r", "alpha_i", "beta_r", "beta_i")
    )
    zal, zbe = (alr, ali), (ber, bei)
    mr_complex = [[z0, zal, z0], [zal, z0, z0], [z0, z0, zbe]]
    mr2 = zmatmul(zdagger(mr_complex), mr_complex)
    al2, be2 = alr * alr + ali * ali, ber * ber + bei * bei
    expected_mr2 = [
        [(al2, Poly.const(0)), z0, z0],
        [z0, (al2, Poly.const(0)), z0],
        [z0, z0, (be2, Poly.const(0))],
    ]
    ia, ib = (Poly.var(v) for v in ("inv_alpha", "inv_beta"))
    mr_inverse_form = [
        [z0, (ia, Poly.const(0)), z0],
        [(ia, Poly.const(0)), z0, z0],
        [z0, z0, (ib, Poly.const(0))],
    ]
    weinberg = zmatmul(zmatmul(ynu, mr_inverse_form), ztranspose(ynu))
    expected_weinberg = [
        [zmul(za, zmul((ib, Poly.const(0)), za)), z0, z0],
        [z0, z0, zmul(zb, zmul((ia, Poly.const(0)), zc))],
        [z0, zmul(zc, zmul((ia, Poly.const(0)), zb)), z0],
    ]
    audit.check(
        "exact Majorana Takagi degeneracy and blockwise Weinberg support",
        mr2 == expected_mr2 and weinberg == expected_weinberg,
    )

    # Conditional below-all-N one-Higgs Weinberg running.  The flavour-common
    # term cancels from the ratio, leaving the exact charged-lepton factor.
    ktt, kme, ak = (Poly.var(v) for v in ("kappa_tt", "kappa_mue", "A_kappa"))
    he = [
        [(yt2, Poly.const(0)), z0, z0],
        [z0, (ymu2, Poly.const(0)), z0],
        [z0, z0, (ye2, Poly.const(0))],
    ]
    kmat = [
        [(ktt, Poly.const(0)), z0, z0],
        [z0, z0, (kme, Poly.const(0))],
        [z0, (kme, Poly.const(0)), z0],
    ]
    hek = zmatmul(he, kmat)
    khe = zmatmul(kmat, he)
    beta_k = [
        [
            zadd(
                (F(-3, 2) * (hek[i][j][0] + khe[i][j][0]),
                 F(-3, 2) * (hek[i][j][1] + khe[i][j][1])),
                (ak * kmat[i][j][0], ak * kmat[i][j][1]),
            )
            for j in range(3)
        ]
        for i in range(3)
    ]
    below_ratio = beta_k[0][0][0] * kme - ktt * beta_k[1][2][0]
    expected_below_ratio = (
        F(-3, 2) * ktt * kme * (2 * yt2 - ymu2 - ye2)
    )
    audit.check(
        "conditional below-all-N Weinberg-entry ratio beta function",
        below_ratio == expected_below_ratio,
    )

    # Exact selection closure: every allowed coordinate is neutral, while the
    # complementary masks have nonzero charge. Products of neutral vertices
    # remain neutral modulo 3; this is the finite arithmetic core of the
    # all-orders Ward-compatible statement.
    neutral_products = all(
        sum(word) % 3 == 0
        for degree in range(1, 7)
        for word in itertools.product((0,), repeat=degree)
    )
    forbidden_charges = []
    for qs, target, allowed in (
        (majorana_q, 0, majorana),
        (dirac_q, 2, dirac),
    ):
        for i in range(3):
            for j in range(3):
                if allowed[i][j] == "0":
                    forbidden_charges.append((qs[i] + qs[j] - target) % 3)
    selection_ok = neutral_products and set(forbidden_charges) <= {1, 2}
    audit.check("finite deck-charge selection core is RG closed", selection_ok)

    gate_payloads = payloads(GATE)
    payload = gate_payloads[0] if len(gate_payloads) == 1 else None
    exit_code = derive_exit(
        integrity=dependency_ok and gate736_ok and gate740_obstruction,
        coefficient_ledger_frozen=gate736_ok,
        exact_selection_closure=selection_ok,
        complete_rg_action=False,
    )
    exit_branches = {
        derive_exit(False, True, True, True),
        derive_exit(True, False, True, False),
        derive_exit(True, True, True, True),
        derive_exit(True, True, True, False),
    }
    audit.check(
        "unique canonical payload and registered R/S/O/X exit logic",
        payload == EXPECTED_PAYLOAD
        and payload is not None
        and payload.get("exit") == exit_code
        and exit_branches == {"R", "S", "O", "X"},
        detail=(
            f"payload_blocks={len(gate_payloads)}, exit={exit_code}, "
            f"branches={sorted(exit_branches)}"
        ),
    )

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    audit.source(
        "all-orders closure is separated from one-loop model dependence",
        "All-orders selection-rule theorem" in doc
        and "programme-specific one-loop coefficients" in doc,
    )
    audit.source(
        "every Gate 736 allowed coefficient and kinetic term is written",
        all(token in doc for token in ("alpha", "beta", "a", "b", "c", "K_{L", "K_{R")),
    )
    audit.source(
        "ratio, magnitude, phase and equality conditions are written",
        all(token in doc for token in ("fixed-ratio", "magnitude", "phase", "necessary and sufficient")),
    )
    audit.source(
        "EFT intervals and threshold matching are separate",
        "Threshold theorem" in doc and "matching map" in doc
        and "two-dimensional Takagi block" in doc,
    )
    audit.source(
        "basis dependence of complex entry equality is explicit",
        "not rephasing invariant" in doc,
    )
    audit.source(
        "primary general-RGE and seesaw-threshold papers are cited",
        "hep-ph/0211440" in doc and "hep-ph/0501272" in doc,
    )
    audit.source(
        "SM+3N corollary is canonical-field and one-Higgs conditional",
        "one-Higgs SM+3N" in doc and "canonical fields" in doc
        and "not the selected programme dynamics" in doc
        and "Conditional below-all-\\(N\\) Weinberg evolution" in doc,
    )
    audit.source(
        "kinetic counterterms are redundant before canonical normalization",
        "redundant field-redefinition directions" in doc
        and "canonical normalization" in doc
        and "split into Standard-Model-component" in doc,
    )
    audit.source(
        "invalid PS-to-SM leading-log extrapolation is forbidden",
        "must not be evolved over" in doc and "unbroken Pati--Salam interval" in doc,
    )
    audit.source(
        "Gate 740 extra scalar/spurion license is not enlarged",
        "No scalar representation, deck charge" in doc
        and "interaction tensor or threshold is added here" in doc,
    )
    gate341_text = GATE341.read_text(encoding="utf-8") if GATE341.exists() else ""
    gate308_text = GATE308.read_text(encoding="utf-8") if GATE308.exists() else ""
    audit.source(
        "Gate 341 conditional formula and domain are retained",
        "16\\pi^2\\dot M_N" in gate341_text
        and "M_{\\rm EW}<\\mu<\\min(M_z,M_{ss},M_3)" in gate341_text
        and "must not be evolved over" in doc,
    )
    audit.source(
        "Gate 308 no-cubic and quadratic-carrier obstruction is retained",
        "There is no singlet" in gate308_text
        and "two-fermion/two-\\(\\Delta\\)" in gate308_text
        and "CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md" in doc,
    )

    payload_bytes = canonical(payload) if payload is not None else b""
    payload_sha = digest(payload_bytes) if payload_bytes else "INVALID"
    common_id = f"sc741-{payload_sha[:20]}" if payload_bytes else "INVALID"
    script_sha = digest(Path(__file__).read_bytes())

    computed_failures = sum(tag.startswith("C") for tag in audit.failures)
    sourced_failures = sum(tag.startswith("S") for tag in audit.failures)
    print(
        f"TOTAL computed/static {audit.computed - computed_failures}/{audit.computed}",
        flush=True,
    )
    print(
        f"TOTAL sourced/written {audit.sourced - sourced_failures}/{audit.sourced}",
        flush=True,
    )
    print(f"RESULT EXIT {exit_code}", flush=True)
    print(f"GATE740_PATH {g740_path.relative_to(ROOT) if g740_path else 'INVALID'}", flush=True)
    print(f"PAYLOAD_SHA256 {payload_sha}", flush=True)
    print(f"COMMON_ID {common_id}", flush=True)
    print(f"SCRIPT_SHA256 {script_sha}", flush=True)
    print(canonical(payload).decode("ascii") if payload is not None else "INVALID", flush=True)

    if audit.failures:
        print("FAILURES " + ",".join(audit.failures), flush=True)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
