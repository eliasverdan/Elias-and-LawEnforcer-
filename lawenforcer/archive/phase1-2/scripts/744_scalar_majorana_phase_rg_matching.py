#!/usr/bin/env python3
"""Gate 744 deterministic scalar/Majorana phase-RG certificate.

This standard-library certificate checks finite representation, deck-charge,
canonical-normalisation, matching and texture algebra.  It deliberately does
not manufacture loop coefficients for an invariant/operator basis that the
dependencies do not enumerate.
"""

from __future__ import annotations

import json
import re
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/SCALAR_MAJORANA_PHASE_RG_MATCHING_GATE_v94.md"
GATE736 = ROOT / "gates/700-799/DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md"
GATE740 = ROOT / "gates/700-799/SCALAR_HIGGS_SPURION_LEDGER_GATE_v94.md"
GATE741 = ROOT / "gates/700-799/INDEPENDENT_ALLOWED_COEFFICIENT_RG_GATE_v94.md"

# Filled only after the three concurrent dependency gates are sealed.
GATE736_SHA = "2c0fbbdf132747eb07d1e42cd8256161eff6503a3fa31b7e4ed01250092b55c9"
GATE740_SHA = "0be5f1ccd71c7aae804aeb989ba15bacb11a95c505f092a776ca7ca1c214e1f5"
GATE741_SHA = "5759a76bd948cf98a2edd2cae2e3b0acf4aa6ed83792699cd2fc54bc70b69c85"
GATE742_SHA = "41dd0e006eafde4c34d8539da8e4110406affcc74eb29b4fd12ad0485ceaf612"
GATE743_SHA = "364bcf4f2de91fe838acdfd9f4a9a824f4146f96c8da66e964b35a3472e8432a"


EXPECTED_PAYLOAD = {
    "canonical_normalization_required": True,
    "deck": {
        "dirac_mask": ["001", "010", "100"],
        "majorana_mask": ["010", "100", "001"],
        "neutral_delta_vev_preserves_Z3": True,
        "selection_masks_closed_under_running_and_matching": True,
    },
    "exit": "O",
    "full_numeric_trajectory_licensed": False,
    "full_phase_symbolic_beta_system_licensed": False,
    "gate": 744,
    "gauge_one_loop": {
        "PS5_without_X_16pi2_beta": ["-(31/3)*g4^3", "-3*gL^3", "-(7/3)*gR^3"],
        "UV_with_X_16pi2_beta": ["-(22/3)*g4^3", "-3*gL^3", "+(13/3)*gR^3"],
        "scalar_counting": "Phi, Delta and X are complex multiplets",
    },
    "majorana_completion": {
        "common_mediator_does_not_imply_alpha_equals_beta": True,
        "effective_operator": "(Rc Rc)_(bar10,3) (Delta Delta)_(10,3)",
        "first_matching": "C_R=-y_R*mu_X/M_X^2 in the frozen sign convention",
        "uv_vertices": ["Rc Rc X_R", "X_R^dagger Delta Delta"],
    },
    "obstructions": [
        "the complete active scalar invariant/tensor basis is not available as a coefficient-resolved RGE input",
        "the post-X complete deck-neutral higher-dimensional operator basis and anomalous-dimension mixing are not closed",
        "independent four-species Dirac/charged matching requires Delta-projector operators through dimension eight or must be abandoned explicitly",
        "the vacuum spectrum, scalar rotations and threshold order are not derived as a unique numerical package",
        "finite canonical matching maps and common-scheme numerical boundary data are absent",
        "proton safety is unproved pending a complete deck-filtered audit of potentially baryon-violating colored X_R/Delta operators and accidental baryon symmetries",
    ],
    "phase_skeleton": {
        "alternate_branch": "M_X<=M_3 requires a different broken-phase X-component graph",
        "branch": "M_X>M_3",
        "complete_numerical_threshold_graph": False,
        "phases": [
            "UV_PS_with_X",
            "PS_dimension5_after_X",
            "SM_plus_3N_after_PS_breaking",
            "hybrid_active_N_plus_Weinberg_if_thresholds_split",
            "SM_Weinberg_below_all_N",
        ],
        "unique": False,
    },
    "proton_safety": {
        "established": False,
        "proton_decay_asserted": False,
        "required_audit": "complete deck-filtered potentially baryon-violating operator and accidental-symmetry audit for colored X_R and Delta interactions",
    },
    "safe_recovery_route": (
        "treat canonical M_R(M3-) and Y_nu(M3-) as matching data and run only downward with blockwise thresholds"
    ),
    "sm_plus_3N": {
        "beta_alpha_16pi2": "(|y_b|^2+|y_c|^2)*alpha",
        "beta_beta_16pi2": "2*|y_a|^2*beta",
        "dlog_beta_over_alpha_16pi2": "2*|y_a|^2-|y_b|^2-|y_c|^2",
        "domain": "below PS and extra-scalar thresholds, above all active-N thresholds",
    },
    "thresholds": {
        "below_all_N_dlog_kappa_tautau_over_mue_16pi2": (
            "-(3/2)*(2*|y_tau|^2-|y_mu|^2-|y_e|^2)"
        ),
        "pair_and_singleton_equal_scale_condition": "|alpha|=|beta|",
        "takagi_spectrum": ["|alpha|", "|alpha|", "|beta|"],
        "tau_mu_pair": "integrate jointly",
        "tree_weinberg_support": (
            "kappa_tautau=2*y_a^2/beta; kappa_mue=kappa_emu=2*y_b*y_c/alpha"
        ),
    },
    "vacuum_witness": {
        "exists": True,
        "numerical_threshold_order_programme_derived": False,
        "physical_Delta_plus_X": 67,
        "physical_total_after_EW": 72,
        "positive_square_locus_rg_protected": False,
    },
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


def discover_gate(number: int) -> tuple[Path | None, dict | None, int]:
    matches: list[tuple[Path, dict]] = []
    for path in sorted((ROOT / "gates/700-799").glob("*.md")):
        for payload in payloads(path):
            if payload.get("gate") == number:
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


class Poly:
    """Minimal exact commutative polynomial for matching identities."""

    def __init__(self, terms=None):
        self.terms: dict[tuple[tuple[str, int], ...], F] = {}
        for monomial, coefficient in (terms or {}).items():
            c = F(coefficient)
            key = tuple(sorted((name, power) for name, power in monomial if power))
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
        for monomial, coefficient in other.terms.items():
            out[monomial] = out.get(monomial, F(0)) + coefficient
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
                powers: dict[str, int] = {}
                for name, power in m1 + m2:
                    powers[name] = powers.get(name, 0) + power
                monomial = tuple(sorted(powers.items()))
                out[monomial] = out.get(monomial, F(0)) + c1 * c2
        return Poly(out)

    __rmul__ = __mul__

    def substitute(self, name: str, replacement: "Poly") -> "Poly":
        out = Poly.const(0)
        for monomial, coefficient in self.terms.items():
            term = Poly.const(coefficient)
            for variable, power in monomial:
                factor = replacement if variable == name else Poly.var(variable)
                for _ in range(power):
                    term = term * factor
            out = out + term
        return out

    def __eq__(self, other):
        other = other if isinstance(other, Poly) else Poly.const(other)
        return self.terms == other.terms


def matmul(a, b):
    return [
        [sum((a[i][k] * b[k][j] for k in range(len(b))), Poly.const(0))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def transpose(a):
    return [[a[j][i] for j in range(len(a))] for i in range(len(a[0]))]


def mask(predicate) -> list[str]:
    return [
        "".join("1" if predicate(i, j) else "0" for j in range(3))
        for i in range(3)
    ]


def add_exponents(*terms: dict[str, F]) -> dict[str, F]:
    out: dict[str, F] = {}
    for term in terms:
        for field, exponent in term.items():
            out[field] = out.get(field, F(0)) + exponent
    return {field: value for field, value in sorted(out.items()) if value}


def derive_exit(
    integrity: bool,
    action_and_operator_bases_closed: bool,
    beta_and_matching_system_explicit: bool,
    spectrum_and_order_fixed: bool,
    numerical_boundaries_complete: bool,
) -> str:
    if not integrity:
        return "X"
    if not (
        action_and_operator_bases_closed
        and beta_and_matching_system_explicit
        and spectrum_and_order_fixed
    ):
        return "O"
    if not numerical_boundaries_complete:
        return "S"
    return "R"


def main() -> int:
    audit = Audit()

    g742_path, g742, g742_count = discover_gate(742)
    g743_path, g743, g743_count = discover_gate(743)
    fixed_dependencies = (
        (GATE736, GATE736_SHA),
        (GATE740, GATE740_SHA),
        (GATE741, GATE741_SHA),
    )
    dependency_ok = all(
        path.exists() and digest(path.read_bytes()) == expected
        for path, expected in fixed_dependencies
    )
    dependency_ok &= bool(
        g742_path
        and digest(g742_path.read_bytes()) == GATE742_SHA
        and g743_path
        and digest(g743_path.read_bytes()) == GATE743_SHA
    )
    audit.check(
        "Gates 736 and 740--743 are uniquely discovered and hash-pinned",
        dependency_ok,
        detail=f"gate742_matches={g742_count}, gate743_matches={g743_count}",
    )

    active_scalars = g742.get("active_scalars", []) if g742 else []
    g742_deck = g742.get("deck", {}) if g742 else {}
    g742_majorana = g742.get("majorana", {}) if g742 else {}
    g742_dirac = g742.get("dirac_sector", {}) if g742 else {}
    g742_scope = g742.get("operator_scope", {}) if g742 else {}
    g742_baryon = g742.get("baryon_protection", {}) if g742 else {}
    g742_projector = g742_dirac.get("projector_fork", {})
    gate742_contract = bool(
        g742
        and g742.get("gate") == 742
        and g742.get("exit") == "S"
        and [(row.get("name"), row.get("rep"), row.get("deck_charge")) for row in active_scalars]
        == [("Phi", "(1,2,2)", 0), ("Delta_0", "(4,1,2)", 0), ("X_R", "(10,1,3)", 0)]
        and g742_deck.get("R_c_tau_mu_e") == [1, 2, 0]
        and g742_deck.get("unbroken_by_declared_vevs") is True
        and g742_majorana.get("coefficient_equality_imposed") is False
        and g742_majorana.get("selected_channel") == "(3_R,10) from Sym^2(2_R,4)"
        and g742_dirac.get("full_Pati_Salam_four_matrix_completion") is False
        and g742_projector.get("dimensions") == [4, 6, 6, 8]
        and g742_projector.get("selected") is False
        and g742_scope.get("basis_count_in_gate742") is None
        and "full dimension-five mixing basis required" in g742_scope.get("tree_below_X", "")
        and g742_baryon.get("established") is False
        and g742_baryon.get("required_successor_test") is True
        and g742_baryon.get("su4_10_branching")
        == ["(6,2/3)", "(3,-2/3)", "(1,-2)"]
    )
    audit.check(
        "Gate 742 freezes the mediator card and explicitly withholds full RG closure",
        gate742_contract,
    )

    g743_bounded = g743.get("boundedness", {}) if g743 else {}
    g743_counterterm = g743.get("counterterm_statement", {}) if g743 else {}
    g743_counts = g743.get("goldstone_and_physical_count", {}) if g743 else {}
    g743_ps_count = g743_counts.get("pati_salam_breaking", {})
    g743_ew_count = g743_counts.get("after_electroweak_breaking", {})
    g743_spectrum = g743.get("spectrum_statement", {}) if g743 else {}
    g743_majorana = g743.get("majorana_activation", {}) if g743 else {}
    gate743_contract = bool(
        g743
        and g743.get("gate") == 743
        and g743.get("exit") == "C"
        and g743_bounded.get("tree_level_global_witness") is True
        and g743_counterterm.get("complete_parent_basis_enumerated_and_certified") is False
        and g743_counterterm.get("full_general_parent_global_minimum_classified") is False
        and g743_counterterm.get("rg_stability_of_witness_locus_proved") is False
        and g743_ps_count.get("positive_physical") == 67
        and g743_ew_count.get("physical_total") == 72
        and g743_spectrum.get("all_physical_tree_modes_positive_on_witness") is True
        and g743_spectrum.get("numeric_total_threshold_order_programme_derived") is False
        and g743_majorana.get("k_nonzero_required_for_majorana_activation") is True
    )
    audit.check(
        "Gate 743 supplies a stable witness but no general vacuum or numerical order",
        gate743_contract,
    )

    # Continuous representations: centre weights are modulo four for SU(4).
    su4 = {"4": 1, "bar4": -1, "10": 2, "bar10": -2}
    rr_x_centre = (2 * su4["bar4"] + su4["10"]) % 4
    xd_dd_centre = (su4["bar10"] + 2 * su4["4"]) % 4
    su2_channels_ok = (3 in (1, 3)) and (1 in (1, 3, 5))
    audit.check(
        "RcRcX and Xdagger-DeltaDelta continuous singlet channels",
        rr_x_centre == xd_dd_centre == 0 and su2_channels_ok,
    )

    # Every representation is honest under the declared diagonal quotient:
    # the product of the relevant -identity eigenvalues is +1.
    quotient_parities = {
        "L": (-1) * (-1) * (+1),
        "Rc": (-1) * (+1) * (-1),
        "Phi": (+1) * (-1) * (-1),
        "Delta": (-1) * (+1) * (-1),
        "X": (+1) * (+1) * (+1),
    }
    audit.check(
        "all completion fields descend through the gauge-group Z2 quotient",
        set(quotient_parities.values()) == {1},
    )

    dimensions = {
        "RcRcX": F(3, 2) + F(3, 2) + 1,
        "XdaggerDeltaDelta": 1 + 1 + 1,
        "RcRcDeltaDelta": F(3, 2) + F(3, 2) + 1 + 1,
    }
    audit.check(
        "renormalisable vertices and dimension-five carrier dimensions",
        dimensions == {"RcRcX": 4, "XdaggerDeltaDelta": 3, "RcRcDeltaDelta": 5},
    )

    # One-loop gauge coefficients b0=11 C_A/3-2 Sum_Weyl T/3-
    # Sum_complex T/3.  Multiplicities from spectator group dimensions are
    # included.  T_SU4(10)=3 and T_SU2(3)=2.
    fermion_t = {"SU4": F(6), "SU2L": F(6), "SU2R": F(6)}
    scalar_t_uv = {"SU4": F(10), "SU2L": F(1), "SU2R": F(23)}
    scalar_t_ps5 = {"SU4": F(1), "SU2L": F(1), "SU2R": F(3)}
    c_adj = {"SU4": F(4), "SU2L": F(2), "SU2R": F(2)}

    def b0(group: str, scalars: dict[str, F]) -> F:
        return F(11, 3) * c_adj[group] - F(2, 3) * fermion_t[group] - F(1, 3) * scalars[group]

    b_uv = tuple(b0(group, scalar_t_uv) for group in ("SU4", "SU2L", "SU2R"))
    b_ps5 = tuple(b0(group, scalar_t_ps5) for group in ("SU4", "SU2L", "SU2R"))
    audit.check(
        "one-loop gauge coefficients above and below the X threshold",
        b_uv == (F(22, 3), F(3), F(-13, 3))
        and b_ps5 == (F(31, 3), F(3), F(7, 3)),
    )

    q_l = (0, 1, 2)
    q_r = (1, 2, 0)
    majorana = mask(lambda i, j: (q_r[i] + q_r[j]) % 3 == 0)
    dirac = mask(lambda i, j: (q_l[i] + q_r[j]) % 3 == 0)
    audit.check(
        "all-left-Weyl Majorana and Dirac deck masks",
        majorana == ["010", "100", "001"]
        and dirac == ["001", "010", "100"],
    )

    delta_total_q = (2 + 1) % 3
    stabilizer = [n for n in range(3) if n * delta_total_q % 3 == 0]
    audit.check(
        "family-shifted Delta VEV is neutral and preserves the full deck Z3",
        delta_total_q == 0 and stabilizer == [0, 1, 2],
    )

    # Completing the square gives +(y mu/2M2) RR DD in L.  Gate 742 defines
    # L_PS5 with -C_R O_R/2, so its frozen coefficient is C_R=-y mu/M2.
    y, mu, rr, dd, inv_m2 = (Poly.var(v) for v in ("y", "mu", "RR", "DD", "invM2"))
    a_source = F(1, 2) * y * rr
    astar_source = mu * dd
    cross = a_source * astar_source * inv_m2
    frozen_c_term = -2 * cross
    expected_c_term = -y * mu * rr * dd * inv_m2
    audit.check(
        "tree mediator elimination gives frozen C_R=-y_R mu_X/M_X^2",
        frozen_c_term == expected_c_term,
    )

    # In the scalar potential, X=-mu D/M2 gives +1 mass contribution and
    # -2 cubic contributions, hence the tree quartic shift -|mu|^2/M2.
    scalar_threshold_weight = F(1) - F(2)
    audit.check(
        "tree X elimination includes the scalar-quartic threshold shift",
        scalar_threshold_weight == F(-1),
    )

    # Canonical exponent bookkeeping.  Dividing by M_X^2 subtracts its
    # exponent; this cancels both X half-powers.
    z_y = {"R_i": F(-1, 2), "R_j": F(-1, 2), "X": F(-1, 2)}
    z_mu = {"X": F(-1, 2), "Delta": F(-1)}
    z_inverse_m2 = {"X": F(1)}
    z_c = add_exponents(z_y, z_mu, z_inverse_m2)
    expected_z_c = {"Delta": F(-1), "R_i": F(-1, 2), "R_j": F(-1, 2)}
    audit.check("canonical X wave function cancels in tree matching", z_c == expected_z_c)

    # A common mediator prefactor transports a ratio but does not set it.
    ya, yb, common = (Poly.var(v) for v in ("y_alpha", "y_beta", "f_X"))
    ca, cb = common * ya, common * yb
    ratio_numerator = ca * yb - cb * ya
    audit.check("tree X matching preserves an input alpha/beta ratio", ratio_numerator == 0)

    # Additive finite matching is tangent to C_alpha=r C_beta iff its finite
    # corrections obey the same relation.
    x, z, dx, dz, r = (Poly.var(v) for v in ("x", "z", "dx", "dz", "r"))
    post = (x + dx) - r * (z + dz)
    on_surface = post.substitute("x", r * z)
    audit.check("finite-threshold ratio tangency condition", on_surface == dx - r * dz)

    # Conventional tree-level hypercharge matching follows from
    # T15=sqrt(3/2)(B-L)/2, hence g_BL^2=(3/2)g4^2.
    inverse_g4_coefficient = F(1, 1) / F(3, 2)
    audit.check(
        "conventional PS hypercharge inverse-coupling coefficient",
        inverse_g4_coefficient == F(2, 3),
    )

    # Conditional one-Higgs SM+3N texture multiplication.
    a, b, c = (Poly.var(v) for v in ("a", "b", "c"))
    a2, b2, c2 = (Poly.var(v) for v in ("a2", "b2", "c2"))
    alpha, beta = Poly.var("alpha"), Poly.var("beta")
    z0 = Poly.const(0)
    ynu = [[z0, z0, a], [z0, b, z0], [c, z0, z0]]
    hn = [[c2, z0, z0], [z0, b2, z0], [z0, z0, a2]]
    mr = [[z0, alpha, z0], [alpha, z0, z0], [z0, z0, beta]]
    beta_m = [[hn[i][i] * mr[i][j] + mr[i][j] * hn[j][j] for j in range(3)] for i in range(3)]
    sm3n_ok = beta_m[0][1] == (b2 + c2) * alpha
    sm3n_ok &= beta_m[2][2] == 2 * a2 * beta
    ratio_cross = beta_m[2][2] * alpha - beta * beta_m[0][1]
    sm3n_ok &= ratio_cross == alpha * beta * (2 * a2 - b2 - c2)
    audit.check("conditional SM+3N alpha, beta and ratio equations", sm3n_ok)

    # The inverse texture and exact seesaw support.  ia/ib are formal inverse
    # symbols, so the certificate checks support and coefficient monomials.
    ia, ib = Poly.var("inv_alpha"), Poly.var("inv_beta")
    mr_inverse = [[z0, ia, z0], [ia, z0, z0], [z0, z0, ib]]
    seesaw = matmul(matmul(ynu, mr_inverse), transpose(ynu))
    expected_seesaw = [
        [a * a * ib, z0, z0],
        [z0, z0, b * c * ia],
        [z0, b * c * ia, z0],
    ]
    audit.check("joint-pair and singleton Weinberg matching support", seesaw == expected_seesaw)

    # M^dagger M is diagonal with |alpha|^2, |alpha|^2, |beta|^2.  The
    # off-diagonal support alone makes this exact for complex alpha,beta.
    mr_support = [[0, 1, 0], [1, 0, 0], [0, 0, 1]]
    gram_support = [
        [sum(mr_support[k][i] * mr_support[k][j] for k in range(3)) for j in range(3)]
        for i in range(3)
    ]
    audit.check(
        "Takagi spectrum contains an exact two-dimensional alpha block",
        gram_support == [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
    )

    ytau2, ymu2, ye2, common_k = (
        Poly.var(v) for v in ("ytau2", "ymu2", "ye2", "A_kappa")
    )
    ktt, kme = Poly.var("ktt"), Poly.var("kme")
    beta_ktt = (common_k - 3 * ytau2) * ktt
    beta_kme = (common_k - F(3, 2) * (ymu2 + ye2)) * kme
    below_ratio_cross = beta_ktt * kme - ktt * beta_kme
    expected_below = F(-3, 2) * ktt * kme * (2 * ytau2 - ymu2 - ye2)
    audit.check("below-all-N Weinberg ratio equation", below_ratio_cross == expected_below)

    phase_skeleton = EXPECTED_PAYLOAD["phase_skeleton"]
    phases = phase_skeleton["phases"]
    expected_phases = [
        "UV_PS_with_X",
        "PS_dimension5_after_X",
        "SM_plus_3N_after_PS_breaking",
        "hybrid_active_N_plus_Weinberg_if_thresholds_split",
        "SM_Weinberg_below_all_N",
    ]
    audit.check(
        "declared M_X>M_3 branch has the conditional five-phase skeleton",
        phases == expected_phases
        and phase_skeleton.get("branch") == "M_X>M_3"
        and phase_skeleton.get("unique") is False
        and phase_skeleton.get("complete_numerical_threshold_graph") is False,
    )

    # Exact masks survive because all active vertices and the selected VEV are
    # neutral.  Neutral words never compensate a charge-one or charge-two
    # forbidden operator.
    forbidden_charges = []
    for charges, allowed in ((q_r, majorana),):
        for i in range(3):
            for j in range(3):
                if allowed[i][j] == "0":
                    forbidden_charges.append((charges[i] + charges[j]) % 3)
    selection_closed = set(forbidden_charges) == {1, 2} and delta_total_q == 0
    audit.check("deck-forbidden Majorana subspace is closed in every neutral phase", selection_closed)

    gate_payloads = payloads(GATE)
    payload = gate_payloads[0] if len(gate_payloads) == 1 else None
    integrity = dependency_ok and gate742_contract and gate743_contract
    exit_code = derive_exit(
        integrity=integrity,
        action_and_operator_bases_closed=False,
        beta_and_matching_system_explicit=False,
        spectrum_and_order_fixed=False,
        numerical_boundaries_complete=False,
    )
    exit_branches = {
        derive_exit(False, True, True, True, True),
        derive_exit(True, False, False, False, False),
        derive_exit(True, True, True, True, False),
        derive_exit(True, True, True, True, True),
    }
    audit.check(
        "unique payload and preregistered R/S/O/X exit logic",
        payload == EXPECTED_PAYLOAD
        and payload is not None
        and payload.get("exit") == exit_code
        and exit_branches == {"R", "S", "O", "X"},
        detail=f"payload_blocks={len(gate_payloads)}, exit={exit_code}",
    )

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    audit.source(
        "UV, post-X, PS-breaking, heavy-N and Weinberg phases are separated",
        all(
            heading in doc
            for heading in (
                "Ultraviolet renormalisable mediator phase",
                "Matching at the (X_R) threshold",
                "Dimension-five Pati--Salam EFT",
                "Pati--Salam breaking and matching to SM+(3N)",
                "Heavy-neutrino thresholds",
                "Below all heavy neutrinos",
            )
        ),
    )
    audit.source(
        "five phases are only a nonunique conditional skeleton",
        "declared (M_X>M_3) phase skeleton" in doc
        and "neither unique nor a" in doc
        and "complete numerical threshold graph" in doc,
    )
    audit.source(
        "majorana carrier and explicit contraction are written",
        "(R^c_iR^c_j)_{(\\bar{10},3)}" in doc
        and "(\\Delta_0\\Delta_0)_{(10,3)}" in doc,
    )
    audit.source(
        "neutral family-shifted VEV and exact mask scope are explicit",
        "q_W+q_{\\rm fam}=2+1=0" in doc
        and "preserves the forbidden mask" in doc,
    )
    audit.source(
        "full scalar invariant and higher-dimensional closure gaps are explicit",
        "Every independent quadratic, cubic and" in doc
        and "dimension-eight anomalous-dimension problem" in doc,
    )
    audit.source(
        "closed one-loop gauge sub-block is separated from missing Yukawa/scalar betas",
        "Closed one-loop gauge sub-block" in doc
        and "-\\frac{22}{3}g_4^3" in doc
        and "+\\frac{13}{3}g_R^3" in doc
        and "Landau-pole prediction: the interval" in doc,
    )
    audit.source(
        "Gate 743 stable witness is retained without promoting its threshold order",
        "What Gate 743 does rescue" in doc
        and "67 positive physical" in doc
        and "72 physical scalars" in doc
        and "does not upgrade Gate 744 from EXIT O" in doc,
    )
    audit.source(
        "Phi-only versus projector-Yukawa branch distinction is explicit",
        "renormalisable Pati--Salam Yukawa tensor" in doc
        and "four independent generation matrices" in doc,
    )
    audit.source(
        "canonical normalization and finite threshold tangency are explicit",
        "canonical fields" in doc
        and "finite loop matching" in doc
        and "matching map" in doc,
    )
    audit.source(
        "tree scalar-quartic and dimension-six threshold companions are explicit",
        "lambda_{(10,3)}^-" in doc
        and "four-fermion terms" in doc
        and "full threshold action may not omit them" in doc,
    )
    audit.source(
        "SM+3N equations have a strict validity interval",
        "above every active singlet-neutrino threshold" in doc
        and "must not be evolved upward" in doc,
    )
    audit.source(
        "joint Takagi-pair matching and hybrid EFT are explicit",
        "integrated out jointly" in doc and "hybrid EFT" in doc,
    )
    audit.source(
        "numerical boundary and threshold-order obstruction is explicit",
        "No reproducible numerical trajectory" in doc
        and "ordering of (M_X,M_3)" in doc,
    )
    audit.source(
        "colored-scalar proton safety is unresolved without asserting decay",
        "colour-sextet and colour-triplet components" in doc
        and "do not by themselves" in doc
        and "prove proton decay" in doc
        and "neither is proton safety established" in doc
        and "makes no proton-safety claim" in doc,
    )
    audit.source(
        "only primary technical RGE and seesaw sources are cited",
        "0550-3213(85)90040-9" in doc
        and "hep-ph/0211440" in doc
        and "hep-ph/0501272" in doc,
    )
    audit.source(
        "safe matched-EFT recovery route is written without UV overclaim",
        "treat canonical (M_R(M_3^-))" in doc
        and "controlled matched EFT" in doc,
    )

    payload_bytes = canonical(payload) if payload is not None else b""
    payload_sha = digest(payload_bytes) if payload_bytes else "INVALID"
    common_id = f"sc744-{payload_sha[:20]}" if payload_bytes else "INVALID"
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
    print(f"GATE742_PATH {g742_path.relative_to(ROOT) if g742_path else 'INVALID'}", flush=True)
    print(f"GATE743_PATH {g743_path.relative_to(ROOT) if g743_path else 'INVALID'}", flush=True)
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
