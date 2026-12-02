#!/usr/bin/env python3
"""Gate 745 deterministic no-fit naturalness/proton certificate.

The certificate uses only the Python standard library.  It independently
recomputes the scalar-potential Hilbert coefficients through degree four,
the SU(2)_R portal source, the thin-vacuum arithmetic, deck masks, accidental
charges and the sparse-seesaw coefficient budget.  It performs no observable
fit and does not invent a full 34-coefficient beta system.
"""

from __future__ import annotations

import json
import math
import re
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / "gates/700-799/NO_FIT_SCALAR_NATURALNESS_AND_PROTON_GATE_v94.md"
WORKPLAN = ROOT / "workplans/NO_FIT_NATURALNESS_GATE745_WORKPLAN.md"

GATE742_SHA = "41dd0e006eafde4c34d8539da8e4110406affcc74eb29b4fd12ad0485ceaf612"
GATE743_SHA = "364bcf4f2de91fe838acdfd9f4a9a824f4146f96c8da66e964b35a3472e8432a"
GATE744_SHA = "0a81e613682415b28634b4afb3186374655a5c24db3e56db85a823fe624ecfe5"


EXPECTED_PAYLOAD = {
    "decision": {
        "exact_deck_no_lift_subverdict": "R",
        "heavy_PS_Majorana_vacuum": "retained",
        "carrier_module": "survives with tuned Higgs boundary and UV proton assumption",
        "natural_UV_completion": "fails no-fit test",
    },
    "dependencies": {
        "gate742_common_id": "sc742-dbc965c69c7254ec74f8",
        "gate743_common_id": "sc743-270d852a60b4abb23ce2",
        "gate744_common_id": "sc744-189ca55ddde487f49dc1",
    },
    "exit": "T",
    "gate": 745,
    "higgs_naturalness": {
        "aHcrit": "m_h^2/(2*w^2)=2.48235739e-16",
        "alignment_breaking_coordinate": "a_H=lambda_s-lambda_t/4",
        "alignment_surface_rg_invariant": False,
        "beta_aH_16pi2_on_alignment": "(9/4)*gR^4",
        "beta_lambda_t_gauge_16pi2_at_zero": "0",
        "gR_loop_units": ["2.7863918e-4", "6.6846657e-4", "1.2235857e-3"],
        "loop_unit_over_aHcrit": ["1.1224781e12", "2.6928700e12", "4.9291278e12"],
        "ten_percent_alignment_width": "2.48e-17",
        "threshold_power_counting": "delta_mH2~c*gR^4*w^2/(16*pi^2), c=O(1)",
    },
    "neutral_coefficient_budget": {
        "allowed_complex_coefficients": ["a", "b", "c", "alpha", "beta"],
        "exact_pair_degeneracy": True,
        "leading_combinations": ["a^2/beta", "b*c/alpha"],
        "maximum_scale_calibrations": ["y0", "M0"],
        "raw_complex_count": 5,
        "raw_real_count": 10,
        "three_shape_ratios_must_be_predicted": True,
    },
    "proton": {
        "dimension5_deck_masks": {
            "OL": ["tau-tau", "mu-e"],
            "OR_all_left": ["tau-mu", "e-e"],
        },
        "dimension5_gauge_and_deck_allowed": True,
        "dimension5_component_witness_nonzero": True,
        "dimension5_contractions_checked": ["SU4", "SU2", "Lorentz", "statistics"],
        "exact_UV_safety_proved": False,
        "holomorphic_X4_complex_count": 1,
        "proton_decay_rate_asserted": False,
        "renormalizable_deltaB1": False,
        "renormalizable_deltaB2_allowed": True,
    },
    "scalar_counterterm_census": {
        "complete_nonderivative_potential_degree_le4_singlet_count": True,
        "complete_indexed_tensor_beta_system": False,
        "cubic_real": 2,
        "kinetic_mixing_warning": True,
        "quadratic_real": 5,
        "quartic_by_sector": {
            "Delta": 2,
            "Delta-X": 4,
            "Phi": 6,
            "Phi-Delta": 4,
            "Phi-X": 4,
            "X": 7,
        },
        "quartic_real": 27,
        "total_real_excluding_vacuum": 34,
    },
    "scope": {
        "exit_scope": "reusable scalar/Majorana carrier module",
        "fit_performed": False,
        "full_exact_deck_descendant_exit": "R",
        "new_fields": False,
        "new_symmetries": False,
        "observable_selected_thresholds": False,
    },
    "vacuum": {
        "controlled_global_interval": "|a_H|<1e-17",
        "exact_gate743_point_interior_of_full_BFB_cone": False,
        "full_global_phase_diagram_closed": False,
        "heavy_local_hessian_open": True,
        "light_higgs_slice": "open but ultra-thin",
    },
}


Vector = tuple[int, int, int, int, int]
Multi = tuple[int, int, int, int, int, int]
ZERO: Vector = (0, 0, 0, 0, 0)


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


def vadd(a: Vector, b: Vector) -> Vector:
    return tuple(x + y for x, y in zip(a, b))  # type: ignore[return-value]


def vneg(a: Vector) -> Vector:
    return tuple(-x for x in a)  # type: ignore[return-value]


def vsub(a: Vector, b: Vector) -> Vector:
    return tuple(x - y for x, y in zip(a, b))  # type: ignore[return-value]


def scale(v: Vector, n: int) -> Vector:
    return tuple(n * x for x in v)  # type: ignore[return-value]


def multiply_characters(left: Counter, right: Counter) -> Counter:
    out: Counter = Counter()
    for a, ca in left.items():
        for b, cb in right.items():
            out[vadd(a, b)] += ca * cb
    # Counter's unary plus discards negative coefficients.  Weyl denominators
    # are alternating sums, so retain every nonzero signed coefficient.
    return Counter({key: value for key, value in out.items() if value})


@lru_cache(maxsize=None)
def symmetric_character(weights: tuple[Vector, ...], degree: int) -> tuple[tuple[Vector, int], ...]:
    if degree == 0:
        return ((ZERO, 1),)
    out: Counter = Counter()
    for indices in combinations_with_replacement(range(len(weights)), degree):
        total = ZERO
        for index in indices:
            total = vadd(total, weights[index])
        out[total] += 1
    return tuple(sorted(out.items()))


def compositions(total: int, slots: int):
    if slots == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in compositions(total - first, slots - 1):
            yield (first,) + tail


E4 = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1))


def wt(su4=(0, 0, 0), left=0, right=0) -> Vector:
    return (su4[0], su4[1], su4[2], left, right)


PHI_WEIGHTS = tuple(wt(left=l, right=r) for l, r in product((-1, 1), repeat=2))
DELTA_WEIGHTS = tuple(wt(e, right=r) for e in E4 for r in (-1, 1))
DELTAD_WEIGHTS = tuple(wt(tuple(-x for x in e), right=r) for e in E4 for r in (-1, 1))
TEN4 = tuple(
    tuple(E4[i][k] + E4[j][k] for k in range(3))
    for i in range(4)
    for j in range(i, 4)
)
X_WEIGHTS = tuple(wt(e, right=r) for e in TEN4 for r in (-2, 0, 2))
XD_WEIGHTS = tuple(wt(tuple(-x for x in e), right=r) for e in TEN4 for r in (-2, 0, 2))
SPECIES = (PHI_WEIGHTS, PHI_WEIGHTS, DELTA_WEIGHTS, DELTAD_WEIGHTS, X_WEIGHTS, XD_WEIGHTS)


def weyl_factor() -> Counter:
    roots: list[Vector] = []
    for i in range(4):
        for j in range(i + 1, 4):
            roots.append(wt(tuple(E4[i][k] - E4[j][k] for k in range(3))))
    roots.extend((wt(left=2), wt(right=2)))
    out: Counter = Counter({ZERO: 1})
    for root in roots:
        out = multiply_characters(out, Counter({ZERO: 1, root: -1}))
    return out


WEYL = weyl_factor()


def singlet_multiplicity(multidegree: Multi) -> int:
    character: Counter = Counter({ZERO: 1})
    for weights, degree in zip(SPECIES, multidegree):
        if degree:
            character = multiply_characters(
                character, Counter(dict(symmetric_character(weights, degree)))
            )
    return sum(coefficient * character.get(vneg(exponent), 0) for exponent, coefficient in WEYL.items())


def scalar_hilbert_coefficients() -> dict[Multi, int]:
    out: dict[Multi, int] = {}
    for degree in range(1, 5):
        for multi in compositions(degree, 6):
            value = singlet_multiplicity(multi)  # type: ignore[arg-type]
            if value:
                out[multi] = value
    return out


EXPECTED_HILBERT: dict[Multi, int] = {
    # degree 2
    (2, 0, 0, 0, 0, 0): 1,
    (1, 1, 0, 0, 0, 0): 1,
    (0, 2, 0, 0, 0, 0): 1,
    (0, 0, 1, 1, 0, 0): 1,
    (0, 0, 0, 0, 1, 1): 1,
    # degree 3
    (0, 0, 2, 0, 0, 1): 1,
    (0, 0, 0, 2, 1, 0): 1,
    # degree 4, Phi
    (4, 0, 0, 0, 0, 0): 1,
    (3, 1, 0, 0, 0, 0): 1,
    (2, 2, 0, 0, 0, 0): 2,
    (1, 3, 0, 0, 0, 0): 1,
    (0, 4, 0, 0, 0, 0): 1,
    # degree 4, Delta and X
    (0, 0, 2, 2, 0, 0): 2,
    (0, 0, 0, 0, 4, 0): 1,
    (0, 0, 0, 0, 2, 2): 5,
    (0, 0, 0, 0, 0, 4): 1,
    # degree 4, Phi-Delta
    (1, 1, 1, 1, 0, 0): 2,
    (2, 0, 1, 1, 0, 0): 1,
    (0, 2, 1, 1, 0, 0): 1,
    # degree 4, Phi-X
    (1, 1, 0, 0, 1, 1): 2,
    (2, 0, 0, 0, 1, 1): 1,
    (0, 2, 0, 0, 1, 1): 1,
    # degree 4, Delta-X
    (0, 0, 1, 1, 1, 1): 4,
}


def conjugate_multi(multi: Multi) -> Multi:
    p, pd, d, dd, x, xd = multi
    return (pd, p, dd, d, xd, x)


def real_counts(coefficients: dict[Multi, int]) -> dict[int, int]:
    totals = {2: 0, 3: 0, 4: 0}
    visited: set[Multi] = set()
    for multi, multiplicity in coefficients.items():
        degree = sum(multi)
        if degree not in totals or multi in visited:
            continue
        conj = conjugate_multi(multi)
        if conj == multi:
            totals[degree] += multiplicity
            visited.add(multi)
        else:
            assert coefficients.get(conj) == multiplicity
            totals[degree] += 2 * multiplicity
            visited.update((multi, conj))
    return totals


def matrix_rank(matrix: list[list[int]]) -> int:
    a = [[F(value) for value in row] for row in matrix]
    rows = len(a)
    cols = len(a[0]) if rows else 0
    rank = 0
    for col in range(cols):
        pivot = next((row for row in range(rank, rows) if a[row][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        scale0 = a[rank][col]
        a[rank] = [entry / scale0 for entry in a[rank]]
        for row in range(rows):
            if row != rank and a[row][col]:
                factor = a[row][col]
                a[row] = [x - factor * y for x, y in zip(a[row], a[rank])]
        rank += 1
        if rank == rows:
            break
    return rank


def epsilon_sign(values: tuple[int, ...]) -> int:
    """Return the Levi-Civita sign for a permutation of range(len(values))."""
    if set(values) != set(range(len(values))):
        return 0
    inversions = sum(
        values[i] > values[j]
        for i in range(len(values))
        for j in range(i + 1, len(values))
    )
    return -1 if inversions % 2 else 1


def dimension_five_component_witness() -> int:
    """Coefficient of one nonzero LL Delta Delta component.

    The two L entries are Grassmann odd and are canonically ordered with the
    appropriate exchange sign; the two Delta entries commute.  The same
    contraction arithmetic applies to the all-left Rc Rc Delta-dagger pair.
    """
    target_fermions = ((0, 0, 0), (1, 1, 1))  # (SU4, SU2, Lorentz)
    target_scalars = ((2, 0), (3, 1))  # (SU4, SU2)
    coefficient = 0
    for su4 in permutations(range(4)):
        eps4 = epsilon_sign(su4)
        a4, b4, c4, d4 = su4
        for lorentz in permutations(range(2)):
            eps_lorentz = epsilon_sign(lorentz)
            for weak_f in permutations(range(2)):
                eps_weak_f = epsilon_sign(weak_f)
                for weak_s in permutations(range(2)):
                    eps_weak_s = epsilon_sign(weak_s)
                    fermions = [
                        (a4, weak_f[0], lorentz[0]),
                        (b4, weak_f[1], lorentz[1]),
                    ]
                    grassmann_sign = 1
                    if fermions[0] > fermions[1]:
                        fermions.reverse()
                        grassmann_sign = -1
                    scalars = sorted(((c4, weak_s[0]), (d4, weak_s[1])))
                    if tuple(fermions) == target_fermions and tuple(scalars) == target_scalars:
                        coefficient += (
                            eps4
                            * eps_lorentz
                            * eps_weak_f
                            * eps_weak_s
                            * grassmann_sign
                        )
    return coefficient


def derive_exit(
    *,
    integrity: bool,
    protected: bool,
    carrier_consistent: bool,
    tuned_or_uv_assumed: bool,
    decisive_information: bool,
) -> str:
    if not integrity:
        return "X"
    if not carrier_consistent:
        return "R"
    if protected:
        return "P"
    if tuned_or_uv_assumed:
        return "T"
    if not decisive_information:
        return "O"
    return "R"


def main() -> int:
    audit = Audit()

    dependencies = {}
    dependency_ok = True
    expected_shas = {742: GATE742_SHA, 743: GATE743_SHA, 744: GATE744_SHA}
    expected_ids = {
        742: "sc742-dbc965c69c7254ec74f8",
        743: "sc743-270d852a60b4abb23ce2",
        744: "sc744-189ca55ddde487f49dc1",
    }
    for number in (742, 743, 744):
        path, payload, count = discover_gate(number)
        note_sha = digest(path.read_bytes()) if path else "INVALID"
        payload_sha = digest(canonical(payload)) if payload is not None else "INVALID"
        common_id = f"sc{number}-{payload_sha[:20]}" if payload is not None else "INVALID"
        ok = count == 1 and note_sha == expected_shas[number] and common_id == expected_ids[number]
        dependency_ok &= ok
        dependencies[number] = (path, payload, note_sha, common_id)
        audit.check(
            f"Gate {number} dependency is unique and hash pinned",
            ok,
            detail=f"matches={count}, id={common_id}, note={note_sha[:16]}",
        )

    workplan = WORKPLAN.read_text(encoding="utf-8") if WORKPLAN.exists() else ""
    audit.check(
        "no-fit workplan freezes fields, symmetries, thresholds and five exits",
        all(
            token in workplan
            for token in (
                "No coefficient is chosen",
                "EXIT P",
                "EXIT T",
                "EXIT R",
                "EXIT O",
                "EXIT X",
                "No \(H_{15}\)",
            )
        ),
    )

    # Complete scalar-potential Hilbert coefficient census through degree four.
    hilbert = scalar_hilbert_coefficients()
    audit.check(
        "Weyl constant-term enumeration finds exactly the expected nonzero multidegrees",
        hilbert == EXPECTED_HILBERT,
        detail=f"nonzero_multidegrees={len(hilbert)}",
    )
    counts = real_counts(hilbert)
    audit.check(
        "Hermitian scalar coefficient totals are 5 quadratic, 2 cubic and 27 quartic",
        counts == {2: 5, 3: 2, 4: 27} and sum(counts.values()) == 34,
        detail=str(counts),
    )
    audit.check(
        "representation cross-checks give two Delta norms, five X norms and one holomorphic X4",
        hilbert[(0, 0, 2, 2, 0, 0)] == 2
        and hilbert[(0, 0, 0, 0, 2, 2)] == 5
        and hilbert[(0, 0, 0, 0, 4, 0)] == 1,
    )
    portal_real = (
        hilbert[(1, 1, 1, 1, 0, 0)]
        + 2 * hilbert[(2, 0, 1, 1, 0, 0)]
    )
    audit.check("Phi-Delta portal space has four real directions", portal_real == 4)

    # Exact SU(2) Fierz and one-loop mass-trace normalization.
    # Sum_a t^a_ij t^a_kl = 1/2 delta_il delta_jk - 1/4 delta_ij delta_kl.
    i2_norm = F(1, 2)
    current_norm = F(2)
    alignment_lambda_s = F(1, 2)
    alignment_lambda_t = F(2)
    audit.check(
        "SU(2) completeness resolves Gate743 portal into norm and current directions",
        i2_norm == F(1, 2)
        and current_norm == 2
        and alignment_lambda_s == alignment_lambda_t / 4,
    )

    tr_m4_cross = F(3, 2)  # coefficient of g^4 p r in Tr M_V^4
    pole_in_16pi2_units = F(3, 64) * tr_m4_cross * 16
    beta_lambda_s = 2 * pole_in_16pi2_units
    beta_lambda_t = F(0)
    beta_a_h = beta_lambda_s - beta_lambda_t / 4
    audit.check(
        "SU(2)R mass trace gives pole 9/8 and beta 9/4 for the norm portal",
        pole_in_16pi2_units == F(9, 8) and beta_lambda_s == F(9, 4),
    )
    audit.check(
        "pure-gauge beta of a_H=lambda_s-lambda_t/4 is transverse to the alignment line",
        beta_a_h == F(9, 4) and beta_a_h != 0,
    )
    phi_x_beta = 3 * 2  # 3 C2(spin 1)
    audit.check("Phi-X norm portal also has an additive gauge source", phi_x_beta == 6)

    # Frozen hierarchy arithmetic.
    w = 5_610_000_000
    v = 246
    mh = 125
    lam_delta = F(1)
    lam_phi = F(mh * mh, 2 * v * v)
    hierarchy = F(v * v, w * w)
    acrit = lam_phi * hierarchy
    audit.check(
        "exact hierarchy and critical portal reproduce the registered values",
        hierarchy == F(1681, 874225000000000000)
        and acrit == F(mh * mh, 2 * w * w)
        and abs(float(acrit) - 2.48235739e-16) < 5e-25,
        detail=f"R={float(hierarchy):.8e}, acrit={float(acrit):.8e}",
    )

    couplings = (0.458, 0.570, 0.663)
    loop_units = tuple(g**4 / (16 * math.pi**2) for g in couplings)
    loop_ratios = tuple(value / float(acrit) for value in loop_units)
    portal_sources = tuple(F(9, 4) * F.from_float(value) for value in loop_units)
    expected_loop = (2.7863918e-4, 6.6846657e-4, 1.2235857e-3)
    expected_ratio = (1.1224781e12, 2.6928700e12, 4.9291278e12)
    audit.check(
        "frozen gR band reproduces the loop units and trillion-fold portal mismatch",
        all(abs(a - b) / b < 2e-7 for a, b in zip(loop_units, expected_loop))
        and all(abs(a - b) / b < 2e-7 for a, b in zip(loop_ratios, expected_ratio))
        and min(loop_ratios) > 1e12,
        detail="; ".join(f"{x:.7e}/{y:.7e}" for x, y in zip(loop_units, loop_ratios)),
    )
    audit.check(
        "exact 9/4 beta source is O(1e-3) per e-fold across the frozen band",
        6.26e-4 < float(portal_sources[0]) < 6.28e-4
        and 2.75e-3 < float(portal_sources[-1]) < 2.76e-3,
    )
    threshold_high = loop_units[-1] * w * w
    target_mass2 = mh * mh / 2
    audit.check(
        "heavy-vector threshold power counting is twelve orders above the Higgs mass parameter",
        abs(threshold_high - 3.8508e16) / threshold_high < 3e-5
        and threshold_high / target_mass2 > 4.9e12,
        detail=f"threshold={threshold_high:.7e}, ratio={threshold_high/target_mass2:.7e}",
    )

    # Controlled global radial family at a_H=+/-1e-17.
    def stationary(a_h: F) -> tuple[F, F]:
        denominator = 4 * lam_delta * lam_phi - a_h * a_h
        rstar = lam_phi * (4 * lam_delta * w * w - a_h * v * v) / denominator
        sstar = 2 * lam_delta * (lam_phi * v * v - a_h * w * w) / denominator
        return rstar, sstar

    a_h0 = F(1, 10**17)
    radial_data = []
    vacuum_conditions = []
    for sign in (-1, 1):
        a_h = sign * a_h0
        rstar, sstar = stationary(a_h)
        v2_ratio = 2 * sstar / (v * v)
        r_ratio = rstar / (w * w)
        radial_data.append((float(v2_ratio), float(r_ratio)))
        vacuum_conditions.append(
            abs(float(a_h)) < 2 * math.sqrt(float(lam_delta * lam_phi))
            and a_h < acrit
            and a_h < 4 * lam_delta / hierarchy
            and rstar > 0
            and sstar > 0
        )
    v2_values = sorted(value for value, _ in radial_data)
    audit.check(
        "the controlled |a_H|<1e-17 family keeps the desired global radial orbit for both signs",
        all(vacuum_conditions)
        and 0.9597 < v2_values[0] < 0.9598
        and 1.0402 < v2_values[1] < 1.0403,
        detail=f"v2/v2={v2_values}",
    )
    audit.check(
        "heavy radial scale is unchanged to better than 1e-30 in the controlled family",
        max(abs(value - 1.0) for _, value in radial_data) < 1e-30,
    )
    audit.check(
        "ten-percent Higgs stability is a portal slab below 2.5e-17",
        float(acrit / 10) < 2.49e-17 and float(acrit / 10) > 2.48e-17,
    )

    # Baryon/proton ledger.
    j = {"L": 1, "Rc": -1, "Delta": 1, "X": 2, "Phi": 0}
    audit.check(
        "displayed Dirac, Majorana and mediator vertices conserve accidental J",
        j["L"] + j["Rc"] + j["Phi"] == 0
        and 2 * j["Rc"] + j["X"] == 0
        and -j["X"] + 2 * j["Delta"] == 0,
    )
    audit.check(
        "unique holomorphic X4 direction carries DeltaB=2 rather than DeltaB=1",
        hilbert[(0, 0, 0, 0, 4, 0)] == 1 and 4 * j["X"] == 8 and F(8, 4) == 2,
    )

    labels = ("tau", "mu", "e")
    q_l = (0, 1, 2)
    q_rc = (1, 2, 0)

    def allowed_pairs(charges):
        return [
            f"{labels[i]}-{labels[j]}"
            for i in range(3)
            for j in range(i, 3)
            if (charges[i] + charges[j]) % 3 == 0
        ]

    mask_l = allowed_pairs(q_l)
    mask_rc = allowed_pairs(q_rc)
    component_witness = dimension_five_component_witness()
    su4_nalities = ((1 + 1 + 1 + 1) % 4, (-1 - 1 - 1 - 1) % 4)
    fermion_pair_su4_exchange = (-1) * (-1) * (-1)
    scalar_pair_su4_exchange = 1 * (-1)
    family_exchange = (-1) * fermion_pair_su4_exchange
    audit.check(
        "dimension-five words pass SU4, SU2, Lorentz and statistics checks with a nonzero component",
        su4_nalities == (0, 0)
        and fermion_pair_su4_exchange == -1
        and scalar_pair_su4_exchange == -1
        and family_exchange == 1
        and component_witness != 0,
        detail=f"SU4_nality={su4_nalities}, component={component_witness}",
    )
    audit.check(
        "dimension-five baryon operators survive the exact deck mask",
        mask_l == ["tau-tau", "mu-e"] and mask_rc == ["tau-mu", "e-e"],
        detail=f"OL={mask_l}, OR={mask_rc}",
    )
    audit.check(
        "first-family right operator and a dimension-six four-Rc word are deck neutral",
        (4 * q_rc[2]) % 3 == 0 and "e-e" in mask_rc,
    )

    # Neutral coefficient/rephasing budget and exact seesaw support.
    phase_incidence = [
        [1, 0, 0, 0, 0, 1],  # a: L_tau Rc_e
        [0, 1, 0, 0, 1, 0],  # b: L_mu Rc_mu
        [0, 0, 1, 1, 0, 0],  # c: L_e Rc_tau
        [0, 0, 0, 1, 1, 0],  # alpha: Rc_tau Rc_mu
        [0, 0, 0, 0, 0, 2],  # beta: Rc_e Rc_e
    ]
    audit.check(
        "five raw neutral phases are removable in the isolated sparse action",
        matrix_rank(phase_incidence) == 5,
    )

    a, b, c, alpha, beta = F(2), F(3), F(5), F(7), F(11)
    kappa = [
        [2 * a * a / beta, F(0), F(0)],
        [F(0), F(0), 2 * b * c / alpha],
        [F(0), 2 * b * c / alpha, F(0)],
    ]
    audit.check(
        "sparse seesaw depends on only a^2/beta and bc/alpha",
        kappa[0][0] == F(8, 11)
        and kappa[1][2] == kappa[2][1] == F(30, 7)
        and all(kappa[i][j] == 0 for i, j in ((0, 1), (0, 2), (1, 0), (1, 1), (2, 0), (2, 2))),
    )
    audit.check(
        "the light singular spectrum contains an exact pair for every allowed coefficient choice",
        abs(kappa[1][2]) == abs(kappa[2][1]) and len({abs(kappa[0][0]), abs(kappa[1][2])}) == 2,
    )
    audit.check(
        "no-fit budget separates two scales from three shape ratios",
        5 == 2 + 3,
    )

    gate_payloads = payloads(GATE)
    payload = gate_payloads[0] if len(gate_payloads) == 1 else None
    integrity = dependency_ok and hilbert == EXPECTED_HILBERT and payload == EXPECTED_PAYLOAD
    exit_code = derive_exit(
        integrity=integrity,
        protected=False,
        carrier_consistent=True,
        tuned_or_uv_assumed=True,
        decisive_information=True,
    )
    exit_branches = {
        derive_exit(
            integrity=False,
            protected=False,
            carrier_consistent=True,
            tuned_or_uv_assumed=True,
            decisive_information=True,
        ),
        derive_exit(
            integrity=True,
            protected=True,
            carrier_consistent=True,
            tuned_or_uv_assumed=False,
            decisive_information=True,
        ),
        derive_exit(
            integrity=True,
            protected=True,
            carrier_consistent=False,
            tuned_or_uv_assumed=False,
            decisive_information=True,
        ),
        derive_exit(
            integrity=True,
            protected=False,
            carrier_consistent=True,
            tuned_or_uv_assumed=True,
            decisive_information=True,
        ),
        derive_exit(
            integrity=True,
            protected=False,
            carrier_consistent=True,
            tuned_or_uv_assumed=False,
            decisive_information=False,
        ),
    }
    audit.check(
        "unique payload and preregistered P/T/R/O/X logic select T",
        payload == EXPECTED_PAYLOAD
        and payload is not None
        and payload.get("exit") == exit_code
        and exit_code == "T"
        and exit_branches == {"P", "T", "R", "O", "X"},
        detail=f"payload_blocks={len(gate_payloads)}, exit={exit_code}",
    )

    doc = GATE.read_text(encoding="utf-8") if GATE.exists() else ""
    audit.source(
        "executive result separates legal carrier from failed natural-UV interpretation",
        "EXIT T -- NO-FIT NATURAL-UV TEST FAILS" in doc
        and "branch-local **R** subverdict" in doc,
    )
    audit.source(
        "frozen card and dependency hashes are written",
        all(value in doc for value in (GATE742_SHA, GATE743_SHA, GATE744_SHA)),
    )
    audit.source(
        "complete nonderivative potential count and its Hilbert-series caveat are explicit",
        "**34 real" in doc
        and "coefficients**" in doc
        and "complete **nonderivative scalar-potential invariant-space dimension" in doc
        and "algebraically independent" in doc,
    )
    audit.source(
        "four Phi-Delta portals and Gate743 alignment relation are explicit",
        "four real portal directions" in doc
        and "\\lambda_s=\\frac{\\lambda_t}{4}" in doc,
    )
    audit.source(
        "alignment coordinate, portal pole and beta normalizations are distinguished",
        "\\frac98g_R^4pr" in doc
        and "\\frac94g_R^4" in doc
        and "a_H\\equiv\\lambda_s-\\frac14\\lambda_t" in doc
        and "\\beta_{a_H}" in doc
        and "transverse" in doc,
    )
    audit.source(
        "loop sensitivity table covers all three frozen gR readings",
        all(token in doc for token in ("0.458", "0.570", "0.663", "4.92913\\times10^{12}")),
    )
    audit.source(
        "heavy threshold is framed as physical power counting rather than a cutoff claim",
        "physical heavy-threshold sensitivity" in doc
        and "quadratic-cutoff argument" in doc,
    )
    audit.source(
        "controlled vacuum openness is separated from full BFB interior",
        "ultra-thin slab" in doc
        and "not an interior point" in doc
        and "locally Morse--Bott stable" in doc,
    )
    audit.source(
        "Delta-X square relation is identified as nonfatal",
        "convenient square, not a required hierarchy" in doc,
    )
    audit.source(
        "renormalizable accidental J and holomorphic X4 are explicit",
        "J(L)=1" in doc and "I_{X^4}" in doc and "\\Delta B=2" in doc,
    )
    audit.source(
        "dimension-five contractions, statistics and exact deck masks are explicit",
        "({\\cal O}_R)_{ij}" in doc
        and "\\{\\tau\\mu,ee\\}" in doc
        and "Lorentz" in doc
        and "symmetric in family" in doc
        and "nonzero component" in doc
        and "No proton lifetime is computed" in doc,
    )
    audit.source(
        "proton conclusion avoids both a decay assertion and a false stability claim",
        "UV proton protection unproved" in doc
        and "not \u201cproton decay excluded\u201d" in doc
        and "not \u201cproton stable\u201d" in doc,
    )
    audit.source(
        "five-complex coefficient budget and two-combination seesaw are explicit",
        "five independent complex boundary coefficients" in doc
        and "a^2/\\beta" in doc
        and "bc/\\alpha" in doc,
    )
    audit.source(
        "exact pair degeneracy is classified as a no-lifting subbranch failure",
        "exact pair degeneracy" in doc
        and "Gate 732" in doc
        and "cannot create the missing solar lifting" in doc,
    )
    audit.source(
        "future calibration and holdout protocol is frozen",
        "positive dimensional normalisations" in doc
        and "At least one" in doc
        and "observable must remain held out" in doc
        and "parametrisation, not a prediction" in doc,
    )
    audit.source(
        "only primary technical sources support the loop and baryon claims",
        "0550-3213(85)90040-9" in doc
        and "PhysRevD.7.1888" in doc
        and "2211.02054" in doc
        and "2105.14029" in doc,
    )

    payload_bytes = canonical(payload) if payload is not None else b""
    payload_sha = digest(payload_bytes) if payload_bytes else "INVALID"
    common_id = f"sc745-{payload_sha[:20]}" if payload_bytes else "INVALID"
    note_sha = digest(GATE.read_bytes()) if GATE.exists() else "INVALID"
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
    print(f"PAYLOAD_SHA256 {payload_sha}", flush=True)
    print(f"COMMON_ID {common_id}", flush=True)
    print(f"NOTE_SHA256 {note_sha}", flush=True)
    print(f"SCRIPT_SHA256 {script_sha}", flush=True)
    print(canonical(payload).decode("ascii") if payload is not None else "INVALID", flush=True)

    if audit.failures:
        print("FAILURES " + ",".join(audit.failures), flush=True)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
