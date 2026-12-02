#!/usr/bin/env python3
"""Pure helper library for the Script-491 marked-K3 atlas gate.

The module deliberately has no command-line entry point, performs no file I/O,
and creates no artifacts at import time.  Its functions provide the exact
algebraic and lattice calculations needed by the Script-491 certificate:

* the published :math:`E_8` marking, roots, highest root, and wall classes;
* the Weierstrass discriminant and Kodaira-fibre census;
* exact verification of the crepant blow-up tree of the unique ``II*`` point;
* the corrected FI-vector/period-covector graph construction and its two-jets;
* the standard 22-dimensional K3-lattice zero lift; and
* the 252 integral roots which are manifestly orthogonal to that zero lift.

The distinction between an FI vector ``Z`` and the simple-curve period
covector ``P = A @ Z`` is enforced throughout.  In particular, for a root
with simple-root coefficient row ``q``, its period is ``q @ A @ Z``.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, product
from typing import Any, Iterable, Mapping, Sequence

import numpy as np
import sympy as sp


# Stored as immutable Python tuples so importing this module does not perform
# any substantive calculation or expose mutable global NumPy arrays.
PUBLISHED_CURVES_SCALED2: tuple[tuple[int, ...], ...] = (
    (-1, -1, -1, -1, -1, 1, -1, 1),
    (-1, -1, -1, 1, 1, 1, 1, -1),
    (0, 0, 0, -2, 2, 0, 0, 0),
    (0, 0, 0, 0, 0, -2, 2, 0),
    (1, 1, 1, 1, -1, 1, 1, -1),
    (1, 1, 1, 1, 1, -1, -1, 1),
    (2, -2, 0, 0, 0, 0, 0, 0),
    (-1, 1, 1, -1, -1, -1, -1, -1),
)

# Gate-467 finite-E6 order: (C2,C6,C1,C5,C3,C4), zero based.
ALPHA_TO_PUBLISHED: tuple[int, ...] = (1, 5, 0, 4, 2, 3)

E6_CARTAN_TUPLE: tuple[tuple[int, ...], ...] = (
    (2, -1, 0, 0, 0, 0),
    (-1, 2, -1, 0, 0, 0),
    (0, -1, 2, -1, 0, -1),
    (0, 0, -1, 2, -1, 0),
    (0, 0, 0, -1, 2, 0),
    (0, 0, -1, 0, 0, 2),
)

# Published-C_i coefficient vectors in E8(-1).
FIBRE_MARKS_PUBLISHED: tuple[int, ...] = (6, 4, 2, 3, 4, 5, 2, 3)
W_COEFFICIENTS_PUBLISHED: tuple[int, ...] = (-18, -12, -6, -9, -12, -15, -5, -9)
ETA_COEFFICIENTS_PUBLISHED: tuple[int, ...] = (-21, -8, -8, -11, -15, -15, 0, 0)


def published_curve_matrix() -> sp.Matrix:
    """Return the 8-by-8 matrix whose rows are ``2*C_i``."""

    return sp.Matrix(PUBLISHED_CURVES_SCALED2)


def published_e8_cartan() -> sp.Matrix:
    """Return the exact positive-definite Cartan Gram in published order."""

    curves = published_curve_matrix()
    gram_scaled4 = curves * curves.T
    if any(entry % 4 for entry in gram_scaled4):
        raise ArithmeticError("published E8 Gram is not divisible by four")
    cartan = gram_scaled4 / 4
    if cartan.det() != 1:
        raise ArithmeticError("published E8 Cartan is not unimodular")
    return cartan


def gate467_e6_cartan() -> sp.Matrix:
    """Return the finite-E6 Cartan matrix in Gate-467 alpha order."""

    cartan8 = published_e8_cartan()
    answer = cartan8.extract(ALPHA_TO_PUBLISHED, ALPHA_TO_PUBLISHED)
    expected = sp.Matrix(E6_CARTAN_TUPLE)
    if answer != expected:
        raise ArithmeticError("published curve order does not reproduce Gate-467 E6")
    return answer


def generate_e8_roots_scaled2() -> tuple[tuple[int, ...], ...]:
    """Enumerate all 240 E8 roots in coordinates scaled by two.

    The 112 integral roots have two entries equal to ``+/-2``.  The 128
    half-integral roots have eight entries equal to ``+/-1`` with an even
    number of negative signs.  The returned tuple is lexicographically sorted.
    """

    roots: set[tuple[int, ...]] = set()
    for left, right in combinations(range(8), 2):
        for sign_left, sign_right in product((-2, 2), repeat=2):
            vector = [0] * 8
            vector[left] = sign_left
            vector[right] = sign_right
            roots.add(tuple(vector))
    for signs in product((-1, 1), repeat=8):
        if sum(value < 0 for value in signs) % 2 == 0:
            roots.add(tuple(signs))
    answer = tuple(sorted(roots))
    if len(answer) != 240:
        raise ArithmeticError(f"E8 root census is {len(answer)}, not 240")
    return answer


def root_coefficients_in_published_basis(
    roots_scaled2: Sequence[Sequence[int]] | None = None,
) -> sp.Matrix:
    """Express scaled-coordinate E8 roots in the published ``C_i`` basis.

    Rows of the returned integer matrix are coefficient vectors.  Supplying
    ``None`` requests the complete 240-root census.
    """

    source = generate_e8_roots_scaled2() if roots_scaled2 is None else roots_scaled2
    roots = sp.Matrix(source)
    coefficients = roots * published_curve_matrix().inv()
    if any(not value.is_Integer for value in coefficients):
        raise ArithmeticError("an E8 root has nonintegral published coefficients")
    if coefficients * published_curve_matrix() != roots:
        raise ArithmeticError("published root reconstruction failed")
    return coefficients


def e8_root_census() -> dict[str, Any]:
    """Return the exact E8/E6 root census and all ordering information."""

    roots = sp.Matrix(generate_e8_roots_scaled2())
    coefficients = root_coefficients_in_published_basis(roots.tolist())
    e6_rows = [
        index
        for index in range(coefficients.rows)
        if coefficients[index, 6] == 0 and coefficients[index, 7] == 0
    ]
    if len(e6_rows) != 72:
        raise ArithmeticError(f"E6 root census is {len(e6_rows)}, not 72")
    return {
        "published_cartan": published_e8_cartan(),
        "gate467_cartan": gate467_e6_cartan(),
        "alpha_to_published": ALPHA_TO_PUBLISHED,
        "roots_scaled2": roots,
        "root_coefficients_published": coefficients,
        "e6_root_row_indices": tuple(e6_rows),
        "e6_root_coefficients_published": coefficients.extract(e6_rows, range(8)),
        "e8_count": coefficients.rows,
        "e6_count": len(e6_rows),
    }


def highest_root_and_wall_data() -> dict[str, Any]:
    """Return exact highest-root, fibre, ``W``, ``H0``, and eta data.

    K3 intersections on the exceptional curves use ``-A_E8``.  The affine
    identity component meets ``C7`` (published index six), and the fibre is
    ``Theta0 + sum_i m_i*C_i``.
    """

    cartan = published_e8_cartan()
    marks = sp.Matrix(FIBRE_MARKS_PUBLISHED)
    affine_attachment = cartan * marks
    expected_attachment = sp.zeros(8, 1)
    expected_attachment[6] = 1
    if affine_attachment != expected_attachment:
        raise ArithmeticError("II* marks do not solve A*m=e7")

    w = sp.Matrix(W_COEFFICIENTS_PUBLISHED)
    eta = sp.Matrix(ETA_COEFFICIENTS_PUBLISHED)
    w_pairings = -cartan * w
    eta_pairings = -cartan * eta
    if tuple(w_pairings) != (0, 0, 0, 0, 0, 0, 1, 1):
        raise ArithmeticError("W pairings disagree with omega7+omega8")
    if tuple(eta_pairings) != (1, 1, 1, 1, 1, 1, 0, -8):
        raise ArithmeticError("eta pairings disagree with the registered ray")

    # H_E8=S+3F has square four and is orthogonal to the exceptional E8.
    h0_square = 6**2 * 4 + (w.T * (-cartan) * w)[0]
    return {
        "highest_root_coefficients_published": marks,
        "highest_root_square_positive_e8": (marks.T * cartan * marks)[0],
        "identity_component_attachment": expected_attachment,
        "fibre_multiplicities_with_identity": (1,) + FIBRE_MARKS_PUBLISHED,
        "W_coefficients_published": w,
        "W_pairings_C1_to_C8": w_pairings,
        "W_square": (w.T * (-cartan) * w)[0],
        "W_pairing_identity_component": w[6],
        "eta_coefficients_published": eta,
        "eta_pairings_C1_to_C8": eta_pairings,
        "eta_square": (eta.T * (-cartan) * eta)[0],
        "W_dot_eta": (w.T * (-cartan) * eta)[0],
        "H0_square": h0_square,
        "H0_component_pairings": (0, 0, 0, 0, 0, 0, 1, 1),
        "H0_identity_pairing": 6 + w[6],
        "H0_fibre_pairing": 6,
        "ample_epsilon_interval": (sp.Integer(0), sp.Rational(1, 8)),
        "horizontal_W_bound_multiplier": 3,
        "horizontal_eta_bound_multiplier": 4,
    }


def weierstrass_discriminant_data() -> dict[str, Any]:
    """Return and verify the exact discriminant and Kodaira-fibre census.

    The homogeneous model is

    ``y^2 = x^3 + s^4*z^4*x + z^5*(s^7+z^7)``.

    The residual degree-14 discriminant factor is square-free, so away from
    ``z=0`` the surface has fourteen nodal ``I1`` fibres.  At ``z=0`` the
    valuations ``(4,5,10)`` give one split ``II*`` fibre.
    """

    s, z, u = sp.symbols("s z u")
    f = s**4 * z**4
    g = z**5 * (s**7 + z**7)
    discriminant = sp.expand(-16 * (4 * f**3 + 27 * g**2))
    residual = sp.expand(4 * s**12 * z**2 + 27 * (s**7 + z**7) ** 2)
    expected = sp.expand(-16 * z**10 * residual)
    if discriminant != expected:
        raise ArithmeticError("Weierstrass discriminant factorization failed")

    residual_affine = sp.Poly(residual.subs({s: u, z: 1}), u, domain=sp.QQ)
    residual_gcd = sp.gcd(residual_affine, residual_affine.diff())
    square_free = residual_gcd.degree() == 0
    infinity_value = sp.expand(residual.subs({s: 1, z: 0}))
    if not square_free or infinity_value == 0:
        raise ArithmeticError("residual discriminant is not square-free on P1")

    return {
        "symbols": (s, z),
        "f": f,
        "g": g,
        "discriminant": discriminant,
        "residual_discriminant": residual,
        "residual_affine": residual_affine,
        "residual_gcd": residual_gcd,
        "residual_square_free": square_free,
        "residual_degree": residual_affine.degree(),
        "residual_value_at_infinity": infinity_value,
        "ii_star_valuations": (4, 5, 10),
        "ii_star_count": 1,
        "i1_count": residual_affine.degree(),
        "euler_number": 10 + residual_affine.degree(),
        "canonical_bundle_degree": -2 + 2,
    }


@dataclass(frozen=True)
class StrictTransformCheck:
    """One exact affine chart in an ordinary point blow-up."""

    label: str
    parent: sp.Expr
    child: sp.Expr
    substitution: Mapping[sp.Symbol, sp.Expr]
    exceptional: sp.Symbol
    exceptional_multiplicity: int
    identity_residual: sp.Expr

    @property
    def identity_holds(self) -> bool:
        """Whether pullback(parent) equals exceptional**m times child."""

        return sp.expand(self.identity_residual) == 0


def _strict_transform_check(
    label: str,
    parent: sp.Expr,
    child: sp.Expr,
    substitution: Mapping[sp.Symbol, sp.Expr],
    exceptional: sp.Symbol,
    multiplicity: int = 2,
) -> StrictTransformCheck:
    """Build an exact strict-transform identity record."""

    residual = sp.expand(parent.subs(substitution, simultaneous=True) - exceptional**multiplicity * child)
    return StrictTransformCheck(
        label=label,
        parent=parent,
        child=sp.expand(child),
        substitution=dict(substitution),
        exceptional=exceptional,
        exceptional_multiplicity=multiplicity,
        identity_residual=residual,
    )


def _gradient_at(expr: sp.Expr, variables: Sequence[sp.Symbol], point: Sequence[int]) -> tuple[sp.Expr, ...]:
    substitution = dict(zip(variables, point))
    return tuple(sp.expand(sp.diff(expr, variable).subs(substitution)) for variable in variables)


def _hessian_at(expr: sp.Expr, variables: Sequence[sp.Symbol], point: Sequence[int]) -> sp.Matrix:
    substitution = dict(zip(variables, point))
    return sp.hessian(expr, variables).subs(substitution)


def _final_a1_blowup(
    label: str,
    expression: sp.Expr,
    exceptional_variable: sp.Symbol,
    branch_variable: sp.Symbol,
    y_variable: sp.Symbol,
    branch_value: int,
) -> dict[str, Any]:
    """Translate and resolve one of the three final A1 points exactly."""

    e, c, b = sp.symbols(f"{label}_e {label}_c {label}_b")
    translated = sp.expand(
        expression.subs(
            {
                exceptional_variable: e,
                branch_variable: c + branch_value,
                y_variable: b,
            },
            simultaneous=True,
        )
    )
    variables = (e, c, b)
    hessian = _hessian_at(translated, variables, (0, 0, 0))
    if _gradient_at(translated, variables, (0, 0, 0)) != (0, 0, 0):
        raise ArithmeticError(f"{label} is not singular at the registered A1 point")
    if hessian.det() == 0:
        raise ArithmeticError(f"{label} does not have nondegenerate A1 quadratic part")

    er, eq = sp.symbols(f"{label}_er {label}_eq")
    e_child = sp.cancel(translated.subs({c: e * er, b: e * eq}, simultaneous=True) / e**2)
    e_check = _strict_transform_check(
        f"{label}:e-chart", translated, e_child, {e: e, c: e * er, b: e * eq}, e
    )

    cr, cq = sp.symbols(f"{label}_cr {label}_cq")
    c_child = sp.cancel(translated.subs({e: c * cr, b: c * cq}, simultaneous=True) / c**2)
    c_check = _strict_transform_check(
        f"{label}:c-chart", translated, c_child, {e: c * cr, c: c, b: c * cq}, c
    )

    br, bs = sp.symbols(f"{label}_br {label}_bs")
    b_child = sp.cancel(translated.subs({e: b * br, c: b * bs}, simultaneous=True) / b**2)
    b_check = _strict_transform_check(
        f"{label}:b-chart", translated, b_child, {e: b * br, c: b * bs, b: b}, b
    )

    # On the first two charts one derivative is a nonzero constant on the
    # exceptional curve.  On the b-chart the exceptional equation is a smooth
    # hyperbola of the form 1 +/- br*bs.
    e_exceptional = sp.expand(e_child.subs(e, 0))
    c_exceptional = sp.expand(c_child.subs(c, 0))
    b_exceptional = sp.expand(b_child.subs(b, 0))
    e_smooth = any(
        sp.diff(e_exceptional, variable).is_nonzero
        for variable in (er, eq)
    )
    c_smooth = any(
        sp.diff(c_exceptional, variable).is_nonzero
        for variable in (cr, cq)
    )
    b_groebner = sp.groebner(
        [b_exceptional, sp.diff(b_exceptional, br), sp.diff(b_exceptional, bs)],
        br,
        bs,
        domain=sp.QQ,
    )
    b_smooth = b_groebner.contains(sp.Integer(1))

    return {
        "label": label,
        "translated_expression": translated,
        "variables": variables,
        "hessian": hessian,
        "hessian_determinant": sp.expand(hessian.det()),
        "charts": (e_check, c_check, b_check),
        "exceptional_equations": (e_exceptional, c_exceptional, b_exceptional),
        "all_chart_identities_hold": all(item.identity_holds for item in (e_check, c_check, b_check)),
        "all_exceptional_charts_smooth": bool(e_smooth and c_smooth and b_smooth),
    }


def verify_crepant_blowup_tree() -> dict[str, Any]:
    """Construct and verify the full exact eight-component resolution tree.

    Three ordinary blow-ups reduce the unique Weierstrass singularity to one
    ``A1`` and one ``D4`` point.  Blowing up the ``A1`` resolves it.  Blowing
    up the ``D4`` produces three ``A1`` points, each resolved by one further
    blow-up.  Every center has hypersurface multiplicity two, so the ambient
    blow-up discrepancy cancels the strict-transform multiplicity and the
    complete resolution is crepant.
    """

    checks: list[StrictTransformCheck] = []

    # Original local equation on s=1, t=z/s.
    t, x, y = sp.symbols("t x y")
    f0 = y**2 - x**3 - t**4 * x - t**5 - t**12

    # B1: t-, x-, and y-charts.
    x1, y1 = sp.symbols("x1 y1")
    f1 = y1**2 - t * x1**3 - t**3 * x1 - t**3 - t**10
    checks.append(_strict_transform_check("B1:t", f0, f1, {t: t, x: t * x1, y: t * y1}, t))

    t1, y1x = sp.symbols("t1 y1x")
    f1x = y1x**2 - x - x**3 * (t1**4 + t1**5) - x**10 * t1**12
    checks.append(_strict_transform_check("B1:x", f0, f1x, {t: x * t1, x: x, y: x * y1x}, x))

    ty, xy = sp.symbols("ty xy")
    f1y = 1 - y * xy**3 - y**3 * ty**4 * xy - y**3 * ty**5 - y**10 * ty**12
    checks.append(_strict_transform_check("B1:y", f0, f1y, {t: y * ty, x: y * xy, y: y}, y))

    # B2 at the unique singular p1 in the B1:t chart.
    x2, y2t = sp.symbols("x2 y2t")
    f2t = y2t**2 - t**2 * x2**3 - t**2 * x2 - t - t**8
    checks.append(_strict_transform_check("B2:t", f1, f2t, {t: t, x1: t * x2, y1: t * y2t}, t))

    v, y2 = sp.symbols("v y2")
    f2 = y2**2 - x1**2 * v - x1**2 * v**3 - x1 * v**3 - x1**8 * v**10
    checks.append(_strict_transform_check("B2:x1", f1, f2, {t: x1 * v, x1: x1, y1: x1 * y2}, x1))

    t2y, x2y = sp.symbols("t2y x2y")
    f2y = 1 - y1**2 * t2y * x2y**3 - y1**2 * t2y**3 * x2y - y1 * t2y**3 - y1**8 * t2y**10
    checks.append(_strict_transform_check("B2:y1", f1, f2y, {t: y1 * t2y, x1: y1 * x2y, y1: y1}, y1))

    # B3 at p2, the E1/E2 intersection in B2:x1.
    w, y3a = sp.symbols("w y3a")
    ga = y3a**2 - x1 * w - x1**2 * w**3 - x1**3 * w**3 - x1**16 * w**10
    checks.append(_strict_transform_check("B3:x1", f2, ga, {x1: x1, v: x1 * w, y2: x1 * y3a}, x1))

    u, y3v = sp.symbols("u y3v")
    gd = y3v**2 - v * u**2 - v**2 * u - v**3 * u**2 - v**16 * u**8
    checks.append(_strict_transform_check("B3:v", f2, gd, {x1: v * u, v: v, y2: v * y3v}, v))

    x3y, v3y = sp.symbols("x3y v3y")
    f3y = 1 - y2 * x3y**2 * v3y - y2**3 * x3y**2 * v3y**3 - y2**2 * x3y * v3y**3 - y2**16 * x3y**8 * v3y**10
    checks.append(_strict_transform_check("B3:y2", f2, f3y, {x1: y2 * x3y, v: y2 * v3y, y2: y2}, y2))

    # B4A: resolve qA.  All three charts are retained for a full atlas.
    r, ba = sp.symbols("r ba")
    gaa = ba**2 - r - x1**3 * r**3 - x1**4 * r**3 - x1**24 * r**10
    checks.append(_strict_transform_check("B4A:x1", ga, gaa, {x1: x1, w: x1 * r, y3a: x1 * ba}, x1))

    rw, baw = sp.symbols("rw baw")
    gaw = baw**2 - rw - w**3 * rw**2 - w**4 * rw**3 - w**24 * rw**16
    checks.append(_strict_transform_check("B4A:w", ga, gaw, {x1: w * rw, w: w, y3a: w * baw}, w))

    ray, rwy = sp.symbols("ray rwy")
    gay = 1 - ray * rwy - y3a**3 * ray**2 * rwy**3 - y3a**4 * ray**3 * rwy**3 - y3a**24 * ray**16 * rwy**10
    checks.append(_strict_transform_check("B4A:y", ga, gay, {x1: y3a * ray, w: y3a * rwy, y3a: y3a}, y3a))

    # B4D: blow up qD.  The v/u charts contain three distinct A1 points.
    ad, bd = sp.symbols("ad bd")
    hdv = bd**2 - v * ad**2 - v * ad - v**3 * ad**2 - v**22 * ad**8
    checks.append(_strict_transform_check("B4D:v", gd, hdv, {v: v, u: v * ad, y3v: v * bd}, v))

    au, bu = sp.symbols("au bu")
    hdu = bu**2 - u * au - u * au**2 - u**3 * au**3 - u**22 * au**16
    checks.append(_strict_transform_check("B4D:u", gd, hdu, {v: u * au, u: u, y3v: u * bu}, u))

    rvy, ruy = sp.symbols("rvy ruy")
    gdy = 1 - y3v * rvy * ruy**2 - y3v * rvy**2 * ruy - y3v**3 * rvy**3 * ruy**2 - y3v**22 * rvy**16 * ruy**8
    checks.append(_strict_transform_check("B4D:y", gd, gdy, {v: y3v * rvy, u: y3v * ruy, y3v: y3v}, y3v))

    # Exact singularity checks.
    ga_hessian = _hessian_at(ga, (x1, w, y3a), (0, 0, 0))
    ga_is_a1 = _gradient_at(ga, (x1, w, y3a), (0, 0, 0)) == (0, 0, 0) and ga_hessian.det() != 0

    weights = {v: 2, u: 2, y3v: 3}
    gd_terms = sp.Poly(gd, v, u, y3v).terms()
    weighted_terms: dict[int, sp.Expr] = {}
    for exponents, coefficient in gd_terms:
        degree = exponents[0] * weights[v] + exponents[1] * weights[u] + exponents[2] * weights[y3v]
        monomial = coefficient * v**exponents[0] * u**exponents[1] * y3v**exponents[2]
        weighted_terms[degree] = weighted_terms.get(degree, 0) + monomial
    d4_principal = sp.expand(weighted_terms[min(weighted_terms)])
    expected_d4 = y3v**2 - v * u * (u + v)
    gd_is_d4 = sp.expand(d4_principal - expected_d4) == 0 and all(
        degree > 6 for degree in weighted_terms if degree != 6
    )

    hdv_exceptional_singular_polynomial = sp.factor(sp.diff(hdv, v).subs({v: 0, bd: 0}))
    hdu_exceptional_singular_polynomial = sp.factor(sp.diff(hdu, u).subs({u: 0, bu: 0}))
    if hdv_exceptional_singular_polynomial != -ad * (ad + 1):
        raise ArithmeticError("D4 v-chart singular directions changed")
    if hdu_exceptional_singular_polynomial != -au * (au + 1):
        raise ArithmeticError("D4 u-chart singular directions changed")

    final_a1 = (
        _final_a1_blowup("Bu", hdv, v, ad, bd, 0),
        _final_a1_blowup("Bd", hdv, v, ad, bd, -1),
        _final_a1_blowup("Bv", hdu, u, au, bu, 0),
    )

    all_identity_checks = tuple(item.identity_holds for item in checks)
    all_final_identities = all(item["all_chart_identities_hold"] for item in final_a1)
    all_final_smooth = all(item["all_exceptional_charts_smooth"] for item in final_a1)

    incidence = e8_resolution_incidence()
    return {
        "local_symbols": (t, x, y),
        "local_equation": f0,
        "strict_transform_checks": tuple(checks),
        "all_strict_transform_identities_hold": all(all_identity_checks) and all_final_identities,
        "first_residual_singularity": {"equation": ga, "type": "A1", "hessian": ga_hessian, "verified": ga_is_a1},
        "second_residual_singularity": {
            "equation": gd,
            "type": "D4",
            "weighted_principal_part": d4_principal,
            "verified": gd_is_d4,
        },
        "d4_exceptional_singular_directions": {
            "v_chart": (sp.Integer(0), sp.Integer(-1)),
            "u_chart": (sp.Integer(0), sp.Integer(-1)),
            "duplicate_direction": "v:a=-1 equals u:a=-1",
            "distinct_count": 3,
        },
        "final_a1_resolutions": final_a1,
        "all_final_a1_charts_smooth": all_final_smooth,
        "exceptional_component_count": 8,
        "all_centres_have_multiplicity_two": True,
        "crepant_discrepancy_per_blowup": 0,
        "incidence": incidence,
    }


def e8_resolution_incidence() -> dict[str, Any]:
    """Return the exceptional-tree incidence and unique published marking."""

    edges_local = (
        ("D0", "Bd"),
        ("D0", "Bu"),
        ("Bu", "E2"),
        ("D0", "Bv"),
        ("Bv", "E3"),
        ("E3", "A"),
        ("A", "E1"),
    )
    local_to_published = {
        "D0": "C1",
        "E3": "C2",
        "E2": "C3",
        "Bd": "C4",
        "Bu": "C5",
        "Bv": "C6",
        "E1": "C7",
        "A": "C8",
    }
    edges_published = tuple(
        (local_to_published[left], local_to_published[right]) for left, right in edges_local
    )
    expected_edges = {
        ("C1", "C4"),
        ("C1", "C5"),
        ("C5", "C3"),
        ("C1", "C6"),
        ("C6", "C2"),
        ("C2", "C8"),
        ("C8", "C7"),
    }
    if {tuple(sorted(edge)) for edge in edges_published} != {
        tuple(sorted(edge)) for edge in expected_edges
    }:
        raise ArithmeticError("resolution tree does not match the published E8 graph")
    return {
        "local_components": ("E1", "E2", "E3", "A", "D0", "Bu", "Bd", "Bv"),
        "local_edges": edges_local,
        "local_to_published": local_to_published,
        "published_edges": edges_published,
        "arm_lengths_from_D0": (1, 2, 4),
        "self_intersections": {name: -2 for name in local_to_published},
        "fibre_multiplicities_published": FIBRE_MARKS_PUBLISHED,
        "identity_component_attaches_to": "C7",
    }


def _matrix_sqrt_spd(matrix: np.ndarray) -> np.ndarray:
    eigenvalues, eigenvectors = np.linalg.eigh(np.asarray(matrix, dtype=np.float64))
    if float(np.min(eigenvalues)) <= 0.0:
        raise ValueError("matrix square root requires a positive-definite matrix")
    return (eigenvectors * np.sqrt(eigenvalues)) @ eigenvectors.T


def _solve_sylvester_spd(left: np.ndarray, right_hand_side: np.ndarray) -> np.ndarray:
    """Solve ``left*X + X*left = rhs`` for symmetric positive ``left``."""

    eigenvalues, eigenvectors = np.linalg.eigh(np.asarray(left, dtype=np.float64))
    transformed = eigenvectors.T @ np.asarray(right_hand_side, dtype=np.float64) @ eigenvectors
    denominator = eigenvalues[:, None] + eigenvalues[None, :]
    solution = transformed / denominator
    return eigenvectors @ solution @ eigenvectors.T


def corrected_period_frame_two_jets(
    z: np.ndarray,
    directions: np.ndarray | None = None,
    cartan: np.ndarray | None = None,
) -> dict[str, np.ndarray | float]:
    """Construct the corrected period frame and its first and second jets.

    Parameters
    ----------
    z:
        A 6-by-3 FI *vector-coefficient* matrix in Gate-467 alpha order.
    directions:
        Optional array of shape ``(n,6,3)``.  The default is the 18 standard
        ambient coordinate directions.
    cartan:
        Optional 6-by-6 positive E6 Cartan matrix.

    Returns
    -------
    dict
        ``P=A@Z``, ``B=Z.T@A@Z``, ``R=sqrt(I+B)``, ``N=-Z``, ``V=[R;N]``,
        all requested jets, and reconstruction/orthonormality residuals.
    """

    z = np.asarray(z, dtype=np.float64)
    if z.shape != (6, 3):
        raise ValueError(f"z must have shape (6,3), received {z.shape}")
    a = np.asarray(cartan if cartan is not None else E6_CARTAN_TUPLE, dtype=np.float64)
    if a.shape != (6, 6) or not np.allclose(a, a.T, atol=0.0, rtol=0.0):
        raise ValueError("cartan must be an exact symmetric 6-by-6 matrix")
    if float(np.min(np.linalg.eigvalsh(a))) <= 0.0:
        raise ValueError("cartan must be positive definite")

    if directions is None:
        h = np.zeros((18, 6, 3), dtype=np.float64)
        for index in range(18):
            h[index].flat[index] = 1.0
    else:
        h = np.asarray(directions, dtype=np.float64)
        if h.ndim != 3 or h.shape[1:] != (6, 3):
            raise ValueError("directions must have shape (n,6,3)")

    p = a @ z
    b = z.T @ a @ z
    r = _matrix_sqrt_spd(np.eye(3) + b)
    n = -z.copy()
    v = np.vstack((r, n))
    eta9 = np.zeros((9, 9), dtype=np.float64)
    eta9[:3, :3] = np.eye(3)
    eta9[3:, 3:] = -a

    count = h.shape[0]
    db = np.empty((count, 3, 3), dtype=np.float64)
    dr = np.empty_like(db)
    dn = -h.copy()
    dv = np.empty((count, 9, 3), dtype=np.float64)
    for i, direction in enumerate(h):
        db[i] = direction.T @ a @ z + z.T @ a @ direction
        dr[i] = _solve_sylvester_spd(r, db[i])
        dv[i] = np.vstack((dr[i], dn[i]))

    d2b = np.empty((count, count, 3, 3), dtype=np.float64)
    d2r = np.empty_like(d2b)
    d2n = np.zeros((count, count, 6, 3), dtype=np.float64)
    d2v = np.empty((count, count, 9, 3), dtype=np.float64)
    for i, left in enumerate(h):
        for j, right in enumerate(h):
            d2b[i, j] = left.T @ a @ right + right.T @ a @ left
            rhs = d2b[i, j] - dr[i] @ dr[j] - dr[j] @ dr[i]
            d2r[i, j] = _solve_sylvester_spd(r, rhs)
            d2v[i, j] = np.vstack((d2r[i, j], d2n[i, j]))

    residual0 = v.T @ eta9 @ v - np.eye(3)
    residual1 = np.empty((count, 3, 3), dtype=np.float64)
    residual2 = np.empty((count, count, 3, 3), dtype=np.float64)
    for i in range(count):
        residual1[i] = dv[i].T @ eta9 @ v + v.T @ eta9 @ dv[i]
        for j in range(count):
            residual2[i, j] = (
                d2v[i, j].T @ eta9 @ v
                + dv[i].T @ eta9 @ dv[j]
                + dv[j].T @ eta9 @ dv[i]
                + v.T @ eta9 @ d2v[i, j]
            )

    period0 = -a @ n - p
    period1 = np.asarray([-a @ dn[i] - a @ h[i] for i in range(count)])
    period2 = np.asarray([[-a @ d2n[i, j] for j in range(count)] for i in range(count)])

    return {
        "cartan": a,
        "Z_vector_coefficients": z,
        "P_simple_curve_periods": p,
        "B": b,
        "R": r,
        "N_root_coefficients": n,
        "V_frame": v,
        "eta9": eta9,
        "directions": h,
        "DB": db,
        "DR": dr,
        "DN": dn,
        "DV": dv,
        "D2B": d2b,
        "D2R": d2r,
        "D2N": d2n,
        "D2V": d2v,
        "orthonormality_residual_order0": residual0,
        "orthonormality_residual_order1": residual1,
        "orthonormality_residual_order2": residual2,
        "period_reconstruction_residual_order0": period0,
        "period_reconstruction_residual_order1": period1,
        "period_reconstruction_residual_order2": period2,
        "max_orthonormality_residual_order0": float(np.max(np.abs(residual0))),
        "max_orthonormality_residual_order1": float(np.max(np.abs(residual1))),
        "max_orthonormality_residual_order2": float(np.max(np.abs(residual2))),
        "max_period_reconstruction_residual": float(
            max(np.max(np.abs(period0)), np.max(np.abs(period1)), np.max(np.abs(period2)))
        ),
    }


def standard_k3_lattice_gram() -> sp.Matrix:
    """Return the integral K3 Gram ``3U + 2E8(-1)`` in standard block order.

    Coordinate order is ``(e1,f1,e2,f2,e3,f3,C1..C8,D1..D8)``.
    """

    hyperbolic = sp.Matrix(((0, 1), (1, 0)))
    return sp.diag(hyperbolic, hyperbolic, hyperbolic, -published_e8_cartan(), -published_e8_cartan())


def standard_zero_lift_injection() -> sp.Matrix:
    """Embed ``I3 + E6(-1)`` into the standard 22D K3 real lattice.

    The positive unit vectors are ``(e_i+f_i)/sqrt(2)`` in the three
    hyperbolic planes.  The six negative vectors are the first-E8 curves in
    Gate-467 alpha order.  The injection is an exact isometry from
    ``diag(I3,-A_E6)`` into the real extension of the K3 lattice.
    """

    injection = sp.zeros(22, 9)
    for index in range(3):
        injection[2 * index, index] = sp.sqrt(2) / 2
        injection[2 * index + 1, index] = sp.sqrt(2) / 2
    for alpha_index, published_index in enumerate(ALPHA_TO_PUBLISHED):
        injection[6 + published_index, 3 + alpha_index] = 1
    eta9 = sp.diag(sp.eye(3), -gate467_e6_cartan())
    if sp.simplify(injection.T * standard_k3_lattice_gram() * injection - eta9) != sp.zeros(9):
        raise ArithmeticError("standard 22D injection is not an isometry")
    return injection


def obvious_wall_control_252() -> dict[str, Any]:
    """Return the exact 252 roots orthogonal to the standard zero lift.

    The control consists of:

    * six signed roots ``+/- (e_i-f_i)`` from the three hyperbolic planes;
    * the six roots of the first-E8 ``A2`` orthogonal to ``C1..C6``; and
    * all 240 roots of the second E8.

    These vectors prove that the standard zero lift is *not* a globally smooth
    K3 period plane.  They are an obstruction/control set, not a clearance set.
    """

    gram22 = standard_k3_lattice_gram()
    injection = standard_zero_lift_injection()
    vectors: list[list[int]] = []
    labels: list[str] = []
    blocks: list[str] = []

    for index in range(3):
        for sign in (-1, 1):
            vector = [0] * 22
            vector[2 * index] = sign
            vector[2 * index + 1] = -sign
            vectors.append(vector)
            labels.append(f"U{index + 1}:{'+' if sign > 0 else '-'}(e-f)")
            blocks.append("3U_signed")

    census = e8_root_census()
    coefficients = census["root_coefficients_published"]
    cartan8 = census["published_cartan"]
    a2_rows: list[int] = []
    for row in range(coefficients.rows):
        q = coefficients.row(row)
        pairings_with_e6 = q * cartan8[:, :6]
        if pairings_with_e6 == sp.zeros(1, 6):
            a2_rows.append(row)
    if len(a2_rows) != 6:
        raise ArithmeticError(f"first-E8 A2 control has {len(a2_rows)} roots, not six")
    for ordinal, row in enumerate(a2_rows):
        vector = [0] * 22
        for column in range(8):
            vector[6 + column] = int(coefficients[row, column])
        vectors.append(vector)
        labels.append(f"first_E8_A2_root_{ordinal:02d}")
        blocks.append("first_E8_A2")

    for ordinal in range(coefficients.rows):
        vector = [0] * 22
        for column in range(8):
            vector[14 + column] = int(coefficients[ordinal, column])
        vectors.append(vector)
        labels.append(f"second_E8_root_{ordinal:03d}")
        blocks.append("second_E8_all")

    control = sp.Matrix(vectors)
    if control.rows != 252 or control.cols != 22:
        raise ArithmeticError(f"obvious-wall control has shape {control.shape}, not (252,22)")
    control_gram = control * gram22 * control.T
    squares = sp.Matrix([control_gram[index, index] for index in range(control.rows)])
    if any(value != -2 for value in squares):
        raise ArithmeticError("an obvious-wall control vector is not a K3 root")
    pairings = sp.simplify(control * gram22 * injection)
    if pairings != sp.zeros(252, 9):
        raise ArithmeticError("an obvious-wall root is not orthogonal to the zero lift")

    return {
        "coordinate_order": ("e1", "f1", "e2", "f2", "e3", "f3")
        + tuple(f"C{i}" for i in range(1, 9))
        + tuple(f"D{i}" for i in range(1, 9)),
        "gram22": gram22,
        "injection22x9": injection,
        "vectors": control,
        "labels": tuple(labels),
        "blocks": tuple(blocks),
        "block_counts": {"3U_signed": 6, "first_E8_A2": 6, "second_E8_all": 240},
        "squares": squares,
        "pairings_with_injection": pairings,
        "count": control.rows,
    }


def lift_corrected_frame_to_standard_k3(
    frame9: np.ndarray,
    first_jets9: np.ndarray | None = None,
    second_jets9: np.ndarray | None = None,
) -> dict[str, Any]:
    """Lift a corrected 9D frame (and optional jets) into standard K3 blocks.

    The function also evaluates all 252 obvious-wall periods.  They must vanish
    up to floating-point roundoff, explicitly demonstrating why this standard
    zero lift cannot itself certify global discriminant clearance.
    """

    frame9 = np.asarray(frame9, dtype=np.float64)
    if frame9.shape != (9, 3):
        raise ValueError("frame9 must have shape (9,3)")
    injection = np.asarray(standard_zero_lift_injection(), dtype=np.float64)
    gram22 = np.asarray(standard_k3_lattice_gram(), dtype=np.float64)
    frame22 = injection @ frame9
    answer: dict[str, Any] = {
        "frame22": frame22,
        "gram22": gram22,
        "injection22x9": injection,
        "orthonormality_residual": frame22.T @ gram22 @ frame22 - np.eye(3),
    }

    if first_jets9 is not None:
        first = np.asarray(first_jets9, dtype=np.float64)
        if first.ndim != 3 or first.shape[1:] != (9, 3):
            raise ValueError("first_jets9 must have shape (n,9,3)")
        answer["first_jets22"] = np.einsum("ab,nbc->nac", injection, first)
    if second_jets9 is not None:
        second = np.asarray(second_jets9, dtype=np.float64)
        if second.ndim != 4 or second.shape[2:] != (9, 3):
            raise ValueError("second_jets9 must have shape (n,n,9,3)")
        answer["second_jets22"] = np.einsum("ab,nmbc->nmac", injection, second)

    controls = obvious_wall_control_252()
    control_vectors = np.asarray(controls["vectors"], dtype=np.float64)
    periods = control_vectors @ gram22 @ frame22
    answer.update(
        {
            "obvious_wall_vectors": control_vectors,
            "obvious_wall_labels": controls["labels"],
            "obvious_wall_blocks": controls["blocks"],
            "obvious_wall_periods": periods,
            "obvious_wall_count": periods.shape[0],
            "max_obvious_wall_period": float(np.max(np.abs(periods))),
        }
    )
    return answer


__all__ = (
    "ALPHA_TO_PUBLISHED",
    "E6_CARTAN_TUPLE",
    "ETA_COEFFICIENTS_PUBLISHED",
    "FIBRE_MARKS_PUBLISHED",
    "PUBLISHED_CURVES_SCALED2",
    "StrictTransformCheck",
    "W_COEFFICIENTS_PUBLISHED",
    "corrected_period_frame_two_jets",
    "e8_resolution_incidence",
    "e8_root_census",
    "gate467_e6_cartan",
    "generate_e8_roots_scaled2",
    "highest_root_and_wall_data",
    "lift_corrected_frame_to_standard_k3",
    "obvious_wall_control_252",
    "published_curve_matrix",
    "published_e8_cartan",
    "root_coefficients_in_published_basis",
    "standard_k3_lattice_gram",
    "standard_zero_lift_injection",
    "verify_crepant_blowup_tree",
    "weierstrass_discriminant_data",
)
