"""Independent exact Wilson ordered-Hessian fixture; no continuum certification.

Standard library only. This file neither imports nor executes another checker.
It writes only FOUNDATION_REFERENCE_WILSON_2026-09-08_RESULT.json.
"""
from pathlib import Path
from fractions import Fraction as Q
import datetime
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
RESULT = HERE / "FOUNDATION_REFERENCE_WILSON_2026-09-08_RESULT.json"
N = 4


def eye():
    return [[Q(i == j) for j in range(N)] for i in range(N)]


def transpose(a):
    return list(map(list, zip(*a)))


def add(a, b):
    return [[x+y for x, y in zip(r, s)] for r, s in zip(a, b)]


def scale(a, c):
    return [[c*x for x in r] for r in a]


def mul(*args):
    a = args[0]
    for b in args[1:]:
        a = [[sum(x*y for x, y in zip(r, c)) for c in transpose(b)] for r in a]
    return a


def trace(a):
    return sum(a[i][i] for i in range(N))


def comm(a, b):
    return add(mul(a, b), scale(mul(b, a), -1))


def pairing(a, b):
    return -trace(mul(a, b))


def generator(i, j):
    a = scale(eye(), 0)
    a[i][j], a[j][i] = Q(1), Q(-1)
    return a


def rotation(i, j):
    a = eye()
    a[i][i] = a[j][j] = Q(3, 5)
    a[i][j], a[j][i] = Q(-4, 5), Q(4, 5)
    return a


def poly_mul(*args):
    """Matrix polynomials in independent x,y, retaining total degree <=2."""
    out = args[0]
    for other in args[1:]:
        new = {}
        for (i, j), a in out.items():
            for (k, l), b in other.items():
                key = (i+k, j+l)
                if sum(key) <= 2:
                    new[key] = add(new.get(key, scale(eye(), 0)), mul(a, b))
        out = new
    return out


def main():
    HJ = eye()
    HJ[2][2] = HJ[3][3] = Q(-1)
    R = mul(rotation(0, 1), rotation(0, 2))
    HF = mul(R, HJ, transpose(R))
    A, B = generator(0, 2), generator(0, 1)
    C = scale(comm(HJ, HF), Q(1, 4))
    checks = []

    def check(name, ok, *, negative=False, detail=""):
        checks.append({"name": name, "passed": bool(ok),
                       "kind": "expected_negative_detection" if negative else "exact_finite_identity",
                       "detail": detail})

    check("orthogonal_transport_and_involutions",
          mul(transpose(R), R) == eye() and mul(HJ, HJ) == eye()
          and mul(HF, HF) == eye() and HF == transpose(HF))
    check("noncommuting_generators_and_nonzero_gradient",
          comm(A, B) != scale(eye(), 0) and C != scale(eye(), 0))

    # First-half h=x A and second-half k=y B:
    # W=exp(-y B/2) exp(-x A/2). Independent polynomial multiplication
    # computes the mixed coefficient, rather than inserting the Hessian formula.
    exp_A = {(0, 0): eye(), (1, 0): scale(A, Q(-1, 2)),
             (2, 0): scale(mul(A, A), Q(1, 8))}
    exp_B = {(0, 0): eye(), (0, 1): scale(B, Q(-1, 2)),
             (0, 2): scale(mul(B, B), Q(1, 8))}
    W = poly_mul(exp_B, exp_A)
    Wt = {key: transpose(value) for key, value in W.items()}
    orthogonality = poly_mul(Wt, W)
    check("ordered_exponential_unitary_through_degree_two",
          all(value == (eye() if key == (0, 0) else scale(eye(), 0))
              for key, value in orthogonality.items()))
    w_poly = poly_mul({(0, 0): HF}, W, {(0, 0): HJ}, Wt)
    ordered_hessian = trace(w_poly[(1, 1)])/4
    expected = Q(24, 125)
    check("ordered_exponential_mixed_hessian", ordered_hessian == expected,
          detail="Coefficient xy of tr(HF W HJ W^T)/4 is the mixed derivative; no extra factor two.")

    # v_A(1)=-A/2 and v_A(r)=-A/2 throughout the second half.
    delta_C_A = scale(comm(HJ, comm(HF, scale(A, Q(-1, 2)))), Q(1, 4))
    gradient_pairing = Q(1, 2)*pairing(add(comm(scale(A, Q(-1, 2)), C), delta_C_A), B)
    check("gradient_volterra_pairing", gradient_pairing == expected)

    # For the reversed pairing v_B(r)=0 on the first half, while v_B(1)=-B/2.
    delta_C_B = scale(comm(HJ, comm(HF, scale(B, Q(-1, 2)))), Q(1, 4))
    reversed_pairing = Q(1, 2)*pairing(delta_C_B, A)
    check("reversed_symmetric_pairing", reversed_pairing == expected)
    omitted = Q(1, 2)*pairing(delta_C_A, B)
    check("omitting_volterra_commutator_is_detected",
          omitted == 0 and omitted != ordered_hessian, negative=True,
          detail="Keeping only the endpoint delta C term incorrectly gives zero.")

    # A concrete off-shell selector V=(w-w_star)^2 with w_star=0.
    w0 = trace(w_poly[(0, 0)])/4
    selector_slope = 2*w0
    selector_ordered_term = selector_slope*ordered_hessian
    check("off_shell_selector_retains_second_holonomy_variation",
          selector_slope != 0 and selector_ordered_term != 0)

    note = HERE / "FOUNDATION_REFERENCE_TAME_2026-09-08.md"
    failed = [c["name"] for c in checks if not c["passed"]]
    result = {
        "schema": "foundation_reference_wilson_exact_fixture_v1",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "status": "PASS_EXACT_FINITE_CONTROL_ONLY" if not failed else "FAIL",
        "checker_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "proof_note_sha256": hashlib.sha256(note.read_bytes()).hexdigest(),
        "summary": {"grouped_checks": len(checks), "passed": sum(c["passed"] for c in checks),
                    "expected_negative_detections": 1, "failed": failed},
        "fixture": {
            "HJ": "diag(1,1,-1,-1)",
            "HF": "R12 R13 HJ (R12 R13)^T; both rotations have cos=3/5, sin=4/5",
            "h": "E13-E31 on first half interval; zero on second",
            "k": "E12-E21 on second half interval; zero on first",
            "base_connection": "A_r=0",
            "ordered_holonomy": "exp(-y k/2) exp(-x h/2)",
            "ordered_mixed_hessian": str(ordered_hessian),
            "gradient_volterra_pairing": str(gradient_pairing),
            "reversed_symmetric_pairing": str(reversed_pairing),
            "wrong_omitted_volterra_pairing": str(omitted),
            "off_shell_w": str(w0),
            "selector_slope_for_w_star_zero": str(selector_slope),
            "selector_second_holonomy_term": str(selector_ordered_term),
        },
        "scope": [
            "Exact generic four-dimensional real orthogonal matrix-algebra fixture.",
            "This is not a physical Card fit or a claim that these two piecewise variations obey the full gauge/source domain.",
            "The ordered second-variation identity extends to the stated L2 directional fixture.",
            "No Sobolev bound, PDE inverse, infinite-dimensional theorem, or nonlinear convergence is certified by this program.",
            "The actual continuum proof and domain restrictions remain in the separately hashed note.",
            "No other checker is imported or executed; no main checker or historical result is modified.",
        ],
        "checks": checks,
    }
    RESULT.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps({"result": str(RESULT), "status": result["status"],
                      **result["summary"], "checker_sha256": result["checker_sha256"],
                      "fixture_hessian": str(ordered_hessian)}, indent=2))
    return int(bool(failed))


if __name__ == "__main__":
    sys.exit(main())
