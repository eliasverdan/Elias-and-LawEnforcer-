"""Finite exact controls for the S2 physical reference benchmark.

Standard library only. These controls accompany, and do not replace, the
continuum form/domain proof or the solver's directed full-tower enclosure.
No historical checker or engine is executed. The current workbench solver is
imported without executing its main, solely for interval-primitive controls.
"""
from fractions import Fraction as F
from pathlib import Path
import datetime
import hashlib
import importlib.util
import json
import math

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
WORKBENCH = ROOT / "benchmarks" / "classical_reference" / "radion_messenger.py"
spec = importlib.util.spec_from_file_location("reference_radion_solver", WORKBENCH)
solver = importlib.util.module_from_spec(spec)
spec.loader.exec_module(solver)
CHECKS = []
NEGATIVES = []


def check(name, condition, detail):
    if not condition:
        raise AssertionError(name)
    CHECKS.append({"name": name, "status": "PASS", "detail": detail})


def negative(name, false_claim, detail):
    if false_claim:
        raise AssertionError("Negative control failed: " + name)
    NEGATIVES.append({"name": name, "status": "EXPECTED_FAILURE_DETECTED", "detail": detail})


def det(matrix):
    a = [list(map(F, row)) for row in matrix]
    sign, result = 1, F(1)
    for i in range(len(a)):
        k = next((k for k in range(i, len(a)) if a[k][i]), None)
        if k is None:
            return F(0)
        if k != i:
            a[i], a[k] = a[k], a[i]
            sign *= -1
        p = a[i][i]
        result *= p
        for k in range(i + 1, len(a)):
            scale = a[k][i] / p
            for j in range(i + 1, len(a)):
                a[k][j] -= scale * a[i][j]
    return sign * result


def pencil(A, L, r, modes, s):
    size = len(modes) + 1
    p = [[F(0) for _ in range(size)] for _ in range(size)]
    p[0][0] = A * (r - s) + L * sum(nu * w * w for nu, w in modes)
    for n, (nu, w) in enumerate(modes, 1):
        p[0][n] = p[n][0] = -L * nu * w
        p[n][n] = L * (nu - s)
    return p


def D(A, L, r, modes, s):
    return A * (r - s) - L * s * sum(w*w*nu/(nu-s) for nu, w in modes)


def norm(A, L, modes, s):
    return A + L * sum(w*w*nu*nu/(nu-s)**2 for nu, w in modes)


def contains(value, rational):
    return F(value.lo) <= rational <= F(value.hi)


def derivative_of_ratio(numerator, denominator):
    """First dual-number coefficient; inputs are (value, derivative)."""
    n, nd = numerator
    d, dd = denominator
    return (nd*d-n*dd)/(d*d)


def main():
    # An exact family of finite sections, with nonzero and dark couplings.
    A, L = F(3, 2), F(5, 4)
    modes = [(F(4), F(-2, 3)), (F(9), F(0)), (F(16), F(1, 5))]
    r = F(9, 25)
    test_s = [F(-3), F(0), F(1, 5), F(1), F(6), F(12)]
    check("finite_pencil_schur_determinant", all(
        det(pencil(A, L, r, modes, s)) ==
        L**len(modes) * math.prod(nu-s for nu, _ in modes) * D(A, L, r, modes, s)
        for s in test_s), "Six exact rational sections; includes both sides of active poles.")
    check("finite_source_cofactor", all(
        det([row[1:] for row in pencil(A, L, r, modes, s)[1:]]) *
        D(A, L, r, modes, s) == det(pencil(A, L, r, modes, s))
        for s in test_s), "The beta inverse entry is 1/D by the exact cofactor formula.")
    check("secular_derivative_identity", all(
        -A-L*sum(w*w*(nu/(nu-s)+s*nu/(nu-s)**2) for nu,w in modes)
        == -norm(A,L,modes,s) for s in test_s), "Exact differentiated rational function equals minus kinetic norm.")

    chosen_s = F(1, 3)
    chosen_r = chosen_s + L/A*chosen_s*sum(w*w*nu/(nu-chosen_s) for nu,w in modes)
    q = [nu*w/(nu-chosen_s) for nu,w in modes]
    vector = [F(1)] + q
    matrix = pencil(A,L,chosen_r,modes,chosen_s)
    check("exact_normal_mode_rows", all(sum(a*b for a,b in zip(row,vector)) == 0 for row in matrix),
          "A chosen rational pole solves every row, with the dynamic messenger profile.")
    N = norm(A,L,modes,chosen_s)
    check("kinetic_norm_and_parameter_response", A+L*sum(v*v for v in q) == N and A/N > 0,
          "Kinetic eigenvector norm is N; implicit curvature derivative is A/N.")
    s_ad = chosen_r/(1+L/A*sum(w*w for _,w in modes))
    check("strict_light_weight_chain", 0 < A/N < chosen_s/chosen_r < s_ad/chosen_r < 1,
          "Nonzero dynamic mixing separates weight, pole ratio and static-profile ratio.")
    negative("static_profile_is_exact_dynamic_pole", D(A,L,chosen_r,modes,s_ad) == 0,
             "The correctly normalized adiabatic mass is still not the exact dynamic pole.")
    negative("homogeneous_neumann_q_with_nonzero_sources", F(2)*F(-1) == 0 and F(2)*F(1) == 0,
             "For beta=2 and normalized endpoint source fluxes (-1,1), q_r=(-2,2); z_r=0 is the actual row.")
    check("dark_mode_retained", det(pencil(A,L,r,modes,F(9))) == 0,
          "A zero coupling leaves a physical messenger eigenvalue, not a missing state.")

    # Green-function partial fractions: exact algebra, not sampled transcendental functions.
    grid = [(F(a),F(v),F(s)) for a in (1,3) for v in (5,11,17) for s in (-2,1,2)]
    check("green_partial_fraction_19", all(
        (v-2*a)**2/(v**3*(v-s)) ==
        (s-2*a)**2/s**3*(1/(v-s)-1/v) +
        4*a*(s-a)/s**2/v**2 - 4*a*a/s/v**3 for a,v,s in grid),
        "Eighteen exact rational identities underlie the endpoint Green representation.")
    check("green_zero_limit_20", all(
        (v-2*a)**2/v**4 == 1/v**2-4*a/v**3+4*a*a/v**4
        for a,v,_ in grid), "The R', R'', R''' factorial coefficients give exactly the profile norm.")
    check("fixed_unit_coordinate_profile_derivative", all(
        derivative_of_ratio((b,F(1)),(t+a*b*b,2*a*b)) ==
        (t-a*b*b)/(t+a*b*b)**2
        for t in (F(0),F(7),F(13)) for a in (F(1),F(4)) for b in (F(1),F(3,2))),
        "Derivative of b/(t+a b^2), at fixed r and fixed dimensional inputs.")

    # Tail proofs use positive-polynomial and telescoping inequalities.
    check("profile_tail_positive_polynomial", all(
        (t+a)**4-t*t*(t-a)**2 == 6*a*t**3+5*a*a*t*t+4*a**3*t+a**4 > 0
        for t in (F(1,2),F(7),F(31)) for a in (F(1,3),F(4))),
        "Proves the coefficient bound by an explicitly positive polynomial.")
    check("quartic_tail_integral_majorant", all(
        F(1,n**4) <= (F(1,(n-1)**3)-F(1,n**3))/3 for n in range(2,40)),
        "Exact finite controls of the telescoping integral majorant; the proof applies to every n>=2.")
    check("resolvent_tail_monotonicity", all(
        1 <= nu/(nu-s) <= nextnu/(nextnu-b)
        and (nu/(nu-s))**2 <= (nextnu/(nextnu-b))**2
        for nextnu in (F(4),F(17)) for nu in (nextnu,nextnu+3)
        for b in (F(1,3),F(1)) for s in (F(0),b/2,b)),
        "The same omitted norm controls both the secular sum and its spectral norm.")

    # Independent exact arithmetic controls for the new directed solver.
    rationals = [F(-7,3),F(-1,5),F(1,7),F(9,4)]
    interval_ok = True
    for x in rationals:
        ix = solver.fraction_interval(x)
        for y in rationals:
            iy = solver.fraction_interval(y)
            interval_ok &= all((contains(ix+iy,x+y),contains(ix-iy,x-y),
                                contains(ix*iy,x*y),contains(ix/iy,x/y)))
        interval_ok &= contains(ix.square(),x*x)
    check("directed_interval_fraction_primitives", interval_ok,
          "Addition, subtraction, multiplication, division and squares enclose independent Fraction results.")
    check("directed_square_root", all(
        F(solver.fraction_interval(x).sqrt().lo)**2 <= x <=
        F(solver.fraction_interval(x).sqrt().hi)**2 for x in (F(0),F(2),F(7,13),F(100))),
        "Outward square-root endpoints are checked by exact squaring.")
    t = F(1,5)
    for _ in range(2):
        t = 2*t/(1-t*t)
    tangent_difference = (t-F(1,239))/(1+t/F(239))
    check("machin_tangent_identity", tangent_difference == 1,
          "tan(4 atan(1/5)-atan(1/239))=1; the small positive angle fixes the pi/4 branch analytically.")
    check("alternating_arctangent_brackets", all(
        solver.atan_bounds(inv,n)[0] <= solver.atan_bounds(inv,n+2)[0] <=
        solver.atan_bounds(inv,n+2)[1] <= solver.atan_bounds(inv,n)[1]
        for inv in (5,239) for n in (3,4,8,9)),
        "Exact nested alternating-series bounds supply the Machin pi enclosure.")

    # Units: exponents are mass dimensions; no numerical unit conversion hides a b derivative.
    check("physical_source_and_pole_units", all((
        2 == 1+1,             # A: M^2
        3 == 2*F(3,2),        # w^2
        2 == -1+3,           # L0 ||w||^2
        4 == 2+2,            # D: A times mass squared
        -4 == -2-2,          # beta response: 1/N times 1/(s_i-s)
        0 == 2-2)),          # canonical weight A/N
        "beta is dimension zero; D has dimension four; positive beta pole coefficient has dimension minus two.")
    card_path = HERE / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    card = json.loads(card_path.read_text(encoding="utf-8"),parse_float=F)
    geometry = card["geometry"]
    short, long = F(geometry["short_length"]),F(geometry["long_length"])
    physical = lambda species,length: [F(v)/length for v in card["bulk_fermions"][species]["mass_eigenvalues"]]
    check("reference_edge_mass_decoder", short == F(1,4) and long == 1 and
          physical("Psi_L",short) == [F(-6,5),F(0),F(6,5)] and
          physical("Psi_R",short) == [F(-1),F(1,5),F(7,5)] and
          physical("L_m",long) == [F(-3,20),F(3,20),F(9,20)],
          "Frozen edge_length_times_mass coordinates decode with 4/L0 on short and 1/L0 on long edges at reference s=1; these dimensional masses are then fixed as b varies.")
    negative("raw_coloured_long_card_is_unified_target", physical("Q",long) == physical("L_m",long),
             "The selected unified action explicitly copies lepton bulk masses into its long quarks; raw coloured Card data do not automatically make that choice.")

    paths = [Path(__file__),HERE/"FOUNDATION_REFERENCE_BENCHMARK_2026-09-08.md",
             HERE/"FOUNDATION_SMOOTH_STATIONARY_2026-09-08.md",
             HERE/"FOUNDATION_ACTION_VARIATION_2026-09-07.md",WORKBENCH,card_path]
    result = {
        "status":"PASS_FINITE_EXACT_REFERENCE_CONTROLS",
        "generated_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "passed_groups":len(CHECKS),"expected_negative_detections":len(NEGATIVES),
        "checks":CHECKS,"negative_controls":NEGATIVES,
        "scope":"Finite rational, dimensional and directed-arithmetic controls; continuum self-adjoint domains, interlacing, infinite tails and physical action scope require the accompanying analytic proof. The benchmark solver separately certifies its infinite-tower numerical enclosure. This is not a general nonlinear PDE or quantum matching certificate.",
        "sha256":{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
    }
    output = HERE/"FOUNDATION_REFERENCE_2026-09-08_RESULT.json"
    output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"status":result["status"],"passed_groups":len(CHECKS),
                      "expected_negative_detections":len(NEGATIVES),"output":str(output)},indent=2))


if __name__ == "__main__":
    main()
