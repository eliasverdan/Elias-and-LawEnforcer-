"""Exact finite algebra for the bounded size-response audit; no model mutation.

The modular lower rank bound plus an explicit rational null basis certifies
the characteristic-zero junction invariant dimension. This is not a numerical
sampling argument, or a proof that every formal coefficient gives a healthy EFT.
"""
from pathlib import Path
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parent.parent
RUNTIME = ROOT / "tmp" / "restriction_runtime_2026-09-09"
if RUNTIME.exists():
    sys.path.insert(0, str(RUNTIME))
import sympy as sp

results = []


def verify(name, condition, **detail):
    results.append({"name": name, "pass": bool(condition), **detail})


def modular_rank(rows, prime=1000003):
    pivots = {}
    for incoming in rows:
        row = {j: int(x) % prime for j, x in incoming.items() if int(x) % prime}
        while row:
            col = min(row)
            if col not in pivots:
                inv = pow(row[col], -1, prime)
                pivots[col] = {j: (x * inv) % prime for j, x in row.items()}
                break
            factor = row[col]
            for j, x in pivots[col].items():
                value = (row.get(j, 0) - factor * x) % prime
                if value:
                    row[j] = value
                else:
                    row.pop(j, None)
    return len(pivots)


# Rational anti-Hermitian su(3) basis; trace metric diag(2,...,2,6).
colour_basis = []
for i, j in [(0, 1), (0, 2), (1, 2)]:
    anti = sp.zeros(3)
    anti[i, j], anti[j, i] = 1, -1
    sym = sp.zeros(3)
    sym[i, j] = sym[j, i] = sp.I
    colour_basis.extend([anti, sym])
colour_basis.extend([sp.I * sp.diag(1, -1, 0), sp.I * sp.diag(1, 1, -2)])
colour_norms = [-sp.trace(x * x) for x in colour_basis]
colour_generators = []
closure_ok = True
for a in colour_basis:
    ad = sp.zeros(8)
    for j, x in enumerate(colour_basis):
        comm = a * x - x * a
        coeff = [-sp.trace(y * comm) / d for y, d in zip(colour_basis, colour_norms)]
        closure_ok &= sum((c * y for c, y in zip(coeff, colour_basis)), sp.zeros(3)) == comm
        for k, c in enumerate(coeff):
            ad[k, j] = c
    colour_generators.append(ad)
verify("su3_exact_adjoint_closure", closure_ok, trace_norms=list(map(str, colour_norms)))

# W: two colour adjoints, two weak adjoints, four real neutral singlets,
# and two real charged planes. All operators below act on the entire W.
dimension = 30
generators = []
for ad in colour_generators:
    full = sp.zeros(dimension)
    full[0:8, 0:8] = ad
    full[8:16, 8:16] = ad
    generators.append(full)
for i, j in [(0, 1), (0, 2), (1, 2)]:
    rot = sp.zeros(3)
    rot[i, j], rot[j, i] = 1, -1
    full = sp.zeros(dimension)
    full[16:19, 16:19] = rot
    full[19:22, 19:22] = rot
    generators.append(full)
J = sp.Matrix([[0, -1], [1, 0]])
hypercharge = sp.zeros(dimension)
hypercharge[26:28, 26:28] = J
hypercharge[28:30, 28:30] = J
generators.append(hypercharge)

# Scale each generator by its denominator to generate integer constraints
# T^t B + B T = 0 on all 465 symmetric matrix coordinates.
upper = [(i, j) for i in range(dimension) for j in range(i, dimension)]
lookup = {pair: k for k, pair in enumerate(upper)}


def coordinate(i, j):
    return lookup[(min(i, j), max(i, j))]


constraints = []
for gen in generators:
    denom = sp.ilcm(*[sp.denom(x) for x in gen])
    matrix = gen * denom
    cols = [[(k, int(matrix[k, j])) for k in range(dimension) if matrix[k, j]]
            for j in range(dimension)]
    for i, j in upper:
        row = {}
        for k, value in cols[i]:
            index = coordinate(k, j)
            row[index] = row.get(index, 0) + value
        for k, value in cols[j]:
            index = coordinate(i, k)
            row[index] = row.get(index, 0) + value
        row = {k: x for k, x in row.items() if x}
        if row:
            constraints.append(row)

# Explicit rational invariant forms provide the opposite bound on rank.
forms = []
labels = []


def add_matrix(matrix, label):
    assert matrix == matrix.T
    forms.append({n: int(matrix[i, j]) for n, (i, j) in enumerate(upper) if matrix[i, j]})
    labels.append(label)


def two_copy_forms(start, gram, label):
    n = gram.rows
    for a, b in [(0, 0), (1, 1), (0, 1)]:
        matrix = sp.zeros(dimension)
        aa, bb = start + a * n, start + b * n
        matrix[aa:aa+n, bb:bb+n] = gram
        matrix[bb:bb+n, aa:aa+n] = gram.T
        add_matrix(matrix, f"{label}_{a}{b}")


two_copy_forms(0, sp.diag(*colour_norms), "colour")
two_copy_forms(16, sp.eye(3), "weak")
for a in range(4):
    for b in range(a, 4):
        matrix = sp.zeros(dimension)
        matrix[22+a, 22+b] = matrix[22+b, 22+a] = 1
        add_matrix(matrix, f"neutral_{a}{b}")
two_copy_forms(26, sp.eye(2), "charged_real")
matrix = sp.zeros(dimension)
matrix[26:28, 28:30] = J
matrix[28:30, 26:28] = J.T
add_matrix(matrix, "charged_imaginary_cross")

null_basis_ok = all(sum(value * form.get(col, 0) for col, value in row.items()) == 0
                    for row in constraints for form in forms)
basis_rank = modular_rank(forms)
constraint_rank = modular_rank(constraints)
verify("explicit_20_dimensional_rational_invariant_basis", null_basis_ok and basis_rank == 20,
       basis_rank=basis_rank, labels=labels)
verify("full_junction_exact_dimension_certificate", constraint_rank == 445 and null_basis_ok and basis_rank == 20,
       symmetric_unknowns=len(upper), nonzero_constraint_rows=len(constraints), prime=1000003,
       rank_mod_prime=constraint_rank, nullity_over_Q=len(upper)-constraint_rank,
       proof="Modular rank <= rational rank <= 465 minus explicit independent rational null vectors.")

# Physical charge-normalized Gram weights, independently computed as traces.
def rotation(n, i, j):
    out = sp.zeros(n)
    out[i, j], out[j, i] = 1, -1
    return out


M12, M34 = rotation(5, 0, 1), rotation(5, 2, 3)
left3, right3 = (M12 + M34)/2, (M12 - M34)/2
Xps = sp.diag(1, 1, 1, -3)/6
tc = sp.diag(1, -1, 0)/2
weights = {
    "short_X": 2 * sp.trace(Xps * Xps),
    "short_weak_L": 2 * sp.trace((sp.diag(1, -1)/2)**2),
    "short_weak_R": 2 * sp.trace((sp.diag(1, -1)/2)**2),
    "long_Spin5_photon": -sp.trace((left3 + right3)**2),
    "long_colour": 2 * sp.trace(tc * tc),
}
verify("physical_generator_trace_weights",
       weights == {"short_X": sp.Rational(2,3), "short_weak_L": 1,
                   "short_weak_R": 1, "long_Spin5_photon": 2, "long_colour": 1},
       weights={k: str(v) for k,v in weights.items()})

# Existing supplied long-X Gram weight is one, not inferred from Spin5.
b, ew, ec, v = sp.symbols("b epsilon_weak epsilon_colour v", real=True)
y = (b*b - 1)/(b*b + 1)
Zgamma = b * (sp.Rational(17,3) + 2 * ew * y)
Zcolour = b * (2 + ec * y)
g_gamma = sp.simplify(v * sp.diff(Zgamma, b).subs(b, 1) / Zgamma.subs(b, 1))
g_colour = sp.simplify(v * sp.diff(Zcolour, b).subs(b, 1) / Zcolour.subs(b, 1))
jac = sp.Matrix([g_gamma, g_colour]).jacobian([ew, ec])
verify("unchanged_reference_kinetic_norms_and_changed_responses",
       Zgamma.subs(b,1) == sp.Rational(17,3) and Zcolour.subs(b,1) == 2
       and sp.simplify(jac - sp.diag(sp.Rational(6,17)*v, v/2)) == sp.zeros(2),
       g_gamma=str(g_gamma), g_colour=str(g_colour), response_jacobian=str(jac),
       determinant=str(sp.factor(jac.det())), rank="2 for v != 0")
verify("positive_bulk_comparison_factor_algebra",
       sp.simplify(y.subs(b,1)) == 0 and sp.diff(y,b).subs(b,1) == 1,
       proof="For b>0, |b^2-1| < b^2+1; hence 1+epsilon*y > 1-|epsilon| > 0 for |epsilon|<1.")

sources = [
    "audits/SIZE_RESPONSE_SCOPE_2026-09-10.md",
    "audits/PHYSICAL_GAUGE_NORMALIZATION_NEXT_2026-09-08.md",
    "audits/MATCHING_COMPLETION_OBSTRUCTION_2026-09-08.md",
    "audits/FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md",
    "audits/FOUNDATION_ACTION_GRAPH_2026-09-07.md",
]
report = {
    "date": "2026-09-10", "scope": "finite exact algebra, no vacuum or empirical test",
    "all_pass": all(x["pass"] for x in results), "checks": results,
    "source_sha256": {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in sources},
    "limitations": [
        "Completeness applies only to the frozen curvature-bilinear sector.",
        "Function counts are not counts of independently observable parameters.",
        "No all-order quantum action, ultraviolet completion or stable observed vacuum is constructed.",
        "The bulk response comparison preserves reference quadratic data; generic boundary additions need not.",
    ],
}
output = Path(__file__).with_suffix(".json")
output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
print(json.dumps({"all_pass": report["all_pass"], "checks": len(results),
                  "junction_nullity": len(upper)-constraint_rank,
                  "response_jacobian_determinant": str(sp.factor(jac.det())),
                  "output": str(output)}))
if not report["all_pass"]:
    raise SystemExit(1)
