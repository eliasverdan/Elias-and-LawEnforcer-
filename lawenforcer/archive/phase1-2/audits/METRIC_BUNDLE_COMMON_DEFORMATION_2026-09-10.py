"""Exact algebra for the bounded common-deformation audit, not a physical test."""
from pathlib import Path
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tmp" / "restriction_runtime_2026-09-09"))
import sympy as S

checks = {}


def record(name, condition):
    checks[name] = bool(condition)
    if not condition:
        raise AssertionError(name)


def symmetric_basis(n):
    result = []
    for i in range(n):
        for j in range(i, n):
            m = S.zeros(n)
            m[i, j] = 1
            m[j, i] = 1
            result.append(m)
    return result


def dewitt(q, h, k, lam):
    qi = q.inv()
    return S.trace(qi * h * qi * k) + lam * S.trace(qi * h) * S.trace(qi * k)


lam = S.symbols("lambda", real=True)
a, c = S.symbols("a c", positive=True)
q = S.diag(-1, 1, 1, 1)
basis = symmetric_basis(4)
gram = S.Matrix([[dewitt(q, h, k, lam) for k in basis] for h in basis])
record("ten_dimensional_gram_determinant", S.simplify(gram.det() + 64 * (1 + 4 * lam)) == 0)
ray_gram = S.Matrix([[dewitt(c * q, c * h, c * k, lam) for k in basis] for h in basis])
record("ray_pullback_isometry_all_basis_pairs", S.simplify(ray_gram - gram) == S.zeros(10))

h = sum((x * b for x, b in zip(S.symbols("h0:10"), basis)), S.zeros(4))
k = sum((x * b for x, b in zip(S.symbols("k0:10"), basis)), S.zeros(4))
A, B = q.inv() * h, q.inv() * k
A0 = A - S.trace(A) * S.eye(4) / 4
B0 = B - S.trace(B) * S.eye(4) / 4
ds, dt = S.symbols("ds dt")
X, Y = 2 * ds * S.eye(4) + A0, 2 * dt * S.eye(4) + B0
split = S.trace(X * Y) + lam * S.trace(X) * S.trace(Y)
record("trace_shape_product_metric", S.expand(split - S.trace(A0 * B0) - 16 * (1 + 4 * lam) * ds * dt) == 0)

# An arbitrary endomorphism and nontrivial positive metric test cancellation.
H = S.diag(*range(1, 11))
E = S.Matrix(10, 10, S.symbols("e0:100"))
record("endomorphism_adjoint_homothety_cancellation", S.simplify((a * H).inv() * E.T * (a * H) - H.inv() * E.T * H) == S.zeros(10))


def rotation(i, j, n=10):
    m = S.zeros(n)
    m[i, j], m[j, i] = 1, -1
    return m


generators = [rotation(i, j) for start, end in [(0, 6), (6, 10)] for i in range(start, end) for j in range(i + 1, end)]
Pplus, Pminus = S.diag(*([1] * 6 + [0] * 4)), S.diag(*([0] * 6 + [1] * 4))
Bplus = S.Matrix([[-S.trace(Pplus * x * Pplus * y) for y in generators] for x in generators])
Bminus = S.Matrix([[-S.trace(Pminus * x * Pminus * y) for y in generators] for x in generators])
record("independent_natural_compact_block_forms", Bplus.rank() == 15 and Bminus.rank() == 6 and Bplus + Bminus == 2 * S.eye(21))

# so(4) splits into two commuting three-dimensional ideals.
J = lambda i, j: rotation(i, j, 4)
left = [J(0, 1) + J(2, 3), J(0, 2) - J(1, 3), J(0, 3) + J(1, 2)]
right = [J(0, 1) - J(2, 3), J(0, 2) + J(1, 3), J(0, 3) - J(1, 2)]
commute = all(x * y - y * x == S.zeros(4) for x in left for y in right)
orthogonal = all(S.trace(x * y) == 0 for x in left for y in right)
independent = S.Matrix.hstack(*(m.reshape(16, 1) for m in left + right)).rank() == 6
record("oriented_four_plane_two_independent_ideals", commute and orthogonal and independent)

gstar = gram.subs(lam, -S.Rational(1, 2))
volume_squared_ratio = S.factor((a * gstar).det() / gstar.det())
record("homothety_absolute_density_power_five", volume_squared_ratio == a**10 and S.sqrt(a**10) == a**5)

ep, ec = S.symbols("epsilon_p epsilon_c", real=True)
fp = a**5 * (1 + ep * (a - 1) / (a + 1))
fc = a**5 * (1 + ec * (a - 1) / (a + 1))
response_p = S.simplify((a * S.diff(fp, a) / fp).subs(a, 1))
response_c = S.simplify((a * S.diff(fc, a) / fc).subs(a, 1))
record("same_reference_independent_scalar_response", fp.subs(a, 1) == 1 and fc.subs(a, 1) == 1 and response_p == 5 + ep / 2 and response_c == 5 + ec / 2)

files = [Path(__file__), ROOT / "canon" / "FOUNDATION_CONTRACT_v94.md", ROOT / "canon" / "CONSTRUCTION_CORRECTIONS_2026-09-07.md"]
result = {
    "scope": "Exact algebra only; no physical mode, action, vacuum or observable validation.",
    "checks": checks,
    "passed": sum(checks.values()),
    "total": len(checks),
    "gram_determinant": str(S.factor(gram.det())),
    "density_ratio": str(S.sqrt(volume_squared_ratio)),
    "independent_response_difference": str(S.simplify(response_p - response_c)),
    "source_sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
}
output = Path(__file__).with_suffix(".json")
output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
print(json.dumps(result, indent=2))
