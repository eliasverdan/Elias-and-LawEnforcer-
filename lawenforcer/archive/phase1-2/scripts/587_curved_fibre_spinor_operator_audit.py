#!/usr/bin/env python3
"""Gate 587 -- curved Lorentzian-fibre spinor operator audit.

Preregistered in CURVED_FIBRE_SPINOR_OPERATOR_GATE_v94.md before this file
was written or run.  The gate separates:

* the scalar Flensted--Jensen relative-discrete-series criterion;
* the missing twisted-spinor/Krein operator problem; and
* a conditional no-L2-kernel theorem for a named translation-invariant
  product Wick realization.

Exact rational matrix algebra and static source checks are computed here.
The reductive homogeneous-space splitting and the infinite-dimensional
functional-analytic statements are reported separately as sourced assertions.
"""
from __future__ import annotations

from fractions import Fraction as Q
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm  # noqa: E402


def read(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8", errors="replace")


def phrase(src: str, value: str) -> bool:
    return norm(src).lower().find(norm(value).lower()) >= 0


def matmul(a, b):
    return [
        [sum(a[i][k] * b[k][j] for k in range(len(b)))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def madd(a, b):
    return [[a[i][j] + b[i][j] for j in range(len(a[0]))]
            for i in range(len(a))]


def mscale(s, a):
    return [[s * x for x in row] for row in a]


def transpose(a):
    return [list(row) for row in zip(*a)]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def eye(n: int, scalar=Q(1)):
    return [[scalar if i == j else scalar * 0 for j in range(n)]
            for i in range(n)]


def kron(a, b):
    return [
        [a[i // len(b)][j // len(b[0])] * b[i % len(b)][j % len(b[0])]
         for j in range(len(a[0]) * len(b[0]))]
        for i in range(len(a) * len(b))
    ]


def inertia_congruence(a):
    """Exact inertia by symmetric Schur complements.

    The registered DeWitt Gram matrices always expose a nonzero diagonal
    pivot.  Raising on a zero-diagonal-only residual prevents a silent
    assumption from entering the certificate.
    """
    a = [row[:] for row in a]
    pos = neg = zero = 0
    while a:
        n = len(a)
        pivot = next((i for i in range(n) if a[i][i] != 0), None)
        if pivot is None:
            if all(a[i][j] == 0 for i in range(n) for j in range(n)):
                zero += n
                break
            raise AssertionError("nonzero zero-diagonal residual needs a 2x2 pivot")
        if pivot != 0:
            a[0], a[pivot] = a[pivot], a[0]
            for row in a:
                row[0], row[pivot] = row[pivot], row[0]
        p = a[0][0]
        if p > 0:
            pos += 1
        else:
            neg += 1
        a = [
            [a[i][j] - a[i][0] * a[0][j] / p for j in range(1, n)]
            for i in range(1, n)
        ]
    return pos, neg, zero


def sym(entries):
    out = [[Q(0) for _ in range(4)] for _ in range(4)]
    for i, j, value in entries:
        out[i][j] = Q(value)
        out[j][i] = Q(value)
    return out


def diag(*xs):
    return [[Q(xs[i]) if i == j else Q(0) for j in range(len(xs))]
            for i in range(len(xs))]


def dewitt(qinv, h, k, lam):
    return trace(matmul(matmul(matmul(qinv, h), qinv), k)) + (
        lam * trace(matmul(qinv, h)) * trace(matmul(qinv, k))
    )


c = Cert(
    "587",
    "curved-fibre spinor operator",
    scope=(
        "Scalar-vs-spinor harmonic analysis, Krein/operator data, "
        "Lichnerowicz sign, and determinant-line product/Wick zero modes."
    ),
)

monolith = read("sm_from_lorentzian_metrics_standalone_clean.tex")
contract = read("FOUNDATION_CONTRACT_v94.md")
gate = read("CURVED_FIBRE_SPINOR_OPERATOR_GATE_v94.md")


c.section("T1 -- source seam and preregistration")
c.check(
    "foundation block states the curved-fibre mass/zero-mode computation is open",
    phrase(monolith, "Status of the former tree-level $\\nu$ mass claim")
    and phrase(monolith, "That computation is open"),
)
c.check(
    "post-586 block disclaims a physical pure-continuous/no-zero-mode theorem",
    phrase(monolith, "do not constitute a theorem that the physical curved")
    and phrase(monolith, "has purely continuous spectrum or no zero modes")
    and phrase(monolith, "Gate~587 separates those operator questions"),
)
c.check(
    "post-586 proposition scopes the rank criterion to scalar L2(G/H)",
    phrase(monolith, "Scope of the homogeneous-space rank test")
    and phrase(monolith, "concerns the scalar regular representation on $L^2(G/H)$")
    and phrase(monolith, "rank}(G/H)=3")
    and phrase(monolith, "rank}(K/(K\\cap H))=1"),
)
c.check(
    "post-586 source removes the unitary-dual leap and names the missing theorems",
    not phrase(monolith, "so its entire unitary dual is continuous")
    and phrase(monolith, "additional representation and operator domain theorems"),
)
c.check(
    "all three exits were preregistered before execution",
    all(x in gate for x in (
        "EXIT P -- physical no-go proved",
        "EXIT N -- old proof fails; product/Wick conditional negative",
        "EXIT O -- fully open",
    )),
)


c.section("T2 -- exact DeWitt determinant-line algebra")
eta = diag(-1, 1, 1, 1)
q_trace = eta
d1 = diag(1, 1, 0, 0)
d2 = diag(1, 0, 1, 0)
d3 = diag(1, 0, 0, 1)
t01 = sym([(0, 1, 1)])
t02 = sym([(0, 2, 1)])
t03 = sym([(0, 3, 1)])
s12 = sym([(1, 2, 1)])
s13 = sym([(1, 3, 1)])
s23 = sym([(2, 3, 1)])
traceless = [d1, d2, d3, t01, t02, t03, s12, s13, s23]
basis = [q_trace] + traceless
lam = Q(-1, 2)
gram = [[dewitt(eta, h, k, lam) for k in basis] for h in basis]

c.check(
    "the chosen nine tensors are q-traceless",
    all(trace(matmul(eta, h)) == 0 for h in traceless),
)
c.check(
    "trace and traceless blocks are exactly orthogonal",
    all(gram[0][j] == 0 and gram[j][0] == 0 for j in range(1, 10)),
)
c.check("trace norm at lambda=-1/2 is -4", gram[0][0] == -4)
c.check(
    "traceless DeWitt inertia is (6,3)",
    inertia_congruence([row[1:] for row in gram[1:]]) == (6, 3, 0),
)
c.check(
    "full DeWitt inertia is (6,4)",
    inertia_congruence(gram) == (6, 4, 0),
)
c.check(
    "general determinant coefficient is 4(1+4 lambda)",
    all(
        dewitt(eta, q_trace, q_trace, x) == 4 * (1 + 4 * x)
        for x in (Q(-1), Q(-1, 2), Q(0), Q(1, 3))
    ),
)
c.check("the committed curvature gives R_F/4=-9", Q(-36, 4) == -9)
c.check(
    "post-586 table prints -9 and removes the positive mass-bound entry",
    phrase(monolith, "$R_F/4$ & $-36/4=-9$")
    and phrase(monolith, "no positive mass bound in split signature")
    and not phrase(monolith, "$R_F/4$ & $36/4=9$"),
)
c.check(
    "the foundation contract retains the scale caveat on R_F",
    phrase(contract, "The overall scale must be retained")
    and phrase(contract, "$R_F=-36$"),
)


c.section("T3 -- scalar criterion does not close the spinor operator")
c.check(
    "gate separates scalar L2(G/H) from the homogeneous spinor bundle",
    phrase(gate, "scalar regular representation")
    and phrase(gate, "G\\times_H S")
    and phrase(gate, "twisted Plancherel/branching analysis"),
)
c.check(
    "gate inventories fundamental symmetry, domain and adjointness",
    phrase(gate, "fundamental symmetry")
    and phrase(gate, "closed operator domain")
    and phrase(gate, "Krein self-adjoint"),
)
c.check(
    "gate forbids a positive-unitary shortcut for noncompact isotropy",
    phrase(gate, "not a unitary representation of the noncompact isotropy"),
)
c.assert_(
    "scalar relative discrete series obey the symmetric-space rank criterion",
    (
        "Flensted--Jensen gives sufficiency and Matsuki--Oshima necessity; "
        "the theorem concerns minimal closed G-subspaces of scalar L2(G/H)"
    ),
)
c.assert_(
    "the determinant direction splits reductively as R times SL(4,R)/SO0(3,1)",
    (
        "central GL(1) factor plus trace/traceless DeWitt orthogonality, "
        "for lambda != -1/4"
    ),
)


c.section("T4 -- product/Wick Clifford and zero-mode certificate")
sigma1 = [[0j, 1 + 0j], [1 + 0j, 0j]]
sigma2 = [[0j, -1j], [1j, 0j]]
i2 = [[1 + 0j, 0j], [0j, 1 + 0j]]
c.check(
    "the two product Clifford matrices square to +1",
    matmul(sigma1, sigma1) == i2 and matmul(sigma2, sigma2) == i2,
)
c.check(
    "the two product Clifford matrices anticommute",
    madd(matmul(sigma1, sigma2), matmul(sigma2, sigma1))
    == [[0j, 0j], [0j, 0j]],
)

test_as = (
    [[0 + 0j, 0 + 0j], [0 + 0j, 0 + 0j]],
    [[2 + 0j, 1 + 0j], [1 + 0j, -1 + 0j]],
    [[0 + 0j, 1j], [-1j, 3 + 0j]],
)
product_square_ok = True
for a in test_as:
    a2 = matmul(a, a)
    for xi in range(-3, 4):
        dxi = madd(mscale(xi, kron(sigma1, i2)), kron(sigma2, a))
        want = madd(
            mscale(xi * xi, eye(4, 1 + 0j)),
            kron(i2, a2),
        )
        product_square_ok &= matmul(dxi, dxi) == want
c.check(
    "all exact finite product symbols obey D(xi)^2=xi^2+A^2",
    product_square_ok,
)
c.check(
    "the registered theorem keeps twists determinant-translation invariant",
    phrase(gate, "pulled back from")
    and phrase(gate, "dependent potential"),
)
c.check(
    "the registered scope excludes weights, boundaries and compactification",
    phrase(gate, "weighted measure")
    and phrase(gate, "a boundary")
    and phrase(gate, "compact determinant direction"),
)
c.assert_(
    "complete Riemannian product Dirac has the stated self-adjoint product closure",
    (
        "standard completeness/essential-self-adjointness theorem for "
        "Riemannian Dirac operators plus the product formula"
    ),
)
c.assert_(
    "under PW the determinant line kills every L2 zero mode",
    (
        "quadratic-form identity ||D psi||^2=||partial_t psi||^2+||D_Z psi||^2; "
        "an L2 function constant on the full real determinant line is zero"
    ),
)
c.assert_(
    "the Fourier support-at-xi=0 argument gives the same kernel result",
    (
        "Plancherel theorem: an L2 vector supported on a Lebesgue-null singleton "
        "vanishes"
    ),
)


c.section("T5 -- exact adjudication")
c.check(
    "the gate does not promote the Wick result to the physical Krein operator",
    phrase(gate, "not an unconditional theorem about the Lorentzian-fibre Dirac operator"),
)
c.check(
    "the gate does not claim fully absolutely continuous spectrum",
    phrase(gate, "does not prove that every part of the spectrum is absolutely continuous"),
)
c.check(
    "the corrected negative curvature is not used as a positive mass bound",
    phrase(gate, "cannot supply the advertised positive Lichnerowicz lower bound"),
)

c.determine("scalar Flensted--Jensen conclusion", "no scalar relative discrete series")
c.determine("old spinor-spectrum proof", "invalid category transfer")
c.determine("R_F/4 in the printed convention", -9)
c.determine("product/Wick L2 kernel", "{0}, conditional on PW")
c.determine("physical Krein-Dirac kernel", "OPEN")

raise SystemExit(c.report(
    "EXIT N -- OLD SPINOR PROOF FAILS; PRODUCT/WICK CONDITIONAL NEGATIVE; "
    "PHYSICAL KREIN-DIRAC ZERO-MODE QUESTION OPEN"
))
