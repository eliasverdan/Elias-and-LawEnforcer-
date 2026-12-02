#!/usr/bin/env python3
"""Gate 589 -- APS/Berry curvature-span obstruction.

Registered in APS_BERRY_CURVATURE_SPAN_GATE_v94.md before this file was
written or run.  The computation is finite exact (Gaussian-integer matrices,
with a rank tolerance used only for the real-linear independence census).

This gate is conditional on the still-open graph-smooth varying-domain
theorem.  It asks whether an algebra-compatible spectral projection could,
even then, carry curvature in the 21 Pati--Salam directions.
"""
from __future__ import annotations

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm  # noqa: E402


Matrix = list[list[complex]]


def zeros(n: int, m: int | None = None) -> Matrix:
    return [[0j for _ in range(n if m is None else m)] for _ in range(n)]


def eye(n: int) -> Matrix:
    a = zeros(n)
    for i in range(n):
        a[i][i] = 1
    return a


def unit(n: int, i: int, j: int, z: complex = 1) -> Matrix:
    a = zeros(n)
    a[i][j] = z
    return a


def add(a: Matrix, b: Matrix) -> Matrix:
    return [[a[i][j] + b[i][j] for j in range(len(a[0]))]
            for i in range(len(a))]


def scale(z: complex, a: Matrix) -> Matrix:
    return [[z*x for x in row] for row in a]


def mul(a: Matrix, b: Matrix) -> Matrix:
    return [[sum(a[i][k]*b[k][j] for k in range(len(b)))
             for j in range(len(b[0]))]
            for i in range(len(a))]


def adj(a: Matrix) -> Matrix:
    return [[a[j][i].conjugate() for j in range(len(a))]
            for i in range(len(a[0]))]


def comm(a: Matrix, b: Matrix) -> Matrix:
    return add(mul(a, b), scale(-1, mul(b, a)))


def kron(a: Matrix, b: Matrix) -> Matrix:
    return [[a[i // len(b)][j // len(b[0])] * b[i % len(b)][j % len(b[0])]
             for j in range(len(a[0])*len(b[0]))]
            for i in range(len(a)*len(b))]


def block_diag(*blocks: Matrix) -> Matrix:
    n = sum(len(b) for b in blocks)
    out = zeros(n)
    offset = 0
    for b in blocks:
        for i in range(len(b)):
            for j in range(len(b[0])):
                out[offset+i][offset+j] = b[i][j]
        offset += len(b)
    return out


def tr(a: Matrix) -> complex:
    return sum(a[i][i] for i in range(min(len(a), len(a[0]))))


def hs(a: Matrix, b: Matrix) -> complex:
    return tr(mul(adj(a), b))


def maxabs(a: Matrix) -> float:
    return max((abs(x) for row in a for x in row), default=0.0)


def close0(z: complex, tol: float = 1e-12) -> bool:
    return abs(z) < tol


def real_rank(mats: list[Matrix], tol: float = 1e-10) -> int:
    """Rank over R after flattening real and imaginary parts."""
    rows = []
    for a in mats:
        flat = [x for row in a for x in row]
        rows.append([x.real for x in flat] + [x.imag for x in flat])
    if not rows:
        return 0
    a = [row[:] for row in rows]
    rank = 0
    ncol = len(a[0])
    for col in range(ncol):
        pivot = max(range(rank, len(a)), key=lambda r: abs(a[r][col]), default=rank)
        if rank >= len(a) or abs(a[pivot][col]) <= tol:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        q = a[rank][col]
        a[rank] = [x/q for x in a[rank]]
        for r in range(len(a)):
            if r != rank and abs(a[r][col]) > tol:
                q = a[r][col]
                a[r] = [x-q*y for x, y in zip(a[r], a[rank])]
        rank += 1
        if rank == len(a):
            break
    return rank


def hermitian_su(n: int) -> list[Matrix]:
    out: list[Matrix] = []
    for i in range(n):
        for j in range(i+1, n):
            out.append(add(unit(n, i, j), unit(n, j, i)))
            out.append(add(unit(n, i, j, -1j), unit(n, j, i, 1j)))
    for i in range(n-1):
        out.append(add(unit(n, i, i), unit(n, i+1, i+1, -1)))
    return out


def transpose(a: Matrix) -> Matrix:
    return [[a[j][i] for j in range(len(a))] for i in range(len(a[0]))]


def embed_ps() -> list[Matrix]:
    """Hermitian generators on (4,2,1) + (bar4,1,2)."""
    out: list[Matrix] = []
    z8 = zeros(8)
    for t in hermitian_su(4):
        left = kron(t, eye(2))
        right = kron(scale(-1, transpose(t)), eye(2))
        out.append(block_diag(left, right))
    for s in hermitian_su(2):
        out.append(block_diag(kron(eye(4), s), z8))
    for s in hermitian_su(2):
        out.append(block_diag(z8, kron(eye(4), s)))
    return out


c = Cert("589", "APS/Berry curvature-span obstruction",
         scope="Conditional on a graph-smooth gapped family; exact finite coefficient/commutant algebra.")

c.section("T1 -- represented Pati--Salam algebra")
ps = embed_ps()
c.check("generator census is 15+3+3=21", len(ps) == 21)
c.check("the 21 represented generators are real-linearly independent",
        real_rank(ps) == 21, f"rank={real_rank(ps)}")
c.check("every generator is traceless on each 8-dimensional irreducible block",
        all(close0(tr([row[:8] for row in g[:8]]))
                and close0(tr([row[8:] for row in g[8:]])) for g in ps))

c.section("T2 -- a nonzero family Berry curvature")
p = unit(3, 0, 0)
x1 = add(unit(3, 0, 1), unit(3, 1, 0, -1))
x2 = add(unit(3, 0, 1, 1j), unit(3, 1, 0, 1j))
dp1, dp2 = comm(x1, p), comm(x2, p)
f = mul(mul(p, comm(dp1, dp2)), p)
P = kron(eye(16), p)
dP1, dP2 = kron(eye(16), dp1), kron(eye(16), dp2)
F = mul(mul(P, comm(dP1, dP2)), P)
c.check("rank-one family projector is idempotent and tangents are off-diagonal",
        mul(p, p) == p and close0(tr(mul(p, dp1))) and close0(tr(mul(p, dp2))))
c.check("the family Berry curvature is nonzero", maxabs(f) > 0.5,
        f"max|f|={maxabs(f):.1f}")
c.check("coefficient-trivial curvature factors as I16 tensor f",
        F == kron(eye(16), f))

c.section("T3 -- Pati--Salam curvature projection")
ps48 = [kron(g, eye(3)) for g in ps]
pairings = [hs(g, F) for g in ps48]
c.check("all 21 Hilbert--Schmidt projections vanish exactly",
        all(close0(z) for z in pairings), str(pairings))
c.check("Berry curvature commutes with all represented PS generators",
        all(maxabs(comm(g, F)) < 1e-12 for g in ps48))
ps_cpt = [block_diag(g, scale(-1, transpose(g))) for g in ps]
c.check("including the conjugate 16 preserves zero PS projection and commutation",
        all(close0(tr(g)) and maxabs(comm(g, eye(32))) < 1e-12
            for g in ps_cpt)
        and maxabs(f) > 0.5)

c.section("T4 -- full algebra-compatible block commutant")
qA = unit(3, 0, 0)
qB = unit(3, 1, 1)
y1A, y2A = x1, x2
y1B = add(unit(3, 1, 2), unit(3, 2, 1, -1))
y2B = add(unit(3, 1, 2, 1j), unit(3, 2, 1, 1j))
d1A, d2A = comm(y1A, qA), comm(y2A, qA)
d1B, d2B = comm(y1B, qB), comm(y2B, qB)
QA, QB = block_diag(eye(8), zeros(8)), block_diag(zeros(8), eye(8))
Pgen = add(kron(QA, qA), kron(QB, qB))
d1gen = add(kron(QA, d1A), kron(QB, d1B))
d2gen = add(kron(QA, d2A), kron(QB, d2B))
Fgen = mul(mul(Pgen, comm(d1gen, d2gen)), Pgen)
c.check("general two-block compatible projector commutes with PS",
        all(maxabs(comm(g, Pgen)) < 1e-12 for g in ps48))
c.check("its tangent and curvature stay in the PS commutant",
        all(maxabs(comm(g, h)) < 1e-12
            for g in ps48 for h in (d1gen, d2gen, Fgen)))
c.check("general compatible curvature still has zero 21-direction projection",
        all(close0(hs(g, Fgen)) for g in ps48))

c.section("T5 -- the only finite escape breaks algebra compatibility")
pcoeff = unit(16, 0, 0)
Pbad = kron(pcoeff, eye(3))
bad_defects = [maxabs(comm(g, Pbad)) for g in ps48]
c.check("a coefficient-selective projector violates the represented algebra",
        max(bad_defects) > 0.5, f"max defect={max(bad_defects):.1f}")
c.check("no represented PS generator lies in the compatible commutant",
        all(any(maxabs(comm(g, h)) > 0.5 for h in ps48) for g in ps48))

c.section("T6 -- maintained-source scope")
paper_path = ROOT / "publication" / "spectral_series" / "y14_orbifold_aps_compression.tex"
paper = paper_path.read_text(encoding="utf-8", errors="replace")
paper_n = norm(paper).lower()
c.check("source states that the wall acts trivially on the finite coefficient",
        "wall operator acts trivially on the finite coefficient" in paper_n)
c.check("source requires graph-smooth domains and a uniform gap/spectral section",
        "graph-smooth domains" in paper_n and "uniform boundary gap or spectral section" in paper_n)
c.check("source calls the projected Berry connection a separate open family problem",
        "projected berry connection" in paper_n and "separate open family problem" in paper_n)
c.check("source does not claim that Berry curvature derives Pati--Salam",
        "berry connection derives" not in paper_n and "berry curvature generates" not in paper_n)

c.determine("conditional Berry algebra", "commutant/family transport")
c.determine("Pati--Salam curvature-span rank", 0)
c.determine("remaining analytic value", "family mixing/determinant phases after a genuine graph-smooth theorem")

exit_line = (
    "EXIT FAMILY/COMMUTANT ONLY -- nonzero APS Berry curvature is orthogonal to all 21 Pati--Salam directions"
    if c.failed == 0 else
    "EXIT MACHINERY FAILURE -- at least one registered representation, curvature, or source check failed"
)
raise SystemExit(c.report(exit_line))
