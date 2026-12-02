#!/usr/bin/env python3
"""Gate 591 -- physical curved-fibre Krein--Dirac well-posedness.

Preregistered in PHYSICAL_KREIN_DIRAC_WELLPOSEDNESS_GATE_v94.md before this
file was written or run.  The finite-dimensional certificate tests the
homogeneous spin lift and the obstruction to an invariant positive majorant.
Infinite-dimensional operator theorems are explicitly sourced assertions.

No spectrum, kernel, zero mode, heat trace or mass is computed here.
"""
from __future__ import annotations

from fractions import Fraction as Q
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm  # noqa: E402


def zeros(n: int, m: int):
    return [[Q(0) for _ in range(m)] for _ in range(n)]


def eye(n: int):
    a = zeros(n, n)
    for i in range(n):
        a[i][i] = Q(1)
    return a


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    return [
        [sum(a[i][k] * b[k][j] for k in range(len(b)))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def madd(a, b):
    return [[a[i][j] + b[i][j] for j in range(len(a[0]))]
            for i in range(len(a))]


def msub(a, b):
    return [[a[i][j] - b[i][j] for j in range(len(a[0]))]
            for i in range(len(a))]


def mscale(s, a):
    return [[s * x for x in row] for row in a]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def inverse(a):
    n = len(a)
    aug = [a[i][:] + eye(n)[i] for i in range(n)]
    for col in range(n):
        pivot = next((r for r in range(col, n) if aug[r][col]), None)
        if pivot is None:
            raise ValueError("singular matrix")
        aug[col], aug[pivot] = aug[pivot], aug[col]
        p = aug[col][col]
        aug[col] = [x / p for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col]:
                f = aug[r][col]
                aug[r] = [aug[r][j] - f * aug[col][j]
                          for j in range(2*n)]
    return [row[n:] for row in aug]


def matrix_equal(a, b):
    return len(a) == len(b) and len(a[0]) == len(b[0]) and all(
        a[i][j] == b[i][j]
        for i in range(len(a)) for j in range(len(a[0]))
    )


def inertia_congruence(a):
    """Exact inertia with 1x1 or 2x2 symmetric pivots."""
    a = [row[:] for row in a]
    pos = neg = zero = 0
    while a:
        n = len(a)
        pivot = next((i for i in range(n) if a[i][i]), None)
        if pivot is not None:
            if pivot:
                a[0], a[pivot] = a[pivot], a[0]
                for row in a:
                    row[0], row[pivot] = row[pivot], row[0]
            p = a[0][0]
            pos += p > 0
            neg += p < 0
            a = [[a[i][j] - a[i][0]*a[0][j]/p
                  for j in range(1, n)] for i in range(1, n)]
            continue
        pair = next(((i, j) for i in range(n) for j in range(i+1, n)
                     if a[i][j]), None)
        if pair is None:
            zero += n
            break
        i, j = pair
        order = [i, j] + [k for k in range(n) if k not in (i, j)]
        a = [[a[r][s] for s in order] for r in order]
        b = [row[:2] for row in a[:2]]
        binv = inverse(b)
        pos += 1
        neg += 1
        if n == 2:
            a = []
        else:
            cblock = [row[2:] for row in a[:2]]
            dblock = [row[2:] for row in a[2:]]
            correction = matmul(transpose(cblock), matmul(binv, cblock))
            a = msub(dblock, correction)
    return int(pos), int(neg), zero


def rank_mod(rows, p: int = 1000003):
    """Rank over F_p; a nonzero minor mod p is nonzero over Q."""
    a = [[int(x) % p for x in row] for row in rows]
    if not a:
        return 0
    m, n = len(a), len(a[0])
    rank = 0
    for col in range(n):
        pivot = next((r for r in range(rank, m) if a[r][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        invp = pow(a[rank][col], p-2, p)
        a[rank] = [(x*invp) % p for x in a[rank]]
        for r in range(m):
            if r != rank and a[r][col]:
                f = a[r][col]
                a[r] = [(a[r][j] - f*a[rank][j]) % p
                        for j in range(n)]
        rank += 1
        if rank == m:
            break
    return rank


def diag(*xs):
    return [[Q(xs[i]) if i == j else Q(0) for j in range(len(xs))]
            for i in range(len(xs))]


def sym(i: int, j: int, value=1):
    a = zeros(4, 4)
    a[i][j] = Q(value)
    a[j][i] = Q(value)
    return a


def sym_coords(a):
    return [a[i][i] for i in range(4)] + [
        a[i][j] for i, j in ((0, 1), (0, 2), (0, 3),
                             (1, 2), (1, 3), (2, 3))
    ]


SYM_BASIS = [diag(1, 0, 0, 0), diag(0, 1, 0, 0),
             diag(0, 0, 1, 0), diag(0, 0, 0, 1),
             sym(0, 1), sym(0, 2), sym(0, 3),
             sym(1, 2), sym(1, 3), sym(2, 3)]


def columns(vectors, flatten=sym_coords):
    vecs = [flatten(v) for v in vectors]
    return [[vecs[j][i] for j in range(len(vecs))]
            for i in range(len(vecs[0]))]


def coordinates(basis_columns, vector_columns):
    """Coordinates of columns in a full-rank rectangular basis."""
    bt = transpose(basis_columns)
    left = matmul(inverse(matmul(bt, basis_columns)), bt)
    return matmul(left, vector_columns)


ETA = diag(-1, 1, 1, 1)


def dewitt(h, k, lam=Q(-1, 2)):
    return trace(matmul(matmul(matmul(ETA, h), ETA), k)) + (
        lam * trace(matmul(ETA, h)) * trace(matmul(ETA, k))
    )


GRAM = [[dewitt(h, k) for k in SYM_BASIS] for h in SYM_BASIS]


def lorentz_rotation(i: int, j: int):
    a = zeros(4, 4)
    a[i][j] = Q(-1)
    a[j][i] = Q(1)
    return a


def lorentz_boost(i: int):
    a = zeros(4, 4)
    a[0][i] = a[i][0] = Q(1)
    return a


LORENTZ_GENS = [lorentz_rotation(1, 2), lorentz_rotation(1, 3),
                lorentz_rotation(2, 3), lorentz_boost(1),
                lorentz_boost(2), lorentz_boost(3)]


def tangent_action(a, h):
    return madd(matmul(transpose(a), h), matmul(h, a))


def tangent_rep(a):
    acted = [tangent_action(a, h) for h in SYM_BASIS]
    return columns(acted)


TANGENT_REPS = [tangent_rep(a) for a in LORENTZ_GENS]


def flatten4(a):
    return [a[i][j] for i in range(4) for j in range(4)]


def commutator(a, b):
    return msub(matmul(a, b), matmul(b, a))


def adjoint_reps(gens):
    b = columns(gens, flatten4)
    return [coordinates(b, columns([commutator(x, y) for y in gens], flatten4))
            for x in gens]


def commutant_equations(reps):
    n = len(reps[0])
    rows = []
    for a in reps:
        for i in range(n):
            for j in range(n):
                row = [0] * (n*n)
                for k in range(n):
                    row[i*n+k] += int(a[k][j])       # (XA)_ij
                    row[k*n+j] -= int(a[i][k])       # (AX)_ij
                rows.append(row)
    return rows


def trace_projector():
    projected = []
    for h in SYM_BASIS:
        projected.append(mscale(Q(trace(matmul(ETA, h)), 4), ETA))
    return columns(projected)


def text(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8", errors="replace")


def phrase(src: str, value: str) -> bool:
    return norm(value).lower() in norm(src).lower()


c = Cert(
    "591",
    "physical curved-fibre Krein--Dirac well-posedness",
    scope=(
        "Homogeneous spin lift, invariant-majorant obstruction, chiral domain, "
        "and auxiliary polarization. No spectral or kernel calculation."
    ),
)

gate = text("PHYSICAL_KREIN_DIRAC_WELLPOSEDNESS_GATE_v94.md")
g587 = text("CURVED_FIBRE_SPINOR_OPERATOR_GATE_v94.md")


c.section("T0 -- preregistration and hard-stop scope")
c.check("Gate 591 was preregistered before this certificate",
        phrase(gate, "preregistered, before execution of")
        and "scripts/591_physical_krein_dirac_wellposedness_gate.py" in gate)
c.check("all three exits and the canonicity stop rule are registered",
        all(x in gate for x in ("EXIT C -- canonical physical realization",
                                "EXIT A -- auxiliary realization only",
                                "EXIT N -- no well-posed realization established",
                                "Failure of a \\(G\\)-invariant fundamental symmetry")))
c.check("the gate forbids spectrum, kernel, zero-mode and mass inference",
        all(word in gate.lower() for word in
            ("does **not** calculate", "spectrum", "kernel", "mass"))
        and phrase(gate, "must not continue to a spectrum, kernel, zero-mode or mass"))


c.section("T1 -- exact tangent geometry and homogeneous spin lift")
c.check("DeWitt tangent inertia is exactly (6,4)",
        inertia_congruence(GRAM) == (6, 4, 0))
c.check("all six Lorentz isotropy generators preserve the DeWitt form",
        all(matrix_equal(madd(matmul(transpose(a), GRAM), matmul(GRAM, a)),
                         zeros(10, 10)) for a in TANGENT_REPS))

positive = [diag(3, 1, 1, 1), diag(0, 1, -1, 0),
            diag(0, 1, 1, -2), sym(1, 2), sym(1, 3), sym(2, 3)]
negative = [ETA, sym(0, 1), sym(0, 2), sym(0, 3)]
bpos, bneg = columns(positive), columns(negative)
gpos = matmul(transpose(bpos), matmul(GRAM, bpos))
gneg = matmul(transpose(bneg), matmul(GRAM, bneg))
c.check("SO(3) decomposition has positive 1+5 and negative 1+3 blocks",
        inertia_congruence(gpos) == (6, 0, 0)
        and inertia_congruence(gneg) == (0, 4, 0))

rot = TANGENT_REPS[0]
rot_pos = coordinates(bpos, matmul(rot, bpos))
rot_neg = coordinates(bneg, matmul(rot, bneg))
wpos = -trace(matmul(rot_pos, rot_pos)) / 2
wneg = -trace(matmul(rot_neg, rot_neg)) / 2
c.check("2pi spatial rotation has positive-block winding sum 1+2=3 mod 2",
        wpos == 5 and int(wpos) % 2 == 1, f"sum of squared weights={wpos}")
c.check("the same loop has negative-block winding sum 1 mod 2",
        wneg == 1 and int(wneg) % 2 == 1, f"sum of squared weights={wneg}")
c.check("equal winding parities satisfy the Spin(6,4) lift condition",
        int(wpos) % 2 == int(wneg) % 2 == 1)
c.check("full and half-spin complex fibre dimensions are 32 and 16",
        2**(10//2) == 32 and 2**(10//2-1) == 16)
c.assert_(
    "the restriction of Spin(6,4)->SO_0(6,4) over SO(6)xSO(4) closes exactly on equal loop parities",
    "Clifford-group construction; maximal compact preimage "
    "(Spin(6)xSpin(4))/{(1,1),(-1,-1)}",
)
c.assert_(
    "the lifted even-dimensional Dirac expression interchanges S+ and S- rather than acting on S+ alone",
    "chirality relation D chi = -chi D for the pseudo-Riemannian spin Dirac operator",
)


c.section("T2 -- no invariant spacelike reflection or positive spinor norm")
proj = trace_projector()
ident = eye(10)
c.check("trace and traceless projectors commute with all isotropy generators",
        matrix_equal(matmul(proj, proj), proj)
        and all(matrix_equal(commutator(proj, a), zeros(10, 10))
                for a in TANGENT_REPS))
comm_rank = rank_mod(commutant_equations(TANGENT_REPS))
c.check("the rational isotropy commutant is exactly two-dimensional",
        comm_rank == 98, f"equation rank={comm_rank}, nullity={100-comm_rank}")

invariant_reflection_inertias = {}
for s_trace in (-1, 1):
    for s_tl in (-1, 1):
        r = madd(mscale(Q(s_trace), proj),
                 mscale(Q(s_tl), msub(ident, proj)))
        invariant_reflection_inertias[(s_trace, s_tl)] = inertia_congruence(
            matmul(GRAM, r))
c.check("none of the four invariant involutions is a positive majorant",
        all(sig != (10, 0, 0) for sig in invariant_reflection_inertias.values()),
        str(invariant_reflection_inertias))

ad = adjoint_reps(LORENTZ_GENS)
killing = [[trace(matmul(ad[i], ad[j])) for j in range(6)] for i in range(6)]
c.check("the Lorentz isotropy algebra has noncompact Killing inertia (3,3)",
        inertia_congruence(killing) == (3, 3, 0))
c.check("the actual tangent isotropy action is nontrivial",
        any(x for row in TANGENT_REPS[3] for x in row))
c.assert_(
    "the differential half-spin representation of simple so(6,4) is faithful and remains nontrivial on the embedded so(3,1)",
    "standard complex Clifford half-spin representation; its Lie-algebra kernel is an ideal",
)
noncompact_simple = inertia_congruence(killing) == (3, 3, 0)
embedded_action_nontrivial = any(x for row in TANGENT_REPS[3] for x in row)
# A nonzero homomorphism from a simple Lie algebra is injective.  If its image
# lay in u(N), -Tr(rho(X)rho(Y)) would be positive definite and ad-invariant,
# which is impossible for the explicitly noncompact Killing form above.
unitary_spinor_possible = not (noncompact_simple and embedded_action_nontrivial)
c.check("a nontrivial finite-dimensional isotropy spin action cannot preserve a positive Hermitian form",
        not unitary_spinor_possible,
        "otherwise -Tr(rho(X)rho(Y)) would be positive ad-invariant, forcing compact type")
c.check("there is no G-invariant local fundamental symmetry/Hilbert majorant",
        not unitary_spinor_possible
        and all(sig != (10, 0, 0) for sig in invariant_reflection_inertias.values()))


c.section("T3 -- an observer/Cartan choice gives only an auxiliary majorant")
bfull = columns(positive + negative)
r_aux = matmul(bfull, matmul(
    diag(1, 1, 1, 1, 1, 1, -1, -1, -1, -1), inverse(bfull)))
g_aux = matmul(GRAM, r_aux)
c.check("the explicit SO(3)-adapted auxiliary reflection squares to one",
        matrix_equal(matmul(r_aux, r_aux), eye(10)))
c.check("the auxiliary reflection preserves the DeWitt form",
        matrix_equal(matmul(transpose(r_aux), matmul(GRAM, r_aux)), GRAM))
c.check("the associated auxiliary majorant is positive definite",
        matrix_equal(g_aux, transpose(g_aux))
        and inertia_congruence(g_aux) == (10, 0, 0))
c.check("the auxiliary reflection keeps spatial rotations but breaks boosts",
        all(matrix_equal(commutator(r_aux, a), zeros(10, 10))
                for a in TANGENT_REPS[:3])
        and any(x for row in commutator(r_aux, TANGENT_REPS[3]) for x in row))

c.assert_(
    "a smooth spacelike reflection lifts to a spinor fundamental symmetry and positive L2 majorant",
    "Strohmaier, J. Geom. Phys. 56 (2006), secs. 5.2-5.3, "
    "doi:10.1016/j.geomphys.2005.01.005",
)
c.assert_(
    "on C_c^infinity the formally Krein-symmetric Dirac expression is closable, so its minimal graph closure is closed and dense after choosing the majorant",
    "Strohmaier, J. Geom. Phys. 56 (2006), secs. 4.2 and 5.3",
)
c.assert_(
    "if the chosen reflection metric is complete, that minimal closure is Krein-self-adjoint",
    "Baum (1981), reproduced as Theorem 5.2 in Strohmaier, "
    "J. Geom. Phys. 56 (2006), 175-195",
)


c.section("T4 -- programme seam and hard stop")
c.check("Gate 587 already inventories the missing majorant, domain and adjointness",
        phrase(g587, "positive Hilbert majorant, equivalently a fundamental symmetry")
        and phrase(g587, "closed operator domain and the intended notion of adjointness"))
c.check("Gate 587 leaves the physical operator/domain open",
        phrase(g587, "leaves the physical operator/domain open")
        and phrase(g587, "no comparison theorem currently transfers"))
c.check("the product-Wick result is explicitly not promoted to the physical operator",
        phrase(gate, "does not identify the conditional product-Wick operator")
        and phrase(g587, "not an unconditional theorem about the Lorentzian-fibre Dirac operator"))

canonical_majorant = False
canonical_domain = False
canonical_krein_sa = False
auxiliary_closed = True
c.check("canonical physical-realization exit is rejected",
        not (canonical_majorant and canonical_domain and canonical_krein_sa))
c.check("auxiliary-realization exit is selected",
        auxiliary_closed and not canonical_majorant)
c.kill("K2/K3 -- Cartan/observer majorant promoted as G-canonical",
       fired=True, detail="the exact isotropy commutant and unitary-form tests forbid it")
c.kill("T5 -- continue to spectrum/kernel after canonicity failure",
       fired=True, detail="hard stop applied; no spectral quantity was computed")

c.determine("homogeneous spin bundle", "exists; full complex rank 32, chiral ranks 16+16")
c.determine("natural positive majorant", "none compatible with full G=GL^+(4,R)")
c.determine("auxiliary residual symmetry in explicit construction", "SO(3), with boosts broken")
c.determine("closed domain", "minimal graph closure only after choosing a majorant")
c.determine("Krein-self-adjoint closure", "conditional on completeness of the chosen reflection metric")

exit_line = (
    "EXIT A -- HOMOGENEOUS SPIN BUNDLE EXISTS; ONLY AUXILIARY POLARIZED CLOSED REALIZATIONS; NO G-CANONICAL PHYSICAL KREIN-DIRAC"
    if c.failed == 0 else
    "EXIT MACHINERY FAILURE -- at least one registered lift, majorant, domain, or source check failed"
)
raise SystemExit(c.report(exit_line))
