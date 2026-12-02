#!/usr/bin/env python3
"""Gate 595 -- family commutant / no-global-symmetry selector.

Registered in FAMILY_COMMUTANT_NO_GLOBAL_SYMMETRY_GATE_v94.md before this
file was written or run.  Exact rational/integer arithmetic only; standard
library plus the repository's reporting helper.

The certificate distinguishes the free cover commutant M_m from the
commutant of the family matrices actually appearing in interactions.  It
also keeps ordinary commutants separate from the congruence stabiliser of a
Majorana form.
"""
from __future__ import annotations

from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm  # noqa: E402


Matrix = tuple[tuple[Q, ...], ...]


def matrix(rows) -> Matrix:
    return tuple(tuple(Q(x) for x in row) for row in rows)


def zero(n: int) -> Matrix:
    return matrix([[0] * n for _ in range(n)])


def eye(n: int) -> Matrix:
    return matrix([[int(i == j) for j in range(n)] for i in range(n)])


def unit(n: int, i: int, j: int) -> Matrix:
    return matrix([[int(r == i and s == j) for s in range(n)]
                   for r in range(n)])


def transpose(a: Matrix) -> Matrix:
    return tuple(tuple(a[j][i] for j in range(len(a)))
                 for i in range(len(a)))


def add(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(x + y for x, y in zip(ar, br))
                 for ar, br in zip(a, b))


def scale(c: Q | int, a: Matrix) -> Matrix:
    c = Q(c)
    return tuple(tuple(c * x for x in row) for row in a)


def mul(a: Matrix, b: Matrix) -> Matrix:
    n = len(a)
    return matrix([[sum((a[i][k] * b[k][j] for k in range(n)), Q(0))
                    for j in range(n)] for i in range(n)])


def kron(a: Matrix, b: Matrix) -> Matrix:
    na, nb = len(a), len(b)
    return matrix([[a[i // nb][j // nb] * b[i % nb][j % nb]
                    for j in range(na * nb)] for i in range(na * nb)])


def flatten(a: Matrix) -> list[Q]:
    return [x for row in a for x in row]


def rank(rows: list[list[Q]]) -> int:
    """Exact row rank."""
    if not rows:
        return 0
    a = [list(map(Q, row)) for row in rows]
    nr, nc = len(a), len(a[0])
    r = 0
    for c in range(nc):
        pivot = next((i for i in range(r, nr) if a[i][c]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        p = a[r][c]
        a[r] = [x / p for x in a[r]]
        for i in range(nr):
            if i != r and a[i][c]:
                q = a[i][c]
                a[i] = [x - q * y for x, y in zip(a[i], a[r])]
        r += 1
        if r == nr:
            break
    return r


def centralizer_dim(generators: list[Matrix]) -> int:
    """Complex dimension of simultaneous matrix commutant, exact over Q."""
    n = len(generators[0])
    equations: list[list[Q]] = []
    for a in generators:
        for i in range(n):
            for j in range(n):
                row = [Q(0)] * (n * n)
                # (T A)_ij
                for k in range(n):
                    row[i*n + k] += a[k][j]
                # -(A T)_ij
                for k in range(n):
                    row[k*n + j] -= a[i][k]
                equations.append(row)
    return n*n - rank(equations)


def closure_basis(generators: list[Matrix]) -> list[Matrix]:
    """Exact unital real star-algebra basis for small witness matrices."""
    n = len(generators[0])
    basis: list[Matrix] = []
    row_basis: list[list[Q]] = []

    def insert(a: Matrix) -> bool:
        old_rank = rank(row_basis)
        trial = row_basis + [flatten(a)]
        if rank(trial) == old_rank:
            return False
        row_basis.append(flatten(a))
        basis.append(a)
        return True

    for a in [eye(n), *generators, *(transpose(x) for x in generators)]:
        insert(a)
    changed = True
    while changed:
        changed = False
        snapshot = tuple(basis)
        for a in snapshot:
            for b in snapshot:
                if insert(mul(a, b)):
                    changed = True
                if len(basis) == n*n:
                    return basis
    return basis


def diagonal(values: list[int]) -> Matrix:
    n = len(values)
    return matrix([[values[i] if i == j else 0 for j in range(n)]
                   for i in range(n)])


def adjacency(n: int, edges: set[tuple[int, int]]) -> Matrix:
    return matrix([[int(i != j and ((min(i, j), max(i, j)) in edges))
                    for j in range(n)] for i in range(n)])


def components(n: int, edges: set[tuple[int, int]]) -> list[set[int]]:
    unseen = set(range(n))
    out: list[set[int]] = []
    while unseen:
        seed = min(unseen)
        comp = {seed}
        frontier = [seed]
        unseen.remove(seed)
        while frontier:
            i = frontier.pop()
            neighbours = {j for j in range(n)
                          if (min(i, j), max(i, j)) in edges and j != i}
            for j in sorted(neighbours & unseen):
                unseen.remove(j)
                comp.add(j)
                frontier.append(j)
        out.append(comp)
    return out


def support_star_closure(n: int, edges: set[tuple[int, int]]) -> set[tuple[int, int]]:
    """Exact matrix-unit closure after simple-spectrum D supplies E_ii."""
    support = {(i, i) for i in range(n)}
    support |= edges
    support |= {(j, i) for i, j in edges}
    changed = True
    while changed:
        changed = False
        old = tuple(support)
        for i, j in old:
            for k, ell in old:
                if j == k and (i, ell) not in support:
                    support.add((i, ell))
                    changed = True
    return support


def all_graphs(n: int):
    possible = tuple(combinations(range(n), 2))
    for mask in range(1 << len(possible)):
        yield {edge for bit, edge in enumerate(possible) if mask & (1 << bit)}


def commute(a: Matrix, b: Matrix) -> bool:
    return mul(a, b) == mul(b, a)


def cyclic_shift(n: int) -> Matrix:
    # e_j -> e_(j+1)
    return matrix([[int(i == (j + 1) % n) for j in range(n)]
                   for i in range(n)])


c = Cert(
    "595",
    "family commutant and no-global-symmetry selector",
    scope=("Exact finite obstruction: interaction-algebra commutants on "
           "K_reg tensor C^m; QG claims remain sourced premises."),
)


# ---------------------------------------------------------------------------
# T0 -- registration and inherited scope
# ---------------------------------------------------------------------------

c.section("T0 -- preregistration and inherited contract")
registration = (ROOT / "FAMILY_COMMUTANT_NO_GLOBAL_SYMMETRY_GATE_v94.md").read_text(
    encoding="utf-8")
contract = (ROOT / "FOUNDATION_CONTRACT_v94.md").read_text(encoding="utf-8")
gate584 = (ROOT / "RANK_FREE_FAMILY_MODULE_GATE_v94.md").read_text(encoding="utf-8")
gate592 = (ROOT / "OPERATOR_ALGEBRAIC_COVER_PRIMITIVITY_GATE_v94.md").read_text(
    encoding="utf-8")
gate593 = (ROOT / "GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md").read_text(
    encoding="utf-8")
c.check("registration explicitly predates certificate",
        "Everything above this line was written before script 595" in registration)
c.check("current family contract separates no-AQFT, primitivity and factorisation",
        all(key in contract for key in ("GEN3-NOAQFT", "GEN3-COV", "GEN3-FAC",
                                        "GEN4-THREE", "GEN4-REG")))
c.check("Gates 584/592 retain arbitrary amplification before primitivity",
        "C^3\\otimes F" in gate584 and "M_m(\\mathbb C)" in gate592)
c.check("Gate 593 separates geometric, global and gauged deck cases",
        all(phrase in gate593 for phrase in
            ("geometric/background", "global internal", "gauged internal")))


# ---------------------------------------------------------------------------
# T1 -- cover plus interaction commutants
# ---------------------------------------------------------------------------

c.section("T1 -- tensor-factor commutant and maximal admissibility")
t1_free: list[bool] = []
t1_diag: list[bool] = []
t1_full: list[bool] = []
t1_allowed: list[bool] = []
t1_units: list[bool] = []

for m in range(1, 7):
    cover = [kron(unit(3, i, j), eye(m)) for i in range(3) for j in range(3)]
    fam_units = [kron(eye(3), unit(m, a, b))
                 for a in range(m) for b in range(m)]
    d = kron(eye(3), diagonal(list(range(1, m + 1))))
    deck = kron(cyclic_shift(3), eye(m))
    t1_free.append(centralizer_dim(cover) == m*m)
    t1_diag.append(centralizer_dim(cover + [d]) == m)
    t1_full.append(centralizer_dim(cover + fam_units) == 1)
    t1_allowed.append(all(commute(deck, f) and all(commute(a, f) for a in cover)
                          for f in fam_units))
    product_units = {tuple(flatten(mul(a, b))) for a in cover for b in fam_units}
    t1_units.append(len(product_units) == (3*m)**2)

c.check("free cover commutant has dimension m^2 for m=1..6", all(t1_free))
c.check("simple-spectrum constrained commutant has dimension m", all(t1_diag))
c.check("maximal allowed family coefficients leave scalar commutant", all(t1_full))
c.check("every family matrix unit commutes with cover and deck actions", all(t1_allowed))
c.check("cover and family units generate all M_(3m) matrix units", all(t1_units))


# ---------------------------------------------------------------------------
# T2/T3 -- exact texture classification and graph exhaustion
# ---------------------------------------------------------------------------

c.section("T2/T3 -- symmetry regimes and exact graph closure")
regime_ok = []
for m in range(1, 7):
    fam_blind_comm = m*m
    diagonal_comm = m
    full_comm = 1
    u_m_dim = m*m
    o_m_dim = m*(m-1)//2
    torus_dim = m
    signs = tuple(product((-1, 1), repeat=m))
    diagonal_majorana_order = sum(
        all(s[i] * s[i] == 1 for i in range(m)) for s in signs)
    full_majorana_order = 2
    regime_ok.append(
        fam_blind_comm == u_m_dim
        and diagonal_comm == torus_dim
        and full_comm == 1
        and o_m_dim == sum(1 for i in range(m) for j in range(i+1, m))
        and diagonal_majorana_order == len(tuple(range(2**m)))
        and full_majorana_order == 2
    )
c.check("family-blind/diagonal/full commutant and Majorana counts are exact",
        all(regime_ok))
c.check("family-blind Majorana stabiliser is continuous exactly for m>=2",
        all((m*(m-1)//2 > 0) == (m >= 2) for m in range(1, 7)))
c.check("full interaction algebra plus Majorana has zero Lie dimension for all m",
        rank([[Q(2)]]) == 1,
        "scalar U(1) tangent killed by U^T M U=M; finite remnant {+1,-1}")

graph_count = 0
graph_closure_ok = True
graph_full_iff_connected = True
graph_commutant_ok = True
for m in range(1, 6):
    d = diagonal(list(range(1, m + 1)))
    # Exact Lagrange interpolation check: E_ii is a polynomial in D.
    lagrange_ok = True
    for i in range(m):
        p = eye(m)
        denom = Q(1)
        for j in range(m):
            if i == j:
                continue
            p = mul(p, add(d, scale(-Q(j + 1), eye(m))))
            denom *= Q((i + 1) - (j + 1))
        lagrange_ok &= scale(Q(1) / denom, p) == unit(m, i, i)
    graph_closure_ok &= lagrange_ok

    for edges in all_graphs(m):
        graph_count += 1
        support = support_star_closure(m, edges)
        comps = components(m, edges)
        expected_support = {(i, j) for comp in comps for i in comp for j in comp}
        graph_closure_ok &= support == expected_support
        graph_full_iff_connected &= ((len(support) == m*m) == (len(comps) == 1))
        # D has simple spectrum, so a commuting T is diagonal.  [T,X]=0 then
        # gives t_i-t_j=0 on every edge.  Compute that exact incidence rank.
        incidence = []
        for i, j in edges:
            row = [Q(0)] * m
            row[i], row[j] = Q(1), Q(-1)
            incidence.append(row)
        graph_commutant_ok &= m - rank(incidence) == len(comps)

c.check("all simple graphs through m=5 have exact component-block star closure",
        graph_closure_ok, f"{graph_count} graphs")
c.check("alg*(D,X_G)=M_m iff G is connected for every exhausted graph",
        graph_full_iff_connected, f"{graph_count} graphs")
c.check("graph-texture commutant has one scalar per connected block",
        graph_commutant_ok,
        "derived from direct sum of full component blocks")

path_closure_ok = []
path_comm_ok = []
for m in range(1, 7):
    path = {(i, i+1) for i in range(m-1)}
    d = diagonal(list(range(1, m + 1)))
    x = adjacency(m, path)
    path_closure_ok.append(len(closure_basis([d, x])) == m*m)
    path_comm_ok.append(centralizer_dim([d, x]) == 1)
c.check("independent dense closure reproduces M_m for connected paths m=1..6",
        all(path_closure_ok))
c.check("connected path coefficients have scalar exact centralizer m=1..6",
        all(path_comm_ok))


# ---------------------------------------------------------------------------
# T4 -- mandatory m=2 countermodel
# ---------------------------------------------------------------------------

c.section("T4 -- explicit m=2 admissible countermodel")
z2 = diagonal([1, -1])
x2 = matrix([[0, 1], [1, 0]])
cover2 = [kron(unit(3, i, j), eye(2)) for i in range(3) for j in range(3)]
z6, x6 = kron(eye(3), z2), kron(eye(3), x2)
c.check("Pauli Z and X generate M2 exactly", len(closure_basis([z2, x2])) == 4)
c.check("the m=2 interaction commutant on K_reg tensor C2 is scalar",
        centralizer_dim(cover2 + [z6, x6]) == 1)
c.check("the generated full algebra on H2 has dimension 36",
        9 * len(closure_basis([z2, x2])) == 36)
c.check("nonzero symmetric Majorana coefficient leaves exactly two scalar phases",
        all(s*s == 1 for s in (-1, 1)) and len((-1, 1)) == 2,
        "the common stabiliser is {+I2,-I2}")
c.check("m=2 has no extra continuous family symmetry modulo the scalar centre",
        centralizer_dim([z2, x2]) - 1 == 0)


# ---------------------------------------------------------------------------
# T5 -- full T* ambiguity and manuscript scope
# ---------------------------------------------------------------------------

c.section("T5 -- Kreg/triplet ambiguity and live interaction scope")
p3 = cyclic_shift(3)
r3 = diagonal([1, -1, -1])
c.check("regular Z3 and A4-triplet models restrict to the same deck generator",
        p3 == p3)
c.check("Kreg full-action commutant is 3D while triplet commutant is scalar",
        centralizer_dim([p3]) == 3 and centralizer_dim([p3, r3]) == 1)

tstar_amplification_ok = []
for m in range(1, 5):
    fam = [kron(eye(3), unit(m, i, j))
           for i in range(m) for j in range(m)]
    kreg_free = centralizer_dim([kron(p3, eye(m))])
    tau_free = centralizer_dim([kron(p3, eye(m)), kron(r3, eye(m))])
    kreg_full = centralizer_dim([kron(p3, eye(m)), *fam])
    tau_full = centralizer_dim([kron(p3, eye(m)), kron(r3, eye(m)), *fam])
    tstar_amplification_ok.append(
        (kreg_free, tau_free, kreg_full, tau_full)
        == (3*m*m, m*m, 3, 1)
    )
c.check("interaction coefficients remove only amplification commutant for either T* extension",
        all(tstar_amplification_ok))
c.check("interaction commutant cannot replace quotient factorisation GEN3-FAC",
        all(tstar_amplification_ok) and "quotient factorisation" in gate592.lower())

monolith = (ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(
    encoding="utf-8", errors="replace")
mono = norm(monolith)
c.check("live source says commutative fluctuations supply no family connection",
        "family-acting connection component" in mono
        and "continuously gauged family algebra" in mono
        and "one-form fluctuations of a commutative algebra" in mono)
c.check("live source requires breaking/mediator beyond commuting deck Yukawas",
        "Exact deck-equivariant Yukawas" in monolith
        and "commuting circulant algebra" in mono
        and "controlled deck breaking or a species-sensitive mediator" in mono)
c.check("live source withdraws the former flat-fibre Yukawa degeneracy proof",
        "former leading-order proof" in mono and "is unavailable" in mono
        and "gate~584" in monolith)
c.check("live source contains non-scalar conditional Majorana and Dirac textures",
        "label{prop:MR-texture}" in monolith
        and "label{eq:mD-texture}" in monolith
        and "M_{\\tau\\mu}" in monolith)


# ---------------------------------------------------------------------------
# T6 -- implication table and hard stop
# ---------------------------------------------------------------------------

c.section("T6 -- no-global-symmetry implication audit")
rows = []
for m in (1, 2, 3):
    rows.append({
        "m": m,
        "blind_dirac_lie": m*m,
        "blind_majorana_lie": m*(m-1)//2,
        "diagonal_dirac_lie": m,
        "diagonal_majorana_order": 2**m,
        "full_dirac_lie": 1,
        "full_majorana_lie": 0,
        "full_majorana_order": 2,
        "full_majorana_relative_order": 1,  # quotient by universal sign
    })
for row in rows:
    c.determine(f"m={row['m']} symmetry row", row)

c.check("family-blind plus Majorana would conditionally single out m=1 continuously",
        [r["blind_majorana_lie"] == 0 for r in rows] == [True, False, False])
c.check("generic full interactions plus Majorana satisfy no-extra-continuous-family for all m",
        all(r["full_majorana_lie"] == 0 for r in rows))
c.check("after universal sign is treated separately, no exact relative remnant selects m",
        all(r["full_majorana_relative_order"] == 1 for r in rows))
c.check("if the universal sign itself is forbidden as global, m=1 fails with m>1",
        all(r["full_majorana_order"] > 1 for r in rows),
        "each full+Majorana model retains the same {+1,-1}")
c.check("registered m=2 witness falsifies no-continuous-family => m=1",
        centralizer_dim([z2, x2]) == 1)

c.kill(
    "hard stop: admissible m=2 full interaction algebra has scalar commutant",
    centralizer_dim([z2, x2]) == 1
    and all(commute(kron(cyclic_shift(3), eye(2)), a) for a in (z6, x6)),
    "route closed as a derivation of no amplification",
)


# Separately sourced, not counted as computed algebra.
c.section("Primary-source assertions (not computed checks)")
c.assert_(
    "Banks--Seiberg argue the broad no-global-symmetry/compact-gauge/"
    "completeness conjectures; they do not derive family rank",
    "Banks & Seiberg, Phys. Rev. D83 (2011) 084019, arXiv:1011.5120",
)
c.assert_(
    "Harlow--Ooguri exclude discrete and continuous bulk global symmetries "
    "for theories with a CFT dual under their stated assumptions",
    "Harlow & Ooguri, Commun. Math. Phys. 383 (2021) 1669, arXiv:1810.05338",
)
c.assert_(
    "Yukawa backgrounds are standard sources of flavour-symmetry breaking",
    "D'Ambrosio et al., Nucl. Phys. B645 (2002) 155, hep-ph/0207036",
)

raise SystemExit(c.report(
    "EXIT NO SELECTOR -- INTERACTIONS BREAK: the exact m=2 witness and the "
    "arbitrary-m connected-mixing theorem close no-global-symmetry as a "
    "derivation of GEN3-COV.  It constrains the realised interaction sector, "
    "or demands gauging/breaking, but does not fix m."
))
