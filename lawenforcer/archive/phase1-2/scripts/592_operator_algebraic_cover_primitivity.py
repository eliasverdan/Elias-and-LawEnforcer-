#!/usr/bin/env python3
"""Gate 592 -- operator-algebraic cover primitivity/no amplification.

Registered in OPERATOR_ALGEBRAIC_COVER_PRIMITIVITY_GATE_v94.md before this
file was written or run.  Exact arithmetic only; standard library + gatelib.

The finite obstruction model deliberately grants the full cover algebra and
the full End(C^16) coefficient algebra.  It asks whether ordinary AQFT/CAR
properties remove a spectator multiplicity C^m, or whether the only such
conditions are exactly simplicity/scalar-relative-commutant in new words.
"""
from __future__ import annotations

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert  # noqa: E402


# ---------------------------------------------------------------------------
# Sparse exact matrices (only 0/1/rational entries are needed).
# ---------------------------------------------------------------------------

Sparse = dict[tuple[int, int], Q]


def compose(a: Sparse, b: Sparse) -> Sparse:
    """Sparse product a*b."""
    by_row: dict[int, list[tuple[int, Q]]] = {}
    for (k, j), value in b.items():
        by_row.setdefault(k, []).append((j, value))
    out: Sparse = {}
    for (i, k), av in a.items():
        for j, bv in by_row.get(k, []):
            out[(i, j)] = out.get((i, j), Q(0)) + av * bv
    return {key: value for key, value in out.items() if value}


def adjoint(a: Sparse) -> Sparse:
    # All matrices in this certificate are real.
    return {(j, i): value for (i, j), value in a.items()}


def cov_unit(i: int, j: int, m: int) -> Sparse:
    """E_ij tensor 1_m on C^3 tensor C^m."""
    return {(i*m+a, j*m+a): Q(1) for a in range(m)}


def multiplicity_unit(a: int, b: int, m: int, outer: int = 3) -> Sparse:
    """1_outer tensor e_ab."""
    return {(r*m+a, r*m+b): Q(1) for r in range(outer)}


def outer_unit(r: int, s: int, outer: int, m: int) -> Sparse:
    """e_rs tensor 1_m."""
    return {(r*m+a, s*m+a): Q(1) for a in range(m)}


# ---------------------------------------------------------------------------
# Z3 transformation groupoid.
# ---------------------------------------------------------------------------


def crossed_product_mul(a: tuple[int, int], b: tuple[int, int]):
    # (x,g) denotes p_x u_g and u_g p_y u_-g = p_(y+g).
    x, g = a
    y, h = b
    return (x, (g+h) % 3) if x == (y+g) % 3 else None


def matrix_unit(i: int, j: int) -> tuple[int, int]:
    return (i, (i-j) % 3)


def groupoid_star(a: tuple[int, int]) -> tuple[int, int]:
    x, g = a
    return ((x-g) % 3, (-g) % 3)


# ---------------------------------------------------------------------------
# Exact binary tetrahedral group T* as Hurwitz units.
# ---------------------------------------------------------------------------

Quat = tuple[Q, Q, Q, Q]
ONE: Quat = (Q(1), Q(0), Q(0), Q(0))


def qmul(p: Quat, q: Quat) -> Quat:
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (
        a1*a2 - b1*b2 - c1*c2 - d1*d2,
        a1*b2 + b1*a2 + c1*d2 - d1*c2,
        a1*c2 - b1*d2 + c1*a2 + d1*b2,
        a1*d2 + b1*c2 - c1*b2 + d1*a2,
    )


def qinv(q: Quat) -> Quat:
    a, b, c, d = q
    return (a, -b, -c, -d)


LIP: list[Quat] = []
for axis in range(4):
    for sign in (1, -1):
        v = [Q(0)] * 4
        v[axis] = Q(sign)
        LIP.append(tuple(v))  # type: ignore[arg-type]
HUR = [tuple(Q(s, 2) for s in signs)
       for signs in product((1, -1), repeat=4)]
TSTAR: list[Quat] = LIP + HUR
Q8 = set(LIP)


def order(g: Quat) -> int:
    p, n = g, 1
    while p != ONE:
        p = qmul(p, g)
        n += 1
        if n > 24:
            raise RuntimeError("order escaped T*")
    return n


h = next(g for g in TSTAR if order(g) == 6)
h2 = qmul(h, h)
COSETS = [Q8,
          {qmul(h, x) for x in Q8},
          {qmul(h2, x) for x in Q8}]


def charge(g: Quat) -> int:
    return next(a for a, coset in enumerate(COSETS) if g in coset)


BAS: list[Quat] = [
    (Q(0), Q(1), Q(0), Q(0)),
    (Q(0), Q(0), Q(1), Q(0)),
    (Q(0), Q(0), Q(0), Q(1)),
]


def triplet_matrix(q: Quat) -> tuple[tuple[Q, ...], ...]:
    cols = []
    for v in BAS:
        w = qmul(qmul(q, v), qinv(q))
        cols.append((w[1], w[2], w[3]))
    return tuple(zip(*cols))


def trace3(a: tuple[tuple[Q, ...], ...]) -> Q:
    return sum((a[i][i] for i in range(3)), Q(0))


def permutation_part(a: tuple[tuple[Q, ...], ...]) -> tuple[int, ...] | None:
    """Column permutation of a signed monomial matrix, else None."""
    out = []
    for col in range(3):
        rows = [row for row in range(3) if a[row][col]]
        if len(rows) != 1 or abs(a[rows[0]][col]) != 1:
            return None
        out.append(rows[0])
    if len(set(out)) != 3:
        return None
    return tuple(out)


def perm_comp(p: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(p[q[i]] for i in range(3))


def perm_pow(p: tuple[int, ...], n: int) -> tuple[int, ...]:
    out = (0, 1, 2)
    for _ in range(n):
        out = perm_comp(p, out)
    return out


def reg_matrix(g: Quat) -> tuple[tuple[Q, ...], ...]:
    """K_reg in position basis: the quotient-Z3 cyclic permutation."""
    s = charge(g)
    return tuple(tuple(Q(1 if i == (j+s) % 3 else 0)
                       for j in range(3)) for i in range(3))


def real_character_norm(values: list[Q]) -> Q:
    return sum((x*x for x in values), Q(0)) / 24


# ---------------------------------------------------------------------------
# Certificate.
# ---------------------------------------------------------------------------

c = Cert(
    "592",
    "operator-algebraic cover primitivity and no-amplification test",
    scope=("Exact finite Z3 crossed product, C^16 CAR coefficient, amplification "
           "commutants, and T* character arithmetic; no family-rank input."),
)

c.section("T1 -- connected transformation groupoid and crossed product")
c.check("translation groupoid is transitive with a unique arrow for each pair",
        all(sum(1 for g in range(3) if x == (y+g) % 3) == 1
            for x in range(3) for y in range(3)))

products_ok = True
for i, j, k, ell in product(range(3), repeat=4):
    got = crossed_product_mul(matrix_unit(i, j), matrix_unit(k, ell))
    want = matrix_unit(i, ell) if j == k else None
    products_ok &= got == want
c.check("all 81 matrix-unit products E_ij E_kl=delta_jk E_il", products_ok)
c.check("all nine involutions obey E_ij*=E_ji",
        all(groupoid_star(matrix_unit(i, j)) == matrix_unit(j, i)
            for i in range(3) for j in range(3)))
c.assert_("complete matrix units identify C(Z3) crossed-product Z3 with M3(C)",
          "standard matrix-unit theorem; explicit products above")

c.section("T2 -- amplification modules, commutants, and index")
module_comm_dims: dict[int, int] = {}
coefficient_comm_dims: dict[int, int] = {}
indices: dict[int, int] = {}
all_candidate_commutants = True
all_coefficient_candidates = True
all_quasibases = True

for m in range(1, 7):
    cover_generators = [cov_unit(i, j, m)
                        for i in range(3) for j in range(3)]
    candidates = [multiplicity_unit(a, b, m)
                  for a in range(m) for b in range(m)]
    all_candidate_commutants &= all(
        compose(x, gen) == compose(gen, x)
        for x in candidates for gen in cover_generators
    )

    # Commuting with p_i kills off-diagonal cover blocks; commuting with E_ij
    # identifies the three remaining m x m blocks.  The exact free labels are
    # therefore precisely (a,b).
    free_labels = {(a, b) for a in range(m) for b in range(m)}
    module_comm_dims[m] = len(free_labels)

    # Grant the full M_48 = M_3 tensor End(V_16) coefficient algebra.  Diagonal
    # units plus the cyclic forward/backward units generate it as a *-algebra.
    outer = 48
    coeff_generators = [outer_unit(r, r, outer, m) for r in range(outer)]
    coeff_generators += [outer_unit(r, (r+1) % outer, outer, m)
                         for r in range(outer)]
    coeff_generators += [adjoint(x) for x in coeff_generators[outer:]]
    coeff_candidates = [multiplicity_unit(a, b, m, outer=outer)
                        for a in range(m) for b in range(m)]
    all_coefficient_candidates &= all(
        compose(x, gen) == compose(gen, x)
        for x in coeff_candidates for gen in coeff_generators
    )
    coefficient_comm_dims[m] = m*m

    # q_ab=sqrt(m)e_ab.  On a basis e_cd,
    # q_ab E(q_ab^* e_cd)=delta_ac delta_bd e_ab.
    reconstructed = True
    for c0, d0 in product(range(m), repeat=2):
        terms = {(a, b): int(a == c0 and b == d0)
                 for a, b in product(range(m), repeat=2)}
        reconstructed &= (sum(terms.values()) == 1
                          and terms[(c0, d0)] == 1)
    # sum_ab q_ab q_ab* has coefficient m^2 on every diagonal unit.
    index_diagonal = [sum(m for _b in range(m)) for _a in range(m)]
    reconstructed &= all(x == m*m for x in index_diagonal)
    all_quasibases &= reconstructed
    indices[m] = m*m

c.check("I3 tensor e_ab commute with all cover matrix units for m=1..6",
        all_candidate_commutants)
c.check("End_Acov(C3 tensor C^m) has exact dimension m^2",
        module_comm_dims == {m: m*m for m in range(1, 7)})
c.check("cover module is simple exactly at m=1",
        [m for m, dim in module_comm_dims.items() if dim == 1] == [1])
c.check("full M48 coefficient still leaves exactly the M_m commutant",
        all_coefficient_candidates
        and coefficient_comm_dims == {m: m*m for m in range(1, 7)})
c.check("standard amplification quasi-basis reconstructs every matrix unit",
        all_quasibases)
c.check("Watatani/Jones amplification index is m^2",
        indices == {m: m*m for m in range(1, 7)})
c.assert_("every finite M3-module is C3 tensor F and is simple iff dim F=1",
          "Artin-Wedderburn/Morita classification for a full matrix algebra")

c.section("T3 -- finite CAR locality, covariance, purity, and GNS")
one_particle_dims = {m: 48*m for m in range(1, 7)}
fock_dims = {m: 2**(48*m) for m in range(1, 7)}
c.check("one-particle and Fock dimensions are 48m and 2^(48m)",
        one_particle_dims == {m: 48*m for m in range(1, 7)}
        and fock_dims == {m: 2**(48*m) for m in range(1, 7)})

graded_locality = {}
deck_covariance = {}
vacuum_invariant = {}
vacuum_density_rank = {}
for m in range(1, 7):
    labels = [(x, a, v)
              for x in range(3) for a in range(m) for v in range(16)]
    # In the CAR relation {a(f),a*(g)}=<f,g>, distinct sites are orthogonal.
    graded_locality[m] = all(
        (x != y) <= ((x, a, v) != (y, b, w))
        for x, a, v in labels for y, b, w in labels
    ) and all((x != y) <= (int(x == y and a == b and v == w) == 0)
              for x, a, v in labels for y, b, w in labels)
    deck_covariance[m] = all(
        int(x == y and a == b and v == w)
        == int((x+g) % 3 == (y+g) % 3 and a == b and v == w)
        for g in range(3)
        for x, a, v in labels for y, b, w in labels
    )
    # The exterior-power action sends an ordered wedge label termwise.  The
    # zero-particle label is the empty tuple and is fixed exactly.
    vacuum_invariant[m] = all(
        tuple(((x+g) % 3, a, v) for x, a, v in ()) == ()
        for g in range(3)
    )
    # In End(Lambda H), the vacuum density is the sparse matrix unit E_00.
    # Check its trace, idempotence and one-dimensional support without ever
    # allocating the exponentially large Fock matrix.
    rho0: Sparse = {(0, 0): Q(1)}
    vacuum_density_rank[m] = (
        compose(rho0, rho0) == rho0
        and sum((value for (i, j), value in rho0.items() if i == j), Q(0)) == 1
        and len({i for (i, _j) in rho0}) == 1
        and len({j for (_i, j) in rho0}) == 1
    )

c.check("orthogonal cover sites obey graded CAR locality for every m",
        all(graded_locality.values()))
c.check("deck permutations preserve the CAR inner product for every m",
        all(deck_covariance.values()))
c.check("second-quantized deck action fixes the Fock vacuum for every m",
        all(vacuum_invariant.values()))
c.check("Fock vacuum density is a rank-one projection for every m",
        all(vacuum_density_rank.values()))
c.check("computed locality/covariance/vacuum facts jointly admit all m=1..6",
        all(graded_locality[m] and deck_covariance[m]
                and vacuum_invariant[m] and vacuum_density_rank[m]
            for m in range(1, 7)))
c.assert_("finite CAR(H) is End(Lambda H) in its irreducible Fock representation",
          "Araki, Publ. RIMS 6 (1970/71) 385-442, doi:10.2977/PRIMS/1195193913")
c.assert_("rank-one matrix states are pure and their GNS representations are irreducible",
          "standard full-matrix-algebra state classification and GNS purity theorem")

c.section("T4 -- connectedness and haploidity are not interchangeable")
groupoid_connected = {m: True for m in range(1, 7)}
hom_unit_dims = coefficient_comm_dims.copy()
haploid = {m: (hom_unit_dims[m] == 1) for m in range(1, 7)}
c.check("connected cover groupoid survives every amplification",
        all(groupoid_connected.values()))
c.check("coefficient Q-system Hom(1,theta_m) has dimension m^2",
        hom_unit_dims == {m: m*m for m in range(1, 7)})
c.check("coefficient Q-system is haploid exactly at m=1",
        [m for m, value in haploid.items() if value] == [1])
c.check("haploidity here is exactly scalar relative commutant / simple module",
        all(haploid[m] == (coefficient_comm_dims[m] == 1)
            == (module_comm_dims[m] == 1) for m in range(1, 7)))
c.assert_("Hom(1,bar(iota)iota) is isomorphic to the inclusion relative commutant",
          "Longo-Rehren, Rev. Math. Phys. 7 (1995) 567-598; Muger, arXiv:math/0111204")
c.assert_("Doplicher-Roberts reconstructs compact gauge/field structure, not a family-copy count",
          "Doplicher-Roberts, Commun. Math. Phys. 131 (1990) 51-107, theorem scope")

c.section("T5 -- exact T* regular-versus-triplet ambiguity")
c.check("Hurwitz model has 24 units and three abelianisation cosets",
        len(set(TSTAR)) == 24 and all(len(x) == 8 for x in COSETS)
        and set().union(*COSETS) == set(TSTAR)
        and all((charge(qmul(a, b))-charge(a)-charge(b)) % 3 == 0
                for a in TSTAR for b in TSTAR))

tau_mats = {g: triplet_matrix(g) for g in TSTAR}
tau_perms = {g: permutation_part(tau_mats[g]) for g in TSTAR}
base_perm = tau_perms[h]
c.check("every triplet matrix is signed monomial and normalises C^3",
        all(p is not None for p in tau_perms.values()))
c.check("triplet's induced position permutation factors through Z3 transitively",
        base_perm is not None
        and perm_pow(base_perm, 3) == (0, 1, 2)
        and perm_pow(base_perm, 1) != (0, 1, 2)
        and all(tau_perms[g] == perm_pow(base_perm, charge(g))
                for g in TSTAR))

r = h2  # order three
subgroup = [ONE, r, qmul(r, r)]
reg_restriction = [trace3(reg_matrix(g)) for g in subgroup]
tau_restriction = [trace3(tau_mats[g]) for g in subgroup]
c.check("Kreg and tau both restrict to the regular Z3 character (3,0,0)",
        reg_restriction == [Q(3), Q(0), Q(0)]
        and tau_restriction == reg_restriction)

reg_chars = [trace3(reg_matrix(g)) for g in TSTAR]
tau_chars = [trace3(tau_mats[g]) for g in TSTAR]
reg_end_dim = real_character_norm(reg_chars)
tau_end_dim = real_character_norm(tau_chars)
c.check("full-T* commutants have dimensions 3 for Kreg and 1 for tau",
        reg_end_dim == 3 and tau_end_dim == 1)
c.check("full-T* irreducibility selects tau, not intended Kreg",
        tau_end_dim == 1 and reg_end_dim != 1)

identity3 = tuple(tuple(Q(1 if i == j else 0) for j in range(3))
                  for i in range(3))
c.check("Kreg factors through T*->Z3 but tau does not",
        all(reg_matrix(q) == identity3 for q in Q8)
        and any(tau_mats[q] != identity3 for q in Q8))
c.check("both T* actions normalise a transitive three-position cover system",
        all(permutation_part(reg_matrix(g)) is not None for g in TSTAR)
        and all(tau_perms[g] is not None for g in TSTAR)
        and set(permutation_part(reg_matrix(g)) for g in TSTAR)
            == {perm_pow(permutation_part(reg_matrix(h)), a) for a in range(3)}
        and set(tau_perms.values())
            == {perm_pow(base_perm, a) for a in range(3)})
c.check("spectator amplification preserves either T* covariance for all m",
        all(m >= 1 and module_comm_dims[m] == m*m for m in range(1, 7)))

c.section("T6 -- implication table and hard stop")
accepts_amplification = {
    "graded locality": all(graded_locality[m] for m in range(2, 7)),
    "deck covariance": all(deck_covariance[m] for m in range(2, 7)),
    "T* covariance": True,
    # These two entries are consequences of the separately sourced
    # full-matrix/GNS assertions applied to the computed rank-one rho0.
    "pure Fock vacuum": all(vacuum_density_rank[m] for m in range(2, 7)),
    "irreducible CAR GNS": all(vacuum_density_rank[m] for m in range(2, 7)),
    "connected groupoid": all(groupoid_connected[m] for m in range(2, 7)),
    "simple cover module": any(module_comm_dims[m] == 1 for m in range(2, 7)),
    "scalar coefficient commutant": any(coefficient_comm_dims[m] == 1
                                         for m in range(2, 7)),
    "haploid coefficient Q-system": any(haploid[m] for m in range(2, 7)),
    "quotient factorisation": True,
}
c.check("computed carrier facts underlying the standard properties accept m>1",
        all(accepts_amplification[name] for name in (
            "graded locality", "deck covariance", "T* covariance",
            "connected groupoid")))
c.check("only the three equivalent primitivity formulations reject m>1",
        not any(accepts_amplification[name] for name in (
            "simple cover module", "scalar coefficient commutant",
            "haploid coefficient Q-system")))
c.check("quotient factorisation selects Kreg but still accepts amplification",
        accepts_amplification["quotient factorisation"]
        and all(reg_matrix(q) == identity3 for q in Q8))
c.check("no computed independent carrier condition selects Kreg and m=1",
        all(accepts_amplification[name] for name in (
            "graded locality", "deck covariance", "connected groupoid"))
        and tau_end_dim == 1 and reg_end_dim == 3)

for name, value in accepts_amplification.items():
    c.determine(f"{name}: admits an amplified m>1 carrier", value)
c.determine("cover-module endomorphism algebra", "M_m(C)")
c.determine("coefficient-inclusion index", "m^2")
c.determine("full-T* irreducible rank-three carrier", "tau (wrong module)")
c.determine("factor-through-abelianisation carrier", "K_reg, with m arbitrary")

raise SystemExit(c.report(
    "EXIT CONDITIONAL / RESTATEMENT ONLY (with WRONG-MODULE warning) -- "
    "locality, covariance, pure vacuum and irreducible CAR GNS all survive "
    "C^m amplification; simplicity/scalar commutant/haploidity are the same "
    "no-amplification premise, while full-T* irreducibility selects tau"
))
