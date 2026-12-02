#!/usr/bin/env python3
"""Gate 584 -- rank-free family modules and cover primitivity.

Registered in RANK_FREE_FAMILY_MODULE_GATE_v94.md before this file was
written or run.  Exact arithmetic only; standard library plus gatelib.

The certificate separates two statements which the old theorem conflated:

* charged Majorana/Dirac forms classify admissible modules but do not fix
  their rank (the literal weak hypothesis already has a rank-two solution);
* a nonzero simple module for the transitive cover groupoid algebra is the
  regular rank-three deck module, without assuming a rank.
"""
from __future__ import annotations

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, tex  # noqa: E402


# ---------------------------------------------------------------------------
# Exact Eisenstein arithmetic: a + b*w, w^2 + w + 1 = 0.
# ---------------------------------------------------------------------------

E = tuple[Q, Q]
EZ: E = (Q(0), Q(0))
E1: E = (Q(1), Q(0))
EW: E = (Q(0), Q(1))


def ea(x: E, y: E) -> E:
    return (x[0] + y[0], x[1] + y[1])


def en(x: E) -> E:
    return (-x[0], -x[1])


def es(x: Q | int, y: E) -> E:
    x = Q(x)
    return (x * y[0], x * y[1])


def em(x: E, y: E) -> E:
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def ec(x: E) -> E:
    # conjugation w -> w^2 = -1-w
    a, b = x
    return (a - b, -b)


def ew(k: int) -> E:
    return (E1, EW, en(ea(E1, EW)))[k % 3]


def esum(xs) -> E:
    out = EZ
    for x in xs:
        out = ea(out, x)
    return out


# ---------------------------------------------------------------------------
# T* as the 24 Hurwitz units, following the independent exact gate 382.
# ---------------------------------------------------------------------------

Quat = tuple[Q, Q, Q, Q]
ONE: Quat = (Q(1), Q(0), Q(0), Q(0))
MINUS_ONE: Quat = (Q(-1), Q(0), Q(0), Q(0))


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
            raise RuntimeError("order computation escaped finite group")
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


def tr_tau(g: Quat) -> Q:
    m = triplet_matrix(g)
    return m[0][0] + m[1][1] + m[2][2]


# Irrep order: chi_0, chi_1, chi_2, rho_0, rho_1, rho_2, tau.
DIMS = (1, 1, 1, 2, 2, 2, 3)
NAMES = ("chi0", "chi1", "chi2", "rho0", "rho1", "rho2", "tau")


def character(i: int, g: Quat) -> E:
    if i < 3:
        return ew(i * charge(g))
    if i < 6:
        return es(2 * g[0], ew((i - 3) * charge(g)))
    return (tr_tau(g), Q(0))


def inner_values(f, g) -> E:
    return es(Q(1, 24), esum(em(ec(f(x)), g(x)) for x in TSTAR))


def inner_irrep_tensor(k: int, i: int, j: int) -> E:
    return inner_values(lambda g: character(k, g),
                        lambda g: em(character(i, g), character(j, g)))


# ---------------------------------------------------------------------------
# Bilinear-form classification.
# ---------------------------------------------------------------------------


def perfect_charge_on_deck(n: tuple[int, int, int], s: int) -> bool:
    """A perfect charge-s bilinear exists iff paired isotypics have equal rank."""
    return all(n[i] == n[(s - i) % 3]
               for i in range(3) if i != (s - i) % 3)


def nonzero_charge_on_deck(n: tuple[int, int, int], s: int) -> bool:
    return any(n[i] and n[j]
               for i in range(3) for j in range(3)
               if (i + j) % 3 == s)


def majorana_full(m: tuple[int, ...]) -> bool:
    x0, x1, x2, y0, y1, y2, z = m
    return x1 == x2 and y1 == y2 and y0 % 2 == 0


def charged_dim(m: tuple[int, ...], s: int) -> int:
    x = m[:3]
    y = m[3:6]
    z = m[6]
    return (sum(x[a] * x[(s-a) % 3] for a in range(3))
            + sum(y[a] * y[(s-a) % 3] for a in range(3))
            + z*z)


def perfect_charge_full(m: tuple[int, ...], s: int) -> bool:
    x = m[:3]
    y = m[3:6]
    return (all(x[a] == x[(s-a) % 3] for a in range(3))
            and all(y[a] == y[(s-a) % 3] for a in range(3)))


def module_dim(m: tuple[int, ...]) -> int:
    return sum(a*d for a, d in zip(m, DIMS))


# ---------------------------------------------------------------------------
# Small exact matrix helpers for the explicit witnesses.
# ---------------------------------------------------------------------------


def mt(a):
    return tuple(zip(*a))


def mm(a, b):
    return tuple(tuple(esum(em(a[i][k], b[k][j]) for k in range(len(b)))
                       for j in range(len(b[0])))
                 for i in range(len(a)))


def mscale(z: E, a):
    return tuple(tuple(em(z, x) for x in row) for row in a)


def det2(a):
    return ea(em(a[0][0], a[1][1]), en(em(a[0][1], a[1][0])))


def det3(a):
    t1 = em(a[0][0], ea(em(a[1][1], a[2][2]), en(em(a[1][2], a[2][1]))))
    t2 = em(a[0][1], ea(em(a[1][0], a[2][2]), en(em(a[1][2], a[2][0]))))
    t3 = em(a[0][2], ea(em(a[1][0], a[2][1]), en(em(a[1][1], a[2][0]))))
    return ea(ea(t1, en(t2)), t3)


# ---------------------------------------------------------------------------
# Certificate.
# ---------------------------------------------------------------------------

c = Cert("584", "rank-free family module and cover-primitivity theorem",
         scope="Exact T*=SL(2,3) character arithmetic; no numerical fit or physical selector.")

c.section("T1 -- deck charge involution")
triples = list(product(range(9), repeat=3))
for s in range(3):
    expected = lambda n, s=s: all(n[i] == n[(s-i) % 3]
                                  for i in range(3) if i < (s-i) % 3)
    c.check(f"perfect charge-{s} criterion exhausts 0<=n_q<=8",
            all(perfect_charge_on_deck(n, s) == expected(n) for n in triples))
c.check("neutral perfect iff n1=n2",
        all(perfect_charge_on_deck(n, 0) == (n[1] == n[2]) for n in triples))

c.section("T2 -- literal weak hypotheses")
weak = [n for n in triples
        if sum(n) and perfect_charge_on_deck(n, 0)
        and (nonzero_charge_on_deck(n, 1) or nonzero_charge_on_deck(n, 2))]
c.check("complete deck classification is n=(a,b,b), b>0",
        all((n[1] == n[2] and n[1] > 0) for n in weak)
        and all(n in weak for n in triples if n[1] == n[2] and n[1] > 0))
c.check("rank-two counterexample is chi1+chi2",
        (0, 1, 1) in weak and min(sum(n) for n in weak) == 2)
c.check("every rank 2..10 occurs under the literal hypotheses",
        all((r-2, 1, 1) in weak for r in range(2, 11)))

R2 = ((EW, EZ), (EZ, ew(2)))
M2 = ((EZ, E1), (E1, EZ))
D1 = ((EZ, EZ), (EZ, E1))
c.check("explicit rank-two Majorana matrix is invariant and perfect",
        mm(mm(mt(R2), M2), R2) == M2 and det2(M2) != EZ)
c.check("explicit rank-two Dirac matrix is nonzero of charge one",
        mm(mm(mt(R2), D1), R2) == mscale(EW, D1) and D1 != ((EZ, EZ), (EZ, EZ)))

c.section("T3 -- activation and perfect-form ladders")
activated = [n for n in weak if n[0] > 0]
c.check("chi0 activation makes Kreg the unique minimum",
        min(sum(n) for n in activated) == 3
        and [n for n in activated if sum(n) == 3] == [(1, 1, 1)])
c.check("activation still leaves higher-rank modules",
        (2, 1, 1) in activated and (1, 2, 2) in activated)
two_perfect_deck = [n for n in triples if sum(n)
                    and perfect_charge_on_deck(n, 0)
                    and perfect_charge_on_deck(n, 1)]
c.check("two perfect deck forms give m Kreg, m arbitrary",
        all(n[0] == n[1] == n[2] for n in two_perfect_deck)
        and all((m, m, m) in two_perfect_deck for m in range(1, 9)))

c.section("T4 -- exact full T* classification")
c.check("24 Hurwitz units and Z3 abelianisation cosets",
        len(set(TSTAR)) == 24 and set().union(*COSETS) == set(TSTAR)
        and all(len(x) == 8 for x in COSETS)
        and all((charge(qmul(a, b)) - charge(a) - charge(b)) % 3 == 0
                for a in TSTAR for b in TSTAR))

gram = [[inner_values(lambda g, i=i: character(i, g),
                      lambda g, j=j: character(j, g))
         for j in range(7)] for i in range(7)]
c.check("the seven exact character rows are orthonormal",
        gram == [[E1 if i == j else EZ for j in range(7)] for i in range(7)])
c.check("irreducible dimensions square to |T*|",
        sum(d*d for d in DIMS) == 24)

fs = [es(Q(1, 24), esum(character(i, qmul(g, g)) for g in TSTAR))
      for i in range(7)]
c.check("Frobenius-Schur vector is (+1,0,0,-1,0,0,+1)",
        fs == [E1, EZ, EZ, en(E1), EZ, EZ, E1])

expected_tensor = {}
for a in range(3):
    for b in range(3):
        v = [0]*7; v[(a+b) % 3] = 1
        expected_tensor[(a, b)] = v
        v = [0]*7; v[3+(a+b) % 3] = 1
        expected_tensor[(a, 3+b)] = v
        expected_tensor[(3+b, a)] = v
        v = [0]*7; v[6] = 1
        expected_tensor[(a, 6)] = v
        expected_tensor[(6, a)] = v
        v = [0]*7; v[(a+b) % 3] = 1; v[6] = 1
        expected_tensor[(3+a, 3+b)] = v
for a in range(3):
    v = [0]*7; v[3] = v[4] = v[5] = 1
    expected_tensor[(3+a, 6)] = v
    expected_tensor[(6, 3+a)] = v
v = [1, 1, 1, 0, 0, 0, 2]
expected_tensor[(6, 6)] = v

tensor_ok = True
for (i, j), target in expected_tensor.items():
    got = [inner_irrep_tensor(k, i, j) for k in range(7)]
    tensor_ok &= got == [(Q(x), Q(0)) for x in target]
c.check("all exact tensor-product rules match the registered table", tensor_ok)

def chi_sym_tau(g: Quat) -> E:
    t = tr_tau(g)
    return (Q(t*t + tr_tau(qmul(g, g)), 2), Q(0))

sym_tau = [inner_values(lambda g, i=i: character(i, g), chi_sym_tau)
           for i in range(7)]
c.check("Sym^2(tau)=chi0+chi1+chi2+tau",
        sym_tau == [E1, E1, E1, EZ, EZ, EZ, E1])

modules = [m for m in product(range(5), repeat=7) if module_dim(m) <= 12]
weak_full = [m for m in modules if module_dim(m) > 0 and majorana_full(m)
             and charged_dim(m, 1) > 0]
c.check("full weak classification has the registered multiplicity form",
        all(m[1] == m[2] and m[4] == m[5] and m[3] % 2 == 0
                and (m[1] + m[4] + m[6] > 0) for m in weak_full))
c.check("charged-space dimension equals 2rp+p^2+4qu+u^2+v^2",
        all(charged_dim(m, 1)
                == 2*m[0]*m[1] + m[1]**2 + 2*m[3]*m[4]
                   + m[4]**2 + m[6]**2
                == charged_dim(m, 2)
                for m in modules if majorana_full(m)))

rank2 = [m for m in weak_full if module_dim(m) == 2]
rank3 = [m for m in weak_full if module_dim(m) == 3]
c.check("full-T* survivors: unique rank 2; exactly Kreg and tau at rank 3",
        rank2 == [(0, 1, 1, 0, 0, 0, 0)]
        and set(rank3) == {(1, 1, 1, 0, 0, 0, 0),
                           (0, 0, 0, 0, 0, 0, 1)})
c.check("every full-T* rank 2..12 occurs",
        all(any(module_dim(m) == n for m in weak_full) for n in range(2, 13)))

two_perfect_full = [m for m in modules if module_dim(m) > 0
                    and majorana_full(m) and perfect_charge_full(m, 1)]
c.check("two perfect forms give complete twist orbits, even rho multiplicity",
        all(m[0] == m[1] == m[2]
                and m[3] == m[4] == m[5] and m[3] % 2 == 0
                for m in two_perfect_full))
c.check("two perfect forms imply rank divisible by 3 but not rank 3",
        all(module_dim(m) % 3 == 0 for m in two_perfect_full)
        and any(module_dim(m) == 6 for m in two_perfect_full))

# Explicit perfect triplet forms.  T is a 3-cycle and S a double sign flip.
Z3 = (EZ, EZ, EZ)
S = ((E1, EZ, EZ), (EZ, en(E1), EZ), (EZ, EZ, en(E1)))
T = ((EZ, EZ, E1), (E1, EZ, EZ), (EZ, E1, EZ))
tau_forms_ok = True
for s in range(3):
    B = ((E1, EZ, EZ), (EZ, ew(s), EZ), (EZ, EZ, ew(2*s)))
    tau_forms_ok &= (mm(mm(mt(S), B), S) == B
                     and mm(mm(mt(T), B), T) == mscale(ew(s), B)
                     and det3(B) != EZ)
c.check("the triplet has explicit perfect symmetric forms at all charges",
        tau_forms_ok)

c.section("T5 -- transitive cover groupoid algebra")

def crossed_product_mul(a: tuple[int, int], b: tuple[int, int]):
    # Basis element (x,g) means p_x u_g and u_g p_y u_-g=p_{y+g}.
    x, g = a
    y, h_ = b
    return (x, (g+h_) % 3) if x == (y+g) % 3 else None


def matrix_unit(i: int, j: int) -> tuple[int, int]:
    return (i, (i-j) % 3)


matrix_units_ok = True
for i, j, k, ell in product(range(3), repeat=4):
    got = crossed_product_mul(matrix_unit(i, j), matrix_unit(k, ell))
    want = matrix_unit(i, ell) if j == k else None
    matrix_units_ok &= got == want
c.check("E_ij=p_i u_(i-j) satisfy all 81 matrix-unit products",
        matrix_units_ok)

def star(a: tuple[int, int]) -> tuple[int, int]:
    x, g = a
    return ((x-g) % 3, (-g) % 3)

c.check("matrix-unit involution is E_ij*=E_ji",
        all(star(matrix_unit(i, j)) == matrix_unit(j, i)
            for i in range(3) for j in range(3)))

# u_g=sum_x E_{x,x-g}; its defining 3x3 matrices are regular permutations.
deck_traces = []
for g in range(3):
    mat = [[0]*3 for _ in range(3)]
    for x in range(3):
        mat[x][(x-g) % 3] += 1
    deck_traces.append(sum(mat[i][i] for i in range(3)))
c.check("simple-module deck character is regular (3,0,0)",
        deck_traces == [3, 0, 0])
c.assert_("A_cov with these complete matrix units is M_3(C)",
          "standard matrix-unit theorem")
c.assert_("every finite M_3(C)-module is C^3 tensor F; simple iff dim F=1",
          "Artin-Wedderburn/Morita classification of full matrix algebras")

c.section("T6 -- manuscript dependency repair")
src = tex.load()
c.check("legacy flat-implies-rank-three sentence is removed",
        not tex.phrase(src, "flat bundle and hence a three-dimensional representation"))
c.check("cover-pushforward proof no longer imports rank from cover-family",
        not tex.phrase(src, "Theorem~\\ref{thm:cover-family} then gives"))
c.check("repaired family theorem names cover-primitivity",
        tex.phrase(src, "cover-primitivity"))
c.check("repaired family theorem cites gate 584",
        r"584\_rank\_free\_family\_module.py" in src)

c.determine("literal weak-hypothesis minimum rank", 2)
c.determine("rank-three full-T* survivors", "K_reg and tau")
c.determine("two-perfect-form conclusion", "rank divisible by 3; multiplicity arbitrary")
c.determine("rank-free sufficient premise", "simple A_cov-module / cover-primitivity")

raise SystemExit(c.report(
    "EXIT NOT FORCED / PRIMITIVITY SUFFICIENT -- the stated forms admit rank 2; "
    "a simple cover-groupoid module gives the regular rank-3 module without a rank premise"
))
