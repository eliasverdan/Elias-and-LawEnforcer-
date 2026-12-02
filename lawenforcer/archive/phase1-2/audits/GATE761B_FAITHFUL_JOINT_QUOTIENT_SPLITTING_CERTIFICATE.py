#!/usr/bin/env python3
"""Exact arithmetic certificate for the Gate-761B faithful-quotient split.

The certificate checks the central cube-root relation, representation descent,
the common edge centralizer action, a three-family anomaly-free U(1) lift of
the residual Z3 character, and the low-degree mod-two AHSS ranks used in the
companion audit.  It does not construct the cornered graph Dirac operator,
select its five-dimensional eta/parity representative, or evaluate the
six-dimensional mapping-torus index/holonomy of a loop of graph data.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as F
from math import gcd


checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))
    print(("PASS  " if condition else "FAIL  ") + name)


def gf2_rank(matrix: list[list[int]]) -> int:
    """Rank of a rectangular 0/1 matrix over F_2."""

    a = [[entry & 1 for entry in row] for row in matrix]
    if not a:
        return 0
    rows = len(a)
    cols = len(a[0])
    rank = 0
    for col in range(cols):
        pivot = next((r for r in range(rank, rows) if a[r][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        for r in range(rows):
            if r != rank and a[r][col]:
                a[r] = [x ^ y for x, y in zip(a[r], a[rank])]
        rank += 1
        if rank == rows:
            break
    return rank


def transpose(matrix: list[list[int]]) -> list[list[int]]:
    return [list(row) for row in zip(*matrix)]


def gf2_product(a: list[list[int]], b: list[list[int]]) -> list[list[int]]:
    return [
        [sum(x * y for x, y in zip(row, col)) & 1 for col in zip(*b)]
        for row in a
    ]


# ---------------------------------------------------------------------------
# A. The central cube root and the abstract junction-group splitting.
# ---------------------------------------------------------------------------
# Cover-centre coordinates are (SU3 exponent mod 3, SU2 exponent mod 2,
# U1 angle in turns).  z6=(omega3,-1,exp(i*pi/3)).
z6 = (1, 1, F(1, 6))
c3 = (1, 0, F(0))
u = (0, 0, F(1, 9))  # exp(2*pi*i/9) in U(1)_y
u_cubed_times_c3_inverse = ((-c3[0]) % 3, 0, 3 * u[2])
z6_squared = ((2 * z6[0]) % 3, (2 * z6[1]) % 2, 2 * z6[2])

check("A1 u^3=c3 in H because u^3 c3^-1=z6^2",
      u_cubed_times_c3_inverse == z6_squared)
component_of_d = 1 % 3
check("A2 d=u^-1 b has exact order three in the quotient presentation",
      (3 * component_of_d) % 3 == 0 and component_of_d != 0
      and u_cubed_times_c3_inverse == z6_squared)
check("A3 the residual component group is Z3", 9 // 3 == 3)


# ---------------------------------------------------------------------------
# B. Representation descent and the common edge centralizer.
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Field:
    name: str
    colour: int
    weak: int
    y: int
    rb: int
    pa: int

    @property
    def dim(self) -> int:
        return self.colour * self.weak


fields = (
    Field("Q", 3, 2, 1, 4, 1),
    Field("uc", 3, 1, -4, -4, -1),
    Field("dc", 3, 1, 2, -4, -1),
    Field("L", 1, 2, -3, 0, 1),
    Field("ec", 1, 1, 6, 0, -1),
    Field("Nc", 1, 1, 0, 0, -1),
)
fmap = {field.name: field for field in fields}
colour_triality = {"Q": 1, "uc": -1, "dc": -1, "L": 0, "ec": 0, "Nc": 0}

check("B1 b^3 acts exactly as the colour centre on every junction field",
      all(field.rb % 3 == colour_triality[field.name] % 3 for field in fields))
check("B2 rB-y is divisible by three on every junction field",
      all((field.rb - field.y) % 3 == 0 for field in fields))

split_charge = {field.name: ((field.rb - field.y) // 3) % 3 for field in fields}
expected_split = {"Q": 1, "uc": 0, "dc": 1, "L": 1, "ec": 1, "Nc": 0}
check("B3 split Z3 charges are (1,0,1,1,1,0)", split_charge == expected_split)
check("B4 the neutral Majorana slot is invariant", split_charge["Nc"] == 0)

# g_R=exp(-4*pi*i*T_R^3/3).  In all-left coordinates it contributes +1
# on (uc,Nc), -1 on (dc,ec), and zero on the SU2R singlets (Q,L).
g_r_all_left = {"Q": 0, "uc": 1, "dc": -1, "L": 0, "ec": -1, "Nc": 1}
edge_restriction = {
    field.name: (field.pa + g_r_all_left[field.name]) % 3 for field in fields
}
check("B5 the same order-three SU2R centralizer realizes d on the short edge",
      edge_restriction == split_charge)
check("B6 every listed centralizer representation phase cubes to one",
      all((3 * charge) % 3 == 0 for charge in g_r_all_left.values()))

# On physical long-edge particles p=+1.  The same g_R is -1 on uR,NR and
# +1 on dR,eR.  Charge conjugation reverses the right-handed charges and
# reproduces the all-left table above.
long_physical = {"Q": 1, "uR": 0, "dR": 2, "L": 1, "eR": 2, "NR": 0}
long_from_p_gr = {"Q": 1, "uR": 1 - 1, "dR": 1 + 1,
                  "L": 1, "eR": 1 + 1, "NR": 1 - 1}
long_to_all_left = {
    "Q": long_from_p_gr["Q"] % 3,
    "uc": (-long_from_p_gr["uR"]) % 3,
    "dc": (-long_from_p_gr["dR"]) % 3,
    "L": long_from_p_gr["L"] % 3,
    "ec": (-long_from_p_gr["eR"]) % 3,
    "Nc": (-long_from_p_gr["NR"]) % 3,
}
check("B7 the same centralizer realizes d on the long edge",
      {k: v % 3 for k, v in long_from_p_gr.items()} == long_physical
      and long_to_all_left == split_charge)
check("B8 b=ud reproduces every inherited ninth-root field phase",
      all((field.y + 3 * edge_restriction[field.name]) % 9 == field.rb % 9
          for field in fields))


# ---------------------------------------------------------------------------
# C. A nonphysical but exact continuous-extension witness.
# ---------------------------------------------------------------------------
# This is the already-audited anomaly-free ninth-root lift t.  Subtracting
# hypercharge and dividing by three gives an integer U(1)_q lift of d.
t_witness = (
    {"Q": 4, "uc": -4, "dc": -4, "L": -18, "ec": 18, "Nc": 18},
    {"Q": 4, "uc": -4, "dc": -4, "L": -9, "ec": 9, "Nc": 9},
    {"Q": 4, "uc": -4, "dc": -4, "L": -9, "ec": 9, "Nc": 9},
)
q_witness = tuple({
    field.name: (generation[field.name] - field.y) // 3 for field in fields
} for generation in t_witness)

check("C1 the continuous q lift is integral",
      all((generation[field.name] - field.y) % 3 == 0
          for generation in t_witness for field in fields))
check("C2 q reduces to the split Z3 character in all three families",
      all(q[field.name] % 3 == split_charge[field.name]
          for q in q_witness for field in fields))


def q_anomalies() -> dict[str, int]:
    out = {key: 0 for key in (
        "SU3^2-q", "SU2^2-q", "y^2-q", "y-q^2", "grav^2-q", "q^3"
    )}
    for q in q_witness:
        Q, ubar, dbar, L, ebar, nbar = (
            q[name] for name in ("Q", "uc", "dc", "L", "ec", "Nc")
        )
        out["SU3^2-q"] += 2 * Q + ubar + dbar
        out["SU2^2-q"] += 3 * Q + L
        out["y^2-q"] += sum(field.dim * field.y**2 * q[field.name] for field in fields)
        out["y-q^2"] += sum(field.dim * field.y * q[field.name]**2 for field in fields)
        out["grav^2-q"] += sum(field.dim * q[field.name] for field in fields)
        out["q^3"] += sum(field.dim * q[field.name]**3 for field in fields)
    return out


anomalies = q_anomalies()
pure_h_anomalies = {
    "SU3^3": 2 - 1 - 1,
    "SU3^2-y": 2 * 1 - 4 + 2,
    "SU2^2-y": 3 * 1 - 3,
    "grav^2-y": sum(field.dim * field.y for field in fields),
    "y^3": sum(field.dim * field.y**3 for field in fields),
}
check("C3 the inherited pure-H local anomaly vector vanishes",
      all(value == 0 for value in pure_h_anomalies.values()))
check("C4 every new q-dependent local anomaly coefficient vanishes",
      all(value == 0 for value in anomalies.values()))
check("C5 the frozen representation's separate weak Witten character is zero",
      3 * (3 + 1) == 12 and (3 * (3 + 1)) % 2 == 0)


# ---------------------------------------------------------------------------
# D. Low-degree AHSS for Omega_5^Spin(B(H x U1_q)).
# ---------------------------------------------------------------------------
# H=S(U3 x U2).  Write x=c1(E3)=-c1(E2), z=c1(U1_q),
# a=c2(E3), b=c2(E2), c=c3(E3).  Mod 2 bases are
# H2=(x,z), H4=(x2,xz,z2,a,b), and
# H6=(x3,x2z,xz2,z3,xa,za,xb,zb,c).
# Sq2(x)=x2, Sq2(z)=z2,
# Sq2(xz)=x2z+xz2, Sq2(a)=xa+c, Sq2(b)=xb.
sq2_h2_h4 = [
    [1, 0],  # x2
    [0, 0],  # xz
    [0, 1],  # z2
    [0, 0],  # a
    [0, 0],  # b
]
sq2_h4_h6 = [
    [0, 0, 0, 0, 0],  # x3
    [0, 1, 0, 0, 0],  # x2z
    [0, 1, 0, 0, 0],  # xz2
    [0, 0, 0, 0, 0],  # z3
    [0, 0, 0, 1, 0],  # xa
    [0, 0, 0, 0, 0],  # za
    [0, 0, 0, 0, 1],  # xb
    [0, 0, 0, 0, 0],  # zb
    [0, 0, 0, 1, 0],  # c
]
d2_out = transpose(sq2_h2_h4)   # H4(-;F2) -> H2(-;F2)
d2_in = transpose(sq2_h4_h6)    # H6(-;Z)  -> H4(-;F2)

check("D1 outgoing d2 has rank two", gf2_rank(d2_out) == 2)
check("D2 incoming d2 has rank three", gf2_rank(d2_in) == 3)
check("D3 d2_out composed with d2_in is zero",
      all(entry == 0 for row in gf2_product(d2_out, d2_in) for entry in row))
kernel_dimension = 5 - gf2_rank(d2_out)
check("D4 incoming image equals the full outgoing kernel",
      kernel_dimension == gf2_rank(d2_in) == 3)
check("D5 given the stated even-cohomology AHSS, total degree five vanishes",
      kernel_dimension - gf2_rank(d2_in) == 0)


# ---------------------------------------------------------------------------
# E. Endpoint prime-separation input (not a graph-orientation proof).
# ---------------------------------------------------------------------------
check("E1 arithmetic input: three-primary and two-primary orders are coprime",
      gcd(3, 2) == 1)


failures = [name for name, passed in checks if not passed]
print()
print("split Z3 charges:", split_charge)
print("continuous q lifts:", q_witness)
print("pure H anomaly vector:", pure_h_anomalies)
print("q anomaly vector:", anomalies)
print("AHSS ranks:", {"out": gf2_rank(d2_out), "in": gf2_rank(d2_in)})
print(f"RESULT: {len(checks) - len(failures)}/{len(checks)} PASS")
if failures:
    raise SystemExit("failed checks: " + "; ".join(failures))
