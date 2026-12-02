#!/usr/bin/env python3
"""Exact arithmetic certificate for the Gate-761B anomaly/eta successor.

This is a representation-level certificate.  It computes local anomaly
coefficients, pure finite-spin bordism characters, liftable mapping-torus
phases, Witten/mod-two parities, and covering-group parity half-levels.  It
does not manufacture a non-liftable quotient bundle, a graph Dirac domain, or
an eta counterterm.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as F


@dataclass(frozen=True)
class SMField:
    name: str
    colour: int
    weak: int
    y: int
    pa: int
    rb: int

    @property
    def dim(self) -> int:
        return self.colour * self.weak


SM = (
    SMField("Q", 3, 2, 1, +1, +4),
    SMField("uc", 3, 1, -4, -1, -4),
    SMField("dc", 3, 1, 2, -1, -4),
    SMField("L", 1, 2, -3, +1, 0),
    SMField("ec", 1, 1, 6, -1, 0),
    SMField("Nc", 1, 1, 0, -1, 0),
)


def mod_one(x: F) -> F:
    return x - (x.numerator // x.denominator)


def sum_dim(power) -> int:
    return sum(f.dim * power(f) for f in SM)


checks: list[tuple[str, bool]] = []


def check(name: str, condition: bool) -> None:
    checks.append((name, bool(condition)))
    print(("PASS  " if condition else "FAIL  ") + name)


# ---------------------------------------------------------------------------
# A. Local continuous anomaly coefficients, in integer y=6Y normalization.
# ---------------------------------------------------------------------------
sm_local = {
    "SU3^3": 2 - 1 - 1,
    "SU3^2-y": 2 * 1 + (-4) + 2,
    "SU2^2-y": 3 * 1 + (-3),
    "y^3": sum_dim(lambda f: f.y**3),
    "grav^2-y": sum_dim(lambda f: f.y),
}
check("A1 one SM+Nc family has zero continuous anomaly vector",
      all(v == 0 for v in sm_local.values()))

# Pati--Salam: (4,2,1)+(bar4,1,2).
ps_local = {"SU4^3": 2 - 2}
check("A2 one Pati--Salam 16 has zero SU4 cubic anomaly",
      ps_local["SU4^3"] == 0)

# Far endpoint, x=6X:
# (3,2,1)_1 +(1,2,1)_-3 +(bar3,1,2)_-1 +(1,1,2)_3.
far_local = {
    "SU3^3": 2 - 2,
    "SU3^2-x": 2 * 1 + 2 * (-1),
    "SU2L^2-x": 3 * 1 + (-3),
    "SU2R^2-x": 3 * (-1) + 3,
    "x^3": 6 * 1**3 + 2 * (-3)**3 + 6 * (-1)**3 + 2 * 3**3,
    "grav^2-x": 6 * 1 + 2 * (-3) + 6 * (-1) + 2 * 3,
}
check("A3 one far-end complete family has zero continuous anomaly vector",
      all(v == 0 for v in far_local.values()))


# ---------------------------------------------------------------------------
# B. Discrete particle phase and compensated ninth-root lift.
# ---------------------------------------------------------------------------
pa = {
    "sum_q": sum_dim(lambda f: f.pa),
    "sum_q3": sum_dim(lambda f: f.pa**3),
    "SU3^2-q": 2 * 1 + (-1) + (-1),
    "SU2^2-q": 3 * 1 + 1 * 1,
    "y^2-q": sum_dim(lambda f: f.y**2 * f.pa),
    "y-q^2": sum_dim(lambda f: f.y * f.pa**2),
}
check("B1 ordinary PA has zero pure, colour and y-PA^2 sums",
      pa["sum_q"] == pa["sum_q3"] == pa["SU3^2-q"] == pa["y-q^2"] == 0)
check("B2 ordinary PA weak coefficient is four per family",
      pa["SU2^2-q"] == 4)
check("B3 ordinary PA y^2 coefficient is -72 per family",
      pa["y^2-q"] == -72)

rb = {
    "sum_r": sum_dim(lambda f: f.rb),
    "sum_r3": sum_dim(lambda f: f.rb**3),
    "SU3^2-r": 2 * 4 + (-4) + (-4),
    "SU2^2-r": 3 * 4,
    "y^2-r": sum_dim(lambda f: f.y**2 * f.rb),
    "y-r^2": sum_dim(lambda f: f.y * f.rb**2),
}
check("B4 compensated Z9 lift has zero pure, colour and y-r^2 sums",
      rb["sum_r"] == rb["sum_r3"] == rb["SU3^2-r"] == rb["y-r^2"] == 0)
check("B5 compensated Z9 weak coefficient is twelve per family",
      rb["SU2^2-r"] == 12)
check("B6 compensated Z9 y^2 coefficient is -216 per family",
      rb["y^2-r"] == -216)

# Hsieh's Spin x Z_n anomaly character:
# alpha=( (n^2+3n+2) Delta s3/(6n), 2 Delta s1/n ) mod 1.
def hsieh(n: int, s1: int, s3: int) -> tuple[F, F]:
    return (
        mod_one(F(n * n + 3 * n + 2, 6 * n) * s3),
        mod_one(F(2, n) * s1),
    )


alpha_z3 = hsieh(3, pa["sum_q"], pa["sum_q3"])
alpha_z9 = hsieh(9, rb["sum_r"], rb["sum_r3"])
pa_s1_canonical = sum_dim(lambda f: f.pa % 3)
pa_s3_canonical = sum_dim(lambda f: (f.pa % 3) ** 3)
rb_s1_canonical = sum_dim(lambda f: f.rb % 9)
rb_s3_canonical = sum_dim(lambda f: (f.rb % 9) ** 3)
check("B7 pure Omega5^Spin(BZ3)=Z9 character is zero per family",
      alpha_z3 == (F(0), F(0))
      and hsieh(3, pa_s1_canonical, pa_s3_canonical) == (F(0), F(0)))
check("B8 pure Omega5^Spin(BZ9)=Z27+Z3 character is zero per family",
      alpha_z9 == (F(0), F(0))
      and hsieh(9, rb_s1_canonical, rb_s3_canonical) == (F(0), F(0)))

# Mixed instanton mapping-torus phases.  Divisibility by n is the statement
# that exp(2 pi i A/n)=1.  The half-localized coefficient must also pass.
nf = 3
check("B9 one-family compensated weak mapping torus is nontrivial mod 9",
      rb["SU2^2-r"] % 9 != 0)
check("B10 three-family compensated weak mapping torus is trivial mod 9",
      (nf * rb["SU2^2-r"]) % 9 == 0)
check("B11 its conventional half-localized coefficient is still trivial mod 9",
      (nf * rb["SU2^2-r"] // 2) % 9 == 0)
check("B12 three-family PS PA weak mapping tori are trivial mod 3",
      (nf * 4) % 3 == 0 and (nf * -4) % 3 == 0)
check("B13 their conventional half-localized coefficients remain trivial mod 3",
      (nf * 4 // 2) % 3 == 0 and (nf * -4 // 2) % 3 == 0)


# ---------------------------------------------------------------------------
# C. Explicit anomaly-free continuous witnesses for liftable finite bundles.
# They are mathematical charge lifts, not claimed physical gauge symmetries.
# ---------------------------------------------------------------------------
u1_witness = (
    {"Q": 4, "uc": -4, "dc": -4, "L": -18, "ec": 18, "Nc": 18},
    {"Q": 4, "uc": -4, "dc": -4, "L": -9, "ec": 9, "Nc": 9},
    {"Q": 4, "uc": -4, "dc": -4, "L": -9, "ec": 9, "Nc": 9},
)
fmap = {f.name: f for f in SM}


def u1_anomalies() -> dict[str, int]:
    out = {k: 0 for k in (
        "SU3^2-t", "SU2^2-t", "y^2-t", "y-t^2", "grav^2-t", "t^3"
    )}
    for gen in u1_witness:
        q, u, d, l, e, n = (gen[k] for k in ("Q", "uc", "dc", "L", "ec", "Nc"))
        out["SU3^2-t"] += 2 * q + u + d
        out["SU2^2-t"] += 3 * q + l
        out["y^2-t"] += 6 * q + 48 * u + 12 * d + 18 * l + 36 * e
        out["y-t^2"] += 6 * q*q - 12 * u*u + 6 * d*d - 6 * l*l + 6 * e*e
        out["grav^2-t"] += 6 * q + 3 * u + 3 * d + 2 * l + e + n
        out["t^3"] += 6 * q**3 + 3 * u**3 + 3 * d**3 + 2 * l**3 + e**3 + n**3
    return out


check("C1 generation-dependent U1 witness reduces exactly to rB mod 9",
      all(gen[f.name] % 9 == f.rb % 9 for gen in u1_witness for f in SM))
check("C2 that witness has zero complete local anomaly vector",
      all(v == 0 for v in u1_anomalies().values()))

# At the PS endpoint the ordinary PA Z3 has an even simpler continuous lift:
# charges a=(1,1,-2) on (4,2,1), b=-a on (bar4,1,2).
a = (1, 1, -2)
b = tuple(-x for x in a)
check("C3 PS continuous witness reduces to (+1,-1) PA mod 3",
      all(x % 3 == 1 for x in a) and all(x % 3 == -1 % 3 for x in b))
check("C4 PS continuous witness cancels linear, cubic and all mixed anomalies",
      sum(a) == sum(b) == 0
      and sum(x**3 for x in a) + sum(x**3 for x in b) == 0)


# ---------------------------------------------------------------------------
# D. Faithful-kernel and mod-two data.
# ---------------------------------------------------------------------------
# Phases are recorded in turns (units of 2*pi), hence an integer sum is 1.
check("D1 long z6 kernel is trivial on (3,4)_1",
      mod_one(F(1, 3) + F(1, 2) + F(1, 6)) == 0)
check("D2 long z6 kernel is trivial on (1,4)_-3",
      mod_one(F(1, 2) - F(3, 6)) == 0)
kernel_h = {
    "Q": F(1, 3) + F(1, 2) + F(1, 6),
    "uc": -F(1, 3) - F(4, 6),
    "dc": -F(1, 3) + F(2, 6),
    "L": F(1, 2) - F(3, 6),
    "ec": F(6, 6),
    "Nc": F(0),
}
check("D3 junction z6 kernel is trivial on every SM+Nc representation",
      all(mod_one(v) == 0 for v in kernel_h.values()))

# The available 4d mod-two indices are multiplicity parities.
weak_doublets = nf * 4
spin5_fundamentals = nf * (3 + 1)
check("D4 SU2L Witten index is zero at every complete-family endpoint",
      weak_doublets % 2 == 0)
check("D5 SU2R Witten index is zero where SU2R is present",
      weak_doublets % 2 == 0)
check("D6 Spin5=USp(4) fundamental mod-two character is even",
      spin5_fundamentals == 12 and spin5_fundamentals % 2 == 0)
check("D7 odd-primary Z3 and Z9 bordism sectors carry no mod-two character",
      __import__("math").gcd(9, 2) == 1 and __import__("math").gcd(27, 2) == 1)


# ---------------------------------------------------------------------------
# E. Covering-group five-dimensional parity half-levels.
# ---------------------------------------------------------------------------
parity = {
    "short_SU4^3": F(nf * (2 + 2), 2),
    "long_SU3^3": F(nf * 4, 2),
    "long_x^3": F(nf * (12 - 108), 2),
    "long_x_SU3^2": F(nf * 4, 2),
    "long_x_Spin5^2": F(nf * (3 - 3), 2),
    "long_x_grav^2": F(nf * (12 - 12), 2),
}
expected_parity = {
    "short_SU4^3": F(6),
    "long_SU3^3": F(6),
    "long_x^3": F(-144),
    "long_x_SU3^2": F(6),
    "long_x_Spin5^2": F(0),
    "long_x_grav^2": F(0),
}
check("E1 covering-group parity half-level ledger matches the frozen audit",
      parity == expected_parity)
check("E2 every covering-group parity half-level is integral",
      all(v.denominator == 1 for v in parity.values()))


failed = [name for name, ok in checks if not ok]
print()
print("CONTINUOUS_SM", sm_local)
print("CONTINUOUS_PS", ps_local)
print("CONTINUOUS_FAR", far_local)
print("DISCRETE_PA", pa)
print("DISCRETE_RB", rb)
print("HSIEH_Z3", alpha_z3)
print("HSIEH_Z9", alpha_z9)
print("U1_WITNESS_ANOMALIES", u1_anomalies())
print("MOD2", {"weak_each": weak_doublets % 2, "Spin5": spin5_fundamentals % 2})
print("PARITY_HALF_LEVELS", parity)
print(f"SUMMARY {len(checks) - len(failed)}/{len(checks)} PASS")
print("SCOPE liftable/local/pure-discrete arithmetic only; quotient graph eta not computed")
if failed:
    raise SystemExit(1)
