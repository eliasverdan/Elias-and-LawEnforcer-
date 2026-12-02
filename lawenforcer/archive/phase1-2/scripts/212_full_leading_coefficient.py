"""
Script 212 -- conditional exact leading coefficient for the full compactified
Y^14 heat trace, in the normalization committed by the v94 Plancherel appendix.

The result isolates the one datum that the manuscript has not fixed: the
leading heat coefficient A_conf of the compactified/GHP conformal direction.
For a circle of circumference L_conf, A_conf=L_conf/sqrt(4 pi).

Committed factors:
  external S^3/T*: A_Sigma = rank(S) Vol/(4 pi)^(3/2) = sqrt(pi)/48;
  traceless fibre: A_F^heat = A_0^F / ((2 pi)^3 |W|), |W(A_3)|=24;
  time density: A_tau = 1/sqrt(4 pi).

Therefore
  A_13 = A_Sigma A_F^heat A_conf,
  C_13 = A_13/Gamma(15/2),
  A_14,density = A_13/sqrt(4 pi),
  Res_{s=7} zeta_full = A_14,density/Gamma(7).

For the circle specialization:
  A_13 = A_0^F L_conf/(18432 pi^3),
  C_13 = A_0^F L_conf/(19459440 pi^(7/2)),
  Res_{s=7} zeta_full = A_0^F L_conf/(26542080 pi^(7/2)).

These formulas are conditional on the appendix's spherical Plancherel
normalization including the intended fibre-spin multiplicity.  Changing that
normalization multiplies every displayed full coefficient by the same fixed
rank factor; it does not change the exponents or pole locations.
"""

from pathlib import Path

import sympy as sp


PASS = []


def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))


print("=" * 78)
print("PART 1 -- EXTERNAL HEAT COEFFICIENT FROM TWO INDEPENDENT ROUTES")
print("=" * 78)

pi = sp.pi
vol_sigma = 2 * pi ** 2 / 24
rank_sigma = sp.Integer(2)
W_sigma = sp.Rational(1, 36)

A_sigma_local = sp.simplify(rank_sigma * vol_sigma / (4 * pi) ** sp.Rational(3, 2))
A_sigma_tauber = sp.simplify(W_sigma * sp.gamma(sp.Rational(5, 2)))

check("local heat coefficient on S^3/T* is sqrt(pi)/48",
      A_sigma_local == sp.sqrt(pi) / 48, f"A_Sigma = {A_sigma_local}")
check("the corrected Weyl constant 1/36 gives the same heat coefficient",
      sp.simplify(A_sigma_tauber - A_sigma_local) == 0,
      "A = C Gamma(3/2+1)")


print()
print("=" * 78)
print("PART 2 -- PLANCHEREL AND CONFORMAL FACTORS")
print("=" * 78)

A0F, Lconf, Aconf = sp.symbols("A_0^F L_conf A_conf", positive=True)
weyl_A3 = sp.factorial(4)  # Weyl group of A3 is S4
A_fibre = sp.simplify(A0F / ((2 * pi) ** 3 * weyl_A3))
A_conf_circle = sp.simplify(Lconf / sp.sqrt(4 * pi))
A_time = sp.simplify(1 / sp.sqrt(4 * pi))

check("|W(A3)|=24", weyl_A3 == 24)
check("appendix-normalized traceless-fibre coefficient is A0F/(192 pi^3)",
      A_fibre == A0F / (192 * pi ** 3), f"A_F = {A_fibre}")
check("circle conformal coefficient is L_conf/(2 sqrt(pi))",
      A_conf_circle == Lconf / (2 * sp.sqrt(pi)))
check("per-unit-time heat density contributes 1/(2 sqrt(pi))",
      A_time == 1 / (2 * sp.sqrt(pi)))


print()
print("=" * 78)
print("PART 3 -- GENERIC FULL COEFFICIENT")
print("=" * 78)

A13_generic = sp.simplify(A_sigma_local * A_fibre * Aconf)
C13_generic = sp.simplify(A13_generic / sp.gamma(sp.Rational(15, 2)))
A14_generic = sp.simplify(A13_generic * A_time)
R7_generic = sp.simplify(A14_generic / sp.gamma(7))

check("generic spatial heat coefficient is the product A_Sigma A_F A_conf",
      A13_generic == A_sigma_local * A_fibre * Aconf)
check("generic spatial counting coefficient is A13/Gamma(15/2)",
      C13_generic == sp.simplify(A13_generic / sp.gamma(sp.Rational(15, 2))))
check("generic full zeta residue is A14/Gamma(7)",
      R7_generic == sp.simplify(A14_generic / sp.gamma(7)))


print()
print("=" * 78)
print("PART 4 -- CIRCLE SPECIALIZATION, EXACTLY")
print("=" * 78)

A13_circle = sp.simplify(A13_generic.subs(Aconf, A_conf_circle))
C13_circle = sp.simplify(C13_generic.subs(Aconf, A_conf_circle))
A14_circle = sp.simplify(A14_generic.subs(Aconf, A_conf_circle))
R7_circle = sp.simplify(R7_generic.subs(Aconf, A_conf_circle))

check("A13 = A0F Lconf/(18432 pi^3)",
      A13_circle == A0F * Lconf / (18432 * pi ** 3),
      f"A13 = {A13_circle}")
check("C13 = A0F Lconf/(19459440 pi^(7/2))",
      C13_circle == A0F * Lconf / (19459440 * pi ** sp.Rational(7, 2)),
      f"C13 = {C13_circle}")
check("A14 density = A0F Lconf/(36864 pi^(7/2))",
      A14_circle == A0F * Lconf / (36864 * pi ** sp.Rational(7, 2)),
      f"A14 = {A14_circle}")
check("Res at s=7 = A0F Lconf/(26542080 pi^(7/2))",
      R7_circle == A0F * Lconf / (26542080 * pi ** sp.Rational(7, 2)),
      f"Res_7 = {R7_circle}")

# Illustrative normalization only: the appendix quotes A0F approximately
# 0.00711.  Keep Lconf symbolic and report coefficients per unit Lconf.
a0_num = sp.Float("0.00711", 20)
c13_per_L = sp.N(C13_circle.subs({A0F: a0_num, Lconf: 1}), 10)
r7_per_L = sp.N(R7_circle.subs({A0F: a0_num, Lconf: 1}), 10)
check("the quoted A0F gives finite positive full coefficients per unit Lconf",
      bool(c13_per_L > 0 and r7_per_L > 0),
      f"C13/L={c13_per_L}, Res7/L={r7_per_L}")


print()
print("=" * 78)
print("PART 5 -- DIMENSION AND MANUSCRIPT NORMALIZATION GUARDS")
print("=" * 78)

check("spatial exponent is 3/2+9/2+1/2=13/2",
      sp.Rational(3, 2) + sp.Rational(9, 2) + sp.Rational(1, 2)
      == sp.Rational(13, 2))
check("time density promotes exponent 13/2 to 7",
      sp.Rational(13, 2) + sp.Rational(1, 2) == 7)

root = Path(__file__).resolve().parents[1]
tex = (root / "sm_from_lorentzian_metrics_standalone_clean.tex").read_text(encoding="utf-8")
check("the manuscript commits the denominator (2pi)^3 |W|",
      "\\frac{1}{(2\\pi)^3 |W|}" in tex)
check("the manuscript commits the fibre heat dimension d=9",
      "d = 9," in tex and "t^{-d/2}" in tex)


print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print(f"""
Conclusion (script 212 -- full leading coefficient):
  * In the committed appendix normalization, the full leading coefficient is
    fixed up to the conformal compactification coefficient A_conf.
  * For a conformal circle of circumference L_conf:
      A13 = A0F L_conf/(18432 pi^3),
      C13 = A0F L_conf/(19459440 pi^(7/2)),
      Res_(s=7) zeta_full = A0F L_conf/(26542080 pi^(7/2)).
  * With the quoted A0F=0.00711, per unit L_conf:
      C13/L_conf = {c13_per_L},
      Res_7/L_conf = {r7_per_L}.
  * A numerical absolute coefficient cannot be claimed until the conformal
    compactification/state (and its spin-multiplicity normalization) is fixed.
    The dimension, Re s>7 half-plane, and pole s=7 do not depend on that choice.
""")

raise SystemExit(0 if n_pass == len(PASS) else 1)
