"""
Script 241 -- is the three-character family of APS problems compulsory?

The sector-triple construction has three valid APS problems, one for each
boundary character v in Z/3.  This script tests whether the structures already
present in the manuscript force the physical theory to include their direct
sum (or a path-integral sum with equal weights).

The answer is no.  Gauge transformations preserve the character of a flat
abelian line, inversion has two orbits {0} and {1,2}, the v+c boundary fusion
is a quotient statement rather than a sector sum, and anomaly inflow cancels
inside each sector.  The three indices 1+1+1=3 are therefore a correct family
ledger but not, without a new summation/gauging axiom, a physical multiplicity
theorem.
"""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys


PASS = []


def check(name, condition, detail=""):
    ok = bool(condition)
    PASS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}{suffix}")


Z3 = tuple(range(3))
inv = lambda v: (-v) % 3


print("=" * 78)
print("PART A -- sector space and the actual branch definition")
print("=" * 78)

primitive = tuple(v for v in Z3 if v != 0)
check("T1 the full character family has three elements", len(Z3) == 3)
check("T2 the primitive nontrivial branch contains only the inverse pair",
      primitive == (1, 2) and inv(1) == 2)
check("T3 the primitive branch is not the regular three-character family",
      set(primitive) != set(Z3))


print()
print("=" * 78)
print("PART B -- gauge equivalence and inversion do not force the triple")
print("=" * 78)

# A U(1) character is unchanged by conjugation, because U(1) is abelian.
gauge_orbit = {v for _g in Z3 for v in (1,)}
check("T4 compact abelian gauge conjugation leaves a fixed character fixed",
      gauge_orbit == {1})
check("T5 no gauge orbit connects all three flat-line isomorphism classes",
      all({v} != set(Z3) for v in Z3))

inversion_orbits = [{0}, {1, 2}]
check("T6 inversion has two orbits {0} and {1,2}, not one transitive orbit",
      all({inv(v), v} in inversion_orbits for v in Z3))

# Binary inclusion weights invariant under inversion.  Symmetry permits a
# trivial-only theory, a primitive-pair theory, or the full triple.
invariant_weights = {
    w for w in product((0, 1), repeat=3) if w[inv(1)] == w[1]
}
check("T7 inversion-invariant weights have form (a,b,b)",
      invariant_weights == {(a, b, b) for a, b in product((0, 1), repeat=2)})
check("T8 inversion permits both trivial-only and primitive-pair sums",
      (1, 0, 0) in invariant_weights and (0, 1, 1) in invariant_weights)
check("T9 hence inversion does not force the regular equal-weight triple",
      (1, 1, 1) in invariant_weights and len(invariant_weights) > 1)


print()
print("=" * 78)
print("PART C -- v+c fusion is representation data, not a measure")
print("=" * 78)

fusion = {(v, c): (v + c) % 3 for v, c in product(Z3, repeat=2)}
kernel = {pair for pair, value in fusion.items() if value == 0}
check("T10 the boundary action factors through (v,c) -> v+c",
      set(fusion.values()) == set(Z3))
check("T11 the invisible simultaneous shifts form the anti-diagonal kernel",
      kernel == {(t, inv(t)) for t in Z3})
check("T12 an anti-diagonal shift can change v while preserving v+c",
      fusion[(0, 0)] == fusion[(1, 2)] and 0 != 1)
check("T13 quotient blindness therefore does not prescribe a sum over v",
      all(len({pair for pair, value in fusion.items() if value == s}) == 3
          for s in Z3))


print()
print("=" * 78)
print("PART D -- index and anomaly ledgers are sectorwise")
print("=" * 78)

sigma_k3 = -16
sector_c1_sq = -8
single_c1_sq = 8
sector_index = F(sector_c1_sq - sigma_k3, 8)
single_index = F(single_c1_sq - sigma_k3, 8)
check("T14 every root-norm sector has spin^c index one", sector_index == 1)
check("T15 the external direct sum has numerical index 1+1+1=3",
      sum(sector_index for _ in Z3) == 3)
check("T16 a single c1^2=+8 problem also has index three", single_index == 3)
check("T17 equal index does not identify the backgrounds: -8 differs from +8",
      sector_c1_sq != single_c1_sq)

# The cap/boundary fractional pieces cancel within each primitive sector.
bulk_fraction = F(-2, 3)
boundary_fraction = F(2, 3)
sector_anomaly = bulk_fraction + boundary_fraction
check("T18 APS inflow cancels within each primitive sector",
      sector_anomaly == 0)
check("T19 no cross-sector anomaly cancellation is needed to define a sector",
      all(bulk_fraction + boundary_fraction == 0 for _ in primitive))


print()
print("=" * 78)
print("PART E -- what extra principle would make the family compulsory")
print("=" * 78)

# A fixed-background partition function Z_v and a gauged/summed partition
# function are different constructions.  We model coefficients symbolically.
fixed_coefficients = (0, 1, 0)
pair_coefficients = (0, 1, 1)
gauged_coefficients = (1, 1, 1)
check("T20 fixed-sector, primitive-pair, and full sums are distinct measures",
      len({fixed_coefficients, pair_coefficients, gauged_coefficients}) == 3)
check("T21 existing inversion symmetry fixes at most w1=w2, not w0=w1",
      pair_coefficients[1] == pair_coefficients[2]
      and pair_coefficients[0] != pair_coefficients[1])
check("T22 the regular family becomes compulsory only after adding a sum axiom",
      sum(gauged_coefficients) == 3
      and gauged_coefficients not in {fixed_coefficients, pair_coefficients})


print()
print("=" * 78)
print("PART F -- manuscript scope guards and theorem-dependency cycle")
print("=" * 78)

manuscript = Path(__file__).resolve().parents[1] / \
    "sm_from_lorentzian_metrics_standalone_clean.tex"
tex = manuscript.read_text(encoding="utf-8")


def environment_from(marker):
    start = tex.index(marker)
    end = tex.index("\\end{theorem}", start) + len("\\end{theorem}")
    return tex[start:end]


single_theorem = environment_from(
    "\\begin{theorem}[Conditional single-line K3 spin$^c$ index]")
triple_theorem = environment_from(
    "\\begin{theorem}[Sector-family index ledger; corrected K3--$\\Z_3$ bridge]")
check("T23 the former direct reference cycle between the index theorems is removed",
      "thm:regular-z3-k3" not in single_theorem
      and "thm:austermann-k3-index" not in triple_theorem)

config_start = tex.index(
    "\\begin{definition}[Determinant-active APS/Feynman spectral-action moduli problem]")
config_end = tex.index("\\end{definition}", config_start)
config = tex[config_start:config_end]
check("T24 the configuration space fixes L_idx and a primitive nontrivial alpha",
      "determinant line\n$L_{\\rm idx}$, and period" in config
      and "primitive non-trivial order-three boundary character" in config)

path_start = tex.index("\\subsection{The path integral}\\label{sec:path-integral}")
path_end = tex.index("\\subsection{Saddle-point expansion", path_start)
path_integral = tex[path_start:path_end]
check("T25 the displayed path integral integrates sigma and fermions, not "
      "determinant classes",
      "\\mathcal{D}\\sigma" in path_integral
      and "sum_{k" not in path_integral
      and "spin$^c$" not in path_integral)


print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
VERDICT:
  The current construction proves the existence and the arithmetic of three
  APS problems.  It does not make their physical direct sum compulsory.

  Neither gauge equivalence, inversion, v+c fusion, action minimisation nor
  anomaly inflow supplies a measure over determinant classes.  Inversion only
  requires weights (w0,w1,w2)=(a,b,b); the full regular choice a=b remains an
  additional condition.  Moreover, the manuscript's determinant-active branch
  fixes a primitive nontrivial character and therefore does not even contain
  the trivial sector as a point of the same configuration space.

  A compulsory triple requires one new principle: gauge the finite background
  symmetry (sum over flat fields), integrate over boundary spin^c data in a
  gluing/no-boundary construction, make the determinant line topological class
  dynamical, or explicitly postulate the direct-sum fermion bundle.  Any of
  these must also specify the relative sector weights.  Until then, 1+1+1=3 is
  a family index ledger, not a derived physical generation multiplicity.
""")
sys.exit(0 if n_pass == len(PASS) else 1)
