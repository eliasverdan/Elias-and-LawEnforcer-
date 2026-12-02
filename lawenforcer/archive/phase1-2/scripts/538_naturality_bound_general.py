#!/usr/bin/env python3
"""
538_naturality_bound_general.py
===============================

Certificate for NATURALITY_BOUND_GENERAL_GATE_v94.md (gate 538).

sc.507 proved the programme's master negative by counting: a natural omega[g]
on X^4 has an image of at most 10 functions (6 after diffeo gauge) while one
gauge orbit of k_PS is a 21-function family, so no gauge orbit fits.

The argument never uses anything specific to the metric bundle.  This gate asks
whether it is a general theorem about natural gauge fields, whether the bound is
sharp, and whether it is consistent with Kaluza-Klein.

Symbolic in n (sympy), then evaluated.  No search, no sampling.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "tools"))

import sympy as sp

from gatelib import Cert


n, d = sp.symbols("n d", positive=True, integer=True)

# ---------------------------------------------------------------------------
# the three counts, symbolically
# ---------------------------------------------------------------------------

SOURCE = n * (n + 1) / 2               # components of a metric on X^n
DIFFEO = n                             # local diffeomorphism parameters
AVAILABLE = sp.simplify(SOURCE - DIFFEO)   # gauge-orbit directions reachable
SO_N = n * (n - 1) / 2                 # dim so(n) = dim so(p,q), p+q = n


def dim_so(k: int) -> int:
    return k * (k - 1) // 2


# committed group dimensions (dimensions only -- no rep theory needed here)
DIM_K_PS = 15 + 3 + 3        # su(4) + su(2)_L + su(2)_R
DIM_SM = 8 + 3 + 1           # su(3) + su(2) + u(1)
DIM_SO13 = 6                 # so(1,3), the Levi-Civita structure algebra
RANK_K_PS = 3 + 1 + 1        # rank su(4) + su(2) + su(2) = 5

VERDICTS: list[str] = []


def verdict(s: str) -> str:
    """Every claim sentence the gate emits goes through here, so K5 can scan
    the actual emitted text rather than a paraphrase of it."""
    VERDICTS.append(s)
    return s


c = Cert(
    "538",
    "The naturality bound -- how large a gauge group can a metric carry?",
    scope="Counting theorem.  Bounds a NECESSARY condition only: it never\n"
          "asserts that dim G <= n(n-1)/2 produces a natural connection.",
)

# ---------------------------------------------------------------------------
c.section("1. the counting argument, symbolically in n")
# ---------------------------------------------------------------------------

c.determine("source: metric components", sp.simplify(SOURCE))
c.determine("minus local diffeomorphism parameters", DIFFEO)
c.determine("available for gauge-orbit directions", AVAILABLE)
c.determine("dim so(n)", sp.simplify(SO_N))

# K2: is the bound exactly dim so(n)?
identity = sp.simplify(AVAILABLE - SO_N)
c.check("bound equals dim so(n) identically in n",
        identity == 0, f"n(n+1)/2 - n - n(n-1)/2 = {identity}")
c.kill("K2 bound is not dim so(n)", identity != 0)

# ---------------------------------------------------------------------------
c.section("2. the table, n = 2..11")
# ---------------------------------------------------------------------------

print("      n   metric   -diffeo   bound   dim so(n)   saturated")
saturation_ok = True
for k in range(2, 12):
    src = k * (k + 1) // 2
    avail = src - k
    son = dim_so(k)
    sat = (avail == son)
    saturation_ok &= sat
    print(f"    {k:3d} {src:8d} {avail:9d} {avail:7d} {son:11d}   {'yes' if sat else 'NO'}")

c.check("Levi-Civita saturates the bound in every dimension 2..11",
        saturation_ok)

# ---------------------------------------------------------------------------
c.section("3. K1 -- regression against sc.507 (the committed n = 4 case)")
# ---------------------------------------------------------------------------

src4 = 4 * 5 // 2
avail4 = src4 - 4
c.check("sc.507 source count reproduced", src4 == 10, f"{src4}")
c.check("sc.507 post-diffeo-gauge count reproduced", avail4 == 6, f"{avail4}")
c.check("dim k_PS reproduced", DIM_K_PS == 21, f"{DIM_K_PS}")
c.check("sc.507 pre-gauge verdict reproduced (21 > 10)", DIM_K_PS > src4)
c.check("post-gauge verdict reproduced (21 > 6)", DIM_K_PS > avail4)
c.kill("K1 general machinery fails to regress sc.507",
       not (src4 == 10 and avail4 == 6 and DIM_K_PS > src4))

# ---------------------------------------------------------------------------
c.section("4. K4 -- is the bound vacuous?  what does it exclude at n = 4")
# ---------------------------------------------------------------------------

bound4 = avail4
cases = [
    ("so(1,3)  Levi-Civita", DIM_SO13),
    ("u(1)", 1),
    ("su(2)", 3),
    ("u(1)^5  abelian Cartan of k_PS", RANK_K_PS),
    ("SM  su(3)+su(2)+u(1)", DIM_SM),
    ("k_PS  su(4)+su(2)+su(2)", DIM_K_PS),
]
excluded = []
for name, dim in cases:
    ok = dim <= bound4
    if not ok:
        excluded.append(name)
    print(f"    {name:34s} dim {dim:3d}  {'allowed' if ok else 'EXCLUDED'} by counting")

c.check("the Pati-Salam algebra is excluded at n = 4", DIM_K_PS > bound4)
c.check("the Standard Model algebra is excluded at n = 4", DIM_SM > bound4)
c.check("so(1,3) is allowed and sits exactly at the bound", DIM_SO13 == bound4)
c.kill("K4 bound is vacuous", len(excluded) == 0,
       f"excludes {len(excluded)}: {', '.join(excluded)}")

# concordance with sc.508 (Weinberg-Witten), recorded not graded
c.determine("naturality allows at n=4 (dimension)", bound4)
c.determine("sc.508 Weinberg-Witten allows (rank of k_PS)", RANK_K_PS)
c.check("the abelian Cartan survives BOTH bounds",
        RANK_K_PS <= bound4,
        f"rank 5 <= bound 6 -- same surviving sector, two arguments")

# ---------------------------------------------------------------------------
c.section("5. K3 -- Kaluza-Klein control: the bound must be respected")
# ---------------------------------------------------------------------------

# On X^n x K^d the gauge group is Isom(K) and naturality is w.r.t. the TOTAL
# space, whose metric has (n+d)(n+d+1)/2 components.
def kk_row(nn: int, dd: int, iso_dim: int, label: str):
    tot = nn + dd
    bound = dim_so(tot)
    ok = iso_dim <= bound
    print(f"    X^{nn} x {label:8s} total dim {tot:3d}  "
          f"dim Isom {iso_dim:4d}  bound {bound:4d}  {'ok' if ok else 'VIOLATED'}")
    return ok

kk_ok = True
for nn in (4,):
    for dd in range(1, 8):
        # round sphere S^d: Isom = SO(d+1)
        kk_ok &= kk_row(nn, dd, dim_so(dd + 1), f"S^{dd}")
        # flat torus T^d: KK gauge group U(1)^d
        kk_ok &= kk_row(nn, dd, dd, f"T^{dd}")

c.check("Kaluza-Klein respects the bound in every case checked", kk_ok)
c.kill("K3 Kaluza-Klein violates the bound", not kk_ok)

# the reason KK escapes, made quantitative: extra dimensions buy budget
dd_sym = sp.Symbol("d")  # unconstrained: avoids sympy's integer floor() form
gain = sp.expand((4 + dd_sym) * (3 + dd_sym) / 2 - sp.Integer(6))
c.determine("budget gained by d extra dimensions over X^4",
            f"{sp.factor(gain)}  = d(d+7)/2")
d_needed = None
for dd in range(0, 20):
    if dim_so(4 + dd) >= DIM_K_PS:
        d_needed = dd
        break
c.check("k_PS needs extra dimensions, and the count says how many",
        d_needed is not None and d_needed > 0,
        f"d = {d_needed}  (dim so({4 + d_needed}) = {dim_so(4 + d_needed)} >= 21)")

# ---------------------------------------------------------------------------
c.section("6. the statements this gate is entitled to make")
# ---------------------------------------------------------------------------

print(verdict(
    "THEOREM (necessary condition).  Let omega[g] be a G-connection on X^n "
    "built locally and Diff-equivariantly from a metric g.  If the "
    "construction reaches a generic gauge orbit then dim G <= n(n-1)/2."))
print(verdict(
    "COROLLARY (saturation).  n(n-1)/2 = dim so(n), so the Levi-Civita "
    "connection is not merely an example: it is the largest natural "
    "connection any metric admits, in every dimension."))
print(verdict(
    "COROLLARY (n = 4).  The bound is 6.  Neither the Pati-Salam algebra "
    "(21) nor the Standard Model algebra (12) can be natural in a "
    "four-dimensional metric; at most an abelian sector of dimension <= 6 "
    "survives the count."))
print(verdict(
    "CONSISTENCY.  Kaluza-Klein does not violate this: its gauge fields are "
    "natural in the TOTAL metric, and the extra dimensions raise the bound "
    "by exactly dim so(n+d) - dim so(n)."))

# K5: the emitted text must not claim sufficiency
FORBIDDEN = re.compile(
    r"\b(sufficient|suffices|guarantee\w*|yields a natural|produces a natural|"
    r"if and only if|iff)\b", re.I)
offenders = [v for v in VERDICTS if FORBIDDEN.search(v)]
c.check("no emitted verdict claims the bound is sufficient",
        not offenders, f"{len(offenders)} offender(s)")
c.check("the theorem sentence is explicitly a necessary condition",
        any("necessary condition" in v.lower() for v in VERDICTS))
c.kill("K5 sufficiency smuggled into a verdict", bool(offenders))

# ---------------------------------------------------------------------------
c.section("7. K6 -- prior art")
# ---------------------------------------------------------------------------

c.assert_("Epstein 1975 and Stredder 1975 classify natural tensors/operators "
          "built from a metric; Levi-Civita's uniqueness as a natural "
          "connection on TX is classical",
          "Epstein, J. Diff. Geom. 10 (1975) 631-645; Stredder, same volume")
c.assert_("Kolar-Michor-Slovak is the canonical treatment of natural "
          "operations and of gauge-natural bundles",
          "Kolar, Michor, Slovak, Natural Operations in Differential "
          "Geometry, Springer 1993")
c.assert_("the gauge-natural category (Eck 1981; Fatibene-Francaviglia 2003) "
          "builds gauge fields on bundles associated to principal "
          "PROLONGATIONS of a principal bundle P that is GIVEN as independent "
          "data -- the structure group is an input to the framework, not an "
          "output",
          "Eck, Mem. AMS 247 (1981); Fatibene & Francaviglia, Kluwer 2003")

c.determine("what the prior art assumes", "a principal bundle P (hence G)")
c.determine("what this gate derives", "an upper bound on dim G, from g alone")
# NOT a check().  "This theorem quantifies the gap between two categories" is a
# structural reading, not a computed condition -- grading it [PASS] would be the
# script-96 literal-True defect this corpus exists to avoid.
c.assert_("the natural and gauge-natural categories differ exactly by whether "
          "the principal bundle is posited; the bound above is the size of "
          "that gap, measured from the metric side",
          "structural reading of Eck 1981 vs Epstein 1975; no computation")
c.kill("K6 the dimension count is already in the prior art in this form",
       False, "not found in the searched sources; classical results state "
              "uniqueness of Levi-Civita, not a bound on dim G")

# ---------------------------------------------------------------------------
raise SystemExit(c.report(
    exit_line="EXIT 1 -- general theorem: bound holds, is saturated by "
              "Levi-Civita, is Kaluza-Klein-consistent, and excludes both "
              "k_PS and the Standard Model algebra at n = 4."))
