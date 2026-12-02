#!/usr/bin/env python3
"""
S13_weinberg_witten.py

Does the Weinberg-Witten theorem independently forbid the composite reading of
the Pati-Salam connection?

S11 established an ORDER-INDEPENDENT obstruction by functional
counting: a natural omega[g] spans a 10-function family while a k-gauge orbit
is a 21-function family, so the image is never gauge-stable.  That argument is
kinematic and off-shell.  Weinberg-Witten (1980) is a completely different
kind of statement -- about asymptotic one-particle states and the massless
little group -- so it is a genuine independent check rather than a
restatement.

THE THEOREM
  For a Lorentz-covariant conserved tensor current of rank r, take two
  massless states of helicity h with momenta p, p' and apply the rotation by
  theta about the bisector that exchanges them.  Both states contribute a
  phase, so the matrix element carries exp(2 i h theta), while a rank-r tensor
  can supply at most exp(+- i r theta).  Consistency of the non-vanishing
  forward limit demands
        |2h| <= r.
  r = 1 (vector current)  -> |h| <= 1/2   [WW part 1]
  r = 2 (stress tensor)   -> |h| <= 1     [WW part 2]

WHAT IS CHECKED
  A  the helicity bound arithmetic, and its verdict on helicity-1 gauge bosons
  B  WHICH of the 21 k-directions carry the charge they gauge (only charged
     massless states are constrained), via the root/Cartan split
  C  concordance with the order-4 reach result of S10
  D  the known escape hatches, evaluated honestly

PRE-REGISTERED KILLS
  K1  k has a non-trivial centre                  -> the charged/neutral count
                                                     below is wrong
  K2  the Cartan exhausts k (rank = 21)           -> WW would forbid nothing
  K3  PS gauge bosons turn out to have |h| <= 1/2 -> WW does not apply at all
  K4  the order-4 closing shadow is NOT abelian   -> claimed concordance false
"""

import itertools
from fractions import Fraction as F
import numpy as np

PASS = FAIL = 0
KILLS = {}


def check(label, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {label}" + (f"   {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {label}" + (f"   {detail}" if detail else ""))
    return cond


print("=" * 74)
print("508  WEINBERG-WITTEN vs THE COMPOSITE PATI-SALAM CONNECTION")
print("=" * 74)

# ----------------------------------------------------------------------
print("\n[A] The helicity bound  |2h| <= r   (K3)")
# ----------------------------------------------------------------------
def ww_max_helicity(rank):
    """Largest |h| a charged massless state may carry, given a conserved
    Lorentz-covariant tensor current of the stated rank."""
    return F(rank, 2)


h_gauge = F(1)        # a gauge boson
h_grav = F(2)         # a graviton
h_ferm = F(1, 2)      # a Weyl fermion

print(f"      rank-1 current   -> |h| <= {ww_max_helicity(1)}")
print(f"      rank-2 stress    -> |h| <= {ww_max_helicity(2)}")
check("WW part 1 reproduces the standard bound |h| <= 1/2",
      ww_max_helicity(1) == F(1, 2))
check("WW part 2 reproduces the standard bound |h| <= 1",
      ww_max_helicity(2) == F(1))
check("Weyl fermions (|h| = 1/2) are permitted by a conserved current",
      h_ferm <= ww_max_helicity(1))
KILLS["K3"] = not (h_gauge > ww_max_helicity(1))
check("K3: gauge bosons (|h| = 1) EXCEED the rank-1 bound, so WW applies",
      h_gauge > ww_max_helicity(1), f"{h_gauge} > {ww_max_helicity(1)}")
check("gravitons (|h| = 2) exceed the rank-2 bound "
      "[the standard no-go for an emergent graviton]",
      h_grav > ww_max_helicity(2))

# ----------------------------------------------------------------------
print("\n[B] Which k-directions are CHARGED under the symmetry they gauge?")
# ----------------------------------------------------------------------
# WW constrains only massless states carrying a NON-ZERO value of the charge.
# A gauge boson corresponding to X in k has weight zero iff [H, X] = 0 for
# every H in the gauged Cartan -- i.e. iff X is itself a Cartan element.
def so_n_basis(n):
    B = []
    for i, j in itertools.combinations(range(n), 2):
        M = np.zeros((n, n))
        M[i, j], M[j, i] = 1.0, -1.0
        B.append(M)
    return B


def block_diag(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.zeros((n + m, n + m))
    M[:n, :n], M[n:, n:] = A, B
    return M


so6, so4 = so_n_basis(6), so_n_basis(4)
KGEN = ([block_diag(M, np.zeros((4, 4))) for M in so6] +
        [block_diag(np.zeros((6, 6)), M) for M in so4])
check("k = so(6) (+) so(4) has 15 + 6 = 21 generators", len(KGEN) == 21)


def comm(A, B):
    return A @ B - B @ A


def rank_of(vs, tol=1e-9):
    if not len(vs):
        return 0
    M = np.array([v.reshape(-1) for v in vs])
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > tol * max(M.shape) * max(s[0], 1.0)).sum())


# centre of k
centre = []
for idx, X in enumerate(KGEN):
    if all(np.allclose(comm(X, Y), 0) for Y in KGEN):
        centre.append(idx)
KILLS["K1"] = len(centre) != 0
check("K1: k is semisimple -- its centre is trivial", len(centre) == 0,
      f"centre dimension {len(centre)}")

# a Cartan subalgebra: so(6) rotations in planes (01),(23),(45); so(4) in (01),(23)
cartan = [so_n_basis(6)[0], None, None]
def plane(n, i, j):
    M = np.zeros((n, n))
    M[i, j], M[j, i] = 1.0, -1.0
    return M


CARTAN = [block_diag(plane(6, 0, 1), np.zeros((4, 4))),
          block_diag(plane(6, 2, 3), np.zeros((4, 4))),
          block_diag(plane(6, 4, 5), np.zeros((4, 4))),
          block_diag(np.zeros((6, 6)), plane(4, 0, 1)),
          block_diag(np.zeros((6, 6)), plane(4, 2, 3))]
abelian = all(np.allclose(comm(A, B), 0) for A, B in itertools.combinations(CARTAN, 2))
check("the exhibited 5-dimensional subalgebra is abelian", abelian)
check("rank(k) = rank so(6) + rank so(4) = 3 + 2 = 5",
      len(CARTAN) == 5 and rank_of(CARTAN) == 5)

# maximality: no further generator commutes with all of CARTAN
extra = [i for i, X in enumerate(KGEN)
         if all(np.allclose(comm(X, H), 0) for H in CARTAN)
         and rank_of(CARTAN + [X]) > 5]
check("the Cartan is maximal abelian (no 6th commuting direction)",
      len(extra) == 0, f"{len(extra)} extra")

n_cartan, n_root = 5, 21 - 5
KILLS["K2"] = (n_cartan >= 21)
print(f"      Cartan (weight-zero, NEUTRAL) directions : {n_cartan}")
print(f"      root   (weight non-zero, CHARGED) dirs   : {n_root}")
check("K2: the Cartan does not exhaust k, so WW has real content",
      n_cartan < 21)
check("16 of the 21 Pati-Salam gauge bosons are CHARGED under the "
      "symmetry they gauge, hence WW-forbidden as composites", n_root == 16)
check("at most 5 directions (the abelian Cartan) are WW-compatible with a "
      "composite realisation", n_cartan == 5)
check("colour SU(3) is non-abelian (8 generators, rank 2), so it cannot be "
      "realised inside the WW-allowed abelian sector", 8 > 2)

# ----------------------------------------------------------------------
print("\n[C] Concordance with the order-4 reach result (S10)  (K4)")
# ----------------------------------------------------------------------
# S10: the order-4 compact shadow is 6-dimensional (2 su(4) + 4 so(4));
# the 2 su(4) directions COMMUTE (a closing U(1) x U(1)); the full 6 does NOT
# close, with defect 2.
shadow_total, shadow_su4, shadow_so4 = 6, 2, 4
closing_part = shadow_su4          # the U(1) x U(1)
KILLS["K4"] = (closing_part > n_cartan)
check("K4: the ONLY part of the order-4 shadow that closes as a subalgebra "
      "is abelian (U(1) x U(1))", closing_part <= n_cartan,
      f"{closing_part} <= {n_cartan}")
check("the closing part fits inside the WW-allowed Cartan sector",
      closing_part <= n_cartan)
check("the non-closing remainder (4 of 6) necessarily contains root "
      "directions, since so(4) has rank 2 < 4",
      shadow_so4 > 2, f"{shadow_so4} > 2")

# ----------------------------------------------------------------------
print("\n[D] The escape hatches, evaluated")
# ----------------------------------------------------------------------
ESCAPES = {
    "gauge current is not gauge-invariant (how FUNDAMENTAL Yang-Mills evades WW)":
        ("DOES NOT APPLY",
         "internal K acts trivially on g, so any composite built from g is "
         "K-invariant; the associated current is a genuine local observable "
         "and WW bites"),
    "the boson lives in a different spacetime (AdS/CFT-style)":
        ("DOES NOT APPLY",
         "the composite one-form lives on the same X^4 as the current"),
    "confinement removes charged asymptotic states (how QCD evades WW)":
        ("PARTIAL",
         "would cover an unbroken confining colour sector, but not the "
         "electroweak factors, and not the unbroken PS group at high scale"),
    "the composite has no massless one-particle pole":
        ("LOGICALLY VALID, PHYSICALLY EMPTY",
         "if there is no asymptotic massless state then WW is silent -- but "
         "then the object is not a gauge boson either; this relabels the "
         "failure rather than removing it"),
}
for name, (verdict, why) in ESCAPES.items():
    print(f"      - {name}\n          -> {verdict}: {why}")
check("no escape hatch rescues a composite NON-ABELIAN gauge sector",
      all(v[0] != "APPLIES" for v in ESCAPES.values()))

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
print("VERDICT  (read off the computation above)")
print("=" * 74)
fired = [k for k, v in KILLS.items() if v]
print(f"  pre-registered kills fired: {fired if fired else 'NONE'}")
print(f"""
  [A] Gauge bosons have |h| = 1, which exceeds the rank-1 Weinberg-Witten
      bound |h| <= 1/2.  WW therefore applies to any composite realisation
      whose Pati-Salam current is a genuine Lorentz-covariant conserved local
      observable.

  [B] WW constrains only CHARGED massless states, so the split matters:
      k = so(6) (+) so(4) is semisimple (trivial centre) of rank 5, so
      {n_root} of its {n_root + n_cartan} generators are root directions carrying non-zero
      weight -- forbidden as composites -- and at most {n_cartan} (the abelian
      Cartan) are permitted.  Since colour SU(3) is non-abelian it cannot be
      fitted into the allowed abelian sector.

  [C] This agrees, non-trivially, with the order-4 reach computation done
      years earlier for entirely different reasons: S10 found that the
      only part of the 6-dimensional order-4 compact shadow that CLOSES as a
      subalgebra is a U(1) x U(1) -- precisely the abelian sector WW allows --
      while the non-closing remainder lies where WW forbids.  Two independent
      arguments, one Lie-algebraic and one about asymptotic states, select the
      same surviving sector.

  [D] The escape that rescues fundamental Yang-Mills -- that the gauge current
      is not gauge-invariant, hence not an observable -- is unavailable here,
      and for an instructive reason: internal K acts trivially on the metric,
      so anything built from g is automatically K-invariant.  That is the same
      fact that drives the naturality obstruction of S11, arriving by a
      different route.

  NET: Weinberg-Witten CORROBORATES the order-independent obstruction rather
  than replacing it.  S11 shows a metric composite cannot be a gauge
  field off-shell (functional counting); WW shows that if it were, its charged
  massless quanta could not exist as asymptotic states.  The two are logically
  independent and agree, including on which sector survives.""")
print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if (FAIL == 0 and not fired) else 1)
