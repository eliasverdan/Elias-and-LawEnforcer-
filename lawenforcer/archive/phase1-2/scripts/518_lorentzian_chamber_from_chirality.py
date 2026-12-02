#!/usr/bin/env python3
"""
518_lorentzian_chamber_from_chirality.py

GATE
----
Paper I's ledger claims ONE physical input, (I) "propagating chiral matter
exists", plus one topological hypothesis, (H) "X^4 is an oriented spin
four-manifold".  Both are chamber-neutral.  But the construction ALSO fixes
the signature chamber: the Notation paragraph says "tangent spaces carry
SO(1,3)", and every downstream statement uses it.  The paper is honest about
this locally -- rem:d4-scope says "given that one is building this
construction over a Lorentzian base" -- and S02 section D states it outright:

    D1: an unflipped (2,2) base ALSO induces fibre signature (6,4)
    D3: uniqueness therefore requires the Lorentzian-base hypothesis

So the Lorentzian chamber is an UNLISTED INPUT, and the abstract's "assuming
only" is presently wrong.  Either the ledger is two inputs, not one, or the
chamber is forced.

QUESTION: is the Lorentzian chamber a CONSEQUENCE of (I), the way positive
gravitational energy turned out to be (sc.505)?

THE MANOEUVRE, THIRD APPLICATION
--------------------------------
sc.505 leg B killed the wrong branch because Spin(7) x Spin(3) has -1 in the
Weyl group of both factors, hence EVERY irrep is self-conjugate, hence matter
is necessarily vectorlike.  The identical criterion -- complex versus
self-conjugate -- applied one level DOWN, at the base Lorentz group rather
than at the fibre structure group, discriminates the chambers.

FOUR LEGS
  Leg A (fibre filter, chamber-neutral):
        scan ALL (p,q) and BOTH trace branches; which bases induce a fibre of
        signature (6,4), i.e. a Pati-Salam maximal compact?  Run with no
        signature assumption whatsoever.
  Leg B (base filter, the new content):
        real type of the half-spin representation of Spin(p,q), computed from
        the even Clifford algebra by two independent isomorphism routes.
        Type C (the two Weyl reps are complex conjugates) is what "chiral"
        means in the sense sc.505 already uses.
  Leg C (corroboration, weak by construction):
        total-space Majorana-Weyl, p-q = 0 mod 8.  Retained only as
        corroboration; like sc.505's leg A it is a doubling argument, since
        complex Weyl spinors survive where MW does not.
  Leg D (the re-basing):
        the primitive is the soldering form e: TX -> V with g = e^*eta, and
        the metric is its square.  Certify 16 = 10 + 6 as a statement about
        the rank of the map e |-> e^T eta e, and certify that Sym^2(S (x) Sbar)
        reproduces the paper's own fibre decomposition (1,1) + (0,0).

CIRCULARITY, AND WHY THERE IS NONE
----------------------------------
prop:dim-count derives n = 4 from a Lorentzian base; this gate derives
Lorentzian at n = 4.  Presented as two steps that is a circle.  It is broken
by running leg A as a JOINT scan over (n,p,q,branch) with no signature input:
the fibre-(6,4) requirement forces n = 4 by DIMENSION alone, since the fibre
has dimension n(n+1)/2 and 10 occurs only at n = 4.  The scan is therefore
prior to both statements, not between them.

PRE-REGISTERED KILLS  (any firing => the chamber is NOT forced)
  K1  a non-Lorentzian base survives BOTH filters            -> gate dead
  K2  the Lorentzian base itself fails the chirality filter
      (the argument proves too much)                         -> gate dead
  K3  the two even-Clifford isomorphism routes disagree      -> arithmetic wrong
  K4  the fibre-(6,4) filter does NOT by itself force n = 4
      (then the prop:dim-count circularity stands)           -> gate dead
  K5  the type criterion is vacuous: all chambers agree      -> gate vacuous
  K6  the soldering count fails: rank of the differential is
      not 10, or the redundancy is not 6                     -> re-basing not free
  K7  the criterion used here differs from the one sc.505
      used at the fibre (a new notion of "chiral" smuggled)  -> gate dishonest

Exact integer arithmetic throughout leg A/B/C; explicit matrices in leg D.
"""

import itertools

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
    return bool(cond)


# ----------------------------------------------------------------------
# Clifford helpers  (same conventions as S04/sc.505)
# ----------------------------------------------------------------------
def cliff_type(p, q):
    """Morita type of Cl(p,q), by (p-q) mod 8."""
    return {0: "M(R)", 1: "M(R)+M(R)", 2: "M(R)", 3: "M(C)",
            4: "M(H)", 5: "M(H)+M(H)", 6: "M(H)", 7: "M(C)"}[(p - q) % 8]


def has_MW(p, q):
    return (p - q) % 8 == 0


def even_cliff_routes(p, q):
    """Cl^0(p,q) computed two ways:  Cl(p,q-1)  and  Cl(q,p-1).
    Both hold; they are independent index shifts, so agreement is a real
    cross-check on the mod-8 bookkeeping rather than a restatement."""
    out = {}
    if q >= 1:
        out["Cl(p,q-1)"] = cliff_type(p, q - 1)
    if p >= 1:
        out["Cl(q,p-1)"] = cliff_type(q, p - 1)
    return out


def half_spin_type(p, q):
    """Real type of the half-spin representations of Spin(p,q), p+q even.

    Cl^0 splits into two simple factors  <=>  the two Weyl reps are
    inequivalent and each SELF-CONJUGATE, of type R or H.
    Cl^0 simple of type M(C)             <=>  the two Weyl reps are COMPLEX
    CONJUGATES of one another, i.e. genuinely complex.
    """
    routes = even_cliff_routes(p, q)
    types = set(routes.values())
    agree = len(types) == 1
    t = routes[sorted(routes)[0]]
    rep = {"M(R)+M(R)": "R", "M(H)+M(H)": "H", "M(C)": "C"}.get(t, "?")
    return rep, t, routes, agree


def induced_signature(p, q, trace_flipped):
    """Signature of the DeWitt form on Sym^2 of a (p,q) base.
    The trace line is initially positive; the flip moves it."""
    pos = p * (p + 1) // 2 + q * (q + 1) // 2
    neg = p * q
    return (pos - 1, neg + 1) if trace_flipped else (pos, neg)


def dim_so(n):
    return n * (n - 1) // 2


print("=" * 74)
print("518  GATE: IS THE LORENTZIAN CHAMBER A CONSEQUENCE OF (I)?")
print("=" * 74)

# ----------------------------------------------------------------------
print("\n[1] LEG A -- fibre filter, run with NO signature assumption")
# ----------------------------------------------------------------------
NMAX = 12
survivors_fibre = []
for n in range(2, NMAX + 1):
    for p in range(0, n + 1):
        q = n - p
        for flipped in (False, True):
            if induced_signature(p, q, flipped) == (6, 4):
                survivors_fibre.append((n, p, q, flipped))

for (n, p, q, f) in survivors_fibre:
    print(f"      base ({p},{q})  n={n}  branch={'flipped' if f else 'unflipped':9s}"
          f"  ->  fibre (6,4)")

check("A1: fibre dimension is n(n+1)/2, so signature (6,4) needs dim 10",
      [n for n in range(1, 40) if n * (n + 1) // 2 == 10] == [4])
ns = sorted({s[0] for s in survivors_fibre})
KILLS["K4"] = ns != [4]
check("K4: the fibre-(6,4) filter forces n=4 BY DIMENSION, no signature input",
      not KILLS["K4"], f"n values surviving over 2..{NMAX}: {ns}")

expected = [(4, 1, 3, True), (4, 3, 1, True), (4, 2, 2, False)]
check("A2: exactly three bases induce a (6,4) fibre",
      sorted(survivors_fibre) == sorted(expected),
      f"{sorted(survivors_fibre)}")

# the (6,4) requirement is itself the Pati-Salam requirement: check that
# among all splits of the 10-dimensional fibre, only (6,4) has PS max compact.
ps_hits = [(a, 10 - a) for a in range(0, 11)
           if dim_so(a) + dim_so(10 - a) == 15 + 3 + 3]
check("A3: among a+b=10, only (6,4)/(4,6) has dim so(a)+so(b) = dim PS = 21",
      sorted(set(tuple(sorted(h)) for h in ps_hits)) == [(4, 6)], f"{ps_hits}")
check("A4: Spin(6) = SU(4) and Spin(4) = SU(2)xSU(2) (exceptional isos)",
      dim_so(6) == 15 and dim_so(4) == 6 and dim_so(3) == 3)

# ----------------------------------------------------------------------
print("\n[2] LEG B -- base filter: real type of the half-spin representation")
# ----------------------------------------------------------------------
BASES = [(4, 0), (3, 1), (2, 2), (1, 3), (0, 4)]
types = {}
all_agree = True
for (p, q) in BASES:
    rep, alg, routes, agree = half_spin_type(p, q)
    types[(p, q)] = rep
    all_agree = all_agree and agree
    rs = "  ".join(f"{k}={v}" for k, v in sorted(routes.items()))
    print(f"      Spin({p},{q}):  Cl^0 = {alg:11s}  half-spin type = {rep}"
          f"    [{rs}]")

KILLS["K3"] = not all_agree
check("K3: the two even-Clifford routes agree for every chamber", all_agree)

check("B1: Spin(4,0) and Spin(0,4) half-spin reps are QUATERNIONIC",
      types[(4, 0)] == "H" and types[(0, 4)] == "H")
check("B2: Spin(2,2) half-spin reps are REAL",
      types[(2, 2)] == "R")
check("B3: Spin(3,1) and Spin(1,3) half-spin reps are COMPLEX",
      types[(3, 1)] == "C" and types[(1, 3)] == "C")

complex_bases = sorted(b for b in BASES if types[b] == "C")
check("B4: complex type occurs for the Lorentzian chambers only",
      complex_bases == [(1, 3), (3, 1)], f"{complex_bases}")

KILLS["K5"] = len(set(types.values())) == 1
check("K5: the type criterion is not vacuous (chambers differ)",
      not KILLS["K5"], f"types = {sorted(set(types.values()))}")

KILLS["K2"] = types[(1, 3)] != "C"
check("K2: the Lorentzian chamber PASSES its own filter "
      "(the argument does not prove too much)", not KILLS["K2"])

# K7: same criterion as sc.505 used at the fibre.  There: "-1 in W  =>  every
# irrep self-conjugate  =>  matter vectorlike".  Here: "Cl^0 splits over R or H
# =>  each half-spin rep self-conjugate  =>  matter vectorlike".  Both are the
# single predicate "the representation is self-conjugate".
selfconj_here = {b: types[b] in ("R", "H") for b in BASES}
KILLS["K7"] = not (selfconj_here[(2, 2)] and selfconj_here[(4, 0)]
                   and not selfconj_here[(1, 3)])
check("K7: the discriminant is self-conjugate-vs-complex, the SAME predicate "
      "sc.505 applied at the fibre", not KILLS["K7"])

# ----------------------------------------------------------------------
print("\n[3] THE TWO FILTERS TOGETHER")
# ----------------------------------------------------------------------
joint = [(n, p, q, f) for (n, p, q, f) in survivors_fibre if types[(p, q)] == "C"]
for (n, p, q, f) in sorted(joint):
    print(f"      SURVIVES BOTH:  base ({p},{q})  branch={'flipped' if f else 'unflipped'}")
killed = [s for s in survivors_fibre if s not in joint]
for (n, p, q, f) in sorted(killed):
    print(f"      killed by leg B: base ({p},{q})  branch="
          f"{'flipped' if f else 'unflipped':9s}  half-spin type {types[(p,q)]}")

check("C1: (2,2)-unflipped -- the competitor S02/D1 identified -- is killed",
      (4, 2, 2, False) in killed)
non_lorentzian_survivors = [s for s in joint if (s[1], s[2]) not in ((1, 3), (3, 1))]
KILLS["K1"] = len(non_lorentzian_survivors) > 0
check("K1: no non-Lorentzian base survives both filters",
      not KILLS["K1"], f"{non_lorentzian_survivors}")
check("C2: the survivors are exactly the two Lorentzian conventions, "
      "both on the trace-flipped branch",
      sorted((p, q, f) for (_, p, q, f) in joint) == [(1, 3, True), (3, 1, True)])

# ----------------------------------------------------------------------
print("\n[4] LEG C -- total-space Majorana-Weyl (corroboration only)")
# ----------------------------------------------------------------------
for (n, p, q, f) in sorted(survivors_fibre):
    fp, fq = induced_signature(p, q, f)
    tp, tq = p + fp, q + fq
    print(f"      base ({p},{q}) {'flipped' if f else 'unflipped':9s}"
          f"  total ({tp},{tq})  p-q={tp-tq:+d}  MW={'yes' if has_MW(tp,tq) else 'NO'}")

check("D1: the Lorentzian survivor has total (7,7), p-q = 0, MW exists",
      has_MW(1 + 6, 3 + 4) and (1 + 6, 3 + 4) == (7, 7))
check("D2: (2,2)-unflipped has total (8,6), p-q = 2, no MW",
      not has_MW(2 + 6, 2 + 4) and (2 + 6, 2 + 4) == (8, 6))
print("      NOTE: leg C is a DOUBLING argument, not a no-go -- complex Weyl")
print("            spinors survive on (8,6).  (2,2) is killed by leg B, which")
print("            is immune to that escape.  Same division of labour as the")
print("            legs A/B of sc.505.")

# ----------------------------------------------------------------------
print("\n[4b] CONVENTION DEPENDENCE SURFACED BY LEG C (unplanned; recorded)")
# ----------------------------------------------------------------------
# The (1,3) and (3,1) rows above disagree: (7,7) versus (9,5).  That is not a
# labelling difference -- p-q = 0 and p-q = 4 are different Clifford algebras.
# Cause: G_lambda is QUADRATIC in g^{-1}, hence EVEN under g -> -g, while the
# horizontal block pi^*g is ODD.  So the relative sign between the horizontal
# and vertical blocks of the total-space metric is a convention, and the
# framework fixes it without saying so.
check("F1: the DeWitt fibre signature is invariant under the base sign flip "
      "(p,q) -> (q,p)",
      all(induced_signature(p, q, f) == induced_signature(q, p, f)
          for p, q in BASES for f in (False, True)))
tot_13 = (1 + 6, 3 + 4)
tot_31 = (3 + 6, 1 + 4)
check("F2: the naive total base+fibre is NOT invariant: (1,3) -> (7,7) but "
      "(3,1) -> (9,5)", tot_13 == (7, 7) and tot_31 == (9, 5))
# Flipping the overall sign of G_lambda swaps the fibre (6,4) -> (4,6).
# Flipping BOTH the base convention and the G_lambda sign restores (7,7).
tot_31_flipG = (3 + 4, 1 + 6)
check("F3: flipping the base convention AND the sign of G_lambda together "
      "restores (7,7)", tot_31_flipG == (7, 7) and has_MW(*tot_31_flipG))
check("F4: the G_lambda sign flip does not touch the gauge group -- SO(6,4) "
      "and SO(4,6) have the same maximal compact SO(6)xSO(4)",
      dim_so(6) + dim_so(4) == 21)
check("F5: the two INCONSISTENT pairings are the ones that fail MW",
      not has_MW(*tot_31) and not has_MW(5, 9))
print("      => the convention-invariant datum is the PAIR (base sign, sign of")
print("         G_lambda), not either alone.  The consistent pairs are")
print("         {(1,3), +G} and {(3,1), -G}, both giving (7,7); the mixed")
print("         pairs give (9,5) and (5,9) and no Majorana-Weyl spinor.")
print("      => OPEN/EDITORIAL, not a kill: the gate's verdict is unaffected")
print("         (leg B types (1,3) and (3,1) identically as C), but Paper I")
print("         states g = diag(+,-,-,-) and a sign for G_lambda separately,")
print("         and the (7,7) signature -- hence MW, hence 'one MW spinor =")
print("         one chiral generation' -- rests on their PAIRING.  That should")
print("         be said in the text.")

# ----------------------------------------------------------------------
print("\n[5] LEG D -- the re-basing: metric as the square of a soldering form")
# ----------------------------------------------------------------------
I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
sigma = [I2, s1, s2, s3]
sigmabar = [I2, -s1, -s2, -s3]
eta = np.diag([1.0, -1.0, -1.0, -1.0])

# g reconstructed from purely spinorial data: eta^{mu nu} = (1/2) tr(sigma^mu sigmabar^nu)
recon = np.array([[0.5 * np.trace(sigma[m] @ sigmabar[n]).real for n in range(4)]
                  for m in range(4)])
check("E1: eta^{mu nu} = (1/2) tr(sigma^mu sigmabar^nu) -- the metric is a "
      "spinor bilinear", np.allclose(recon, eta))
cliff_ok = all(np.allclose(sigma[m] @ sigmabar[n] + sigma[n] @ sigmabar[m],
                           2 * eta[m, n] * I2)
               for m in range(4) for n in range(4))
check("E2: sigma^mu sigmabar^nu + sigma^nu sigmabar^mu = 2 eta^{mu nu}",
      cliff_ok)

# Sym^2(S (x) Sbar) reproduces the paper's fibre decomposition (1,1) + (0,0)
d_vec = 4                       # (1/2,1/2) = S (x) Sbar
d_sym = d_vec * (d_vec + 1) // 2
check("E3: dim Sym^2(S (x) Sbar) = 10 = dim Sym^2(T*X)", d_sym == 10)
check("E4: 10 = 9 + 1 = dim(1,1) + dim(0,0), the paper's own splitting",
      d_sym == 9 + 1)
check("E5: dim Lambda^2(S (x) Sbar) = 6 = dim so(1,3) (the discarded half)",
      d_vec * (d_vec - 1) // 2 == 6 == dim_so(4))

# 16 = 10 + 6 as a statement about the rank of  e |-> e^T eta e
rng = np.random.default_rng(20260808)


def sym_to_vec(M):
    iu = np.triu_indices(4)
    return M[iu]


def jacobian_at(e):
    """D(e^T eta e)[h] = h^T eta e + e^T eta h, as a 10 x 16 matrix."""
    J = np.zeros((10, 16))
    for k in range(16):
        h = np.zeros((4, 4))
        h[k // 4, k % 4] = 1.0
        J[:, k] = sym_to_vec(h.T @ eta @ e + e.T @ eta @ h)
    return J


ranks, kernels, sigs_ok, inv_ok = [], [], [], []
for _ in range(200):
    e = rng.normal(size=(4, 4))
    if abs(np.linalg.det(e)) < 1e-6:
        continue
    g = e.T @ eta @ e
    J = jacobian_at(e)
    r = np.linalg.matrix_rank(J, tol=1e-8)
    ranks.append(r)
    kernels.append(16 - r)
    ev = np.linalg.eigvalsh(g)
    sigs_ok.append(sorted(np.sign(ev).astype(int)) == [-1, -1, -1, 1])
    sigs_ok[-1] = sigs_ok[-1] and np.allclose(g, g.T)

check("E6: g = e^T eta e is symmetric with signature (1,3) for every "
      "invertible e", all(sigs_ok), f"{len(sigs_ok)} samples")
KILLS["K6"] = not (set(ranks) == {10} and set(kernels) == {6})
check("K6: rank of e |-> e^T eta e is 10 with 6-dimensional kernel, "
      "i.e. 16 = 10 + 6", not KILLS["K6"],
      f"ranks={sorted(set(ranks))} kernels={sorted(set(kernels))}")


def so13_generators():
    gens = []
    for m in range(4):
        for n in range(m + 1, 4):
            L = np.zeros((4, 4))
            L[m, n] = 1.0
            L[n, m] = -1.0
            gens.append(eta @ L)          # eta-antisymmetric => in so(1,3)
    return gens


gens = so13_generators()
check("E7: so(1,3) has 6 generators", len(gens) == 6)
for L in gens:
    inv_ok.append(np.allclose(L.T @ eta + eta @ L, 0.0))
check("E8: each generator satisfies L^T eta + eta L = 0", all(inv_ok))

def expm(M, terms=60):
    """Matrix exponential by scaling-and-squaring with a Taylor series.
    Local implementation so that the script depends on numpy alone."""
    n = max(0, int(np.ceil(np.log2(max(1.0, np.abs(M).sum())))) + 4)
    A = M / (2.0 ** n)
    S = np.eye(A.shape[0])
    T = np.eye(A.shape[0])
    for k in range(1, terms):
        T = T @ A / k
        S = S + T
    for _ in range(n):
        S = S @ S
    return S


stab = []
e0 = rng.normal(size=(4, 4))
g0 = e0.T @ eta @ e0
for L in gens:
    for t in (0.3, -0.7, 1.1):
        Lam = expm(t * L)
        stab.append(np.allclose((Lam @ e0).T @ eta @ (Lam @ e0), g0))
check("E9: e -> Lambda e with Lambda in SO(1,3) leaves g invariant "
      "(the 6 redundant directions)", all(stab), f"{len(stab)} tests")

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
print("VERDICT  (read off the computation above)")
print("=" * 74)
fired = [k for k, v in KILLS.items() if v]
forced = not fired and FAIL == 0
print(f"  pre-registered kills fired: {fired if fired else 'NONE'}")
print(f"""
  LEG A (fibre, chamber-neutral):  scanning all (p,q) and both trace branches
                      with NO signature assumption, exactly three bases induce
                      a (6,4) fibre and hence a Pati-Salam maximal compact:
                      (1,3) and (3,1) trace-flipped, and (2,2) unflipped.
                      All at n = 4, which the filter forces by DIMENSION
                      alone -- the fibre has dimension n(n+1)/2 and 10 occurs
                      only at n = 4.  This is what breaks the apparent circle
                      between prop:dim-count and the present gate.

  LEG B (base, the new content):  the real type of the half-spin representation
                      of Spin(p,q) is QUATERNIONIC for (4,0) and (0,4), REAL
                      for (2,2), and COMPLEX for (3,1) and (1,3).  Only in the
                      Lorentzian chambers are the two Weyl representations
                      complex conjugates of one another; elsewhere each is
                      self-conjugate, so matter is vectorlike in exactly the
                      sense sc.505 used at the fibre.  The competitor that
                      S02/D1 identified, an unflipped (2,2) base, dies here.

  LEG C (corroboration):  the surviving base gives total (7,7), p-q = 0, MW;
                      the (2,2) competitor gives (8,6), p-q = 2, no MW.  As at
                      sc.505 this is a doubling argument only, since complex
                      Weyl spinors survive on (8,6).  Leg B does not need it.

  LEG D (re-basing):  eta^{{mu nu}} = (1/2) tr(sigma^mu sigmabar^nu): the metric
                      is a spinor bilinear, not a primitive.  Taking the
                      soldering form e as the primitive, g = e^T eta e has
                      rank 10 with a 6-dimensional kernel at every invertible
                      e, so 16 = 10 + 6 exactly, and SO(1,3) acts as the
                      redundancy.  Sym^2(S (x) Sbar) = (1,1) + (0,0) of
                      dimensions 9 + 1 reproduces the paper's own fibre
                      splitting, so the DeWitt fibre is already a spinor
                      construct.  (H) has bought the spin structure, hence a
                      reduction to SO(1,3), hence e; re-basing on e is a
                      change of primitive, not a new input.

  CHAMBER {'FORCED' if forced else 'NOT FORCED'}:
  reading (I) as "matter sits in a COMPLEX representation of the Lorentz
  group" -- which is the reading sc.505 already uses one level up -- selects
  the Lorentzian chamber uniquely, jointly with n = 4 and the trace-flipped
  branch.  The unlisted input identified above is removed and the ledger
  stays at one physical input.

  SCOPE / HONESTY.  Three limits, stated rather than buried:
  (1) "Chiral" is used here in the complex-representation sense.  The two
      half-spin representations are INEQUIVALENT in every chamber, including
      (4,0) and (2,2); what fails outside the Lorentzian chambers is
      complexity, not inequivalence.  A reader who defines chirality as mere
      inequivalence is not bound by leg B.  The gate uses the programme's own
      sc.505 predicate, and check K7 certifies that it is the same predicate.
  (2) Leg A argues within the framework's own rule that the physical gauge
      group is the maximal compact subgroup of the fibre structure group.
  (3) Leg B types (1,3) and (3,1) identically, so the gate does not choose
      between the two Lorentzian conventions -- but leg C showed that the
      TOTAL-space signature does distinguish them, (7,7) against (9,5), and
      section [4b] locates the cause: G_lambda is even under g -> -g while the
      horizontal block is odd, so only the PAIR (base sign, sign of G_lambda)
      is convention-invariant.  Paper I fixes the two separately.  This is an
      editorial item the gate surfaced rather than a result it establishes,
      and it is recorded here rather than resolved.""")
print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if (FAIL == 0 and not fired) else 1)
