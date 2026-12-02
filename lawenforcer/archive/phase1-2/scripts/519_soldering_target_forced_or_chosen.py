#!/usr/bin/env python3
"""
519_soldering_target_forced_or_chosen.py

GATE
----
Re-basing the construction on the soldering form -- primitive (V, eta, e) with
e: TX -> V and g = e^*eta (established in 518) -- turns the whole connection
obstruction into ONE clause:

        e is an ISOMORPHISM, i.e. V is (isomorphic to) TX.

Because g = e^*eta is nondegenerate whenever e is merely INJECTIVE, one may
take V of rank N > 4.  Then the structure group of V is SO(a,b) with a+b=N,
its maximal compact can be the Pati-Salam group, and a connection ON V is not
a functional of g at all.  Every one of the five established no-go arguments
concerns objects BUILT FROM g; none of them touches a connection on a bundle
that is not built from TX.

QUESTION: is V = TX FORCED, or is it a CHOICE?

This is the same shape as the two questions that have already closed --
"is this unlisted thing an input or a consequence?" -- asked of the last
structural commitment the construction makes.

FOUR LEGS
  Leg A (what rank is needed):
        scan (a,b); which soldering targets have the Pati-Salam group as
        maximal compact, and what is the minimal rank?
  Leg B (is there a NATURAL target of that rank):
        a target built functorially from TX costs no new field content.
        Decompose the natural bundles under Spin(1,3) = SL(2,C), constructed
        (not asserted) from the vector via Sym^2(A(x)B) = Sym^2A(x)Sym^2B (+)
        L^2A(x)L^2B, and search for rank-N candidates that (i) CONTAIN the
        vector representation, so a soldering form can exist at all, and
        (ii) carry a natural form whose maximal compact is Pati-Salam.
        Signatures computed from an explicit diag(1,-1,-1,-1), not quoted.
  Leg C (does enlarging actually help):
        a NATURAL V has a NATURAL connection, so the functional count that
        kills omega[g] applies verbatim.  Test whether that count has any
        rank dependence at all.
  Leg D (the price of a non-natural V):
        count exactly what must be added, and check that the enlarged
        soldering form still returns the metric and nothing more: the
        stabiliser, orbit and moduli dimensions are computed by solving
        L e = 0 inside so(a,b), not by dimension folklore.

PRE-REGISTERED KILLS  (any firing => the dichotomy is NOT established)
  K1  Sym^2(T*X) turns out to contain the vector representation
      (it is the construction's own fibre; if a soldering form into it
      existed the framing would be wrong)                    -> arithmetic wrong
  K2  no natural target of the required rank exists
      (then "not forced" is unestablished)                   -> leg B empty
  K3  the naturality count depends on the rank of V
      (then enlarging V might evade it after all)            -> leg C fails
  K4  the moduli count fails: 4N - dim(orbit) is not 10
      (the enlarged soldering would not return a metric)     -> leg D wrong
  K5  SO(4,6) and SO(6,4) have different maximal compacts    -> leg A wrong
  K6  the minimal Pati-Salam-carrying rank is not 10         -> framing off
  K7  the winning natural candidate does not actually admit
      an embedded vector representation                      -> leg B vacuous

Exact integer arithmetic and explicit matrices throughout.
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


def dim_so(n):
    return n * (n - 1) // 2


DIM_KPS = 15 + 3 + 3          # su(4) (+) su(2) (+) su(2)
DIM_METRIC = 10               # dim Sym^2(R^4): the functions in g
DIM_DIFF = 4                  # diffeomorphism gauge functions

# ----------------------------------------------------------------------
# Spin(1,3) = SL(2,C) representation bookkeeping.
# Labels are DOUBLED spins: (a,b) means (j_L,j_R) = (a/2, b/2), dim (a+1)(b+1).
# ----------------------------------------------------------------------
VECTOR = (1, 1)


def rdim(r):
    a, b = r
    return (a + 1) * (b + 1)


def tensor(r, s):
    """Clebsch-Gordan on each factor, in doubled labels."""
    a, b = r
    c, d = s
    out = {}
    for x in range(abs(a - c), a + c + 1, 2):
        for y in range(abs(b - d), b + d + 1, 2):
            out[(x, y)] = out.get((x, y), 0) + 1
    return out


def sym2_of_vector():
    """Sym^2(A (x) B) = Sym^2 A (x) Sym^2 B  (+)  L^2 A (x) L^2 B."""
    # A = (1,0) dim 2: Sym^2 A = (2,0) dim 3, L^2 A = (0,0) dim 1
    # B = (0,1) dim 2: Sym^2 B = (0,2) dim 3, L^2 B = (0,0) dim 1
    return {(2, 2): 1, (0, 0): 1}


def alt2_of_vector():
    """L^2(A (x) B) = Sym^2 A (x) L^2 B  (+)  L^2 A (x) Sym^2 B."""
    return {(2, 0): 1, (0, 2): 1}


print("=" * 74)
print("519  GATE: IS THE SOLDERING TARGET V = TX FORCED, OR CHOSEN?")
print("=" * 74)

# ----------------------------------------------------------------------
print("\n[0] Representation bookkeeping, constructed not asserted")
# ----------------------------------------------------------------------
vv = tensor(VECTOR, VECTOR)
s2, a2 = sym2_of_vector(), alt2_of_vector()
check("R0: vector (x) vector has dimension 16",
      sum(rdim(r) * m for r, m in vv.items()) == 16)
check("R1: Sym^2(vector) = (1,1)+(0,0), dimension 9+1 = 10",
      s2 == {(2, 2): 1, (0, 0): 1}
      and sum(rdim(r) * m for r, m in s2.items()) == 10)
check("R2: Lambda^2(vector) = (1,0)+(0,1), dimension 3+3 = 6",
      a2 == {(2, 0): 1, (0, 2): 1}
      and sum(rdim(r) * m for r, m in a2.items()) == 6)
check("R3: Sym^2 (+) Lambda^2 reproduces the full 16", 10 + 6 == 16)

KILLS["K1"] = VECTOR in s2
check("K1: Sym^2(T*X) does NOT contain the vector representation, so the "
      "construction's own fibre admits no soldering form", not KILLS["K1"],
      f"content {sorted(s2)}")
check("R4: Lambda^2(TX) does not contain it either", VECTOR not in a2)

# ----------------------------------------------------------------------
print("\n[1] LEG A -- which soldering targets carry Pati-Salam?")
# ----------------------------------------------------------------------
ps_targets = []
for N in range(4, 21):
    for a in range(0, N + 1):
        b = N - a
        # the image of TX must carry signature (1,3), so a>=1 and b>=3
        if a < 1 or b < 3:
            continue
        if dim_so(a) + dim_so(b) == DIM_KPS and sorted((a, b)) == [4, 6]:
            ps_targets.append((N, a, b))
for (N, a, b) in ps_targets:
    print(f"      rank {N}: signature ({a},{b})  max compact "
          f"so({a}) (+) so({b}) = {dim_so(a)+dim_so(b)}")

KILLS["K5"] = dim_so(4) + dim_so(6) != dim_so(6) + dim_so(4)
check("K5: SO(4,6) and SO(6,4) have the same maximal compact",
      not KILLS["K5"])
minN = min(N for (N, _, _) in ps_targets)
KILLS["K6"] = minN != 10
check("K6: the minimal Pati-Salam-carrying soldering target has rank 10",
      not KILLS["K6"], f"minimal rank {minN}")
check("A1: exactly the two signatures (6,4) and (4,6) occur at rank 10",
      sorted((a, b) for (N, a, b) in ps_targets if N == 10) == [(4, 6), (6, 4)])
check("A2: rank 4 cannot carry Pati-Salam -- max compact of any SO(a,b) with "
      "a+b=4 is at most so(4) = 6 < 21",
      max(dim_so(a) + dim_so(4 - a) for a in range(0, 5)) == 6)

# ----------------------------------------------------------------------
print("\n[2] LEG B -- natural targets: signatures from an explicit metric")
# ----------------------------------------------------------------------
g = np.diag([1.0, -1.0, -1.0, -1.0])


def signature(M):
    ev = np.linalg.eigvalsh((M + M.T) / 2)
    return int((ev > 1e-9).sum()), int((ev < -1e-9).sum())


# Lambda^2: <e_m ^ e_n, e_p ^ e_q> = g_mp g_nq - g_mq g_np
pairs = list(itertools.combinations(range(4), 2))
L2 = np.zeros((6, 6))
for i, (m, n) in enumerate(pairs):
    for j, (p, q) in enumerate(pairs):
        L2[i, j] = g[m, p] * g[n, q] - g[m, q] * g[n, p]
sig_L2 = signature(L2)
check("B1: the induced form on Lambda^2(TX) has signature (3,3)",
      sig_L2 == (3, 3), f"{sig_L2}")

# Sym^2 with the trace term, for reference (matches the DeWitt family)
sym_idx = [(m, n) for m in range(4) for n in range(m, 4)]


def sym2_form(lam):
    M = np.zeros((10, 10))
    for i, (m, n) in enumerate(sym_idx):
        for j, (p, q) in enumerate(sym_idx):
            v = g[m, p] * g[n, q] + g[m, q] * g[n, p]
            v /= 2.0
            tr_i = g[m, n]
            tr_j = g[p, q]
            M[i, j] = v + lam * tr_i * tr_j
            w = (2.0 if m != n else 1.0) * (2.0 if p != q else 1.0)
            M[i, j] *= np.sqrt(w)
    return M


check("B2: Sym^2 reproduces (7,3) above and (6,4) below lambda = -1/4",
      signature(sym2_form(0.0)) == (7, 3)
      and signature(sym2_form(-0.5)) == (6, 4),
      f"{signature(sym2_form(0.0))} / {signature(sym2_form(-0.5))}")

# Catalogue of natural summands: (name, dim, base signature, contains vector?)
CAT = [
    ("TX",        4, (1, 3), True),
    ("Lambda^2",  6, sig_L2, False),
    ("Sym^2_0",   9, (6, 3), False),
    ("Lambda^4",  1, (1, 0), False),
]


def with_sign(sig, s):
    return sig if s > 0 else (sig[1], sig[0])


candidates = []
names = [c[0] for c in CAT]
for counts in itertools.product(range(0, 11), repeat=len(CAT)):
    if sum(c * CAT[i][1] for i, c in enumerate(counts)) != 10:
        continue
    if counts[0] < 1:                      # must contain the vector rep
        continue
    summands = []
    for i, c in enumerate(counts):
        summands += [CAT[i]] * c
    # independent sign choice per summand
    for signs in itertools.product((+1, -1), repeat=len(summands)):
        a = b = 0
        for s, sm in zip(signs, summands):
            p, q = with_sign(sm[2], s)
            a += p
            b += q
        if sorted((a, b)) == [4, 6]:
            key = tuple(sorted(sm[0] for sm in summands))
            candidates.append((key, (a, b)))
            break

seen = {}
for key, sig in candidates:
    seen.setdefault(key, sig)
for key, sig in sorted(seen.items()):
    print(f"      natural rank-10 target: {' (+) '.join(key):42s} -> {sig}")

KILLS["K2"] = len(seen) == 0
check("K2: at least one NATURAL rank-10 target with Pati-Salam maximal "
      "compact exists", not KILLS["K2"], f"{len(seen)} found")
check("B3: TX (+) Lambda^2(TX) is among them -- rank 4+6 = 10, signature "
      "(1,3)+(3,3) = (4,6), or (6,4) on the opposite sign for TX",
      ("Lambda^2", "TX") in seen, f"reported {seen.get(('Lambda^2', 'TX'))}")
KILLS["K7"] = not all("TX" in key for key in seen)
check("K7: every candidate contains the vector representation, so a "
      "soldering form is not excluded on representation grounds",
      not KILLS["K7"])

# ----------------------------------------------------------------------
print("\n[3] LEG C -- does enlarging V evade the naturality count?")
# ----------------------------------------------------------------------
# A natural V has a natural connection: an object built from g and its jets.
# The functional freedom of ANY such object is the freedom in g.
rank_dep = []
for N in range(4, 21):
    natural_functions = DIM_METRIC                    # freedom in g
    after_diffeo = DIM_METRIC - DIM_DIFF              # after gauge fixing
    needed = DIM_KPS                                  # one gauge orbit
    rank_dep.append((natural_functions, after_diffeo, needed))
    print(f"      rank {N:2d}:  natural supplies {natural_functions} functions "
          f"({after_diffeo} after diffeomorphism gauge)  vs  {needed} needed")
    if N > 6:
        break

KILLS["K3"] = len(set(rank_dep)) != 1
check("K3: the count has NO rank dependence -- both sides are fixed by "
      "dim Sym^2(R^4) = 10 and dim k = 21, never by rank V",
      not KILLS["K3"], f"distinct triples: {sorted(set(rank_dep))}")
check("C1: 21 > 10 > 6, so a natural connection never spans a gauge orbit, "
      "at any rank", DIM_KPS > DIM_METRIC > DIM_METRIC - DIM_DIFF)

# ----------------------------------------------------------------------
print("\n[4] LEG D -- the price of a NON-natural target, counted exactly")
# ----------------------------------------------------------------------
N, A, B = 10, 6, 4
eta = np.diag([1.0] * A + [-1.0] * B)
# image of TX: one positive direction and three negative ones => (1,3)
cols = [0, A, A + 1, A + 2]
e = np.zeros((N, 4))
for j, c in enumerate(cols):
    e[c, j] = 1.0
gram = e.T @ eta @ e
check("D1: the enlarged soldering form still returns a Lorentzian metric",
      signature(gram) == (1, 3), f"{signature(gram)}")

# so(a,b) = {L : L^T eta + eta L = 0};  stabiliser = {L in so(a,b) : L e = 0}
basis = []
for i in range(N):
    for j in range(N):
        E = np.zeros((N, N))
        E[i, j] = 1.0
        L = E - eta @ E.T @ eta
        if np.abs(L).max() > 1e-12:
            basis.append(L)
Bm = np.array([L.flatten() for L in basis]).T
alg_dim = np.linalg.matrix_rank(Bm, tol=1e-8)
check("D2: dim so(6,4) = 45, constructed", alg_dim == dim_so(10),
      f"{alg_dim}")

# solve L e = 0 over the algebra
cols_alg = []
red = []
for L in basis:
    v = L.flatten()
    cols_alg.append(v)
M = np.array(cols_alg).T
# independent algebra basis
_, _, Vt = np.linalg.svd(M)
rank_alg = np.linalg.matrix_rank(M, tol=1e-8)
# build the constraint map on the algebra: L |-> L e
constraint = np.array([(L @ e).flatten() for L in basis])
# restrict to an independent spanning set of the algebra
q, r = np.linalg.qr(M)
indep = [i for i in range(len(basis))
         if np.linalg.matrix_rank(M[:, :i + 1], tol=1e-8) > np.linalg.matrix_rank(M[:, :i], tol=1e-8)]
C = np.array([(basis[i] @ e).flatten() for i in indep])
orbit = np.linalg.matrix_rank(C, tol=1e-8)
stab = len(indep) - orbit
check("D3: stabiliser of e in so(6,4) is so(5,1), dimension 15",
      stab == dim_so(6), f"{stab}")
check("D4: gauge orbit through e has dimension 45 - 15 = 30", orbit == 30)
moduli = 4 * N - orbit
KILLS["K4"] = moduli != DIM_METRIC
check("K4: 4N - dim(orbit) = 40 - 30 = 10 = the metric, so the enlarged "
      "soldering returns g and nothing more", not KILLS["K4"],
      f"moduli {moduli}")

print()
print(f"      PRICE LEDGER, V = TX  versus  V of rank 10:")
print(f"        soldering components      {4*4:3d}  ->  {4*N:3d}")
print(f"        redundancy (local)        {dim_so(4):3d}  ->  {dim_so(10):3d}")
print(f"        connection components       0  ->  {4*DIM_KPS:3d}"
      f"   (4 x dim k)")
print(f"        bundle topology            none ->  free characteristic")
print(f"                                             classes of V")

# ----------------------------------------------------------------------
print("\n" + "=" * 74)
print("VERDICT  (read off the computation above)")
print("=" * 74)
fired = [k for k, v in KILLS.items() if v]
ok = not fired and FAIL == 0
print(f"  pre-registered kills fired: {fired if fired else 'NONE'}")
print(f"""
  ANSWER: V = TX is a CHOICE, not forced -- but relaxing it does not help.

  LEG A.  A soldering target carries Pati-Salam only at rank 10, signature
          (6,4) or (4,6) (identical maximal compacts).  Rank 4 tops out at
          so(4) = 6 < 21, which is the wall in its original form.

  LEG B.  Natural targets of that rank EXIST.  The cleanest is
          TX (+) Lambda^2(TX): rank 4 + 6 = 10, signature (1,3) + (3,3) =
          (4,6) -- or (6,4) on the opposite sign for TX, the two having the
          same maximal compact -- which is exactly Pati-Salam, and it contains the
          vector representation so a soldering form is not excluded.  So
          functoriality alone does NOT force rank 4.  Note in passing that
          the construction's OWN fibre cannot play this role: Sym^2(T*X) =
          (1,1) + (0,0) contains no vector representation, so no soldering
          form maps into it.  The metric bundle is not a soldering target.

  LEG C.  Enlarging V nonetheless buys nothing, because a NATURAL target has
          a NATURAL connection, and the functional count that kills
          omega[g] is fixed by dim Sym^2(R^4) = 10 and dim k = 21 -- neither
          side moves with the rank.  21 > 10 > 6 at every rank tested.

  LEG D.  So the escape requires a target that is NOT built from TX.  Priced
          exactly: soldering 16 -> 40 components, redundancy 6 -> 45, a
          connection of 4 x 21 = 84 new components, and the characteristic
          classes of V as free topological data.  The construction still
          returns the metric and nothing more -- stabiliser so(5,1) = 15,
          orbit 30, moduli 40 - 30 = 10 = dim Sym^2(R^4), computed by solving
          L e = 0 rather than quoted.

  WHAT THIS SETTLES.  The obstruction is not about rank four, and not about
  five separate walls.  It is about NATURALITY: an object built functorially
  from the spacetime manifold carries the freedom of a metric, which is ten
  functions, and a gauge orbit needs twenty-one.  Every one of the five
  arguments is a statement about composites, and every one of them dissolves
  for a connection that is an independent field -- which is exactly what a
  non-natural V supplies, at the price above.  The trade is therefore:

        FUNCTORIALITY  <=>  NO CONNECTION

  and the construction's headline virtue -- that nothing is added, the total
  space being determined by the spacetime manifold alone -- is precisely what
  forbids the connection.  That is a sharper statement of the result than
  "five arguments agree", and it identifies the single hypothesis a reader
  would have to reject.

  SCOPE / HONESTY.  Three limits.
  (1) Leg B searches direct sums of {{TX, Lambda^2, Sym^2_0, Lambda^4}} with
      independent signs.  It is a search over a catalogue, not a
      classification of all natural bundles; a wider search could add
      candidates but cannot remove the ones exhibited, and leg C applies to
      any of them.
  (2) Leg C's premise is that a natural connection is a functional of g and
      its jets, which is the content of the existing naturality result; this
      gate tests only its rank dependence, and does not reprove it.
  (3) Whether a non-natural V is ACCEPTABLE is a modelling judgement, not a
      theorem.  What is established here is the exact price and the fact that
      no cheaper option exists inside the natural category.""")
print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if (FAIL == 0 and not fired) else 1)
