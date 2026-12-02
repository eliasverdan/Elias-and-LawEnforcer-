"""
Gate 382 -- exact representation-theoretic substrate for the
(I4)-independent exclusion of the 3-dimensional irreducible of T*.

Context (rem:three-dim-irrep-residual; round-7 sec.14; audit avenue A5).
After round 7, the family coefficient K is pinned to one of TWO survivors:
the regular deck-character module chi_0 + chi_1 + chi_2, or the
3-dimensional irreducible of T* (which factors through A4, has commutant C
by Schur, and is gauge-invisible, so thm:clifford-factorisation's
gauge-holonomy scan does not engage it).  The character branch of (I4)
excludes the triplet, but (I4) is an input; the named open sub-item is an
(I4)-INDEPENDENT exclusion, with the recorded candidate attack: "the Q8
part would act on the family index while acting trivially on the gauge
Wilson line, correlating family with the spatial spin holonomy -- that
ought to have a spectral or anomaly consequence."

This gate certifies, in exact arithmetic (quaternions over Fractions, no
floats, no group-theory library), every group-level fact that attack
needs, and isolates WHERE the two candidates differ:

  T1  T* = 24 unit quaternions, closed, 7 conjugacy classes (1,1,6,4,4,4,4)
  T2  [T*,T*] = Q8 and |T*^ab| = 3  =>  every 1-dim (gauge/Wilson)
      character is trivial on ALL of Q8
  T3  the triplet R: T* -> SO(3) has kernel exactly {+-1}  =>  factors
      through A4, NOT through the deck quotient Z3
  T4  image of Q8 in the triplet = V4 (order 4, nontrivial); image of Q8
      in every 1-dim rep = 1; the spinorial 2 is faithful on Q8
      =>  THE CORRELATION DICHOTOMY: on a triplet family, deck elements of
      Q8 move the family index and the spinor, and touch no gauge charge
  T5  Res_{Z3}(triplet) = chi_0 + chi_1 + chi_2 = the regular Z3 module
      =>  every abelianisation-level computation (deck characters, masks,
      Z3-graded index bookkeeping) is BLIND to the regular-vs-triplet fork
  T6  Frobenius-Schur: trivial +1, chi_1/chi_2 0, spinorial -1, the two
      complex 2-dims 0, triplet +1  =>  the only irreps carrying an
      invariant nondegenerate SYMMETRIC form are the 1-dims and the
      triplet: round-7 sec.11's survivor list {regular, triplet} is the
      complete rep-theoretic answer, and Majorana nondegeneracy alone can
      never kill the triplet
  T7  Sym^2(triplet) = 1 + 1' + 1'' + 3 under A4  =>  if the triplet is
      NOT excluded, the standard A4-flavour-model Yukawa channels (1',1'')
      exist with nondegenerate masses -- the physical stake of the fork
  T8  THE DISCRIMINATOR: as class functions,
          (chi_0+chi_1+chi_2) - chi_triplet = (0, 0, 4, 0, 0, 0, 0)
      supported EXACTLY on the order-4 class (Q8 minus centre).  Hence any
      spectral functional (eta, index, heat trace) separates the two
      candidates iff its order-4-class term is nonzero -- the exclusion
      computation localises on Q8, exactly where the correlation attack
      says it should.

Follow-up named (not run here): script 383 -- the exact equivariant
eta/index for the triplet twist on S^3/T* via the programme's Hurwitz
machinery (sc.330 style), i.e. the order-4-class eta contribution that T8
proves is the whole difference.
"""
from fractions import Fraction as Fr
from itertools import product

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

# ------------------------- exact quaternions --------------------------------
def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2,
            a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2,
            a1*d2 + b1*c2 - c1*b2 + d1*a2)

def qconj(q):
    a, b, c, d = q
    return (a, -b, -c, -d)

def qinv(q):                       # unit quaternions: inverse = conjugate
    return qconj(q)

ONE = (Fr(1), Fr(0), Fr(0), Fr(0))

# T* = 8 Lipschitz units + 16 Hurwitz units
LIP = []
for axis in range(4):
    for s in (1, -1):
        v = [Fr(0)] * 4
        v[axis] = Fr(s)
        LIP.append(tuple(v))
HUR = [tuple(Fr(s, 2) for s in signs) for signs in product((1, -1), repeat=4)]
TSTAR = LIP + HUR

print("=" * 78)
print("Gate 382: exact substrate for the 3-dim-irrep exclusion (avenue A5)")
print("=" * 78)

# ---- T1: group structure ----------------------------------------------------
closed = all(qmul(p, q) in TSTAR for p in TSTAR for q in TSTAR)
inv_ok = all(qinv(q) in TSTAR and qmul(q, qinv(q)) == ONE for q in TSTAR)
check("T1 |T*| = 24, closed under multiplication, closed under inverse",
      len(set(TSTAR)) == 24 and closed and inv_ok)

def conj_class(g):
    return frozenset(qmul(qmul(h, g), qinv(h)) for h in TSTAR)

classes = []
seen = set()
for g in TSTAR:
    if g not in seen:
        c = conj_class(g)
        classes.append(c)
        seen |= set(c)
sizes = sorted(len(c) for c in classes)
check("T1 seven conjugacy classes, sizes {1,1,4,4,4,4,6}",
      len(classes) == 7 and sizes == [1, 1, 4, 4, 4, 4, 6])

def order(g):
    n, p = 1, g
    while p != ONE:
        p = qmul(p, g)
        n += 1
    return n

# canonical class order: [1], [-1], order-4, order-3 A/B, order-6 A/B
MINUS1 = (Fr(-1), Fr(0), Fr(0), Fr(0))
cls_1 = next(c for c in classes if ONE in c)
cls_m1 = next(c for c in classes if MINUS1 in c)
cls_4 = next(c for c in classes if len(c) == 6)
cls_3 = [c for c in classes if order(next(iter(c))) == 3]
cls_6 = [c for c in classes if order(next(iter(c))) == 6]
check("T1 class orders: the size-6 class is the order-4 class; two order-3 "
      "and two order-6 classes of size 4",
      all(order(g) == 4 for g in cls_4) and len(cls_3) == 2 and len(cls_6) == 2)

# ---- T2: commutator subgroup = Q8, abelianisation Z3 -----------------------
comms = set()
for p in TSTAR:
    for q in TSTAR:
        comms.add(qmul(qmul(p, q), qmul(qinv(p), qinv(q))))
# generated subgroup
gen = set(comms) | {ONE}
grew = True
while grew:
    new = {qmul(a, b) for a in gen for b in gen} - gen
    grew = bool(new)
    gen |= new
Q8 = set(LIP)
check("T2 [T*,T*] = Q8 (the eight Lipschitz units) and |T*^ab| = 24/8 = 3",
      gen == Q8 and len(TSTAR) // len(gen) == 3)

# abelianisation coset label m(g) in {0,1,2}: pick an order-6 generator h
h = next(g for g in TSTAR if order(g) == 6)
cosets = [Q8, {qmul(h, x) for x in Q8}, {qmul(qmul(h, h), x) for x in Q8}]
def mlabel(g):
    return next(k for k in range(3) if g in cosets[k])
check("T2 the three Q8-cosets partition T* (deck label m(g) well-defined)",
      set().union(*cosets) == set(TSTAR)
      and all(len(c) == 8 for c in cosets))
check("T2 every 1-dim character is trivial on ALL of Q8 (m = 0 there)",
      all(mlabel(g) == 0 for g in Q8))

# ---- T3: the triplet, exactly -----------------------------------------------
BAS = [(Fr(0), Fr(1), Fr(0), Fr(0)),
       (Fr(0), Fr(0), Fr(1), Fr(0)),
       (Fr(0), Fr(0), Fr(0), Fr(1))]

def R(q):
    """SO(3) rotation: v -> q v q^-1 on the imaginary subspace, exact."""
    cols = []
    for v in BAS:
        w = qmul(qmul(q, v), qinv(q))
        cols.append((w[1], w[2], w[3]))
    return tuple(zip(*cols))          # rows

I3 = ((Fr(1), Fr(0), Fr(0)), (Fr(0), Fr(1), Fr(0)), (Fr(0), Fr(0), Fr(1)))
kernel3 = [g for g in TSTAR if R(g) == I3]
check("T3 kernel of the triplet is exactly {+1, -1}  =>  factors through "
      "A4 = T*/{+-1}, NOT through the deck Z3",
      sorted(kernel3) == sorted([ONE, MINUS1]))
imageA4 = {R(g) for g in TSTAR}
check("T3 image has order 12 (= A4); the triplet is NOT pulled back from "
      "the deck quotient (12 > 3)", len(imageA4) == 12)

def tr3(g):
    M = R(g)
    return M[0][0] + M[1][1] + M[2][2]

check("T3 triplet character by class: (3, 3, -1, 0, 0, 0, 0) on "
      "(1, -1, order-4, order-3 x2, order-6 x2)",
      tr3(ONE) == 3 and tr3(MINUS1) == 3
      and all(tr3(g) == -1 for g in cls_4)
      and all(tr3(next(iter(c))) == 0 for c in cls_3 + cls_6))

# ---- T4: the correlation dichotomy -----------------------------------------
imgQ8_triplet = {R(g) for g in Q8}
check("T4 image of Q8 in the triplet = V4 (order 4, NONTRIVIAL family "
      "action); image of Q8 in every 1-dim rep = trivial",
      len(imgQ8_triplet) == 4
      and all(mlabel(g) == 0 for g in Q8))
check("T4 the spinorial 2 is faithful on Q8 (the 8 quaternions are "
      "distinct as matrices)", len(set(Q8)) == 8)

# ---- T5: abelian-level blindness -------------------------------------------
z = qmul(h, h)                                    # an order-3 element
check("T5 Res_Z3(triplet): tr R(z) = 0, tr R(z^2) = 0, R(z)^3 = I  =>  "
      "multiplicities (1,1,1) = chi_0 + chi_1 + chi_2, the REGULAR Z3 "
      "module -- the deck level cannot see the fork",
      order(z) == 3 and tr3(z) == 0 and tr3(qmul(z, z)) == 0)

# ---- T6: Frobenius-Schur, all seven irreps ---------------------------------
def fs_rational(chi):
    return Fr(sum(chi(qmul(g, g)) for g in TSTAR), 24)

check("T6 FS(trivial) = +1, FS(triplet) = +1 (real: an invariant "
      "nondegenerate SYMMETRIC form exists on the triplet)",
      fs_rational(lambda g: 1) == 1 and fs_rational(tr3) == 1)

def chi_spin(g):                                   # trace of q as 2x2 matrix
    return 2 * g[0]

check("T6 FS(spinorial 2) = -1 (quaternionic: no symmetric form)",
      fs_rational(chi_spin) == -1)

# chi_1 (1-dim, omega^m): FS = 0 iff the m(g^2) histogram is flat
hist = [0, 0, 0]
for g in TSTAR:
    hist[mlabel(qmul(g, g))] += 1
check("T6 FS(chi_1) = FS(chi_2) = 0 (m(g^2) histogram (8,8,8): complex "
      "type, no symmetric form)", hist == [8, 8, 8])

# 2' = spin x chi_1: FS = (1/24)[S0 + S1 w + S2 w^2] with
# Sk = sum over {g: m(g^2)=k} of chi_spin(g^2); zero iff S0 = S1 = S2
S = [Fr(0), Fr(0), Fr(0)]
for g in TSTAR:
    S[mlabel(qmul(g, g))] += chi_spin(qmul(g, g))
check("T6 FS(2') = FS(2'') = 0 (S0 = S1 = S2 = %s): no symmetric form on "
      "any 2-dim irrep  =>  survivor list for a nondegenerate-symmetric "
      "family carrier = {1-dim characters, triplet} EXACTLY" % S[0],
      S[0] == S[1] == S[2])

# dims sanity: 3x1 + 3x4 + 9 = 24
check("T6 completeness: sum of squared dims 1+1+1+4+4+4+9 = 24 = |T*|",
      1 + 1 + 1 + 4 + 4 + 4 + 9 == 24)

# ---- T7: Sym^2(triplet) -----------------------------------------------------
def chi_sym2(g):
    return Fr(tr3(g) ** 2 + tr3(qmul(g, g)), 2)

# multiplicity of the trivial and of the triplet, rational inner products:
m_triv = Fr(sum(chi_sym2(g) for g in TSTAR), 24)
m_trip = Fr(sum(chi_sym2(g) * tr3(g) for g in TSTAR), 24)
# multiplicities of chi_1/chi_2 via coset tallies T_k (rational iff T1 = T2)
T = [Fr(0), Fr(0), Fr(0)]
for g in TSTAR:
    T[mlabel(g)] += chi_sym2(g)
m_prime = Fr(T[0] - T[1], 24)          # = <Sym^2, chi_1> when T1 = T2
check("T7 Sym^2(3) = 1 + 1' + 1'' + 3 exactly (multiplicities 1,1,1,1): "
      "the A4-flavour Yukawa channels exist iff the triplet survives",
      m_triv == 1 and m_trip == 1 and T[1] == T[2] and m_prime == 1)

# ---- T8: the discriminator --------------------------------------------------
def chi_regZ3(g):                       # chi_0 + chi_1 + chi_2 lifted
    return 3 if mlabel(g) == 0 else 0

diffs = {}
for c, name in [(cls_1, "1"), (cls_m1, "-1"), (cls_4, "order-4"),
                (cls_3[0], "order-3A"), (cls_3[1], "order-3B"),
                (cls_6[0], "order-6A"), (cls_6[1], "order-6B")]:
    g = next(iter(c))
    diffs[name] = chi_regZ3(g) - tr3(g)
print("    class-function difference (chi_reg - chi_triplet):", diffs)
check("T8 chi_reg - chi_triplet = 4 on the order-4 (Q8) class and 0 on "
      "every other class: ANY spectral functional separates the two family "
      "candidates iff its order-4-class term is nonzero",
      diffs == {"1": 0, "-1": 0, "order-4": 4, "order-3A": 0,
                "order-3B": 0, "order-6A": 0, "order-6B": 0})

# ---- summary ----------------------------------------------------------------
print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 382: %d/%d checks passed." % (npass, len(checks)))
print("""
VERDICT
  The correlation attack of round-7 sec.14 is now premise-certified: on a
  triplet family, the deck's Q8 part acts nontrivially on the family index
  (through V4) and on spinors (faithfully), and trivially on every gauge
  charge -- while at the deck-character (abelianisation) level the triplet
  is INDISTINGUISHABLE from the regular module (T5).  Frobenius-Schur
  certifies round-7's survivor list {regular, triplet} as the complete
  rep-theoretic answer (T6), and Sym^2 shows what is at stake if the
  triplet survives: the standard A4-flavour Yukawa channels (T7) -- i.e.
  the same fork is simultaneously the last flavour escape (G374/G375).

  THE DECISIVE LOCALISATION (T8): the two candidates differ, as class
  functions, by 4 x [order-4 class] and nothing else.  So the
  (I4)-independent exclusion reduces to ONE computable question: is the
  order-4-class (Q8) contribution to the committed equivariant spectral
  data (eta / index / heat trace on S^3/T*) nonzero where the family
  coefficient enters?  If yes, the triplet is spectrally excluded (or
  spectrally forced -- either way decided); if that contribution cancels,
  the fork is invisible to eta/index and the exclusion must come from the
  cover-module route (Gate 333's threefold-cover expectation, which merges
  this residual with the cover-pushforward identification).
  NEXT: script 383 -- exact equivariant eta for the triplet twist on
  S^3/T* by Hurwitz continuation (sc.330 machinery), extracting the
  order-4-class term explicitly.
""")
if npass != len(checks):
    raise SystemExit(1)
print("ALL CHECKS PASS")
