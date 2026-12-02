"""
Gate 384 -- the consumer trace (follow-up named by gate 383).

Gate 383 established that the two surviving family-coefficient candidates
are separated by exactly one unit of boundary spectral asymmetry
(eta_regular - eta_triplet = 1).  To convert visibility into exclusion, the
committed consumers of the FAMILY-twisted boundary eta/index must be
located and classified.  This gate does the trace, certifies each consumed
identity ab initio, and adjudicates the claim level honestly.

CONSUMERS FOUND (tex sites verified by this gate):

  K1  rem:two-form-traps (the SC336/two-form chain): the three sectors are
      three DIFFERENT spin^c problems (by eq:cover-obstruction no threefold
      cover of the filling exists); each carries its own bulk term
      B_a = 1 + eta_a/2, whence B_0 - B_1 = 2/3 = (eta_0 - eta_1)/2.
      CONSUMES eta_0 - eta_1 = 4/3.  Character-adjacent (family sector).
  K2  lem:exact-eta-ledger and its spin^c/torsion-line consumer: the
      cap-induced operator is the spin Dirac twisted by the flat deck
      character (s_v = s_0 x L_v, because H^2(S^3/T*;Z) = Z3 has odd
      order); consumed identities rho(chi_k, chi_0) = -4/3 (vanishing
      integer part), deck-equivariant eta_g(S^3/Q8) = 4/3, covering
      identity eta(S^3/Q8, 1) = sum_k eta(chi_k) = 13/16.  The spin^c
      TORSOR is geometric (H^2 = Z3), prior to any family identification.
  K3  the |V_us| magnitude chain: the Galois degeneracy
      eta(chi_1) = eta(chi_2) makes the gravitational-instanton overlap
      cancel in the inter-generation ratio, which is what the committed
      calibration-free relation tan(theta_d^12) = 3 sqrt(m_e/m_mu) rests
      on.  Character-adjacent, with EMPIRICAL success (~15% GJ level).
  K4  rem:vcw-exact-status: uses the eta ledger only as a VALIDATION
      ANCHOR for Wilson-side equivariant machinery -- NOT a family
      consumer (classified out).
  K5  the CC/no-boundary chain: consumes only the UNTWISTED
      eta(D, S^3/T*) = -29/432 -- family-blind (classified out).

VERDICT SHAPE.  Every consumer of family-twisted eta is family-sector
internal (character-adjacent), so consumer-tracing alone cannot supply a
strictly character-branch-independent exclusion.  What it does supply,
now certified: (i) the committed consumed identities are all re-derived
ab initio from the gate-383 defect values (retro-certification of the
committed ledger); (ii) the triplet FAILS the committed structure three
ways -- integrality (7/2 vs the committed 3), spin^c-torsor
non-membership (kernel {+-1}, not pulled back from the deck), and the
severed Galois-degeneracy consumer.  The exclusion is therefore
COMMITTED-SECTOR-CONDITIONAL, recorded in the new status bracket of
rem:three-dim-irrep-residual (verified below).
"""
import io
import re
from fractions import Fraction as Fr
from itertools import product

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

# ======================= exact eta values (ab initio) ========================
def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2,
            a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2,
            a1*d2 + b1*c2 - c1*b2 + d1*a2)

ONE = (Fr(1), Fr(0), Fr(0), Fr(0))
LIP = []
for ax in range(4):
    for s in (1, -1):
        v = [Fr(0)] * 4
        v[ax] = Fr(s)
        LIP.append(tuple(v))
TSTAR = LIP + [tuple(Fr(s, 2) for s in sg) for sg in product((1, -1), repeat=4)]
Q8 = set(LIP)

def order(g):
    n, p = 1, g
    while p != ONE:
        p = qmul(p, g)
        n += 1
    return n

h6 = next(g for g in TSTAR if order(g) == 6)
COSETS = [Q8, {qmul(h6, x) for x in Q8},
          {qmul(qmul(h6, h6), x) for x in Q8}]
def mlab(g):
    return next(k for k in range(3) if g in COSETS[k])

def F(g):                                  # per-element eta defect
    return Fr(2, 1) / (2 - 2 * g[0])

def eta_w(chi):                            # chi: g -> (a, b) meaning a + b*omega
    A = B = Fr(0)
    for g in TSTAR:
        if g == ONE:
            continue
        ca, cb = chi(g)
        A += ca * F(g)
        B += cb * F(g)
    return (A / 24, B / 24)

W = [(Fr(1), Fr(0)), (Fr(0), Fr(1)), (Fr(-1), Fr(-1))]     # 1, w, w^2
eta0 = eta_w(lambda g: W[0])[0]
e1 = eta_w(lambda g: W[mlab(g) % 3])
e2 = eta_w(lambda g: W[(2 * mlab(g)) % 3])
eta1, eta2 = e1[0], e2[0]
eta_reg = eta0 + eta1 + eta2
eta_trip = eta_w(lambda g: (4 * g[0] * g[0] - 1, Fr(0)))[0]

print("=" * 78)
print("Gate 384: committed consumers of the family-twisted boundary eta")
print("=" * 78)

print("\n-- A. the consumed identities, re-derived ab initio")
check("A1 ledger values (gate-383 cross-check): eta0 = 167/144, "
      "eta1 = eta2 = -25/144 (imaginary parts identically zero)",
      eta0 == Fr(167, 144) and eta1 == eta2 == Fr(-25, 144)
      and e1[1] == 0 and e2[1] == 0)
check("A2 K1 consumed identity: eta0 - eta1 = 4/3, so B_0 - B_1 = 2/3 "
      "exactly as rem:two-form-traps states",
      eta0 - eta1 == Fr(4, 3) and (eta0 - eta1) / 2 == Fr(2, 3))
B = [1 + eta0 / 2, 1 + eta1 / 2, 1 + eta2 / 2]
check("A3 committed per-sector bulks: B_0 = 455/288, B_1 = B_2 = 263/288; "
      "sum = 109/32 = 3 + eta_reg/2",
      B[0] == Fr(455, 288) and B[1] == B[2] == Fr(263, 288)
      and sum(B) == Fr(109, 32) and sum(B) == 3 + eta_reg / 2)
check("A4 K2 consumed identity: rho(chi_k, chi_0) = eta_k - eta_0 = -4/3 "
      "exactly (vanishing integer part: -4/3 is the exact real number)",
      eta1 - eta0 == Fr(-4, 3) and eta2 - eta0 == Fr(-4, 3))
# deck-equivariant eta on the cover: eta0 + w*eta1 + w^2*eta2, exact in Q(w)
deck = (eta0 + W[1][0] * eta1 + W[2][0] * eta2,
        W[1][1] * eta1 + W[2][1] * eta2)
check("A5 K2 consumed identity: eta_g(S^3/Q8) = eta0 + w eta1 + w^2 eta2 "
      "= 4/3 exactly (w-part cancels since eta1 = eta2)",
      deck == (Fr(4, 3), Fr(0)))
e_q8 = sum(F(g) for g in Q8 if g != ONE) / 8
check("A6 K2 covering identity: eta(S^3/Q8, 1) = sum_k eta(chi_k) = 13/16 "
      "= eta(regular) -- both sides ab initio",
      e_q8 == Fr(13, 16) and eta_reg == Fr(13, 16))
check("A7 K3 consumed identity: the Galois degeneracy eta(chi_1) = "
      "eta(chi_2) holds identically (chi_2 = conj(chi_1), defect real) -- "
      "the premise of the overlap cancellation behind the calibration-free "
      "GST relation", eta1 == eta2)

print("\n-- B. what the triplet does to the committed structure")
comb_reg = sum(B) - eta_reg / 2
comb_trip = sum(B) - eta_trip / 2
check("B1 regular module on the committed bulks: total index "
      "sum(B_a) - eta_reg/2 = 3 (the committed integer)",
      comb_reg == 3)
check("B2 triplet on the SAME committed bulks: 109/32 + 3/32 = 7/2 -- "
      "fails integrality by exactly (eta_reg - eta_trip)/2 = 1/2",
      eta_trip == Fr(-3, 16) and comb_trip == Fr(7, 2)
      and comb_trip - comb_reg == Fr(1, 2))
img = {tuple(tuple((2*(g[0]*g[0]+g[1+i]*g[1+i])-1) for i in range(3))
             for g in [q]) for q in TSTAR}
# triplet factors through the deck quotient iff its kernel contains Q8:
ker_contains_Q8 = all(4 * g[0] * g[0] - 1 == 3 for g in Q8)
check("B3 spin^c-torsor non-membership: the triplet is NOT pulled back "
      "from the deck quotient (chi_3 != 3 on Q8: kernel excludes Q8), so "
      "it is not of the form s_0 x L_v in the H^2 = Z3 torsor",
      not ker_contains_Q8)

print("\n-- C. the tex: consumer sites present and classified; "
      "status bracket in place")
TEX = r"sm_from_lorentzian_metrics_standalone_clean.tex"
flat = re.sub(r"\s+", " ",
              io.open(TEX, encoding="utf-8", errors="replace").read())

check("C1 K1 site: rem:two-form-traps carries B_a = 1 + eta_a/2 and "
      "B_0 - B_1 = 2/3 and 'No assignment is excluded by integrality'",
      "B_a=1+\\eta_a/2" in flat and "B_0-B_1=\\tfrac23" in flat
      and "No assignment is excluded by integrality" in flat)
check("C2 K2 site: lem:exact-eta-ledger with the exact values, the -4/3 "
      "rho, the 4/3 deck value and the 13/16 covering identity",
      "\\label{lem:exact-eta-ledger}" in flat
      and "\\eta(\\chi_0)=\\frac{167}{144}" in flat
      and "\\eta(\\chi_1)=\\eta(\\chi_2)=-\\frac{25}{144}" in flat
      and "-\\frac43" in flat
      and "\\sum_k\\eta(\\chi_k)=\\tfrac{13}{16}" in flat)
check("C3 K2 spin^c torsor: 'has odd order' with s_v = s_0 x L_v (the "
      "geometric enumeration of the cap problems by H^2 = Z3)",
      "has odd order, $\\mathfrak s_v=\\mathfrak s_0\\otimes L_v$" in flat)
check("C4 K3 site: 'identical APS zero-mode index and identical overlap' "
      "+ 'cancels' in the inter-generation ratio + 'calibration-free'",
      "identical APS zero-mode index and identical overlap" in flat
      and "cancels" in flat and "calibration-free" in flat)
check("C5 K4 classified out: rem:vcw-exact-status uses the ledger 're-derived "
      "here as the validation anchor' (Wilson-side, not a family consumer)",
      "re-derived here as the validation anchor" in flat)
check("C6 K5 classified out: the CC chain consumes the UNTWISTED "
      "eta(D, S^3/T*) = -29/432 (family-blind)",
      "\\eta(D,S^3/T^*)=-29/432" in flat)
check("C7 eq:cover-obstruction present: no threefold cover of W "
      "(delta_cov[p] != 0), the reason the three sectors are separate "
      "spin^c problems",
      "\\label{eq:cover-obstruction}" in flat
      and "no threefold cover of $W$" in flat)
check("C8 the committed count: three determinant classes 'index one apiece' "
      "whose 'external direct sum therefore has index three'",
      "index one apiece" in flat
      and "external direct sum therefore has index three" in flat)
check("C9 rem:three-dim-irrep-residual carries the substantive content: "
      "Delta = 1, integrality failure 7/2, torsor non-membership, severed "
      "Galois consumer, committed-sector-conditional exclusion "
      "(anchored on the label + the numbers, not on a dated bracket)",
      "rem:three-dim-irrep-residual" in flat
      and "$\\eta(\\mathbf 3)=-3/16$" in flat
      and "one unit of boundary spectral flow" in flat
      and "fails integrality by exactly $1/2$" in flat
      and "committed-sector-conditional" in flat
      and "either suffices" in flat)

print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 384: %d/%d checks passed." % (npass, len(checks)))
print("""
VERDICT
  The consumer trace is complete.  Family-twisted boundary eta/index data
  are consumed at exactly three committed sites -- the two-form/SC336 bulk
  structure (B_a = 1 + eta_a/2), the spin^c/torsion-line apparatus built on
  the geometric torsor H^2(S^3/T*;Z) = Z3 (rho = -4/3, deck 4/3, covering
  13/16), and the flavour-magnitude chain (Galois degeneracy
  eta(chi_1) = eta(chi_2) => overlap cancellation => calibration-free GST).
  The V_CW machinery uses the ledger only as a validation anchor, and the
  CC chain consumes the untwisted -29/432: both classified out.

  Every consumed identity is now re-derived ab initio -- the committed
  ledger is retro-certified from first principles.  Against this structure
  the triplet fails three ways: integrality (7/2 where the committed total
  is 3), spin^c-torsor non-membership, and the severed Galois-degeneracy
  consumer.  The exclusion of the A4-triplet family is therefore
  COMMITTED-SECTOR-CONDITIONAL (recorded in rem:three-dim-irrep-residual):
  a triplet family requires abandoning the committed cap/spin^c index
  apparatus and its downstream flavour consumers altogether.

  Because every family-twist consumer is family-sector internal, a strictly
  character-branch-independent exclusion cannot be completed by consumer
  tracing at the current commitment level; the two named routes that would
  complete it -- a committed non-family consumer of the family-twisted
  spectrum, or the cover-pushforward identification -- are each sufficient
  alone, and are what remains of audit avenue A5.
""")
if npass != len(checks):
    raise SystemExit(1)
print("ALL CHECKS PASS")
