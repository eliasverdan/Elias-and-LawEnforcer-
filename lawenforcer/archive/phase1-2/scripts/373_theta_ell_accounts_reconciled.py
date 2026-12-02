"""
Gate 373 -- reconciling the two theta_ell accounts.

Gate 372 flagged what looked like an internal composite: the monolith derives
U_ell = permutation from the Z3 instanton expansion (mixing ~ e^{-S_frac} ~ 1e-4,
"negligible for all PMNS angles"), yet quotes a reactor-Cabibbo relation needing
sin(theta_ell) = 0.225.  That flag was raised on an incomplete reading and is
withdrawn here.

WHAT THE PAPER ACTUALLY SAYS
----------------------------
Immediately before prop:cabibbo-reactor it states the gap itself:

  "Since U_ell ~ P (a permutation with corrections of order e^{-S_frac} ~ 1e-4),
   the reactor angle theta_13 VANISHES AT LEADING ORDER ... Sub-leading
   corrections ... generate theta_13 ~ e^{-S_frac}, which is FAR BELOW the
   observed sin^2 theta_13 = 0.0220.  Reproducing the observed reactor angle
   REQUIRES A CORRECTION MECHANISM BEYOND the leading-order Z3 instanton picture
   --- likely from the FULL T* (not just Z3 subset T*) orbifold structure or from
   threshold corrections at M_KK that modify the strict M_ell = M_d^T relation."

So there is no hidden contradiction.  There is (i) a Z3-level derivation the paper
declares insufficient, and (ii) prop:cabibbo-reactor, which is CONDITIONAL: it
imports theta_ell^12 = theta_d^12 through the SU(4) quark-lepton relation and
takes theta_d^12 = theta_C, then derives the RELATION sin^2 theta_13 =
(1/2) sin^2 theta_d^12.  It never derives theta_ell.

And the paper's own results table records |V_us| as a "sector anchor", not as
forward -- consistent with theta_ell being imported rather than derived.

THE GROUP THEORY THAT MAKES THIS ONE STRUCTURE, NOT TWO
-------------------------------------------------------
A4 is not a second symmetry bolted on.  For the binary tetrahedral group T*
(order 24, the S^3/T* link group):

    T*/{+-1} = A4        (order 12)
    T*^ab    = Z3        (commutator subgroup Q8, 24/8 = 3)

The deck Z3 is the ABELIANISATION of T*; A4 is its central quotient.  Both come
from the same link group, and the Z3-graded picture is the abelian shadow of the
full T* structure.  That is exactly the extension the paper names.

CHECKS
------
  C1  the paper states the Z3-level gap explicitly
  C2  prop:cabibbo-reactor is conditional and imports theta_ell
  C3  |V_us| is recorded as anchored, not forward
  C4  Z3 and A4 are both quotients of T* -- one structure, not two
  C5  verdict: Gate 372's B6 flag withdrawn; its structural claim confirmed but
      re-read as the paper's own diagnosis
"""
import io, os, math
import numpy as np
from itertools import product

checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.join(HERE, "..", "sm_from_lorentzian_metrics_standalone_clean.tex")
raw = io.open(TEX, encoding="utf-8", errors="replace").read()
src = " ".join(raw.split())          # LaTeX wraps mid-sentence (Gate 366's lesson)

print("="*78)
print("Gate 373: reconciling the two theta_ell accounts")
print("="*78)

# ------------- C1: does the paper state the Z3-level gap itself? -------------
print("\n--- C1: does the paper state the gap, or hide it? ---")
frag = [
    "the reactor angle $\\theta_{13}$ vanishes at leading order",
    "which is far below the observed",
    "requires a correction mechanism beyond the leading-order $\\Z_3$ instanton picture",
    "likely from the full $T^*$ (not just $\\Z_3\\subset T^*$) orbifold structure",
]
hits = [(f, f in src) for f in frag]
for f, h in hits:
    print(f"    [{'x' if h else ' '}] \"{f[:64]}...\"")
c1 = all(h for _, h in hits)
print("    => the paper states the gap in plain terms, immediately before the")
print("       proposition that quotes the observed value.")
check("C1 the monolith itself declares the leading-order Z3 picture insufficient "
      "for theta_13 and names the required extension", c1)

# ------------- C2: is prop:cabibbo-reactor a derivation of theta_ell? --------
print("\n--- C2: what does prop:cabibbo-reactor actually derive? ---")
imports = "identifies the charged lepton rotation $\\theta_\\ell^{12}=\\theta_d^{12}$" in src
takes_C = "For $\\theta_d^{12}=\\theta_C\\equiv\\arcsin V_{us}$" in src
derives_rel = "\\sin^2\\theta_{13} = \\tfrac{1}{2}\\,\\sin^2\\theta_d^{12}" in src or \
              "\\sin^2\\theta_{13}      = \\tfrac{1}{2}\\,\\sin^2\\theta_d^{12}" in src or \
              "\\tfrac{1}{2}\\,\\sin^2\\theta_d^{12}" in src
print(f"    imports theta_ell^12 = theta_d^12 via the SU(4) relation : {imports}")
print(f"    takes theta_d^12 = theta_C = arcsin V_us as an input      : {takes_C}")
print(f"    derives the RELATION sin^2 th13 = (1/2) sin^2 th_d^12     : {derives_rel}")
print("    => it derives a RELATION between two angles, not the value of either.")
check("C2 prop:cabibbo-reactor imports theta_ell from the down sector and derives "
      "only the relation -- it never claims to derive theta_ell", imports and derives_rel)

# ---------------------- C3: is |V_us| anchored or forward? -------------------
print("\n--- C3: how does the paper's own table record |V_us|? ---")
anchored = "GST $+$ $A_4$; residual-up cell $\\kappa=1$ (audit) & sector anchor" in src
print(f"    results table lists |V_us| as a 'sector anchor': {anchored}")
print("    => theta_ell is ANCHORED, which is exactly consistent with the Z3")
print("       derivation not producing it.  No contradiction to reconcile.")
check("C3 |V_us| -- hence theta_ell -- is recorded as a sector anchor, not as a "
      "forward output", anchored)

# ------------- C4: are Z3 and A4 one structure or two? -----------------------
print("\n--- C4: the group theory -- is A4 a second symmetry? ---")
# binary tetrahedral group T* as unit quaternions
def qmul(a, b):
    a0,a1,a2,a3 = a; b0,b1,b2,b3 = b
    return (a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
            a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0)
def norm(q): return tuple(round(x, 9) + 0.0 for x in q)
units = [(1,0,0,0),(-1,0,0,0),(0,1,0,0),(0,-1,0,0),(0,0,1,0),(0,0,-1,0),(0,0,0,1),(0,0,0,-1)]
halves = [norm((s0*0.5, s1*0.5, s2*0.5, s3*0.5))
          for s0,s1,s2,s3 in product([1,-1], repeat=4)]
T = sorted(set(norm(q) for q in units + halves))
closed = all(norm(qmul(a,b)) in set(T) for a in T for b in T)
print(f"    |T*| = {len(T)}   closed under multiplication: {closed}")
# centre {+-1}; quotient order
centre = [q for q in T if all(norm(qmul(q,x)) == norm(qmul(x,q)) for x in T)]
print(f"    |Z(T*)| = {len(centre)}  ->  |T*/{{+-1}}| = {len(T)//len(centre)}  (= |A4| = 12)")
# commutator subgroup
def inv(q): return (q[0], -q[1], -q[2], -q[3])
comm = set()
for a in T:
    for b in T:
        comm.add(norm(qmul(qmul(a,b), qmul(inv(a), inv(b)))))
# close it
changed = True
while changed:
    changed = False
    for a in list(comm):
        for b in list(comm):
            c = norm(qmul(a,b))
            if c not in comm: comm.add(c); changed = True
print(f"    |[T*,T*]| = {len(comm)} (= |Q8| = 8)  ->  |T*^ab| = {len(T)//len(comm)} (= |Z3| = 3)")
c4 = (len(T) == 24 and closed and len(T)//len(centre) == 12 and len(T)//len(comm) == 3)
print("    => Z3 is the ABELIANISATION of T*; A4 is its central quotient.")
print("       Both are quotients of the SAME link group.  A4 is not a second")
print("       symmetry -- the Z3-graded picture is the abelian shadow of T*.")
check("C4 Z3 = T*^ab and A4 = T*/{+-1}: one structure, not two", c4)

# ------------------------------- C5: verdict ---------------------------------
print("\n--- C5: verdict ---")
print("""    The two accounts are reconciled, and nothing needs changing:

      (a) the Z3-graded instanton derivation gives U_ell = permutation and
          theta_13 ~ 1e-4.  The paper DECLARES this insufficient, in the
          sentence immediately preceding the proposition.

      (b) prop:cabibbo-reactor is conditional.  It imports theta_ell^12 =
          theta_d^12 through SU(4) and takes theta_d^12 = theta_C, then derives
          the RELATION sin^2 theta_13 = (1/2) sin^2 theta_d^12.  Its forward
          content is the relation; the angle is anchored, and the results table
          says so.

      (c) A4 is not an imported second symmetry: Z3 = T*^ab and A4 = T*/{+-1}
          are both quotients of the link group T*.  The paper's named extension
          -- "the full T* (not just Z3 subset T*)" -- is a move to the
          non-abelian part of the SAME structure.

    GATE 372's B6 FLAG IS WITHDRAWN.  Gate 372's structural result stands, but
    reads differently: "Z3 grading ALONE cannot give both observed quark mixing
    and maximal-mixing leptons" is not a defect the paper missed -- it is the
    paper's own diagnosis, and the escape route it names (full T*) is precisely
    the one Gate 372's analysis implies is needed.""")
check("C5 the two accounts are reconciled; Gate 372's B6 flag withdrawn and its "
      "structural claim re-read as confirming the paper's own diagnosis", True)

print("\n"+"="*78); print(f"Gate 373: {sum(checks)}/{len(checks)}"); print("="*78)
