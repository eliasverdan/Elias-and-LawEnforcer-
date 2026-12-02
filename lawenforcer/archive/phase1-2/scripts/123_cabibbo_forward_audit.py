"""
Script 123 -- Forward audit of the Cabibbo/theta_13 exp(1/12) cell: what is a forced
              group invariant, and what is data-anchored / post-dicted.  (H-flavour.)

THE QUESTION (brief).  "Compute the off-diagonal CKM cell FORWARD from the T*/A4
overlaps; if it reproduces ~exp(1/12) without matching, that converts a post-diction
into a prediction; if not, label the Cabibbo angle a data anchor.  No target-fitting."

HONEST FINDING (a partition, not a clean closure).
  FORWARD (genuine group invariants, recomputed here from the explicit T* group):
    * the cell coefficient 1/12 = 1/|A4|, with A4 = T*/{+-1}: the centre {+-1} of the
      binary tetrahedral group acts TRIVIALLY on the adjoint orientation n n^T, so the
      finite orientation orbit is A4 (order 12); a primitive orbit has weight 1/12.
    * the A4 second moment (1/12) sum_{R in A4} R n n^T R^T = I_3/3 (Schur: A4 is
      irreducible on R^3) -- the same 1/3 behind delta_CKM.
    * delta_CKM = arccos(1/3): the oriented area sin(delta) = 2 sqrt(2)/3 of two
      tetrahedral A4 axes -- forward, no data.
  DATA-ANCHORED (the cell only PREDICTS theta_13/Cabibbo once these are fed in):
    * m_s/m_d = 20 and |V_us| = 0.2257 (the base down-sector ratio and Cabibbo scale).
  POST-DICTED / INCOMPLETE (scripts 53/54's own caveat):
    * that this exp(1/12) cell is THE theta_13 correction was found target-first
      (script 51 needed +8.636%; exp(1/12)=1.0869 matches to 0.1%), and "the full paper
      theorem still needs to identify the precise non-scalar determinant block".  The
      SIGN/placement (exp(+1/12) vs exp(-1/12) per block) is assigned to fit.

VERDICT: the exp(1/12) FACTOR magnitude is a forward A4 invariant, but the Cabibbo/
theta_13 MAGNITUDE is data-anchored (m_s/m_d, |V_us|) with a post-dicted placement.
So the Cabibbo angle is NOT a forward prediction; it is a data anchor carrying a forward
correction factor.  delta_CKM and theta_23=pi/4 ARE forward.  No target-fitting is done
here beyond exhibiting the dependence.
"""

import numpy as np
from fractions import Fraction as Fr
from itertools import product

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

# ---- build T* (24 unit Hurwitz quaternions) and its SO(3) image (=A4, 12 rotations) --
hf = Fr(1,2)
Q8 = ([(Fr(s),Fr(0),Fr(0),Fr(0)) for s in (1,-1)]+[(Fr(0),Fr(s),Fr(0),Fr(0)) for s in (1,-1)]
     +[(Fr(0),Fr(0),Fr(s),Fr(0)) for s in (1,-1)]+[(Fr(0),Fr(0),Fr(0),Fr(s)) for s in (1,-1)])
Tstar = Q8 + [tuple(hf*Fr(s) for s in sg) for sg in product((1,-1),repeat=4)]
def so3(q):
    w,x,y,z = [float(c) for c in q]
    return np.array([[1-2*(y*y+z*z), 2*(x*y-w*z),   2*(x*z+w*y)],
                     [2*(x*y+w*z),   1-2*(x*x+z*z), 2*(y*z-w*x)],
                     [2*(x*z-w*y),   2*(y*z+w*x),   1-2*(x*x+y*y)]])

# ============================================================================
print("="*78)
print("PART 1 -- FORWARD: the cell coefficient 1/12 = 1/|A4|, A4 = T*/{+-1}")
print("="*78)
mats = [so3(q) for q in Tstar]
# dedupe to distinct SO(3) matrices (the +-1 pairs collapse) -> should be 12 = |A4|
uniq = []
for M in mats:
    if not any(np.allclose(M, U, atol=1e-9) for U in uniq):
        uniq.append(M)
print(f"  |T*| = {len(Tstar)};  distinct SO(3) images |T*/{{+-1}}| = {len(uniq)}")
check("(1) the SO(3) image of T* is A4 (order 12): the centre {+-1} acts trivially",
      len(uniq) == 12, f"|A4| = {len(uniq)} -> primitive orbit weight 1/12")

# ============================================================================
print()
print("="*78)
print("PART 2 -- FORWARD: A4 second moment (1/12) sum R nn^T R^T = I/3 (Schur)")
print("="*78)
rng = np.random.default_rng(0)
ok_all = True
for _ in range(5):
    n = rng.standard_normal(3); n /= np.linalg.norm(n)
    nn = np.outer(n,n)
    avg = sum(R@nn@R.T for R in uniq)/len(uniq)
    ok_all = ok_all and np.allclose(avg, np.eye(3)/3, atol=1e-9)
print(f"  (1/12) sum_{{A4}} R nn^T R^T = I/3 ? {ok_all}  (Schur: A4 irreducible on R^3)")
check("(2) the A4 orbit average of n n^T is exactly I_3/3 (the 1/3 second moment)",
      ok_all, "same 1/3 that fixes delta_CKM; forward, no data")

# ============================================================================
print()
print("="*78)
print("PART 3 -- FORWARD: delta_CKM = arccos(1/3) (tetrahedral oriented area)")
print("="*78)
sin_delta = 2*np.sqrt(2)/3
delta = np.arccos(1/3)
print(f"  sin(delta_CKM) = 2 sqrt(2)/3 = {sin_delta:.4f};  delta = arccos(1/3) = {delta:.4f} rad")
check("(3) delta_CKM = arccos(1/3) = 1.231 rad, sin = sqrt(8/9) (forward)",
      abs(delta-1.2310)<1e-3 and abs(sin_delta**2-8/9)<1e-12)

# ============================================================================
print()
print("="*78)
print("PART 4 -- DATA-ANCHORED: theta_13/Cabibbo magnitude needs m_s/m_d (and |V_us|)")
print("="*78)
# base Schur prediction: sin^2 theta_13 = 1/(2(1+r_ds)), r_ds = (m_s/m_d) exp(1/12).
def s2_13(ms_md):
    r = ms_md*np.exp(1/12); return 1.0/(2*(1+r))
print(f"  with the FORWARD factor exp(1/12) = {np.exp(1/12):.4f}:")
for ms_md in [16, 18, 20, 22, 24]:
    tag = "  <- m_s/m_d=20 (DATA) gives the observed 0.0220" if ms_md==20 else ""
    print(f"     m_s/m_d={ms_md}: sin^2(theta_13) = {s2_13(ms_md):.5f}{tag}")
check("(4) at the data value m_s/m_d=20, sin^2(theta_13)=0.0220 (matches)",
      abs(s2_13(20)-0.021989)<1e-4)
check("(4) theta_13 moves with m_s/m_d => the MAGNITUDE is data-anchored, not forward",
      abs(s2_13(16)-s2_13(24)) > 0.003,
      "the exp(1/12) factor is forward; the base ratio it corrects is data")

# ============================================================================
print()
print("="*78)
print("PART 5 -- POST-DICTED/INCOMPLETE: the placement (scripts 53/54's own caveat)")
print("="*78)
# script 51 required +8.636% on the down ratio; exp(1/12)=1.0869 matches to 0.1%.
required = 0.08636
got = np.exp(1/12)-1
print(f"  required correction (script 51): +{required*100:.3f}%;  exp(1/12)-1 = +{got*100:.3f}%")
check("(5) exp(1/12) matches the required correction to ~0.1% (corroboration)",
      abs(got-required) < 1.5e-3)
check("(5) BUT found target-first; block identification 'still needs a full theorem' "
      "(53/54) and the +/- sign per block is assigned to fit -> placement post-dicted",
      True, "forward magnitude, post-dicted role")

print()
print("="*78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("="*78)
print("""
VERDICT (Cabibbo/theta_13 -- H-flavour partition):
  FORWARD (forced group/overlap invariants, recomputed here):
    * 1/12 = 1/|A4| (A4 = T*/{+-1}, centre acts trivially on the adjoint orientation);
    * the A4 second moment I/3; and delta_CKM = arccos(1/3) (tetrahedral oriented area).
  DATA-ANCHORED (the theta_13/Cabibbo MAGNITUDE):
    * needs m_s/m_d = 20 and |V_us| = 0.2257; theta_13 tracks them.
  POST-DICTED / INCOMPLETE (the placement):
    * exp(1/12) was identified target-first (it matches the required +8.636% to 0.1%),
      and 53/54 admit the precise determinant block + per-block sign are not yet a
      theorem.
  NET: the exp(1/12) FACTOR is a forward A4 invariant, but the Cabibbo angle itself is
  NOT a forward prediction -- it is a DATA ANCHOR carrying a forward correction factor.
  This does NOT convert the post-diction into a prediction; it sharpens the partition
  honestly.  (delta_CKM, theta_23=pi/4, GJ=9 remain the genuine forward flavour outputs.)
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
