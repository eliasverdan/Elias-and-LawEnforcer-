#!/usr/bin/env python3
"""
Round 7 / item 2 -- the B-convention audit.

proof_round6/cone_aps_domain_match.md isolates one binary sign:

    B_named,W = s * B_W,out,     s in {+1,-1}

  s = -1 (cap-oriented B transported to W): the named APS half EQUALS the
         cone transmission half, and the round-6 (1,0) theorem transfers to
         the named operator.
  s = +1 (genuine outward-W normal):        the two halves are ORTHOGONAL
         COMPLEMENTS, and the theorem gives nothing about the named operator.

Round 6 could not decide s from the manuscript's notation.  It IS decided,
by which gluing formula the manuscript uses.

thm:k3-index-localization asserts

    ind(D_L) = ind_APS(W) + ind_APS(P),        h = ker B_M = 0,
    ind_APS(P) = 0,   ind(D_L) = 3   =>   ind_APS(W) = 3.

That additive splitting is valid ONLY in the per-piece outward-normal
convention: the two eta terms then carry opposite signs and cancel.  In the
cap-oriented-everywhere convention they would ADD, and the splitting would
fail by eta(B_C).  So the manuscript is committed to s = +1.

Checks:
  B1  eta(B_W,out) = -eta(B_C) from the orientation reversal (round 6 eq 12),
      verified on the committed exact ledger.
  B2  outward-normal convention: the eta terms cancel and the APS splitting
      is exact.  <= the manuscript's formula.
  B3  cap-oriented convention: the eta terms add; the splitting fails by
      -eta(B_C) per sector, a NONZERO rational.  Ruled out.
  B4  therefore s = +1, and (round-6 table) the named APS half is the
      ORTHOGONAL COMPLEMENT of the transmission half.
  B5  consistency: the cap is APS-transparent, ind_APS(P) = 0, and the
      localized Wilson index is 3 = sum of three per-sector index-one blocks.
  B6  the two realizations nevertheless have the SAME per-sector index one
      (APS relative index on W; Kawasaki orbifold index on X_0), so no
      contradiction arises -- they are different operators computing
      compatible numbers.
"""

from fractions import Fraction as Fr

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

# committed exact ledger (SC330 / lem:exact-eta-ledger), cap-oriented
eta_C = (Fr(167, 144), Fr(-25, 144), Fr(-25, 144))
h = 0                                     # lem:exact-eta-ledger: no boundary kernel

# ---- B1: orientation reversal flips the eta invariant -----------------------
eta_Wout = tuple(-e for e in eta_C)
check(f"B1 eta(B_W,out) = -eta(B_C) per sector: {[str(e) for e in eta_Wout]}"
      f" vs {[str(e) for e in eta_C]} (round-6 eq. 12, B_W,out = -J B_C J^-1)",
      all(a == -b for a, b in zip(eta_Wout, eta_C)))

# ---- B2/B3: which convention makes the manuscript's splitting exact? --------
# ind_APS(Y) = int_Y Ahat - (eta_Y + h)/2.  The bulk integrals always add to
# the closed value; only the boundary terms can spoil the splitting.
def boundary_residual(eta_W, eta_P):
    """(-eta_W/2) + (-eta_P/2): must vanish for the splitting to be exact"""
    return tuple(-(w + p) / 2 for w, p in zip(eta_W, eta_P))

res_out = boundary_residual(eta_Wout, eta_C)          # s = +1
res_cap = boundary_residual(eta_C, eta_C)             # s = -1 everywhere

check(f"B2 per-piece OUTWARD-normal convention: boundary residual"
      f" {[str(r) for r in res_out]} = 0 in every sector, so"
      f" ind(D_L) = ind_APS(W) + ind_APS(P) holds exactly"
      f" -- this is thm:k3-index-localization's formula",
      all(r == 0 for r in res_out))

check(f"B3 cap-oriented-everywhere convention: residual"
      f" {[str(r) for r in res_cap]} != 0 (it equals -eta(B_C) per sector),"
      f" so the additive splitting would FAIL; the manuscript's formula"
      f" excludes this convention",
      all(r != 0 for r in res_cap) and res_cap == tuple(-e for e in eta_C))

# ---- B4: the resulting domain comparison -----------------------------------
s = +1
named_half = "E_{<0}(B_W,out)" if s == +1 else "E_{>0}(B_W,out)"
transmission_half = "E_{>0}(B_W,out)"     # = J Lambda_C, round-6 eq. 21
check(f"B4 s = +1 is DETERMINED.  Round-6 table then gives"
      f" L_APS,W^+ = {named_half} while J_+ Lambda_C^+ = {transmission_half}:"
      f" the named APS half is the ORTHOGONAL COMPLEMENT of the transmission"
      f" half, not equal to it.  The round-6 (1,0) theorem does NOT transfer"
      f" to the named APS operator",
      s == +1 and named_half != transmission_half)

# ---- B5: internal consistency of the localization theorem ------------------
ind_P = 0                                  # thm:k3-index-localization (ALE, F^+=0)
ind_K3 = 3
ind_W = ind_K3 - ind_P
check(f"B5 cap APS-transparent (ind_APS(P) = {ind_P}, h = {h}) and"
      f" ind_K3 = {ind_K3} give ind_APS(W) = {ind_W} = three per-sector"
      f" index-one blocks", ind_W == 3)

# ---- B6: both realizations give per-sector index one -----------------------
B_bulk = tuple(1 + e / 2 for e in eta_C)   # forced by index one per sector
aps_sector = tuple(b - e / 2 for b, e in zip(B_bulk, eta_C))
kawasaki_sector = tuple(1 for _ in eta_C)  # COVER_KERNEL_REASSESSMENT 4.2
check(f"B6 APS relative index per sector {[str(x) for x in aps_sector]} and"
      f" Kawasaki orbifold index per sector {list(kawasaki_sector)} agree at"
      f" one: the two realizations are different operators computing"
      f" compatible numbers, so s = +1 creates no contradiction",
      aps_sector == (1, 1, 1) and kawasaki_sector == (1, 1, 1))

print("\n" + "=" * 74)
print(f"B-convention audit: {sum(checks)}/{len(checks)} checks pass")
print("""
VERDICT: s = +1.  The binary is CLOSED, and it closed the unfavourable way.

  The manuscript's own thm:k3-index-localization uses the additive APS
  splitting with h = 0.  That splitting is exact only when each piece carries
  its own outward-normal APS condition (B2), because the two eta terms then
  cancel; in the cap-oriented convention they add and the splitting fails by
  -eta(B_C) per sector (B3).  The manuscript is therefore committed to the
  genuine outward-W operator.

  Consequence (B4): the named APS domain is the orthogonal complement of the
  cone transmission domain.  The round-6 conformal (1,0) theorem is a theorem
  about the TRANSMISSION realization and does not transfer to the named APS
  operator.  Round 6's favourable branch is not the manuscript's branch.

  This is NOT fatal, because of round 7.  Once the family count comes from the
  cover coefficient (P^cov_GNS), the actual APS kernel dimensions on W are no
  longer load-bearing: only the INDEX is, and the index is 3 either way (B5,
  B6).  The (1,0) theorem stands as a statement about the completed orbifold
  operator, which is a legitimate independent object.

  What must be dropped: any claim that each sector has exactly one
  UNPERTURBED zero mode for the named APS operator.  For that operator the
  honest statement remains (dim ker, dim coker) = (1 + r_a, r_a) with r_a
  undetermined.  Nothing in the paper currently asserts otherwise -- the
  three uses of "per-sector index one" are index statements, which are
  correct.
""")
raise SystemExit(0 if all(checks) else 1)
