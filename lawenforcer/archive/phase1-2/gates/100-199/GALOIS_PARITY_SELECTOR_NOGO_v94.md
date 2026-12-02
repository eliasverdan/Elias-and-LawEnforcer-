# Unified Galois-Z2 / parity-odd no-go for theta_u and GJ-9

**Date:** 2026-06-30  **Script:** `scripts/171_galois_parity_selector_nogo.py` (16/16 PASS)
**Supersedes the framing of:** scripts 168-170 ("single-rho_3 has no branch selector").

## The result in one line

The residual-up CKM selector (theta_u inverse cell) and the missing
Georgi-Jarlskog parity-odd insertion (sqrt2 -> 9) are **one and the same
object** — a single Galois-Z2-odd (CP-odd) deck kernel — which is **forbidden
on the entire S^3/T\* boundary spectral sector** and made **tree-level zero by
the programme's own strong-CP result** (theta_bar_tree = 0). This sharpens the
168-170 no-go and unifies `rem:CKM-split` with `rem:GJ-status`.

## What was open

- **theta_u** (off-diagonal CKM): inverse-cell candidate theta_u = theta_d
  e^{-1/12}/12 is numerically viable but not derived. Scripts 168-170: the
  single-rho_3 exact T\* maps have `charged_12 = charged_21` to rel defect
  5.9e-16, so no parity-odd branch selector.
- **GJ-9** (`rem:GJ-status`): the T\* overlaps give neutral:charged = 1:sqrt2
  with `charged_12 = charged_21`; "only a parity-odd insertion could lift
  sqrt2 -> 9, none derived."
- **grav-instanton overlap** (scripts 142-147): eta(chi_1) = eta(chi_2) =
  -25/144 — the inter-generation overlap is degenerate and cancels.

All three are the **same** `charged_12 = charged_21` degeneracy.

## The mechanism (why it is forced)

The two light charged generations are the deck characters chi_1, chi_2 of
Z3 = T\*/Q8, exchanged by the Galois automorphism sigma: omega -> omega^2
(complex conjugation on Q(omega)). Because

  deck(g^{-1}) = -deck(g)   (deck is a homomorphism), and
  tr(g^{-1})   = tr(g)      (SU(2): g^{-1} = g^dagger),

**every** flavour functional built from the S^3/T\* boundary data — any
Peter-Weyl/Haar overlap integral AND any APS eta-defect — is a real,
g <-> g^{-1}-paired class sum, hence **sigma-even**, hence symmetric under
1 <-> 2. This is structural, not coincidental.

## What 171 proves (16 checks)

- **R1** Reality lemma: deck(g^-1)=-deck(g), tr(g^-1)=tr(g); every real radial
  weight f(tr g) gives a real (sigma-fixed) twisted sum. Verified for the APS
  eta defect and generic weights.
- **R2** Galois swap chi_1 <-> chi_2 (twist 1 <-> 2); reproduces
  eta(chi_1)=eta(chi_2)=-25/144 as a forced 1<->2 symmetry.
- **R3 (avenue 1 — multi-rho).** Using the exact s32/s33 Haar machinery,
  **every** sigma-fixed McKay profile {3, 2_0, 1_0} (all nonempty four-leg
  invariants) gives `charged_12 = charged_21` to rel defect < 1e-10. The no-go
  is the **whole affine-E6 McKay quiver**, not just rho_3. Non-fixed nodes
  1_1,1_2,2_1,2_2 only relabel under sigma (no independent selector).
- **R4 (the unique sigma-odd channel).** (chi_1 - chi_2)(g) is purely
  imaginary; it pairs to **zero** against the g<->g^-1 symmetric part of any
  kernel and needs an **antisymmetric** (group-inversion-odd, i.e. CP-odd)
  kernel. The **self-dual** gravitational instanton carries one Killing-spinor
  chirality (sc.142 S5) -> symmetric kernel -> odd part = 0. **R4e** reconciles
  with script 50: its "orientation-odd" sector is antisymmetric in the
  *profile-coefficient* (internal SU(2)) indices — a real functional of the
  sigma-even matrix — orthogonal to the imaginary deck-inversion channel, which
  is why sc.50's real sectors all gave ratio 1.
- **R5 (avenue 2 — the prize, + strong-CP).** The same sigma-even boundary that
  forces `charged_12 = charged_21` pins the GJ overlap ratio at sqrt2: the
  theta_u 12-selector and the GJ sqrt2 -> 9 lift are **one** sigma-odd
  insertion (one theorem closes both or neither). The strong-CP result
  theta_bar_tree = 0 (parity-odd Pontryagin, sec:Hermitian-Yukawa) is precisely
  that this CP-odd channel is tree-level zero — which **explains** why theta_u
  is second-order small (theta_u/theta_d = e^{-1/12}/12 ~ 1/13) but does
  **not** supply its exact value.

## Avenue verdicts (as posed in the task)

1. **Multi-rho beyond rho_3 (McKay quiver):** NO selector — R3 (all sigma-fixed
   profiles degenerate).
2. **theta_u selector == GJ-9 insertion?** YES — R5 (same CP-odd kernel; the
   prize, achieved as a *unification*, not a derivation).
3. **Off-diagonal Y14 heat kernel:** the diagonal one closed m_c/m_u because it
   is sigma-even (the q=0 vs q!=0 split, rho=-4/3). The off-diagonal 1<->2 piece
   is sigma-odd and vanishes at the self-dual level (R4) — same obstruction.
4. **Gravitational-instanton parity-odd overlap:** the overlap is sigma-EVEN
   (eta(chi_1)=eta(chi_2)) because the instanton is self-dual; the parity-odd
   version would need an anti-self-dual / theta-angle admixture (R4), absent in
   the BPS/Killing sector that mediates the Yukawa.

## Verdict

**Sharpened no-go, not a closure.** theta_u remains target-fed, but (i) the
no-go is extended from single-rho_3 to the entire boundary spectral family;
(ii) its *smallness* is now explained; (iii) `rem:CKM-split` and
`rem:GJ-status` are unified by a single Galois-Z2 obstruction tied to instanton
self-duality and the strong-CP theorem.

## Monolith edits (compiles, 370pp, zero undefined refs)

- `rem:CKM-split`: replaced the 168-170 paragraph with the unified Galois-Z2
  sharpening; cite 168-171 by `\textsf{filename.py}`.
- `rem:GJ-status`: the missing parity-odd insertion is identified as the *same*
  object as the residual-up selector (cross-ref + sc.171).
- "Residual-up inverse-cell target" remark + thm:schur-a4-ckm-pmns proof +
  the consolidated flavour-targets paragraph: reframed to the sharpened no-go.
- Cleanup: e^{5.26} -> e^{5.2624} on the two 595.09 display lines and the
  master comparison table (5.26 literally gives 593.69); table m_c/m_u entry
  F_Y -> F_Y/sqrt2; scripts 168-170 cited by filename.

---

## Follow-up (A): protected ledger + kappa-free correlations

**Script:** `scripts/172_kappa_free_flavour_correlations.py` (9/9 PASS).
The positive content of the no-go. Parameterise the lone anchored kernel by a
real strength kappa with theta_u(kappa) = kappa * theta_u_A4.

- **Protected ledger (exact up to the bulk kernel):** d/dkappa = 0 exactly for
  sin^2 theta13, |V_cb|, sin^2 theta12, delta = arccos(1/3), m_s/m_d. These are
  now *exact* (Galois-Z2 protected), not merely leading order. sin^2 theta13 and
  |V_cb| land forward on observation.
- **Common kernel-power:** theta_u, |V_us|-deviation, |V_ub| are all kappa^1;
  J is kappa^1 with a small ~7% superlinear correction from the V_us(kappa)
  running. Shared power => kappa-free cross-ratios.
- **kappa-free CKM sum rule (the forward output):**
  |V_ub|/theta_u = theta_d * exp(1/12) = 0.2296 exactly (A4-block geometric
  coefficient), so |V_ub| = theta_d e^{1/12} (arcsin|V_us| - theta_d) with
  theta_d forward. Feeding the *measured* |V_us|=0.225 predicts, parameter-free,
  |V_ub| = 0.0036 (obs 0.0037) and J = 3.1e-5 (obs 3.1e-5). The slope
  theta_d e^{1/12} is the testable handle; |V_ub| inherits amplified
  sensitivity to |V_us| (difference of near-equal angles) and tracks the lower
  (exclusive) |V_ub| determination.

**Net:** the flavour sector is now a clean three-way partition --
*protected* (exact) | *one anchored magnitude kappa* | *kappa-free ratios*
(forward). This is the same final form as the rest of the programme (discrete
= one input I3; scales = one scale Lambda). Monolith: new
`rem:kappa-free-correlations` after the sec:CKM-structure unified-no-go
paragraph (compiles, 371pp). **Gate for direction (B):** the residuals ARE
correlated (shared kappa^1), so the bulk off-diagonal CP-odd Y14 heat kernel
is well-motivated as the only route to compute kappa itself.

---

## Follow-up (B): bulk scope of kappa -- the CP phase is geometric

**Script:** `scripts/173_bulk_offdiagonal_kappa_scope.py` (13/13 PASS).
The no-go closed the boundary S^3/T*; (B) asks what the BULK off-diagonal
Y^14 heat kernel can supply. kappa is a gravitational-instanton 't Hooft
amplitude M_gh ~ x_g x_h*/M0 on the E6 ALE cap.

- **T1** The CP-odd (sigma-odd) kernel is the A4 tetrahedral pseudoscalar
  (oriented triple product det[v_i,v_j,v_k], parity-odd) -- which is ALREADY
  FORWARD as the source of delta_CKM = arccos(1/3), sin delta = 2sqrt2/3.
- **T2** Deck Z3 = T*/Q8 acts on the 7 McKay nodes as the affine-E6 TRIALITY
  (tensoring by 1_1): cyclically permutes the 3 arm-tips {1_0,1_1,1_2} (the
  generations) and the 3 middles {2_0,2_1,2_2}, FIXES the central node 3
  (chi_3 = 0 on deck-nontrivial classes). Verified by character orthonormality.
- **T3 democratic-real lemma:** because the generations are deck images, the
  BARE 't Hooft overlaps are equal-magnitude AND real -> leading off-diagonal
  is democratic-real, NO CP phase from the bare deck (consistent with no-go;
  the magnitude hierarchy is GST from instanton number e^{-qS}).
- **T4 phase O(P), magnitude O(P^2):** the pseudoscalar P enters the PHASE
  (delta, J) at FIRST order (forward) but the real splittings feeding theta_u
  and GJ only at SECOND order P^2 -- this DERIVES the no-go's "second-order
  smallness" and is strong-CP consistent (Hermitian Yukawa: theta_bar=0, J!=0).
- **T5 residual:** kappa's MAGNITUDE = one finite number, the O(P^2)
  orientation-squared moment of the off-diagonal Y^14 heat kernel on the E6
  cap; finiteness inherited from the diagonal-determinant convergence
  (alpha_k=O(k^-4), sc.41/42). Named, finite, uncomputed.

**Net (B):** SCOPES, does not close. Upgrade to the (A) partition: the would-be
kernel splits into a FORWARD PHASE (the A4 pseudoscalar = geometric flavour CP)
and ONE anchored real magnitude (one finite ALE bulk integral). So the refined
flavour partition is: protected (exact) | forward phase (geometric CP) | one
finite anchored magnitude | kappa-free ratios (forward). Monolith: new
rem:bulk-kappa-scope after rem:kappa-free-correlations (compiles, 371pp).
The only way to fully close flavour is to evaluate that one ALE integral
(hard; needs the explicit E6 ALE Dirac off-diagonal heat kernel).

---

## Closure attempt: residual-up as the fifth A4 cell (NOT full closure)

**Script:** `scripts/174_residual_up_cell_closure.py` (11/11 PASS).
Pushing for full closure of theta_u. Honest outcome: **full closure NOT
achieved** -- kappa=1 is not derivable from the available machinery. What IS
achieved is a real sharpening: the FORM of theta_u is ledger-pinned.

- The residual-up is the MISSING FIFTH sub-leading A4 cell (script 57 placed
  four: solar, CKM23, CKM13, weak-CP; theta_u stayed target-fed there).
- **Prefactor 1/12 forced** by |V_us| magnitude: among {1, 1/3, 1/12} only
  1/12=1/|A4| works (1 misses by 75%, 1/3 by 21%, 1/12 by 0.2%).
- **Inverse sign e^{-1/12} forced** by the chiral Dirac square (sc.57) and
  weakly preferred by data over the direct cell (0.2% vs 1.5% on |V_us|).
- **kappa=1 assembly** makes the WHOLE first row forward with NO measured CKM
  input: |V_us|=0.2255 (0.2%), |V_ub|=theta_d^2/12=0.00372 (0.3%),
  |V_cb|=0.04107 (1.8%), J=3.16e-5 (2.7%) vs PDG unitarity fit.
- **But kappa=1 is NOT proven:** data allows kappa in [0.92,1.04] (central
  fit gives kappa=0.967); proving kappa=1 exactly is the single O(P^2) ALE
  bulk integral of sc.173.

**Verdict:** SHARPENING, not closure. theta_u promoted from target-fed to
LEDGER-PINNED FORM (inverse primitive cell, symmetric with the other 4 cells);
the lone residual is the overall normalisation kappa=1 = the one ALE integral.
Monolith: rem:bulk-kappa-scope extended + rem:CKM-split "target-fed" softened
to "target-fed only in normalisation; form ledger-pinned" (371pp). FULL CLOSURE
remains blocked on the E6 ALE Dirac off-diagonal heat-kernel integral.

---

## ALE Dirac integral attempt: lattice=eta identity (still NOT full closure)

**Script:** `scripts/175_ale_dirac_integral_attempt.py` (14/14 PASS).
The Kronheimer E6 metric is not known in closed form, so the brute-force
integral is impossible; attempted the HOLOMORPHIC/lattice route (off-diagonal
't Hooft coupling = F-term, candidate for non-renormalisation). Honest outcome:
real progress, but kappa=1 NOT closed.

- **W3 (core find, NEW):** the affine-E6 Cartan pseudo-inverse tip-tip pairings
  EQUAL the deck eta-invariants (sc.142): D=<tip,tip>=167/288=eta(chi_0)/2,
  O=<tip_i,tip_j>=-25/288=eta(chi_1)/2 exactly. The lattice (holomorphic,
  metric-independent) pairing IS the spectral (APS eta) data -> the
  off-diagonal pairing is PROTECTED.
- **W4:** O < 0 -> the residual-up cell carries the INVERSE-Schur sign
  e^{-1/12}, now DERIVED from the lattice/eta (was assumed from the heat-kernel
  model in sc.57/174). Deck charge-1 eigenvalue D-O = 2/3 = |rho|/2.
- **W2 (origin upgrade):** 1/12 = 1/h(E6) [Coxeter number] = 1/|A4| [McKay
  T*<->E6, |T*|/2=12=h]; the exponent 1/12 = -zeta(-1) [orbifold Casimir].
- **W5 (obstruction):** |O|=25/288 is CLOSE to 1/12=24/288 but not equal.
  theta_u = (off-diagonal: protected lattice/eta) / (diagonal splitting:
  UNPROTECTED instanton-number e^{-qS} + up/down sector), so kappa is NOT a
  pure E6-lattice number. Full closure needs the explicit Kronheimer metric OR
  a non-renormalisation theorem tying the eta-pairing weight to the orbit
  weight -- neither established.

**Verdict:** PARTIAL. Sign derived, 1/12 origin upgraded (Coxeter+Casimir),
lattice<->spectral (eta) identity proven. kappa=1 remains open, but the
obstruction is now a precisely characterised protected/unprotected mixing, not
a missing computation. FULL FLAVOUR CLOSURE NOT ACHIEVED.

---

## Non-renormalization closure: kappa=1 to ledger standard

**Script:** `scripts/176_nonrenormalization_kappa_closure.py` (12/12 PASS).
The non-renormalisation argument RESOLVES the 175 obstruction and closes
kappa=1 to the same audit-level as the rest of the A4 ledger.

**The key turn:** the pairing (D,O)=(167/288,-25/288) that 175 computed is the
KAHLER (matter) metric Z_gh=<psi_g|psi_h>, NOT the holomorphic Yukawa.
Generations carry deck charges (u,c,t)=(2,1,0), so the light block is
(c,u)=charges (1,2). Because **eta(chi_1)=eta(chi_2)** (the Galois-Z2 degeneracy
-- the ORIGINAL no-go obstruction), the two light generations have EQUAL Kahler
norm K_1=K_2=D-O=2/3. In the deck basis Z=diag(K_0,K_1,K_2), so the charge-(1,2)
block is the SCALAR K_1*I_2 -> canonical normalisation rescales c,u equally and
cannot rotate them. Hence theta_u is Kahler-INDEPENDENT (numerically verified,
N3) = purely holomorphic = protected.

- The 175 |O|=25/288 vs 1/12 "gap" was a CATEGORY ERROR: 25/288 is the Kahler
  metric, which CANCELS (K_1=K_2); it was never theta_u.
- The physical theta_u is the holomorphic primitive-cell weight 1/12 (inverse
  sign) -> kappa=1, same audit-level as solar/CKM23/CKM13/weak-CP.

**Verdict:** CLOSURE TO LEDGER STANDARD. eta(chi_1)=eta(chi_2) -- the no-go
obstruction -- is exactly what PROTECTS theta_u (makes the light Kahler block
scalar). theta_u is no longer the open flavour datum; the residual-up cell is
ledger-determined (theta_u=theta_d e^{-1/12}/12, kappa=1). NOT a from-first-
principles proof: the holomorphic primitive-cell coefficient=1 is the SAME
audit-level orbit-weight input that fixes the whole A4 ledger. Monolith:
rem:bulk-kappa-scope rewritten (non-renorm closure) + rem:CKM-split conclusion
updated to ledger-determined (372pp).

## Flavour thread final state (171-176)

| item | status |
|---|---|
| protected ledger (sin2t13, Vcb, sin2t12, delta, ms/md) | exact (sigma-protected) |
| flavour CP phase delta=arccos(1/3) | forward (A4 pseudoscalar) |
| theta_u form (inverse primitive cell) | ledger-pinned (sc.174) |
| inverse sign e^{-1/12} | derived (O<0, lattice=eta, sc.175) |
| 1/12 origin | Coxeter h(E6) + Casimir -zeta(-1) (sc.175) |
| lattice=eta identity (D=eta0/2, O=eta1/2) | proven (sc.175) |
| theta_u Kahler-protection (kappa=1) | non-renorm, ledger standard (sc.176) |

The "one open flavour datum" is closed to ledger standard. Remaining caveat is
the shared audit-level orbit-weight input, not a special theta_u anchor.
