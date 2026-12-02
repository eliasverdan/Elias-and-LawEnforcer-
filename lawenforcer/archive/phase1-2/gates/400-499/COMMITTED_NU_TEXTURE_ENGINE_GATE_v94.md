# The committed nu textures on the exact-spectrum engine: forward wins verified, solar-flavour tension established (v94)

**Gate 401 - 2026-07-31**
**Certificate:** `scripts/401_committed_texture_nu_engine.py` (9/9; numpy only)
**Addresses:** attack 2 of the 2026-07-31 reassessment -- the committed
nu sector (eq:MR-texture, eq:mD-texture, eq:light-nu-matrix,
eq:nu-instanton-overlap-scaling) evaluated on realised spectra.

## Engine-confirmed (the committed forward wins)

- The displayed textures reproduce eq:light-nu-matrix EXACTLY (isolated
  e-state X = a^2/M_ee; (mu,tau) pseudo-Dirac block P = bc/M), with the
  generation assignment exhibited (basis bookkeeping closed).
- IO branch: pair/iso = O(1/eps) ~ 67 at eps = e^{-4.2}.
- Script 139's angle arithmetic verified under its own labeling
  (nu_3 = (mu-tau)/sqrt2): sin^2(th23) = 0.489 (committed 0.475 with
  the full A4 row correction), sin^2(th13) = 0.0220 exactly (the
  right-convention reactor relation, g.385/386).
- The pseudo-Dirac degeneracy is exact at leading order (the ~1.5%
  solar lifting is a committed sub-leading input, not derived -- as the
  text itself states).

## The NEW finding: a two-part solar-sector tension (flagged for author adjudication)

1. **A labeling clash between committed sites.**  The quoted forward
   angles presuppose nu_3 = pair-.  Under the standard mass-ordering
   convention -- forced by the committed spectrum (pair >> iso) and the
   committed identification "pseudo-Dirac pair = solar doublet" -- the
   SAME spectrum gives sin^2(th23) = 1.000 and |U_e3|^2 = 0.956: the
   two committed sites (the eq:nu-pair-iso-ratio proposition and the
   sc.139 PMNS paragraph) use incompatible labelings.
2. **An O(20x) flavour inversion at the committed tree reading.**  The
   solar doublet's e-content is 0.044 vs the observed 0.978, and nu_3
   carries 0.956 vs the observed 0.022.  A 12,000-draw correction scan
   (all channels, |delta| up to 0.3 P, joint criterion e-content >= 0.9
   AND Dm2-ratio in [0.01, 0.1]) finds ZERO viable repairs.  The only
   repair is near-degeneracy X ~ P (within a few %), i.e.
   M_taumu/M_ee ~ 1/eps ~ 67 -- precisely the "compensating Majorana
   hierarchy" the committed flat-profile tree reading (ratio 1 exact;
   eps^{+-3} branch excluded) FORBIDS.

## Resolution branches (author decision required; NOT propagated unilaterally)

(i) commit the Majorana-hierarchy branch (withdrawing flat-profile
exactness and revising the IO-ordering argument's current form);
(ii) commit an O(1) A4 solar block with a derivation (contradicting its
current sub-leading label); (iii) carry the tension as a named open
item beside the theta23/theta13 wins.  Until adjudicated, the
theta23/theta13-relation/IO statements stand (they are labeling-
internal), but "the solar sector remains data-anchored" understates
the situation and the monolith text has NOT been edited by this gate.
