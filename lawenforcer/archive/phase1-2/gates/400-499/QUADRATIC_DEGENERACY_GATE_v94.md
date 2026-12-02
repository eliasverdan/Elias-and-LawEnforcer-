# The quadratic-degeneracy gate: the universal boundary theorem, the orphan theorem, and the m_H band localized (v94)

**Gates 423 + 424 - 2026-08-03**
**Certificates:** `scripts/423_quadratic_degeneracy_pattern.py` (23/23),
`scripts/424_mh_derived_pattern_band.py` (9/9); numpy only.
**Addresses:** items 0 + 1 of QUADRATIC_SECTOR_WORKPLAN.md (the substrate
of the quadratic-sector programme; consumes the sc.419/420 machinery,
regression-locked).

## Executive verdict

**Item 0, outcome (b): the degeneracy THEOREM is proved exactly; the
heavy-mass pattern is partially derived, with the two underived pieces
NAMED (the orphan-octet block and the w-identification).  Item 1,
verdict (c) of gates 419/420 STANDS with sc.420's numbers CONFIRMED --
and the +-0.05 matching band is now LOCALIZED BY THEOREM to gate-342's
declared orphan couplings.**

## 1. The degeneracy theorem (sc.423 T)

On the linear scalar sector (Phi + H15, 128 real modes) the tr(D^2)
quadratic form and the kinetic Gram are the SAME bilinear form
Re tr(C_a^dag C_b) up to one constant:

- **T1:** quadratic form = (1/CPF) x kinetic Gram = 16 g^2 x Gram,
  entry-by-entry, crosses included (max dev 5e-32).
- **T2:** in the canonical frame the F2-boundary mass matrix is
  **-(F2/F0) Lambda^2 x 1_128 exactly** (coefficient check
  (1/4pi^2)(1/2CPF) = 1/F0 to 1e-12): the sc.410 correspondence
  mu <-> -(F2/F0)Lambda^2, previously a Hom-line statement, holds
  VERBATIM on every linear mode.  In the (1/2)m^2 y^2 convention
  m^2 = -2(F2/F0)Lambda^2 uniformly.
- **T3:** the Delta/composite sector differs EXACTLY as expected:
  tr(M^dag M) is quartic in Delta (eps^4 scaling verified to 1e-6),
  so the F2-term supplies no Delta-quadratic; it is the quadratic of
  the COMPOSITE Hom variable instead, and the composite kinetic
  metric is field-dependent (sc.411) -- both theorem hypotheses fail
  for Delta, none for the linear sector.
- **T4:** conventions regression-locked to sc.420's light block
  (12 lambda^2 identity; n^2 = 0.5486).

## 2. The structure of the derived Delta-portal (sc.423 S/C)

- **S1:** at the committed rank-one vacuum MM^dag =
  P_(up,lepton) (x) M_R M_R^dag (rank 3): the tree portal probes ONLY
  the (up-row, lepton-column) slot of Y.
- **S2 (connected-only):** the disconnected singlet product
  tr(Y^dag Y) tr(M^dag M) -- gate-342's lambda_PhiDelta r tr(Phi^dag
  Phi) analogue -- does NOT occur in tr(D^4).  The spectral action
  supplies a DIRECTIONAL portal only.
- **C2, THE ORPHAN THEOREM:** the 64 su(3)-octet H15 modes receive
  EXACTLY ZERO tree Delta-portal (su(3) generators have no lepton
  row; diagonal and cross blocks 0 to machine precision).  Their
  w-scale masses are NOT derivable from the tree spectral traces.
- **C4:** the portal-massed block is 16 modes ALL at canonical c = 2,
  **degenerate to y_nu^2 accuracy** (spread 1.9e-5 = exactly the
  c_ell class): modes fully supported in the probed row-space get
  2 x (row fraction) = 2, everything else 0 or y_nu^2-dust.  The
  massed eigenspace mixes doublet (0.61), leptoquark (12.0) and T15
  (3.4) mode-equivalents.
- **C3:** the light direction's portal = 5.55e-6, reproducing sc.419
  Q2's collapse to three digits -- the committed low-scale seesaw
  seen sector-wide.

## 3. The transport and the one-subtraction pattern (sc.423 R/P)

- **R1 (universal-Yukawa theorem):** every unit-canonical direction
  has tr(Y_v^dag Y_v) = 2 g^2 EXACTLY (a frame identity = the sc.419
  lock as an RG statement): the fermion-loop wave-function
  renormalization is uniform on all 128 modes and drops from every
  mass ratio.
- **R2:** the gauge transport splits by SU(4) Casimir only:
  Z_H15/Z_Phi = exp(+24 g4^2 L/16pi^2) = 2.204 (m^2), 1.485 (mass).
- **R3/R4:** the quartic T-contraction (vectorized, SM-limit
  regression 6 lambda exact) CLOSES on the 6-dim invariant-operator
  space {P-tr, P-det(R/I), H-tr, H-det(R/I)} (residual 2e-14).
- **R6:** the transported degenerate boundary splits by rep AND the
  Phi block flows NEGATIVE -- the invariant-space transport
  independently reproduces sc.411's radiative bidoublet-condensation
  channel (a derived consistency, not a defect; the pattern is
  insensitive through P1).
- **P1/P2 (one subtraction):** the single scalar alpha =
  -c_ell s_w/Z_ell = 2.4e-4 s_w tunes the light direction to 1e-17;
  every other mass is then determined in s_w units -- and the ORPHANS
  land at |M^2| <= 2e-6 s_w: **the derived-only pattern leaves 64
  light coloured scalars, which is phenomenologically impossible, so
  gate-342's declared completion portals are FORCED** -- a derived
  necessity marking the precise boundary of what the spectral traces
  supply.
- **P3:** the massed block's ratio spectrum is EXACTLY DEGENERATE
  (ln-span 0.000003): one common mass sqrt(2) s_w^(1/2)-class; its
  only freedom is the declared w-identification (half-spread 0.378
  in ln M; readings m_X = M_KK vs w = M_KK).

**Residual ledger (named):** (1) the w <-> M_KK identification;
(2) the orphan-octet absolute masses (declared, gate 342); (3) the
frozen portal-coupling transport; (4) two-loop.

## 4. The m_H band recompute (sc.424)

- **B1 (the threshold function derived):** the exact one-loop CW x^4
  coefficient of a heavy scalar (M^2 + c x^2) is PURE-LOG:
  Delta-lambda = (c^2/16pi^2) ln(M/mu), the -3/2 scheme constants
  cancelling exactly -- sc.420's per-unit-ln-M band convention is
  thereby DERIVED, constants included.  Sign derived: heavy states
  RAISE lambda_PS(M_KK).
- **C2 (class weights):** massed block 4.3% of sum c^2 = 11.917;
  orphan class 95.7%; cross 0.0%.
- **D1:** derived matching central +0.0024, residual +-0.0513 vs the
  declared +-0.0523: **the band does not shrink appreciably, and the
  reason is now a theorem** -- the m_H matching uncertainty IS the
  orphan class's declared gate-342 couplings, exactly the block the
  spectral action cannot supply (section 2).
- **E/F (regenerated verdict table):** committed-anchor branch miss
  +0.0380 (in-band), pert-b fork +0.0025 (in-band), lock branch
  -0.1048 (out) -- sc.420's conclusions CONFIRMED, not revised;
  verdict (c) stands; the n-fork remains the blocker (fork spread
  0.142).

## 5. Consequences recorded

1. The heavy-mass "declared pattern" of sc.420 F2 was the honest
   status: the derivable part (the massed block) is now derived and
   exactly degenerate, and the underivable part is now a THEOREM
   (orphan + no-singlet-portal), not a scope note.
2. The m_H residual uncertainty has a name: {orphan couplings,
   w-identification, n-fork} -- with the n-fork dominant (0.142).
3. The universal-Yukawa theorem and the exact massed-block degeneracy
   are new faces of the sc.419 canonical lock.
4. Item-2's mixing-mass consistency check (TWO_SECTOR_HIGGS_GATE)
   consumes the derived sqrt2-w doublet mass.
