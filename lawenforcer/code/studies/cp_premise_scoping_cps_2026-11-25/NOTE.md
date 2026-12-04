# Scoping CPS: can a CP premise make the benchmark's couplings real? (25 Nov 2026)

**Status:** scoping; a desk argument with one numerical control; no frozen protocol. Refereed once
(`working/referee_cps/REFEREE_CPS.txt`: the argument MINOR REVISION, the class change MINOR REVISION; 2 MUST,
5 SHOULD, 3 MINOR, all accepted and applied here). `DISPOSITIONS_CPS.txt` takes precedence over this note.
Asked by the author on 25 Nov ("Yes, start there"), after Audit AA-R left "real couplings" (item D1) as the only
hard item of class D, a derivation candidate with a named route: the premise "CP is a symmetry of the start"
(Test PT-CP). Tags: [R] record, [C] computed here, [A] argued, [referee] the referee's own post-hoc numbers,
[E] estimate.

## 0. In short

- **No.** A CP symmetry of the start cannot be the reason the benchmark's PQ-charged couplings are real. At the
  benchmark nothing can break that symmetry afterwards, so it would remove all CP violation: no CKM phase and no
  asymmetry for leptogenesis.
- **Why nothing can break it.** The benchmark has one heavy vev (D5) and one light doublet. Each is a single
  direction whose phase is a gauge choice, so the vacuum is CP-invariant. With real couplings the light doublet is
  real to 10⁻¹² [C], and every mass matrix is then real.
- **The record already had the general form of this.** The deeper-theories scoping (E3) and the premise inventory
  (P16) list the premise as count-neutral or worse: exact CP kills the CKM phase and needs a sector to break it.
  What this note adds: the vev-ratio phases that Test PT-CP left free are, at the benchmark, outputs of the
  PQ-charged couplings. A fit of PT-CP's kind in this content needs complex couplings, so it was never a route to
  real ones.
- **Class of D1: X**, scoped to the CP premise at the benchmark's content (argued, refereed once). **The count of
  hard items stays 7.**
- **Real couplings contain the strong-CP zeros.** Beyond them they set two CP-odd phases whose effect on the Higgs
  mass has not been computed (section 5).

## 1. What "real couplings" is [R]

- The benchmark's four PQ-charged couplings (b84, b85, b86, b93, with their parity partners) are declared real.
  Left-right parity does not force that (θ̄ scoping s.2.3; GL NOTE s.7.12, "Strong CP").
- Of the 10 PQ-charged parity-even CP-odd couplings, 7 are the imaginary partners of the four couplings' types; the
  other 3 are of types the benchmark does not use. The partners' phase is a further one. Four combinations feed θ̄
  at tree level; the tightest bound is |Im b84| below about 6×10⁻¹⁴ (θ̄ scoping s.2.3, s.3.5; unrefereed).
- A common phase of the four is the anomalous PQ rotation. With PQ-conserving Yukawa couplings and three families
  it is θ̄/3, the baseline's own declared input; the factor is 1 for the engine's one family and 0.78 with four
  Dirac matrices, where the common phase is no longer a pure PQ rotation (θ̄ scoping s.3.3). The relative phases
  and the partners' phase are counted beside θ̄, not inside it.
- The record's estimate is that even with all of them zero at Λ_b the running regenerates θ̄ at 10⁻⁵ to 10⁻⁴ from
  the Yukawa phases (θ̄ scoping; Tests PT-L to PT-A3). θ̄ stays a declared input either way.
- The premise: all couplings real at the start, scalar and Yukawa, with CP violation coming from the vacuum only.
  Test PT-CP showed that real Yukawa matrices with **free complex vev ratios** fit the flavour data, and listed as
  its first open step whether the scalar potential supplies such phases (premise-tests NOTE s.5, item 1).

## 2. The argument [A]

1. If CP is a symmetry of the start, it is a symmetry at every scale: the CP-odd couplings stay zero. The record's
   one-loop trace identities, which vanish for real matrices, are a check of this (θ̄ scoping s.4.2).
2. CP violation can then only come from a vacuum that is not CP-invariant, which needs at least two vevs with a
   relative phase that no symmetry transformation removes.
3. The benchmark's heavy vacuum is D5: one vev of Δ_R, whose phase is a gauge choice. It is CP-invariant. Its
   mirror image is the same statement for Δ_L. The induced left-triplet vev is a real tadpole.
4. Below m_R there is one light doublet, the lowest eigenvector of the neutral doublet block at D5. With real
   couplings the block is real and so is the eigenvector. Without choosing a basis: a non-degenerate lowest
   eigenvector of a CP-covariant block is CP-invariant up to hypercharge [referee's formulation]. So the vev ratios
   of its four components carry no CP-violating phase.
5. So every Dirac mass matrix is a real combination of real Yukawa matrices and the Majorana matrix is real. The
   CKM matrix is real, the Jarlskog invariant vanishes, the leptonic phases reduce to CP parities and the CP
   asymmetry of leptogenesis is zero. That contradicts the measured CKM phase and the benchmark's own joint point,
   which uses a complex Majorana matrix and a fitted Dirac phase (GL-JN4; θ̄ scoping s.5).
6. Hence at the benchmark the premise fails. It does not derive D1 inside the setting. Outside it, an added sector
   that breaks CP spontaneously could make the quartic couplings real at leading order, at the price of new
   fields, vevs and at least one phase: a trade of D1 for a declared sector (deeper-theories E3: net zero or worse).

## 3. The control [C]

`working/cps_control.py` (GL-JN4's engine, read-only), at K1's boundary with tied partners. The referee reproduced
all four rows to every digit.

| boundary | max \|Im E(m_R)\| | max \|Im h\| | light doublet h |
|---|---|---|---|
| K1 as declared (real) | 1.1×10⁻¹⁴ | 9×10⁻¹³ | (0.8708, 0.0005, 0.0136, −0.4914) |
| + 10⁻⁶ on element 87 (the imaginary partner of b84) | 4.9×10⁻⁷ | 3.0×10⁻⁵ | |
| + 10⁻⁴ on element 87 | 4.9×10⁻⁵ | 3.0×10⁻³ | |
| + 10⁻⁶ on element 88 | 3.0×10⁻⁷ | 5.2×10⁻⁶ | |

- With real couplings the block and the doublet are real to rounding: step 4 holds numerically.
- The read-out does see CP violation when a CP-odd coupling is switched on. The perturbed rows are a positive
  control only: they are not parity-complete and no fit was re-solved. With the parity images added the response
  to element 87 is 1.335 times larger (a phase of 2.9×10⁻³ rad in the Φ_d admixture per 10⁻⁶) and to element 88
  0.99 times [referee]. Element 87's unit is twice Im b84.

## 4. Loopholes considered [A]

- **Other forms of CP.** A CP with a PQ rephasing is covered by step 4's basis-free form. A "parity twist" is
  parity times CP, nothing new. A CP with a family matrix or of order 4 implies an unbroken family symmetry, which
  the mass spectrum excludes [referee, from memory; no source opened].
- **Spontaneous breaking at the electroweak scale.** Not available: the heavy doublets' vevs are real tadpoles. A
  phase needs a second doublet at the weak scale, which is a second tuning and brings tree-level flavour-changing
  couplings. K1's second doublet is heavy (gap 0.0143 in the block's units, 0.36 m_R; GLJN4_REPORT l.166).
- **Radiative spontaneous CP violation**, in a setting where the vacuum direction is chosen at one loop. Closed by
  the same argument, since the one-loop potential is CP-invariant too and D5 is one vev. Argued, not computed.
- **The symmetric phase point of Test PT-H** (one vev real, another imaginary, giving Hermitian matrices and a CKM
  phase). It needs Yukawa matrices of two symmetry types with separate vevs. The premise-tests note already says
  that in this content the Hermitian form needs parity, not a vacuum phase.
- **CP broken softly or by the Λ_b sector.** A complex mass term or a CP-odd higher-dimension coefficient is a new
  declared item.
- **CP broken only by the Yukawa couplings.** That is the benchmark as it stands. It is not a symmetry, and it is
  what regenerates the CP-odd scalar couplings through the running.
- No loophole survives inside the setting [referee]. Outside it: a second weak-scale doublet, or an added
  CP-breaking sector.

## 5. Consequence, and what is open

- **Audit AA-R's table:** D1 is class X, with the scope "the CP premise at the benchmark's content (one heavy vev,
  one light doublet); argued, refereed once". Recorded as a dated rider in Audit AA-R's dispositions. The count
  stays 7: λ_N, pF, q, the portals, the mixing, real couplings, the choice of fit.
- **Class D on 23 Nov** overlooked the deeper-theories entry E3 and the inventory's P16; the audit's order rule
  already pointed to X then. No count turned on it.
- **No hard item is now class D.** Still untested, as routes to class R: pF, the portals, real couplings and the
  choice of fit by Check IC's procedure (Audit AA-R's dispositions, OPEN).
- **For the premise inventory:** P16 ("CP a symmetry of the start") is closed at the benchmark for a stated reason.
  The premise-tests note's first open step (s.5, item 1) is answered for the benchmark.
- **Open: how much real couplings matter for the Higgs.** Beyond the strong-CP zeros they set two CP-odd phases,
  arg(b84/b86) and the partners' phase. M_h is even in them jointly.
  - The record has the partners' phase as a lever at a held direction: the two real values give 115.65 and
    135.29 GeV at K1 (GL NOTE s.7.12). With the mixing target held they agree to 0.16 GeV (Audit AA-R).
  - The referee's desk estimate for a phase φ between the Φ_d and Σ_d components, with K1's moduli held: the
    required Φ_d admixture changes by −0.018 φ² in its logarithm, about −0.4 to −0.5 GeV per rad² on M_h, crossing
    the 0.5 GeV threshold of class R near 0.8-0.9 rad [E; no fit re-solved]. That points against these phases
    being inert.
  - Class T is not available: the θ̄ scoping counts these zeros beside θ̄.
  - Earlier lines "D1 does not move M_h" (Audit AA's classification) and "real couplings: none" (Audit AA-R's
    tolerance table) have no computation behind them and now read "not computed".
  - Settling it needs the third-family fit and the matching with a complex light doublet, which the engine does
    not have. Not done.
- **A correction to my own recommendation of 25 Nov.** I offered this route as the one item with an untested
  route, following Audit AA's class D. E3 and P16 already had it as count-neutral or worse. I should have read
  those entries before recommending it.

Files: `DISPOSITIONS_CPS.txt`, `working/cps_control.py`, `working/cps_control_run1_output.txt`,
`working/cps_control_output.json`, `working/referee_cps/`.
