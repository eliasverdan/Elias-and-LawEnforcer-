# Gate 681: P-DTN calibration — does the matching machinery's topological layer reproduce the committed boundary identities? (v94)

**Planned certificate:** `scripts/681_pdtn_calibration.py`

**Registration frozen on 2026-08-21 before the certificate was created or
run.**  Author authorization: the in-session instruction of 2026-08-21
("write and run the certificate") following the 678 report; Track C runs
first by the 678-frozen order rule.  Read-only inputs: the 678 record
(freeze `39f7abe9…`), `workplans/W_AC_WORKPLAN.md`, the g.626 and g.628
records and their scripts (`626_charged_linking_defect.py`,
`628_canonical_cap_index.py`), `ledger/300-399.md` (the g.383 `h=0`
needle 628 consumes), the 674 record (the T*-machinery calibration).

**The 678-frozen mandate (C2), with ONE descriptor correction DISCLOSED
before evaluation.**  The 678 freeze required the matching machinery's
topological layer to reproduce "g.626's relative-defect fractional parts
(the 1/3 and 2/3 pattern) AND g.628's canonical-cap-index statement."
**The parenthetical mischaracterizes the committed record:** g.626's
committed table is `{class 0: 0, class 1: 1/3, class 2: 1/3}` — the
1/3–2/3 pattern is the NAIVE EXPECTATION the gate explicitly REFUTED
(`q(−d) = q(d)`: a quadratic form cannot separate a class from its
inverse).  The 678 needle matched the refutation sentence.  The
correction NARROWS the descriptor to the committed table (including the
refutation structure, which becomes part of the target); no target is
extended.  Disclosed here so it cannot pose as blind.

**What "the topological layer of the matching" is, frozen.**  The weld
matching's topological layer is the statement that BOTH sides of the
weld consume ONE committed group-data object — the T* class/character
data of the round link `S³/T*` — from which the cap side builds its APS
boundary package (η-anchors, linking defect, canonical index) and the
bulk side builds its tower multiplicities (the g.650 half-line tower's
`N_{2j}(χ_q)`).  Calibration = rebuild that shared object independently
and reproduce every committed identity exactly.

**The frozen reproduction protocol (all exact arithmetic; the 674
machinery idiom, independent code paths):**

- **R1** T* rebuilt (doubled-integer quaternions): conjugacy-class sizes
  `{1,1,6,4,4,4,4}` and trace multiset `{2,−2,0,−1,1,−1,1}` — the
  committed anchor's class data.
- **R2** the two defect functions derived as exact rational identities
  per class (half-angle route): Dirac `1/(2−tr γ)`, signature
  `(2+tr γ)/(2−tr γ)`.
- **R3** the η-anchors recomputed in Z[ω]:
  `η(χ₀) = 167/144`, `η(χ₁) = η(χ₂) = −25/144`
  from `η(χ) = (1/12)Σ_{g≠1} χ(g)/(2−tr g)`.
- **R4** the signature route: `σ = −6` from the negative-definite rank-6
  lattice (positivity of the Cartan form verified by exact minors);
  BOTH `η_sign` branches carried (`±49/36`); `∫p₁ = 3(σ+η_sign)`,
  `∫Â = −∫p₁/24`; integrality selects the plus branch; **the
  coincidence `∫Â = 167/288 = η(χ₀)/2` reproduced**.
- **R5** the linking-defect table from MY Cartan (the 675 adjacency):
  `Q = −C`, exact `Q⁻¹`; basis self-intersections multiset
  `{−6, −2, −4/3×2, −10/3×2}`; discriminant classes via an
  independently-constructed surjection `Z⁶/QZ⁶ → Z₃`; per-class
  fractional parts of `dᵀQ⁻¹d/2` = `{0: 0, 1: 1/3, 2: 1/3}`;
  `q(−d) = q(d)` verified; the even-diagonal step confirmed on a frozen
  box (`3⁶` vectors), the class-invariance on a frozen twist box.
- **R6** the indices: `ind(O) = ∫Â − η(χ₀)/2 = 0`;
  `ind(L) = −(4/3)/2 + ∫Â − η(χ₁)/2 = 0` for both charged classes
  (`h = 0` consumed via the g.383 ledger needle, as 628 did); the
  minus-branch non-integers (`49/144`) reproduced and discarded.
- **R7** the shared-data matching point, made computational: the SAME
  group data generate the bulk tower multiplicities — `N_{2j}(χ_q)`
  recomputed (674 idiom; integrality, `N_0(0)=1`, `N_1(0)=0`, ΔN
  12-periodic mean-zero) — so cap-side APS package and bulk-side tower
  are verified to consume one committed object.
- **R8** regression re-runs of `scripts/626…py` and `scripts/628…py`
  TODAY: mathematical rows must pass; the pre-declared environmental
  failure set is venv/base-interpreter and post-reorg path issues ONLY
  (their records already note the managed-runner interpreter
  substitution).

## Registered exits

1. **EXIT CAL-PASS — the must-pass passes:** every committed identity
   reproduced independently; the shared-data point exhibited; 682 (the
   Track-C forcing gate) is armed.
2. **EXIT K-CAL — the kill:** a committed value fails to reproduce;
   Track C dies at calibration (Track A proceeds per the 678 order).
3. **EXIT H/P — evidence/provenance failure** (incl. any log-weighted
   absolute trace anywhere: the 652 ban).

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-21)

```text
12/12 checks passed -- RUN 2 (run-1 disclosure below)
EXIT CAL-PASS -- THE MUST-PASS PASSES: g.626 and g.628 reproduced; the
shared-data matching point exhibited; 682 armed
COMMON_ID=sc681-363a7c386468a36b3ac3
PAYLOAD_SHA256=363a7c386468a36b3ac34ff54e606023365346b13258d714010a9584e57b77bb
```

**Two disclosures.**  (1) Carried from the registration: the 678-C2
descriptor "(the 1/3 and 2/3 pattern)" mischaracterized g.626's
committed table — the committed values are `{0: 0, 1: 1/3, 2: 1/3}` with
the 1/3–2/3 pattern explicitly refuted (`q(−d) = q(d)`); the corrected,
narrowed target was frozen before evaluation.  (2) Run 1 (10/12) failed
only on R8: in-place re-runs of sc.626/628 crash on the PRE-REORG root
paths their provenance layers hard-code — the pre-declared environmental
class.  Repair: R8 now rebuilds the pre-reorg layout in a temp sandbox
from byte-identical copies (repo untouched) and demands payload-hash
equality with the committed records.  No target, tolerance, or exit was
altered.  Run 2: 12/12.

**Every committed identity reproduced independently** (one rebuilt
group-data object; exact arithmetic): T* class sizes `{1,1,4,4,4,4,6}`
and traces `{2,−2,0,±1,±1}`; the two defect functions by the half-angle
steps; `η(χ₀) = 167/144`, `η(χ₁) = η(χ₂) = −25/144` in Z[ω];
`σ = −6`, `η_sign = 49/36` with both branches carried and integrality
selecting plus; **the coincidence `∫Â = 167/288 = η(χ₀)/2`**; the
linking table from an independently built Cartan (basis multiset
`{−6, −2, −4/3×2, −10/3×2}`, discriminant group Z₃, per-class
fractional parts `{0, 1/3, 1/3}`, `q(−d) = q(d)`, even-diagonal and
class-invariance boxes); the indices `ind(O) = ind(L₁) = ind(L₂) = 0`
with the minus branch's `49/144` reproduced-and-discarded, and ALL six
basis sectors integral on the plus branch only.

**The shared-data matching point, computational:** the same class/coset
arrays generate the bulk tower multiplicities `N_{2j}(χ_q)` (integral;
spot anchors; ΔN 12-periodic mean-zero) AND the entire cap-side
η/defect/index package — one committed group-data object feeds both
sides of the weld.  That IS the topological layer of the P-DTN
matching, now certificate-grade.

**Regression, byte-perfect:** re-run TODAY in the sandbox, sc.626
(15/15, EXIT A) and sc.628 (16/16, EXIT A) reproduce their committed
2026-08-16 payload hashes EXACTLY (`sc626-81957f79…`,
`sc628-83bf7662…`) — the reorganisation altered no consumed byte.

**Gate 682 (Track-C forcing) is ARMED:** does the CONTINUOUS matching
layer — the collar coefficients — pin an interface datum or a relation,
per the 678-frozen candidates and kills?
