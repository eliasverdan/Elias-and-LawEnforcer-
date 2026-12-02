# The cap-normalization charge-resolution gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 542 — 2026-08-10 (boundary programme: the operator-normalization step)**
**Certificate:** `scripts/542_cap_normalization_charge_resolution.py`
**Consumes:** the cached sc.418/448 stable point (`_448_stable_point.npz`), the
451 grid/weights (`_451_shells.npz`, flux weight ρ_F verbatim), gate 445 (the
q-basis charge dictionary and the required entry class), gate 447 (the
one-operator-class amplitude dichotomy), gates 449/451 (the derived pattern and
its formulation envelope), gate 452 (conjugation equality T(χ₁)=T(χ₂)), gate
453 (the predicted relation class), gate 458 (the identifiability obstruction
and its exit conditions), gate 460 (the internal Clebsch factorization and the
invariant phase Φ_inv), gate 462 (the two exact completions, phases {0, 1.1
rad}), gate 470 (the data-implied entry vector and the isolated C1 miss).

## 0. Why this gate exists

Gate 470 isolated the entire solar discrepancy to ONE scalar: against measured
data the derived cap pattern lands to ~4% while the aggregate normalization
misses (data-implied 0.6006 vs derived 0.513 ± 0.028) — exactly the single
freedom gate 453's relation class predicted (five slots = one cap
normalization × geometric pattern). Gate 451's own registration flagged the
unexamined step: *"wall operators may also possess flux-blind components;
those affect the overall NORMALIZATION (the remaining scale step)."*

The normalization step has a precise meaning that no gate has computed. The
committed light-neutrino matrix (script 445 `build_matrix`) is written in
units of P — the deck-INVARIANT (q1,q2) pseudo-Dirac pairing. The cap
quadratures 448–451 measured deck-charge-VIOLATING mixing ratios and compared
them to entries-in-units-of-P with an implicit conversion factor of exactly 1.
The invariant channel that defines the unit was never separated or measured:
every Gram in the arc is CHARGE-BLIND (the k = identity term only).

The parked route (the Gate-465 spatial package, 0/8, eleven gates) is NOT
consumed here. This gate uses only on-disk machinery: the Γ = T*-equivariant
cached stable point admits twisted (charge-resolved) Gram functionals that
were never evaluated.

## 1. The derivation step (stated before evaluation)

1. **One operator class.** By gate 447 (amplitude dichotomy: wall-localized
   Majorana operators are O(1) geometric flux pairings, with no committed
   wall/cap scale separation) and the boundary-programme locus theorem, the
   unit entry P and the four charged repair entries are matrix elements of
   the SAME wall-localized Majorana operator class, differing only in their
   deck-charge channel. Therefore the physical entries in units of P are
   RATIOS of charge-resolved channel strengths of one functional, in which
   every normalization convention (overall scale, per-shell choice, arm
   dimension) cancels.

2. **Charge resolution.** The cached stable point is Γ-equivariant
   (Γ = T*, |Γ| = 24; deck Z₃ = Γ/Q8 with coset character χ₁ = ω^cls).
   The twisted Grams

   T_ab[k](z) = tr( Π_a P(z) Π_b U_k P(z) U_k† ),   k = 1…24,

   with U_k the committed rep on C¹⁰⁰ and P(g_k z) = U_k P(z) U_k†
   (equivariance identity, verified in-script), decompose after coset
   averaging into the three deck-charge components

   Q_ab^(c) = (1/3) Σ_j ω^{−cj} T̄_ab[coset j],   c = 0, 1, 2.

   The k = identity term reproduces the cached charge-blind Grams EXACTLY
   (regression against `_451_shells.npz`).

3. **The dictionary is committed, not chosen.** The 448 rep assigns arm A the
   untwisted irreps (Q, t), arm B the χ₁-twisted (Qc1, c1), arm C the
   χ₁²-twisted (Qc2, c2). Hence A↔q0, B↔q1, C↔q2 — forced by the committed
   rep structure, zero labeling freedom. With gate 445's charge arithmetic
   (q1 charge 1, q2 charge 2; bilinear charge = sum mod 3) the (block,
   charge) → slot map is:

   | slot | bilinear | block, charge |
   |---|---|---|
   | **P (the unit)** | (q1,q2), inv | **BC^(0)** |
   | d1 | (q1,q1), chg 2 | BB^(2) |
   | d2 | (q2,q2), chg 1 | CC^(1) |
   | b1 | (q0,q1), chg 1 | AB^(1) |
   | b2 | (q0,q2), chg 2 | CA^(2) |
   | iso X (bulk-committed 1/67) | (q0,q0), inv | AA^(0) — reported, NOT tested |

   Slotless channels (predicted spectator): AA^(1), AA^(2), BB^(1), CC^(2),
   AB^(0), AB^(2), BC^(1), BC^(2), CA^(0), CA^(1). (BB^(0), CC^(0) are arm
   self-norms — structurally large, excluded from the spectator test.)

   This REPLACES gate 458's self-declared "best-case diagnostic" lift
   (d's ← p_BC) with a computed incidence map; the charge census adjudicates
   the lift rather than assuming it.

4. **The predicted physical entries** (the operator-normalization step):

   |d1|/P = |Q̄_BB^(2)|/|Q̄_BC^(0)|,  |d2|/P = |Q̄_CC^(1)|/|Q̄_BC^(0)|,
   |b1|/P = |Q̄_AB^(1)|/|Q̄_BC^(0)|,  |b2|/P = |Q̄_CA^(2)|/|Q̄_BC^(0)|,

   where Q̄ = Σ_r ρ_F(r) Q^(c)(r) / Σ_r ρ_F(r) with ρ_F the FROZEN 451 flux
   weight (primary aggregation). Robustness envelope (reported, not primary):
   the 449 core window (r ≤ 2.0, flat weight) and the windowless flat
   aggregate. Rationale for the primary: the wall operator is one operator
   supported on the flux locus (451 CTRL-1: core fraction 0.958,
   parameter-free); ALL its channels share that support. The honest risk —
   that the invariant channel is flux-blind with different support — is
   exactly what the envelope reports; a large envelope fires the declared
   downgrade below.

5. **Phases.** The charge-resolved Grams are complex. The single
   rephasing-invariant phase (gate 460) Φ_inv = arg(d2·b1²/(d1·b2²)) is
   computed. Gate 462's two exact completions carry invariant phases {0,
   1.1 rad}; the 445 sign class (0.4, 0.5, −0.4, −0.5) corresponds to
   Φ_inv = 0. This gate ADJUDICATES that fork if the phase lands within the
   declared window of exactly one candidate.

## 2. Frozen inputs and conventions

- Stable point: `_448_stable_point.npz` (residual re-certified < 1e-8;
  Γ-equivariance defect < 1e-8 re-certified).
- Grid: rs = geomspace(0.08, 14.0, 26), NANG = 40, ANG_FIXED seed 41800 —
  verbatim 451. Flux weight ρ_F loaded from `_451_shells.npz`.
- Group data (Q8, elems, χ₁, IRR, RV, RW) verbatim from script 448.
- The rep U_full on C¹⁰⁰ = (doublet ⊗ V) ⊕ W and the fiber z-action: the
  (U_full, z-action) pair is pinned by requiring the equivariance identity
  U_k P(z) U_k† = P(g_k z) at machine precision over declared test points;
  candidates enumerated in-script; EXACTLY ONE must pass (else K1 fires).
  This is discovery of the committed convention, not freedom.
- Charge-label orientation: pinned by a synthetic witness of known χ₁-type
  (isotypic projection of a random arm-B-supported operator), required to
  land in c = 1 under the projection formula; the orientation is then fixed
  for the entire run (else K1 fires). Analogous to 452's (a, b) anchor pin.

## 3. Declared targets (all imported, fixed before evaluation)

Data-implied targets from gate 470 (best pattern-passing root, on record):
arm magnitudes (|b1|, |d̄|, |b2|) = (0.3257, 0.7752, 0.5262), aggregate
mean(|d1|,|d2|,|b1|,|b2|) = 0.6006, |d1|−|d2| split 0.0269. Derived
charge-blind baseline: 0.513 ± 0.028 (457 envelope). 445 required class
(0.4, 0.5, −0.4, −0.5) at d_min = 0.5 P.

**Controls (machinery; all must pass or K1/K2 fires):**
- CTRL-A: cached-point regressions (residual, equivariance, rank-4 kernel,
  lepton flatness) — verbatim 451 class.
- CTRL-B: equivariance identity residual < 1e-6 at 5 declared test points.
- CTRL-C: identity-term shell Grams reproduce cached `_451_shells.npz` Qsh
  to < 1e-8 (same grid, same accumulation order).
- CTRL-D: charge components sum to the coset-0 average (exact, < 1e-10);
  conjugation relation Q_ab^(c) vs Q_ba^(−c) (< 1e-8 after averaging).
- CTRL-E (angular adequacy): within-coset spread of T̄ at coset 0 vs the
  identity term < 20% relative on the three slot off-diagonal channels.
- CTRL-F (localization): each of the five slot channels has flux-weighted
  core fraction ≥ 0.70 and last-3-shell fraction < 5%.
- CTRL-G (unit-channel envelope): the three aggregations of the unit
  BC^(0) (flux / core-flat / windowless) span < 30% relative; if ≥ 30%, the
  normalization is declared FORMULATION-DEPENDENT and Exit 1 is barred
  (downgrade to Exit 2 at best, regardless of T-N outcomes).

**Structure test:**
- S1 (selection rules): in each block, the slot channel exceeds every
  slotless channel by factor ≥ 1.5 (magnitudes, primary aggregation). The
  full 6-block × 3-charge table is printed regardless.

**Normalization tests (primary physics):**
- T-N1 (aggregate): derived aggregate ∈ [0.5285, 0.6727] (= 0.6006 ± 12%,
  a band that EXCLUDES both charge-blind values 0.513 and 0.541) AND
  strictly closer to 0.6006 than 0.513 is.
- T-N2 (per-entry): each derived |entry| within 25% of its data-implied
  value (0.7752, 0.7752, 0.3257, 0.5262).
- T-N3 (2+1 conjugation): ||d1|−|d2||/mean ≤ 0.10 (the 452 torsion
  equality, now a TEST of computed channels, not an assumption).
- T-N4 (pattern imports): |d̄| > |b1| and |d̄| > |b2| (C3); spread of
  (|b1|, |d̄|, |b2|) ≤ 3 (C4).
- T-P (phase adjudication): Φ_inv within 0.3 rad of exactly one of
  {0, 1.1 rad} → that 462 completion is selected. (Secondary: informs the
  exit narrative; not required for Exit 1. If it lands on 0, the 445 sign
  class is corroborated.)

**Declared multiplicity ledger:** dictionary forced (×1); primary
aggregation fixed in §1.4 (×1); labeling forced (×1); phase candidates ×2
(declared). No other trials.

## 4. Exits (declared before running)

- **EXIT 1 — NORMALIZATION DERIVED.** All CTRLs + S1 + T-N1–T-N4 pass.
  The cap normalization is computed from the committed geometry; the C1
  miss of gate 470 is resolved as the unit-channel conversion; the solar
  block's entries are derived at entry level (magnitudes + incidence;
  phases per T-P). Consequences (author decision for any row change):
  gate 453's reduction executes at magnitude level; the minimal statement
  of what remains open is printed (m₁₂² untouched — 458's first null
  direction stands; absolute P scale = committed M_R chain; phases at the
  T-P confidence).
- **EXIT 2 — PARTIAL.** Aggregate lands (T-N1) but per-entry or structure
  partially fails, or CTRL-G bars Exit 1. Certify exactly the surviving
  subvector; name the residual.
- **EXIT 3 — QUANTITATIVE CONFRONTATION NEGATIVE.** Machinery certifies
  (CTRLs pass) but S1 fails (no charge-selection structure at the cap) or
  T-N1 fails (derived normalization does not move to the data-implied
  value). This SHARPENS gate 470's near-miss into a genuine quantitative
  tension of the cap-source reading; recorded as such, no upgrade, JUNO
  wiring unchanged.
- **EXIT 4 — MACHINERY.** CTRL-A/B/C/D fail: twisted functionals are not
  available on this background as built; the route dies here and the parked
  spatial package remains the named successor.

**What this gate does NOT do (stated in advance):** it does not probe
m₁₂² (S-II sector; 458's obstruction there is untouched); it does not set
the absolute Majorana scale P; it does not change any prediction-ledger row
by itself (author decision); it does not re-weight anything — the radial
weight is the frozen 451 flux weight, and the new content is the
group-theoretic charge resolution plus the ratio construction of §1.4.

## 5. Documented pre-run amendment (written AFTER the registration freeze,
## BEFORE any evaluation — the gate-470 §4a convention)

While implementing §1.2 it became clear that the twisted Gram is a
SESQUILINEAR functional: its charge label realizes the DIFFERENCE of the two
modes' deck charges, whereas gate 445's slot charges are bilinear SUMS
(ψψ; the conjugate spinor carries the conjugated character, so the Majorana
sum-charge corresponds to the sesquilinear functional with one factor
conjugated). The functional family is therefore enumerated as TWO candidates,
fixed here before any sweep:

- **F1 (plain):** T_ab[k] = tr(Π_a P Π_b U_k P U_k†) — realizes difference
  arithmetic;
- **F2 (conjugated):** T_ab[k] = tr(Π_a P Π_b conj(U_k P U_k†)) — realizes
  sum arithmetic.

**Adjudication (two witnesses, expected labels fixed now):** a coherent
(B-mode + C-mode) rank-one witness represents a (q1,q2)-type coherence —
slot arithmetic (SUM) demands label c = 1+2 = 0; a coherent (B-mode +
B'-mode) witness represents (q1,q1) — SUM demands c = 2. Difference
arithmetic gives c = 2 and c = 0 respectively (the reverse). The functional
matching BOTH sum predictions is the Majorana proxy and feeds §1.4; exactly
one must match (else K1 fires). Both functionals' full channel tables are
reported. This amendment adds no freedom to the targets: the §1.3
dictionary, §3 tolerances, and exits are untouched; the amendment selects
the functional by a computed criterion fixed before the sweep.

## 5-v2. Second pre-run amendment (SUPERSEDES §5-v1; written before ANY
## numerical evaluation — no sweep, no witness, no aggregate has been run)

Working §5-v1's witness algebra by hand exposed an error in v1 (and in the
§1.3 label column): a sesquilinear functional of the projector P alone can
NEVER realize the Majorana SUM arithmetic — a density-matrix's content is
overall-phase-neutral, so only charge DIFFERENCES of rep phases are visible,
and conjugating one factor merely flips every label's sign (F2 = −F1). The
sum charge of a ψψ bilinear is not a functional of P; what IS measurable
from P is the DECK-WINDING of the configuration:

  T̄_ab[label c] = kinematic rep offset κ_ab + configuration winding γ,

where γ is exactly gate 445's deck-breaking charge (the flux-absorbed
charge), and κ_ab is the rep-phase offset of deck-COVARIANT content —
computed from the committed rep: κ = 0 on diagonal blocks (same-arm rep
phases cancel), κ = +1 on each cyclic cross block (AB, BC, CA), in the χ₁
units of script 448. The corrected slot table (blocks unchanged; three
cross-channel labels move):

| slot | bilinear | γ (445) | block, F1 label (= κ+γ) |
|---|---|---|---|
| **P (the unit)** | (q1,q2), deck-allowed | 0 | **BC^(1)** |
| d1 | (q1,q1) | 2 | BB^(2) (unchanged) |
| d2 | (q2,q2) | 1 | CC^(1) (unchanged) |
| b1 | (q0,q1) | 1 | AB^(2) |
| b2 | (q0,q2) | 2 | CA^(0) |
| iso X | (q0,q0), deck-allowed | 0 | AA^(0) (unchanged; reported only) |

Spectators (corrected): AA^(1,2); BB^(1); CC^(2); AB^(0) [winding 2, no
slot] and AB^(1) [deck-ALLOWED bridge — a committed-texture ZERO, so its
smallness is a genuine physics test]; BC^(0,2) [windings 2,1, no slot];
CA^(2) [winding 1, no slot] and CA^(1) [deck-allowed bridge — texture
zero]. BB^(0)/CC^(0)/AA^(0) remain excluded as structural norms.

**Witness adjudication (replaces v1's):** z-independent cross-channel
witnesses have γ = 0 by construction, so they MEASURE κ: required
κ_AB = κ_BC = κ_CA = +1 under F1 (this simultaneously pins the winding-sign
convention to the same χ₁ scale — no residual Z2, since κ and γ are read
off the same labels); a same-arm witness must give label 0. F2 is computed
on the witnesses only as the conjugation consistency check (labels = −F1)
and is otherwise dropped as redundant. K1 fires if any witness deviates.

Nothing else changes: §2 conventions, §3 targets/tolerances/multiplicity,
§4 exits are all untouched. This correction is derived from the rep
algebra alone; no functional has been evaluated on the stable point at the
time of writing, so it cannot have been steered by results.

*(Everything above this line was written before the script was run.)*

---

## 6. Results (runs of 2026-08-10; script 542, final run 16/22)

**VERDICT: EXIT 4 BY THE LETTER (the C2 control failed), with the recorded
content EXIT-3-SHAPED: the operator-normalization step is NOT completed by
twisted-Gram charge resolution, for two structural reasons this gate
identified and certified. No upgrade; no target met; the physics table is
converged and on the record.**

### 6.1 Run log (all three runs disclosed)

- **Run 1** fired the B3 machinery kill before any physics evaluation: the
  AB/CA witnesses returned identically zero. Diagnosis BY HAND: a single
  basis vector in a 2-dim quaternionic irrep Q8-averages to zero (odd
  moments of Q matrix elements vanish); the instrument, not the criterion,
  was wrong. Repaired with Hermitian doublet-index-contracted witnesses
  (Schur-surviving); the expected values κ = +1 (cyclic) and 0 (same-arm)
  were UNCHANGED. 452-class instrument repair; the sweep had not run.
- **Run 2** = the full evaluation (all numbers below). The script's crude
  exit-classification line printed "EXIT 4 (MACHINERY)"; the
  registration's routing governs.
- **Run 3** = run 2 plus (i) a split-half angular diagnostic (reported
  only), (ii) channel-phase printout, (iii) the corrected exit-routing
  text. All physics numbers identical to run 2 (deterministic).

### 6.2 Machinery — certified exactly

Equivariance identity residual 1.1e-15, unique (U, z) = (g, g); witnesses
κ_AB = κ_BC = κ_CA = +1 clean ([0,1,0] to 4 decimals), same-arm 0, F2 = −F1;
identity-term regression vs cached `_451_shells.npz` at 8.9e-16; charge sum
rule 9.9e-16; all slot channels flux-core-localized (core fractions
0.87–0.99, tails 0.0). **The twisted-Gram charge decomposition on the
cached point works and is exact where exactness is checkable.**

**C2 was MIS-SPECIFIED (my design error, disclosed):** its premise
"coset-0 average = identity term at infinite angular sampling" is false —
the Q8-conjugated overlaps are structurally suppressed by the same
odd-moment cancellation that broke the run-1 witnesses (dev 0.85–0.87 is
structure, not noise). The **split-half diagnostic answers the question C2
was meant to ask: all five slot channels agree between independent angular
halves to 2.4–4.5%** — the twisted channels ARE converged. By the
registration's letter, a failed control routes to Exit 4, and that verdict
stands; the table below is therefore labeled converged-but-provisional.

### 6.3 The charge-resolved table (F1, flux weight, normalized by |BC^(1)|)

| block | c0 | c1 | c2 |
|---|---:|---:|---:|
| AA | 574.41 | 0.068 | 0.068 |
| BB | 12.52 | 0.887 | 0.887 |
| CC | 2.71 | 0.263 | 0.263 |
| AB | 0.294 | **1.738** | 0.238 |
| BC | 0.373 | **1.000** | 0.316 |
| CA | 0.336 | **2.750** | 0.106 |

|BC^(1)| = 2.0805e-3 (absolute). Derived entries (§1.4/§5-v2 dictionary):
(|d1|, |d2|, |b1|, |b2|) = (0.887, 0.263, 0.238, 0.336); aggregate
**0.431** vs data-implied 0.6006 and charge-blind 0.513. T-N1/2/3 FAIL
(T-N2 devs 14/66/27/36%); T-N4 passes (spread 2.42, d-dominance).

### 6.4 The two structural findings (the gate's real content)

1. **The κ-channels carry an O(1) kinematic background, and the unit is a
   κ-channel.** The witness algebra proves z-independent covariant
   coherence lands exactly at label κ; measured κ-channels: AB^(1) = 1.74,
   CA^(1) = 2.75, BC^(1) ≡ 1 — the bridge κ-channels, which the committed
   texture says should host ZEROS, are the LARGEST cross-block entries.
   So BC^(1) = kinematic background + unit-P content, inseparable by any
   functional of P alone ⟹ the derived normalization inherits an unknown
   O(1) contamination. Direction check: an inflated unit suppresses all
   four ratios — and the derived aggregate (0.431) indeed sits BELOW both
   the charge-blind value and the data. Consistent, but not quantified —
   quantifying it requires a background reference this gate does not own.
2. **Sesquilinear functionals of P are sum-charge-blind and, on diagonal
   blocks, winding-sign-blind** (BB/CC c1 = c2 exactly, conjugation-
   forced). The Majorana SUM charge is simply not a functional of the
   kernel projector — §5-v2 already established this analytically; the
   diagonal sign-blindness is its numerical echo, and it re-derives a
   458-class invisibility in the twisted-Gram language. Read naively as
   (d1, d2), the BB/CC charged magnitudes (0.887 vs 0.263) violate the
   torsion 2+1 equality at split 1.08 — recorded as a FAILURE OF THE
   NAIVE DIAGONAL READING, not as a physics claim about d1/d2.

**Additional recorded facts:** BC^(1) is genuinely dominant IN ITS BLOCK
(2.68× / 3.17×) — the one cross-block selection-rule row that behaved as
predicted; AA^(0) purity 8400×; the winding content across ALL channels is
O(0.1–0.4) — magnitude-class consistent with the 445 requirement but NOT
slot-selective (slotless windings 0.29–0.37 comparable to slot windings
0.24–0.34) ⟹ the cap winding structure does not single out the four
Majorana slots. **Φ_inv = 0.0000 — but every channel phase is exactly
zero: the functional output is REAL, so Φ_inv = 0 is REALITY-FORCED and
must NOT be quoted as an independent adjudication of the 462 fork or the
445 sign class (the g.540 lesson applies verbatim).** T-P's formal pass is
therefore vacated in substance.

### 6.5 Standing after this gate

The cap normalization remains UNDERIVED. The twisted-Gram route — the only
on-disk instrument not yet tried — is now CLOSED with reasons: (i)
κ-background confound on the unit channel, (ii) sum-charge blindness of
any functional of P. Gate 458's conclusion is reinforced from a second,
independent direction: the honest route to the normalization runs through
the actual wall-operator wavefunctions and their ANTILINEAR Majorana
pairing — i.e. the parked Gate-465 spatial package. Named successor
candidates (each needs its own registration): (a) a covariant-reference
background subtraction for the κ-channels, IF a committed reference
configuration can be identified; (b) the spatial package (the park
stands). The 470 C1 miss (0.6006 vs 0.513) is UNCHANGED; rows 2/10
unchanged; JUNO wiring unchanged; the census 8→4 reduction remains
unexecuted.

Next free script: 543.
