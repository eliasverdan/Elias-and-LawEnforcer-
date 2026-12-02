# Scoping EMJ: can the emergence of gravity leave behind D5's complex structure? (15 November 2026)

*The author proposed that the deeper theory is tied to the emergence of gravity itself, before or at the big bang. The
author also asked: "we previously had a big bang signature transition hartle hawking no boundary result, but this was
retracted. maybe it's worth looking at it again? we should definitely look at the suggestions you made though".*

- *Files (this folder):*
  - *`BRIEF.txt`, frozen 14 Nov 23:32 UTC before any agent ran; `FREEZE_WITNESS.txt` (sha256 6c547d0a…698c).*
  - *`working/REPORT_G.txt`: Agent G, geometry, E1–E3; scripts in `working/G/`.*
  - *`working/REPORT_H.txt`: Agent H, the retracted line and the literature, E4–E5; scripts in `working/H/`.*
  - *`DISPOSITIONS.txt`.*
- *Refereed 15 Nov at the author's request (`working/REFEREE.txt`, own code in `working/REF/`): MUST 2, SHOULD 5,
  MINOR 8. All accepted (`DISPOSITIONS.txt`). Both verdicts stand. The text below is the corrected version, and the
  record lines of §3 are applied.*
- *Tags: [R] record; [C] computed here; [A] short argument here; [L] literature; [I] inference.*

## 0. Short answer

- **Verdict EMJ: CLOSED.** All four kill conditions hold. Both agents reached this independently.
  - K1: no complex structure of D5's class is canonical at any end, and no natural Euclidean structure induces one.
  - K2: every candidate picks a direction in space.
  - K3: the hand-over to the internal sector needs a declared coupling.
  - K4: no Euclidean saddle selects one.
- **The retracted line: STAYS-RETRACTED** (Agent H).
  - No withdrawn claim reopens. Claims 1–6 stay withdrawn, claim 7 stays replaced, claim 8 is dead, and 9a–d stay not
    adopted.
  - Test G stays CONDITIONAL: the lapse contour decides the weight, and J is only a datum at a point of the fibre.
  - The "SO(10) timeless phase" stays not adopted. A J picked SO(10)-symmetrically misses D5's class with probability
    one, and the slice also carries the majorant, so its full stabiliser is PS.
  - The no-boundary weight's preference for short histories (e^{O(10¹¹)}) is untouched.
- **Why the idea fails.** Three structural facts. The first two sharpen record results (referee S1): Test 3 and
  Follow-on C of 16 Sep, and the time-direction note.
  1. **D5's complex structure needs a Lorentzian base** [A + C, Agent H, 20/20 checks; Agent G].
     - An orthogonal complex structure exists only when both numbers in the fibre's signature are even.
     - At λ = −½ (any λ < −¼) the geometric fibre is (6,4) over a Lorentzian base, (9,1) over a Euclidean base and
       (5,5) over a split-signature base. So on the geometric fibre D5's class exists only over a Lorentzian base.
     - In the main session's 14 Nov wording, "Euclidean class" meant the definite subspaces of the majorant, not a
       Euclidean region.
     - The geometric Euclidean fibre cannot hold such a structure. The convergent Euclidean slice V₊ ⊕ iV₋ can, but
       only relative to the time direction, and nothing there fixes one (referee M2).
     - D5's class is defined as majorant-commuting J (a pure spinor in the right-handed PS block). Real index 0 follows
       but does not define it (S3).
  2. **Every D5-class complex structure determines an oriented spatial axis and a shear** [A + C, Agent G; confirmed
     by the referee]. Each one determines, covariantly, n = J ĝ (ĝ = g/2) and a unit shear σ = J ℓ̂
     (ℓ̂ = (g + 4uu)/√12). Its stabiliser among the observer's rotations lies in SO(2)_n.
     - So any spacetime structure that supplies one picks a preferred direction in space.
     - This is consistent with the separated reading (vii): in a soldered reading D5 would be a spatial anisotropy
       (S5).
  3. **What the transition does supply canonically is the majorant**, the time direction, and so the Pati–Salam type
     (time-direction note l.19-27; the no-boundary hemisphere supplies it too). The next step down, from PS to the
     Standard Model through D5, needs a choice that includes an oriented spatial axis. A rotation-invariant geometry
     cannot supply that.
- **For the author's thesis** [I]. The emergence of gravity can account for the gauge group: the time direction picks
  Pati–Salam. It cannot account for the vacuum choice D5, which is a spatial-axis datum in spacetime terms.
  - So whatever sets D5 must live in the internal sector, not in spacetime geometry.
  - Or it must break rotations only transiently, and then hand the choice over through a coupling, which the record
    would count as declared.
  - The deeper theory, if there is one, needs an internal ingredient beyond the emergence of the metric.

## 1. Results

**E1, the three ends** (Agent G):

| End | Compatible J's | Commuting with the majorant | D5's class | Fixed by symmetry? |
|---|---|---|---|---|
| Lorentzian (6,4) | O(6,4)/U(3,2): 4 components, dim 20 | 4 classes, each CP³ × CP¹ (dim 8) | one of the 4 | no; nor by SO₀(1,3), an observer's SO(3) or E(2) [R: RESULTS_2026-09-16_tests.md l.86-104] |
| Rotated tetrad end V₊ ⊕ iV₋ (10,0) | SO(10)/U(5): 2 × 20 | the same CP³ × CP¹ | the same, in the shared compact part | no; not by SO(10), PS or SO(4)_E |
| Euclidean (9,1) | none (p odd) | — | — | every pure spinor has real index 1; D5-type ones become null structures |

All 8 parameters stay free at every end.

**E2, Euclidean structures** (Agent G):

| Structure | What it induces on Sym²(T*M) | D5's class? | What it breaks |
|---|---|---|---|
| Kähler | I alone: a J on the wrong 6-plane only. With a time direction u: the axis n = Iu, hence a D5-class J up to discrete signs (referee S2) | only with u and an axis, which is K2 | rotations, down to SO(2) |
| Hyperkähler / self-dual | no invariant J | no | a full spatial triad |
| Twistor space | the whole S² of choices, with no section | no | nothing |
| Spin structure / Weyl spinors | reduces to the Kähler or hyperkähler row | no | as those rows |
| A Weyl pair | pure fibre spinors ψ⊗χ³ mixing L and R; null in the Lorentzian region (real index 2 or 4) | no | rotations, down to an axis |
| No-boundary hemisphere | no invariant J; supplies the time direction u, hence the PS type | no | nothing |

Under tunnelling the Kähler–Einstein saddles CP² and S² × S² would win, but neither induces a D5-class J. CP² carries a
complex structure and an orientation, but it is not spin and is suppressed by about e^{5×10¹¹} (Agent H).

**E3, the hand-over** (Agent G):
- Reading (vii), a separated gauge bundle, has no channel. A hand-over needs a declared coupling.
- In the minimal soldered theory a transported J is pure gauge.
- A rotation-invariant Majorana composite is never rank one, so never D5, and it always breaks colour.
  - Scope: solderings aligned with an observer. This answers the question the soldering-numbers scoping left open
    (`../soldering_numbers_scoping_2026-10-29/`, l.421).
  - Corrected by the referee (M1): the invariants form a 2-dimensional space whose elements have rank 8, 5 or 3, not
    always 8. Each Lorentz-invariant 5-form alone has rank 8. A real mixture reaches rank 3 at φ₋/φ₊ = 2 ∓ √3.

**E4–E5, the retracted line and the literature** (Agent H):
- No J lies on the 13 Oct path or in the sampled KSW interior (421 metrics; not a proof). One appears only at the
  Lorentzian boundary.
- At the Euclidean end, pure spinors appear only as degenerate boundary points of the space of contours, all J alike,
  and the integral does not depend on the slice.
- No source has a Euclidean or pre-geometric phase select an internal complex structure or pure spinor. The closest
  are:
  - Wetterich (hep-th/0405223; 2101.11519): the ground state selects the signature.
  - Woit (2104.05099): the imaginary-time direction plays the Higgs role, by identifying a spacetime SU(2) with an
    internal one.
  - Alexander–Marcianò–Smolin (1212.5246): chirality is fixed by their choice of solution.
  - Riemannian Goldberg–Sachs, and CP²: a J on spacetime, for special metrics only.
  - Ellis et al. 1992, Dray–Manogue–Tucker and Hayward say nothing on this.
- Things that cut against the closure, none of which helps:
  - The interior of the pencil hosts exactly D5's class. This is Test U(a) again.
  - The no-boundary weight would hugely amplify any parity breaking put into the couplings. That relocates the input;
    it does not derive it.
  - An axis that existed only during a Euclidean phase would escape K2's persistence clause. It would still need K3's
    declared hand-over.

## 2. Record remark

`../early_universe_selection_2026-10-31/REPORT.txt` l.32-34 calls a J PS-invariant. It is not (Agent G). That report's
conclusion stands.

## 3. Record lines (refereed, then applied 15 Nov at the author's instruction, "yes check them")

**Applied, with the referee's exact texts (REFEREE.txt §7):**
- SPEC J3: a dated sub-bullet after the "point datum" bullet.
- `../soldering_numbers_scoping_2026-10-29/NOTE.md`, below l.421: the rank result, corrected and scoped. The file keeps
  its CRLF endings.
- `../early_universe_selection_2026-10-31/REPORT.txt`: "a J" deleted from l.32, plus a dated correction.
- `../signature_transition_2026-10-13/NOTE.md`: a dated STAYS-RETRACTED block at the end of §0.

The proposals before the referee follow, superseded where they differ.

1. **SPEC J3, or the state-structure note §0** (D5's point datum):
   - an orthogonal J of D5's class exists only when the fibre's signature splits even–even, so only over a Lorentzian
     base;
   - every such J fixes an oriented spatial axis and a shear in the fibre, so a spacetime structure that supplies one
     breaks rotations;
   - so the separated reading is needed, and the emergence of gravity supplies the PS type but not D5.
2. **The soldering-numbers scoping, l.421:** the open question is answered. A rotation-invariant Majorana composite has
   rank 8.
3. **The early-universe-selection report, l.32-34:** correct "J PS-invariant".
4. **The signature-transition note:** a dated line saying the 15 Nov second look (this note) found that no retracted
   claim reopens.
