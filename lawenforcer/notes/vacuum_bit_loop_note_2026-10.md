# The vacuum-bit idea loop (option 3, started 16 October 2026)

*Exploratory, not pre-registered. This loop serves the author's option 3: designing a new framework for the dynamics,
aimed first at its smallest target. Nothing here edits the blueprint, SPEC.md, START_HERE.md, PAPERS.md, a paper or
canon/. Propagating results to the record is a separate turn. The wording stays at the record's level: kinematics
derived, dynamics declared.*

## What the loop is for

- **The target is the vacuum bit** (`TARGET.md`), the one declared condition that breaks Pati–Salam to the Standard
  Model (RS ass:vacuum, D5).
- **Why this target.**
  - It is the smallest piece of matter dynamics: one bit, technically natural.
  - The record leaves two routes to it (BP §5 item 4 and §8; the third, H9, closed by a theorem on 15 Oct).
    - H13 is a bosonic term the fermions do not induce.
    - H22† is a sector chosen without minimising an energy.

    Door 0 and H17 stay formally untested (X177, X57).
- **Why a loop and not a test.** The record has screened about thirty doors and more than a hundred mechanisms. What
  is missing is an idea, not a computation.
  - Ideas are cheap to state and the screens are sharp, so most ideas die in minutes.
  - Only a survivor earns a computation, frozen before it is run.

## Files

| file | contents |
|---|---|
| `TARGET.md` | the bit, its equivalent forms, its two halves, what each route must output, what counts as success |
| `SCREENS.md` | the screening checklist C0–C13, in order |
| `CLOSED.md` | every vacuum-selection idea the record has already examined, with its verdict: read before proposing |
| `LEDGER.md` | every idea the loop has considered, its first fatal screen and its verdict |
| `RUN_ITERATION.md` | a self-contained brief for running one iteration (any session can follow it) |
| `iterations/ITER_NN.md` | one write-up per iteration |
| `working/` | the readers' compilations (`A_target.txt`, `B_closed_register.txt`, `C_screens.txt`) and record checks |

## One iteration

1. **Read** TARGET, SCREENS, CLOSED and the LEDGER.
2. **Propose 5–10 ideas.** Each states:
   - what it outputs: the product orbit, the W_B sector, or the sign of a named coupling;
   - the mechanism, in at most three sentences;
   - the door it uses (BP §1.3);
   - the bundle lever it uses;
   - why it is not in CLOSED.
3. **Check the record** for each idea: keywords plus the nearest CLOSED entries. An idea already examined goes into
   the ledger with the record's verdict.
4. **Screen** in SCREENS order and stop at the first FAIL. Label each idea in the record's vocabulary.
5. **For each survivor**, write the cheapest decisive check (hours to a day) and its kill condition. If the check is a
   computation, freeze it first, as the record does for tests (SCREENS C13).
6. **Record** the iteration: update `LEDGER.md` and write `iterations/ITER_NN.md`.
7. **Report** each kill in one line, and each survivor with its check.

## Rules

- **Before proposing.** Check the record before proposing anything. Separate known from new, and cite only sources you
  have actually located.
- **Computations.** Use exact checks wherever a computation is claimed, and pre-register decisive computations.
- **Scope.**
  - Don't reopen the λ line (closed 16 Oct), and don't pursue §9-style numerology.
  - Strict K2 applies throughout, and the separated reading is the baseline.
- **Wording.** Never claim more than the record supports about reality.

## Status

- 16–17 Oct: set up, and iteration 1 run and refereed (`iterations/ITER_01.md`).
  - Thirteen ideas, no survivor: 7 CLOSED-BY-RECORD, 2 CLOSED-NEW, 3 MODEL-BUILDING, 1 REFORMULATION.
- 17 Oct: iteration 2 run and refereed (`iterations/ITER_02.md`).
  - O15 is closed: the gauge box's sign is right (MM), but it loses at the record's own W_B carriers.
  - Nine cards, no survivor: 2 CLOSED-BY-RECORD, 3 CLOSED-NEW, 3 MODEL-BUILDING, 1 REFORMULATION.
  - Proposed next: S3-a, S3-b, S3-d (ITER_02 §5).
- 17 Oct: iteration 3 run and refereed (`iterations/ITER_03.md`). It took up ITER_02's three seeds; no survivor.
  - **S3-d: CLOSED-NEW.** A-I-I wins in the computed orientation. In the flip, LR-complete light bulk 10s reproduce
    DN §3.4's window, but the flip is not a content.
  - **S3-b: MODEL-BUILDING.**
    - The spin-½ twist coefficient on L(3,1) is negative in NGE's functional.
    - One massless bulk multiplet of a B-unique fermionic K-type (36 or 84′, both SU(2)s non-trivial) selects W_B at
      one loop. But it drives g_R to a Landau pole near 2/R.
  - **S3-a: CLOSED-NEW.** Every bounded SO(6,4)-invariant quartic on the 126 is λQ₂², and for the others D5 is a saddle.
    Compact SO(10) can select D5; the (6,4) signature forbids it. The entangled cone point's stabiliser is so(4,3).
  - **Next.** Iteration 4 would need fresh cards. The standing record seeds are O13 and O14.
- 17 Oct: iteration 4 run and refereed (`iterations/ITER_04.md`). Four fresh cards and O13; no survivor.
  - **I4-01** (unitarity on the 126): **CLOSED-NEW.** It excludes D5 only when the 126 alone breaks a gauged
    SO(6,4), which lies inside NG-G3. In P3's own sequence it is vacuous.
  - **I4-02** (the index weight T_I): **REFORMULATION.** It picks B-I-I only with a declared S± orientation.
  - **I4-03** (³He-A-type feedback): **MODEL-BUILDING.**
  - **I4-04** (the least non-perturbative content): **MODEL-BUILDING.**
    - One bulk 36 plus 4–12 SU(2)-charged scalars selects W_B at one loop.
    - Over the KK tower it still reaches a pole near 4/R, and NGE's one loop is out of control in 190 of the 248
      cases.
  - **O13** (the exchange atlas on H): **MODEL-BUILDING**, with its kill condition not met.
    - Single channels fail in magnitude. The (35,1,5) alone cannot lift the quark-sextet tachyons at γ = 0.
    - Three heavy bosons in the su(8)-adjoint parts of HH†, (15,1,1) + (1,1,3) + (15,1,3), give a tree-level window
      at γ = 0. The bit then becomes the sign of the declared coupling combination η_eff = c₁ + c₃/2 − (3/2)c₁₃.
  - **Next:** S5-a′ (that window beyond tree level) and S5-b (a bundle source for the (15,1,3) and the sign of
    η_eff). Both stay model-building unless S5-b finds a natural source.
- 17 Oct: iteration 5 run and refereed (`iterations/ITER_05.md`). It took up S5-b, with a frozen protocol. S5-b finds
  no source, so S5-a′ was not run.
  - **I5-01a** (one coupling per Clifford grade): **REFORMULATION.**
    - The (15,1,3) lives in the fibre's 4-forms, the 210 of End(16) = 1 + 45 + 210.
    - η_eff = c₄₅ − c₂₁₀: D5 if and only if the fibre algebra's currents outweigh the 210. The ratio is free.
  - **I5-01b** (the uniform point): **CLOSED-NEW.** η_eff = 0; with the singlet there is no window.
  - **The windows are proved exactly** (the referee's theorem). D5 must beat E, the S-invertible decuplet and the
    rank-two colour T.
    - All three currents are indispensable at γ = 0.
    - No window is wider than 1/7.
  - **I5-02** (KK on N): **CLOSED-NEW.** The record's 12D content has no scalar (1,1,3), so there is no γ = 0 window
    for any couplings.
  - **Next:** O14 (CSDR), sharpened, or fresh cards. The su(8)-current line gives nothing at the structures examined.
- 18 Oct: iteration 6 run and refereed (`iterations/ITER_06.md`). Six fresh cards, no survivor: 3 CLOSED-BY-RECORD and 3
  CLOSED-NEW.
  - The H8 towers leave the couplings free (H8 Prop. 1; for finite-dimensional H no G-invariant vertex is linear in a
    tower).
  - The gauge tilt at the U(8) point has a regulator-dependent sign (P2 Q3).
  - W_B-twisted currents cannot act on zero modes.
  - The full even Clifford algebra breaks the reconstruction premise K1.
  - A loop-induced (15,1,3) fails in structure.
  - The widest-window principle selects the entangled point E.
  - **Next:** every open seed (S7-a, O14) is model-building. A strategy review of the loop is suggested.
