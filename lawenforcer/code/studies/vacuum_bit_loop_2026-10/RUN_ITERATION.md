# Brief: run one iteration of the vacuum-bit idea loop

*Self-contained. A fresh session can run an iteration from this file alone. Working directory: the repository root.*

## Context, in brief

- **What the programme has.** It derives the Standard Model's kinematics from the λ = −½ DeWitt fibre of signature (6,4)
  (only the sign λ < −¼ carries content; SPEC K4):
  - the Pati–Salam type;
  - left–right parity as spacetime parity;
  - the spin–Pati–Salam global form.
- **What it lacks: the dynamics.** Its smallest missing piece is the vacuum bit (`TARGET.md`): why the Majorana condensate
  sits on the product orbit. Every route the record has tried is closed, declared or generic. Two routes stay open
  only as declared input:
  - H13: a bosonic term that the fermions do not induce;
  - H22†: a sector chosen without minimising an energy.
- **The author's standing decisions.**
  - Strict K2 is kept, and the separated reading is the baseline.
  - The λ line is closed. No §9-style numerology.
  - The dynamics must come from outside the bundle.
  - Never state any claim about reality beyond the record.

## Steps

1. **Read** `TARGET.md`, `SCREENS.md`, `CLOSED.md` and `LEDGER.md` in this folder. If they are not enough, read the
   compilations in `working/`.
2. **Propose 5–10 new ideas.** Write each one as a card:
   - ID: I<iteration>-<nn>;
   - output: the product orbit, B-I-I, or the sign of κ, η or a named coupling;
   - mechanism: at most three sentences;
   - door: the hypothesis of BP §1.3 that it drops;
   - bundle lever: the (6,4) sign, LR parity as spacetime parity, the spin–PS gluing, one 16 per family, KO-6, Majorana–Weyl, the join, or none;
   - novelty: why it is not in `CLOSED.md` or `LEDGER.md`.
   Draw on outside fields and on the record's open seams (the "Left open by the record" table in `CLOSED.md`). Don't pad
   with ideas you already expect to be closed. Mind ITER_01's lessons: the fibre's signs do not split the 126, and a
   principle phrased through V₊ alone is generic.
3. **Check the record** for every card.
   - Grep `spectral_route_2026-09/notes/`, `spectral_route_2026-09/RESULTS_*.md`, `restatement_paper/` and
     `gauge_metric_paper/` for its keywords and for the nearest CLOSED entries.
   - Read BP §3.1, ASA §1, CGB, GBM, DN §0 and RS rem:principles where they are relevant (aliases in
     `working/C_screens.txt`).
   - If the record covers a card, give it the record's verdict and the file. A card the record lists as UNTESTED with a
     stated decider passes this step.
   - If you delegate the grep, use at most 3 concurrent deep-reading agents, and have them write plain `.txt` into
     `working/`.
4. **Screen** each remaining card with `SCREENS.md` C0–C12, in order, including C2″ (evaluate on D5 and its
   competitors).
   - Stop at the first FAIL, and note any later screens the card would also fail.
   - Write the verdict in the record's vocabulary: CLOSED-BY-RECORD, CLOSED-NEW, MODEL-BUILDING, OPEN-GENERIC,
     REFORMULATION, UNCLEAR or OPEN-SPECIFIC.
5. **Give each survivor** (UNCLEAR, or OPEN-SPECIFIC candidate) its cheapest decisive check, with a time estimate and a
   kill condition.
   - Don't run a computation that decides a verdict until a frozen protocol exists (SCREENS C13).
   - Exact algebra or a literature read may be done at once, labelled post hoc.
6. **Write the iteration up.**
   - Append the cards to `LEDGER.md` (one row each).
   - Write `iterations/ITER_<nn>.md`: the cards, the screening, the survivors and their checks, and any lesson for the
     next iteration.
   - Have an independent referee check the verdicts against the record. Apply the dispositions.
7. **Commit nothing, and propagate nothing to the record.** Report to the author:
   - kills, one line each;
   - survivors, with their checks;
   - what to try next.

## Done looks like

- The new rows are in `LEDGER.md`, and `iterations/ITER_<nn>.md` is written and refereed.
- Every verdict cites the record or the screen that decided it.
- Survivors have frozen-protocol-ready checks.
