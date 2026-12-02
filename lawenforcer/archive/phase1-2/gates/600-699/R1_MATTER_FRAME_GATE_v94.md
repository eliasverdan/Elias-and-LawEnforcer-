> # PARTLY STALE — the "five deck-neutral states" headline is the SU(4)-restricted reading; corrected by Gate 672 (banner applied 2026-08-21, authorized author batch)
> **Withdrawn:** the phrase "five of the eleven 10+1 states are provably
> immune to the committed Z3."  Under the committed FULL TRIPLE
> `W = (diag(ω,ω,ω,1), I, diag(ω,ω²))` (chain L5) the (1,2,2) is
> deck-CHARGED `{ω,ω,ω²,ω²}` and exactly ONE 10+1 state is immune (the
> SO(10)-singlet).  The five-state count is correct only for the
> SU(4)-restricted reading this gate's certificate implemented
> (`w = [1, 1, 1, 0]`), i.e. for "any SU(4) Z3 Wilson line".
> **Stands:** EXIT N itself, STRENGTHENED — discharge still requires new
> input, and Gate 672 (`R1_SEARCH_GATE_v94.md`, 22/22, EXIT E,
> `sc672-ba9c672ad79ebcbcf790`) proved the stronger statement: NO single
> projection datum in the enumerated classes separates the 10+1 from the
> 16 (every Z3 sector mixes them; 729-character exhaustion; T*-holonomy
> menu; multiplicity semantics).

# Gate 669: R1 — can the committed Z3 project out the 10+1 of the 27? (v94)

**Planned certificate:** `scripts/669_r1_matter_frame.py`

**Registration frozen on 2026-08-20.**  Read-only inputs: the 668 note,
`canon/LOGICAL_CHAIN_v94.md`.  Question: does the committed record contain a
mechanism removing the 10+1 of a would-be 27 (leaving the 16), as a
heterotic identification requires?

**Scout disclosed — expected EXIT N (residue stands, SHARPENED).**  The
committed Wilson line is `W = diag(w,w,w,1)`.  Under PS, `10 = (6,1,1) +
(1,2,2)` and the E6-singlet is PS-neutral.  Computing W-charges: the 6
carries charges `{w^2 x3, w x3}` (no neutral), but `(1,2,2)` (4 states) and
the singlet (1 state) are SU(4)-singlets, hence DECK-NEUTRAL.  **A Z3
projection cannot remove deck-neutral states: five of the eleven 10+1
states are provably immune to the committed Z3 (or any Z3 Wilson line in
SU(4)).**  Discharge of R1 therefore requires structure beyond the
committed record (a second Wilson line, a different E6 embedding, or
orbifold rotation data) — new input, priced as such.  Registered blind: the
charge computation and quotations.

## Registered exits
1. **EXIT N — RESIDUE STANDS, SHARPENED** (deck-neutral 10+1 components
   exhibited; committed Z3 provably insufficient).
2. **EXIT D — DISCHARGED** (a committed removal mechanism found).
3. **EXIT H/P.**

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-20)

```text
4/4 checks passed -- FIRST RUN
EXIT N -- RESIDUE STANDS, SHARPENED
COMMON_ID=sc669-f008dd6b94c1d7e8d5ea
```

The 6 of SU(4) carries charges {w^2 x3, w x3} (no neutral); (1,2,2) and the
E6-singlet contribute FIVE deck-neutral states in the 10+1.  A Z3
projection cannot remove deck-neutral states: the committed Z3 -- or ANY
SU(4) Z3 Wilson line -- is provably insufficient.  R1 discharge requires
new input (second Wilson line / different E6 embedding / orbifold data).

## Correction (2026-08-21, authorized author batch)

See the banner.  The five-neutral count above is the SU(4)-restricted
reading; the full-triple reconciliation is machine-verified in
`scripts/672_r1_search.py` (checks S1-A/S1-B: the SU(4) reading
reproduces this gate exactly; the committed triple leaves only the
SO(10)-singlet immune, with the 16 census (5,10,1) and every sector
mixed) and recorded in `R1_SEARCH_GATE_v94.md`.  This corrective remark
was owed since Gate 672's evaluation record and is applied here on the
author's instruction.
