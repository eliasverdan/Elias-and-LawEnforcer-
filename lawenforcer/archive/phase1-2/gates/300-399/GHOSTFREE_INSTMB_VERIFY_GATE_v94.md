# prop:ghost-free and prop:inst-mb verified: the needs-computation set closes (v94)

**Gate 379 - 2026-07-30**
**Certificate:** `scripts/379_ghostfree_instmb_verify.py` (6/6)
**Addresses:** ledger items C3 (`prop:ghost-free`) and C5 (`prop:inst-mb`)

---

## Both were already repaired

**C3.** The ledger objected that `prop:ghost-free` was built on the pre-SC249
assembly that `rem:SC249-a4-erratum` retracts, that the corrected E-sign flips the
`|Riem|^2` content negative and undermines the non-tachyonic claim, that the
`-1/2` `a_2` weight rescales the numbers, and that the erratum's scope clause
omitted this consumer.

All four are addressed in the current text. The proposition uses the corrected
convention `E = -R/4`, `tr Omega^2 = -(1/8)|Riem|^2`; both `a_2 = -R/12` and
`c_C2 = -(9/2)/360` are negative, so their ratio is positive and the mode is
non-tachyonic *because* of the correction rather than despite it; the band is
rescaled `0.7-2.9 -> 0.4-1.7`. And `rem:SC249-a4-erratum`'s clause (iv) now names
"the Stelle-ghost coefficient of Proposition `prop:ghost-free`".

**C5.** The ledger objected that `eq:S-frac`'s exponent `6.7` appeared nowhere
else and matched neither the retired nor the live coupling. The current text
evaluates at the live determinant-slaved `g = 0.663`, giving `7.5`, and records
the retired evaluation separately.

## Independent verification

**X1 -- the Gilkey triple**, from the standard `a_4` formula with `E = -R/4` and
`tr Omega^2 = -(1/8)|Riem|^2`, in exact rationals:

    alpha = 5 + 60(-1/4) + 180(1/16) = 5/4        paper 5/4
    beta  = -2                                     paper -2
    gamma = 2 + 30(-1/8) = -7/4                    paper -7/4

**X2 -- the anomaly basis.** Solving
`alpha R^2 + beta|Ric|^2 + gamma|Riem|^2 = c_C2 C^2 + c_E4 E_4 + c_R2 R^2`:

    c_C2 = -9/2 ,   c_E4 = 11/4 ,   c_R2 = 0

exactly. **The vanishing `c_R2` is the SC249 no-Starobinsky result**, recovered
here independently.

**X3 -- the two textbook anchors.** Per Dirac fermion (four components):

    |c_C2| x 4/360 = 1/20   = textbook 6/120
     c_E4  x 4/360 = 11/360 = textbook 11/360

Both reproduce exactly. This is a genuine double anchor on the convention: the
Weyl and Euler trace-anomaly charges of a Dirac fermion are standard, and the
corrected Gilkey assembly lands on both.

**X4 -- the ghost.** `a_2/(2 c_C2) = (-1/12)/(2(-9/2)/360) = 10/3` exactly,
positive because both inputs are negative. Band rescale
`sqrt((10/3)/10.2) = 0.5717`, giving `0.7 -> 0.400` and `2.9 -> 1.658`, i.e. the
quoted `0.4-1.7` at one-decimal precision.

**X5 -- the instanton.** `CS_SU(4)(W_4) = 1/6 - 1/8 = 1/24` exactly;
`b_0 = 44/3 - (2/3)(6+16) = 0` exactly; `S_frac(0.663) = 7.4843`;
`y_d = 8 e^{-7.5} = 4.42e-3`; `m_b ~ 0.770` GeV against the observed `~1` GeV.
The `m_b/m_t ~ 4.4e-3` sits a factor `2.3` below the observed `1/100` -- within an
order of magnitude, as claimed.

---

## One observation, not fixed

The **retired** pair is internally inconsistent: the text quotes `g ~ 0.58` with
`S_frac ~ 9.63`, but `g = 0.58` gives `9.78`; `9.63` requires `g = 0.5845`. A 1.5%
discrepancy in a value that is explicitly retired and that nothing depends on.

**Left for the author.** The 2026-07-16 ledger quotes the same pair, so the
rounding is inherited rather than introduced, and deciding which of the two is
canonical is a judgement about the retired evaluation, not a mechanical fix. It is
recorded here so it is not rediscovered.

*(A note on this gate's own X4: it first failed on a tolerance I had set tighter
than the precision the paper quotes -- `2.9 x 0.5717 = 1.658` rounds to `1.7`, but
the check demanded agreement to `0.03`. The tolerance was corrected to
one-decimal rounding. The paper was not changed.)*

---

## The needs-computation set is now closed

| item | status |
|---|---|
| C1 `prop:small-p-instability` | repaired; verified (Gate 377) |
| C2 `prop:large-p-instability` | repaired; verified (Gate 377) |
| C3 `prop:ghost-free` | repaired; **verified** (this gate) |
| C4 `prop:coset-killing-norms` | repaired; verified + residual normalisation fixed (Gate 378) |
| C5 `prop:inst-mb` | repaired; **verified** (this gate) |
| C6 `prop:gauge-signature` | repaired; verified (Gate 378) |

All six of the ledger's "referee kills the paper on these first" items are closed:
every one had already been repaired in the text, and all six repairs are now
independently confirmed correct. Two small residual defects were found in the
process and one was fixed (the coset table's mixed normalisation); the other is
recorded above.

**What remains of the 2026-07-16 ledger:** the 12 needs-author-judgement items
(the SUSY premise is the largest) and the 1 restructure. Neither is a computation.
