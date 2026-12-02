# DeWitt signature table and coset Killing norms: verified, one residual defect fixed (v94)

**Gate 378 - 2026-07-30**
**Certificate:** `scripts/378_dewitt_signature_killing_norms.py` (4/4)
**Addresses:** ledger items C6 (`prop:gauge-signature`) and C4 (`prop:coset-killing-norms`)

---

## Both items were already repaired

**C6 `prop:gauge-signature`.** The ledger objected that rows 3-4 were wrong:
`(2,2)` should give `(5,5)` not "(7,3) or (8,2)", and `(0,4)` must give `(9,1)`
not `(4,6)`. The current table reads `(5,5)` and `(9,1)`, and the proof supplies
the reason for the latter -- `G_lambda` is *quadratic* in `g^{-1}`, so `g -> -g`
leaves it pointwise identical and `(0,4)` reproduces the `(4,0)` result.

**C4 `prop:coset-killing-norms`.** The ledger objected that the proof aborted
mid-display, derived `0` where it asserted `-8`, never computed the trace-mode
norm, and that the table totalled `(7,3)` against the stated `(6,4)`. All four are
repaired: the `A_0i` norm is now derived as `-8` with an explicit note that "the
earlier `eta_ii + eta_00 = 0` used the wrong relative sign", the trace mode is
computed, and the table totals `(6,4)`.

## Independent verification

**W1 -- the signature table.** Direct diagonalisation of the `10x10` DeWitt Gram
matrix at `lambda = -1/2`, all four base signatures:

| base | computed | table |
|---|---|---|
| `(1,3)` Lorentzian | **(6,4)** | (6,4) |
| `(4,0)` Euclidean | **(9,1)** | (9,1) |
| `(2,2)` split | **(5,5)** | (5,5) |
| `(0,4)` | **(9,1)** | (9,1) |

All four reproduce.

**W2 -- the off-diagonal Killing norms.** `S_ij = E_ij + E_ji` gives exactly
`+8.000`; `A_0i = E_0i - E_i0` gives exactly `-8.000`; the individual
`D_mu = E_mu,mu` gives `+2.000`, matching the proof's own derivation.

**W4 -- the total.** Over an explicit ten-generator basis the coset signature is
`(6,4)`, as stated.

## The residual defect, now fixed

`W3` found a genuine inconsistency the ledger had not isolated. The diagonal
sector's Gram matrix in the `D_mu = E_mu,mu` basis is

    G(xi_{D_mu}, xi_{D_nu}) = 4 delta_{mu,nu} - 2 ,

with eigenvalues `(+4, +4, +4, -4)` -- signature `(3,1)`, as the proof claims. But
the **table quoted `+2` and `-2`**. Those are the raw single-generator norm
`G(xi_{D_mu}, xi_{D_mu}) = +2` and `2 x (1+4 lambda) = -2` respectively -- neither
is an eigenvalue, and neither is in the same convention as the `+8` / `-8` of the
off-diagonal rows, which *are* raw norms.

The `D_mu` are not mutually `G`-orthogonal, so `+2` is not the norm of any
traceless-diagonal direction; the eigenvalues are.

**Fix applied.** The diagonal rows now read `+4` and `-4`, and a normalisation
paragraph states the convention explicitly: off-diagonal rows are raw generator
norms, diagonal rows are Gram eigenvalues, and the individual `+2` computed in the
proof is flagged as not being a traceless-diagonal norm. The `(6,4)` count is now
manifest from the table itself (`3+3` positive against `1+3` negative).

Nothing load-bearing changes: the signature was `(6,4)` before and after, and
`prop:sig` is untouched.

**Verification of the edit:** rebuilt to 428 pages, zero undefined references, no
errors.

---

## Ledger status after gates 377 and 378

Of the 6 needs-computation items:

| item | status |
|---|---|
| C1 `prop:small-p-instability` | repaired in text; **verified** (Gate 377) |
| C2 `prop:large-p-instability` | repaired in text; **verified** (Gate 377) |
| C4 `prop:coset-killing-norms` | repaired in text; **verified, plus one residual normalisation defect fixed** (this gate) |
| C6 `prop:gauge-signature` | repaired in text; **verified** (this gate) |
| C3 `prop:ghost-free` | **open** -- built on the pre-SC249 assembly; needs recomputation or bracketing, and the erratum's consumer list needs the addition |
| C5 `prop:inst-mb` | **open** -- exponent 6.7 matches neither the retired `g=0.58` (9.63) nor the live `g=0.663` (7.5) |

C3 and C5 are the two that remain, and both are genuine recomputations rather than
text repairs.

---

*Cross-check (same day, second session): gate 380
(`DEWITT_KILLING_EXACT_RECHECK_GATE_v94.md`, 33/33) reproduces every number
above in exact rational arithmetic (congruence signatures over Fractions, no
floats), and fixes the one residual this gate left — the proof body's
mixed-convention "G = −2 … partners keep G = +2" sentence, now stated as raw
−16 = 16(1+4λ) with Gram eigenvalues ∓4. C3/C5 were closed by gate 379 later
the same day.*
