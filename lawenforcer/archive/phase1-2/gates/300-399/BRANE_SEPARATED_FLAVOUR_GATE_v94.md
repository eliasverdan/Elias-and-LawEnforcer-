> # PARTLY STALE — the B6 flag is WITHDRAWN
> **Withdrawn:** Gate 372's B6 flag. There was nothing inconsistent to
> reconcile. **Stands:** the brane-separated flavour analysis and the mirror
> failure. **Successor:** `THETA_ELL_ACCOUNTS_RECONCILED_GATE_v94.md` (gate
> 373, 5/5 — NO CONTRADICTION).

# Flavour on the brane-separated structure: the mirror failure (v94)

**Gate 372 - 2026-07-29**
**Certificate:** `scripts/372_brane_separated_flavour_test.py` (5/5)
**Follows:** `FLAVOUR_STRUCTURES_RECONCILED_GATE_v94.md` (Gate 371)

---

## Result

Gate 371 identified brane separation as the commitment the paper actually makes,
and named the test Gates 353-370 should have run: general Dirac matrices on a
single graded sector. Run, it fails in the mirror image of the two-spurion branch.

**B1. A single graded sector gives masses and no mixing at all.** For a
generalised permutation, `Y Y^dag` is *exactly* diagonal (verified to 1e-16 over
300 draws), so `U_f` is a permutation and `CKM = U_u^dag U_d` is a permutation
matrix: every angle is 0 or 1, never 0.225.

**B2. The charged masses are not where it fails.** A generalised permutation with
moduli `(|a|,|b|,|c|)` has singular values exactly `{|a|,|b|,|c|}`, so the nine
charged masses are reproduced to machine zero. Nine moduli, nine masses -- exact,
and entirely unpredictive.

**B3/B4. Restoring the Cabibbo angle needs a sub-leading sector ~1000x too large.**

| second-sector weight `delta` | median \|CKM\|₁₂ |
|---:|---:|
| **1e-4** (the monolith's `e^{-S_frac}`) | **7.7e-4** |
| 1e-3 | 7.7e-3 |
| 1e-2 | 0.076 |
| 0.03 | 0.213 |
| **0.1** | **0.451** |

At the monolith's own instanton suppression the Cabibbo angle comes out at
`7.7e-4`, four orders of magnitude below the observed 0.225. Reaching 0.225 needs
`delta ~ 0.1`, about **1000x** the suppression the monolith invokes to keep
`U_ell` a permutation.

---

## The structural statement, covering both branches

Both branches are governed by **one quantity**: the weight of the second graded
sector.

| `delta` | consequence |
|---|---|
| `-> 0` | `Y Y^dag` exactly diagonal. `U_ell` a permutation, `U_nu = R_23(pi/4)` maximal -- **and CKM a permutation matrix, no Cabibbo angle** |
| `~ O(1)` | mixing angles of the observed size -- **and the generalised-permutation form gone**, taking the permutation `U_ell` and maximal `theta_23` with it (Gate 369: 0.135) |

The observed world wants `delta ~ 0.2` for the Cabibbo angle and `delta ~ 1e-4`
for the permutation structure. **These are the same parameter.**

So Z3 grading alone cannot deliver both the observed quark mixing and the
maximal-mixing lepton structure. The two requirements differ by roughly three
orders of magnitude in the single weight that controls them. This is not a
statement about either branch's fit quality; it is a property of the grading.

---

## An internal composite worth naming

The monolith derives `U_ell = permutation` from the instanton expansion, stating
the sub-leading mixing is *"of order `e^{-S_frac} ~ 1e-4` --- negligible for all
PMNS angles"*. But the reactor-Cabibbo relation it then quotes,
`sin(theta_13) = sin(theta_ell)/sqrt2`, needs `theta_ell ~ theta_C`, i.e.
`sin(theta_ell) = 0.225`. With `sin(theta_ell) = 1e-4` the relation would predict
`sin(theta_13) = 7.1e-5` against an observed 0.149.

So `theta_ell` has **two accounts** in the paper: the orbifold/instanton one (a
permutation, mixing `1e-4`) and the A4/GST rank-one Schur texture that supplies
the Cabibbo angle elsewhere. Script 139 uses the second while the `U_nu`
derivation uses the first.

**This gate does not adjudicate that.** Whether the two accounts describe the same
`M_ell` is a question about the paper's own internal structure, and answering it
needs a reading of the A4/GST construction rather than a numerical test. It is
named as the next thing to check, and it is now the sharpest open item in the
flavour sector -- because unlike everything in Gates 353-370, it concerns a
possible inconsistency *within* the committed chain rather than the fate of an
exploratory branch.

---

## Where this leaves the flavour sector

Three structures have now been tested against the same observables:

| structure | charged masses | CKM | `theta_23` |
|---|---|---|---|
| two-spurion `H_15`, unified L/R | fits exactly | right order | **0.135**, wrong |
| brane-separated, one sector | fits exactly (unpredictively) | **permutation, zero** | maximal |
| brane-separated, `delta ~ 0.1` | fits | **0.225 recovered** | permutation form lost |

No configuration gives both. The obstruction is not in any one branch but in the
Z3 grading's single mixing parameter, and escaping it requires a second source of
flavour structure that is not the deck Z3 -- which is what the A4/GST construction
is presumably for, and why reconciling the two `theta_ell` accounts matters.
