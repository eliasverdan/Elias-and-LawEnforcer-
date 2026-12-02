> # RETRACTED 2026-07-29 (same day, self-corrected)
> **Withdrawn:** this gate's conclusion, that the maximal-mixing result belongs
> on the input side of the ledger. Script 139 is a downstream consistency check
> on textures the monolith derives elsewhere, so the conclusion is wrong.
> **Stands:** the scope finding recorded below — that the two-spurion graded
> Yukawa model fitted through gates 353–370 does not appear in the monolith at
> all. Full correction follows.

> **CORRECTION (2026-07-29, same day).** The conclusion below -- that the maximal-mixing
> result "belongs on the input side of the ledger" -- is **WRONG and is retracted**.
> Script 139 does posit `m_nu` and `U_ell`, which E2 establishes correctly, but it is a
> downstream **consistency check** on textures the monolith derives elsewhere:
> Proposition~`prop:MR-texture` derives the `2+1` form of `M_R` from the Z3 selection rule
> given the charge assignment, and the leading instanton sector makes `M_ell` a generalised
> permutation so that `U_ell` is a permutation up to `O(e^{-S_frac}) ~ 1e-4`, with
> `theta_ell^12` supplied by `M_ell = M_d^T`.  Both are derivations inside the paper's own
> committed orbifold/instanton structure.
>
> The deeper error is one of scope, and it reaches back to Gate 353.  **The two-spurion
> graded Yukawa model fitted throughout Gates 353-370 does not appear in the monolith at
> all** (zero occurrences of "spurion", "two-spurion" or "graded Yukawa"; the 46 hits for
> `H_0` are the Hubble constant).  It was assembled in Gate 353 from the framework's
> ingredients -- the Pati-Salam two-Higgs structure plus the deck Z3 grading -- and the
> paper never commits to it.
>
> Consequently **no change to the monolith is warranted on account of Gates 353-370**, and
> none was made.  Those gates characterise an exploratory model; their failures do not
> refute the paper's PMNS claims and their successes do not confirm them.  What remains
> valid below is E1-E4 as measurements *of the exploratory model*, and the observation that
> its `U_ell` is a pure 1-2 rotation.

# Gate 369 vs script 139: the maximal-mixing claim starts from posited textures (v94)

**Gate 370 - 2026-07-29**
**Certificate:** `scripts/370_script139_direct_comparison.py` (5/5)
**Resolves:** the scope caveat raised in `THETA23_FORWARD_TEST_GATE_v94.md` (Gate 369)

---

## The caveat, and its resolution

Gate 369 found that fitting only the masses forces `sin^2 theta_23 = 0.1353`,
against script 139's 0.475. It flagged that this might refute the *implementation*
rather than the note's logic, and that a direct comparison would distinguish the
two. It does, and the answer is neither.

**Script 139 does not derive `m_nu` or `U_ell`. It posits both.**

    m_nu = -[[a2_Mee, 0, 0], [0, 0, bc_Mtm], [0, bc_Mtm, 0]]
    a2_Mee = 0.5, bc_Mtm = 1.0        # the script's own words: "arbitrary nonzero"
    U    = R12(theta_ell).T @ R23(pi/4),   theta_ell = THETA_C

The source contains no `H0`, no `F`, no `kappa`, no seesaw construction. Given
those two inputs the algebra is correct and unremarkable -- an isolated (1,1)
entry plus a pure off-diagonal (2,3) block diagonalises by `R_23(pi/4)`, and the
product gives `sin^2 theta_13 = sin^2 theta_C / 2`, `sin^2 theta_23 ~ 0.489`.
Script 139 still passes 7/7 and **Gate 369 does not contradict it.**

The question is whether the metric-bundle construction *produces* those inputs.
It does not.

---

## E3: the neutrino texture is structurally inverted

Fitted `m_nu` at the mass-fitting solution, as fractions of `max|m_nu|`:

| entry | script 139 assumes | fitted model gives |
|---|---|---:|
| (1,1) | **nonzero** (the isolated `nu_e`) | **0.0000** |
| (2,2) | zero | 0.0011 |
| (3,3) | zero | **1.0000** |
| (1,2) | zero | 0.0680 |
| (1,3) | zero | 0.0000 |
| (2,3) | **nonzero** (pseudo-Dirac block) | 0.4695 |

This is not a small departure. The entry script 139 assumes is *the* nonzero
isolated one vanishes, and the entry it assumes vanishes is the *largest in the
matrix*. The structure is essentially inverted.

## E4: the charged-lepton rotation has the right form and the wrong angle

    |U_ell| =  [0.9973  0.0731  0.0000]
               [0.0731  0.9973  0.0000]
               [0.0000  0.0000  1.0000]

The off-block entries `U_ell(1,3)` and `U_ell(2,3)` are **exactly zero**, so
`U_ell` really is a pure 1-2 rotation -- the qualitative content of `M_ell = M_d^T`
holds, and that is a genuine structural success of the construction.

But its angle is **4.19 deg**, against the Cabibbo anchor of **13.00 deg**. Right
form, wrong magnitude by a factor of ~3.

---

## E5: what the three columns actually say

| | sin^2 th12 | sin^2 th23 | sin^2 th13 |
|---|---:|---:|---:|
| fitted metric-bundle model | 0.1291 | **0.1367** | 0.0000 |
| script 139's committed textures | 0.0260 | **0.4870** (-> 0.475) | 0.0253 |
| observed | 0.3040 | **0.5730** | 0.0222 |

Note in passing that script 139's own `sin^2 theta_12 = 0.026` is far from the
observed 0.304 -- which the script does not hide: it lists the solar angle as
data-anchored, not forward.

---

## The correct statement, replacing Gate 369's

Gate 369's headline needs qualifying, and this is the qualification:

> `sin^2 theta_23 = 0.475` is forward **from the posited 2+1 neutrino texture and
> the Cabibbo-anchored `theta_ell`**. It is not forward from the metric-bundle
> Yukawa construction, because the mass-fitting solution of that construction
> produces neither posited object: the neutrino texture is structurally inverted,
> and `theta_ell` comes out at 4.2 deg rather than 13 deg.

So the maximal-mixing result is not refuted -- it is **relocated**. It belongs on
the input side of the ledger, alongside the other committed textures, not among
the derived outputs. Its arithmetic is sound; its premises are assumptions.

**Ledger consequence.** The input ledger should record, for the PMNS claim:
(i) the 2+1 form of `m_nu` in the flavour basis, and (ii) `theta_ell = theta_C`.
Neither is currently derived, and the fitted construction contradicts both.

**What remains genuinely forward** from the construction, and is worth keeping:
`U_ell` is a *pure* 1-2 rotation with the 1-3 and 2-3 entries exactly zero. That
is `M_ell = M_d^T`'s structural prediction, and it holds. Only the angle is off.
