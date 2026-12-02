# Reconciling the two flavour structures: one physical fork (v94)

**Gate 371 - 2026-07-29**
**Certificate:** `scripts/371_reconcile_flavour_structures.py` (5/5)

---

## The two structures

**(1) Orbifold / instanton** -- the monolith's main-text chain.
`prop:MR-texture` derives `M_R`'s 2+1 form from the Z3 selection rule; the leading
instanton sector makes `M_ell` a *generalised permutation*, so `M_ell M_ell^dag` is
exactly diagonal, `U_ell` is a permutation up to `O(e^{-S_frac}) ~ 1e-4`, and
`U_nu = R_23(pi/4)`. The `theta_23`-maximal and reactor-Cabibbo forward claims live
here (script 139).

**(2) Two-spurion `H_15`** -- Gates 338-370, the stocktake's named "remaining
physically motivated phenomenology route". `Y_u = H0 + F`, `Y_d = r_h H0 + r_f F`,
`Y_nu = kappa(H0 - 3F)`, `Y_e = r_h H0 - 3 r_f F`, with `H0`, `F` Hermitian
spurions on Z3 masks 1 and 2 and `M_R` on mask 0.

They had never been compared. Most of the apparent conflict dissolves.

---

## What already agreed

**R1. All three Z3 masks are generalised permutations.**

    mask(0) = {(0,0), (1,2), (2,1)}      mask(1) = {(0,1), (1,0), (2,2)}
    mask(2) = {(0,2), (1,1), (2,0)}

each has exactly one nonzero entry per row and column. So `H0` alone and `F` alone
*already satisfy the monolith's `M_ell` form*. The structures do not disagree about
a single graded sector.

**R2. The Majorana textures are the same texture.** The scripts put `M_R` on
mask(0) with slot charges (0,1,2); `prop:MR-texture` uses
`(c_tau, c_mu, c_e) = (1,2,0)` and lands on `{(0,1),(1,0),(2,2)}`. These are
equivalent under the slot map `(2,0,1)` -- a relabelling of generations, which the
paper fixes explicitly as `P = (2,1,0)` and the scripts implicitly take as the
identity. Both are *one isolated diagonal entry plus an antidiagonal pair*. That
half of the reconciliation was already complete.

---

## Where they part company

**R3. Can one sector give three distinct charged masses?**

| Dirac matrix form | one sector gives |
|---|---|
| general generalised permutation, `(i,j)` and `(j,i)` independent | **three distinct** masses |
| **symmetric** (what PS `16.16.H` requires) | a **degenerate pair** |
| **Hermitian** (what the scripts build) | a **degenerate pair** |

The monolith's `M_ell^{(1)} = diag-block(a_ell; b_ell, c_ell)` has `b_ell` and
`c_ell` *independent*. That is only possible if the left- and right-handed fields
are separate -- i.e. if the Dirac matrix is a general complex matrix, not a
symmetric family bilinear.

**R4/R5. So under PS unification the second sector is forced.** With a Hermitian
or symmetric spurion, one sector is degenerate and the charged hierarchy must come
from the second. Quantitatively, with `eps` the second-spurion weight:

| eps | m1/m2 (the degenerate pair) |
|---:|---:|
| 0 | 1.000000 |
| 1e-3 | 0.999300 |
| 1e-2 | 0.993048 |
| 0.1 | 0.934635 |
| 0.3 | 0.828287 |
| 1.0 | 0.628318 |

Lifting the pair even to `m1/m2 < 0.9` needs `eps >~ 0.3`; the observed
`m_mu/m_tau = 0.0595` needs `eps ~ O(1)`. That is **four orders of magnitude above
the instanton suppression `e^{-S_frac} ~ 1e-4`** the monolith relies on to keep
`U_ell` a permutation. An unsuppressed second sector destroys the
generalised-permutation form, and with it the permutation `U_ell` and maximal
`theta_23` -- which is exactly Gate 369's `sin^2 theta_23 = 0.135`.

*(At small `eps` the reported `theta_23` is ill-conditioned: both `U_ell` and
`U_nu` are near-degenerate there, so the angle is basis-ambiguous -- the same
caveat Gate 369's T1 established.)*

---

## The reconciliation

The two structures share the Z3 selection rule and the Majorana texture exactly.
They differ in **one physical commitment**:

> **Are the left- and right-handed fields unified in a single Pati-Salam
> multiplet, or brane-separated?**

- **Brane-separated** (monolith/orbifold): Dirac matrices are general, one graded
  sector suffices, `U_ell` is a permutation, `theta_23` is maximal.
- **Unified** (two-spurion `H_15`): the family matrix is symmetric, one sector is
  degenerate, the charged hierarchy forces an `O(1)` second sector, and the
  permutation structure -- with maximal `theta_23` -- is lost.

**The paper is already committed to brane separation, independently.** Resolution 2
breaks `y_D = y_t` precisely by putting `nu_R` and `u_R` on *opposite branes*. So
the monolith's own neutrino fix presupposes exactly the structure that makes its
PMNS claims work -- and is inconsistent with the unified two-spurion branch.

---

## Consequences

1. **Gates 353-370 tested the unified branch**, which the paper's own Resolution 2
   contradicts. Their failure is now explained rather than merely recorded: a
   symmetric/Hermitian spurion cannot give three charged masses from one sector, so
   the fit is forced into a regime where the monolith's mixing predictions cannot
   hold. The stocktake's "remaining physically motivated phenomenology route" was
   in tension with the monolith's flavour chain from the outset.

2. **The two branches are not both available.** The programme should commit. The
   monolith's chain and Resolution 2 both point the same way -- brane separation --
   which means the two-spurion `H_15` branch is the one to drop.

3. **A flag worth raising:** Gate 347 named its branch "two-**Hermitian**-spurion",
   but PS `16.16.H` requires the family matrix to be **symmetric**, not Hermitian
   (`16 x 16 = 10 + 120 + 126`, with the 10 and 126 symmetric). Both choices give a
   degenerate pair, so nothing above changes -- but the Hermiticity is a declared
   modelling choice that does not follow from the representation theory, and it
   should be labelled as such wherever that branch is described.

**Named, not run:** re-derive the flavour phenomenology on the brane-separated
structure -- general Dirac matrices on a single graded sector -- and check whether
it reproduces the charged spectra with `U_ell` a permutation, as the monolith
requires. That is the test Gates 353-370 should have been running.
