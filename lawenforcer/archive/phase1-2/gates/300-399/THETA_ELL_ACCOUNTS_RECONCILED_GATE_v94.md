# The two theta_ell accounts reconciled: one structure, and the paper says so (v94)

**Gate 373 - 2026-07-29**
**Certificate:** `scripts/373_theta_ell_accounts_reconciled.py` (5/5)
**Withdraws:** Gate 372's B6 flag

---

## The flag, and why it was wrong

Gate 372 flagged an apparent composite: the monolith derives `U_ell = permutation`
from the Z3 instanton expansion (mixing `~ e^{-S_frac} ~ 1e-4`, "negligible for
all PMNS angles"), yet quotes a reactor-Cabibbo relation needing
`sin(theta_ell) = 0.225`.

That flag came from an incomplete reading. The paper states the gap itself, in the
sentence immediately preceding the proposition:

> Since `U_ell ~ P` (a permutation with corrections of order `e^{-S_frac} ~ 1e-4`),
> the reactor angle `theta_13` **vanishes at leading order** ... Sub-leading
> corrections ... generate `theta_13 ~ e^{-S_frac}`, which is **far below** the
> observed `sin^2 theta_13 = 0.0220`. Reproducing the observed reactor angle
> **requires a correction mechanism beyond the leading-order Z3 instanton
> picture** --- likely from the **full `T*` (not just `Z3` subset `T*`)** orbifold
> structure or from threshold corrections at `M_KK`.

There is no hidden contradiction. There is a Z3-level derivation the paper
declares insufficient, and a separate conditional proposition.

---

## What each account actually is

**(a) The Z3-graded instanton derivation.** Gives `U_ell = permutation`,
`theta_13 ~ 1e-4`. The paper declares this insufficient and names the extension.

**(b) `prop:cabibbo-reactor`.** Conditional. It *imports* `theta_ell^12 =
theta_d^12` through the SU(4) quark-lepton relation, *takes* `theta_d^12 =
theta_C = arcsin V_us`, and derives the **relation**

    sin^2 theta_13 = (1/2) sin^2 theta_d^12 .

Its forward content is the relation between two angles, not the value of either.
And the paper's own results table records `|V_us|` as a **"sector anchor"** --
anchored, not forward -- which is exactly consistent with the Z3 derivation not
producing it.

So the two accounts are a derivation and an import, not two derivations.

---

## The group theory: one structure, not two

`A4` is not a second symmetry bolted on. For the binary tetrahedral group `T*`
(the `S^3/T*` link group), computed explicitly from the unit quaternions:

    |T*| = 24, closed under multiplication
    |Z(T*)| = 2        ->  |T*/{+-1}| = 12 = |A4|
    |[T*,T*]| = 8      ->  |T*^ab|    = 3  = |Z3|

**The deck `Z3` is the abelianisation of `T*`; `A4` is its central quotient.**
Both are quotients of the same link group, so the Z3-graded picture is the abelian
shadow of the full `T*` structure -- and the paper's named extension, "the full
`T*` (not just `Z3` subset `T*`)", is a move to the non-abelian part of the *same*
object, not an imported flavour symmetry.

---

## Consequences

**Gate 372's B6 flag is withdrawn.** There was nothing inconsistent to reconcile.

**Gate 372's structural result stands, but reads differently.** "Z3 grading alone
cannot give both the observed quark mixing and the maximal-mixing lepton
structure" is not a defect the paper missed -- it is the paper's own diagnosis,
stated in the text. What Gate 372 adds is a *quantification* of it: the single
sub-leading weight must be `~1e-4` for the permutation structure and `~0.1` for
the Cabibbo angle, three orders apart. That sharpens the paper's qualitative
"far below the observed" into a measured gap, and it independently confirms that
the escape route must be the full `T*`.

**What is genuinely open is now precisely stated**, and it is the paper's own open
item rather than a new one:

> Does the non-abelian part of `T*` -- the part beyond the deck `Z3` -- generate
> a charged-lepton 1-2 rotation of order `theta_C` while leaving the `Z3` Majorana
> texture and its maximal `U_nu` intact?

If yes, `theta_ell` becomes forward and `|V_us|` stops being an anchor. If no, the
reactor and solar angles remain anchored. Nothing in Gates 353-373 bears on that
question either way; it requires the `T*`-equivariant overlap computation, not a
fit.

---

## Status of the flavour sector after Gates 353-373

| item | status |
|---|---|
| `M_R` 2+1 texture, `U_nu = R_23(pi/4)` | derived from the deck `Z3` |
| `theta_13 = theta_ell/sqrt2` relation | derived (conditional on `theta_ell`) |
| `theta_ell`, `|V_us|` | **anchored**, and recorded as such |
| solar angle, absolute `nu` spectrum | anchored, and recorded as such |
| two-spurion `H_15` branch | excluded (Gates 353-371), and inconsistent with Resolution 2 |
| full-`T*` extension | **the open item**, named by the paper |
