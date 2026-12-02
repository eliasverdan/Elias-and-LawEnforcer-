# The non-abelian part of T* cannot supply the flavour structure (v94)

**Gate 374 - 2026-07-29**
**Certificate:** `scripts/374_nonabelian_Tstar_flavour.py` (6/6)
**Answers:** the open item named in `THETA_ELL_ACCOUNTS_RECONCILED_GATE_v94.md`
(Gate 373), and by the paper itself.

---

## The question

> Does the non-abelian part of `T*` -- beyond the deck `Z3` -- generate a
> charged-lepton 1-2 rotation of order `theta_C`, while leaving the `Z3` Majorana
> texture and its maximal `U_nu` intact?

The paper names this route: *"likely from the full `T*` (not just `Z3` subset
`T*`) orbifold structure"*.

## The answer: no

**The families are one-dimensional.** In this framework the index family is
`[V_16] tensor (chi_0 + chi_1 + chi_2)`, and `chi_0, chi_1, chi_2` are the three
**one-dimensional** irreps of `T*`.

**One-dimensional representations factor through the abelianisation.** For any
commutator, `chi([g,h]) = 1`. Verified explicitly: all three `chi_a` are
homomorphisms `T* -> C*` and are trivial on the *entire* commutator subgroup
`[T*,T*] = Q8` (order 8). **The family labels are blind to the non-abelian part of
`T*`.**

**Higher-dimensional Higgs reps contribute exactly zero.** A Yukawa is a
`T*`-invariant in `chi_i^* x chi_j^* x (Higgs)`. Since `chi_i^* chi_j^*` is
one-dimensional, Schur gives multiplicity zero for any irreducible Higgs rep of
dimension 2 or 3. Only one-dimensional Higgs components couple, and each opens
**exactly one `Z3` mask**.

**Therefore the support cannot change.** The full `T*` geometry enters the Yukawas
only through the overlap integrals, which set the *magnitudes* of allowed entries.
It cannot open new entries. And `U_ell` is a permutation whenever the support is a
single mask, *whatever the magnitudes* -- `Y Y^dag` is diagonal by support alone
(Gate 372 B1).

So no 1-2 rotation of order `theta_C` is generated. **The paper's first named
escape is closed**, for the family assignment the programme has derived.

---

## Supporting computation

Built `T*` explicitly as the 24 unit quaternions
`{+-1, +-i, +-j, +-k, (+-1 +-i +-j +-k)/2}`:

    |T*| = 24, closed          7 conjugacy classes, dims (1,1,1,2,2,2,3)
    |[T*,T*]| = 8 = |Q8|       |T*^ab| = 3 = |Z3|
    all three chi_a homomorphisms, and trivial on every element of Q8

---

## The two escapes, and their costs

**(i) Families in the 3-dimensional irrep -- the A4 triplet.** This is the
standard A4 flavour construction and *does* generate non-abelian mixing. But it
contradicts the derived three-character index family
`[V_16] x (chi_0+chi_1+chi_2)`, which is one of the programme's core results
(`thm:regular-z3-k3`, `prop:character-confinement`). Taking it would mean
reopening the generation-counting derivation, not adjusting a flavour detail.
**Closed unless the family identification changes.**

**(ii) `M_KK` threshold corrections modifying the strict `M_ell = M_d^T`
relation.** The paper's other named route. This is **not a `T*` statement at all**
and is entirely untouched by the above. **Open.**

---

## Consequence for the programme

`theta_ell` -- and with it `|V_us|`, the reactor angle and the solar angle --
remains **anchored**, and must remain so, unless route (ii) delivers. That is not
a new limitation: the paper already records these as sector anchors. What changes
is that one of the two named routes to making them forward is now closed by
representation theory rather than left open as a possibility.

This also completes the explanation of the whole Gate 353-374 arc. The flavour
sector's structure is fixed by a `Z3` grading whose single mixing weight must be
`~1e-4` (for the permutation structure and maximal `theta_23`) and `~0.1` (for the
Cabibbo angle) simultaneously -- three orders apart (Gate 372). The full `T*` was
the natural place to look for a second, non-abelian source. It cannot supply one,
because the families are characters.

**The remaining route is not group-theoretic**: it is the `M_KK` threshold
computation, and it sits alongside the stocktake's other open analytic item
(cokernel vanishing on `W`) rather than in the flavour sector proper.
