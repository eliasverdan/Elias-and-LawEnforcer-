# Is the three-character APS family physically compulsory?

**v94 audit, 2026-07-14.** Exact companion:
`scripts/241_aps_three_character_compulsion.py` (25/25 PASS).

## Executive verdict

No.  The present construction proves that three APS problems exist and that
their indices form the arithmetic ledger

`1 + 1 + 1 = 3`.

It does not prove that the physical Hilbert space is their direct sum, nor that
the path integral must sum over the three determinant classes.  Those are two
different possible meanings of "include all three", and neither is presently
part of the theory.

The exact obstruction is simple.  The existing symmetry is inversion
`k -> -k`.  Its orbits on `Z3` are

`{0}` and `{1,2}`.

It can therefore require equal treatment of the two primitive sectors, but it
cannot relate either one to the trivial sector.  The most general
inversion-invariant sector weights are

`(w0,w1,w2) = (a,b,b)`,

not `(a,a,a)`.  No theorem in the current stack supplies `a=b`.

There is also a configuration-space obstruction: the determinant-active
configuration space fixes a primitive nontrivial boundary character and a
fixed index line.  Its points therefore do not range over the full character
triple.

## 1. The three statements that must not be conflated

Let `D_k` denote the APS operator coupled to the determinant class `c_k`, whose
boundary character is `k in Z3`.

### A. Family existence

There are three well-defined problems `D_0`, `D_1`, `D_2` and the selected
root-norm representatives have

`ind(D_k)=1`.

This is the valid lattice/APS result.

### B. Sum over histories

A partition function may be newly defined by

`Z_sum = sum_k w_k Z[D_k]`.

This treats the three determinant classes as alternative backgrounds or
topological histories.  It does not by itself produce three simultaneous
fermion species in one history.

### C. Direct sum of physical states

A physical multiplicity statement would require an operator on

`H_phys = H_0 direct-sum H_1 direct-sum H_2`,

or an equivalent rank-three regular local system.  Its index is additive, so
the direct-sum operator has index three.  But the choice of this direct sum is
new field-content data.  This is the unresolved `G_ind` map in a more precise
form.

The manuscript currently moves from A to C by way of the integer equality
`1+1+1=3`.  Additivity proves the index after the direct sum is specified; it
does not specify the direct sum.

## 2. Why the natural forcing mechanisms do not work

| Candidate mechanism | What it actually proves | Why it does not force the triple |
|---|---|---|
| Compact gauge equivalence | Connections on one fixed line are compared modulo gauge | A gauge transformation does not change the line's isomorphism class or its abelian boundary character |
| Character inversion / orientation reversal | Relates `1` and `2=-1` | Leaves `0` in a separate orbit |
| CPT / complex conjugation | At most requires the primitive conjugate pair | Particle/antiparticle pairing is not a third family and does not add the trivial character |
| Boundary fusion `(v,c)->v+c` | The boundary representation factors through a diagonal quotient | A representation quotient is not a measure over `v`; it gives no sector weights |
| Period-fixed action minimisation | Selects a root-norm representative within each chosen sector | Separate minima do not require every disconnected component to be included |
| Hosotani selection | Selects a Wilson vacuum inside the nontrivial holonomy branch | This is sector selection, not a sum over sectors |
| APS anomaly inflow | The fractional bulk and boundary terms cancel in each primitive sector | Since each sector is consistent separately, cross-sector cancellation cannot force the family |
| Equality of per-sector indices | Gives an additive family ledger | Equality of indices does not identify operators, bundles, or physical states |
| K3 gluing | Glues operators for a fixed global spin-c datum across a geometric cut | It sums/contracts boundary modes for that datum, not inequivalent spin-c structures unless an extra sum is declared |
| Topological superselection | Decomposes the theory into sectors | Superselection normally prevents coherent identification; choosing a physical sector is the opposite of requiring their direct sum |

The last row is especially decisive.  The manuscript explicitly says that the
physical sector has nontrivial holonomy.  That supports a fixed primitive
sector (or, after conjugation, a primitive pair), not the regular triple.

## 3. The category mismatch in the current index theorem

The manuscript uses two different constructions:

1. a **single** spin-c determinant line with `c1(L)^2=+8`, whose K3 index is
   `(8+16)/8=3`;
2. **three** determinant classes with `c_k^2=-8`, each of index
   `(-8+16)/8=1`.

These have the same total integer after an external direct sum, but they are
not the same spin-c problem:

`+8 != -8`.

The index map is not injective.  Therefore

`ind(D_L)=3 = sum_k ind(D_k)`

does not imply

`D_L is equivalent to direct-sum_k D_k`,

nor does it construct a line of square `+8` from the three root classes.

Scripts 91--96 verify the E8 lattice decomposition, the three sector indices,
period/action bounds, and embedding facts.  They do not construct such an
operator or bundle equivalence.  In script 91, the `c1^2=+8` value is only a
numerical cross-check after `3 x 1=3`.

## 4. The former direct theorem-dependency cycle

The audit found a literal cycle in the pre-correction manuscript:

- `thm:austermann-k3-index` assumes the stable-saddle branch of
  `thm:regular-z3-k3` and says the sector triple supplies `c1^2=8`;
- `thm:regular-z3-k3` assumes the compact total index `3` from
  `thm:austermann-k3-index`.

The period-fixed theorem selects square `-8` root-norm representatives within
the sectors; it does not derive a square `+8` line.  Hence the cycle is not
broken by that theorem.

This has now been repaired: the single-line theorem is conditional on an
independently specified square-`+8` line, while the sector-family theorem
computes its three square-`-8` problems without invoking the single-line
theorem.  T23 in script 241 is a regression guard that the cycle stays absent.

## 5. The configuration-space obstruction

Definition `def:global-SA-det-moduli` fixes:

- the K3 marking;
- the spin-c determinant line `L_idx`;
- the period three-plane;
- a **primitive nontrivial** boundary character `alpha`.

Thus the written configuration space contains the `k=1,2` inverse choices but
excludes `k=0`.  Compact gauge transformations and deck conjugacy do not enlarge
it to the regular triple.

The displayed path integral later integrates over metric sections and fermion
fields.  It contains no sum over determinant lines, spin-c structures, or
boundary holonomy classes.  The claim of a compulsory triple therefore cannot
be read from the measure as currently defined.

## 6. The strongest positive routes, and their exact price

### Route I: induced regular boundary bundle

For the threefold cover `p: M_tilde -> M`, one may define the physical boundary
bundle to be the pushforward of an untwisted cover bundle:

`p_* 1 = ell_0 direct-sum ell_1 direct-sum ell_2`.

The deck action is then the regular representation, so all three characters
are compulsory by construction.  This is the cleanest route to a simultaneous
three-state Hilbert space.

But it changes the field bundle from a fixed rank-one character sector to a
rank-three induced bundle.  The theory must derive why the cover field, rather
than a chosen equivariant quotient field, is fundamental.  Without that
derivation this route is exactly an explicit version of `G_ind`, not its
solution.

### Route II: gauge the finite background symmetry

One may make the flat `Z3` field dynamical and define a theory by summing over
its background classes.  This is the standard distinction between coupling to
a background and gauging a finite symmetry: gauging adds the sum over those
background fields.  See Gaiotto, Kapustin, Seiberg and Willett,
[Generalized Global Symmetries](https://arxiv.org/abs/1412.5148).

This route needs:

- an explicit declaration that the relevant `Z3` is gauged;
- proof that the gauging is anomaly-free;
- a normalization and possible phase/weight prescription;
- reconciliation with the manuscript's nontrivial-holonomy superselection
  rule.

Even after this, the result is a sum over histories, not automatically three
generations in one history.

### Route III: no-boundary or cutting/gluing sum

If a closed amplitude is constructed by pairing boundary states and the
boundary state space is explicitly the direct sum over spin-c sectors, gluing
contains a sum over the common label.  The amplitudes of the sectors remain
state data, however, and equal weights do not follow from inversion alone.

This route also conflicts with the present fixed-boundary APS moduli problem
unless that problem is enlarged.

### Route IV: dynamical determinant line

The path integral could be extended to sum over isomorphism classes of
determinant lines/spin-c structures.  This is a genuine enlargement of the
field content and measure.  It must specify which topological classes are
allowed and why only the three selected classes contribute.

## 7. What can be saved now

The realistic result is a rigorous no-go plus a clean conditional theorem:

> **Conditional regular-family theorem.** If the physical fermion boundary
> bundle is the induced regular local system
> `ell_0 direct-sum ell_1 direct-sum ell_2`, then the selected APS operator is
> the direct sum of the three sector operators and has index `1+1+1=3`.

This statement is correct, non-circular, and identifies the one missing
physical premise exactly.  It should not be called derived until the induced
bundle premise is obtained from the metric-bundle construction.

Without that premise, the strongest unconditional statement is:

> The K3/ADE construction supplies a three-member family of admissible APS
> problems with one unit of index in each character sector.  Their external
> direct sum has index three.  The physical theory presently selects a fixed
> primitive sector and does not force that direct sum.

## 8. Manuscript correction applied

1. `thm:regular-z3-k3` is now a **sector-family index ledger**.
2. The claimed identification with a closed square-`+8` line was removed.
3. The reference cycle between `thm:austermann-k3-index` and
   `thm:regular-z3-k3` was broken.
4. The single-line square-`+8` result is now explicitly conditional.
5. `prop:aps-family-not-compulsory` records the exact no-go.
6. `def:regular-family-premise` names `A_reg`, the induced regular physical
   bundle needed before the ledger can be interpreted as generations.
7. Abstract, theorem ledger, scope discussion, Hosotani closure and conclusion
   were propagated to the same status.

## Bottom line

The three-character family is mathematically natural but not physically
compulsory in the current architecture.  The missing ingredient is no longer
vague: it is a rule selecting a **regular induced physical bundle** (for
simultaneous generations) or a **sum over topological backgrounds** (for a
partition function).  These are inequivalent upgrades.  Only the first could
directly close `G_ind`, and nothing presently derives it.
