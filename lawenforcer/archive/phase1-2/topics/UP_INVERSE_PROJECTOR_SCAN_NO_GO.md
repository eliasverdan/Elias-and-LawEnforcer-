# Up-Inverse Projector Scan: Existing T* rho3 Family

## Verdict

The existing `T*/Y14` single-`rho_3` operator family does **not** contain the
residual-up inverse `A4` cell needed for

```tex
\theta_u = \theta_d e^{-1/12}/12.
```

This is a useful no-go, not a collapse of the target.  The target survives only
if the projector comes from a new sector projector or a higher-order
Schur/resolvent kernel, not from the already-audited scalar/single-`rho_3`
maps of scripts `49-54`.

## What Was Tested

I added:

```text
work/170_up_inverse_projector_scan.py
```

It imports the v94 `T*` engines and uses the exact operator maps from script
`49`:

```text
neutral      : (3, 1, 2, 2), rank 1
charged_12   : (3, 1, 2, 2), rank 1
charged_21   : (3, 1, 2, 2), rank 1
opposite_11  : (3, 1, 2, 2), rank 1
opposite_22  : (3, 1, 2, 2), rank 1
```

The scan forms same-shape cross-profile Grams:

```tex
A_{ab} = M_a M_b^\dagger
```

after reshaping the exact Haar matrices into profile legs versus field legs,
matching the `profile_quadratic_form` construction in script `33`.

## Result

The charged-conjugate cross support is nonzero:

```text
charged_12 x charged_21:
  rank = 9
  relative support = 0.912870929175
```

But the charged profile quadratic forms are identical:

```text
||A_12 - A_21|| / ||A_12|| = 5.881e-16
```

and the charged/neutral norms remain:

```text
charged_12/neutral = sqrt(2)
charged_21/neutral = sqrt(2)
```

So the cross support is degeneracy data, not a branch-selecting projector.

## Interpretation

The residual-up theorem needs a projector with all of these properties:

```text
primitive A4 cell
inverse Schur/resolvent placement
linear action on theta_d
positive CKM12 orientation sign
no 1/3 row or second-moment projection
charged-conjugate branch selection
```

The existing single-`rho_3` profile family fails the last item: it does not
distinguish `charged_12` from `charged_21`.  This agrees with scripts `49` and
`50`, but the new scan strengthens the statement: even the cross-Gram support
between same-shape charged channels does not supply a selector.

## What Remains Possible

### 1. New Sector Projector

The desired operator could still exist as a sector projector not present in the
single-`rho_3` family:

```tex
\Pi_{u,12} C(n)^\dagger C(n) \Pi_{d,12}.
```

This would need an explicit `T*` sector tuple and a proof that it has primitive
orbit size `12`.

### 2. Higher-Order Schur Kernel

The residual-up cell may be second-order in a different sense than the rank-one
down Schur channel, involving a resolvent product rather than one profile
insertion.  The rho-support scripts `80-83` give the algebraic template:
positivity plus zero Schur residual can force a no-free-parameter block.  But
the support split must be constructed in the up `12` flavour sector.

### 3. True Obstruction

If no such sector projector exists, then the residual-up formula remains a
numerical pattern and the CKM12 residual should stay anchored or be assigned to
a different mechanism.

## Next Target

The next concrete construction should scan beyond the single-`rho_3` family:

```text
all low-level T* sector tuples with:
  one profile/adjointer leg,
  one up-sector 12 support leg,
  one down-sector 12 support leg,
  inverse/resolvent-compatible conjugation.
```

Pass condition:

```text
nonzero exact Haar map,
primitive A4 stabilizer,
charged-conjugate branch selection,
full-cell coefficient rather than 1/3 projection.
```

Fail condition:

```text
zero map, conjugate-degenerate profile form, row projection only, or direct
CKM13 support only.
```

## Reproducibility

The scan passes:

```text
RESULT: PASS - existing T* rho_3 projector family gives no residual-up inverse cell
```
