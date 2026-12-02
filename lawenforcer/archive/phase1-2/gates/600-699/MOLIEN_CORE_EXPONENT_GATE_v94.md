# Gate 629: the charged core exponent from Molien data (v94)

**Planned certificate:** `scripts/629_molien_core_exponent.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
581--583 and 607--628, their scripts, notes and artifacts are read-only inputs.

## 1. Question

Gate 583 named the wall as the charged kernels' resolved-core profiles
*between the exceptional-cycle scale and the cap edge*.  Gates 626--628
established that a profile has two endpoints and that both may be canonical
while the interpolation is not.  This gate fixes the **core endpoint**.

> What is the leading radial exponent of a charged section at the core, and is
> it forced?

The exponent is a finite group calculation: the minimal degree at which a
nontrivial character of `T^*` appears in `\mathbb C[x,y]`.  It constructs no
metric, no profile, no overlap and no Gate-583 observable.

## 2. Obligation 1 -- the isotypic multiplicities, derived

For `\gamma\in SU(2)` with eigenvalues `e^{\pm i\theta}`, the character of
`\mathrm{Sym}^d(\mathbb C^2)` is the Chebyshev polynomial of the second kind
`U_d(\cos\theta)`, and `\cos\theta = \mathrm{Re}\,\gamma`.  The certificate must
use that, deriving it from the eigenvalue structure rather than quoting a
Molien series, and compute

\[
 m_\chi(d) \;=\; \frac1{|\Gamma|}\sum_{\gamma}\overline{\chi(\gamma)}\,
 U_d(\mathrm{Re}\,\gamma)
\]

exactly for `d = 0,\dots,24`, reusing Gate 624's `quaternion_product` and Gate
627's group construction rather than a fresh implementation.

## 3. Obligation 2 -- the required exhibits

The table must show, and the certificate must test:

1. **no `T^*`-invariant in degrees 1--5**, with invariants appearing at
   `6, 8, 12` --- the `E_6` invariant degrees;
2. **minimal charged degree `4` for both nontrivial characters**, so the
   registered triple of minimal equivariant degrees is `(0,4,4)`;
3. the degree-four space is **exactly** `\chi^1\oplus\chi^2`, i.e.
   `m_{\chi_0}(4)=0` and `m_{\chi_1}(4)=m_{\chi_2}(4)=1`;
4. **pair degeneracy** `m_{\chi_1}(d)=m_{\chi_2}(d)` for every `d` in range.

Item 4 is what makes the two charged collar exponents equal, which Gate 582
uses; it must be verified across the whole range, not at one degree.

## 4. Obligation 3 -- regression against Gate 581

Gate 581 already recorded these as committed facts.  The certificate must
verify the corresponding strings are present in
`CAP_KERNEL_CANCELLATION_SCOUT_GATE_v94.md` --- the minimal equivariant
degrees `(0, 4, 4)`, the invariant degrees `6, 8, 12`, and the degree-four
statement --- and must agree with them.  Disagreement is `EXIT C`.

## 5. Obligation 4 -- the link to the overlap exponents

The point of fixing the core exponent is that it **is** the exponent in Gate
582's overlap integrand.  Read `POW` from Gate 582's own module and verify:

- the bridge channels `I01`, `I02` carry exponent `4`, equal to the computed
  minimal charged degree, being one charged section each;
- the diagonal channels `I11`, `I22` carry exponent `8 = 4+4`, being two.

Retyping either number is a fail; both must be read from Gate 582 and compared
against this gate's own computation.

## 6. Obligation 5 -- the honest reading

The certificate must state that this fixes the **leading exponent at the
core**, one endpoint of the profile.  It is not the profile, not a radial
shape, not an overlap and not a Gate-583 observable.  The interpolation between
this endpoint and the cap edge remains exactly what Gate 583 named.

## 7. Registered exits

1. **EXIT A -- CORE EXPONENT FIXED:** all exhibits pass, the Gate-581
   regression agrees, and the Gate-582 exponent link is verified.
2. **EXIT H -- CORE EXPONENT HARD STOP:** a required row is not derivable.
3. **EXIT C -- EXACT DISAGREEMENT:** an exhibit, the Gate-581 regression or
   the Gate-582 link is false.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE.**

No exit constructs a metric, profile, overlap or Gate-583 observable.

Everything above this line was frozen before the certificate was created or
run.

## 8. Audited evaluation record (2026-08-16)

Two complete `--json` runs were byte-identical.  Final report:

```text
13/13 checks passed
EXIT A -- CORE EXPONENT FIXED
CORE_EXPONENT=4   MINIMAL_EQUIVARIANT_DEGREES=(0,4,4)
GATE582_POWERS={'I01': 4, 'I02': 4, 'I11': 8, 'I22': 8}
COMMON_ID=sc629-bd8e819aa17859f05c9b
PAYLOAD_SHA256=bd8e819aa17859f05c9b3539df880b0cbbd9dbe872a0cec3e2962349ccbb4e2a
```

### 8.1 Disclosed correction

The first run returned `12/13` and `EXIT C`.  Every substantive row passed and
the sole failure was the certificate's own symbolic check --- the same failure
mode as Gate 628.  Written in `\theta`, the identity
`U_d(\cos\theta) = \sum_k e^{i(d-2k)\theta}` defeats the simplifier.  Rewritten
as **algebra in the eigenvalue**, `\sum_{k}\lambda^{d-2k} = U_d((\lambda+\lambda^{-1})/2)`,
it closes exactly for `d = 0..7`.  The check now tests the identity rather than
sympy.  No result changed.

### 8.2 What was proved

The isotypic multiplicities of `\mathbb C[x,y]` under `T^*`:

```text
 d  |  0  1  2  3  4  5  6  7  8  9 10 11 12
chi0|  1  0  0  0  0  0  1  0  1  0  0  0  2
chi1|  0  0  0  0  1  0  0  0  1  0  1  0  1
chi2|  0  0  0  0  1  0  0  0  1  0  1  0  1
```

- **no `T^*`-invariant in degrees 1--5**, with invariants at `6, 8, 12` --- the
  `E_6` invariant degrees, multiplicity `(1,1,2)`;
- **the minimal charged degree is 4** for both nontrivial characters, so the
  registered triple of minimal equivariant degrees is `(0,4,4)`;
- the degree-four space is **exactly** `\chi^1\oplus\chi^2`;
- the two charged towers are **pair-degenerate at every degree** to `d=24`,
  which is what equalizes the two collar exponents.

All four agree with Gate 581's committed statements, whose strings are verified
present in its own note.

**The link that makes this load-bearing.**  `POW` is read from Gate 582's own
source: bridges carry exponent `4`, diagonals `8`.  These are exactly `d` and
`2d` for the computed core exponent `d = 4` --- one charged section per bridge,
two per diagonal.  So the core exponent is not an adjacent fact; it *is* the
exponent in the overlap integrand.

### 8.3 The honest reading

This fixes the **leading exponent at the core**, one endpoint of the profile.
It is not the profile, not a radial shape, not an overlap and not a Gate-583
observable.  The interpolation between this endpoint and the cap edge remains
exactly what Gate 583 named.
