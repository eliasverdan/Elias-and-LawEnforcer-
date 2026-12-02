# Boundary groupoid / spectral-faithfulness attack on `A_reg`

## Verdict

The free-cover groupoid does **not** force three physical generations. It is
Morita-equivalent to the ordinary quotient geometry. A minimal faithful
representation forces the regular character only after adjoining a different
local sector algebra and requiring it to factor through the chiral `16`
coefficient module.

This produces a precise conditional closure, but not a derivation from the
metric-bundle ontology.

## 1. The three candidate algebras

Let `p : M_tilde -> M` be the canonical free threefold cover with deck group
`G=Z3`.

### Ordinary quotient

`A_0 = C-infinity(M)` acts on spinors on `M`. Choosing a flat character gives
one coefficient line `ell_k`. Nothing in `A_0` forces the other lines.

### Transformation groupoid

`A_gr = C-infinity(M_tilde) cross G`.

For a free proper action, `A_gr` is Morita-equivalent to `A_0`. On one
three-point orbit the algebra is exactly

`C(Z3) cross Z3 = M_3(C)`.

Its centre is only `C`, and its matrix units connect all three Fourier
character lines. Thus the character lines are not three central species of
the full groupoid algebra. The apparent rank-three module appears only after
restricting scalars from the groupoid algebra to the invariant quotient
algebra. Treating that rank as generation multiplicity is an extra physical
restriction.

### Local sector algebra

`A_sec = C-infinity(M) tensor C*(Z3) = C-infinity(M)^3`.

This algebra has three central idempotents. A faithful representation must
represent all three. Its unique minimal multiplicity vector is `(1,1,1)`.
If the chiral `16` module is required to factor as

`E_16 = E_16_atom tensor C[Z3]`,

then the regular bundle and `D_0 + D_1 + D_2` follow.

## 2. Why faithfulness alone is insufficient

Faithfulness of the total fermion Hilbert space requires only that every
central idempotent act somewhere. For example:

- the neutral idempotent can act on one `16`;
- the two charged idempotents can act on adjoint or other fermions.

The total representation is faithful while the `16` still occurs once.
Therefore the needed premise is not just spectral-triple faithfulness. It is
faithfulness **factorised through each chiral `16` atom**, plus minimality.

This stronger premise is named `A_alg^16` in the manuscript.

## 3. Why it is not latent in the current ontology

The manuscript explicitly defines its spectral action on the commutative
continuum Dirac geometry of `Y^14` and states:

- no finite internal algebra;
- no internal Hilbert space;
- one chiral `16` from the fibre-spinor representation.

Consequently `C*(Z3)=C^3` is not already part of the physical algebra. Adding
it as a local tensor factor changes the architecture from a purely continuum
metric-bundle model to a boundary almost-commutative extension.

The ordinary topology canonically supplies the *available* flat characters,
but it does not promote their global sector algebra into a local internal
observable algebra.

## 4. Correction to the continuum Dirac claims

The single Dirac operator on `Y^14` derives:

- the kinetic-operator form;
- gauge coupling structure;
- Yukawa operator structure;
- one chiral `16` representation atom.

It does not derive the coefficient ranks `3 x 16` or `2 x 45`. The
single-functional and fermionic-Lagrangian theorems have been corrected to
state the coefficient bundle as an assumption and the local operator form as
the derived content.

## 5. Smallest algebraic route that would close `A_reg`

Adopt the boundary-only premise:

> The physical boundary algebra contains the central factor `C*(Z3)`, and
> every chiral `16` atom is represented on its minimal faithful module, with
> the Dirac operator respecting the three central idempotents.

Then

`E_16 = ell_0 tensor 16 + ell_1 tensor 16 + ell_2 tensor 16`

and `A_reg` follows exactly.

This is more informative than directly postulating three generations because
it identifies the required algebra, representation and Dirac block structure.
It remains a new algebra-selection/factorisation postulate and is not forced
by the free cover, Morita theory, gauge completeness, anomaly cancellation, or
the existing spectral-action principle.

## Realistic conclusion

The boundary groupoid attack closes negatively. The finite-sector algebra
route is the unique clean algebraic closure found, but adopting it would be a
deliberate extension of the metric-bundle ontology. Without that extension,
the honest result remains `n_char=3` with `n_gen=3` conditional.

The finite crossed-product, centre, Fourier-projector, faithfulness and
manuscript-scope checks are verified by
`scripts/243_boundary_groupoid_spectral_attack.py` (`27/27 PASS`).
