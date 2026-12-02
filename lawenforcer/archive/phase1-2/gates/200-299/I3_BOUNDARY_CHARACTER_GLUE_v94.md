# I3 realistic win: boundary-character gluing without identifying the groups

**v94, 2026-07-14.** Exact verifier: `scripts/240_boundary_character_glue_bridge.py`
(22/22).

## Outcome

The original literal claim is not derivable from the present architecture:

> an unbroken compact fibre gauge factor *is represented by* collapsed
> `(-2)`-cycles in a K3 `E8` summand.

The fibre gauge bundle and the K3 index completion remain different geometric
objects.  In particular, neither lattice gluing nor McKay correspondence turns
four-dimensional gluons into cohomology classes.

There is, however, a useful and rigorous replacement for the part of I3 that
the discrete sector actually probes.  Once the Pati--Salam Wilson datum and the
spin-c APS datum are required to live on the **same** boundary
`M=S^3/T*`, their primitive order-three characters have a unique compatibility
class up to inversion.  The lattice expression of this compatibility is the
anti-isometry of the `A2` and `E6` discriminant forms; the spectral expression
is the already-derived `v+c` character.  Thus the construction needs a
**coupling/quotient**, not an equality of the colour-centre and deck groups.

This is the realistic win:

- keep `Z(SU(3)_C)` and `Deck(S^3/T*)` as distinct groups, as script 155
  correctly requires;
- derive their unique boundary compatibility up to conjugation;
- let physical boundary modes factor through
  `(Z3_deck x Z3_colour)/Z3_anti`, rather than postulating that the two `Z3`s
  are literally the same subgroup;
- retain the literal fibre-gauge/collapsed-cycle statement only as a stronger,
  clearly labelled geometrisation hypothesis if it is needed elsewhere.

## 1. Three maps that must not be conflated

The former single “I3 identification” contains three logically independent
maps:

1. `G_geom`: a fibre gauge root system is represented by collapsed K3 cycles;
2. `G_bdry`: the colour Wilson character is coupled to the K3/ALE boundary
   character;
3. `G_ind`: the compact spin-c index counts physical generations.

The argument below substantially resolves `G_bdry` **inside the existing
shared-boundary APS/Wilson setup**.  It does not prove `G_geom` or `G_ind`.
This separation is essential because the matter decomposition already places
colour inside `E6`, while the complementary `SU(3)` in
`E8 superset E6 x SU(3)` has the family/index role.

## 2. Boundary-character gluing theorem

### Assumptions

Let `M=S^3/T*` be the common boundary used by both the Wilson problem and the
spin-c APS problem.  Assume:

1. the canonical Pati--Salam holonomy is
   `W4=diag(omega,omega,omega,1)` and factors through
   `Ab(T*)=Z3`;
2. the APS determinant line restricts to a primitive torsion flat line on
   `M` (the manuscript uses `c1(s_v)=2v` with primitive `v`);
3. the boundary operator carries the already-derived combined action
   `(v,c) -> omega^(v+c)` (`prop:character-confinement`).

These assumptions are weaker than identifying a gauge factor with a collapsed
root lattice.  They say only that the two existing structures enter one common
boundary-value problem.

### Theorem

Under these assumptions:

1. the scalar colour action of `W4` defines a primitive flat line `ell_W`;
2. the APS boundary determinant line is isomorphic to `ell_W` or
   `ell_W^{-1}` as a flat line on `M`;
3. the two choices are the two equivalent anti-isometries
   `A_A2 -> A_E6`; their graphs give the index-three even unimodular gluing
   `A2 + E6 -> E8`;
4. the physical boundary representation factors through

   `Z3_deck x Z3_colour -> Z3_fused`, `(v,c) |-> v+c`,

   whose kernel is the anti-diagonal `{(t,-t)}`;
5. consequently no equality
   `Z(SU(3)_C)=Deck(S^3/T*)` is required or implied.

The uniqueness is exactly “up to inversion/conjugation”.  That ambiguity is
unavoidable and harmless: the two primitive characters of `Z3` are inverses,
and reversing the chosen generator exchanges them.

## 3. Proof

### 3.1 Primitive flat lines on `S^3/T*`

The binary tetrahedral presentation `<2,3,3>` abelianises to a relation matrix
with Smith form `diag(1,1,3)`.  Hence

`H_1(M;Z) = Ab(T*) = Z3`.

Because `H_1(M;Z)` is finite, the exponential sequence identifies flat unitary
line bundles with torsion degree-two classes:

`H^1(M;U(1)) = Hom(H_1(M),U(1)) = Tor H^2(M;Z) = Z3`.

There are precisely two primitive classes, `+1` and `-1`.  Thus any two
primitive flat lines on this same boundary are isomorphic either directly or
after complex conjugation.  In particular, the manuscript's spin-c class
`2v=-v mod 3` remains primitive; the factor two merely selects the inverse
character.

This is stronger than an arbitrary abstract isomorphism between two copies of
`Z3`: both lines are classified in the same `H^2(M;Z)`.

### 3.2 Discriminant anti-isometry

For the positive root lattices,

- `det(A2)=3`, with generator norm `q_A=2/3 mod 2Z`;
- `det(E6)=3`, with generator norm `q_E=4/3 mod 2Z`.

Therefore `q_E=-q_A mod 2Z`.  In
`A_A2 x A_E6 = Z3 x Z3`, the two coordinate axes are not isotropic.  The only
order-three isotropic subgroups are the graphs

`H_+={(x,x)}` and `H_-={(x,-x)}`.

They are exchanged by inversion of either generator.  Gluing along either graph
has index three and discriminant

`det(A2) det(E6) / 3^2 = 1`.

The result is positive definite, even, unimodular and rank eight, hence is the
`E8` lattice.  This proves uniqueness of the **glue channel** up to inversion;
it does not say that the physical gauge bosons are the roots used in that
calculation.

For the physical negative-definite `E6(-1)` plumbing the quadratic form and
boundary linking form acquire the usual orientation signs.  This changes which
of `H_+` or `H_-` is written, not the conclusion: there is one compatibility
class modulo orientation/generator reversal.

### 3.3 Spectral quotient

The manuscript's `prop:character-confinement` gives the action on a boundary
mode of deck label `v` and gauge triality `c` as `omega^(v+c)`.  Algebraically,

`f: Z3 x Z3 -> Z3`, `f(v,c)=v+c`

is surjective and

`ker(f)={(0,0),(1,2),(2,1)}={(t,-t)}`.

So all nine pairs form three physical character towers.  The two parent groups
remain different before taking the representation quotient, consistently with
the trinification result of script 155.  What is forced is the anti-diagonal
coupling seen by the boundary operator, not group equality.

## 4. A normalization correction: `det(U(3))` is not the primitive Wilson line

This audit exposes a concrete problem in the current wording of
`thm:austermann-k3-index` and the nearby “determinant-active Wilson” prose.
For

`W4=diag(omega,omega,omega,1)`,

the colour block is `omega I_3`, so

`det(omega I_3)=omega^3=1`.

Equivalently, with the integral generator `Q=3(B-L)` carrying charges
`(1,1,1,-3)`, the charge-one associated line has primitive holonomy `omega`,
but the determinant of the three colour copies is its cube and has trivial
boundary holonomy.

Therefore the following three objects must be distinguished:

- `ell_W`: the primitive charge-one B-L/scalar-colour associated line;
- `det(E_colour)=ell_W^3`: trivial on the order-three Wilson holonomy;
- `L_K3`: the global spin-c determinant line whose bulk square is asserted to
  satisfy `c1(L_K3)^2=8`.

If `L_K3` is intended to have the primitive Wilson boundary restriction, it
cannot literally obtain that restriction from the ordinary determinant of the
colour `U(3)` block.  A correct formulation must do one of the following:

1. define `L_K3|_M` using the primitive associated line `ell_W^{+/-1}` and stop
   calling it `det(U(3))`;
2. supply a genuine cube-root lift/cover and prove that it exists globally;
3. keep `L_K3=det(U(3))`, accept its trivial `W4` boundary holonomy, and introduce
   a separate primitive Wilson line for the APS twist.

Option 1 is the minimal repair.  It changes nomenclature and bundle
bookkeeping, not the exact `A2/E6` lattice calculation.  It does **not** by
itself prove the bulk value `c1(L_K3)^2=8`; the manuscript already correctly
notes that primitive boundary torsion cannot force that square.

## 5. What has and has not been won

| Claim | Status after this calculation |
|---|---|
| `A_A2` and `A_E6` are opposite `Z3` discriminant forms | Derived |
| Their primitive glue to `E8` is unique up to inversion | Derived |
| `Ab(T*)` supplies exactly one primitive inverse pair | Derived |
| Boundary modes see only `v+c` | Already derived spectrally; recast as a quotient |
| Colour-centre and deck `Z3` are equal as groups/subgroups | False and unnecessary |
| The primitive Wilson line is `det(U(3))` | False for `W4`; normalization repair required |
| Fibre colour gauge bosons are collapsed K3 cycles | Not derived |
| The K3 spin-c index counts physical generations | Not derived by this theorem |

The gain is not cosmetic.  The previous “irreducible identification” demanded
an equality which both representation theory and the architecture resist.  The
replacement theorem asks only for a shared boundary-value problem, already part
of the construction, and then derives the allowed coupling uniquely up to the
standard conjugation ambiguity.

## 6. Manuscript propagation

1. Split the present I3 wording into `G_geom`, `G_bdry`, and `G_ind`.
2. Replace “colour-centre equals deck group” by the anti-diagonal quotient
   theorem above.
3. Replace “`L=det(U(3))` has primitive Wilson restriction” by a separately
   defined primitive B-L associated line, unless a cube-root lift is supplied.
4. State explicitly that the `A2+E6 -> E8` result identifies discriminant
   **characters/glue data**, not gauge bosons with cycles.
5. Audit every downstream use of I3: results using only `v+c`, the order-three
   sector count, or discriminant gluing can depend on the weaker theorem;
   results requiring literal gauge/cycle geometrisation or index=multiplicity
   must retain a named hypothesis.

These changes were applied in the coordinated follow-up audit rather than as a
single-occurrence patch.  See `I3_DEPENDENCY_AUDIT_v94.md` for the
theorem-by-theorem dependency matrix, exact propagation decisions, and the
remaining `G_geom`/`G_ind` residuals.

## 7. Verification

`scripts/240_boundary_character_glue_bridge.py` checks, in exact rational and
finite arithmetic:

- the Wilson determinant cube and B-L normalization;
- `Ab(T*)=Z3` by Smith invariants;
- the primitive inverse pair and `2v=-v`;
- exact `A2` and `E6` Cartan determinants/inverses;
- enumeration of all order-three lines in `Z3 x Z3` and the two isotropic
  graphs;
- the index-three unimodular glue;
- the `v+c` map, its anti-diagonal kernel, and its three equal fibres;
- explicit scope guards against group equality and gauge/cycle overclaiming.

Result: **22/22 PASS**.
