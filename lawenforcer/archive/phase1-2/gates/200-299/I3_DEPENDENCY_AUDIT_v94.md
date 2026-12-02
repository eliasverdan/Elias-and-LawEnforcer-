# I3 dependency audit and determinant-line propagation

**v94, 2026-07-14.** Companion to
`I3_BOUNDARY_CHARACTER_GLUE_v94.md` and exact verifier
`scripts/240_boundary_character_glue_bridge.py` (22/22).

## Executive result

The former “one irreducible geometrisation identification” was not one
mathematical dependency.  It bundled together:

- `G_geom`: a carrier from fibre gauge roots to K3 `(-2)` root classes;
- `G_bdry`: coupling of the primitive Wilson and APS/deck boundary characters;
- `G_ind`: interpretation of a K3 spin-c index as physical generation
  multiplicity;
- a line-bundle normalization that incorrectly treated the primitive Wilson
  line as `det(U(3))`.

After the audit:

- `G_bdry` is derived, up to inversion, by the boundary-character gluing and
  anti-diagonal quotient theorem;
- `G_geom` remains an explicit conditional carrier wherever literal
  colour-root/K3-cycle placement or the full `Sigma perp E8` period condition is
  used;
- `G_ind` remains an explicit physical interpretation wherever the
  cohomological index/count is called “three generations”;
- the primitive Wilson line, colour determinant and global spin-c determinant
  line are now distinct objects.

The boundary/discrete calculations do **not** require equality of the colour
centre and deck groups.  They require only the derived representation quotient
`(v,c) -> v+c`.

## 1. Dependency vocabulary

### Structural maps

`G_geom`
: A Cartan-pairing-preserving carrier
  `Lambda_root(SU(4)_fibre) -> Lambda_K3` sending unbroken colour roots to
  massless `(-2)` classes and excluding mixing with the hyperbolic `3H`
  summands.  The current architecture does not construct this map.

`G_bdry`
: Compatibility of the primitive Wilson character with the primitive spin-c
  APS boundary character on the common `M=S^3/T*`.  This is now derived up to
  inversion.  Spectrally it is the quotient
  `(Z3_deck x Z3_colour)/Z3_anti`.

`G_ind`
: A map from the auxiliary K3 index space/count to copies of the physical fibre
  `Spin(10) 16`.  Matter consistency constrains its possible representation
  theory but does not construct it.

### Bundle objects

`ell_W`
: Primitive flat charge-one B-L/scalar-colour line on `M`, with holonomy
  `omega` or `omega^{-1}`.

`E_C`
: Rank-three colour eigenspace bundle.  On the boundary
  `E_C = ell_W^{oplus 3}`, hence `det(E_C)=ell_W^3=1` on the canonical order-three
  holonomy.

`L_idx`
: Global spin-c determinant line on the compact index completion.  Its primitive
  boundary compatibility is `L_idx|M = ell_W^{+/-1}`.  Its bulk square
  `c1(L_idx)^2=8` is a separate selection result and is not forced by boundary
  torsion.

## 2. Theorem-by-theorem dependency matrix

| Manuscript result | Mathematical content that survives without literal geometrisation | `G_geom` | `G_bdry` | bulk `L_idx`, `c1^2=8` | `G_ind` | Propagation decision |
|---|---|---:|---:|---:|---:|---|
| Relative K3 decomposition near `eq:k3-relative-decomposition` | K3 is an index completion with boundary `S^3/T*`, not spacetime | No | Boundary setup | No | No | Retained |
| `def:three-order-three-lines` | Separates `ell_W`, `det(E_C)`, and `L_idx` | No | Yes | Distinguishes it | No | Added |
| `thm:austermann-k3-index` | Index formula gives 3 if `c1(L_idx)^2=8` | Upstream through period selection | Boundary restriction compatible | Yes | Only when called generations | Removed `L=det(U(3))`; retained conditional mathematical index |
| `prop:primitive-boundary-not-square` | Same primitive boundary class admits bulk squares differing by `8ab` | No | Yes | Proves independence | No | Retained; now central scope guard |
| `def:global-SA-det-moduli` | Defines fixed APS/K3 branch | Explicit branch input | Derived matching | Yes | No | Updated to name `L_idx`, `ell_W`, `G_geom` |
| `lem:primitive-det-class-nonempty` | Abstract `A2(glue)+E6 -> E8`, `H1(S3/T*)=Z3`, primitive Wilson character | Only if `A2(glue)` is called colour | Derived | Primitive boundary only | No | Removed invalid “therefore” and colour label from abstract lattice statement |
| `thm:action-to-ade` | Stable bubble is ALE ADE | Only final identification of its complement as the physical colour complement | No | No | No | Core theorem survives; final colour clause remains conditional |
| `lem:colour-cap-index-three` | Abstract primitive `A2` in `E8` has saturated `E6` complement | Physical colour label only | Discriminant data | No | No | Algebra retained; colour reading conditional |
| `cor:derived-period-condition` | Cap gives `Sigma perp E6` | Supplies the missing `Sigma perp A2(colour)` | No | Feeds bulk selection | No | Status clarified in surrounding remarks |
| `rem:colour-period-sources` | Shows cap geometry alone leaves two unconstrained directions | Yes | Now explicitly independent | No | No | Rewritten: former routes (a)/(b) were the same hidden carrier |
| `thm:colour-period-root-summand` | Period orthogonality follows once roots have a K3 carrier | **Yes** | No | Feeds `c1^2` selection | No | Renamed “Conditional”; `G_geom` written as an explicit map |
| `prop:character-confinement` | Single problem has `3 chi_v`; Wilson twist acts as `omega^(v+c)` | No | **Derived spectral action** | Boundary class only | No | Retained |
| `thm:boundary-character-glue` | Primitive flat lines agree up to inversion; opposite discriminant forms glue uniquely; anti-diagonal quotient | No | **Derived** | Boundary restriction only | No | Added |
| `thm:regular-z3-k3` | Three determinant classes form the sector triple; compact index is 3 | Root construction may inherit full period branch | Boundary sectors | Yes | **Yes** if interpreted as particles | Mathematical count retained; physical wording scoped |
| `thm:period-fixed-selection` | Root-norm representatives selected over isotropic lifts | Full `Sigma perp E8` uses `G_geom` for the `A2` half | Boundary sectors | Selects `c1^2=8` | No by itself | Remains conditional through upstream carrier |
| `thm:Wilson` and `prop:W4-unique` | Group-theoretic Pati-Salam breaking by `W4` | No | Supplies `ell_W` | No | No | Unchanged; explicitly supports determinant-cube correction |
| Internal selection arc, scripts 221/230/231 | Selects odd boundary character, `E8/E6`, an `A2` gaugeable candidate and cohomological count 3 | Needed to call candidate a K3-realised physical gauge factor | Derived | Uses K3 branch | Needed to call count generations | Output wording corrected |
| Conditional mod-3 generation selector, script 189 | Combined anti-diagonal shift is invisible; phase selects multiples of 3 | No | Derived quotient | APS inflow | Yes | Replaced group equality by combined-shift redundancy |
| `prop:su4-discriminant-selection-derived` | `W4` is the Pati-Salam holonomy acting on the colour/lepton channel | Its identification with the K3 `A2` discriminant channel | Boundary character sufficient for spectral action | No | No | Classified as conditional in its “primitive closure” premise |
| Low-energy flavour, instanton and generation-labelled results | Consequences once three physical `16`s are supplied | Usually no | Usually no | No | **Yes** | No formula changes here; global status now records `G_ind` |
| Global residual summaries | Previously wrote `{I3,Lambda,sigma}` | Residual | Removed | Separate bulk premise | Residual | Replaced by `{G_geom,G_ind,Lambda,sigma}` |

## 3. Dependency chains

### Boundary/discrete chain — now free of group equality

`Ab(T*)=Z3`

`->` two primitive flat lines `ell^{+/-1}`

`->` opposite `A2/E6` discriminant forms

`->` unique glue compatibility modulo inversion

`->` boundary action depends only on `v+c`

`->` anti-diagonal quotient.

This chain needs neither `G_geom` nor `G_ind`.

### Full period-fixed K3 chain — still conditional on `G_geom`

ALE cap geometry derives `Sigma perp E6`, but not `Sigma perp A2`.  To obtain
`Sigma perp E8` and run the full period-fixed bulk selection, one must either:

1. supply `G_geom`, so unbroken represented colour roots have zero period; or
2. impose `Sigma perp A2` directly as a named period hypothesis.

Boundary-character gluing cannot fill this two-dimensional period gap because
discriminant data do not determine real periods.

### Physical-generation chain — still conditional on `G_ind`

The construction can derive a cohomological index/count 3 inside the selected
K3 branch.  It does not yet establish that the kernel/index is the multiplicity
space multiplying the fibre `16`.  This remains true even though matter
consistency shows that, if the identification is made, colour must lie inside
`E6` and the complementary `SU(3)` has the family/index role.

## 4. Normalization repair applied

The manuscript previously said that the primitive order-three line was
`L=det(U(3))`.  For the canonical Wilson element,

`W4=diag(omega,omega,omega,1)`,

the colour block has determinant `omega^3=1`.  The ordinary determinant cannot
carry the primitive boundary holonomy.

The manuscript now:

1. defines `ell_W` as the primitive charge-one associated line;
2. defines `E_C|M=ell_W^{oplus 3}` and records `det(E_C)|M=1`;
3. defines the global spin-c line as `L=L_idx`;
4. states `L_idx|M=ell_W^{+/-1}` as boundary-character matching;
5. keeps `c1(L_idx)^2=8` as a separate bulk selection statement;
6. prevents any inference from primitive boundary torsion to the bulk square.

No cube-root of `det(E_C)` is asserted.  If a later construction wants a
literal global cube root, its existence and compatibility must be proved as new
data.

## 5. Manuscript changes applied

- Added `def:three-order-three-lines`.
- Corrected `thm:austermann-k3-index` from `L=det(U(3))` to the global spin-c
  line `L_idx`.
- Updated the global APS/K3 moduli definition to carry both `ell_W` and
  `L_idx`, with their derived boundary matching.
- Rewrote `lem:primitive-det-class-nonempty` using `A2(glue)` and removed the
  invalid implication from lattice gluing to the physical Wilson line.
- Added `thm:boundary-character-glue` with exact proof and script-240 anchor.
- Made `thm:colour-period-root-summand` explicitly conditional on `G_geom`.
- Rewrote `rem:colour-period-sources` and `rem:bridge-irreducible` around the
  three-map split.
- Corrected the internal-selection arc to distinguish an `A2` candidate and a
  cohomological count from their physical interpretations.
- Replaced the mod-3 selector's “deck-centre equality” by the anti-diagonal
  combined-shift redundancy.
- Updated global status summaries from `{I3,Lambda,sigma}` to
  `{G_geom,G_ind,Lambda,sigma}`, with `G_bdry` derived.

## 6. Remaining targeted work

1. Audit `G_ind` by constructing the three-character family
   `direct_sum_v D_{ell_v}` and deciding whether the functional integral forces
   all three sectors or merely permits them.
2. Decide whether the programme wants to retain `G_geom`, replace it by the
   direct period hypothesis `Sigma perp A2`, or extend the architecture with a
   genuine gauge carrier.
3. Where downstream prose says “three generations”, distinguish predictions
   conditional on `G_ind` from statements about the mathematical index/count.

The present pass deliberately does not attempt item 1: its purpose is to make
that next question well-posed and prevent the boundary theorem from being
overextended into either the gauge/cycle or index/particle identification.
