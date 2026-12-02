# Gate 624: McKay selection of the charged representative (v94)

**Planned certificate:** `scripts/624_mckay_representative_selection.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
607--623, their scripts, notes and artifacts are read-only inputs.  No artifact
directory, shared ledger, manuscript source or downstream numerical object may
be changed.

## 1. Question and inherited boundary

Gate 622 showed that the discriminant class does not determine the bundle: four
of the six cores carry an order-three class, in the partition
`{D0,Bd}` trivial, `{E3,Bu}` one class, `{E2,Bv}` its inverse.  Gate 623 showed
the class does not determine the cohomology either --- the Gate-622
representatives have `h^1 = 0` while `h^1 != 0` is abundant elsewhere in the
same classes --- and named the resulting gap:

> Nothing in the committed machinery selects the representative, and the
> charged-mode count depends on that selection.

This gate asks whether that gap closes.  It does not construct any metric,
connection, operator, mode, profile or overlap integral, and computes no
Gate-583 observable.

## 2. Declared structural input

One dictionary is **imported, not derived here**: the McKay correspondence in
its Gonzalez-Sprinberg--Verdier / Kronheimer--Nakajima form.  For the minimal
resolution of `C^2/Gamma` with `Gamma < SU(2)`, the irreducible representations
of `Gamma` are in bijection with the nodes of the affine Dynkin diagram; the
tautological bundle `R_i` attached to node `i` has

\[
 \operatorname{rank} R_i = m_i \quad(\text{the affine mark at }i),
 \qquad
 c_1(R_i)\cdot C_j = \delta_{ij},
\]

and the affine node carries the trivial representation.  Everything else in
this gate is computed from the Gate-609 graph and the Gate-622/623 data.  The
gate must state this input in its own output and must not present it as
derived.

## 3. Obligation 1 -- Dynkin identification, derived

From the Gate-609 edge set `{14,15,16,53,62}` compute the valence profile, the
trivalent node, and the three leg lengths.  A tree with one trivalent node and
legs `(1,2,2)` is `E_6`; the certificate must obtain that profile rather than
assume the type, and must verify that `-Q` is the corresponding Cartan matrix
--- diagonal `2`, and off-diagonal `-1` exactly on the registered edges.

## 4. Obligation 2 -- the affine extension, derived by search

The affine node must **not** be attached by declaration.  Extend the graph by
one node attached to each of the six cores in turn, form the seven-by-seven
matrix `2I - A`, and retain those extensions whose kernel is one-dimensional
and spanned by a strictly positive vector.  Exactly one attachment point may
survive; the certificate must report the full six-row search, and the surviving
point must be the end of the short leg.

Normalize the kernel so the affine node has mark `1`.  Then require:

1. every mark is a positive integer;
2. `sum_i m_i = 12`, the Coxeter number `h(E_6)`, which is the same `12` the
   committed programme uses in `1/12 = 1/h(E_6)`;
3. `sum_i m_i^2 = 24 = |T^*|`, the order of the binary tetrahedral group.

## 5. Obligation 3 -- the three-way McKay agreement

Three numbers computed by three independent routes must coincide:

```text
#{ nodes with mark 1 }            from the affine Cartan kernel
|coker(-Q)|                        from the Smith normal form of -Q
|T^*_ab| = |Z/3|                   the abelianization order
```

All three must equal `3`.  This is a genuine agreement test: the first comes
from a nullspace, the second from an integer normal form, and the third is the
registered Gate-609 discriminant order.

## 6. Obligation 4 -- the selection theorem

Combine the imported dictionary with the computed data:

1. a **coefficient line is rank one**, and `rank R_i = m_i`, so the node must
   have mark one;
2. the mark-one nodes are exactly three, one of which is the affine node
   carrying the trivial representation, hence the trivial class;
3. a **charged** line has nontrivial class, which excludes the affine node;
4. therefore the node is one of the two remaining mark-one nodes, and
   `c_1(R_i)\cdot C_j = \delta_{ij}` forces the degree vector to be `e_i`.

The certificate must show this selects exactly `e_2` and `e_3`, i.e. the
Gate-622 bundles `L_1` and `L_2`, and must exhibit the contrast that makes the
selection non-vacuous: the other two cores carrying a nontrivial class,
`C_5` and `C_6`, have mark **two**, so they support rank-two tautological
bundles and no line at all.  Class alone never selected; class together with
rank one selects uniquely.

## 7. Obligation 5 -- consequence for Gate 623

Re-run the Gate-623 cohomology machinery on the selected representatives and
record that `h^1 = 0` is the value for the **selected** bundles, not an
artefact of an arbitrary choice.  The certificate must state precisely what
this does and does not close: the representative is now selected, so the
Gate-623 open item is closed at that level; `H^*` of the tube, the Kähler
metric, and every downstream object remain open.

## 8. Registered exits

1. **EXIT A -- REPRESENTATIVE SELECTED:** the Dynkin identification, the
   affine search, the three-way agreement, the selection theorem and the
   Gate-623 consequence all pass.  Report the marks and the selected degree
   vectors.
2. **EXIT H -- SELECTION HARD STOP:** the machinery is materialized but a row
   is not derivable.  Name the first missing row.
3. **EXIT C -- EXACT DYNKIN/MARK FAILURE:** the graph is not `E_6`, the affine
   search does not single out one attachment point, a mark identity fails, or
   the selection does not return `e_2` and `e_3`.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, dependency hashes,
   retained prior exits or read-only scope fails.

No exit constructs a Hermitian metric, HYM connection, Kähler metric, operator,
harmonic representative, profile or overlap integral, and none computes or
bounds a Gate-583 observable.  A selection of the representative is not a
charged mode.

Everything above this line was frozen before the certificate was created or
run.

## 9. Audited evaluation record (2026-08-16)

Two complete `--json` runs were byte-identical.  Final report:

```text
18/18 checks passed
EXIT A -- REPRESENTATIVE SELECTED
MARKS={'C1': 3, 'C2': 1, 'C3': 1, 'C4': 2, 'C5': 2, 'C6': 2} affine=1
SELECTED_DEGREE_VECTORS={'C2': [0,1,0,0,0,0], 'C3': [0,0,1,0,0,0]}
COMMON_ID=sc624-8987b9044e87fdf17339
PAYLOAD_SHA256=8987b9044e87fdf173393e102d7241351e160353df7ca6b4d297b2250e9d9168
SERIALIZED_BYTES=4213
```

The canonical invocation is

```text
numerics\venv\Scripts\python.exe -B scripts\624_mckay_representative_selection.py
```

As in Gates 619--623 the venv's recorded base interpreter was inaccessible in
the managed runner; an available CPython runtime was used with the project's
`numerics\venv\Lib\site-packages`, with nothing installed or changed.

### 9.1 Disclosed correction, made against this gate's own first run

The first complete evaluator returned `15/15` with the same exit, but three of
the numbers it claimed agreement on --- `12`, `24` and `3` --- were **constants
typed into the certificate**, and the Gate-622 comparison target was retyped
rather than read.  An agreement against a quoted constant is not an agreement.
The corrected version derives all four:

- **`h(E_6)=12`** from an exact root count: the norm-two vectors of the root
  lattice, with the Cartan matrix as Gram matrix, give `72` roots, and
  `72/6 = 12`.  The enumeration box `|x_i| <= 3` is itself justified from the
  computed data, since the finite marks are the highest-root coefficients and
  their maximum is `3`.
- **`|T^*| = 24`** and **`|T^*_{ab}| = 3`** from an explicit construction of
  `T^*` as the unit Hurwitz quaternions: closure under multiplication is
  verified, the commutator subgroup is generated and closed, and it comes out
  of order `8`.  So `24/8 = 3`.  As a by-product the certificate exhibits the
  `Q_8` inside `T^*` that the committed programme uses elsewhere.
- **the selected degree vectors** are compared against
  `gate622.REGISTERED_DEGREES` read from Gate 622's own module.

One further row was made explicit rather than implicit: the affine node's
exclusion.  It is excluded because it carries the trivial representation, hence
class zero --- not merely because it is absent from the six-curve enumeration.

### 9.2 What was proved

**Dynkin identification, derived.**  Valences `(3,1,1,1,2,2)`, a single
trivalent node `C1`, leg lengths `(1,2,2)` --- the `E_6` profile --- and `-Q` is
exactly that Cartan matrix.

**Affine extension, found by search.**  Attaching one node to each of the six
cores in turn and testing `2I-A` for a one-dimensional positive integral
kernel, exactly one attachment survives: `C4`, the end of the short leg.  The
other five give a zero-dimensional kernel.  Normalizing the affine node to `1`:

```text
C1=3   C2=1   C3=1   C4=2   C5=2   C6=2   affine=1
sum = 12 = h(E_6)          sum of squares = 24 = |T^*|
```

**The three-way agreement**, now three genuinely independent computations:

```text
mark-one nodes   = 3   from the affine Cartan nullspace
|coker(-Q)|      = 3   from the Smith normal form (1,1,1,1,1,3)
|T^*_ab|         = 3   from the quaternion construction
```

**The selection theorem.**  Four cores carry a nontrivial class ---
`C2, C3, C5, C6` --- so the class alone never selected.  A coefficient line is
rank one, and `rank R_i = m_i`, so the node must have mark one.  Of the three
mark-one nodes, the affine one carries the trivial representation and so
trivial class.  Hence exactly `C2` and `C3` survive, and
`c_1(R_i).C_j = delta_ij` forces the degree vectors `e_2` and `e_3` --- which
are Gate 622's own registered charged bundles.  The rejection is substantive
rather than definitional: `C5` and `C6` carry the same two nontrivial classes
but have mark **two**, so they support rank-two tautological bundles and no
line at all.

**Consequence for Gate 623.**  Re-running the Gate-623 machinery on the
selected representatives returns `h^0=2, h^1=0` for both.  So `h^1=0` is the
value for the *selected* bundles, not an artefact of an arbitrary choice.

### 9.3 What this closes, and what it does not

Gate 623's named gap --- that nothing selected the representative --- is
**closed**, subject to the declared McKay input.  The charged-mode count on `E`
is therefore now determined, and it is zero at first order.

Unchanged and still open: `H^*` of the tube, of which Gate 623 computed only
the first term `H^*(E, L|_E)`; the Kähler metric, and with it the Laplacian,
the Dirac operator and the HYM connection; harmonic representatives and charged
resolved-core profile shapes; and every Gate-583 observable.  A selection of
the representative is not a charged mode.
