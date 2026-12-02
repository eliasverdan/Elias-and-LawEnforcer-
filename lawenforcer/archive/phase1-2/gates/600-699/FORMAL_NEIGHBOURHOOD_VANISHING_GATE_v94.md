# Gate 625: formal-neighbourhood vanishing for the selected charged lines (v94)

**Planned certificate:** `scripts/625_formal_neighbourhood_vanishing.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
607--624, their scripts, notes and artifacts are read-only inputs.  No artifact
directory, shared ledger, manuscript source or downstream numerical object may
be changed.

## 1. Question and inherited boundary

Gate 623 computed `h^0` and `h^1` on the exceptional configuration `E` and was
explicit that this is only the **first term of the formal neighbourhood**: a
vanishing on `E` is a statement about `E` only.  Gate 624 selected the
representative, so the bundles are now fixed --- the tautological lines at the
two mark-one nodes, with degree vectors `e_2` and `e_3` --- and both have
`h^1(E) = 0`.

Because the restriction maps `H^1((n+1)E) -> H^1(nE)` are surjective, `h^1(nE)`
is non-decreasing in `n`, so vanishing at `n=1` does **not** imply vanishing in
the limit.  This gate asks the next question:

> Does `H^1` vanish on the whole formal neighbourhood, i.e. is
> `h^1(nE, L) = 0` for every `n`, for the Gate-624 selected lines?

It builds no metric, connection, operator, harmonic representative, profile or
overlap integral, and computes no Gate-583 observable.

## 2. Frozen dependencies, scope and arithmetic

Consume, without mutation, Gate 607's manifest and hashes, and the notes and
scripts of Gates 609, 620, 621, 622, 623 and 624.  These prior results must be
retained verbatim:

```text
609  39/39 PASS, EXIT A -- ABSTRACT BENCHMARK, sc609-f4b3ba672574799d07ba
620  19/19 checks passed, EXIT A -- EMBEDDED TUBULAR RADIUS, sc620-1d6e0f3dfa2817853fd0
621  16/16 checks passed, EXIT A -- CANONICAL VOLUME PRODUCTIZED ON THE TUBE,
     sc621-b38ebf8267504a021976
622  19/19 checks passed, EXIT A -- CHARGED LINES REALIZED ON THE TUBE,
     sc622-01c00087c13b31d179cf
623  18/18 checks passed, EXIT A -- CENSUS COMPLETE, sc623-2e6c4bb32178caacad62
624  18/18 checks passed, EXIT A -- REPRESENTATIVE SELECTED, sc624-8987b9044e87fdf17339
```

The evaluator is read only, disables bytecode, passes a syntax-tree mutation
guard, and verifies a before/after inventory.  All arithmetic is exact integer
and rational.  Sampling and floating-point classification are forbidden.

## 3. Obligation 1 -- rationality, derived

With `K_X` trivial, `p_a(Z) = 1 + (z^T Q z)/2` for a cycle `Z` with coefficient
vector `z`.  The certificate must derive, not assume:

1. `Q` is negative definite --- by the exact signs of its leading principal
   minors;
2. `Q` has even diagonal;
3. hence `z^T Q z` is an even negative integer for every nonzero integer `z`,
   so `z^T Q z <= -2` and `p_a(Z) <= 0` for every cycle `Z > 0`.

This is Artin's rationality criterion.  It must also be confirmed by exhaustive
evaluation over a frozen box, so the general argument and the finite evidence
are both present.

## 4. Obligation 2 -- the no-dead-end lemma, derived

Prove the following by exact linear algebra rather than by search:

> For every integer `w >= 0` with `w != 0` there is an index `i` in the support
> of `w` with `(Qw)_i <= 1`.

The proof runs: if `(Qw)_i >= 2` for all `i` in `S = supp(w)`, restrict to `S`.
Since `w` vanishes off `S`, `(Q_S w_S)_i = (Qw)_i >= 2`, so
`(-Q_S) w_S <= -2\cdot\mathbf 1`.  If every principal submatrix `-Q_S` is
positive definite with an **entrywise non-negative inverse having positive row
sums**, then applying `(-Q_S)^{-1}` gives `w_S <= -2 (-Q_S)^{-1}\mathbf 1 < 0`,
contradicting `w_S > 0`.

The certificate must verify the hypothesis on **all 63** nonempty principal
submatrices: positive definiteness, entrywise non-negative inverse, and
strictly positive row sums of that inverse.  Note that strict entrywise
positivity of the inverse is **false** here --- a disconnected subgraph such as
`{C_1,C_2}` gives a diagonal block --- so the certificate must test the
non-negative-plus-positive-row-sum form and must not test the strict form.

The lemma must additionally be confirmed by exhaustive evaluation over a frozen
box.

## 5. Declared structural input

One theorem is **imported, not derived here**: Artin's and Laufer's result that
on the resolution of a rational surface singularity every cycle `Z > 0` admits
a computation sequence `0 = Z_0 < Z_1 < \cdots < Z_m = Z` with
`Z_{k+1} = Z_k + C_{i_k}` and `Z_k \cdot C_{i_k} \le 1` for every `k`.  The gate
must state this as imported in its own output, and must verify its conclusion
directly in the frozen range of §6 rather than relying on it there.

## 6. Obligation 3 -- exhaustive verification of computation sequences

For each `n` from `1` to a frozen `N`, search exhaustively for a sequence of
single-curve additions from `0` to `nE` such that **`Z_k \cdot C_{i_k} \le 1` at
every step**.  This condition is deliberately independent of `L`: it is
stronger than needed for any one bundle and therefore covers every nef line
bundle at once.  Report success or failure per `n` and serialize one explicit
witness sequence with its `Z_k \cdot C_{i_k}` values.

A pure layer-by-layer sequence must **not** be assumed: the certificate must
record that adding `C_1` inside a layer step from `kE` requires
`k + s_4+s_5+s_6 \le 1` and so is impossible for `k \ge 2`, which is why the
search is over all orders.

## 7. Obligation 4 -- the vanishing

For the Gate-624 selected bundles, whose degree vectors must be read from Gate
622 rather than retyped, the graded piece at step `k` is
`L(-Z_k)|_{C_{i_k}} = O_{P^1}(L\cdot C_{i_k} - Z_k \cdot C_{i_k})`.  With
`L\cdot C_i \ge 0` and `Z_k\cdot C_{i_k} \le 1` its degree is `>= -1`, so its
`h^1` vanishes.  The certificate must evaluate every graded degree along the
witness sequences and confirm each is `>= -1`, then conclude
`h^1(nE, L) = 0` for `n <= N` from the verified sequences, and for all `n`
under the §5 import.

## 8. Obligation 5 -- the honest reading

The certificate must state plainly, in its own output, that this is a statement
about **coherent sheaf cohomology**.  The Gate-583 charged kernels are `L^2`
APS Dirac kernels on a manifold with boundary.  Identifying the two requires
Hodge theory, hence a metric and a boundary condition, neither of which exists
yet.  A coherent `H^1` vanishing constrains the holomorphic sector; it is not a
computation of an APS kernel and may not be reported as one.

## 9. Registered exits

1. **EXIT A -- FORMAL NEIGHBOURHOOD VANISHING:** rationality, the lemma, the
   computation sequences in the frozen range and the graded degrees all pass.
   Report `h^1(nE, L) = 0` for `n <= N`, and the all-`n` statement explicitly
   labelled as resting on the §5 import.
2. **EXIT H -- VANISHING HARD STOP:** a search fails at some `n <= N`, or a
   required row is not derivable.  Name the first `n` and the blocking state.
3. **EXIT C -- EXACT LATTICE FAILURE:** negative definiteness, the even
   diagonal, the submatrix hypothesis, the lemma or a graded degree is false.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, dependency hashes,
   retained prior exits or read-only scope fails.

No exit constructs a metric, connection, operator, mode, profile or overlap
integral, and none computes or bounds a Gate-583 observable.

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-16)

Two complete `--json` runs were byte-identical.  Final report:

```text
17/17 checks passed
EXIT A -- FORMAL NEIGHBOURHOOD VANISHING
THICKENING_BOUND=6  (frozen; all-n rests on the declared import)
MINIMUM_GRADED_DEGREE=-1  (needs >= -1)
CHARGED_H1_MODES=0
COMMON_ID=sc625-51a581b6f57939e26e7b
PAYLOAD_SHA256=51a581b6f57939e26e7b...  SERIALIZED_BYTES=17950
```

The canonical invocation is

```text
numerics\venv\Scripts\python.exe -B scripts\625_formal_neighbourhood_vanishing.py
```

As in Gates 619--624 the venv's recorded base interpreter was inaccessible in
the managed runner; an available CPython runtime was used with the project's
`numerics\venv\Lib\site-packages`, with nothing installed or changed.

### 10.1 Disclosed corrections

**Caught before registration.**  The natural strong form of the §4 hypothesis
--- every principal submatrix of `-Q` has a strictly entrywise-positive inverse
--- is **false** here: `{C_1,C_2}` is disconnected, so `-Q` restricted there is
diagonal and its inverse has zero off-diagonal entries.  Thirty-eight of the
sixty-three submatrices fail the strict form.  The registration was written
around the correct weaker hypothesis (non-negative inverse with positive row
sums), which still yields the contradiction, and the certificate explicitly
records the strict form as false so it cannot later be mistaken for what was
used.

**Caught after the first run.**  That run returned `16/16` with the same exit,
but the §4 lemma **did no work**: the conclusion came entirely from the §6
exhaustive search, leaving the derivation decorative.  The certificate now
makes it load-bearing --- the lemma is verified at all 126 states the witness
sequences actually pass through, and its reach is recorded exactly:

> it gives, at every cycle `Z > 0`, a curve *already in the support* with
> `Z\cdot C_i \le 1`, so the process never dead-ends on its support; it does
> **not** force that index to be an unsaturated one, so it does not by itself
> build a full sequence to `nE`.

A second gap was closed in the same pass: the evenness of `z^T Q z`, which the
rationality argument needs, was asserted in prose and only the diagonal was
checked.  It is now confirmed exhaustively --- zero odd values over the box.

### 10.2 What was proved

**Rationality, derived.**  Leading principal minors `(-2,4,-8,12,-10,3)`
alternate, so `Q` is negative definite; the diagonal is even; hence `z^T Q z`
is an even negative integer and so `<= -2`, giving `p_a(Z) <= 0` for every
cycle `Z > 0` with `K_X` trivial.  Confirmed exhaustively on the box: maximum
value `-2`, zero violations, zero odd values.

**The no-dead-end lemma, derived.**  All 63 principal submatrices of `-Q` are
positive definite with entrywise non-negative inverse and strictly positive row
sums, which is exactly what the contradiction argument needs.  Confirmed on
15624 nonzero vectors with zero violations.

**Computation sequences.**  A pure layer-by-layer route is impossible: from
`kE` the step adding `C_1` has `Z\cdot C_1 = k + s_4+s_5+s_6`, so it fails for
`k >= 2`.  The search therefore ranges over all orders, and finds an
`L`-independent sequence to `nE` --- with `Z_k\cdot C_{i_k} \le 1` at every
step --- for every `n` from 1 to 6.  Because the condition is independent of
`L`, one sequence serves **every** nef line bundle at once.  A witness for `2E`
is serialized.

**The vanishing.**  The Gate-624 selected lines are nef, their degree vectors
read from Gate 622 rather than retyped.  Along every witness the graded piece
`O_{P^1}(L\cdot C_{i_k} - Z_k\cdot C_{i_k})` has degree `>= -1`, with the
minimum attained exactly at `-1` --- so the test is tight, not slack.  Hence
`h^1(nE, L) = 0` for `n <= 6`, and for all `n` under the declared import.  The
charged `H^1` mode count on the formal neighbourhood is **zero**.

### 10.3 The honest reading

This closes the gap Gates 623 and 624 named: the vanishing is no longer a
statement about the reduced configuration only.  Note it was not implied by
Gate 623 --- the restriction maps `H^1((n+1)E) \to H^1(nE)` are surjective, so
`h^1(nE)` is non-decreasing and vanishing at `n=1` says nothing about the
limit.

What this is **not**: an APS kernel.  This is coherent sheaf cohomology.  The
Gate-583 charged kernels are `L^2` APS Dirac kernels on a manifold with
boundary, and identifying the two requires Hodge theory, hence a metric and a
boundary condition, neither of which exists.  A coherent `H^1` vanishing
constrains the holomorphic sector and may not be reported as a mode count for
the physical operator.

Still open and untouched: the Kähler metric, and with it the Laplacian, the
Dirac operator and the HYM connection; harmonic representatives and charged
resolved-core profile shapes; and every Gate-583 observable.
