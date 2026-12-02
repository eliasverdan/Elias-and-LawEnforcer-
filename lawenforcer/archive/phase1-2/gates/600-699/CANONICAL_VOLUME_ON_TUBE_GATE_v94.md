# Gate 621: canonical holomorphic 2-form and Ricci-flat volume on the certified tube (v94)

**Planned certificate:** `scripts/621_canonical_volume_on_tube.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
607--620, their scripts, notes and artifacts are read-only inputs.  No artifact
directory, shared ledger, manuscript source or downstream numerical object may
be changed.

## 1. Question and inherited boundary

Gate 620 certifies `r=1/65536` as an embedded tubular radius: the fifteen model
footprints embed the Gate-609 `E6` plumbing into the fixed Gate-607 resolved
K3.  Its record leaves the K3 Yau metric, HYM connection, mesh, collar flow,
APS operator, kernel and charged profiles unpromoted, each needing its own
gate.

Solving for the Yau metric is a PDE and is not attempted here.  This gate asks
a strictly weaker question that needs no PDE:

> On the certified tube, is the **canonical holomorphic 2-form** `Omega`
> materializable chart by chart, nowhere zero with exact two-sided rational
> bounds, and does it glue?  If so, the Ricci-flat volume density `|Omega|^2`
> is pinned on the tube **without solving anything**, because a Calabi--Yau
> metric in any Kähler class has volume form proportional to `|Omega|^2`.

The value is a quantitative one.  If `|Omega|^2` is close to the flat product
density exactly where the Gate-583 charged resolved-core profiles live, then
one of the two ingredients of those profiles is fixed with a certified error,
and only the Kähler metric remains.  If it is not close, that is equally
informative and must be reported as such.

This gate constructs **no** metric, connection, mesh, operator, mode, profile
or overlap integral, and computes no Gate-583 observable.

## 2. Frozen dependencies, scope and arithmetic

Consume, without mutation, Gate 607's manifest, hashes, resolved atlas and
transition-cocycle artifacts, `scripts/sc491_k3_atlas_helpers.py`, and the
notes and scripts of Gates 608, 609, 612, 614, 616 and 620.  These prior
results must be retained verbatim:

```text
608  18/18 checks passed, EXIT A
609  39/39 PASS, EXIT A -- ABSTRACT BENCHMARK, sc609-f4b3ba672574799d07ba
612  40/40 checks passed, EXIT H, sc612-85996490a880cec4c276
614  28/28 checks passed, EXIT H, sc614-79c46fe2d187f4f30e66
616  26/26 checks passed, EXIT H, sc616-73081716cdb30650e41d
620  19/19 checks passed, EXIT A -- EMBEDDED TUBULAR RADIUS,
     sc620-1d6e0f3dfa2817853fd0,
     LARGEST_CERTIFIED_EMBEDDED_RADIUS=1/65536
```

The evaluator is read only, disables bytecode, passes a syntax-tree mutation
guard, and verifies a before/after inventory of every consumed input.  All
decisions use exact SymPy identities and exact rational complex-polydisc
majorants.  Sampling and floating-point classification are forbidden; decimal
values may be printed as commentary only.

The tested radius is the Gate-620 certified `r=1/65536` with the frozen
compact-model and open-proof constants of Gate 616.

## 3. The residue construction and why the ambient factor must cancel

Gate 608 certifies, for every chart, both

```text
F(forward(c))  =  factor(c) * f(c),
det(d forward / d c)  =  jacobian_unit * factor(c),      jacobian_unit = +-1,
```

where `F` is the frozen root Weierstrass equation and `f` the chart equation.
Hence the ambient 3-form pulls back as

\[
 \frac{dU\wedge dX_p\wedge dY_p}{F}
 \;=\;
 \varepsilon\,\frac{dc_1\wedge dc_2\wedge dc_3}{f},
 \qquad \varepsilon=\text{jacobian\_unit},
\]

the `factor` cancelling **exactly** between numerator and denominator.  The
Poincaré residue is therefore

\[
 \Omega \;=\; \varepsilon\,
 \frac{dc_1\wedge dc_2}{\partial f/\partial c_3}.
\]

This is the registered construction.  A certificate that carries `factor`
into the answer, or that asserts the cancellation instead of re-deriving both
Gate-608 identities, does not pass.

## 4. Obligation 1 -- residue trivialization on all fifteen arms

For each of the fifteen Gate-620 arms, using that arm's frozen
parameterization `(c_1,c_2,c_3) = (Z, W, centre(Z)+D)` up to the registered
coordinate ordering, the certificate must:

1. re-derive both Gate-608 identities for the arm's chart and record
   `jacobian_unit`;
2. prove the parameterization is **unimodular**, i.e. the Jacobian determinant
   of `(Z,W,D) -> (c_1,c_2,c_3)` is exactly `+-1`, so that
   `dc_1\wedge dc_2\wedge dc_3 = +- dZ\wedge dW\wedge dD`; and
3. serialize `Omega = eta * dZ ^ dW / (partial f / partial D)` with the
   composite sign `eta` recorded, and the exact polynomial
   `partial f / partial D` in the arm parameters.

A row that omits the unimodularity determinant, or that reports a sign without
deriving it, does not pass.

## 5. Obligation 2 -- two-sided bounds and crepancy on the tube

For each arm prove exact rationals `0 < lo <= |partial f/partial D| <= hi` on
the arm's parameter polydisc:

- the lower bound is the Gate-620 / Gate-612 Rouché **derivative** ledger for
  that arm, which Gate 620 certified strictly positive;
- the upper bound is an exact polynomial complex-polydisc majorant.

Then `1/hi <= |Omega / (dZ ^ dW)| <= 1/lo` on the whole arm.  Because the
fifteen arms cover a neighbourhood of all six exceptional curves, this is an
executable **crepancy certificate on the tube**: `Omega` acquires neither a
zero nor a pole along any exceptional curve, with explicit constants.  A
statement of crepancy inherited from a general theorem, without these
constants, does not pass.

## 6. Obligation 3 -- the residue cocycle on the ten intended edges

For each of the ten Gate-616 intended edges `A -> B` with transition `T`, the
two residues agree if and only if the pulled-back 3-forms agree, i.e.

\[
 \varepsilon_A\,(f_B\circ T) \;=\; \varepsilon_B\,\det(\partial T/\partial c_A)\,f_A
\]

as rational functions.  Note that the two signs are **not** free: they are the
Gate-608 `jacobian_unit` values of the two charts, so each edge is a genuine
prediction.  All ten must hold exactly.  The certificate must also record the
unit `det(partial T / partial c_A)` for each edge.

If these hold, `Omega` is one global nowhere-zero holomorphic 2-form on the
certified tube and `|Omega|^2` is a single well-defined volume density there.

## 7. Obligation 4 -- the volume census and its honest reading

For each arm define the **flatness defect**

\[
 \mathrm{defect} \;=\; \max\!\left(hi-1,\;1-lo\right),
\]

measuring how far `|Omega|^2` is from the flat product density `|dZ ^ dW|^2` in
that arm's own frame.  Report the defect for all fifteen arms, grouped by the
source piece, and state explicitly which arms carry the Gate-583 charged
resolved-core profiles, namely the three final-conic `e` caps and the three
final-conic `c` caps of `C4`, `C5`, `C6`.

The certificate must then serialize the residual split without overstating it:

- **pinned by this gate:** the canonical volume density on the tube, hence any
  integral of holomorphic data against `|Omega|^2`, with certified constants
  and no PDE;
- **still open:** the Kähler metric itself, and therefore the Laplacian, the
  Dirac operator, the HYM connection, the harmonic representatives, the
  charged profile shapes and every Gate-583 observable.

A volume statement may not be presented as a profile, a mode, or a bound on
any Gate-583 quantity.

## 8. Registered exits

1. **EXIT A -- CANONICAL VOLUME PRODUCTIZED ON THE TUBE:** all four
   obligations pass at `r=1/65536`.  Report the fifteen two-sided bounds and
   the flatness defects.
2. **EXIT H -- CANONICAL VOLUME HARD STOP:** the trivialization is
   materialized but a bound, sign or cocycle row is not derivable.  Name the
   first missing row and retain no volume claim.
3. **EXIT C -- EXACT RESIDUE/COCYCLE FAILURE:** a Gate-608 identity, a
   unimodularity determinant, a sign prediction or a cocycle identity is false.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, dependency hashes,
   retained prior exits or read-only scope fails.

Under every exit the readiness of the K3 Yau metric, HYM connection,
conforming Wilson-complement mesh, collar flow, APS operator, kernel,
cokernel, charged resolved-core profiles and overlap integrals remains
**false**, and the Gate-583 wall is untouched.

Everything above this line was frozen before the certificate was created or
run.

## 9. Audited evaluation record (2026-08-16)

The read-only certificate was run repeatedly with the project scientific
packages; two complete `--json` runs were byte-identical.  Final report:

```text
16/16 checks passed
EXIT A -- CANONICAL VOLUME PRODUCTIZED ON THE TUBE
CERTIFIED_RADIUS=1/65536
WORST_PROFILE_ARM_FLATNESS_DEFECT=0.00148407591
FIRST_MISSING_ROW=none
COMMON_ID=sc621-b38ebf8267504a021976
PAYLOAD_SHA256=b38ebf8267504a021976e8c8413155a61920beb061a1684e210292cec57010c0
SERIALIZED_BYTES=108051
```

The canonical invocation is

```text
numerics\venv\Scripts\python.exe -B scripts\621_canonical_volume_on_tube.py
```

As in Gates 619 and 620, the Microsoft Store base interpreter recorded by that
venv was inaccessible inside the managed runner; the audit used an available
CPython runtime with the project's `numerics\venv\Lib\site-packages`, and no
package was installed or changed.

### 9.1 Disclosed correction to this gate's own §5

Section 5 as frozen names the Gate-620/612 Rouché derivative ledger as the
lower-bound source for every arm.  Executing it exposed that this is **wrong
for two of the fifteen arms**: Gate 612 proves the outer-arm ledgers on its
crossing-base domain `|Z|<=2/5`, whereas the Gate-616 outer arm predicate is
`|Z|<=3/2`.  Importing that ledger would have carried a bound from a strictly
smaller domain.

The certificate therefore **derives** the lower bound on each arm's own
polydisc by one uniform rule: the main part is the product of the arm's own
registered lower-predicate expressions (the empty product being `1`), pushed
through the arm parameterization; a rational multiplier is extracted; and the
remainder is majorized on the same polydisc.  This covers the thirteen
constant-pivot arms and the two central bulk arms without a special case.  The
Gate-612 value is retained for comparison only, and where the derived bound is
weaker the gap is **explained executably**: the certificate recomputes on the
narrower Gate-612 base domain and requires the ledger value to be recovered
there.  Exactly two arms need that explanation, and they are exactly
`C2_outer_e_cap` and `C3_outer_e_cap` — the predicted pair.

Two coding defects were caught and fixed in the same pass: the first main-part
rule failed on all thirteen arms with no lower predicates, and the lower-
predicate expressions were initially used in chart symbols without being
pushed through the arm parameterization.

**Consequence for Gate 620.**  Gate 620's immersion step used the same ledger
values, so for those two arms its pivot-derivative positivity was, strictly,
certified on a subdomain.  This gate repairs that: the derived full-domain
bounds are `0.99999995` and `0.99999984`, both positive, so Gate 620's
immersion conclusion and its `EXIT A` stand unchanged.  Gate 620's note and
certificate are untouched; this paragraph is the repair record.

### 9.2 What was proved

**Obligation 1.**  Both Gate-608 identities were re-derived for all ten tube
charts, giving the Jacobian units

```text
B4D:v +1   B4D:u -1   B4A:w -1   B2:t +1   Bd:e -1
Bd:c  +1   Bu:e  -1   Bu:c  +1   Bv:e  +1  Bv:c  -1
```

so the ambient `factor` cancels exactly inside the residue.  All fifteen arm
parameterizations are **unimodular** (determinant exactly `+-1`), so
`Omega = eta * dZ ^ dW / (partial f/partial D)` with `eta` the product of the
chart unit and the parameterization sign.  Because the determinant of the full
three-by-three change is used, the differing coordinate orders across charts
are handled automatically.

**Obligation 2.**  Every arm has `0 < lo <= |partial f/partial D| <= hi`
derived on its own polydisc, hence
`1/hi <= |Omega/(dZ ^ dW)| <= 1/lo`.  This is an executable **crepancy
certificate on the tube**: `Omega` has neither a zero nor a pole along any of
the six exceptional curves, with explicit constants rather than an appeal to a
general theorem.

**Obligation 3.**  The residue cocycle closes on all ten intended edges.  The
two signs per edge are *not* fitted: they are the Gate-608 Jacobian units, so
each edge is an independent prediction, and all ten are exact.  The transition
units are the expected reciprocal squares — `a_d^-2`, `(a_d+1)^-2`, `c_r^-2`,
`e^4`.  Hence `Omega` is one global nowhere-zero holomorphic 2-form on the
certified tube.

**Obligation 4 — the volume census.**  Flatness defects of `|Omega|^2` against
the flat product density, by group:

| arms | defect |
|---|---|
| `C2`/`C3` reciprocal and outer caps | `5.0e-8` to `1.6e-7` |
| `C4`/`C5`/`C6` final `c` caps | `9.2e-5` to `1.5e-3` |
| `C4`/`C5`/`C6` final `e` caps | `4.1e-4` |
| `C1` crossing arms | `0.4` |
| `C1` central bulk arms | `2.75` (density band `[0.267, 25]`) |

The reading that matters: **on the six arms where the Gate-583 charged
resolved-core profiles would live — the final-conic `e` and `c` caps of `C4`,
`C5`, `C6` — the Ricci-flat volume density is the flat product density to
within `1.5e-3`.**  On the central curve's bulk it is genuinely not flat, by a
factor of up to `25`.

### 9.3 Honest reading and retained boundary

What this gate pins, with no PDE solved: the canonical holomorphic 2-form on
the tube, the Ricci-flat volume density `|Omega|^2` with certified constants,
crepancy on the tube, and therefore any integral of holomorphic data against
`|Omega|^2`.

What remains open and untouched: the Kähler metric itself, and with it the
Laplacian, the Dirac operator, the HYM connection, the harmonic
representatives, the charged resolved-core **profile shapes**, and every
Gate-583 observable.  A volume density is one of two ingredients in those
profiles; this gate fixes that one and makes no claim about the other.  The
`~x2` diagonal-channel core enhancement named as the Gate-583 revival price is
neither established nor excluded here.
