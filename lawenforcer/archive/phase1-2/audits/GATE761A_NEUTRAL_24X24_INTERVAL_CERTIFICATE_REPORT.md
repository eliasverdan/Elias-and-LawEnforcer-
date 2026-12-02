# Gate 761A neutral 24 by 24 interval-certificate report

Date: 2026-09-01  
Status: **PARTIAL RIGOROUS CERTIFICATE / COMPLEMENT EXPLICITLY UNRESOLVED**  
Scope: noncanonical successor audit; no Gate, Card, coefficient, fit, or frozen-engine edit

## 1. Hard result

The corrected-sign neutral Card is now proved nonsingular on a disjoint union
covering

\[
  0.21948242187500003
\]

of the area of

\[
  (q,\theta)\in[0.03,8]\times[0,\pi].
\]

The proof consists of `2162` accepted interval boxes.  Of these, `664` close
in the chart-free matching form and `1498` close in a separately certified
response chart.  The largest accepted midpoint-preconditioner bound is

\[
  \rho=0.9799721860324433 < 0.98 < 1.
\]

Thus every accepted box is zero-free by a Neumann/Rump nonsingularity
criterion.  This is stronger than point sampling: it covers every real
`(q,theta)` inside each accepted box.

The calculation does **not** prove the complete rectangle zero-free.  The
remaining area fraction

\[
  0.780517578125
\]

is retained as `17772` explicit, mutually disjoint boxes in
`GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE_RESULT.json`.  Those boxes were
left in the adaptive queue when the hard `18000`-evaluation budget was
reached.  They are unproved, not failed, and no zero is inferred in them.

Accordingly the correct successor verdict is

\[
 \boxed{\text{POSITIVE-MEASURE ZERO-FREE THEOREM; GLOBAL EXCLUSION OPEN}.}
\]

## 2. Exact algebraic reduction used

With the already-derived native lower-pairing minus sign, both the reduced
and chart-free `48 x 48` antisymmetric neutral matrices have the exact
spin-bipartite form

\[
 P^T A P=\begin{pmatrix}0&X\\-X^T&0\end{pmatrix}.
\]

Hence a neutral zero is equivalent to singularity of a `24 x 24` complex
matrix `X`.  The new implementation constructs this block directly.

The chart-free expression contains no inverse of the response denominator
`D`, so it remains valid on boxes crossing a reduced-chart pole.  Five
independent point probes at `(0.03,0)`, `(0.03,pi)`, `(0.73,1.17)`,
`(1,0.7)`, and `(8,pi)` establish all of the following:

- the frozen `48 x 48` kernel has the required bipartite form, with maximum
  infinity-norm residual `5.606378381884428e-17`;
- the independently coded chart-free `24 x 24` formula encloses the frozen
  engine value at every probe;
- the independently coded reduced-chart formula also encloses the frozen
  engine value at every probe;
- the largest absolute chart-free midpoint discrepancy is
  `3.5390257835388184e-8` at the exponentially scaled `(8,pi)` probe, and is
  inside its outward enclosure;
- the largest reduced-chart midpoint discrepancy at the same probe is only
  `6.217248937900877e-15`.

The last comparison identifies cap conditioning, rather than a small
physical reduced-kernel gap, as the source of the difficult high-`q`
chart-free numerics.

## 3. Two certified charts

### 3.1 Chart-free form

Scalar hyperbolic and trigonometric ranges are evaluated by interval
arithmetic.  They are propagated through the exact Card matrices as complex
midpoint-radius disks.  Every dense matrix product adds a conservative
floating-product gamma bound, and every stored radius is rounded upward.

For an interval matrix `X(B)`, a numerical midpoint inverse `R` is used only
as a preconditioner.  The box is accepted when an induced-norm upper bound
satisfies

\[
  \|I-RX(B)\| < 0.98.
\]

Because the bound is strictly below one, `R X(q,theta)` and hence
`X(q,theta)` are invertible everywhere on the box.  No assertion that the
floating midpoint inverse is exact is needed; its multiplication error is
included in the ball radius.

### 3.2 Reduced response chart

At high `q`, the chart-free cap carries large hyperbolic factors and is badly
conditioned.  The successor therefore also tests the response chart, but
only after proving that `D` is uniformly invertible on that box.

It first encloses

\[
 E_D=I-R_DD(B)
\]

and requires `||E_D||_infinity < 0.90`.  It then encloses

\[
 W=-D^{-1}N
\]

by a componentwise outward Neumann comparison, builds the reduced `24 x 24`
block, and applies the same strict nonsingularity test.  The largest
denominator-chart bound among accepted reduced boxes is
`0.42304770203175524`.

This is a genuine chart atlas: a reduced-chart pole cannot be skipped,
because any box not certified in that chart is sent to the chart-free form
and then subdivided if necessary.

## 4. What was and was not frozen

The run made:

- zero Card-coordinate changes;
- zero changes to the preregistered diagnostic grid or its threshold;
- zero coefficient searches or observed-data fits;
- zero canonical edits;
- one in-memory algebraic replacement: the already-derived native minus sign
  in the lower conjugate Majorana pairing block.

The value `0.98` is a new conservative proof-acceptance ceiling below the
mathematical threshold one.  It is not a fitted physical threshold and does
not alter the earlier finite diagnostic.

The parameter statement proved is relative to the exact binary64 values
consumed by the frozen engine.  The interval program encloses those values;
it does not reinterpret the displayed decimal Card entries as a new
continuum of parameters.

## 5. Shape and limitation of the present coverage

Coverage by broad `q` band is:

| `q` band | certified area fraction within band |
|---:|---:|
| `[0.03,0.1]` | `0.1795131138392867` |
| `[0.1,0.5]` | `0.5409011840820299` |
| `[0.5,1]` | `0.7590441894531252` |
| `[1,2]` | `0.7415484619140635` |
| `[2,4]` | `0.1996389770508441` |
| `[4,6]` | less than `1.2e-13` |
| `[6,8]` | less than `1.3e-13` |

This pattern is an artifact of the largest-area-first schedule and hard
budget.  In particular, point enclosures and small-box probes at `q=8`
successfully close in the reduced chart.  The absence of certified area in
the last two broad bands is therefore not evidence of a high-`q` zero.

All unresolved leaves have adaptive depth two or three (`7804` and `9968`
boxes respectively).  They were not evaluated at their final stored
resolution.  The JSON list, rather than a bounding rectangle, is the exact
unresolved set.

The smallest midpoint relative singular margin among accepted boxes is
`0.011302218909735833`.  This number is only a diagnostic; acceptance rests
on the outward interval residual, not on the midpoint SVD.

## 6. Remaining decisive work

The next efficient continuation should consume the stored unresolved leaves
directly, rather than restarting the full rectangle.  Before merely adding
more boxes, it should improve dependency control in one of two ways:

1. propagate first-derivative interval/Taylor models for the shared `N,D`
   transfer functions, retaining their correlation in `-D^{-1}N`; or
2. analytically rescale the high-`q` transfer matrices before forming either
   chart, then prove an explicit uniform remainder bound.

The present run did not obtain the requested uniform large-`q` theorem.  It
does show why the earlier elementary bound was weak and supplies a certified
second chart that remains numerically well scaled at individual high-`q`
boxes.

Even a completed Euclidean magnitude certificate would still not determine
the Pfaffian orientation/eta phase or Minkowski residues.  It therefore
would not by itself reopen Gate 761.

## 7. Artifacts and hashes

| Artifact | SHA-256 |
|---|---|
| `GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py` | `EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232` |
| `GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE_RESULT.json` | `AF642D8B8F1B46C93F36B062C503503E5FD35F4D4ABBFDBBF54862A2E3D5ECC9` |
| frozen synthetic Card | `B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65` |
| frozen neutral magnitude engine | `C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB` |
| frozen charged parent engine | `F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD` |

The result JSON is the machine-readable certificate manifest and the exact
unresolved-box ledger.  The report is explanatory and noncanonical.
