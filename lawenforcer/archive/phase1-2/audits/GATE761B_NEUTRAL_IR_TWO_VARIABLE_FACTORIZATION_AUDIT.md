# Gate 761B neutral two-variable IR factorization audit

Date: 2026-09-01  
Status: **the entire low-momentum neutral strip is now proved zero-free away
from its single classified origin zero**  
Canonical/frozen files changed: none  
Decision code:
`761B-NEUTRAL-IR-PUNCTURED-STRIP-CLOSED__GLOBAL-COMPLEMENTS-REMAIN`

## 1. Decisive result

For the frozen synthetic Card and the corrected native Majorana sign, the
exact `24 x 24` neutral bipartite block is nonsingular on

\[
 0\le q\le0.03,\qquad 0\le\theta\le\pi,
 \qquad (q,\theta)\ne(0,0).
\]

Thus the already-classified nullity-six point at the origin is the only
neutral zero in the complete low-`q` strip.  There is no unresolved infrared
sliver left.

On the `theta=0` axis the result is stronger than zero exclusion.  If `X24`
denotes the bipartite block, then

\[
 \det X_{24}(q,0)=q^6 F(q),\qquad F(q)\ne0
 \quad(0\le q\le0.03).
\]

The previously observed sixth-order slope is therefore now an interval
theorem rather than a floating-point diagnostic.  In the doubled `48 x 48`
antisymmetric form this is sixth order for the Pfaffian magnitude and twelfth
order for the determinant.

## 2. Why the origin cannot be scanned directly

The origin has six expected light directions, so a raw inverse test must fail
there.  The proof first removes the uniformly invertible 18-dimensional heavy
block and works with its exact six-dimensional Schur complement `S`.

Wilson reflection gives

\[
 X(q,-\theta)=E X(q,\theta)E,
\]

and every light entry of `E` is `+1`.  Hence the reduced light block is even
in `theta`.  Together with `S(0,0)=0`, Taylor's integral identities give

\[
 S(q,\theta)=qA(q)+\theta^2B(q,\theta),
\]

where

\[
 A(q)=\int_0^1 \partial_qS(tq,0)\,dt,
 \qquad
 B(q,\theta)=\int_0^1(1-t)\partial_\theta^2S(q,t\theta)\,dt.
\]

The certificate differentiates the exact transfer matrices, boundary
polarizations and heavy solve with outward complex-disk arithmetic.  The
massless transfer channel is treated by its removable analytic limit, not by
division through `q=0`.

## 3. Two scaled cones close the factored rectangle

On

\[
 0\le q\le0.03,\qquad0\le\theta\le0.4,
\]

the proof uses two overlapping normalizations:

- if `theta^2/q <= 5`, it certifies
  `S/q = A + (theta^2/q) B`;
- if `q/theta^2 <= 0.2`, it certifies
  `S/theta^2 = B + (q/theta^2) A`.

These cones cover every point except the origin.  The outward factor bounds
are

| factor | Rump radius | midpoint relative margin |
|---|---:|---:|
| `A` | `0.0045714854819888205` | `0.9329118196327938` |
| `B` | `0.6194407234815683` | `0.44438784541847803` |

Every ratio bin passes.  This part is an analytic factorization proof; no
sample grid is used to infer nonsingularity.

## 4. The remaining angles use a block-Schur atlas

The rectangle

\[
 0\le q\le0.03,\qquad0.4\le\theta\le\pi
\]

is covered by 448 outward-certified rectangles.  All 448 pass and there is
no complement:

| quantity | certified value |
|---|---:|
| certified area fraction | `1` (reported floating sum `0.9999999999999938`) |
| unresolved area fraction | `0` |
| physical `18+6` Schur charts | `400` |
| complete-pivot `18+6` Schur charts | `48` |
| maximum accepted pivot radius | `0.8885346075110166` |
| maximum accepted residual-Schur radius | `0.9687402492223313` |

The complete-pivot step is not a parameter choice.  A midpoint matrix chooses
only which rows and columns define a coordinate chart.  The chosen pivot and
its residual Schur complement are then independently certified on the whole
rectangle by outward arithmetic.  If either bound failed, the box would be
split or reported unresolved.  No physical coefficient, threshold or
acceptance ceiling was adjusted from data.

## 5. Regression and freeze checks

- Six native point matrices, including the origin and `theta=pi`, lie inside
  the independently constructed interval formula.
- Five Wilson-reflection probes have exactly zero binary64 residual.
- The proof itself rests on the interval inequalities; these point checks are
  regression guards only.
- Card changes: `0`.
- Threshold changes: `0`.
- Canonical edits: `0`.

## 6. What this closes and what it does not

This closes both earlier infrared items:

1. the two-variable punctured neighbourhood of the origin; and
2. the exact `q^6` order on the `theta=0` axis.

It does **not** yet give a global neutral zero-exclusion theorem.  The explicit
uncertified complements in `0.03<=q<=8` and `8<=q<=11` remain, while the
uniform `q>=11` tail is already closed.  It also says nothing about the
Pfaffian phase/eta invariant or the Minkowski pole residues and
normalizability.  Gate 761 re-entry therefore remains closed.

## 7. Reproducibility ledger

- Certificate:
  `GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_CERTIFICATE.py`, SHA-256
  `C12F0B7288DE53704D501E0EF68155ACC4E658C54C888BE656A061B737BC0CAF`.
- Result:
  `GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_RESULT.json`, SHA-256
  `552B6C7EBD1911E103C0852665A5E9C71384CAE93837F045B481F1E61EB9CB24`.

Rerun command:

```powershell
& '<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' 'audits\GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_CERTIFICATE.py'
```

Expected result:
`CERTIFIED-FULL-LOW-Q-NEUTRAL-PUNCTURED-ZERO-EXCLUSION` with exit code `0`.
