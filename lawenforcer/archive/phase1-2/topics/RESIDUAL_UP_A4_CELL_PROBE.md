# Residual-Up A4 Cell Probe

## Verdict

The next closure target after the `Y14 -> F_CKM` bridge and the leading
Schur/A4 CKM-PMNS theorem is the residual up-sector Cabibbo rotation.

Current v94 status:

```tex
\theta_u = \theta_C - \theta_d
```

is still target-fed from measured `V_us`.  The natural next attempt is:

```tex
\boxed{\theta_u \stackrel{?}{=} {e^{-1/12}\over 12}\,\theta_d}
```

This is a viable zero-parameter target, not yet a theorem.

## Fixed Inputs

The leading Schur/A4 theorem gives:

```tex
r_{ds}=20e^{1/12}=21.738080990425,
```

```tex
\theta_d=\arctan(r_{ds}^{-1/2})
       =0.211280308442,
```

```tex
\sin^2\theta_{13}^{\rm PMNS}
={1\over 2}\sin^2\theta_d
=0.021989542574.
```

The sub-leading CKM23 ledger is:

```tex
|V_{cb}|=\theta_d^2 e^{-1/12}=0.041070201878.
```

The current v94 residual up angle is:

```tex
\theta_u^{\rm ledger}
=\arcsin(0.2257)-\theta_d
=0.016381208609.
```

## Probe

Take one inverse primitive `A4` cell acting linearly on the leading down
Schur angle:

```tex
\theta_u^{A_4}
={e^{-1/12}\over 12}\theta_d
=0.016198938975.
```

Then:

```tex
|V_{us}|_{\rm pred}
=\sin(\theta_d+\theta_u^{A_4})
=0.225522429748.
```

Compared with the v94 ledger value `0.2257`, the miss is:

```text
-1.7757e-4
```

This is close enough to be worth pursuing as a closure target.

## CKM13 Bonus

The existing v94 sub-leading ledger uses:

```tex
|V_{ub}|=\theta_d\theta_u e^{1/12}.
```

Substituting the inverse-cell probe gives an exact cancellation:

```tex
|V_{ub}|_{\rm pred}
=\theta_d\left({e^{-1/12}\over 12}\theta_d\right)e^{1/12}
={\theta_d^2\over 12}
=0.003719947395.
```

Against the v94 target `0.00382`, the miss is about `1.00e-4`.  The weak-CP
Jarlskog value remains in range:

```tex
J_{\rm CKM}=3.162056141213\times 10^{-5}.
```

This is the strongest structural reason to try the probe: CKM13 becomes a
primitive-cell shadow of the leading down Schur square rather than a separate
target-fed quantity.

## Competing Variants

I compared the natural one-cell variants:

| rule | `V_us` | `V_ub` | comment |
|---|---:|---:|---|
| `theta_u = theta_d e^{-1/12}/12` | `0.225522` | `0.003720` | best primitive-cell `V_us`; clean `V_ub=theta_d^2/12` |
| `theta_u = theta_d/12` | `0.226894` | `0.004043` | too high |
| `theta_u = theta_d e^{+1/12}/12` | `0.228384` | `0.004395` | much too high |
| `theta_u = theta_d(1-e^{-1/12})` | `0.226199` | `0.003879` | fits `V_ub` slightly better but overshoots `V_us` |
| `theta_u = theta_d(e^{1/12}-1)` | `0.227628` | `0.004216` | too high |

The deficit form `theta_d(1-e^{-1/12})` is the main caution.  It is not crazy:
if the determinant appears as a multiplicative depletion rather than a
logarithmic orbit coefficient, it could compete.  But the primitive-cell rule
is more directly aligned with the existing `1/12` heat-kernel coefficient
ledger.

## What Would Prove It

The needed theorem is:

```tex
\Delta\theta_u^{12}
= +\,{1\over |A_4|}\,e^{-1/12}\theta_d
```

from an up-sector inverse Schur/resolvent determinant block.

It must show:

1. the block acts in the up-sector `12` support;
2. the stabilizer is primitive, so the coefficient is `1/12`;
3. the determinant placement is inverse/resolvent, giving `e^{-1/12}`;
4. the CKM sign is positive, adding to the down-sector angle;
5. there is no `1/3` row/second-moment projection in this sector;
6. the same placement is compatible with the direct mixed CKM13 block, so
   `|V_ub|=theta_d^2/12`.

## Classification

This does not yet supersede scripts `123`, `140`, or `143`, which correctly
warn that the Cabibbo magnitude is not fully forward.  It narrows the next
proof obligation:

```text
old residual: measured V_us fixes theta_u
new target: prove theta_u = theta_d e^{-1/12}/12 from an up inverse A4 cell
```

If the determinant block exists, `V_us`, `V_ub`, and `J_CKM` become forward
outputs of the same Schur/A4 ledger.

## Reproducibility

The probe script is:

```text
work/168_residual_up_a4_cell_probe.py
```

It passes:

```text
RESULT: PASS - residual-up A4 cell probe classified
```
