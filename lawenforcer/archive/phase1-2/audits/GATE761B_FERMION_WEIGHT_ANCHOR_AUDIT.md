# Gate 761B fermion-weight anchor audit

Date: 2026-09-01  
Status: **PASS for multiplicity bookkeeping only**  
Canonical files changed: none

## Question

Do the charged and neutral response engines assign the same one-loop weight
to the same number-conserving bare tower, without introducing an adjustable
normalization?

## Frozen comparison

All junction kinetic contacts, bridges and Majorana contacts were set to zero.
The existing charged and neutral engines were then evaluated on the common
25-point grid

```text
q     = (0.03, 0.20, 0.80, 2.50, 7.00)
theta = (0.20, 0.70, 1.30, 2.20, pi)
```

No potential was integrated, no minimum was searched and no observed datum
was used.

## Result

The direct engine outputs obeyed

\[
 R_N^{\rm bare}=2R_D^{\rm bare}
\]

with maximum absolute error

\[
 4.263256414560601\times10^{-14}<10^{-10}.
\]

Consequently the proposed potential weights obey

\[
 -R_N^{\rm bare}=-2R_D^{\rm bare}
\]

to the same accuracy.  Thus the apparent factor difference is exactly the
explicit spin/Nambu duplication already present inside the neutral Pfaffian,
not a fitted relative normalization.

## Scope

This closes only the fermion multiplicity bookkeeping needed by the full
Wilson-potential protocol.  It does not establish the neutral zero-free
domain, Pfaffian orientation, gauge superdeterminant, UV tail of the complete
sum or electroweak symmetry breaking.

## Reproducibility

- script: `audits/GATE761B_FERMION_WEIGHT_ANCHOR.py`
- script SHA-256:
  `F8D320C61F453EFA636B8022B8AFF43659E19ADA9C5F0B890E25C3646D57036A`
- protocol SHA-256 at execution:
  `868BB37B70107E0E81FCB4A43E8DF13AA96F62ED2B343A3A6A3FD7EB79FE001B`
