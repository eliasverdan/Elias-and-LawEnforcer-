# The two-sector Higgs gate: the n-fork explained by the mixture, the labels corrected, and the one missing interface quartic (v94)

> **RESOLVED 2026-08-04 (gate 429, 15/15):** the missing object of this
> gate's exit (c) is DERIVED -- kappa_x(Lambda) = Delta-lambda_tr =
> 0.0286 (sterility zero + the Morse rank-one theorem; gauge channel
> rank-one and depleting; Delta channel negative) -- and exact closure
> is REFUTED at the derived interface (kappa_x* = 0.0977 unreachable;
> the alignment benchmark below is numerology).  The m_H status is now
> a conditional in-band closure at miss +0.026 with the n-fork the
> sole blocker.  See KAPPA_X_INTERFACE_GATE_v94.md.

> **n-FORK RESOLVED 2026-08-04 (gate 444, 23/23):** the SS2 mixing mass
> of this gate is NOT derivable from any committed channel (U(1)^2
> selection theorem: Morse/gauge/fermionic all sector-phase-invariant,
> exact zeros; the one Delta-mediated invariant is dimension-5 by
> sterility, 7 orders short), and pure-sector alternatives are
> top-mass-excluded, so **m12^2 = 0.9952 w^2 is a NEW IRREDUCIBLE
> INTERFACE BOUNDARY DATUM** (anchor-fixed; mu_3 = 0.995 w).  The
> n-fork ceases to be an open scheme choice; m_H = C(m12^2-datum) at
> miss +0.026.  See MIXING_MASS_INTERFACE_GATE_v94.md.

**Gate 428 - 2026-08-03**
**Certificate:** `scripts/428_two_sector_higgs_synthesis.py` (15/15;
numpy + text anchors).
**Addresses:** item 2 of QUADRATIC_SECTOR_WORKPLAN.md -- the deepest
consumer: the sc.419 X1 n-fork attacked through the two-sector Higgs
synthesis, using the sc.131-137/sc.248 committed identity record, the
sc.419/420 chain, and the sc.423 derived pattern.

## Executive verdict

**Outcome (c), with the mixture UPGRADED to a committed-consistent
structure and the target made exact: kappa_x is NOT computable from
committed structure, and the ONE precisely identified missing object
is the metric-spectral INTERFACE QUARTIC kappa_x(Lambda) -- the sc.421
two-functional residual (x5.0/x16.7) localized to a single coupling
with the exact closure target kappa_x* = 0.0977.**  The n-fork is
EXPLAINED by the mixture (y^SM = n y^lock) pending that one number.

## 1. The audit corrects the hypothesis's labels (A)

The workplan hypothesis assigned "Yukawa-inert + Morse quartic" to the
metric-Higgs.  The committed record forces the OPPOSITE assignment:

- **the Morse trace normalizes the PROPAGATING nu-doublet's |H|^4**
  ("here H is the nu-quartic of the propagating field", sc.248 chain;
  C_tr = 31/36 field-agnostic; SC260 conditional status carried);
- **the metric-Higgs Yukawa is FUNDAMENTAL** (rem:higgs-two-fields:
  the "(tree-protected) Dirac-mass source", the SO(10)-singlet
  16.16.10, N-ality 1+1+2 = 4 = 0);
- **the nu-Higgs is Yukawa-INERT at tree** (16.16.16 has N-ality 3:
  no singlet -- the propagating scalar cannot couple two fermionic
  16s).

Corrected mixture: h_phys = n h_active + sqrt(1-n^2) h_nu with
active = the Yukawa-carrying metric/lock sector (lambda_S = 0.2937)
and inert = the propagating nu/Morse sector (lambda_M = 0.0176); the
committed SM anchors see the Yukawas at overlap n -- the n-fork
reading survives the correction.  Weight-4 universality is
mixture-COMPATIBLE (the Morse functional renormalizes every weight-4
monomial with the same C_tr; it constrains, does not forbid).

## 2. The mixing exists exactly and only through Delta (B)

sc.131's obstruction stands: 10 (x) 16 = 16bar + 144bar has no
singlet (direct mixing ality 2).  But the committed Delta in (4,1,2)
SITS IN the 16bar, and the ality-0 invariant **10.16.16** with legs
(H_metric, h_nu, Delta^dag) generates the mixing mass through the
breaking vev -- the equivariance no-go is bypassed by precisely the
committed breaking data, nothing else.  Consistency with item 0:
diagonalizing to one light state at mixing angle n = 0.741 requires
m12^2 = n sqrt(1-n^2) M_heavy^2 = 0.498 M_heavy^2; with sc.423's
derived massed-doublet M_heavy^2 = 2 s_w this is **m12^2 = 1.00
w^2-class** -- O(1)-natural, no new hierarchy, and of the same
interface class as kappa_x.

## 3. The identity and the sharp target (C/D)

Derived on the general two-doublet quartic (odd terms included):

```
lambda_phys = n^4 lambda_S + (1-n^2)^2 lambda_M + 2 n^2(1-n^2) kappa_x
              + [odd terms: N-ality +-1 => one Delta-spurion
                 => suppressed by w/Lambda = 7.5e-6]
```

With the exact-closure boundary lambda* = 0.1404 (the sc.420 bisection
recomputed) and n^2 = 0.5486:

```
kappa_x* = (0.1404 - 0.0884 - 0.0036)/0.4953 = 0.0977
```

inside the allowed window [-0.072 (copositivity), ~4pi].  Benchmarks
through the committed chain:

| reading | lambda_phys(Lambda) | lambda_PS(M_KK) | miss vs -0.030 |
|---|---:|---:|---:|
| kappa_x = 0 | 0.0920 | -0.0675 | +0.0375 |
| kappa_x = lambda_M | 0.1007 | -0.0605 | +0.0305 |
| kappa_x = sqrt(lS lM) (alignment) | 0.1276 | -0.0396 | **+0.0096** |

The alignment benchmark nearly closes (inside even a two-loop-class
+-0.02 band); none is derived.

## 4. Computability: all three committed routes closed (E)

- **(i) the triple's chi-portal is NOT kappa_x:** the Hom-line
  composite carries Y = -1 (the nu-nu bilinear channel), not the
  nu-doublet's (1,2)_{-1/2} -- the derived 5.5e-6 collapse does not
  compute the cross quartic;
- **(ii) the second bidoublet slot is NOT the nu-Higgs:** both slots
  of the tied Phi share the ONE lock quartic (sc.419 L1) -- no
  independent lambda_M sector exists inside the bidoublet, which is
  exactly the two-functional structure sc.421 recorded;
- **(iii) the Morse chain is single-field:** the committed sc.248
  derivation (K-type selection) normalizes one fluctuating field's
  own transform; no committed computation supplies the CROSS-monomial
  boundary.

## 5. Consequences recorded

1. The m_H closure question now has the shape: ONE interface coupling
   kappa_x(Lambda) with an exact target 0.0977, an allowed window,
   three benchmark readings, and a consistency-complete surrounding
   structure (mixing mass Delta-mediated and w^2-natural).
2. The n-fork is no longer bare: it is the mixture angle of a
   committed-consistent two-sector structure (the g.388 fossil ->
   sc.419 X1 invariant -> the mixture overlap, one chain).
3. The sc.421 "genuine two-functional residual" (x5.0/x16.7) is
   localized: it is kappa_x plus the same-class mixing mass -- the
   metric-spectral interface data, the precise frontier between the
   Morse/metric functional and the spectral-action functional.
