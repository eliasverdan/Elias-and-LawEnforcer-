# Gate 761A `Q=-1` charged-slice execution protocol v1

**Frozen:** 2026-09-01, before execution of the three-family charged-slice
engine  
**Role:** implementation validation only; no Wilson-potential integration or
minimum search  
**Canonical effect:** none; passing this protocol is not `ENGINE PASS` and
does not reopen Gate 761

## 1. Frozen inputs

| artifact | SHA-256 |
|---|---|
| `workplans/GATE761A_MAXIMAL_GAUSSIAN_BOUNDARY_RESPONSE_WORKPLAN.md` | `fb17b8e1988c48a087bfad82ad04d4505d06926933e6762962a947e7d90b62f4` |
| `audits/GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md` | `67276aa712c5eb9c49ae5c35d3d72ed07c066a763ab9d749f0c9975b02aaa1f3` |
| `audits/GATE761A_MAXIMAL_GAUSSIAN_CARD.schema.json` | `a556a37442d9d4cf4539d3b94caf17905f543397babebfa01678f717ee5982a4` |
| `audits/validate_gate761a_card.py` | `cbd3d4175e1d6462ff900dd421ebdaae2648d38e966db9a151e713482f7efcf4` |
| `audits/GATE761A_FULL_FERMION_SCHUR_DERIVATION.md` | `8cf0af1ed386a0627773c2f51d4d4ed6a223d3f61ed09505056886052973918a` |
| `audits/GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md` | `fa8cf7eab9c7fa7ce97e29f401f1757cf217c19b35a02b79d1c216d8120d7359` |
| `audits/make_gate761a_synthetic_card.py` | `0fa11cf139843a62123fed69d0e4c765533c4373faa830b50eb8278c2b974b4f` |
| `audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json` | `b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65` |
| `audits/GATE761A_FERMION_SCHUR_ALGEBRA_CHECK.py` | `f1e5707347ea42287a9450c0c6d3e5d67c29e77199c2105b0c21c287f1819526` |
| `audits/GATE761A_FIRST_ORDER_CAP_ANCHOR.py` | `f38a86b23cf11515853927fcd79575ea48f700fdbea4205d2e519c669a002aba` |
| `audits/GATE761A_VALIDATOR_ADVERSARIAL_CHECK.py` | `a27c00014bac3e9b24a9f758be823ec8ec25c9c38f2f40fbafe0544e400b010a` |

The synthetic card was generated without observed Higgs, flavour, neutrino
or precision data.  It has ordered diagonal bulk masses but deliberately
noncommuting boundary kinetic and bridge matrices.  Its structural validator
result is `valid=true`; every engine test remains `not_run` and its outcome is
`not_evaluable`.

## 2. Frozen sector and bases

The engine must use the closed-quadratic-form convention of the domain-map
audit, including `epsilon_J=-1`, `epsilon_F=+1` and `y+B x=0`.

The ordered junction sources are

\[
 x_h=(\ell_L^1,\ell_L^2,\ell_L^3,
       e_R^1,e_R^2,e_R^3),
 \qquad
 x_l=(L_R^1,L_R^2,L_R^3,
       E_L^1,E_L^2,E_L^3).
\]

The high-row/long-column bridge is

\[
 \Lambda_{-1}=\operatorname{diag}(\lambda_\ell,\lambda_e^{\rm card}).
\]

The Wilson rotation is placed in the physical long far-end polarization
before the two unequal far kinetic matrices.  It may not be commuted through
them.  Momentum is reported as `q=p_E L`; the card's two lengths are retained
exactly.

## 3. Registered output

Only the momentum-resolved magnitude

\[
 \log R_{-1}(q,\theta)=
 \log|\det\mathbb F_{-1}(q,\theta)|-
 \log|\det\mathbb F_{-1}(q,0)|
\]

is registered.  The unreduced matching matrix is primary.  Away from chart
poles it must be cross-checked against

\[
 \det D_h\det D_l\det K_{-1}.
\]

No overall response weight, multiplicity knob, potential quadrature,
minimizer or observed target is allowed in this slice.

## 4. Fixed tests and thresholds

All calculations use IEEE float64 complex linear algebra.  A later
high-precision replication may tighten but not loosen these thresholds.

1. **Structural card:** the frozen card must pass the checked-in validator at
   `--level structural` without warnings.
2. **Bare anchor/decoupling:** after setting all contacts and bridges to zero,
   the charged long-edge ratio must equal the sum of the three Gate-761
   opposite-projector one-block ratios.  Test
   `q=(0.03,0.20,0.80,2.50,7.00)` and
   `theta=(0.20,0.70,1.30,2.20,pi)`; maximum absolute log-ratio error
   `<=1e-10`.
3. **Cap identity:** on the synthetic card, compare unreduced and cap-times-
   Schur log magnitudes at the same `q,theta` grid after excluding only points
   with `cond(D)>1e12`; maximum difference `<=1e-10`.  At least twenty points
   must remain.
4. **Family covariance:** fixed complex QR matrices generated with seed
   `761101` act independently on `Psi_L`, `Psi_R` and `L_m`; the complete
   ratio change at `(q,theta)=(0.73,1.17)` must be `<=1e-10`.  A negative
   control that leaves `lambda_e` untransformed must change the ratio by at
   least `1e-8`.
5. **Wilson symmetries:** on
   `q=(0.03,0.30,1.00,4.00)` and
   `theta=(0.37,1.17,2.41)`, evenness and `2 pi` periodicity errors must each
   be `<=1e-10`.
6. **Ultraviolet diagnostic:** at `theta=1.17`, record `q=(8,10,12)`.  Require
   `|log R(12)|<=1e-7` and
   `|log R(12)|<=0.1 |log R(10)|`.  Failure is treated as a likely cap,
   multiplet or subtraction error, not repaired by a counterterm fit.
7. **Compact-domain zero diagnostic:** on the Cartesian grid of 65 uniform
   angles in `[0,pi]` and momenta
   `q=0.03` plus 64 uniform points in `[0.05,8]`, record the minimum relative
   singular margin `sigma_min(F)/sigma_max(F)`.  It must exceed `1e-10`.
   This is a grid diagnostic, not the interval enclosure required for full
   Card-A test `T7`.

Any failed item is reported as a failed slice.  The card, grid and thresholds
must not be changed in response to the failure; a revised protocol requires a
new version and an explicit reason unrelated to obtaining a desired Wilson
vacuum.

## 5. Evidence record

The engine output must contain the protocol file hash, card hash, engine file
hash, basis seed, every grid, all maximum errors and margins, and the literal
flags

```text
potential_integrated=false
minimum_searched=false
observed_data_used=false
full_Card_A_engine=false
Gate_761_reentry_licensed=false
```

Passing this protocol means only that the first genuinely chiral,
multichannel, noncommuting charged block is executable in one explicit domain
convention.  The other charged blocks, neutral Nambu/eta sector, gauge/ghost
response, full domain enclosure, RG flow and Wilson-potential test remain.
