# Gate 761A neutral Real-map magnitude protocol v1

**Date:** 2026-09-01  
**Status:** preregistered before the first numerical run  
**Scope:** the complete electrically neutral fermion boundary-response
magnitude on the frozen synthetic Card A; no potential integration,
minimization, parameter scan or observed input

## 1. Frozen inputs

The implementation must abort if any of the following hashes changes:

| input | SHA-256 |
|---|---|
| `audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json` | `b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65` |
| `audits/GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md` | `fa8cf7eab9c7fa7ce97e29f401f1757cf217c19b35a02b79d1c216d8120d7359` |
| `audits/GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py` | `f16286efeec12cda26ed5024d71b89aba8327c3d733c92c6a58768d0d9f1a8ad` |
| `audits/GATE761A_FULL_FERMION_SCHUR_DERIVATION.md` | `8cf0af1ed386a0627773c2f51d4d4ed6a223d3f61ed09505056886052973918a` |
| `audits/GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md` | `67276aa712c5eb9c49ae5c35d3d72ed07c066a763ab9d749f0c9975b02aaa1f3` |
| `audits/validate_gate761a_card.py` | `cbd3d4175e1d6462ff900dd421ebdaae2648d38e966db9a151e713482f7efcf4` |

The card is synthetic and was not selected using a Higgs, neutrino, flavour
or precision observable.  No entry may be changed after a failed test.

## 2. What is newly fixed

This protocol fixes one explicit **provisional Real convention** needed to
turn the already frozen mixed-chirality edge response into a neutral Nambu
operator.  It is a discrete operator convention, not a fitted coefficient
and not a metric-bundle derivation.

Before charge conjugation, order the twelve family/component source
amplitudes as

\[
 \psi_{\rm mix}=(\nu_{hL},N_{hR};L^0_{lR},N_{lL}),
\]

with three families in each slot.  Use the exact high and long `(N,D)` edge
data and the far-end Wilson placement of the frozen `Q=-1` domain map, but
with no junction contact or bridge yet inserted.  In the Euclidean
`p=(0,0,0,p)` singular-value frame, duplicate the response on the two spin
components; no additional spin multiplicity may later be applied.

Let `P_R` select the `N_hR` and `L_lR` slots, `Q_R=1-P_R`, and

\[
 \epsilon=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 E=\epsilon\otimes P_R,\qquad
 S=\begin{pmatrix}Q&E\\-E&Q\end{pmatrix},
 \quad Q={\bf1}_2\otimes Q_R.
\]

The Nambu order is `(particle spin-family, hole spin-family)`.  Freeze
`S=S^T=S^{-1}` as the particle--hole map from the mixed source order to

\[
 n=(\nu_{hL},N^c_h;L^{0c}_{lR},N_{lL}).
\]

The fixed minus sign in the lower-left block is part of this versioned
Euclidean charge-conjugation convention.  Alternative internal symplectic or
eta phases are not silently identified with it.

## 3. Local all-left ledger

Restore boundary kinetic coordinates with `R=L Z`.  In the all-left order
above, the Hermitian local kinetic matrix contains exactly

- the high `ell` contact on `nu_hL`;
- the transpose of the long `ell` contact on `L_lR^c`; and
- the complete neutral `6 x 6` contact on `(N_h^c,N_l)`, including its
  high--long block.

The complex symmetric local mass matrix contains exactly

- `lambda_ell*` between `nu_hL` and `L_lR^c`, with the transposed block in
  the reverse position; and
- the complete Card-A neutral `6 x 6` mass on `(N_h^c,N_l)`, including
  `M_hh`, `M_hl` and `M_ll`.

Thus `lambda_ell` and every neutral mass entry occur once.  In particular,
`M_hl` is not also inserted as an ordinary Dirac bridge.

With `K_J` and `M_12` denoting these matrices,

\[
 A_J=\begin{pmatrix}
 \epsilon\otimes M_{12}&-({\bf1}_2\otimes K_J)^T\\
 {\bf1}_2\otimes K_J&\epsilon^*\otimes M_{12}^\dagger
 \end{pmatrix}.
\]

The zero-width/contact prescription is the same one used in the charged
domain map.  This slice does not certify the still-unchecked general
normal-derivative reduction in Card A.

## 4. Reduced and chart-free Pfaffian magnitudes

Let

\[
 K_{\rm mix}=-D^{-1}N,\qquad
 A_0=\begin{pmatrix}0&-K_{\rm spin}^T\\K_{\rm spin}&0\end{pmatrix},
 \qquad K_{\rm spin}={\bf1}_2\otimes K_{\rm mix}.
\]

The reduced all-left kernel is

\[
 A_{\rm red}=S^T A_0 S+A_J.
\]

For the primary chart-free expression set

\[
 D_s={\bf1}_2\otimes D,\quad N_s={\bf1}_2\otimes N,
 \quad R_0=\operatorname{diag}({\bf1},D_s^T),\quad R=S R_0 S,
\]

\[
 \bar A_0=\begin{pmatrix}0&N_s^T\\-N_s&0\end{pmatrix},\qquad
 \boxed{\bar A=S^T\bar A_0S+R^T A_JR.}
\]

This is polynomial in `(N,D)` and remains defined at a `D`-chart pole.
Away from such a pole,

\[
 \bar A=R^T A_{\rm red}R,
 \qquad
 \operatorname{Pf}\bar A=\det(D_s)\operatorname{Pf}A_{\rm red}.
\]

The registered primary response is the positive magnitude

\[
 \log\rho_N(p,\theta)=\log|\operatorname{Pf}\bar A|
 ={1\over2}\log|\det\bar A|.
\]

This construction does not assign the physical eta/Pfaffian phase.

## 5. Frozen grids and thresholds

Use the charged-slice grids without alteration:

- anchors and cap checks:
  `q=(0.03,0.20,0.80,2.50,7.00)` and
  `theta=(0.20,0.70,1.30,2.20,pi)`;
- covariance/completeness point: `(q,theta)=(0.73,1.17)`;
- symmetry grid:
  `q=(0.03,0.30,1.00,4.00)`,
  `theta=(0.37,1.17,2.41)`;
- UV diagnostic: `q=(8,10,12)`, `theta=1.17`;
- compact-domain diagnostic:
  `q=(0.03) union linspace(0.05,8,64)` and
  `theta=linspace(0,pi,65)`.

The first unretuned run must apply all of the following:

1. **Frozen inputs and structural card.** All hashes match; the structural
   validator exits zero with no warnings.
2. **Real-map algebra.** `S^T=S`, `S^2=1` and unitarity errors are at most
   `1e-13`.  `A_J`, `A_red` and `Abar` have relative antisymmetry error at
   most `1e-12`.
3. **Bare anchor.** With every boundary contact, junction bridge and mass zero,
   `0.5 log[rho(theta)/rho(0)]` agrees with the frozen opposite-projector
   analytic long-spinor ratio to absolute error at most `1e-10`, and its
   maximum at nonzero registered theta is nonpositive up to `1e-10`.
4. **Chart-free cap identity.** At every registered nonsingular chart point,
   compare the direct `Abar` magnitude with
   `2 log|det D| + 0.5 log|det A_red|`.  Exclude only points with
   `cond(D)>1e12`, retain at least twenty points, and require maximum absolute
   error at most `1e-10`.
5. **Pfaffian/Nambu algebra.** Require the maximum relative antisymmetry error
   above, the high/long Pfaffian-Schur magnitude identity to `1e-10` at the
   covariance point, and a direct pivoted-Pfaffian check
   `Pf(A)^2=det(A)` to relative error `1e-9` at that point.
6. **Family covariance.** With QR seed `761101`, transform the original mixed
   bulk frames by independent `(U_PsiL,U_PsiR,U_Lm)` and the all-left frames
   by `(U_PsiL,U_PsiR*,U_Lm*,U_Lm)`.  Transform `Z_6` by conjugation,
   `M_6` by congruence and `lambda_ell` in its serialized mixed convention.
   The log-ratio change must be at most `1e-10`.  Leaving `M_6` untransformed
   is the frozen negative control and must change the ratio by at least
   `1e-8`.
7. **Wilson magnitude symmetries.** Evenness and `2 pi` periodicity errors are
   at most `1e-10`.  This is not an anomaly-safe phase claim.
8. **UV magnitude diagnostic.** Require `|log R(12)|<=2e-7` and
   `|log R(12)|<=0.1|log R(10)|`.  This is a finite-grid diagnostic, not a
   uniform bound.
9. **Completeness insertion controls.** Separately erasing `lambda_ell`, the
   cross block `Z_hl`, `M_hh`, `M_hl`, `M_ll`, and the imaginary part of
   `M_6` must change the registered log ratio by at least `1e-12`.  This only
   proves that the code uses every block.
10. **Compact zero diagnostic.** On the frozen `65 x 65` grid require
    `sigma_min(Abar)/sigma_max(Abar)>1e-10`.  This is not an interval proof,
    a Minkowski residue test or full Card-A test 7.
11. **Eta stop.** Check that the declared neutral branch integer, cut,
    reference angle, lift ID and orientation ID are present.  Nevertheless
    set `eta_phase_evaluated=false`, `anomaly_safe_periodicity=false` and
    `full_T8_pass=false`, because the IDs have no referenced Real/eta
    construction.

## 6. Allowed result labels

- If tests 1--10 pass, report
  `PASS / NEUTRAL-REAL-MAP-MAGNITUDE-SLICE-ONLY`.
- If a magnitude test fails, report its preregistered failure without
  changing the card or thresholds.
- In every case report
  `ETA-PHASE-NOT-EVALUABLE`, `full_Card_A_engine=false`,
  `Gate_761_reentry_licensed=false`, `potential_integrated=false`, and
  `minimum_searched=false`.

Passing this protocol would establish that the difficult neutral coefficient
ledger can be assembled into one chart-free, basis-covariant Pfaffian
**magnitude**.  It would not derive the Majorana coefficients, the Real map,
the eta phase, electroweak breaking or the low scale.
