# Gate 6 final adjudication (SC264)

## Outcome

Gate 6 has to be split into two logically different statements:

- **G6-C (consistent low-energy EFT): conditionally closed.**  The reduced
  relative-vacuum Lorentzian EFT is local, anomaly-free, and perturbatively
  unitary for (E\ll M_3), provided all unmatched Wilson coefficients are
  declared to be ordinary real renormalized inputs.
- **G6-P (predictive metric-bundle matching): open.**  The retained geometric
  and spectral data do not determine the physical threshold coefficients.
  The trace, healthy-vector, and Pati--Salam recovery routes have now all been
  exhausted without producing the missing matching map.

This split is the tightest physical statement available.  Calling Gate 6
simply "closed" would conflate EFT existence with a derivation of its
coefficients.  Calling the entire program inconsistent would also be wrong:
Gates 1--5 do define a consistent low-energy theory in their stated domain.

## Piecewise theory

| Energy region | Physical theory presently established | Status |
|---|---|---|
| (E\ll M_3=5.61\times10^9\,\mathrm{GeV}) | Reduced relative-vacuum Lorentzian EFT with the Gate 1--5 BRST complex | Established, with renormalized coefficient inputs |
| (E\sim M_3) | First KK/Wilson threshold; matching needs the actual heavy Hessian and light 1PI vertices | Not derived |
| (M_3\lesssim E<\Lambda) | Enlarged PS/KK theory with new active fields | No complete field complex or unitary matching action supplied |
| (E\sim\Lambda=7.46\times10^{14}\,\mathrm{GeV}) | Spectral cutoff/relative-vacuum boundary | EFT endpoint, not a demonstrated UV completion |
| (M_X=\sqrt{189}\Lambda\simeq1.03\times10^{16}\,\mathrm{GeV}) | Formal trace spectral scale | Above the cutoff; not a particle threshold of the selected EFT |

The operative expansion parameter of the proven fixed-field EFT is therefore
(E/M_3), not merely (E/\Lambda).

## What is actually derived

The following statements survive Gate 6:

- the tree-level Pati--Salam embedding identities;
- the selected discrete Wilson representation and anomaly facts;
- the spectral locations and relative tower multiplicities as spectral data;
- the existence of a local relative-vacuum EFT below the first omitted gap;
- the absence of the wrong-sign trace scalar from the physical BRST
  cohomology;
- ordinary causal perturbative unitarity of the reduced theory.

These are structural results.  They do not determine finite marginal and
relevant Wilson coefficients.

## What must become input

Until a microscopic matching action is supplied, the (M_3) interface must
carry at least:

\[
 \{g_3,g_2,g_1,\lambda,m_H^2,Y_u,Y_d,Y_e,
   C_i^{(6)},\ldots\}_{\mu=M_3},
\]

together with the vacuum and gravitational counterterms appropriate to the
chosen truncation.  In Pati--Salam variables the gauge interface needs two
independent differences

\[
 \Delta_L=\alpha_{2L}^{-1}-\alpha_4^{-1},\qquad
 \Delta_R=\alpha_{2R}^{-1}-\alpha_4^{-1}.
\]

Their values may be fitted or measured.  If so, all claims that those values,
the Higgs pole mass, or the absolute cutoff are forward determinant
predictions must be removed.

## Why the predictive recovery is exhausted

### Trace sector

The healthy fixed-norm MacDowell--Mansouri constraint removes the radial trace
fluctuation.  It therefore supplies no trace determinant and no Higgs-quartic
threshold.  Reintroducing the independent wrong-sign scalar would violate the
Gate 5 physical theory.

### Healthy compact-vector sector

The full positive-norm broken-(SU(4)) relative KK block gives

\[
 |\Delta\lambda_{V,\mathrm{rel}}|=5.25\times10^{-4},
\]

far below the corrected provisional target (0.0156)--(0.0169), and its
nonzero zeta value leaves a finite quartic matching condition.

### Pati--Salam gauge sector

The old numerical cancellation fails four tests:

1. it uses one split where the Wilson background requires
   ((\Delta_L,\Delta_R));
2. its instanton term is evaluated at the retired coupling;
3. its determinant is a Casimir vacuum-energy proxy, not an extracted
   background-(F^2) coefficient;
4. its KK tower requires a finite gauge-kinetic renormalization condition.

At the active coupling, even the same unproven instanton ansatz changes the
old central combination from approximately zero to (-0.0796).

## Exact closure condition for G6-P

Predictive Gate 6 closes only after the framework supplies all of the
following for the selected Wilson vacuum:

1. a positive-metric or constrained microscopic action from below (M_3) to
   the claimed UV endpoint;
2. its complete gauge-fixed heavy/light Hessian, including Goldstones, ghosts,
   Jacobians, domains, and boundary conditions;
3. a declared nonredundant operator basis and renormalization scheme on both
   sides of every threshold;
4. matched light 1PI vertices sufficient to fix every coefficient claimed as
   predicted;
5. gauge-parameter, regulator, and matching-scale independence of named
   observables;
6. controlled errors in loop order, operator dimension, and (E/M_3).

No manipulation of the existing spectral numbers can substitute for these
operator-level data.

## Program status after Gate 6

The physically correct program is now:

\[
 \boxed{\text{consistent relative-vacuum EFT below }M_3}
 \quad+\quad
 \boxed{\text{unmatched UV boundary data at }M_3}.
\]

This is a viable EFT, but it is not yet a derivation of Standard Model
parameters from the metric bundle.  The next scientific step is not another
regularization of the present determinants; it is construction of the actual
above-(M_3) microscopic action and its matching functional.

## Reproduction

```powershell
python scripts/264_gate6_final_adjudication.py
```
