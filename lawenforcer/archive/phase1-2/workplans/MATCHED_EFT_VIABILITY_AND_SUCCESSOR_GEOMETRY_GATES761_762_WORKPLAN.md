# Gates 761--762 workplan: matched-EFT viability before successor geometry

**Date:** 2026-08-31  
**Mode:** prospective conditional sequence; no best fit; no result-dependent model changes  
**Frozen dependencies:**

- Gate 758, `EXIT R / 758-TWO-DOMAIN-NOSCALE`, SHA-256
  `dd387713e3316bd37daa8f2ada9da236ca6c5b04b1764f1f259906f15f8d2328`;
- Gate 759, `EXIT R / 759-MAJORANA-DOMAIN-NOT-FORCED`, SHA-256
  `225f56deba513460c42139cc4e39da063103213b6c465631d44e8449c6ad1855`;
- Gate 760, `EXIT O / 760-NO-FORCED-CLOCK-OR-SCALE-MAP`, SHA-256
  `e7cde16791628a39e52285cd70f5ae31e3661e353287302588b2a11085af5a91`.

## 1. Decision order

This sequence deliberately separates two questions.

1. **Gate 761:** after accepting the already identified missing coefficients
   as matched EFT inputs, is there a mathematically open and technically
   natural phenomenological region, or only an isolated/tuned point?
2. **Gate 762:** only if Gate 761 returns `EXIT V`, ask whether a successor
   geometry can force the Majorana/Real datum and the stabilized scale while
   preserving the Higgs firewall and particle triality.

Gate 761 is a feasibility calculation, not a prediction.  Gate 762 may not be
opened after `T`, `O`, or `X`.  No field, representation, symmetry, harmonic,
threshold, candidate geometry or pass threshold may be changed after seeing a
Gate-761 result.

## 2. Permanently frozen field theory

The field content, gauge groups, endpoints and projectors remain exactly those
of Gates 758--760.

- The high edge carries three Pati--Salam families.
- The long edge carries precisely three `Q=(3,4)_(1/6)` and three
  `L=(1,4)_(-1/2)` five-dimensional Dirac mediators.
- The long projectors are opposite and the high projectors retain the three
  chiral families.
- The sole scalar zero mode is the four-real-component Wilson Higgs.
- No spectator, mirror, brane fermion, elementary scalar, new strong group or
  cross-edge field is admitted.
- The compensated particle-triality action and the Gate-759 anomaly ledger are
  unchanged.

The exercise accepts as matched inputs, without claiming to derive them:

1. `L` and every positive kinetic normalization;
2. the six junction flavour matrices, nonsingular long response matrices and
   Hermitian bulk masses;
3. a complex symmetric three-family Majorana matrix;
4. the six bulk gauge couplings, allowed junction kinetics and threshold
   constants; and
5. the finite Wilson functional generated after those data are matched.

This is the complete price of entering the EFT track.  It is not permitted to
call the resulting values metric-bundle predictions.

## 3. Gate 761 matched-EFT coordinate card

### 3.0 Full-evaluator licence

The Wilson chart and matrix factorizations below are **necessary reduced
subtests, not a sufficient Gate-761 pass**.  Before `EXIT V` can be issued,
the calculation must also freeze and evaluate a finite two-derivative
coefficient manifest containing at least

- `ell_w/L` and the short-edge response;
- all six bulk gauge coefficients, the three junction gauge kinetic
  coefficients and abelian kinetic mixing;
- the complete Hermitian high- and long-edge fermion bulk-mass matrices;
- every independent positive bulk/boundary fermion kinetic matrix;
- all six canonically normalized junction mixing matrices;
- the complete local `N^c` Majorana boundary matrix and self-adjoint graph
  domain;
- every leading endpoint `F_(mu5)^2`/Wilson-Higgs kinetic coefficient;
- regulator-mass signs and the chosen integer eta/Chern--Simons branch; and
- a declared cutoff, subtraction/matching scheme, matching scale and theory
  error for the first omitted operator order.

Field-redefinition redundancies must be removed by whitening positive kinetic
matrices and using invariant singular values, Takagi data and relative unitary
orientations.  An allowed leading coefficient may be put to zero only when
its zero is protected by a symmetry of the complete declared action.

The evaluator must use the coupled spectral determinant of Gate 760, including
the short-edge Dirichlet-to-Neumann response and nonzero flavour bridge, run
the independent retained coefficients to the extraction scale, and obtain
pole masses and canonically normalized couplings.  A free polynomial Wilson
potential, an uncoupled long-edge determinant or an algebraic seesaw witness
alone cannot establish `EXIT V`.

Calibration data must be listed separately from held-out tests.  At minimum,
gauge couplings, one electroweak scale datum, the charged Yukawa/CKM data and
the neutrino matrix entries used to construct `M_R` are calibrations.  They
cannot be counted again as predictions.  The held-out ledger must include the
Higgs curvature/coupling pattern, electroweak and vertex corrections, first
vector and fermion gaps, flavour-changing/nonunitarity bounds, lepton-number
observables, EFT cutoff separation, firewall conditions and every genuinely
unused mass or mixing relation.

If the finite manifest or this coupled evaluator is absent, Gate 761 returns
`EXIT X / 761-NOT-EVALUABLE`; a positive reduced-chart calculation is then
reported only as a diagnostic and Gate 762 is not licensed.

### 3.1 Wilson-Higgs chart

Use the minimal local chart around an electroweak-breaking Wilson minimum,

\[
 V(\theta)=L^{-4}\{-A\sin ^2\theta+B\sin ^4\theta
 +C_6\sin ^6\theta+C_8\sin ^8\theta\},
 \qquad fL=r_f>0.
\]

`A,B,C6,C8` are not new local scalar counterterms.  They are coordinates on
the finite nonlocal determinant after the admitted bulk, boundary and mixing
data have been matched.  The two-harmonic face is `C6=C8=0`.  The chart is
used only for local feasibility; it does not replace the exact determinant
for a prediction.

On the two-harmonic face,

\[
 \xi=\sin ^2\theta_*=\frac{A}{2B},\qquad
 v=f\sqrt\xi,\qquad
 m_h^2=\frac{8B\xi(1-\xi)}{f^2L^4},\qquad
 m_{\rm KK}^{(0)}=\frac{\pi}{2L}.
\]

The fixed numerical target surface is

\[
 v=246.22\ {m GeV},\qquad m_h=125.11\ {m GeV}.
\]

These observations may determine matched coordinates; they may not be
reported as predictions.  No optimizer or likelihood is allowed.

### 3.2 Preregistered natural/open-region box

Let `eps_loop=1/(16*pi^2)`.  A strict interior witness must satisfy

\[
 \frac14<r_f<4,\qquad
 0.005<\xi<0.10,\qquad
 0.1<\frac{B}{\epsilon_{\rm loop}}<10,
\]

\[
 m_{\rm KK}^{(0)}>5\ {m TeV},\qquad
 t_\theta:=\frac{A}{B}=2\xi>0.01.
\]

The `3 TeV` and `10 TeV` KK floors are reported as sensitivity checks; the
registered pass floor is `5 TeV`.  The lower bound on `t_theta` excludes an
alignment residual below one percent.  The upper `xi` bound is a conservative
SM-like-Higgs benchmark, not a claimed universal experimental likelihood.

The witness must persist on a nonzero open neighbourhood.  This is certified
by all of:

- positive Wilson-angle Hessian;
- full row rank of the logarithmic response from `(L,r_f,A,B)` to
  `(v,m_h,m_KK)` away from the exact matching directions;
- strict margins from every registered boundary; and
- persistence after `C6` and `C8` are independently varied in an open box
  `|C6|<0.05 B`, `|C8|<0.05 B`, with `A,B,L` allowed to move continuously as
  matched coordinates.  The implicit-function Jacobian, rather than a
  post-hoc refit, is the registered test.

### 3.3 Fermion-gap chart

For each mixed-projector long component use `c=ML`.  The protected scan
neighbourhood is

\[
 |c|<\frac12,
\]

with positive boundary kinetic eigenvalues in `(1/2,2)` and junction mixing
singular values below `2`.  The one-dimensional Dirac roots are computed for
both orientations.  A pass requires a strict positive lower bound on `m_1 L`
throughout the closed `|c|<=1/2` control interval and hence an open gapped
neighbourhood.  This does not claim that arbitrary Gate-759 bulk masses are
gapped.

### 3.4 Flavour and Majorana maps

For nonsingular long responses,

\[
 Y_u=\lambda_qF_Q\lambda_u^\dagger,\quad
 Y_d=\lambda_qF_Q\lambda_d^\dagger,\quad
 Y_\nu=\lambda_\ell F_L\lambda_N^\dagger,\quad
 Y_e=\lambda_\ell F_L\lambda_e^\dagger.
\]

Gate 761 must prove or refute local surjectivity onto four full-rank complex
Yukawa matrices.  A deterministic non-diagonal matrix witness and its
reconstruction residual are required.  Small singular values count as
technically natural only because their zero limit restores a chiral/flavour
symmetry; no probability distribution over matrices is asserted.

For the type-I seesaw,

\[
 m_\nu=-v^2Y_\nu M_R^{-1}Y_\nu^T.
\]

Use a rounded normal-ordering diagnostic target fixed before calculation:

\[
 \Delta m_{21}^2=7.41\times10^{-5}{\rm eV}^2,\quad
 \Delta m_{32}^2=2.44\times10^{-3}{\rm eV}^2,
\]

\[
 \sin^2\theta_{12}=0.303,\quad
 \sin^2\theta_{23}=0.572,\quad
 \sin^2\theta_{13}=0.02203,
\]

with `m1=0.010 eV` and `delta_CP=197 degrees` solely to build one direct
algebraic witness.  Choose a declared nonsingular `Y_nu`, construct `M_R`
algebraically, and reconstruct `m_nu`.  Numerical minimization is forbidden.
Report the heavy singular values and test an open perturbative neighbourhood.

### 3.5 Predictive-rank ledger

Gate 761 must count which measured quantities were used to determine matched
coordinates and which independent outputs remain.  Arbitrary full-rank
Yukawa and symmetric Majorana matrices are expected to have no flavour
predictive surplus; that is not a feasibility kill, but it must be the main
interpretive result.  A fit-quality statistic, posterior probability or
"preferred point" is forbidden.

## 4. Gate-761 exits

- **`EXIT V / 761-OPEN-MATCHED-EFT`:** every spectral, Higgs, gap and matrix
  condition above has a strict interior witness and nonsingular local
  response.  This licenses Gate 762, but no metric-bundle prediction.
- **`EXIT T / 761-TUNED-SLICE`:** phenomenology exists only with
  `t_theta<=0.01`, a singular/near-singular response, a gap-closing boundary,
  or a coefficient outside the registered loop box.
- **`EXIT O / 761-NO-VIABLE-REGION`:** no admitted matched input can meet the
  spectrum or vacuum conditions.
- **`EXIT X / 761-NONREPRODUCIBLE`:** the computation or provenance cannot be
  independently reproduced.  This includes `761-NOT-EVALUABLE` when the
  finite coefficient manifest, full coupled spectral/RG evaluator or
  truncation error is absent, even if every reduced diagnostic passes.

The Gate-761 certificate must also state explicitly that observational
matching is being performed and that the result is conditional EFT
feasibility, not derivation.

## 5. Gate 762, conditional successor-geometry gate

Gate 762 is created and evaluated only after `EXIT V` at Gate 761.  It compares
the following fixed candidate classes; no new class may be introduced after
one fails.

1. **Real fixed-locus interval:** an orientation-reversing involution or Real
   bundle lift supplies the charge-conjugating fermion domain; scale selection
   must come from the same fixed geometry and its quantum action.
2. **Physical factorized flux cycle:** a genuine particle-gauge cycle with
   quantized flux, a Real lift and a curvature/flux/radion functional.
3. **Geometric four-dimensional strong defect:** a forced asymptotically free
   defect sector whose gauge coupling, matter, condensate alignment and map to
   `L` are all obtained from the geometry.
4. **Physical `E8/K3` completion:** a full physical bundle, projection, flux,
   Real structure and moduli-stabilizing action, not the auxiliary Gate-757
   cap.

Every candidate is tested against the same conjunction:

- **R:** a globally defined antilinear/Real lift on complete gauge and fermion
  representations, compatible with the faithful quotient and all endpoints;
- **M:** a nonzero Majorana operator with rank, scale and allowed flavour
  subspace fixed up to discrete choices, not an arbitrary symmetric matrix;
- **L:** a finite stable modulus with positive Hessian and an absolute
  `L^{-1}` derived without inserting a dimensional scale or observed datum;
- **J:** a derived map between that scale, the fermion boundary datum and the
  long interval, rather than two unrelated mechanisms;
- **H:** preservation of the Wilson shift identity and the absence of every
  positive-power-`w` Higgs mass channel;
- **B:** preservation of compensated particle triality and the conditional
  `Delta B=1,2` zero ideal;
- **A:** localized continuous, global and faithful-quotient eta/inflow closure;
  and
- **P:** no continuous coefficient budget as large as the data being
  explained.

`EXIT D` requires all eight conditions from current metric-bundle data.
`EXIT C` allows one explicitly named external geometric premise but no free
Majorana matrix, length or scale-matching coefficient.  `EXIT O` means no
registered candidate closes the conjunction.  `EXIT X` means the comparison
is not reproducible.

An `O` exit is a useful boundary: it says the matched EFT is viable but the
presently named successor geometries do not yet explain it.
