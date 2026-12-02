# Gate 713: programme-derived compact bath II -- the gauge-tower pair term of the plasma numerator (v94)

## 0. Registered question and expected verdict

Gate 712 derived the fermionic reactive numerator of the Bödeker friction
and named the gauge-tower plasma term as the successor determination, with
the naive flat-space expectation \(2g_L^2T^2/9\).  Gate 707 registered the
tower's first-order force slopes \(\kappa\) and the block weights
\(d\mathcal A\), but not the second-order eigenvalue curvatures.

Gate 713 asks four deliberately separate questions.

1. What is the exact pair (two-quantum) part of the gauge tower's below-gap
   reactive constant, computed from Gate 707's registered census and slopes
   in the `S8-GMA` state?
2. Is the eigenvalue flow of the homogeneous block and of the
   \(\sigma=\pm2\) towers linear in \(h\), so that their seagull
   (curvature) contribution vanishes identically?
3. What exact factor relates Gate 707's formal vague density to the pair
   atoms, resolving the apparent \(\pi\) tension in its static integral?
4. What does the derived Drude numerator now contain, and what single datum
   decides between the compact value and the naive flat expectation?

The preregistered expected verdict is

> **EXIT P -- GAUGE PAIR TERM DERIVED: THE TOWER PAIR CONSTANT CONVERGES TO PI^2 R T^2/36, EQUAL TO THE FERMIONIC TERM; THE HOMOGENEOUS AND SIGMA=+-2 FLOWS ARE EXACTLY LINEAR WITH ZERO SEAGULL; THE GATE-707 DENSITY CARRIES A 2 PI MEASURE FACTOR; THE SIGMA=0 CURVATURE IS THE SINGLE OPEN DATUM OF THE PLASMA TOTAL.**

The derived-so-far Drude numerator is then
\(\omega_{\rm pl}^2\big|_{\rm der}=2g_L^2T^2/9\): if the \(\sigma=0\)
curvature sum vanishes like the verified blocks, the compact numerator is
\(2/3\) of the naive flat \(m_D^2/3\) and Gates 708--711's declared
\(\sigma_L\) would be corrected by \(2/3\); if it supplies \(g_L^2T^2/9\),
the flat value is recovered.  This gate derives the pair term and the
linear-flow facts; it does **not** adjudicate the \(\sigma=0\) curvature,
recompute the rate, or derive the collision rate.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique canonical
payload where present, for Gates 701, 706, 707, 708, 709, 711 and 712.  The
load-bearing roles are:

- Gate 701: the homogeneous Hessian anchors \((4/R^2)^9\) and
  \((-2/R^2)^1,0^3,(10/R^2)^5\);
- Gate 706: \(M_h=\pi^2R/(4g_L^2)\), \(V(h)=B(1-h^2)^2\) and the
  \(h\,y^2\) coupling;
- Gate 707: the transverse census, the force slopes
  \(\kappa_{\pm2}=\sigma n\), \(\kappa_{\pm1}=2\sigma n/(n^2-2)\),
  \(\kappa_0^2=4(n^2-1)(n^2-4)/(n^2-3)\), the block weights
  \(d\mathcal AR^2=9/2\) and \(75/26\), the excluded system modes and the
  formal density \(\rho^+_F/M_h\Rightarrow(g_L^2\nu^2/12\pi)
  \coth(\beta\nu/4)d\nu\);
- Gate 708: the declared bath and \(m_D^2=3m_{\rm pl}^2\);
- Gate 709: the faithful \(m_D^2=g_L^2T^2\);
- Gate 711: the rate whose friction numerator is being derived;
- Gate 712: the fermionic term \(\pi^2RT^2/36\) and the Drude split.

Exactly one Gate-713 note and one `713_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream scripts.
No `canon/gauge_seagull_witness.json` may be present; its appearance makes
this certificate EXIT X.

## 2. Frozen pair formula and block weights

For one bosonic mode of frequency \(\omega(h)\) in the KMS state, the
force \(F_h=-\partial_hH=-\omega\omega' q^2\) has pair atoms at
\(\pm2\omega\) only; the exact ladder algebra with thermal populations
\(p_n=(1-x)x^n\), \(x=e^{-\beta\omega}\), gives the telescoping identity

\[
 \sum_{n\ge0}(n+1)(n+2)(p_n-p_{n+2})=2\coth{\beta\omega\over2},
\]

hence the below-gap pair stiffening per mode

\[
 \boxed{\chi_{\rm pair}={(\omega')^2\over2\omega}\coth{\beta\omega\over2}},
 \qquad
 \chi_{\rm pair}\big|_{\rm thermal}={(\omega')^2\over\omega}\,
 n_B(\beta\omega),
\]

while a quadratic-in-\(h\) term contributes the contact seagull
\(\tfrac{\kappa_2}{2R^2}\langle q^2\rangle\) with
\(\kappa_2=d^2\Lambda/dh^2\); for \(\Lambda=\omega^2R^2\),
\(\kappa_2=2R^2((\omega')^2+\omega\omega'')\), so an exactly linear
eigenvalue flow (\(\kappa_2=0\)) has **zero** seagull.  With
\((\omega'R)^2=\kappa^2/4\Lambda\), Gate 707's block weights are

\[
 d\mathcal A=\hbox{mult}\cdot{\kappa^2\over4\Lambda R^2},
\]

which must reproduce \(9/2\) at \((3,2)\) and \(75/26\) at \((5,-2)\)
exactly.

## 3. Frozen tower pair sum and its limit

Excluding the system modes \((1,0)\) and \((3,2)\), the gauge pair constant
at the sphaleron is

\[
 \chi^{\rm pair}_g(0)\big|_{\rm thermal}
 =\sum_{(n,\sigma)}d_T(n,\sigma)\,{\kappa^2_{n\sigma}\over4\Lambda_{n\sigma}R^2}\,
 {n_B(\beta\omega_{n\sigma})\over\omega_{n\sigma}},
 \qquad \omega_{n\sigma}=\sqrt{\Lambda_{n\sigma}}/R .
\]

The frozen prediction is

\[
 \boxed{\chi^{\rm pair}_g(0)\big|_{\rm thermal}\;\longrightarrow\;
 {\pi^2RT^2\over36}=M_h\,{g_L^2T^2\over9}}\qquad(TR\to\infty),
\]

**equal to the fermionic term**: the derived Drude numerator becomes
\(\omega_{\rm pl}^2|_{\rm der}=2g_L^2T^2/9\).  The certificate must verify
the convergence over a decade of \(TR\) with \(1/(TR)\)-type corrections.

## 4. Frozen homogeneous control

The exact homogeneous potential on the nine-dimensional
\(\operatorname{Mat}_3(\mathbb R)\) ansatz \(A=M_{ai}T^ae^i\), with the
curvature orientation fixed by \(F\propto c(c-1)\) on \(M=c\,\delta\), is
the exact rational quartic \(V(M)=\tfrac12\sum_{a,j<k}(F^a_{jk})^2\) with
\(F^a_{jk}=-\epsilon_{ijk}M_{ai}+\epsilon_{abc}M_{bj}M_{ck}\), normalized
by \(V(c\,\delta)=\tfrac32c^2(1-c)^2\).  Its exact Hessian flow along
\(M(h)=\tfrac{1+h}2\delta\) must reproduce, after one overall scale fixed
at \(h=0\):

- the spectrum ratios \((-2,0^3,10^5)\) of Gate 701 at \(h=0\);
- the reaction flow \(\propto V''(h)=B(12h^2-4)\), quadratic;
- the orbit triple \(\propto\) the tilt of the noncritical background;
- the **exactly linear** shape flow \(\Lambda_{\rm shape}(h)R^2=10+6h\) at
  \(h\in\{0,\pm1/8,\pm1/4,\pm1/2,\pm1\}\), slope \(6=\sigma n\): the
  homogeneous \((3,2)\) block has \(\kappa_2=0\) exactly and hence zero
  seagull.

## 5. Frozen sigma=+-2 endpoint identities

For the \(\sigma=\pm2\) towers the linear flow
\(\Lambda(h)=n^2+\sigma^2-3+\sigma nh\) satisfies the exact endpoint
identities

\[
 \Lambda(\mp1)\big|_{\sigma=\pm2}=(n\mp1)^2,
 \qquad
 \Lambda(\pm1)\big|_{\sigma=\pm2}=(n\pm1)^2,
\]

integers of the flat family \(n'^2+\sigma'^2-1\) with \(\sigma'=\pm1\): the
linear flow carries the sphaleron \(\sigma=\pm2\) towers exactly onto flat
eigenvalues at both endpoints.  Together with the exact homogeneous
\((3,2)\) case, the registered statement is: the \(\sigma=\pm2\) seagull
vanishes, exactly for the homogeneous block and endpoint-consistently for
every \(n\).  The \(\sigma=0\) and \(\sigma=\pm1\) branches are **not**
globally linear (their endpoint values are not flat integers), and their
curvatures \(\kappa_2\) are unregistered: the \(\sigma=0\) curvature sum is
the single open datum of the plasma total.  The naive flat
\(k=0\) hard-thermal-loop value \(m_D^2/3\) is a comparator for a minimally
coupled homogeneous field, not a theorem for the sphaleron-background
vertex; no scenario is adjudicated here.

## 6. Frozen density-convention determination

Gate 707's formal density integrates, in its static combination
\(2\int\rho^+\nu^{-1}d\nu\), to \(2\pi\) times the pair constant of
Section 3.  The certificate must determine the empirical factor by
comparing the exact shell-averaged pair-atom density with
\(M_h(g_L^2\nu^2/12\pi)\coth(\beta\nu/4)\): the expected result is that
Gate 707's density is defined against the measure \(d\nu/2\pi\), i.e.

\[
 \boxed{\hat\rho_{\rm atoms}(\nu)\;=\;{1\over2\pi}\,
 M_h{g_L^2\nu^2\over12\pi}\coth{\beta\nu\over4}\times2\pi
 \ \Longleftrightarrow\
 2\!\int\!{\rho^+\over\nu}\,{d\nu\over2\pi}=\chi^{\rm pair}_g(0)},
\]

resolving the \(\pi\) tension as a Fourier-measure convention, not an
error in either computation.

## 7. What the result does and does not close

Gate 713 positively establishes:

- the exact per-mode pair formula and the \(d\mathcal A\) identity;
- the tower pair constant \(\pi^2RT^2/36\), equal to the fermionic term,
  so \(\omega_{\rm pl}^2|_{\rm der}=2g_L^2T^2/9\);
- the exactly linear homogeneous shape flow and the \(\sigma=\pm2\)
  endpoint identities, hence zero seagull for those blocks;
- the \(2\pi\) measure convention of Gate 707's density.

It does not establish:

- the \(\sigma=0\)/\(\sigma=\pm1\) curvature sum (the open datum);
- whether the compact plasma total is \(2g_L^2T^2/9\) or \(g_L^2T^2/3\),
  and any consequent correction of Gates 708--711;
- the collision rate, the NLL constant or the influence functional;
- any change to `S18-RESLINE`, `S23-RESMEAS`, `S3-LOR`, `S5-BVOPEN`.

## 8. Registered exits

- **EXIT A -- curvature also derived:** the \(\sigma=0\) curvature sum is
  computed and the plasma total adjudicated.
- **EXIT P -- gauge pair term derived:** pair constant, linear-flow facts
  and the \(2\pi\) convention hold.  This is the expected exit.
- **EXIT N -- pair mismatch:** the tower sum does not converge to
  \(\pi^2RT^2/36\).
- **EXIT O -- structural obstruction:** the \(d\mathcal A\) identity, the
  homogeneous control or an endpoint identity fails.
- **EXIT X -- integrity or scope failure.**

## 9. Hard kills

- **K1:** include the system modes \((1,0)\) or \((3,2)\) in the bath sum.
- **K2:** treat the flat \(k=0\) hard-thermal-loop value as a theorem for
  the sphaleron vertex, or adjudicate the \(\sigma=0\) scenario without
  the curvature.
- **K3:** drop the \(\sigma^2\) factor from \(\kappa_{\pm2}^2=4n^2\).
- **K4:** add a seagull for a block whose eigenvalue flow is exactly
  linear, or omit the seagull concept from the registration.
- **K5:** claim the \(2\pi\) factor is an error in Gate 707 rather than a
  measure convention.
- **K6:** use cover degeneracies or include \(\Lambda\le0\) labels.
- **K7:** claim the collision rate, the rate correction or the influence
  functional is derived.
- **K8:** allow a witness JSON to auto-upgrade this frozen gate.

## 10. Executable certificate obligations

The standard-library executable must independently check at least:

1. collision freedom, unique markers and frozen dependency
   hashes/payloads, including Gate 707's slopes, weights and density
   strings and Gate 712's fermionic term;
2. the census \(d_T\) rederived and the \(d\mathcal A\) identity against
   both payload anchors;
3. the exact ladder/telescoping pair formula with a rational Boltzmann
   variable;
4. the tower pair sum over a decade of \(TR\) against \(\pi^2RT^2/36\),
   and its equality with Gate 712's fermionic series targets;
5. the exact homogeneous potential, its \(h=0\) spectrum ratios, the
   quadratic reaction flow and the exactly linear shape flow at the nine
   rational points;
6. the \(\sigma=\pm2\) endpoint identities as exact algebra for all
   \(n\le60\), and the failure of the analogous identities for
   \(\sigma=0,\pm1\);
7. the empirical \(2\pi\) density factor from the exact atoms;
8. the derived-numerator bookkeeping
   \(\omega_{\rm pl}^2|_{\rm der}=2g_L^2T^2/9\) and both registered
   scenarios kept open;
9. the absence of the witness and every curvature/collision/influence
   denial;
10. reachable A/P/N/O/X branches with live P derived from evidence;
11. an evidence-derived canonical payload, semantic mutations, exact
    hashes, tail and EOF.

## 11. Primary-source and scope register

- Gate 707, Sections 16.3 and 16.6: the slopes, weights and formal
  density; internal.
- Gate 712: the fermionic term and Drude split; internal.
- P. Arnold, D. Son and L. Yaffe, arXiv:hep-ph/9810216, and P. Arnold and
  L. Yaffe, arXiv:hep-ph/9912305, Eq. (5): the flat comparator
  \(m_D^2=3m_{\rm pl}^2\) and \(\sigma=m^2/(3\gamma)\); comparators only,
  carrying no theorem for the sphaleron-background vertex.

## 12. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, pair_formula, dA_identity, dA_anchors, excluded_modes,
pair_series, pair_limit, equal_to_fermionic, derived_numerator,
homogeneous_potential, homogeneous_spectrum, reaction_flow, shape_flow,
shape_seagull, sigma2_endpoint_identity, sigma0_global_linearity,
sigma0_curvature_status, density_factor, flat_comparator_status,
scenario_compact, scenario_flat, collision_rate_derived, nll_computed,
influence_functional_derived, bath_derived, physical_rate_derived,
rate_correction_applied, Gate705_normalization_closed, S18_RESLINE_closed,
S23_RESMEAS_closed, S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum,
new_row
```

On EXIT P the proposed new row is `S31-GAUGEPAIR [COND]`, with the
curvature, scenarios, collision, influence, bath and rate fields open.

## 13. Canon consequence and next admissible gate

If EXIT P survives evaluation, the restricted canon consequence is:

> The gauge tower's pair contribution to the Drude numerator of the
> compact sphaleron friction is derived from Gate 707's registered data:
> it converges to \(\pi^2RT^2/36\), equal to the fermionic term, so the
> derived numerator is \(2g_L^2T^2/9\); the homogeneous shape flow and the
> \(\sigma=\pm2\) towers are exactly linear with zero seagull; Gate 707's
> formal density carries a \(2\pi\) measure convention.  Whether the
> compact plasma total is \(2g_L^2T^2/9\) or the flat \(g_L^2T^2/3\) is
> decided by the unregistered \(\sigma=0\) curvature sum.

The next admissible gates are the compact leading-log collision-rate fixed
point, and a curvature gate computing the \(\sigma=0\) second-order flow
from Gate 707's compressed blocks.

Do not propagate canon in Gate 713's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 14. Evaluation record

Registration frozen 2026-08-25.  The registration prefix (everything above
this section) has SHA-256
`af2a2d5627cef1cd8380527c2b67cd4db7ed049ffb6e6b5d0ae083546e0cd231`, pinned
inside `scripts/713_gauge_tower_pair_plasma.py`, which pins the note and
script bytes, and the unique canonical payloads, of Gates 701, 706, 707,
708, 709, 711 and 712.

### 14.1 Registered upstream data

Gate 707's payload supplies the three slope laws verbatim --
`kappa=sigma*n` for \(\sigma=\pm2\), `kappa=2*sigma*n/(n^2-2)` for
\(\sigma=\pm1\), and `kappa=+/-2*sqrt((n^2-1)(n^2-4)/(n^2-3))` for
\(\sigma=0\) -- together with the first bath block at \((5,-2)\)
(\(\Lambda=26\), \(\kappa=-10\), multiplicity 3, \(d\mathcal AR^2\) equal
to `75/26`), the note's shape-regression anchor `9/2`, the excluded system
modes ((1,0) reaction and the `five Gate706 shapes` at \((3,2)\)), and the
formal strings `rho_R^+/M_h => g_L^2*nu^2*coth(beta*nu/4)/(12*pi) dnu` and
`gamma_formal=g_L^2/(6*pi*beta)`.  Gate 712's payload supplies the
fermionic term `pi^2 R T^2/36 = M_h m_D,f^2/3, g^2 cancelling`, the Drude
split `sigma_L = omega_pl^2/gamma_1`, and the successor registration
`2*g^2*T^2/9 from the Gate-707 tower; successor determination`.  Gate
709's census gives `mD2_SU2L` = `g^2*T^2` against the pure-gauge
`2*g^2*T^2/3`, so the fermionic difference is \(g_L^2T^2/3\).  Gate 706
fixes \(M_h\) = `pi^2*R/(4*g_L^2)`; Gate 701 fixes the homogeneous
anchors `(4/R^2)^9` and `(-2/R^2)^1,0^3,(10/R^2)^5`; Gate 711 holds the
conditional growth rate `lambda_B=|lambda_-|/sigma_L=3L/(pi T R^2)` with
`physical_rate_derived` false.

### 14.2 Pair formula and block weights

The exact ladder computation went through as registered.  With
\(p_n=(1-x)x^n\) the telescoping reduction
\(\sum(n+1)(n+2)(p_n-p_{n+2})=\sum(4n+2)p_n=2(1+x)/(1-x)\) is an exact
rational identity (verified at \(x=1/2,1/3,2/5\)), giving
\(\chi_{\rm pair}=(\omega')^2\coth(\beta\omega/2)/2\omega\) per mode; a
truncated 80-level spectral decomposition reproduces the formula to
\(10^{-9}\) at three \((\omega,\omega',\beta)\) points.  The block-weight
identity \(d\mathcal A=\hbox{mult}\cdot\kappa^2/(4\Lambda R^2)\)
reproduces both Gate-707 anchors exactly: \(5\cdot36/40=9/2\) at
\((3,2)\) and \(3\cdot100/104=75/26\) at \((5,-2)\).  The curvature
identity \((\omega')^2+\omega\omega''=\tfrac12d^2\Lambda/dh^2\) is exact
rational algebra: a linear eigenvalue flow has zero seagull.

### 14.3 Tower pair sum

The census rederivation matches the Weyl density \(K^3/12\) (cumulative
ratios 1.0219, 1.0129, 1.0061 at \(KR=40,80,160\)) and gives
\(d_T(3,2)=5\), \(d_T(5,-2)=3\).  Excluding the two system modes, the
pair sum over \(TR=2,5,10,20,40,80,160,320\) has ratios to
\(\pi^2RT^2/36\)

> 0.18618, 0.53372, 0.73521, 0.85847, 0.92670, 0.96266, 0.98114, 0.99052,

monotone increasing with deviation scaling \(1/(TR)\)
(dev(160)/dev(320) = 1.990) and an independent summation order agreeing
to \(10^{-9}\).  The recomputed fermionic series gives 0.99758 at
\(TR=40\) and 0.99981 at \(TR=160\), matching Gate 712's payload digits:
the gauge pair constant and the fermionic constant share the limit
\(\pi^2RT^2/36\), so the derived Drude numerator is
\(\omega_{\rm pl}^2|_{\rm der}=(1/9+1/9)g_L^2T^2=2g_L^2T^2/9\).

### 14.4 Homogeneous control

The exact rational quartic \(V(M)\) satisfies
\(V(c\,\delta)=\tfrac32c^2(1-c)^2\) on a seven-point grid.  Its exact
Hessian along \(M(h)\), computed by quartic-exact five-point stencils, is
block-scalar on the \(1\oplus3\oplus5\) isotypics with all nine
eigen-equations holding exactly at
\(h\in\{0,\pm1/8,\pm1/4,\pm1/2,\pm1\}\):

\[
 4\lambda_r(h)=2(3h^2-1),\qquad
 4\lambda_o(h)=2h(h-1),\qquad
 4\lambda_s(h)=10+6h .
\]

At \(h=0\) this is \((-2)^1,0^3,10^5\) and at \(h=-1\) it is \(4^9\),
matching both Gate-701 anchors; the reaction flow equals
\(V''\) of \((3/32)(1-h^2)^2\) over \(|dM/dh|^2=3/4\); the shape flow is
**exactly linear** with slope \(6=\sigma n\) and vanishing second
differences: the homogeneous \((3,2)\) block has \(\kappa_2=0\) and zero
seagull.

### 14.5 Endpoint identities

For all \(3\le n\le60\) the \(\sigma=\pm2\) linear flows land on flat
integers at both endpoints, \(\Lambda(\mp1)=(n\mp1)^2\) for \(\sigma=+2\)
and mirrored for \(\sigma=-2\), while the \(\sigma=0\) discriminant
\((n^2-1)(n^2-4)(n^2-3)\) is never a perfect square and the
\(\sigma=\pm1\) shift \(2n/(n^2-2)\) is never an integer: the
\(\sigma=\pm2\) towers are endpoint-consistent with exactly linear flow,
and the \(\sigma=0,\pm1\) branches are not globally linear.  Their
curvature sum is the registered single open datum; no scenario is
adjudicated, and the flat comparator remains a comparator.

### 14.6 Density convention

The thermal static integral of Gate 707's formal density is exactly
\((2\pi/9)M_hg_L^2T^2\) (the quadrature
\(\int\nu\,n_B(\beta\nu/2)d\nu=(2\pi^2/3)T^2\) checked to \(10^{-5}\)),
while the pair constant is \((1/9)M_hg_L^2T^2\): the ratio is exactly
\(2\pi\).  Gate 707's density is therefore defined against the Fourier
measure \(d\nu/2\pi\); the apparent \(\pi\) tension is a convention, not
an error, in either computation.

### 14.7 Verdict

All twenty-seven computed/static checks and ten sourced/written
assertions pass.  The evidence state (integrity, clean scope, exact
anchors, exact homogeneous control, exact endpoints, converged pair sum,
no curvature derivation) selects

> **EXIT P -- GAUGE PAIR TERM DERIVED: THE TOWER PAIR CONSTANT CONVERGES TO PI^2 R T^2/36, EQUAL TO THE FERMIONIC TERM; THE HOMOGENEOUS AND SIGMA=+-2 FLOWS ARE EXACTLY LINEAR WITH ZERO SEAGULL; THE GATE-707 DENSITY CARRIES A 2 PI MEASURE FACTOR; THE SIGMA=0 CURVATURE IS THE SINGLE OPEN DATUM OF THE PLASMA TOTAL.**

The Gate-711 rate is unchanged; its friction numerator is now derived up
to the \(\sigma=0\) curvature, with both scenarios (compact
\(2g_L^2T^2/9\) with \(\sigma_L\) corrected by \(2/3\), or flat
\(g_L^2T^2/3\)) explicitly open.  The registered canonical payload:

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"bath_derived":"partial: fermionic term and gauge pair term derived; sigma0 curvature and collision rate open","collision_rate_derived":false,"dA_anchors":{"n3_sigma2":"9/2","n5_sigma_m2":"75/26"},"dA_identity":"dA = mult*kappa^2/(4*Lambda*R^2)","density_factor":"2*pi: Gate 707 formal density integrates to 2*pi times the pair constant; d nu/(2 pi) measure","derived_numerator":"omega_pl^2|derived = 2*g_L^2*T^2/9 = fermionic 1/9 + gauge pair 1/9","equal_to_fermionic":true,"excluded_modes":"(1,0) reaction and (3,2) five shapes excluded from the bath sum","exit":"P","flat_comparator_status":"m_D^2/3 is a comparator for a minimally coupled homogeneous field, not a theorem for the sphaleron vertex","gate":713,"homogeneous_potential":"V(M)=(1/2) sum (F^a_jk)^2, F^a_jk=-eps_ijk M_ai+eps_abc M_bj M_ck; V(c delta)=(3/2)c^2(1-c)^2","homogeneous_spectrum":"x4: (-2)^1,0^3,10^5 at h=0; 4^9 at h=-1","influence_functional_derived":false,"new_row":"S31-GAUGEPAIR [COND]","nll_computed":false,"orbit_flow":"4*lambda_o(h)=2h(h-1), vanishing at both critical points","pair_formula":"chi_pair per mode = (omega')^2 coth(beta omega/2)/(2 omega); thermal part (omega')^2 n_B(beta omega)/omega","pair_limit":"pi^2 R T^2/36 = M_h g_L^2 T^2/9","pair_series":"TR=2: 0.18618; TR=5: 0.53372; TR=10: 0.73521; TR=20: 0.85847; TR=40: 0.92670; TR=80: 0.96266; TR=160: 0.98114; TR=320: 0.99052","physical_rate_derived":false,"rate_correction_applied":false,"reaction_flow":"4*lambda_r(h)=2(3h^2-1), quadratic, = V'' of (3/32)(1-h^2)^2 over |dM/dh|^2=3/4","scenario_compact":"sigma0 curvature sum -> 0: omega_pl^2 = 2 g_L^2 T^2/9; sigma_L corrected by 2/3","scenario_flat":"sigma0 curvature sum -> g_L^2 T^2/9: omega_pl^2 = g_L^2 T^2/3; flat value recovered","scope":"gauge-tower pair term of the compact sphaleron Drude numerator; homogeneous and sigma=+-2 flow linearity; density convention","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","shape_flow":"4*lambda_s(h)=10+6h exactly at h in {0,+-1/8,+-1/4,+-1/2,+-1}","shape_seagull":"zero: exactly linear eigenvalue flow, kappa_2=0","sigma0_curvature_status":"unregistered; the single open datum of the plasma total","sigma0_global_linearity":false,"sigma2_endpoint_identity":"sigma=+2: Lambda(-1)=(n-1)^2, Lambda(+1)=(n+1)^2; sigma=-2 mirrored; flat integers, n<=60"}
```

### 14.8 Certificate record

- registration-prefix SHA-256: `af2a2d5627cef1cd8380527c2b67cd4db7ed049ffb6e6b5d0ae083546e0cd231`;
- evaluation-proof SHA-256: `a7f5ac6ce31818e2776b3cd5db1de3827a52f9636190dc54e2b24bf5abb7cc24`;
- script SHA-256: `92c701189a0f0dcde715114b18461564d2be12feecf75765ea87ed7681737429`;
- payload SHA-256: `0fbe5f0a63e45d647f5d60b4d1a3185cfeed21d0f5a652b78f4c5f260cb15d2a`;
- common semantic ID: `sc713-0fbe5f0a63e45d647f5d`;
- certificate totals: **27/27 computed/static + 10/10 sourced/written assertions**;
- final registered verdict:
  **EXIT P -- GAUGE PAIR TERM DERIVED: THE TOWER PAIR CONSTANT CONVERGES TO PI^2 R T^2/36, EQUAL TO THE FERMIONIC TERM; THE HOMOGENEOUS AND SIGMA=+-2 FLOWS ARE EXACTLY LINEAR WITH ZERO SEAGULL; THE GATE-707 DENSITY CARRIES A 2 PI MEASURE FACTOR; THE SIGMA=0 CURVATURE IS THE SINGLE OPEN DATUM OF THE PLASMA TOTAL**.
