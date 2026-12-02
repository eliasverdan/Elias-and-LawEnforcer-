# Gate 706: full homogeneous Lorentzian sphaleron flow and irreversible-rate boundary (v94)

## 0. Question and status before this gate

Gate 694 already derives the scalar homogeneous equation, its exact energy
quadrature and homoclinic separatrix, and a conditional Langer expression.
Gate 701 supplies the full finite homogeneous configuration space
`Mat_3(R)` and its exact static action.  The open question is narrower and
more physical:

> Do the five stable physical homogeneous modes, or the compact discrete
> gauge tower, provide a bath which turns the sphaleron instability into a
> derived irreversible transition rate?

Gate 705 is binding: a declared compact probability-Haar normalization is
available, but no normalization-independent continuum residual pushforward is
derived.  This gate therefore distinguishes exact closed-system crossing
observables from an irreversible open-system rate.

The disclosed audit predicts **EXIT N**: the full constrained homogeneous
mechanics and its scalar-axis crossing observables are exact; the Gaussian
five-mode bath has a pure-point, nondecaying response and no Ohmic limit.
Endpoint-weight Langer formulas still need the Gate-705 comparison, whereas a
normalized reactive-flux or Boedeker route needs a regulated gauge-invariant
state and measure but need not retain an uncancelled overall partition scale.

## 1. Registered exits

- **EXIT A -- DERIVED IRREVERSIBLE RATE.**  The programme supplies a
  regulator-compatible Lorentzian bath/state, an absolutely continuous
  low-frequency spectral density, fluctuation--dissipation, metastable
  preparation, recrossing factor and normalization-independent rate.
- **EXIT C -- DECLARED OPEN-SYSTEM FAMILY.**  A particular external bath is
  declared and yields a conditional family, with every new parameter exposed.
- **EXIT N -- CLOSED FLOW / PURE-POINT NO-MARKOV CLASSIFICATION.**  Exact
  constrained mechanics, fluxes and quadratic response are constructed, but
  the internal modes do not derive an irreversible rate.
- **EXIT O -- REDUCTION OBSTRUCTION.**  Even the constrained homogeneous
  mechanics or its local physical mode split fails.
- **EXIT X -- INTEGRITY, SOURCE, ARITHMETIC OR SCOPE FAILURE.**

The expected exit is N, not A or C.

## 2. Exact gauged homogeneous Lorentzian mechanics

Put

\[
 m={\pi^2R\over3g_L^2},\qquad
 A_0={2m\over R^2}={2\pi^2\over3g_L^2R}.
\]

For \(C(t)\in\operatorname{Mat}_3(\mathbb R)\) and
\(\Omega(t)\in\mathfrak{so}(3)_L\), freeze

\[
 D_tC=\dot C-\Omega C,
 \qquad
 L={m\over2}\|D_tC\|_F^2-A_0W(C),
 \qquad
 W(C)=\|\operatorname{cof}C-C\|_F^2.
\]

Variation of \(\Omega\) gives the exact zero-moment-map condition

\[
 \operatorname{skew}\big((D_tC)C^T\big)=0.
\]

The physical phase space is the zero-level Hamiltonian quotient by
\(SO(3)_L\).  At the sphaleron \(C=I/2\), three antisymmetric directions are
vertical and the six physical configuration directions are one trace mode
and five traceless-symmetric modes.

On the invertible quotient use

\[
 G=C^TC>0,\qquad d=\det C=\pm\sqrt{\det G},
\]

and the Sylvester map \(\mathcal L_G(Z)=GZ+ZG\).  Then

\[
 W(G,d)={1\over2}\big((\operatorname{tr}G)^2-
 \operatorname{tr}G^2\big)+\operatorname{tr}G-6d,
\]

\[
 \|D_tC\|_F^2={1\over2}\operatorname{tr}
 \big(\dot G\,\mathcal L_G^{-1}(\dot G)\big),
\]

\[
 L_{\rm red}={m\over4}\operatorname{tr}
 \big(\dot G\,\mathcal L_G^{-1}(\dot G)\big)-A_0W(G,d).
\]

The conjugate momentum and kinetic Hamiltonian are

\[
 P_G={m\over2}\mathcal L_G^{-1}(\dot G),\qquad
 H_{\rm kin}={2\over m}\operatorname{tr}(GP_G^2).
\]

The two orientation sheets join at \(\det G=0\), where the quotient is
stratified.  No single smooth polar chart is claimed across that locus.

In a symmetric representative \(S\), the mechanical connection satisfies

\[
 \{S^2,\Omega\}=[\dot S,S].
\]

On a regular polar chart, if \(S=\operatorname{diag}(s_i)\) and
\(s_i^2+s_j^2>0\) for every pair, the exact horizontal kinetic norm is

\[
 \|D_tS\|^2=
 \sum_i\dot s_i^2+
 \sum_{i<j}{(s_i+s_j)^2\over s_i^2+s_j^2}\,\dot S_{ij}^2.
\]

Thus a flat symmetric-slice kinetic metric is exact on the scalar line and at
quadratic order at \(I/2\), not at generic finite shape displacement.

## 3. Exact local normal form and physical Hessian

In the principal polar neighbourhood put

\[
 C=cI+Y,\qquad Y=Y^T,\qquad\operatorname{tr}Y=0.
\]

The exact potential identity is

\[
 \boxed{
 W=3c^2(1-c)^2+(1+3c)\operatorname{tr}Y^2
 -2(1+c)\operatorname{tr}Y^3
 +{1\over4}(\operatorname{tr}Y^2)^2.}
\]

With \(c=1/2+q\), \(u=\operatorname{tr}Y^2\), and
\(v=\operatorname{tr}Y^3\),

\[
 W={3\over16}-{3\over2}q^2+3q^4
 +\left({5\over2}+3q\right)u-(3+2q)v+{u^2\over4}.
\]

Consequently the physical Hessian is

\[
 \lambda_q=-{2\over R^2},\qquad
 \lambda_Y={10\over R^2}\quad(\text{multiplicity }5),
\]

and the three omitted antisymmetric directions are gauge.  The scalar axis
\(Y=0\) is invariant and reproduces Gate 694 exactly.  To linear order in the
five shape modes,

\[
 \ddot Y+{10+12q(t)\over R^2}Y=0.
\]

Equivalently, for \(h=2q\),

\[
 \omega_Y^2(h)={10+6h\over R^2}.
\]

Along the positive Gate-694 homoclinic, and on each principal interval of the
negative homoclinic,

\[
 h(t)=\pm\sqrt2\,\operatorname{sech}
 \left({\sqrt2(t-t_0)\over R}\right),
\]

the instantaneous shape frequency remains positive because
\(10-6\sqrt2>0\).  The positive branch stays in the principal polar chart.
The negative branch crosses \(c=0\) twice, where the stabilizer jumps; its
continuation through those crossings must use the full constrained \(C\)
variables and is not a global five-mode bundle-transport theorem.  Positivity
of the instantaneous coefficient excludes only a tachyonic interval, not
parametric or Bogoliubov amplification.  On periodic backgrounds Floquet
amplification is likewise possible; once backreaction is restored it is
reversible energy transfer, not by itself a decay rate.

## 4. Properness, recurrence and the arrow-of-time firewall

For signed singular values \(x,y,z\),

\[
 W=(yz-x)^2+(xz-y)^2+(xy-z)^2.
\]

Equivalently, with \(p=|\det C|\),

\[
 W\ge \|C\|_F^2+3p^{4/3}-6p
 \ge \|C\|_F^2-{81\over16}.
\]

The homogeneous potential is therefore proper.  Compact invariant reduced
Hamiltonian sublevels have finite Liouville measure, so Poincare recurrence
holds almost everywhere on them.  A critical separatrix may still have a
divergent microcanonical period.  Exact evolution is an invertible,
time-reversal-invariant group.  This rules out promoting the closed dynamics
itself to an exact absorbing semigroup.  It does **not** prove that every
nonlinear ensemble correlation fails to decay: a finite Hamiltonian flow can
mix, and an intermediate reactive-flux plateau would require a separate
calculation.

## 5. Exact scalar crossing observables

Gate 694's scalar Hamiltonian is

\[
 H_h={p_h^2\over2M_h}+B(1-h^2)^2,
 \quad M_h={\pi^2R\over4g_L^2},
 \quad B={\pi^2\over8g_L^2R},
\]

with well frequency \(\omega_0=2/R\) and barrier exponent
\(\Omega_b=\sqrt2/R\).  For the dividing surface \(h=0\),

\[
 \Phi_+(E)=\int{dh\,dp\over2\pi\hbar}\,
 \delta(h)\Theta(p){p\over M_h}\delta(E-H_h)
 ={\Theta(E-B)\over2\pi\hbar}.
\]

If

\[
 \rho_R(E)=\int_{h<0}{dh\,dp\over2\pi\hbar}\delta(E-H_h),
\]

then, above the barrier,

\[
 \rho_R(E)={T(E)\over4\pi\hbar},\qquad
 {\Phi_+(E)\over\rho_R(E)}={2\over T(E)}.
\]

This is a crossing frequency, not exponential decay.  The period diverges at
the homoclinic barrier.  The canonical directional flux is

\[
 F_+(\beta)={e^{-\beta B}\over2\pi\beta\hbar},
\]

and the high-barrier transition-state approximation is

\[
 k_{\rm TST}\simeq{\omega_0\over2\pi}e^{-\beta B}
 ={1\over\pi R}e^{-\beta B}.
\]

The equilibrium net flux is exactly zero by \(p_h\mapsto-p_h\); forward and
backward one-way fluxes agree.  A reactive-flux transmission coefficient is a
well-defined further observable, but it is not supplied by the static
determinant.

## 6. The five-mode internal-bath test

Choose an orthonormal basis of \(\operatorname{Sym}_0(3)\) and write
\(Y=\sum_{A=1}^5y_AE_A\).  At the static sphaleron,

\[
 \omega_s={\sqrt{10}\over R},\qquad
 H_{\rm int}=g_h h\sum_Ay_A^2,\qquad
 g_h={\pi^2\over g_L^2R}={3m\over R^2}.
\]

There is no bilinear \(h y_A\) coupling.  After a contour, initial Gaussian
state and normalization are specified, the quadratic shape truncation gives a
fivefold closed-time-path parametric-oscillator determinant.  It comes from a
finite unitary closed system; the reduced \(h\) evolution is nonlocal,
recurrence-bearing and not by itself Markovian.

With \(\hbar=1\) and
\(n_\beta=(e^{\beta\omega_s}-1)^{-1}\), put
\(F_h=-g_h\sum_Ay_A^2\) and \(\delta F_h=F_h-\langle F_h\rangle_\beta\).
Then

\[
 \langle[F_h(t),F_h(0)]\rangle_\beta
 =-i{9(2n_\beta+1)\over2R^2}\sin(2\omega_st),
\]

\[
 {1\over2}\langle\{\delta F_h(t),\delta F_h(0)\}\rangle_\beta
 ={9\over4R^2}\left(
 [(n_\beta+1)^2+n_\beta^2]\cos(2\omega_st)
 +2n_\beta(n_\beta+1)\right).
\]

The retarded/dissipative spectrum has support only at
\(\nu=\pm2\sqrt{10}/R\).  The symmetrized spectrum also contains a zero line
at finite temperature; that line vanishes at zero temperature.  Neither is an
absolutely continuous Ohmic spectrum.

In the classical thermal limit,

\[
 C_F(t)={9\over20\beta^2}
 \left(1+\cos{2\sqrt{10}t\over R}\right),
\]

and the weak-coupling Mori kernel is

\[
 K_5(t)=\beta C_F(t),\qquad
 \widehat K_5(z)={9\over20\beta}
 \left({1\over z}+{z\over z^2+40/R^2}\right).
\]

It does not decay and has no white-noise/Ohmic limit.  The rigorous strong
statement is restricted to this Gaussian five-mode block and, more generally,
to a finite pure-point quadratic bath.  Nonlinear homogeneous mixing remains
an open intermediate-time calculation.

## 7. The compact nonhomogeneous tower

Gate 694 supplies discrete stable frequencies and exact \(T^*\)-projected
multiplicities, but not the cubic Lorentzian vertices or KMS force kernels.
At quadratic order a force spectrum can contain only sums and differences of
the discrete mode frequencies.  For a finite pure-point spectral measure
\(\mu\), Wiener's theorem gives

\[
 \lim_{T\to\infty}{1\over T}\int_0^T|\widehat\mu(t)|^2dt
 =\sum_\Omega|\mu(\{\Omega\})|^2.
\]

Thus a nonzero finite pure-point quadratic kernel cannot decay to zero or
become Ohmic.  This is not a theorem about the uncomputed interacting tower.

## 8. Declared external baths and the Kramers regimes

For comparison only, declare an Ohmic Langevin model with a quasi-stationary
left-basin preparation and an absorbing/product boundary,

\[
 dh={p\over M_h}dt,
 \qquad
 dp=-V'(h)dt-\gamma p\,dt
 +\sqrt{2\gamma M_h/\beta}\,dW_t.
\]

The moderate/high-friction spatial-diffusion exponent is

\[
 \kappa_{\rm SD}(\gamma)=
 {\sqrt{\gamma^2+8/R^2}-\gamma\over2},
\]

and its transition-state branch is

\[
 k_{\rm SD}={\kappa_{\rm SD}\over\Omega_b}k_{\rm TST}.
\]

The limit \(\gamma\to0\) approaches TST.  It is **not** the genuine
very-low-friction Kramers rate.  At the barrier,

\[
 I_b={8\over3}\sqrt{M_hB}
 ={\sqrt2\pi^2\over3g_L^2},
\]

and the energy-diffusion asymptotic is

\[
 k_{\rm ED}=\gamma\beta I_b\,k_{\rm TST}
\]

when \(\beta B\gg1\) and \(\gamma\beta I_b\ll1\); it vanishes with
\(\gamma\).  A turnover theory is required between these regimes.  For a
colored bath define \(\widehat\gamma(z)=\widehat K(z)/M_h\).  The
Grote--Hynes spatial-diffusion root and rate satisfy

\[
 \lambda^2+\lambda\widehat\gamma(\lambda)-\Omega_b^2=0,
 \qquad k_{\rm GH}={\lambda\over\Omega_b}k_{\rm TST}.
\]

After the standard cutoff/counterterm renormalization, the ideal Ohmic
influence action also changes the Euclidean Matsubara blocks to include
\(\gamma|\nu_n|\).  One may not multiply Gate 694's undamped determinant by
\(\kappa\) and call the result an exact dissipative quantum rate.  The
symmetric equilibrium ensemble itself has zero net flux.

Gate 694's phrase that weak damping sets \(|\kappa|=\sqrt2/R\) is henceforth
read narrowly as the zero-friction TST limit of the spatial-diffusion saddle
exponent, not the true low-friction escape rate.

## 9. Data required for a derived successor

The Markov/Ohmic Kramers successor registered here requires all of:

1. a Lorentzian constrained Hamiltonian and specified state;
2. the cubic interaction vertices and retarded/noise kernels;
3. an absolutely continuous low-frequency density, in the convention
   \(J(\omega)=(\pi/2)\sum_n c_n^2(m_n\omega_n)^{-1}
   \delta(\omega-\omega_n)\), satisfying
   \(J(\omega)\sim M_h\gamma\omega\);
4. KMS/fluctuation--dissipation and an integrable bath correlation time;
5. a controlled continuum, thermodynamic or weak-coupling kinetic limit taken
   before \(t\to\infty\);
6. closed-time-path BRST/QME consistency;
7. a metastable preparation or absorbing boundary;
8. a recomputed dissipative determinant, turnover and recrossing factor;
9. for an endpoint stationary-phase/Langer ratio, the Gate-705 continuum
   residual normalization; alternatively, a proof that a normalized
   gauge-invariant reactive-flux or diffusion observable cancels it.

Boedeker dynamics is a possible successor only as a leading-logarithmic,
high-temperature weak-coupling plasma limit after hard \(T\) and semihard
\(gT\) modes are integrated out to obtain soft \(g^2T\) dynamics.  Those
hypotheses are not presently established on the fixed compact benchmark.

## 10. Hard kills

- **K1:** restating Gate 694's scalar separatrix as a new result.
- **K2:** counting the three antisymmetric gauge directions as bath modes.
- **K3:** using a globally flat symmetric-slice metric and ignoring Gauss.
- **K4:** calling a discrete five-mode or finite pure-point kernel Ohmic.
- **K5:** claiming recurrence alone forbids nonlinear mixing/correlation decay.
- **K6:** identifying \(\kappa(0)=\Omega_b\) with the true low-friction rate.
- **K7:** omitting FDT, metastable preparation, recrossing or turnover.
- **K8:** multiplying the undamped Gate-694 determinant by a damping exponent.
- **K9:** importing Gate 701's finite density as the Gate-705 continuum measure.
- **K10:** closing `S18-RESLINE`, `S3-LOR` or full `S5-BVOPEN`.
- **K11:** claiming a selected vacuum, bath or physical rate on EXIT N.
- **K12:** allowing an unadjudicated JSON witness to auto-promote the gate.

## 11. Frozen certificate obligations

The Gate-706 executable must, without upstream generated outputs:

1. pin Gate 694, Gate 701 and Gate 705 note/script bytes and prove collision
   freedom;
2. reconstruct the gauged Lorentzian scalar restriction and Gauss map;
3. reconstruct the quotient dimensions and local physical-mode split;
4. derive the exact \(W(c,Y)\) polynomial from a generic traceless-symmetric
   matrix;
5. derive the radial and fivefold shape Hessians and the absence of bilinear
   mixing;
6. verify the mechanical-connection Sylvester equation and the nonflat metric
   coefficient;
7. verify the global \(W(G,d)\), reduced kinetic and Hamiltonian formulas;
8. prove the properness bound and finite-energy compactness inputs;
9. derive the exact scalar microcanonical and canonical directional fluxes;
10. derive zero equilibrium net flux by time-reversal pairing;
11. derive the five-mode quantum commutator and symmetrized spectral supports;
12. derive the classical covariance, Mori kernel and its nondecay;
13. verify the pure-point Wiener mean-square identity on an exact finite
    spectral control;
14. derive the Kramers spatial-diffusion root and its limiting regimes;
15. derive \(I_b\) and distinguish energy diffusion from TST;
16. verify FDT stationarity and a two-\(\gamma\) rate ambiguity;
17. verify that an Ohmic bath changes Matsubara blocks;
18. derive every registered exit from coherent primitive evidence;
19. require the canonical bath-witness path to be absent; its appearance makes
    this frozen gate EXIT X pending a new adjudication;
20. parse one unique canonical payload and verify exact hash/tail/EOF integrity.

Assigned expected outputs, hard-coded zero spectral weight and source-text
needles counted as computations are forbidden.

## 12. Source and dependency scope

Use Gate 694 for the scalar mechanics, negative mode and undamped conditional
determinant; Gate 701 for the homogeneous action/groupoid/Hessian; and Gate 705
for the continuum normalization firewall.  Primary sources are to be used
narrowly: Marsden--Weinstein for regular zero-level strata and Bates--Lerman,
*Pacific Journal of Mathematics* **181** (1997) 201--229,
doi:10.2140/pjm.1997.181.201, for singular reduction under a proper Hamiltonian
group action.  The present (SO(3)) action is proper because the group is
compact.  Sjamaar--Lerman's proper-momentum-map theorem is not applied
globally: at (C=0), arbitrary (P) lies in the zero fibre, so this momentum
map is not proper.  Use Poincare/Liouville
for recurrence; Kubo/Mori/Feynman--Vernon/Ford--Kac--Mazur for response and
generalized Langevin structure; Wiener, *Acta Mathematica* **55** (1930)
117--258, doi:10.1007/BF02546511, for the pure-point mean-square identity;
Kramers, Langer, Chandler, Grote--Hynes and Pollak--Grabert--Haenggi for the
distinct rate regimes; and Boedeker plus Arnold--Son--Yaffe only for the hot
weak-coupling plasma successor.  None of these sources supplies the missing
metric-bundle bath or normalization.

## 13. Frozen payload and canon contract

The canonical payload must record at least:

```text
gate, exit, scope, exact_gauged_mechanics, quotient_coordinate,
orientation_sheets, scalar_barrier, physical_mode_split, radial_eigenvalue,
shape_eigenvalue, exact_crossing_flux, equilibrium_net_flux,
quadratic_internal_bath, internal_spectral_type, ohmic_component,
nonlinear_mixing_classified, external_gamma_derived, Kramers_regimes,
dissipative_determinant_recomputed, physical_rate_derived,
Gate694_precision, Gate705_normalization_closed, S18_RESLINE_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, bath_or_rate, new_row
```

On EXIT N add `S24-SPHRATE [NO-GO/CLASS]`.  Record the exact constrained flow,
crossing observables and quadratic pure-point obstruction.  Keep nonlinear
mixing, the external bath, physical rate and normalization open.  Preserve the
Gate-704 compact equilibrium benchmark and make no Gate-695 correction.

## 14. Acceptance criterion

EXIT A requires every item in Section 9 and either a separately adjudicated
physical endpoint normalization or a regulated normalized observable for
which its cancellation is proved.  EXIT C requires a fully declared external
bath and reports a family, not a prediction.  EXIT N requires the exact
constrained mechanics, scalar-axis fluxes, pure-point obstruction,
Kramers-regime distinction and all firewalls.
EXIT O applies if the constrained reduction or physical split fails.  EXIT X
applies to any certificate, source or scope defect.

## 15. Registration lock

The prefix through this section is frozen before Script 706 is evaluated.  The
script records its exact SHA-256.  Evaluation prose, canonical payload and the
certificate tail are marker-bounded and independently pinned.

## 16. Evaluation record

### 16.1 Dependency and exact-algebra audit

The executable pins, but never imports or executes, Gate 694, Gate 701 and
Gate 705.  Gate 694 supplies the scalar separatrix, the Morse-one window, the
undamped determinant and its conditional Langer expression.  Gate 701 supplies
the static Mat3 action and Hessian, not a global Lorentzian quotient flow.
Gate 705 proves that the continuum comparison map \(T_{\rm match}\) is not
constructed; a normalized reactive-flux route could instead prove cancellation
inside a regulated gauge-invariant state, but no such construction is present.

The certificate reconstructs the infinitesimal \(SO(3)_L\) action, derives the
Gauss condition by varying \(\Omega\), and verifies the exact scalar
restriction without reading an upstream output.  A generic nine-variable
cofactor polynomial proves

\[
 W(C)=\tfrac12\big((\operatorname{tr}G)^2-\operatorname{tr}G^2\big)
      +\operatorname{tr}G-6\det C,
 \qquad G=C^TC.
\]

The horizontal lift, Sylvester inverse, momentum and Legendre transform are
checked on exact rational matrices.  Marsden--Weinstein is used on regular
zero-level strata.  For singular reduction we use Bates--Lerman, *Pacific
Journal of Mathematics* **181** (1997) 201--229,
doi:10.2140/pjm.1997.181.201: the Hamiltonian (SO(3)) action is proper because
(SO(3)) is compact.  We do not apply Sjamaar--Lerman's proper-momentum-map
theorem globally, because the present momentum map is not proper: (C=0) and
arbitrary (P) lie in its zero fibre.  None of these reduction theorems
supplies a stochastic bath.

### 16.2 Local normal form and closed-flow scope

Direct symbolic expansion of a generic traceless-symmetric \(Y\) reproduces
the registered \(W(q,Y)\), the radial eigenvalue \(-2/R^2\), five shape
eigenvalues \(10/R^2\), and the absence of an \(h y_A\) bilinear.  The
mechanical-connection equation and its nonflat horizontal coefficient are
verified independently.  The negative homoclinic's two \(c=0\) crossings stay
outside any claimed global polar transport.

The optimal properness constant follows from the exact factorization at
\(p^{1/3}=3/2\).  Liouville measure and Poincare recurrence apply almost
everywhere on compact invariant sublevels.  This forbids replacing the exact
invertible flow by an absorbing semigroup, but recurrence alone does not
exclude mixing or decay of a nonlinear ensemble correlation.

### 16.3 Scalar crossing observables

The positive delta root contributes unit Jacobian, giving
\(\Phi_+(E)=\Theta(E-B)/(2\pi\hbar)\).  Half-orbit symmetry gives
\(\rho_R=T/(4\pi\hbar)\), hence \(2/T\).  The half-Gaussian canonical integral
gives \(F_+=e^{-\beta B}/(2\pi\beta\hbar)\).  Exact momentum reversal makes the
net equilibrium flux zero and the two directional fluxes equal.  These are
crossing observables, not a selected arrow of time.

Chandler, doi:10.1063/1.436049, motivates a reactive-flux plateau diagnostic;
such a plateau is not computed for the nonlinear six-dimensional quotient in
this gate.

### 16.4 Five-mode response and pure-point boundary

Thermal geometric-series moments and oscillator ladder algebra derive, rather
than assign, the corrected \(F_h\) commutator and symmetrized correlator.  The
retarded atoms lie only at \(\pm2\sqrt{10}/R\); the symmetrized correlator adds
a zero atom at finite temperature.  Wick contraction independently yields
\(9[1+\cos(2\sqrt{10}t/R)]/(20\beta^2)\), and exact Laplace algebra gives the
registered Mori kernel.

Kubo, doi:10.1143/JPSJ.12.570, and Mori, doi:10.1143/PTP.33.423, support the
linear-response and generalized Langevin framework.  Feynman--Vernon,
doi:10.1016/0003-4916(63)90068-X, is invoked only after a contour, initial state
and normalization are specified; here the influence functional comes from a
finite closed system.  Ford--Kac--Mazur, doi:10.1063/1.1704304, locates genuine
Markov damping in an infinite-chain limit, not in five oscillators.  Wiener's
theorem, doi:10.1007/BF02546511, supplies the general pure-point mean-square
identity.  The executable also reconstructs that identity in a finite exact
Fourier control.

### 16.5 Kramers regimes and declared-bath firewall

Kramers, doi:10.1016/S0031-8914(40)90098-2, distinguishes energy diffusion
from spatial diffusion.  Exact quadratic-extension algebra derives the
spatial-diffusion root, while the separatrix action makes the energy-diffusion
branch vanish with \(\gamma\).  Langer,
doi:10.1016/0003-4916(69)90153-5, Grote--Hynes,
doi:10.1063/1.441634, and Pollak--Grabert--Haenggi,
doi:10.1063/1.456837, are kept in their distinct spatial-diffusion and turnover
roles.  FDT is checked directly from the Kramers Fokker--Planck residual.  Two
different \(\gamma\) values leave the static Hessian fixed but change the
rate exponent, and the ideal Ohmic influence term changes nonzero Matsubara
blocks.

No committed datum supplies an external bath; there is no absolutely
continuous low-frequency spectrum, and no dissipative determinant has been
recomputed.  No FDT bath, metastable preparation, recrossing plateau or
normalized rate observable is constructed.  Hence the undamped determinant
cannot be converted to a quantum rate by multiplying it by one exponent.

### 16.6 Hot-plasma successor and firewalls

Boedeker, doi:10.1016/S0370-2693(98)00279-2, and
Arnold--Son--Yaffe, doi:10.1103/PhysRevD.59.105020, derive a leading
logarithmic Langevin theory only after the hard T and gT scales of a hot
weak-coupling plasma are integrated out, leaving soft g^2T dynamics.  Those
hypotheses are not proved for this compact benchmark.  There is no selected
vacuum, no physical rate, no continuum residual normalization, no closure of
`S18-RESLINE`, `S3-LOR` or full `S5-BVOPEN`, and no Gate-695 correction.

### 16.7 Derived verdict

The evidence therefore reaches **EXIT N**: exact constrained homogeneous
mechanics, exact scalar-axis crossing fluxes and an exact Gaussian pure-point
no-Markov classification, with nonlinear mixing and every physical-rate input
left open.  The result is stronger than a purely static obstruction but is not
an irreversible transition theorem.

### 16.8 Canonical payload

```json
{"Gate694_precision":"kappa(0)=Omega_b is the spatial-diffusion/TST limit, not the true low-friction escape rate","Gate704_benchmark_preserved":true,"Gate705_normalization_closed":false,"Kramers_regimes":["transition-state/spatial diffusion","energy diffusion","turnover required"],"S18_RESLINE_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"bath_or_rate":false,"dissipative_determinant_recomputed":false,"equilibrium_net_flux":0,"exact_crossing_flux":{"canonical":"exp(-beta*B)/(2*pi*beta*hbar)","meaning":"directional crossing observable, not irreversible decay","microcanonical":"Theta(E-B)/(2*pi*hbar)"},"exact_gauged_mechanics":true,"exit":"N","external_gamma_derived":false,"gate":706,"gate695_correction":false,"internal_spectral_type":"finite pure point: retarded +/-2*sqrt(10)/R; symmetrized also 0 at finite temperature","negative_homoclinic_chart":"principal only between c=0 stabilizer-jump crossings","new_row":"S24-SPHRATE [NO-GO/CLASS]","nonlinear_mixing_classified":false,"normalized_reactive_flux_route":"open; may cancel overall normalization if a regulated gauge-invariant state is constructed","ohmic_component":false,"orientation_sheets":"d=+/-sqrt(det G), joined at det G=0","physical_mode_split":{"gauge_removed":3,"reaction":1,"shape":5},"physical_rate_derived":false,"quadratic_internal_bath":"five stable h*y^2 oscillators only","quotient_coordinate":"G=C^T C with orientation sign d=det C","radial_eigenvalue":"-2/R^2","scalar_barrier":{"B":"pi^2/(8*g_L^2*R)","M_h":"pi^2*R/(4*g_L^2)","Omega_b":"sqrt(2)/R","omega_0":"2/R"},"scope":"closed finite homogeneous Lorentzian mechanics, scalar-axis flux, and quadratic bath boundary","selected_vacuum":false,"shape_eigenvalue":"10/R^2 (multiplicity 5)"}
```

### 16.9 Mutation and integrity audit

The executable rejects duplicate JSON keys, any payload change, a changed
prefix, a changed dependency, an unadjudicated bath witness, a missing FDT
input, a global-polar claim across \(c=0\), or any physical-rate promotion.
The evaluation proof and the complete tail through EOF are separately pinned.

### 16.10 Certificate record

- registration-prefix SHA-256: `b52e09091366c7026224c8a611698f196f8e013145968b355a6a2b5985560a4b`;
- evaluation-proof SHA-256: `18fc53290e3f53d9f5c6e2378b722d79ec132f266b4efd9f2246b115b5c1edf9`;
- script SHA-256: `36ac55dce9289270a0ffc9286f28510a836ed595c61023fac91ceaebbd9769cf`;
- payload SHA-256: `1d72981dd1efc5d481080821d31702a70f2217528f32cdbfc93c682bc2d54fd6`;
- common semantic ID: `sc706-1d72981dd1efc5d48108`;
- certificate totals: **32/32 computed/static + 13/13 sourced/written assertions**;
- final registered verdict:
  **EXIT N -- CLOSED FLOW / PURE-POINT NO-MARKOV CLASSIFICATION**.
