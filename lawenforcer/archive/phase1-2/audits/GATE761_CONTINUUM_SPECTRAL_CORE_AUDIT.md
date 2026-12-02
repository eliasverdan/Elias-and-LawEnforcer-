# Gate 761 continuum spectral-core audit

**Date:** 2026-08-31  
**Scope:** exact long-edge continuum core with constant diagonal fermion bulk
masses and no short/long fermion source mixing  
**Dependencies:** Gate 758 gauge projectors and Gate 759 long-edge Spin(5)
spinor projectors  
**Prototype:** `audits/GATE761_CONTINUUM_SPECTRAL_CORE_PROTOTYPE.py`  
**Status:** **CORE DERIVED AND NUMERICALLY VERIFIED; THE UNCOUPLED CORE HAS AN
UNBROKEN GLOBAL MINIMUM, WHILE THE FULL FLAVOUR-BRIDGE DETERMINANT REMAINS
UNDEFINED**

## Executive result

The exact continuum transfer problem can be solved in the deliberately
uncoupled limit.  It gives two compact, ultraviolet-stable Euclidean
determinant ratios:

\[
 {\rho_g(q,\theta)\over\rho_g(q,0)}=
 {\det[1-e^{-2q}R_LR_J(\theta)]
  \over
  \det[1-e^{-2q}R_LR_J(0)]}
\]

for the massless `Spin(5) x U(1)_X` gauge block, and

\[
 {\bar\rho_f(q,\theta;\mu)\over\bar\rho_f(q,0;\mu)}
 =
 {q^2h_\kappa^2+e^{-2\kappa}\cos^2(\theta/2)
  \over
  q^2h_\kappa^2+e^{-2\kappa}},
\quad
 h_\kappa={1-e^{-2\kappa}\over2\kappa},
\quad \kappa=\sqrt{q^2+\mu^2}
\]

for one of the two identical principal blocks of a Spin(5) spinor, where
`q=p_E L` and `mu=ML`.  The full spinor-4 log determinant is twice the
second expression.

The important result is a sign theorem, not a benchmark accident.

- The gauge log ratio is nonnegative because it is a product over principal
  angles between the two Neumann subspaces.
- The opposite-projector fermion log ratio is nonpositive for every real
  diagonal bulk mass.
- Gauge fields enter the one-loop potential with a positive sign and
  fermions with a negative sign.

Consequently every retained sector gives

\[
 V(\theta)-V(0)\geq0.
\]

The uncoupled core has a global minimum at `theta=0` and does **not** break
`SU(2)_L x U(1)_Y`.  This remains true for any constant diagonal `Q_i,L_i`
bulk masses and for any nonsingular canonical hypercharge embedding angle.
Changing the diagonal masses cannot repair it.

This is not yet a no-go for the full Gate-759 EFT.  The omitted junction
mixings couple the high chiral source propagators to the long-edge response
and change the fermion spectral function by a matrix Schur complement.  That
term can change the Wilson harmonics and their sign.  It is also exactly the
free flavour bridge that Gate 759 did not derive.  Thus electroweak breaking,
if it exists, is forced onto the presently unmatched sector.

## 1. Frozen long-edge projectors

Work in units `L=1` until the final potential is restored.  Colour is
holonomy-neutral and supplies only a multiplicity for `Q`; it cancels from
the pure gauge determinant ratio.

### 1.1 Gauge field space

For the electroweak gauge block use the canonical real field space

\[
 {cal A}=\mathfrak{so}(5)_{\rm ad}\oplus\mathbb R_X,
 \qquad \dim{\cal A}=11.
\]

At the shared junction the Neumann subspace has dimension four,

\[
 N_J(0)=\mathfrak{su}(2)_L\oplus
 \operatorname{span}\{n_Y\},
 \qquad
 n_Y=\cos\beta_Y T_R^3+\sin\beta_Y X.
\]

At the far boundary it has dimension seven,

\[
 N_L=\mathfrak{so}(4)\oplus\mathbb R_X.
\]

The orthogonal complements are the Dirichlet subspaces.  The angle `beta_Y`
is not an extra phenomenological choice invented here.  It exposes an
existing Gate-758 datum: after canonical normalization, the abstract
embedding `Y=T_R^3+X` depends on the relative `Spin(5)` and `U(1)_X` bulk
kinetic normalizations (and on generator normalization).  In the simple
prefactor convention,

\[
 n_Y\ \propto\ {1\over g_{H5,5}}T_R^3
              +{1\over g_{H5,X}}X.
\]

Gate 758 leaves these couplings independent, so it does not select a unique
numerical `beta_Y`.  The structural sign and residual-symmetry results below
do not depend on its value.  The prototype uses `beta_Y=pi/4` only for its
printed root and convergence card.

Choose the neutral Higgs direction `T^{45}` and define

\[
 U(\theta)=e^{\theta T^{45}},\qquad
 P_J(\theta)=\operatorname{Ad}_{U(\theta)}P_J(0)
              \operatorname{Ad}_{U(\theta)}^{-1}.
\]

Here `P` is the orthogonal Neumann projector.  Gauging the constant `A_5`
out of the bulk and rotating one endpoint gives precisely this domain.

### 1.2 Fermion field space

Let `S_4` be Spin(4) chirality on the spinor,

\[
 \mathbf4\downarrow_{Spin(4)}=(\mathbf2,\mathbf1)_{S_4=+1}
 \oplus(\mathbf1,\mathbf2)_{S_4=-1}.
\]

With four-dimensional chirality `gamma^5`, the Gate-759 junction keeps
`gamma^5 S_4=+1`, while the far endpoint keeps the opposite eigenspace.
After moving the Wilson line into the junction projector,

\[
 S_J(\theta)=U_s(\theta)S_4U_s(\theta)^\dagger,
 \qquad
 U_s(\theta)=\exp\!\left({\theta\over2}\Gamma_4\Gamma_5\right).
\]

The bulk mass is a real constant on each family eigenchannel.  Gauge
invariance makes it proportional to the Spin(5) identity.  The six values
`M_{Q_i},M_{L_i}` may be different, but there is no family mixing in this
core.

## 2. Gauge transfer and reflection determinant

At Euclidean momentum `p_E`, each massless canonical gauge component obeys

\[
 (-\partial_y^2+p_E^2)f=0.
\]

The Cauchy transfer matrix is

\[
 \begin{pmatrix}f(L)\\ f'(L)\end{pmatrix}
 =
 \begin{pmatrix}
 \cosh q&L\,\sinh q/q\\
 (q/L)\sinh q&\cosh q
 \end{pmatrix}
 \begin{pmatrix}f(0)\\ f'(0)\end{pmatrix},
 \qquad q=p_EL.
\]

For a pure orthogonal Neumann/Dirichlet split define the reflection
involution

\[
 R=2P_N-1.
\]

After removing holonomy-independent endpoint and growing-exponential
factors, one round trip gives

\[
 \rho_g(q,\theta)=
 \det\!\left[1-e^{-2q}R_LR_J(\theta)\right].
\]

This form is exact for the separated long-edge projectors and is much more
stable numerically than subtracting two determinants built from `sinh q` and
`cosh q`.  It also makes exponential ultraviolet convergence manifest.

### 2.1 Principal-angle sign theorem

`N_J` has dimension four, `N_L` has dimension seven, and at `theta=0`

\[
 N_J(0)\subset N_L.
\]

For general `theta`, let `alpha_i`, `i=1,...,4`, be the principal angles
between these subspaces.  The product of reflections has three fixed `-1`
eigenvalues and four conjugate pairs

\[
 e^{\pm2i\alpha_i}.
\]

Writing `a=e^{-2q}` gives

\[
 \log{\rho_g(q,\theta)\over\rho_g(q,0)}
 =\sum_{i=1}^4
 \log{1-2a\cos(2\alpha_i)+a^2\over(1-a)^2}
 \geq0.
\]

The three fixed `-1` factors cancel.  The inequality follows from
`cos(2 alpha_i)<=1`.  It holds for every Euclidean momentum and every
canonical hypercharge angle.

### 2.2 Residual symmetry and gauge KK roots

Massless vectors are the intersection \(N_J(\theta)\cap N_L\).  The
prototype finds

\[
 \begin{array}{c|c|c}
 \theta&\dim(N_J\cap N_L)&\text{including colour}\\ \hline
 0&4&12\\
 0.70&1&9\\
 \pi&4&12.
 \end{array}
\]

Thus the generic neutral holonomy has exactly the intended
`SU(3)_c x U(1)_em` continuous residual algebra.  The enhanced endpoint at
`theta=pi` is a conjugate embedding; it does not invalidate the generic
count.

If `e^{i phi_j}` is an eigenvalue of `R_LR_J`, the positive KK roots follow
from

\[
 e^{2imL}e^{i\phi_j}=1.
\]

At zero holonomy the calculation returns exactly three mixed towers with

\[
 mL={\pi\over2}+n\pi
\]

and eight same-type towers whose first positive root is `pi`; four of the
latter also possess the physical Neumann--Neumann zero modes.  At
`theta=0.70`, `beta_Y=pi/4`, the first positive root on each reflection
branch is

\[
 (0.472968,0.472968,0.591864,
  1.570796,1.570796,1.570796,
  2.549729,2.668624,2.668624,\pi,\pi).
\]

These values are continuum roots, not a lattice or KK-truncation result.

## 3. Exact Spin(5)-spinor determinant

For one bulk eigenmass `M`, choose the first-order convention

\[
 (\partial_y+M)f_L=m f_R,
 \qquad(-\partial_y+M)f_R=m f_L.
\]

At the junction the opposite-projector domain becomes

\[
 P_+(\theta)f_L(0)=0,
 \qquad
 P_-(\theta)(\partial_y+M)f_L(0)=0,
\]

while at the far endpoint

\[
 P_-f_L(L)=0,
 \qquad
 P_+(\partial_y+M)f_L(L)=0.
\]

For Euclidean `q=p_E L`, `mu=ML` and
`kappa=sqrt(q^2+mu^2)`, define

\[
 c=\cosh\kappa,\qquad h={\sinh\kappa\over\kappa}.
\]

The boundary matrix for one two-component principal block can be written,
up to fixed basis phases, as

\[
 {\mathbb M}_f=
 \begin{pmatrix}
 (c-\mu h)\cos(\theta/2)&
 ih\sin(\theta/2)\\
 iq^2h\sin(\theta/2)&
 (c+\mu h)\cos(\theta/2)
 \end{pmatrix}.
\]

Using `c^2-kappa^2 h^2=1`, its determinant collapses to

\[
 \rho_{f,\rm red}(q,\theta;\mu)
 =\cos^2(\theta/2)+q^2
   \left({\sinh\kappa\over\kappa}\right)^2.
\]

The spinor-4 contains two identical blocks.  Removing the common `e^{2kappa}`
growth gives the stable expression quoted in the executive result,

\[
 \bar\rho_{f,\rm red}
 =e^{-2\kappa}\cos^2(\theta/2)
  +q^2\left({1-e^{-2\kappa}\over2\kappa}\right)^2.
\]

It immediately proves

\[
 \log{\rho_f(q,\theta;\mu)\over\rho_f(q,0;\mu)}\leq0
\]

for every real `mu`, with equality only at the periodic unbroken points.

### 3.1 Minkowski roots and the quasi-zero mode

Analytic continuation gives the reduced spectral equation

\[
 \rho_{f,\rm red}^{M}(\widehat m,\theta;\mu)
 =\cos^2(\theta/2)-\widehat m^2{\cal S}^2=0,
 \qquad \widehat m=mL,
\]

where

\[
 {\cal S}=\begin{cases}
 \sinh\sqrt{\mu^2-\widehat m^2}/
       \sqrt{\mu^2-\widehat m^2},&\widehat m<|\mu|,\\[2mm]
 \sin\sqrt{\widehat m^2-\mu^2}/
       \sqrt{\widehat m^2-\mu^2},&\widehat m>|\mu|.
 \end{cases}
\]

For `mu=0`,

\[
 \widehat m=\left(n+\frac12\right)\pi\pm{\theta\over2}.
\]

The numerical roots at `theta=0.70` agree with this formula to the displayed
machine precision:

\[
 (1.220796326795,1.920796326795,
  4.362388980385,5.062388980385,
  7.503981633974,8.203981633974).
\]

For `mu=0.8`, the first six roots become

\[
 (0.997264756976,2.222264914219,
  4.392586351472,5.156613270871,
  7.531407194607,8.255508537420).
\]

At `theta=0` and large `|mu|`, the lowest equation gives

\[
 \widehat m_{\rm qz}\simeq{|\mu|\over\sinh|\mu|}
 \simeq2|\mu|e^{-|\mu|}.
\]

For `|mu|=8`, the exact numerical result is

\[
 \widehat m_{\rm qz}=0.0053674111068,
\]

only `1.58 x 10^{-6}` fractionally above the displayed asymptotic value.
This independently reproduces Gate 759's warning: unrestricted diagonal
bulk masses do not provide a uniform mediator gap.

## 4. Finite one-loop Wilson potential

With one gauge-plus-ghost block and 5D Dirac spinors, the dimensionless
uncoupled potential is

\[
 L^4\Delta V(\theta)=
 {1\over8\pi^2}\int_0^\infty dq\,q^3
 \left\{
 {3\over2}\log{\rho_g(\theta)\over\rho_g(0)}
 -2\sum_f d_f\log{\rho_f(\theta;\mu_f)\over
                         \rho_f(0;\mu_f)}
 \right\}.
\]

Here `d_f=3` for each coloured `Q_i`, `d_f=1` for each `L_i`, and the full
spinor log already includes the two identical principal blocks.  The
standard `3/2` is the combined gauge/Goldstone/ghost physical multiplicity;
`-2` is the four-dimensional Dirac determinant multiplicity of each KK
tower.

Both terms in braces are pointwise nonnegative.  Therefore

\[
 \boxed{\Delta V(\theta)\geq0\quad\text{for every constant diagonal
 bulk-mass card}.}
\]

The uncoupled diagonal theory has no electroweak-breaking Hosotani vacuum.
This conclusion is stronger than the particular numerical card.

### 4.1 Numerical convergence check

For the unfitted self-test card

\[
 \beta_Y={\pi\over4},\qquad
 \mu_Q=(0.3,0.6,0.9),\qquad
 \mu_L=(0.2,0.5,0.8),
\]

at `theta=1.1`, Gauss--Legendre integration gives

\[
\begin{array}{c|c}
(q_{\max},\text{order per panel})&L^4\Delta V\\ \hline
(8,80)&0.2534245286955\\
(12,120)&0.2534504857394\\
(16,160)&0.2534505135511.
\end{array}
\]

The last two values differ by `2.78 x 10^{-8}`.  At the representative
angle, the gauge and fermion pieces are separately positive,

\[
 L^4\Delta V_g=0.04242067597,
 \qquad
 L^4\Delta V_f=0.21102983681.
\]

A 33-point scan over `0<=theta<=pi` has its minimum at

\[
 \theta_*=0,\qquad L^4\Delta V(\theta_*)=0,
\]

and gives `L^4 Delta V(pi)=0.83683258394`.

The determinant ratios are exactly even and `2pi` periodic within the
printed numerical precision.  At `q=12`, the tested log ratios have already
fallen to

\[
 \log{\rho_g(0.70)\over\rho_g(0)}=1.10\times10^{-10},
 \qquad
 \log{\rho_f(0.70;0.6)\over\rho_f(0;0.6)}
 =-3.45\times10^{-11}.
\]

This verifies the expected nonlocal exponential convergence without a KK
cutoff.

## 5. What is missing from the full coupled theory

The core calculation is exact within its scope, but it is not the Gate-761
phenomenology evaluator.  The following omissions are material.

### 5.1 Fermion flavour/source bridge

With high-edge chiral boundary sources and long mediators, the boundary
inverse propagator has the schematic block form

\[
 {\mathbb M}_{\rm full}(p,\theta)=
 \begin{pmatrix}
 K_h(p)&\Lambda(p)\\
 \Lambda^\dagger(p)&K_l(p,\theta)
 \end{pmatrix}.
\]

Its determinant contains

\[
 \det K_h\,
 \det\!\left[K_l(p,\theta)
 -\Lambda^\dagger K_h^{-1}(p)\Lambda\right].
\]

The second factor is not the product of the uncoupled determinants.  It
depends on all six complex bridge matrices

\[
 (\lambda_q,\lambda_u,\lambda_d,
   \lambda_\ell,\lambda_e,\lambda_N),
\]

the high-edge bulk masses and kinetic matrices, and the long family kinetic
and mass matrices.  It can change the sign and harmonic content of the
fermion Wilson response.  It must be computed in the complete family,
chirality, Spin(5), colour and Nambu spaces; diagonalizing different matrices
independently before forming the Schur complement is not valid.

The uncoupled sign theorem therefore says something precise: any viable
electroweak breaking must be generated by this matched source/bridge sector
or by another omitted allowed operator.  It cannot be obtained merely by
scanning diagonal `M_Q,M_L`.

### 5.2 Neutral Majorana block

The `N^c` sector requires Nambu doubling or an equivalent Pfaffian
construction, the selected Real/charge-conjugating boundary domain, the
complex symmetric `M_R`, regulator phases and the eta branch.  Gate 759 did
not select these data.  Inserting eigenvalues of an arbitrary Majorana
matrix into the Dirac formula above would be incorrect.

### 5.3 Gauge junction response

The full two-edge graph adds:

- the short-edge Standard-Model Dirichlet-to-Neumann response;
- the three junction gauge kinetic coefficients and possible abelian kinetic
  mixing;
- the independent canonical `Spin(5)`/`X` kinetic ratio that fixes
  `beta_Y`; and
- endpoint `F_{mu5}^2` terms needed for the physical Higgs kinetic matrix.

These turn `R_J` into a momentum-dependent matrix response.  The contractive
transfer form remains the right framework, but the pure involution used here
is only its bare long-edge limit.

### 5.4 RG, cutoff and observables

All coefficients must be run to one matching scale; pole roots must then be
computed from the coupled continued determinant.  Electroweak precision,
fermion vertices, flavour observables and the physical Higgs mass require
the corresponding residues and the canonical Wilson-angle kinetic matrix,
not just the vacuum functional.

Finally, this long-edge calculation contains no `w` dependence.  It verifies
nonlocal ultraviolet convergence but does not by itself re-prove the full
positive-power-`w` firewall.  That test requires the short-edge response and
the complete coupled fermion Schur complement uniformly over its parameter
domain.

## 6. Decision

The continuum spectral machinery is feasible and the separated-projector
core is now explicit.  It passes its internal tests:

- correct Gate-758 zero-mode and mixed-tower counts;
- correct generic electromagnetic residual algebra;
- exact Gate-759 massless spinor roots;
- explicit large-mass quasi-zero reproduction;
- even, periodic, exponentially convergent Euclidean determinant ratios;
  and
- stable continuum integration without a KK truncation.

It also returns a negative dynamical fact:

\[
 \boxed{\text{the uncoupled constant-diagonal core cannot trigger
 electroweak breaking}.}
\]

The full feasibility scan remains `NOT-EVALUABLE` until the junction
flavour/source matrices, high-edge propagators, Majorana domain, kinetic
responses and RG matching are inserted.  Because those are independent
matched data rather than small corrections, the present potential must not
be presented as the phenomenology of the complete Gate-758--760 EFT.

## Machine-readable summary

~~~json
{"decision":{"continuum_core_derived":true,"core_self_test":"PASS","full_gate761_evaluator":false,"uncoupled_EWSB":false},"determinants":{"fermion_reduced_stable":"[q^2*((1-exp(-2*kappa))/(2*kappa))^2+exp(-2*kappa)*cos(theta/2)^2]/[q^2*((1-exp(-2*kappa))/(2*kappa))^2+exp(-2*kappa)]","fermion_sign":"log_ratio<=0","gauge":"det[I-exp(-2q) R_L R_J(theta)]/det[I-exp(-2q) R_L R_J(0)]","gauge_sign":"log_ratio>=0"},"missing":{"canonical_hypercharge_angle":true,"full_flavour_bridge_schur_complement":true,"high_edge_source_propagators":true,"junction_and_endpoint_kinetics":true,"majorana_nambu_eta_domain":true,"rg_matched_coefficients":true},"numerics":{"generic_residual_EW_X_dimension":1,"q12_to_q16_potential_difference":2.78117756047358e-8,"quasi_zero_mu8":0.005367411106802316,"theta0_EW_X_zero_modes":4,"theta_grid_minimum":0.0},"scope":{"L":1,"constant_diagonal_bulk_masses":true,"fit_performed":false,"junction_source_mixing":false}}
~~~
