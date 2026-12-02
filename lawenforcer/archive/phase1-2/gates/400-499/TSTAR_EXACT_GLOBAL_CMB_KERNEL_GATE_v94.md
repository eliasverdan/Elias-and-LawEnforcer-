# Exact global \(T^*\) scalar/CMB-kernel gate (v94)

**Date:** 2026-08-04  
**Geometry certificate:** `scripts/439_tstar_exact_scalar_kernel.py` — **26/26 PASS**  
**Conditional covariance certificate:** `scripts/440_tstar_conditional_cmb_covariance.py` — **25/25 PASS**

## 1. Executive verdict

Assume, as a separate global-topology postulate, that the cosmological Cauchy
space is the round spherical quotient

\[
\Sigma_{\mathrm{cosm}}=S^3_R/T^*.
\]

Then the following are now exact and coefficient-free:

- the full neutral scalar Laplacian spectrum and multiplicities;
- every finite-level invariant projector;
- the normalized and physical-volume addition kernels;
- the scalar Weyl counting law;
- the complete Clifford-translation length census, systole and injectivity
  radius;
- the spherical matched-circle intersection formula.

The first nonconstant neutral scalar level is

\[
\boxed{
n=6,
\qquad
\lambda_6=\frac{48}{R^2},
\qquad
d_6=7.}
\]

This is the scalar CMB tower.  The earlier script-210 Dirac/Schur tower is a
different operator and must not be used for scalar CMB multiplicities.

The physical CMB covariance is **not** fixed by topology alone.  It still
requires a consistent closed-universe background, \(R\) or \(\Omega_K\),
\(\chi_*/R\), primordial state data, transfer functions, orientation and the
instrumental likelihood.  Moreover, beginning at \(n=12\), homogeneity permits
a nontrivial positive covariance matrix on the invariant multiplicity space.
The simple image-kernel covariance is therefore conditional on a
**cover-isotropic descendant-state rule**.

The exact verdicts are:

| Object | Verdict |
|---|---|
| Neutral scalar spectrum, projectors and addition kernel | **DERIVED** |
| Finite response/covariance and Gaussian-likelihood algebra | **DERIVED** |
| Global \(S^3/T^*\) interpretation | **CONDITIONAL** on the global-topology postulate |
| Image-kernel physical covariance | **CONDITIONAL** on the initial-state and transfer assumptions |
| Present topology scale | **OPEN**; not selected by topology |
| Real-data exclusion, detection or anomaly explanation | **OPEN**; not attempted here |

## 2. Scope and dependency diagram

For formulas it is convenient to write the isometric left quotient
\(Q=T^*\backslash S^3_R\); inversion identifies it with the right-quotient
notation used elsewhere.

```mermaid
flowchart LR
    G["T* subset SU(2), order 24"] --> P["exact invariant projectors P_n"]
    P --> S["scalar spectrum and kernel K_n"]
    S --> C["finite spatial covariance"]

    B["global branch: Sigma = S3_R/T*"] --> C
    R["closed-FLRW background: R and chi*/R"] --> T["radiation transfer B_n"]
    I["primordial multiplicity state A_n"] --> C
    T --> L["TT/TE/EE pixel or alm covariance"]
    C --> L
    N["beam, mask and noise"] --> L
    L --> D["data likelihood"]

    S --> X["exact predictions: spatial gap, holonomies, circle geometry"]
    R --> X
```

Only the left-hand geometry chain is derived without new input.  The global
branch and the cosmology/state/instrument chain are explicit conditions.

## 3. Binary-tetrahedral geometry

The binary tetrahedral group is

\[
T^*=\{\pm1,\pm i,\pm j,\pm k\}
\cup
\left\{\frac{\pm1\pm i\pm j\pm k}{2}\right\},
\]

with all 16 sign choices in the second set.  Its element-angle census is

| \(\operatorname{Re}g\) | eigenangle \(\alpha_g=\arccos\operatorname{Re}g\) | count |
|---:|---:|---:|
| \(1\) | \(0\) | 1 |
| \(1/2\) | \(\pi/3\) | 8 |
| \(0\) | \(\pi/2\) | 6 |
| \(-1/2\) | \(2\pi/3\) | 8 |
| \(-1\) | \(\pi\) | 1 |

Left multiplication is a Clifford translation, so its displacement is
independent of the observer:

\[
d_g(x,gx)=R\alpha_g.
\]

Consequently

\[
\operatorname{sys}(Q)=\frac{\pi R}{3},
\qquad
r_{\mathrm{inj}}(Q)=\frac{\pi R}{6}.
\]

The eight shortest elements form four inverse pairs.

## 4. Exact neutral scalar spectrum

The scalar level \(n\) on \(S^3_R\simeq SU(2)\) has

\[
\lambda_n=\frac{n(n+2)}{R^2},
\qquad
\mathcal H_n\simeq V_n\otimes V_n^*,
\qquad
V_n=\operatorname{Sym}^n(\mathbb C^2).
\]

Let

\[
a_n=\dim V_n^{T^*}
=\frac1{24}\sum_{g\in T^*}\chi_n(g),
\qquad
d_n=(n+1)a_n.
\]

The exact Molien series is

\[
\boxed{
H(t)=\sum_{n\ge0}a_nt^n
=\frac{1+t^{12}}{(1-t^6)(1-t^8)}
=\frac{1-t^{24}}
{(1-t^6)(1-t^8)(1-t^{12})}.}
\]

Because \(-1\in T^*\), every odd level vanishes.  The first levels are

| \(n\) | \(a_n\) | quotient degeneracy \(d_n\) | \(\lambda_nR^2\) |
|---:|---:|---:|---:|
| 0 | 1 | 1 | 0 |
| 6 | 1 | 7 | 48 |
| 8 | 1 | 9 | 80 |
| 12 | 2 | 26 | 168 |
| 14 | 1 | 15 | 224 |
| 16 | 1 | 17 | 288 |
| 18 | 2 | 38 | 360 |
| 20 | 2 | 42 | 440 |
| 22 | 1 | 23 | 528 |
| 24 | 3 | 75 | 624 |

The family-character modes \(\chi_1,\chi_2\) in scripts 31–32 are twisted
line-bundle modes.  Ordinary scalar metric/density perturbations use the
untwisted \(q=0\) sector.  Importing the twisted \(n=4\) modes into the CMB
would add a new cosmological field, not refine the neutral scalar calculation.

## 5. Exact projectors and addition kernel

For \(\rho_n=\operatorname{Sym}^n\), define

\[
P_n=\frac1{24}\sum_{g\in T^*}\rho_n(g).
\]

Finite-group closure and unitarity give

\[
P_n^\dagger=P_n,
\qquad
P_n^2=P_n,
\qquad
\operatorname{rank}P_n=a_n.
\]

Let \(v_{nA}\), \(A=1,\ldots,a_n\), be an orthonormal basis of
\(\operatorname{Ran}P_n\).  With normalized quotient measure, the modes are

\[
\psi_{nAr}(u)
=\sqrt{n+1}\,v_{nA}^\dagger\rho_n(u)e_r,
\qquad r=0,\ldots,n.
\]

The normalized-Haar addition kernel has three equivalent forms:

\[
\boxed{
\begin{aligned}
\overline K_n^Q(u,v)
&=\sum_{A,r}\psi_{nAr}(u)\psi_{nAr}(v)^*,\\
&=(n+1)\operatorname{Tr}
\left[P_n\rho_n(uv^{-1})\right],\\
&=\frac{n+1}{24}\sum_{g\in T^*}
\chi_n(guv^{-1}).
\end{aligned}}
\]

It obeys quotient invariance in both arguments, Hermiticity, and

\[
\overline K_n^Q(u,u)=d_n.
\]

The volume is

\[
\operatorname{Vol}(Q)=\frac{2\pi^2R^3}{24}
=\frac{\pi^2R^3}{12}.
\]

For physical Riemannian volume measure the kernel is therefore

\[
\boxed{
K_{n,\mathrm{phys}}^Q([u],[v])
=\frac{n+1}{2\pi^2R^3}
\sum_{g\in T^*}
U_n\!\left(\operatorname{Re}(guv^{-1})\right).}
\]

This is an image **sum**.  The normalized-Haar formula is an image **average**.
Confusing the two creates a factor-of-24 error.  The physical diagonal is
\(d_n/\operatorname{Vol}(Q)\), and the kernels reproduce their eigenspaces.

## 6. Exact Weyl law

For every cutoff \(K\) divisible by 24, the scalar counting function satisfies
the exact polynomial identity

\[
\boxed{
\sum_{n=0}^{K}d_n
=\frac{K^3}{72}+\frac{K^2}{12}+\frac K2+1.}
\]

Hence

\[
N(\lambda)
\sim\frac{R^3}{72}\lambda^{3/2}
=\frac{\operatorname{Vol}(Q)}{6\pi^2}\lambda^{3/2},
\]

exactly matching the geometric scalar Weyl coefficient.  The quotient changes
global/finite spectral data while the short-distance local heat coefficients
are the volume-divided cover coefficients.

## 7. From the spatial projector to a CMB covariance

Let \(Q_n\) be an isometric embedding of the quotient eigenspace into the
covering eigenspace:

\[
Q_n=V_n^{\mathrm{inv}}\otimes I_{n+1},
\qquad
\Pi_n=Q_nQ_n^\dagger=P_n\otimes I_{n+1}.
\]

For an observable response matrix \(B_n\), the most general homogeneous
Gaussian covariance at this level has the form

\[
\boxed{
C=N+\sum_n
B_nQ_n\bigl(A_n\otimes I_{n+1}\bigr)Q_n^\dagger B_n^\dagger,}
\]

where \(A_n\) is a positive Hermitian \(a_n\times a_n\) matrix on the
invariant multiplicity space.  Positivity is immediate.

The cover-isotropic descendant rule sets

\[
A_n=p_n I_{a_n},
\]

and reduces the formula to

\[
C=N+\sum_np_nB_n\Pi_nB_n^\dagger.
\]

Only in this additional state does the physical covariance use one scalar
weight times the canonical addition kernel at every level.  The distinction is
invisible at \(n=6,8\), where \(a_n=1\), but becomes real at
\(n=12\), where \(a_{12}=2\).  Script 440 constructs a non-scalar positive
\(A_{12}\) and proves that it yields a different homogeneous positive
covariance.  Thus the spectral projector is canonical; the primordial state
is not.

For temperature/polarization multipoles one may write

\[
(B_n^X)_{(\ell m),I}
=b_\ell^X\Delta^X_{\ell n}
\Xi^{(n)}_{\ell m,I}(u_o,E_o),
\]

where \(\Delta^X_{\ell n}\) is the closed-universe transfer function,
\(\Xi^{(n)}\) changes from the Wigner basis to the observer basis, and
\(b_\ell^X\) is the beam.  The quotient topology matrix is generally
off-diagonal in \((\ell,m)\).

The quotient is homogeneous, so observer position is not a nuisance on this
single-action branch.  Its orientation relative to the observed sky remains a
nuisance, and the induced sky symmetry is tetrahedral \(A_4\), not the
icosahedral/dodecahedral template.

The absence of spatial \(n=1,\ldots,5\) modes does **not** imply a hard observed
\(\ell<6\) cutoff.  An allowed spatial level \(n\ge6\) projects into several sky
multipoles through its radial transfer.

## 8. Likelihood interface

For any positive covariance \(C\),

\[
-2\log\mathcal L(C\mid d)
=d^TC^{-1}d+\log\det C+N_{\mathrm{pix}}\log(2\pi).
\]

The expected discrimination between two positive models is

\[
D_{\mathrm{KL}}(C_1\Vert C_0)
=\frac12\left[
\operatorname{tr}(C_0^{-1}C_1)-N_{\mathrm{pix}}
+\log\frac{\det C_0}{\det C_1}
\right]\ge0.
\]

Script 440 verifies the mode/projector equivalence, positive semidefiniteness,
noise regularization, Cholesky safety, the covering and missing-level limits,
and equality of the trace/log-determinant and whitened-eigenvalue KL formulas.
Its numerical likelihood uses disclosed synthetic dimensionless inputs and is
only a smoke test.  It contains no asserted one-realization preference and no
real-data conclusion.

## 9. Exact matched-circle geometry

Let \(x=\chi_*/R\) and \(\delta_g=d_g/R\).  In the principal branch
\(0<x<\pi/2\), the observer and image last-scattering spheres intersect when

\[
\delta_g<2x.
\]

Their circle radius \(\beta_g\) on the observer sky obeys

\[
\boxed{
\cos\beta_g
=\frac{\tan(\delta_g/2)}{\tan x}.}
\]

For the shortest holonomies,

\[
\cos\beta_{\min}
=\frac{1}{\sqrt3\tan(\chi_*/R)}.
\]

The flat limit is

\[
\cos\beta_g\longrightarrow
\frac{d_g}{2\chi_*}
=\frac{r_{\mathrm{inj}}}{\chi_*}
\quad\text{for the shortest element}.
\]

There are up to four shortest inverse-pair circle pairs when the intersection
condition holds.  Their relative temperature/polarization phase is not fixed
by the length census alone; it requires the derivative action of each explicit
quaternion on the two tangent-circle frames.

## 10. Correction to the old \(184.2\) Mpc diagnostic

The previous gate transported an obsolete stretch to the diagnostic value
\(R_0=184.2\) Mpc and inserted \(\chi_*\simeq14\) Gpc into a flat circle
formula, obtaining \(89.6^\circ\).  That number is not an exact physical
prediction of the global spherical branch.

Indeed,

\[
\pi R_0\simeq579\ \mathrm{Mpc},
\qquad
\frac{\chi_*}{R_0}\simeq76>\pi.
\]

The pair is outside the principal spherical-shell regime and is not a
self-consistent near-flat closed-CMB background.  At most, the old number is an
algebraic flat diagnostic of the visibility-inequality sign.  A viable global
branch must first supply a closed-FLRW background and a physically consistent
\(\chi_*/R\); only then may the exact spherical kernel and circle formula be
evaluated.

## 11. Input count and predictive content

| Quantity | Status | Input effect |
|---|---|---|
| Group \(T^*\), mode projectors, degeneracies and holonomy angles | **DERIVED** | zero fitted inputs |
| Global branch \(\Sigma=S^3_R/T^*\) | **DECLARED structural input** | one topology choice |
| Present \(R\) or \(\Omega_K\) | **CONTINUOUS background input** | one scale; topology does not fix it |
| \(\chi_*/R\) | **DERIVED only after background/recombination inputs** | not supplied by topology |
| Primordial multiplicity covariance \(A_n\) | **STATE INPUT** | one weight per level under cover isotropy; a positive \(a_n\times a_n\) matrix in general |
| \(T/E\) transfer functions | **COSMOLOGY INPUT/CALCULATION** | required for observable multipoles |
| Sky orientation | **NUISANCE INPUT** | three rotational coordinates before marginalization |
| Beam, mask and noise | **MEASURED/INSTRUMENT INPUTS** | required for a data likelihood |

Completing the geometry reduces no continuous scale input.  It turns a vague
topology claim into a sharply falsifiable conditional template.  Once the
background and state are supplied, the predictions include:

- the exact sparse low spatial spectrum and degeneracy sequence;
- tetrahedral, generally off-diagonal multipole covariance;
- a fixed holonomy-length census and circle multiplicities;
- exact circle radii as functions of the single dimensionless shell radius
  \(\chi_*/R\);
- the high-frequency \(1/24\)-volume Weyl asymptotics.

It does not by itself predict the topology scale, a low-\(\ell\) suppression
amplitude, the cosmological constant, or detection significance.

## 12. Robustness and open extensions

The spectrum and projector are invariant under basis changes and quotient
orientation conventions.  The image-average/image-sum distinction fixes the
normalization exactly.  Radiative evolution and recombination do not alter the
spatial projector, but they do alter \(A_n\) and \(B_n\); the state/transfer
separation must be preserved in any fit.

This gate covers neutral scalar perturbations.  Vector and tensor quotient
projectors, lensing, reionization, polarization transport, tangent-frame circle
phases and a real mask/noise likelihood remain **OPEN** calculations.  None can
be replaced by the scalar Dirac/Schur spectrum or a generic
“dodecahedral-style” template.

## 13. What has and has not been derived

**Derived:**

- exact order, angle census, systole and injectivity radius of \(T^*\);
- neutral scalar Molien series, eigenvalues and all multiplicities;
- canonical invariant projectors and addition kernels in both normalization
  conventions;
- exact scalar counting polynomial and Weyl law;
- positive finite covariance/likelihood interface for supplied state and
  response matrices;
- exact spherical circle intersection formula and its flat limit;
- the no-go against treating the old \(89.6^\circ\) diagnostic as an exact
  global-model prediction.

**Not derived:**

- that the universe has global \(S^3/T^*\) topology;
- \(R\), \(\Omega_K\), \(\chi_*/R\), or the CC magnitude;
- the primordial multiplicity-space state;
- closed-universe radiation transfer functions;
- a real TT/TE/EE/BB likelihood or observational verdict;
- vector/tensor kernels and circle-profile phases.

## 14. Next highest-leverage calculation

The immediate next project is a **background-consistent closed-universe
transfer implementation**:

1. choose a declared closed-FLRW parameter point satisfying the programme's
   current background constraints;
2. compute \(\chi_*/R\) and the discrete transfer functions
   \(\Delta^{T,E}_{\ell n}\);
3. insert the exact \(T^*\) projectors, retaining the full \(A_n\) state freedom
   from \(n=12\);
4. build and orientation-marginalize the TT/TE/EE covariance with a real
   beam/mask/noise model;
5. compare the cover-isotropic state with the general homogeneous state before
   drawing any exclusion.

This calculation will determine whether the global branch has observable
content compatible with the curvature background.  Another flat-radius
estimate will not.

## 15. Proposed propagation list — not executed

After author approval, propagate the certified result to:

1. `LARGE_SCALE_TOPOLOGY_TRANSPORT_GATE_v94.md`, replacing the “exact kernel
   open” item and downgrading the \(89.6^\circ\) number to an inconsistent flat
   diagnostic;
2. every cosmological-topology section that imports script 210 or twisted
   family modes into the scalar CMB tower;
3. the prediction ledger, separating exact conditional signatures from an
   observational prediction;
4. the monolith, stocktake and current-state ledger only in a separately
   authorized propagation pass.


---

## Postscript (2026-08-04, gate 443: the SS14 calculation is EXECUTED)

`TSTAR_CMB_TRANSFER_GATE_v94.md` (script 443, 24/24) implemented the background-consistent transfer pipeline at SW level.  Decisive geometry: on S^3/T* the topology scale IS the curvature radius, so chi_*/R = sqrt|Omega_K| x 3.12; matched circles require |Omega_K| ~ 0.028, excluded ~5x by the measured band, and the SW shape deviation is below cosmic variance per ell within allowed curvature.  The global branch is CMB-safe and CMB-silent; the exact template of this gate becomes decision-relevant only if |Omega_K| >~ 0.026 or a matched-circle detection appears.  The full mask/noise/polarization likelihood remains open but is no longer decision-relevant at current curvature bounds.
