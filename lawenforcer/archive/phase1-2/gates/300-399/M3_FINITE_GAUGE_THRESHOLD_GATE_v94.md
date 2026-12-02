# Finite (M_3) gauge-threshold gate (v94)

**Gate 344 — 2026-07-20**

## Result

The Gate-342 matched Pati--Salam action is sufficient to calculate the first
ordinary one-loop gauge threshold.  In the background-field
\(\overline{\mathrm{MS}}\) convention

\[
 \alpha_i^{-1}(\mu)
 =\alpha_{i,\mathrm{tree}}^{-1}(\mu)
 -\frac{\lambda_i(\mu)}{12\pi},
\]

the complete broken-vector, Goldstone and Faddeev--Popov ghost block and the
two physical charged scalar multiplets give

\[
\boxed{
 \begin{aligned}
 \delta D_L={1\over12\pi}
 \left[1-21\log{M_X\over\mu}
 +\log{M_{\Delta_3}\over\mu}
 -\log{M_{H_2}\over\mu}\right],\\[2mm]
 \delta D_R={1\over12\pi}
 \left[-3+21\log{M_X\over\mu}
 +42\log{M_{W_R}\over\mu}
 +\log{M_{\Delta_3}\over\mu}
 -\log{M_{H_2}\over\mu}\right].
 \end{aligned}}
\]

The neutral radial mode, neutral \(Z_R\), the two singlet mediators and every
other Standard-Model singlet give zero direct gauge threshold.  Goldstones
are part of the gauge-completed vector block and are not counted again as
physical scalars.

At the fully degenerate mass-matched point

\[
 M_X=M_{W_R}=M_{\Delta_3}=M_{H_2}=\mu,
\]

the scalar logarithms vanish and the finite vector aggregate is

\[
\boxed{
 \delta D_L={1\over12\pi}=+0.0265258238,
 \qquad
 \delta D_R=-{1\over4\pi}=-0.0795774715.}
\]

These are now calculated matching coefficients of the **minimal matched
Gate-342 action**.  They are not a derivation of that action from the original
spectral/KK construction.

## 1. Declared convention and what is invariant

Use dimensional regularization, background-field gauge and
\(\overline{\mathrm{MS}}\) couplings on both sides of the threshold.  The
standard one-loop matching function for symmetry breaking is

\[
 \lambda_i
 =(C_G-C_i)
 -21\operatorname{Tr}
 \left[t_{iV}^2\log{M_V\over\mu}\right]
 +\operatorname{Tr}
 \left[t_{iS}^2P_{\rm phys}\log{M_S\over\mu}\right],
\]

with no heavy fermions in the minimal Gate-342 Hessian.  The scalar projector
removes gauge Goldstones.  This is the Weinberg--Hall matching convention as
used, for example, in the explicit non-supersymmetric unification formula of
[Schwichtenberg, *Eur. Phys. J. C* **79** (2019) 351](https://doi.org/10.1140/epjc/s10052-019-6878-1).

The coefficient of each logarithm and the cancellation of matching-scale
dependence against the adjacent beta functions are invariant one-loop
information.  The displayed constants are definite only after the scheme and
coupling definition above are fixed.  A different mass-independent scheme
can move nonuniversal finite constants between matching and boundary
counterterms; it cannot alter a physical amplitude or the combined
matching-plus-running result.

## 2. Heavy Standard-Model representations

The rank-one \(\Delta_0\) vacuum gives the following heavy representations.
The indices in the last column are

\[
 \ell_i=\operatorname{Tr}_{\mathbb R}t_i^2,
 \qquad i=(1,2,3),
\]

where \(i=1\) uses \(g_1^2=5g_Y^2/3\).  A complex scalar is realified, so its
real trace is twice the usual complex-representation Dynkin index.

| Heavy block | SM representation | real modes | \((\ell_1,\ell_2,\ell_3)\) |
|---|---:|---:|---:|
| \(X_\mu\) plus conjugate, Goldstones and ghosts | \((3,1,2/3)\oplus(\bar3,1,-2/3)\) | 6 vector directions | \((8/5,0,1)\) |
| \(W_R^\pm\), Goldstones and ghosts | \((1,1,1)\oplus(1,1,-1)\) | 2 vector directions | \((6/5,0,0)\) |
| \(Z_R\), Goldstone and ghost | \((1,1,0)\) | 1 vector direction | \((0,0,0)\) |
| physical \(\Delta_3\) | complex \((3,1,-1/3)\) | 6 scalar modes | \((2/5,0,1)\) |
| heavy bidoublet direction \(H_2\) | complex \((1,2,1/2)\) | 4 scalar modes | \((3/5,1,0)\) |
| \(\Delta\) radial mode and \(\sigma_z,\sigma_{ss}\) | \((1,1,0)\) | 3 scalar modes | \((0,0,0)\) |

The vector trace has two independent checks:

\[
 \ell_3^X=C_2(SU(4))-C_2(SU(3))=4-3=1,
\]

and

\[
 \ell_1^{X}+\ell_1^{W_R}
 ={2\over5}C_2(SU(4))+{3\over5}C_2(SU(2)_R)
 ={8\over5}+{6\over5}={14\over5}.
\]

This agrees with the normalized tree embedding

\[
 \alpha_1^{-1}={3\over5}\alpha_R^{-1}
               +{2\over5}\alpha_4^{-1}.
\]

## 3. Gauge-parameter-independent vector block

In background \(R_\xi\) gauge, longitudinal vectors, Goldstones and ghosts
all carry the corresponding \(\xi M_V^2\) eigenvalue.  Their unphysical
determinant weights cancel.  In background Feynman gauge the remaining block
can be written

\[
 \Gamma_{V+G+\mathrm{gh}}^{(1)}
 ={1\over2}\operatorname{Tr}_1
  \log(\Delta_1+M_V^2)
 -{1\over2}\operatorname{Tr}_0
  \log(\Delta_0+M_V^2).
\]

Expanding this aggregate in the light background field strength gives, for
each real heavy-vector representation,

\[
 \lambda_i^{V}
 =\ell_i^V\left(1-21\log{M_V\over\mu}\right).
\]

Neither the vector, Goldstone nor ghost term separately is a physical
matching coefficient.  Only the displayed aggregate is used below.  In
particular, there is no freedom to retain the vector constant while omitting
the Goldstone/ghost logarithm, or to add the nine Goldstones to the physical
scalar trace.

For the two charged vector multiplets,

\[
 \begin{array}{c|cc}
 &\delta D_L&\delta D_R\\ \hline
 X&{1\over12\pi}(1-21L_X)&
   -{1\over12\pi}(1-21L_X)\\[1mm]
 W_R&0&-{1\over6\pi}(1-21L_R),
 \end{array}
\]

where \(L_X=\log(M_X/\mu)\) and
\(L_R=\log(M_{W_R}/\mu)\).  The neutral \(Z_R\) drops out.

## 4. Heavy-scalar block

For a physical heavy scalar in this convention,

\[
 \lambda_i^S=\ell_i^S\log{M_S\over\mu}.
\]

Consequently

\[
 \begin{array}{c|cc}
 &\delta D_L&\delta D_R\\ \hline
 \Delta_3&+{1\over12\pi}\log(M_{\Delta_3}/\mu)&
           +{1\over12\pi}\log(M_{\Delta_3}/\mu)\\[1mm]
 H_2&-{1\over12\pi}\log(M_{H_2}/\mu)&
     -{1\over12\pi}\log(M_{H_2}/\mu).
 \end{array}
\]

This exposes a useful reduction:

\[
 \boxed{\delta D_L^S=\delta D_R^S
 ={1\over12\pi}\log{M_{\Delta_3}\over M_{H_2}}.}
\]

Only the **scalar mass ratio** is visible to the two nonuniversal matching
coordinates.  If the triplet and heavy doublet are degenerate, their sum has
\((\ell_1,\ell_2,\ell_3)=(1,1,1)\) and is a purely universal shift.  Thus the
two unknown scalar masses do not supply two independent threshold knobs here;
they supply one common displacement along \((D_L,D_R)=(1,1)\).

The Gate-342 mass relations are

\[
 M_X^2={g_4^2w^2\over2},\qquad
 M_{W_R}^2={g_R^2w^2\over2},\qquad
 M_{\Delta_3}^2=\kappa_\Delta w^2,
\]

with \(M_{H_2}^2\) the heavy eigenvalue on the one-light-Higgs decoupling
surface.  Substituting them makes the threshold an explicit function of
\((g_4,g_R,\kappa_\Delta,M_{H_2}/w,\mu/w)\).

## 5. Matching-scale diagnostic

On the illustrative equal-coupling branch \(g_4=g_R=0.663\),

\[
 {M_X\over w}={M_{W_R}\over w}={0.663\over\sqrt2}=0.4688118.
\]

Matching at the common charged-vector mass gives the small constants quoted
at the start.  If instead one inserts \(\mu=w\), while taking equal scalar
masses so their nonuniversal part cancels, the raw threshold becomes

\[
 \delta D_L\simeq+0.448,
 \qquad
 \delta D_R\simeq-1.345.
\]

This is not a physical ambiguity.  It is the large \(-21\log(M_V/\mu)\)
left by decoupling vectors far from their eigenmass.  Sequential matching at
the actual eigenmasses, or matching at one optimized common scale followed by
the appropriate running, removes the large logarithm from the finite
coefficient.  The residual scale dependence is higher order.

The exact slopes of the displayed threshold are

\[
 {d\,\delta D_L\over d\log\mu}={21\over12\pi},
 \qquad
 {d\,\delta D_R\over d\log\mu}=-{63\over12\pi},
\]

and cancel the corresponding difference between the Pati--Salam and
Standard-Model one-loop running coefficients.  Indeed, with Gate 342's

\[
 (b_4,b_L,b_R)=\left(-{31\over3},-3,-{7\over3}\right)
\]

and Gate 341's Standard-Model values

\[
 (b_1,b_2,b_3)=\left({41\over10},-{19\over6},-7\right),
\]

the differences of the below- and above-threshold slopes are exactly
\(21/(12\pi)\) and \(-63/(12\pi)\).  This is an independent sign and
multiplicity check on the determinant calculation.

## 6. Phenomenological size and interpretation

Using only a one-loop Standard-Model diagnostic run from \(M_Z\) to
\(M_3=5.61\times10^9\,\mathrm{GeV}\), with representative central inputs,
gives approximately

\[
 D_L(M_3)\simeq10.2,
 \qquad
 D_R(M_3)\simeq31.4.
\]

The mass-matched finite vector constants are therefore sub-percent coordinate
corrections.  This does **not** test Pati--Salam unification: at \(M_3\),
\(g_4,g_L,g_R\) are three independent parent couplings.  The threshold maps
the measured low-energy coordinates to those parent boundary values; it does
not force \(D_L=D_R=0\).

The genuinely useful threshold information for a combined fit is therefore:

1. one fixed vector offset \((1,-3)/(12\pi)\) at charged-vector mass matching;
2. vector mass-splitting logarithms fixed by \(g_4w\) and \(g_Rw\);
3. one scalar-ratio coordinate
   \(\log(M_{\Delta_3}/M_{H_2})(1,1)/(12\pi)\);
4. no direct gauge parameter from either singlet mediator;
5. no gauge threshold at all from the neutral radial and \(Z_R\) directions.

## 7. Relation to the older KK branch

Script 198 and its associated two-scale audit assumed that the leptoquark and
right-handed vectors were absent at \(M_3\) and lived above the cutoff.  Gate
342 deliberately introduced a new, local matched Pati--Salam action with
those vectors at the breaking scale.  The present calculation **supersedes**
the old “no vector threshold at \(M_3\)” statement only on this minimal
matched-action branch.  It does not retroactively repair the original KK
spectrum or prove that the original spectral theory produces Gate 342.

That branch distinction is essential:

- original two-scale orbifold reading: no local heavy-vector Hessian at
  \(M_3\), so this calculation does not apply;
- minimal Gate-342 matching completion: local heavy Hessian exists and the
  formulas in this gate follow;
- a future microscopic derivation must decide which branch, if either, is
  physically selected.

## 8. What is closed and what remains

### Closed in the declared minimal action

- the full SM representation and real-trace inventory of the nine broken
  gauge directions;
- the gauge-completed vector/Goldstone/ghost one-loop matching function;
- the physical \(\Delta_3\) and heavy-doublet gauge thresholds;
- the exact two-coordinate formulas for \((\delta D_L,\delta D_R)\);
- the common-mass finite numbers;
- the reduction of both physical scalar masses to one nonuniversal mass
  ratio;
- matching-scale slopes and the sequential-matching prescription.

### Still open

- two-loop gauge running and two-loop finite matching;
- finite Yukawa and Higgs-quartic matching from the heavy fields;
- the anomalous-dimension matrix for dynamical higher-dimensional mediator
  currents above their thresholds;
- a microscopic spectral/KK derivation of the Gate-342 action and its
  parameter values;
- any Wilson/KK or ALE threshold not represented by the local Gate-342
  Hessian;
- a global correlated fit including gauge data, flavour data, scalar
  stability and proton constraints.

The flavour fit can already use these gauge thresholds as ordinary boundary
matching data.  It should not treat the two finite constants, the two scalar
masses and the matching scale as independent fit freedoms: after a scheme and
sequential eigenmass matching are fixed, the only new nonuniversal scalar
quantity is \(M_{\Delta_3}/M_{H_2}\).

## 9. Reproducibility

Run

```text
python scripts/344_m3_finite_gauge_thresholds.py
```

The audit reconstructs all trace indices from the SM representations, checks
the parent-Casimir identities, verifies the determinant bookkeeping, derives
the individual and combined \(D_L,D_R\) shifts, checks the closed formulas at
several scales, differentiates them numerically, and reports the common-mass
finite numbers and the \(\mu=w\) scale-choice diagnostic.
