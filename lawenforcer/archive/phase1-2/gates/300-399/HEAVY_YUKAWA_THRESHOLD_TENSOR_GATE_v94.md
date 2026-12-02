# Heavy Yukawa-threshold tensor gate (v94)

**Gate 345 — 2026-07-20**

## Result

The next matching test closes with a sharp split verdict.

1. The complete broken-vector/Goldstone/ghost contribution is generation
   blind.  It can mix Pati--Salam species, but in generation space it is only
   a linear combination of the four existing matrices
   \(Y_u,Y_d,Y_\nu,Y_e\).  It supplies no new generation tensor.
2. One-insertion \(\Delta\)-projector tadpole/seagull terms are linear in the
   four finite-difference matrices \(A,B,C,D\).  Since those are an invertible
   linear transform of the four \(Y_f\), they also remain in
   \(V_4=\operatorname{span}\{I,C,S,X\}\).
3. A heavy-bidoublet loop can generate a **new matrix direction** through
   cubic words such as \(K K^\dagger Y\), \(Y K^\dagger K\), and
   \(K Y^\dagger K\).  Generically these words span all of
   \(M_3(\mathbb C)\).
4. Gate 342 does not declare the heavy-doublet Yukawa matrices \(K_f\), the
   renormalized light/heavy doublet rotation, or finite Yukawa counterterm
   conditions.  Therefore the coefficient and even the physical combination
   of those cubic words are **not numerically determined** by the committed
   action.
5. If \(K_f\) is fixed as a function of the existing fourteen inputs, the
   loop curves the fourteen-dimensional boundary image but does not add an
   independently normalized tensor.  A numerical Jacobian test has rank
   \(14/14\) before and after such a fixed nonlinear correction.

Thus the minimal Gate-342 action does not yet supply the missing independent
flavour structure.  It identifies exactly where such structure could enter,
but completing it requires either a declared heavy-doublet matching map or a
renormalizable \(H_{15}\)/second-bidoublet completion.

## 1. Canonical matching equation

Let \(Y_f^+\) denote the renormalized parent Yukawa vertex just above a heavy
threshold and \(Y_f^-\) the canonically normalized EFT vertex below it.  In a
fixed subtraction and mixing-angle scheme, the one-loop matching has the form

\[
Y_f^-=Y_f^+
+\Delta\Gamma_f^{\bar\psi H\psi}
-{1\over2}\Delta Z_{L,f}Y_f^+
-{1\over2}Y_f^+\Delta Z_{R,f}
-{1\over2}\Delta Z_HY_f^+.
\]

The proper three-point function alone is not a matched Yukawa coupling; all
three external-leg factors and the chosen light/heavy scalar definition are
required.  This is precisely why heavy/light scalar mixing and finite
counterterm conventions are part of a complete calculation.  General
one-loop matching analyses likewise treat heavy/light mixing and Yukawa
threshold definitions as explicit scheme data; see
[Braathen, Goodsell and Slavich, *Eur. Phys. J. C* **79** (2019) 669](https://doi.org/10.1140/epjc/s10052-019-7093-9).

Gate 342 fixes enough of the Hessian for the gauge-coupling calculation in
Gate 344.  It does not fix every derivative of this fermion--scalar matching
functional.

## 2. Projector interpolation is species-complete but tensor-linear

At the \(\Delta\) vacuum, the four species matrices are equivalent to

\[
\begin{aligned}
A&=Y_d,\\
B&=Y_u-Y_d,\\
C&=Y_e-Y_d,\\
D&=Y_\nu-Y_u-Y_e+Y_d.
\end{aligned}
\]

The inverse map is

\[
Y_d=A,\qquad
Y_u=A+B,\qquad
Y_e=A+C,\qquad
Y_\nu=A+B+C+D.
\]

Its determinant is \(\pm1\).  Hence

\[
\operatorname{span}\{A,B,C,D\}
=\operatorname{span}\{Y_u,Y_d,Y_\nu,Y_e\}.
\]

Every Gate-338 boundary value lies in

\[
V_4=\operatorname{span}_{\mathbb C}\{I,C_{0L},S_{12},X\}.
\]

Expanding \(R_\Delta\), \(C_\Delta\), or their product to quadratic order in
a heavy \(\Delta\) fluctuation produces seagull vertices whose generation
coefficient is linear in \(A,B,C,D\).  Contracting the heavy pair at one loop
therefore gives

\[
\Delta Y_f^{\Delta,\,1\mathrm{ins}}
=\sum_{P=A,B,C,D}c_{fP}^{\Delta}P\in V_4.
\]

The coefficients depend on the \(\Delta\) masses, subtraction prescription,
projector normalization and finite counterterms, but no choice of those scalar
numbers creates a fifth generation matrix.

## 3. Broken-vector block

The broken Pati--Salam generators act on colour/lepton and right-isospin
indices, not on generation.  A vector vertex therefore has the factorized
form

\[
T_{\rm internal}^a\otimes I_{\rm gen}.
\]

The gauge-completed one-loop result may exchange species through \(X\) and
\(W_R\), so the most general generation-space structure is

\[
\Delta Y_f^{V+G+\mathrm{gh}}
=\sum_{g=u,d,\nu,e}v_{fg}Y_g.
\]

The matrices \(v_{fg}\) here are scalar coefficients in generation space;
they include proper-vertex, fermion-leg and Higgs-leg pieces.  Consequently

\[
\boxed{\Delta Y_f^{V+G+\mathrm{gh}}\in V_4.}
\]

Goldstone couplings required by the higher-dimensional projector completion
do not change this conclusion.  Gauge independence constrains their sum with
the vector and ghost diagrams, while generation blindness remains exact.

## 4. Where a new matrix direction can occur

Let \(K_f\) be the Yukawa matrix of the heavy doublet \(H_2\).  A heavy-scalar
loop with light fermions generates external-leg tensors

\[
\Delta Z_L\sim K K^\dagger,
\qquad
\Delta Z_R\sim K^\dagger K,
\]

and proper-vertex words of the generic form

\[
K_aY_b^\dagger K_c.
\]

After canonical normalization, the possible generation tensors include

\[
K K^\dagger Y,qquad
Y K^\dagger K,qquad
K Y^\dagger K.
\]

Even when \(K,Y\in V_4\), these cubic products need not lie in \(V_4\).
The Gate-345 audit gives nonzero orthogonal-complement norms for all four
species, and the union of these words with \(V_4\) has complex rank nine:

\[
\boxed{\operatorname{span}\big(V_4,\text{heavy-doublet cubic words}\big)
=M_3(\mathbb C).}
\]

This is a new matrix direction, but that phrase must not be confused with a
new independently normalized physical tensor.

## 5. Why Gate 342 does not determine the finite answer

Gate 342 declares

\[
-\bar F_L\Phi
\left[\mathcal Y_0+
{\mathcal Y_R\over\Lambda_*^2}R_\Delta+
{\mathcal Y_4\over\Lambda_*^2}C_\Delta+
{\mathcal Y_{R4}\over\Lambda_*^4}R_\Delta C_\Delta
\right]F_R,
\]

and shows that its vacuum values interpolate arbitrary
\((Y_u,Y_d,Y_\nu,Y_e)\).  For finite one-loop Yukawa matching, however, the
action must additionally state:

1. the canonically normalized decomposition
   \(\Phi=U_hh+U_HH_2\), including the finite definition of \(U_h,U_H\);
2. the four heavy-doublet matrices \(K_f\) after that decomposition;
3. every linear and quadratic \(\Delta\)-fluctuation fermion vertex in the
   chosen higher-dimensional operator basis;
4. the finite tadpole/vacuum prescription;
5. the finite Yukawa and mixing-angle counterterm conditions;
6. whether operators related by equations of motion or field redefinitions
   have been removed before matching.

The present potential specifies a one-light-Higgs decoupling surface but not
this renormalized decomposition.  It also retains a general \(V_{\rm ct}\) and
explicitly states that the higher-dimensional Yukawa coefficients are not
derived.  Therefore there is no scheme-complete numerical
\(\Delta Y_f^{H_2}\) to calculate from the current file.

Heavy-light one-loop terms cannot be recovered from a heavy-only determinant;
they require the mixed Hessian/vertices.  This is also the general lesson of
heavy-light extensions of the universal one-loop effective action
([Ellis et al., JHEP 08 (2017) 054](https://doi.org/10.1007/JHEP08(2017)054)).

## 6. Parameter-rank test

Suppose a future microscopic calculation fixes

\[
K_f=K_f(p),qquad p\in\mathbb R^{14},
\]

and fixes every loop function and mixing coefficient.  Then

\[
Y_f^{\rm matched}(p)
=Y_f(p)+{1\over16\pi^2}\mathcal P_f(Y(p),K(p))
\]

is a nonlinear map of the same fourteen variables.  It can curve the image
and point outside \(V_4\), but

\[
\operatorname{rank}{\partial Y^{\rm matched}\over\partial p}\le14.
\]

The numerical Gate-345 witness has rank exactly \(14/14\) both before and
after adding fixed heavy-doublet cubic words.  The loop therefore does not
manufacture a new fitted parameter.

If instead \(K_f\) or its species weights are chosen independently, the new
direction is real but its normalization is new boundary data.  This is the
same physical distinction encountered throughout the generation programme:
algebraic availability is not dynamical selection.

## 7. Can a perturbative threshold repair Gate 343?

At the best Gate-343 point, the singular-value ratios include

\[
{y_c^{\rm fit}\over y_c^{\rm target}}=2.36,qquad
{y_s^{\rm fit}\over y_s^{\rm target}}=3.58,qquad
{y_b^{\rm fit}\over y_b^{\rm target}}=1.98.
\]

The largest required direct fractional repair is about \(72\%\).  By contrast,

\[
{1\over16\pi^2}=0.00633,
\]

and even an effective group/vertex coefficient of ten gives only about six
percent for order-one perturbative heavy Yukawas.  An unsuppressed one-loop
repair of the largest mass miss requires an effective coefficient exceeding
one hundred.

Mixing angles can be more sensitive than singular values, especially near
small eigenvalue splittings, but the simultaneous order-one mass repairs
cannot be supplied by an ordinary controlled threshold.  Large projector
Wilson coefficients or heavy Yukawas could enhance the correction, but then
the field-minimal higher-dimensional expansion is no longer perturbatively
controlled and must be replaced by a declared renormalizable completion.

## 8. Verdict and next gate

The test answers the intended question:

\[
\boxed{
\begin{array}{l}
\text{heavy vectors: no new generation direction},\\
\Delta\text{ projector at one insertion: no new generation direction},\\
H_2\text{ cubic loops: a conditional new matrix direction},\\
\text{Gate 342: no determined independent normalization for that direction}.
\end{array}}
\]

The next rational move is not another fit of the same fourteen inputs.  It is
one of two explicit construction gates:

1. **Renormalizable completion:** introduce \(H_{15}\) and/or a second
   bidoublet, write its full potential and Yukawa matrices, and count the new
   parameters before matching.
2. **Minimal tensor completion:** add exactly one second independently
   normalized oriented species tensor, then rerun Gate 343 and measure the
   improvement per added real parameter.

The first route is better motivated by ordinary Pati--Salam field theory and
makes the one-loop calculation well-defined.  The second is smaller and gives
the cleanest falsifiability test.  Neither is derived by the current bare
metric-bundle architecture.

## 9. Reproducibility

Run

```text
python scripts/345_heavy_yukawa_threshold_tensor_test.py
```

The audit checks the projector transform, vector and \(\Delta\) support
closure, conditional heavy-doublet cubic closure, local parameter rank,
Gate-343 loop-size requirement, and the missing matching declarations in the
Gate-342 action.
