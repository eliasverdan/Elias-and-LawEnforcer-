# Minimal boundary-EFT one-loop running gate (v94)

**Gate:** 341  
**Date:** 2026-07-20  
**Verification:** scripts/341_minimal_boundary_eft_one_loop_running.py

## Executive verdict

The Gate-338 texture is an honest **matching condition**, not an RG-invariant ansatz.

Below both boundary-mediator masses and above electroweak breaking, the leading dimension-four theory is the Standard Model with three right-handed Dirac neutrinos. Its one-loop matrix RGEs are completely specified. Applied to

\[
 Y_f=y_{f0}I+k_{fz}C+k_{f,ss}S+q_f\xi X,
 \tag{0.1}
\]

they immediately generate matrices outside \(\operatorname{span}_{\mathbb C}\{I,C,S,X\}\) for generic noncommuting quark or lepton data. The smallest complex matrix space closed uniformly under the one-loop counterterms is

\[
 \boxed{M_3(\mathbb C)}.
\]

An explicit ordered basis is

\[
 \mathcal B_9=(I,C,S,X,C^2,CS,CX,XC,SX).
 \tag{0.2}
\]

Thus the common coefficient \(q_f\xi\) and the two mediator supports must be imposed at the matching scale; they do not remain a four-support identity at other scales.

This does **not** add new fit parameters when the matrices are evolved from their 14-real-parameter boundary values: RG evolution maps that 14-dimensional matching surface into a curved 14-dimensional surface inside the full matrix space. It would add 58 real coefficient components only if one incorrectly promoted the generated matrices to four independent general Yukawas at every scale.

The two singlet mediators give exact tree threshold relations but no direct one-loop gauge contribution. Running in an interval where either mediator is dynamical is not fixed by the Standard Model beta functions: its gauge-completed fermion source is a higher-dimensional operator, so a declared operator basis and anomalous-dimension matrix are required. Majorana running is a separate conditional branch and does not follow from the Dirac completion.

## 1. Domain and conventions

Use the unbroken Standard Model in the interval

\[
 M_{\rm EW}<\mu<\min(M_z,M_{ss},M_3),
\]

after all fields heavier than \(\mu\) have been matched out. The hypercharge coupling is GUT normalized,

\[
 g_1=\sqrt{5/3}\,g_Y,
\]

and \(t=\log\mu\). Yukawa matrices carry the left-handed generation index on the left, so

\[
 H_f=Y_fY_f^\dagger
\]

acts in the common left-handed quark or lepton space. This is the convention used by Gate 338 to form mixing matrices.

The following is a leading dimension-four truncation. The exact Schur elimination also creates current-current and other higher-dimensional operators. Their running is a SMEFT/relative-EFT problem and cannot be reconstructed from the dimension-four equations alone.

## 2. Closed one-loop dimension-four system

The gauge equations are

\[
 16\pi^2\dot g_i=b_i g_i^3,
 \qquad
 (b_1,b_2,b_3)=\left(\frac{41}{10},-\frac{19}{6},-7\right).
 \tag{2.1}
\]

Three gauge-singlet right-handed neutrinos do not change these coefficients. Define

\[
 T=\operatorname{tr}(3H_u+3H_d+H_\nu+H_e).
\]

Then

\[
\begin{aligned}
16\pi^2\dot Y_u&=\frac32(H_u-H_d)Y_u+(T-G_u)Y_u,\\
16\pi^2\dot Y_d&=\frac32(H_d-H_u)Y_d+(T-G_d)Y_d,\\
16\pi^2\dot Y_\nu&=\frac32(H_\nu-H_e)Y_\nu+(T-G_\nu)Y_\nu,\\
16\pi^2\dot Y_e&=\frac32(H_e-H_\nu)Y_e+(T-G_e)Y_e,
\end{aligned}
\tag{2.2}
\]

with

\[
\begin{aligned}
G_u&=\frac{17}{20}g_1^2+\frac94g_2^2+8g_3^2,&
G_d&=\frac14g_1^2+\frac94g_2^2+8g_3^2,\\
G_\nu&=\frac9{20}g_1^2+\frac94g_2^2,&
G_e&=\frac94g_1^2+\frac94g_2^2.
\end{aligned}
\tag{2.3}
\]

Equations (2.1)--(2.3) are weak-basis covariant. They preserve a CP-real locus: real boundary matrices remain real. They do not create a CP phase when \(\operatorname{Im}\xi=0\).

The Higgs-potential and higher-dimensional Wilson coefficients may be added once a normalization and operator basis are selected. They are not needed for the texture-closure theorem, and this gate does not silently claim their missing anomalous dimensions.

## 3. Mediator thresholds

For mediator eigenstates with diagonal positive masses, integrating out channel \(A\in\{z,ss\}\) at \(\mu=M_A\) gives

\[
 \Delta C_{ij}^{(A)}=-\frac{L_{Ai}L_{Aj}}{M_A^2},
 \qquad
 \Delta Y_f^{(A)}
 =-\frac{y_{fA}h_A}{M_A^2}\langle Q_A\rangle.
 \tag{3.1}
\]

With the normalized generation insertions \(\langle Q_z\rangle=C\) and \(\langle Q_{ss}\rangle=S\),

\[
 k_{fA}=-\frac{y_{fA}h_A}{M_A^2}.
 \tag{3.2}
\]

For a nondiagonal mass matrix the simultaneous formula is the Gate-339 Schur complement

\[
 \Delta C=-L^T(M^2)^{-1}L.
 \tag{3.3}
\]

It is negative semidefinite and has rank at most two. The threshold must be applied before RG evolution; evolving the four numbers \((y_{f0},k_{fz},k_{f,ss},q_f\xi)\) alone is not consistent after the first infinitesimal step.

Because \(\sigma_z,\sigma_{ss}\) are Standard-Model singlets, their direct Dynkin indices vanish. They do not alter (2.1). However their gauge-completed fermion sources have the schematic form

\[
 \sigma_A\,\overline\psi_L H\psi_R,
\]

which is dimension five for canonically normalized \(\sigma_A\). Therefore, if \(M_A<M_3\), the interval above \(M_A\) requires a specified higher-dimensional operator basis, scalar potential, and mixing counterterms. Gate 341 makes no unsupported renormalizable-mediator beta-function claim.

## 4. Failure of four-support closure

Let

\[
 V_4=\operatorname{span}_{\mathbb C}\{I,C,S,X\}.
\]

Every element of \(V_4\) is complex symmetric. The cross term \(H_dY_u=Y_dY_d^\dagger Y_u\) is generically not symmetric, already proving that \(V_4\) is not invariant.

For the Gate-338 witness

\[
\begin{aligned}
Y_u&=3I+0.7C+0.2S+\xi X,\\
Y_d&=2I-0.3C+0.8S-\xi X,\\
\xi&=0.4e^{0.7i},
\end{aligned}
\]

the flavour-cubic tangents

\[
B_u=\frac32(H_u-H_d)Y_u,
\qquad
B_d=\frac32(H_d-H_u)Y_d
\]

have orthogonal-complement norms

\[
 \|(1-P_{V_4})B_u\|_F=12.8655084542,
 \qquad
 \|(1-P_{V_4})B_d\|_F=9.2777791180.
 \tag{4.1}
\]

The rank of the matrix span grows from four to six using just these two tangents. Even the projected oriented coefficients cease to obey the common relation: for \(q_u=1,q_d=-1\),

\[
 \frac12\operatorname{tr}\!\left[X(B_u+B_d)\right]
 =9.1781062474+3.4014693886i\ne0.
 \tag{4.2}
\]

Hence common \(\xi\) is a boundary relation, not an RG symmetry.

## 5. Minimal closure and basis growth

The product span of the four support matrices has complex dimension nine. One independent sequence is

\[
 I,C,S,X
 \quad\longrightarrow\quad
 C^2,CS,CX,XC,SX,
\]

giving the basis (0.2). Thus

\[
 \operatorname{Alg}_{\mathbb C}(I,C,S,X)=M_3(\mathbb C).
 \tag{5.1}
\]

This algebraic product is genuinely present in the one-loop counterterms. Vary two species as \(Y=I+sA\), \(Z=I+tB\), with Hermitian \(A,B\in V_4\). The mixed Taylor coefficient of

\[
 (YY^\dagger-ZZ^\dagger)Y
\]

contains the ordered product \(-2BA\). Since all ordered products of the seed supports span (5.1), any complex linear subspace containing the complete one-loop counterterms for all allowed boundary coefficients must contain all of \(M_3(\mathbb C)\).

The common-spurion restriction does not weaken this conclusion. Keep \(q_u=1,q_d=-1\) and the single fixed value \(\xi=1\), put \(Y_u=X\), and write

\[
 Y_d=a_0I+a_CC+a_SS-X.
\]

The \(u,d\) tangents at \((a_0,a_C,a_S)=(0,0,1),(0,1,0),(0,1,1)\), together with the \(d\) tangent at \((0,1,-1)\), the \(u\) tangent at \((1,0,0)\), and the \(d\) tangent at \((1,1,0)\), have complex matrix rank nine. Thus the actual common-\(\xi\) boundary family, rather than an artificially species-independent \(X\) family, already forces the full closure.

Special commuting or vanishing-coefficient loci can have smaller accidental closures. They do not contain the generic full-mixing, CP-capable Gate-338 boundary family.

## 6. Parameter consequence and correct fit protocol

At \(M_3\), the four Dirac matrices use

\[
4\ y_{f0}+8\ k_{fA}+2\ (|\xi|,\phi)=14
\]

real continuous inputs, with discrete \(q_f\). Four unconstrained complex \(3\times3\) matrices would have \(4\times18=72\) real entries. Therefore a scale-by-scale full-basis parametrization would obscure the original restrictions by introducing

\[
 72-14=58
\]

spurious free components.

The correct protocol is:

1. choose the 14 boundary inputs and discrete residues at the declared matching scale;
2. apply the two mediator thresholds in their actual mass order;
3. integrate the full matrix equations (2.2), never projecting back to \(V_4\);
4. diagonalize the evolved \(H_f\) at the observable scale;
5. compare masses, CKM and PMNS data after electroweak and heavy-neutrino threshold matching.

The RG image still has only 14 continuous boundary parameters. Closure enlarges the computational basis, not the number of fitted inputs.

No numerical global fit is possible until \(M_3\), the mediator masses, threshold ordering, boundary coefficients, and low-energy scheme/data set are fixed.

## 7. Conditional Majorana branch

Majorana activation remains separate. If a symmetric right-handed mass matrix \(M_N=M_N^T\) is supplied, then above its eigenvalue thresholds

\[
 16\pi^2\dot M_N
 =(Y_\nu^\dagger Y_\nu)^T M_N
 +M_N(Y_\nu^\dagger Y_\nu),
 \tag{7.1}
\]

which preserves symmetry. Integrating out a heavy right-handed neutrino produces the Weinberg matrix with structure

\[
 \kappa\ \propto\ Y_\nu M_N^{-1}Y_\nu^T,
 \tag{7.2}
\]

where the overall factor follows the chosen operator convention. Below all right-handed thresholds, for

\[
 V(H)=-m^2H^\dagger H+\lambda(H^\dagger H)^2,
\]

the standard one-loop matrix equation is

\[
16\pi^2\dot\kappa
=-\frac32(H_e\kappa+\kappa H_e^T)
 +(2T_\kappa-3g_2^2+\lambda)\kappa,
\tag{7.3}
\]

with \(T_\kappa=\operatorname{tr}(3H_u+3H_d+H_e)\). It also preserves \(\kappa^T=\kappa\).

Equations (7.1)--(7.3) are conditional running formulae. Neither \(M_N\), its activation scale, nor its boundary texture is derived by the existing metric-bundle gates.

## 8. Strongest theorem

### Theorem (minimal boundary-EFT running and closure)

Assume the Gate-338 boundary matching condition, the two positive singlet mediator thresholds, and the leading dimension-four Standard Model plus Dirac-neutrino EFT below both mediator masses. Then:

1. the one-loop evolution is the weak-basis-covariant system (2.1)--(2.3);
2. the two mediators give exact rank-at-most-two Schur thresholds and zero direct gauge beta-function shift;
3. \(V_4=\operatorname{span}_{\mathbb C}\{I,C,S,X\}\) is not invariant for generic full-mixing data;
4. the minimal uniform counterterm closure is all of \(M_3(\mathbb C)\), already generated by one product layer;
5. the common oriented coefficient \(q_f\xi\) is a matching-scale relation rather than an RG identity;
6. full-matrix evolution introduces no new independent parameters when solved from the 14 real boundary inputs;
7. running above a dynamical mediator threshold and every Majorana claim require additional declared EFT data.

Therefore the minimal boundary theory is runnable and falsifiable as a boundary-value model, but it is not a four-texture renormalization-group invariant theory. \(\square\)

## 9. Programme consequence

The next flavour calculation should be a boundary-value fit, not a projected four-coefficient RGE. The parallel above-\(M_3\) Pati--Salam action must determine the matching scale, mediator ordering and heavy thresholds. Once those inputs exist, the full matrix system here is the correct transport from the boundary texture to measured masses and mixing.
