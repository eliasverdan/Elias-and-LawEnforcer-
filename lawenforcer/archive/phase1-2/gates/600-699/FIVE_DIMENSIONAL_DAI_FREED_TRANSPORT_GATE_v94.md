# Gate 692: five-dimensional Dai--Freed transport and phase normalization (v94)

**Planned certificate:** `scripts/692_five_dimensional_dai_freed_transport.py`

**Registration frozen on 2026-08-21 before the Gate-692 certificate was
created or run.**  Author authorization is the in-session instruction:
"construct the five-dimensional Dai--Freed transport and choose its
reference/counterterm normalization".

Gate 691 is the immediate input.  Further read-only inputs are Gates 258, 383,
523, 593, 600, 604 and 690, the Gate-330 eta machinery, and the foundation
contract.  Gate 692 does not consume the still-reserved Gate 689.

## 1. Frozen claim ceiling

Work only on the Gate-604/690 compact thermal realization of the explicit
ultrastatic benchmark,

\[
 M_\beta=S^1_{\beta,{\rm AP}}\times\Sigma,
 \qquad \Sigma=S^3_R/T^*,
 \qquad \beta>0,
\]

with the fixed orientation, quotient spin structure, faithful connected group
\(K_\Delta\), genuine-line datum, discrete-theta value \(p=0\), one complex
left Weyl carrier \(V_{16}\), and the Wilson/trivial flat endpoints declared at
Gate 604.  The antiperiodic thermal circle has the bounding spin structure.

The maximum positive result is one **normalized five-dimensional
Dai--Freed parallel-transport theorem for this flat pair**.  It may compare the
two compact four-dimensional determinant-line fibres and take a phase-only
\(\beta\to\infty\) limit.  It is not an absolute determinant on
\(\mathbb R\times\Sigma\), not a Fock-space equivalence theorem, not a full
Lorentzian BV determinant, and not a theorem on the metric bundle \(Y\).

The following objects must remain distinct:

1. Gate 690's parity-even relative modulus;
2. Gate 691's positive iterated static/Hurwitz thermal determinant;
3. the closed three-dimensional rho invariant
   \(\exp(2\pi i\Delta\bar\eta_\Sigma)=\omega^2\);
4. the five-dimensional Dai--Freed transport of the four-dimensional chiral
   determinant line.

No equality between items 3 and 4 is permitted without a separate dimensional
reduction theorem.

## 2. Disclosed pre-registration scout

The scout has already identified a candidate positive answer.  For any smooth
time-independent interpolation \(A_s\) with \(A_s(\partial_\tau)=0\),

\[
 D_{\beta,s,+}=\partial_\tau+H_s,
 \qquad H_s=-i\sigma^j\nabla_j^{A_s}=H_s^*,
\]

and the antiperiodic Matsubara frequencies satisfy

\[
 \nu_n={2\pi(n+1/2)\over\beta},\qquad
 \nu_{-n-1}=-\nu_n,\qquad |\nu_n|\ge {\pi\over\beta}.
\]

Thus the whole four-dimensional family is invertible.  In a paired static
regularization, the phase variation has the schematic form

\[
 \operatorname{Im}\operatorname{FP}
 \sum_n\operatorname{Tr}_\Sigma
 \bigl[(H_s+i\nu_n)^{-1}\dot H_s\bigr].
\]

The terms at \(n\) and \(-n-1\) combine to a real trace.  The scout therefore
expects the Bismut--Freed unitary connection to have zero phase one-form in the
declared static positive trivialization and the five-dimensional transport to
be \(+1\), not \(\omega^2\).

This expectation is disclosed rather than presented as a blind finding.  The
load-bearing questions are whether the line map, adiabatic cylinder, anomaly
audit and counterterm/reference normalization can all be made on one common
bundle without replacing a theorem by a positive spectral product.

## 3. Frozen five-dimensional construction

### 3.1 Common bundle and collar-constant path

Let \(P_\Delta\to M_\beta\) be the compact thermal pullback of the Gate-604
bundle.  Gate 604 declares \(A_0\) and \(A_W=A_*\) to be connections on this
same bundle.  Choose a smooth function

\[
 f:[0,1]\longrightarrow[0,1],\qquad
 f=0\text{ near }0,\quad f=1\text{ near }1,
\]

and the affine connection path

\[
 A_s=A_0+f(s)(A_W-A_0).
\]

The chosen path is a computational representative, not a claim that the flat
endpoints are gauge equivalent.  Its intermediate connections need not be
flat.

Define

\[
 Y_\gamma=[0,1]_s\times M_\beta,
 \qquad \partial Y_\gamma=M_{\beta,W}\sqcup(-M_{\beta,0}),
\]

with product spin structure and adiabatic product metric

\[
 g_\epsilon={ds^2\over\epsilon^2}+d\tau^2+h_{\rm rd},
 \qquad \epsilon>0.
\]

On \(\mathbb P_\gamma={\rm pr}_{M}^{*}P_\Delta\to Y_\gamma\), choose temporal
and interpolation gauge

\[
 \mathbb A_\gamma(\partial_\tau)=0,
 \qquad \mathbb A_\gamma(\partial_s)=0,
 \qquad \mathbb A_\gamma|_{\{s\}\times M_\beta}=A_s.
\]

Hence

\[
 F_{\mathbb A_\gamma}=F_{A_s}+ds\wedge\dot A_s.
\]

The path is constant on boundary collars, exactly as required for a product
Dai--Freed boundary problem.

### 3.2 Determinant lines and transport

Use the corrected Gate-691 convention

\[
 \operatorname{Det}(D_+)
 =\det\operatorname{coker}D_+
   \otimes(\det\ker D_+)^*,
 \qquad
 L_s:=\operatorname{Det}(D_{\beta,s,+})^{-1}.
\]

Let \(\mathscr D_{Y_\gamma,\epsilon}\) be the five-dimensional Dirac operator
coupled to \(\mathbb A_\gamma\), with the Dai--Freed/APS boundary construction.
Because the four-dimensional boundary family is invertible, no kernel
isometry or zero-mode Lagrangian is needed.  Define the line map

\[
 \boxed{
 \operatorname{PT}^{\rm DF}_\gamma
 :=\operatorname*{a-lim}_{\epsilon\to0}
   \tau(Y_\gamma,g_\epsilon,\mathbb A_\gamma)
 \in\operatorname{Hom}(L_0,L_W). }
\]

Here \(\tau=\exp[\pi i(\eta+h)]\) is understood as the Dai--Freed inverse-line
element, not as a scalar before the endpoint lines are trivialized.  The
adiabatic limit, rather than a finite-\(\epsilon\) eta number, is the proposed
parallel transport.

## 4. Frozen reference and counterterm normalization

The user has authorized a choice.  Freeze the following scheme
\(\mathfrak N_0\); it is a declared physical normalization, not a consequence
of the metric bundle.

1. **Reference ray.**  Since \(D_{\beta,0,+}\) is invertible, identify
   \(L_0\cong\mathbb C\).  Choose the unit Quillen vector \(\ell_0^+\) on the
   positive real ray selected by Gate 691's antiperiodic static/Hurwitz
   prescription.  In this frame the trivial-background phase is \(+1\).
2. **Continuous local phase counterterms.**  Set to zero the coefficients of
   all four-dimensional local-covariant imaginary characteristic actions,
   including the three simple-factor \(F\wedge F\) terms and the gravitational
   Pontryagin/Euler phase terms.  Even before this choice, these characteristic
   four-forms vanish on every static slice of the present path because all
   gauge and Riemannian curvature legs lie in the three-dimensional \(\Sigma\)
   directions.
3. **Discrete/invertible counterterms.**  Retain Gate 604's line theory and
   \(p=0\), and choose the trivial element of the residual Spin-bordism
   invertible-counterterm character group.  No five-dimensional Chern--Simons
   compensator is added.
4. **Covariance firewall.**  Counterterms using the preferred thermal form,
   such as \(d\tau\wedge{\rm CS}_3(A)\), are excluded from the admissible class:
   they are not four-dimensional local-covariant gauge-invariant EFT
   counterterms.  They may not be used to inject the spatial \(\omega^2\) root.
5. **Overall constant.**  The remaining connection-independent phase is fixed
   by \(\ell_0^+=+1\).

At the Wilson endpoint let \(\ell_W^+\) denote the independent positive unit
ray selected by the same static/Hurwitz prescription.  The scalar actually
tested is

\[
 \Phi^{\mathfrak N_0}_{W|0}
 :=(\ell_W^+)^{-1}\operatorname{PT}^{\rm DF}_\gamma(\ell_0^+)\in U(1).
\]

Choosing \(\ell_W\) *by transport* would make this scalar tautologically one
and is forbidden.  Its endpoint ray must be fixed independently before the
five-dimensional calculation.

## 5. Frozen exact obligations

| ID | Required result |
|---|---|
| A1 | Verify that Gate 604 places \(A_0,A_W\) on one underlying \(P_\Delta\), and exhibit the collar-constant path and five-dimensional connection above. |
| A2 | Prove the antiperiodic gap and invertibility of every \(D_{\beta,s,+}\) and its adjoint along the path. |
| A3 | Construct \(L_s\), the Dai--Freed inverse-line element and the adiabatic line map with the correct boundary orientation and spin structures. |
| A4 | Compute the Bismut--Freed unitary phase one-form in the independently fixed positive static frame; pairing a positive determinant is not by itself a proof. |
| A5 | Use the Dai--Freed cylinder theorem to identify that computed connection transport with the adiabatic five-dimensional tau map. |
| A6 | Recompute the universal six-form local anomaly polynomial for one Pati--Salam \(\mathbf{16}\) and prove that it vanishes as a differential form for the full, generally nonflat interpolation. |
| A7 | Apply the Gate-258/593 faithful-quotient global-anomaly result only at its declared scope and prove path/filling independence on the selected component. |
| A8 | Implement \(\mathfrak N_0\) explicitly, verify the static characteristic-density vanishing, and classify rather than hide every excluded phase ambiguity. |
| A9 | Compute \(\Phi^{\mathfrak N_0}_{W|0}\), relate its modulus to Gates 690/691, and maintain the three-dimensional-rho and noncompact-vacuum firewalls. |

The executable certificate may compute the Matsubara, representation,
anomaly, characteristic-form and phase arithmetic.  The Dai--Freed/Bismut--
Freed analytic theorems remain sourced written proofs and must be counted as
source assertions, not numerical computations.

## 6. Pre-registered kills

- **K0 -- number collision.**  Gate 692 was already occupied, or Gate 689 is
  overwritten.
- **K1 -- bundle/path omission.**  The endpoints are compared without a common
  bundle, collar-constant path and five-dimensional connection.
- **K2 -- scalar-before-line.**  A five-dimensional eta number is written as a
  determinant ratio before constructing the inverse-line map.
- **K3 -- finite-cylinder inflation.**  A finite-\(\epsilon\) eta invariant is
  called Bismut--Freed transport without the adiabatic limit.
- **K4 -- positivity tautology.**  The Wilson ray is defined by transport, or a
  positive endpoint product is said to prove horizontality without computing
  the phase connection.
- **K5 -- anomaly omission.**  Local curvature cancellation is used without
  the faithful-quotient mapping-torus/global-anomaly audit.
- **K6 -- silent counterterm.**  A theta, Chern--Simons, invertible-theory or
  overall phase ambiguity is set to zero without entering \(\mathfrak N_0\).
- **K7 -- noncovariant eta injection.**  An observer/thermal-form-dependent
  \(d\tau\wedge{\rm CS}_3\) term is admitted as a four-dimensional covariant
  counterterm in order to obtain \(\omega^2\).
- **K8 -- spin/dimension conflation.**  The AP thermal circle is reused as the
  nonbounding parameter circle, or the three-dimensional eta root is called
  five-dimensional transport.
- **K9 -- noncompact overreach.**  The compact line map or its phase-only
  \(\beta\to\infty\) limit is called an absolute determinant/Fock theorem on
  \(\mathbb R\times\Sigma\).
- **K10 -- source/certificate failure.**  A primary theorem, finite identity or
  maintained-source assertion cannot be reproduced.

## 7. Registered exits

1. **EXIT P -- NORMALIZED DAI--FREED TRANSPORT CONSTRUCTED.**  A1--A9 hold;
   the line map and its scalar in \(\mathfrak N_0\) are exact, path/filling
   independent on the declared component, and their relation to Gates 690/691
   is proved.  The scheme choice remains an explicit input.
2. **EXIT R -- LINE MAP EXISTS / NORMALIZATION TORSOR REMAINS.**  The
   five-dimensional map is constructed but no admissible reference/counterterm
   choice turns it into a reproducible scalar.
3. **EXIT O -- TRANSPORT OBSTRUCTED.**  A bundle, kernel, anomaly, boundary,
   interpolation or global-holonomy obstruction defeats the line map.
4. **EXIT X -- SOURCE OR CERTIFICATE FAILURE.**

## 8. Hard stop

Even EXIT P is a theorem on a fixed compact ultrastatic family with one
declared normalization.  It does not close `S3-LOR` or `S5-BVOPEN`, does not
construct a noncompact Fock representation, does not prove gauge-parameter
independence, and does not derive the physical connection, Wilson sector,
global form, line theory, spin structure or phase scheme from the metric
bundle.

## 9. Frozen maintained sources

- `gates/600-699/RELATIVE_DETERMINANT_LINE_ETA_PHASE_GATE_v94.md` (Gate 691)
- `gates/600-699/ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md` (Gate 690)
- `gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md` (Gate 604)
- `gates/500-599/GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md` (Gate 593)
- `gates/500-599/GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md` (SC258)
- `gates/500-599/BORDISM_OBSTRUCTION_GATE_v94.md` (Gate 523)
- `gates/600-699/BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md` (Gate 600)
- `canon/FOUNDATION_CONTRACT_v94.md`

Primary mathematical sources frozen for the written proof:

- X. Dai and D. S. Freed, *Eta-Invariants and Determinant Lines*,
  arXiv:hep-th/9405012, especially the inverse-line convention, variation and
  gluing laws, and the adiabatic cylinder transport.
- D. S. Freed, *Determinant Line Bundles Revisited*,
  arXiv:dg-ga/9505002, especially equations (10)--(13), Lemma 18,
  Proposition 20 and the spin-sensitive holonomy formula.

---

# Evaluation

## 10. Verdict

**EXIT P -- NORMALIZED DAI--FREED TRANSPORT CONSTRUCTED.**

For the compact Gate-604 thermal family and the explicitly declared
normalization \(\mathfrak N_0\),

\[
 \boxed{
 \operatorname{PT}^{\rm DF}_\gamma(\ell_0^+)=\ell_W^+,
 \qquad
 \Phi^{\mathfrak N_0}_{W|0}=+1. }
\]

The result holds for every \(\beta>0\), is independent of the chosen smooth
collar-constant interpolation in the declared component, and is unchanged by
replacing the interpolation cylinder by another filling with the same
boundary data.  The reference vector and the trivial phase-counterterm class
are **new declared normalization data** authorized at this gate; they are not
derived from the metric bundle or borrowed from SC258's different reference
vacuum.

The closed-spatial value
\(\exp(2\pi i\Delta\bar\eta_\Sigma)=\omega^2\) remains a distinct
three-dimensional rho invariant.  It does not multiply the five-dimensional
answer.

## 11. One common family, not gauge equivalence

Gate 604 explicitly declares

\[
 A=A_*+a\in\mathcal A(P_\Delta),\qquad A_0=0,
\]

and the Wilson endpoint is \(A_W=A_*\).  Thus the difference
\(A_W-A_0\) is a globally defined \({\rm ad}(P_\Delta)\)-valued one-form and
the registered affine path exists.  It passes through nonflat connections and
does **not** identify the two flat holonomies by a gauge transformation or
supply a canonical unitary between Gate 690's separately presented flat
local-system Hilbert spaces.

The compact thermal pullback and the product bundle on
\(Y_\gamma\) therefore give one honest smooth family.  The collar constancy of
\(f\) gives product metrics and product connections near both boundary
components.  The boundary orientation is

\[
 \partial Y_\gamma=M_{\beta,W}\sqcup(-M_{\beta,0}),
\]

so Dai--Freed's inverse-line element has exactly the direction

\[
 \operatorname{PT}^{\rm DF}_\gamma:L_0\longrightarrow L_W.
\]

## 12. Uniform invertibility of the four-dimensional family

For each \(s\), the full self-adjoint four-dimensional Dirac operator has
chiral blocks

\[
 D_{\beta,s,+}=\partial_\tau+H_s,
 \qquad
 D_{\beta,s,-}=-\partial_\tau+H_s,
\]

and hence

\[
 D_{\beta,s,-}D_{\beta,s,+}
 =-\partial_\tau^2+H_s^2.
\]

The connection is independent of \(\tau\), so the two terms commute.  On the
bounding/antiperiodic spin circle,

\[
 -\partial_\tau^2\ge {\pi^2\over\beta^2}.
\]

Consequently

\[
 \|D_{\beta,s,+}u\|^2
 \ge {\pi^2\over\beta^2}\|u\|^2,
\]

uniformly in \(s\).  The same estimate holds for the adjoint.  Every boundary
operator is Fredholm and invertible, its chiral index is zero, and
\(L_s\cong\mathbb C\) throughout the path.  No spectral flow or boundary
kernel datum of this four-dimensional family is being primed away; the
three-dimensional spatial Hamiltonian \(H_s\) may still cross zero.

## 13. Direct five-dimensional eta computation

Write the geometric five-dimensional operator in product Clifford form.  Let
\(\mathcal R_\tau\) act on antiperiodic product spinors by
\(\tau\mapsto-\tau\), and define

\[
 \mathcal J=c(d\tau)\mathcal R_\tau.
\]

This is well-defined on the product spinor bundle with the bounding circle
spin structure; when the geometric Clifford convention has
\(c(d\tau)^2=-1\), multiply \(\mathcal J\) by the irrelevant unit phase \(i\)
to make its square one.  It sends the Matsubara mode \(n\) to \(-n-1\).  Because the
metric and \(\mathbb A_\gamma\) are independent of \(\tau\), direct Clifford
algebra gives

\[
 \mathcal J\mathscr D_{Y_\gamma,\epsilon}\mathcal J^{-1}
 =-\mathscr D_{Y_\gamma,\epsilon}.
\]

This symmetry respects the precise Dai--Freed graph domain.  Near either
boundary write

\[
 \mathscr D=c(n)(\nabla_n+B_{\partial Y}).
\]

Set \(N=c(n)\) and use the oriented full-boundary operator

\[
 B_{\partial}=B_W\oplus B_{-0}.
\]

The uniform boundary gap permits a Dai--Freed cutoff
\(0<a<\pi^2/\beta^2\), for which their finite spaces \(K^\pm(a)\) vanish and
the kernel map is the unique \(T:0\to0\).  On the remaining full-boundary
space let \(B^+:\mathcal H^+\to\mathcal H^-\) be the chiral boundary block and

\[
 U_B=B^+(B^-B^+)^{-1/2}.
\]

Its sign is

\[
 F_B=B_{\partial}|B_{\partial}|^{-1}
 =\begin{pmatrix}0&U_B^*\\ U_B&0\end{pmatrix}.
\]

The self-adjoint boundary condition is the graph

\[
 W_0=\{(\phi^+,\phi^-):\phi^-+U_B\phi^+=0\},
 \qquad
 \operatorname{Dom}\mathscr D
 =\{\psi\in H^1:\gamma\psi\in W_0\}.
\]

It is not replaced by an unqualified full-boundary \(P_{\ge0}\) slogan.  Here
\(\mathcal JN=-N\mathcal J\), while \(\mathcal J\) is constant in the normal
direction.  Comparing the two sides of
\(\mathcal J\mathscr D=-\mathscr D\mathcal J\) yields

\[
 [\mathcal J,B_{\partial Y}]=0.
\]

Thus \([\mathcal J,F_B]=0\), and \(\mathcal J\) swaps \(\mathcal H^+\) and
\(\mathcal H^-\).  Write

\[
 \mathcal J=
 \begin{pmatrix}0&J_{+-}\\J_{-+}&0\end{pmatrix},
 \qquad
 J_{+-}:\mathcal H^-\to\mathcal H^+,
 \quad J_{-+}:\mathcal H^+\to\mathcal H^-.
\]

Block multiplication gives the exact intertwiner

\[
 J_{-+}=U_BJ_{+-}U_B.
\]

For \((x,-U_Bx)\in W_0\), set \(y=-J_{+-}U_Bx\).  Then

\[
 \mathcal J(x,-U_Bx)
 =\bigl(y,J_{-+}x\bigr)
 =\bigl(y,-U_By\bigr)\in W_0.
\]

Therefore \(\mathcal J(W_0)=W_0\) on the combined boundary and it defines a
domain-preserving bijective spectral pairing.  Every nonzero
five-dimensional eigenvalue is paired with its negative, so

\[
 \eta(\mathscr D_{Y_\gamma,\epsilon})=0.
\]

It remains necessary to control the zero-mode sign; boundary-family
invertibility by itself would not prove that the five-dimensional APS
realization has zero kernel.  Instead use the same exact symmetry.  Translation
in \(\tau\) commutes with the five-dimensional operator and its APS boundary
projectors, so its kernel decomposes into antiperiodic Fourier sectors.  The
map \(\mathcal J\) sends the kernel in sector \(n\) isomorphically to the
kernel in sector \(-n-1\).  No integer solves \(n=-n-1\).  Therefore

\[
 h(\mathscr D_{Y_\gamma,\epsilon})\equiv0\pmod2
\]

for every \(\epsilon>0\), whether or not accidental paired zero modes occur.
Thus the scalar obtained after evaluating the inverse-line element in the two
independently fixed positive endpoint rays is

\[
 \tau(Y_\gamma,g_\epsilon,\mathbb A_\gamma)
 =\exp\{\pi i(\eta+h)\}=1
\]

for every \(\epsilon>0\), and therefore

\[
 \operatorname*{a-lim}_{\epsilon\to0}\tau=1.
\]

This is a calculation of the five-dimensional APS/Dai--Freed object.  It does
not infer its value from the three-dimensional eta ledger, and it does not
require a standard four-dimensional Seeley determinant or an Agmon ray.

## 14. Independent Bismut--Freed connection check

The preceding result is cross-checked directly in the positive static frame.
At a fixed \(s\), diagonalize the self-adjoint \(H_s\).  The unitary phase
one-form of the regularized logarithmic derivative is the imaginary part of

\[
 \operatorname{FP}\sum_{n\in\mathbb Z}
 \operatorname{Tr}_\Sigma
 \bigl[(H_s+i\nu_n)^{-1}\dot H_s\bigr].
\]

For every positive Matsubara pair,

\[
 \begin{aligned}
 &(H_s+i\nu)^{-1}+(H_s-i\nu)^{-1}\\
 &\hspace{2cm}=2H_s(H_s^2+\nu^2)^{-1}.
 \end{aligned}
\]

In an \(H_s\)-eigenbasis the diagonal matrix elements of the self-adjoint
\(\dot H_s\) are real.  Each conjugate-complete finite cutoff is therefore
real.  Heat/zeta continuation of this real meromorphic family remains real,
so the finite part has zero imaginary component.  No phase jump occurs because
the uniform antiperiodic gap never closes.  In the zero imaginary-counterterm
scheme \(\mathfrak N_0\),

\[
 \mathcal A^{\rm unitary}_{\rm BF}(\partial_s)=0.
\]

Dai--Freed construct the adiabatic cylinder tau as a line map, prove that it
composes by gluing, and identify it with Bismut--Freed parallel transport.
See [Dai--Freed, arXiv:hep-th/9405012](https://arxiv.org/abs/hep-th/9405012)
and [Freed, arXiv:dg-ga/9505002, equations (10)--(13), Lemma 18 and
Proposition 20](https://arxiv.org/html/dg-ga/9505002v1).  Thus the direct eta
calculation and the connection calculation evaluate the same map.  The
endpoint-frame match is explicit.  In Dai--Freed's equation (3.2), for a
cutoff below the boundary gap the canonical positive Quillen vector is

\[
 u_s={\operatorname{Det}T_s\over
          \sqrt{\det_\zeta B_s^2(a)}}
 \in\operatorname{Det}(D_{\beta,s,+}).
\]

Here the low-mode spaces are zero, so \(T_s:0\to0\) and
\(\operatorname{Det}T_s=1\).  The inverse vector
\(\ell_s^+=(u_s)^{-1}\in L_s\) is the positive unit Quillen ray.  The scheme
\(\mathfrak N_0\) declares Gate 691's independently selected positive static
ray to be this ray at both endpoints.  This is the explicit bridge used to
evaluate the inverse-line element; it is not an automatic identification and
does not define the Wilson ray by transport.

Orientation reversal at the incoming boundary dualizes its factor.  Hence the
positive full-boundary inverse-line frame is explicitly

\[
 u_{\partial}^{-1}
 =\ell_W^+\otimes(\ell_0^+)^{-1}
 \in L_W\otimes L_0^{-1}
 \cong\operatorname{Hom}(L_0,L_W).
\]

The equality \(\eta_5=0\) and the evenness of \(h_5\) therefore give coefficient
\(+1\) in this exact combined-boundary frame, rather than in an unspecified
cutoff trivialization:

\[
 \tau(Y_\gamma)=u_{\partial}^{-1},
 \qquad
 \operatorname{PT}^{\rm DF}_\gamma(\ell_0^+)=\ell_W^+.
\]

## 15. Local and global anomaly closure

For one Pati--Salam \(\mathbf{16}\), the universal degree-six anomaly form is

\[
 I_6=\bigl[\widehat A(TZ)\operatorname{ch}_{16}(F)\bigr]_6,
\]

where \(Z\) denotes the formal six-dimensional extension on which the universal
anomaly polynomial is evaluated.

Its possible terms are proportional to
\(\operatorname{Tr}_{16}F^3\) and
\(p_1(TZ)\operatorname{Tr}_{16}F\).  Tracelessness of every simple factor
gives \(\operatorname{Tr}_{16}F=0\).  For

\[
 \mathbf{16}=(\mathbf4,\mathbf2,\mathbf1)
 \oplus(\bar{\mathbf4},\mathbf1,\mathbf2),
\]

the \(SU(4)^3\) coefficients are \(+2\) and \(-2\); the two \(SU(2)\)
factors have no cubic invariant; and all cross terms contain a traceless
single-factor trace.  Hence

\[
 \boxed{I_6=0}
\]

as a differential form for the generally nonflat interpolation, not merely
at its flat endpoints.  Each \(SU(2)\) sees four doublets, so both Witten
parities are even.

At the declared faithful quotient, Gates 258 and 593 prove that the
**individual one-\(\mathbf{16}\)** Dai--Freed anomaly character is trivial by
restriction along \(K_\Delta\hookrightarrow\operatorname{Spin}(10)\).  The
deck \(\mathbb Z_3\) remains geometric/background and is not inserted as a
gauged internal symmetry.  The result does not borrow SC258's separately
chosen reference vector or its later \(3\times\mathbf{16}+\)Dirac-\(\mathbf{45}\)
field inventory.

Zero \(I_6\) makes the Bismut--Freed connection flat.  Trivial mapping-torus
character makes its holonomy one on the declared component.  Therefore two
collar-constant paths from \(A_0\) to \(A_W\) have the same transport: gluing
one to the reverse of the other produces a closed five-dimensional anomaly
cycle with phase one.  The standard holonomy construction uses a nonbounding
**parameter** circle; it is not the bounding AP thermal circle.  Here the
endpoint chiral index is zero, so the grading sign in the two spin conventions
is also trivial.

## 16. What the normalization fixes

Under a phase counterterm,

\[
 \Phi_{W|0}\longmapsto
 e^{i(S_{\rm ct}[A_W,g]-S_{\rm ct}[A_0,g])}\Phi_{W|0}.
\]

For ordinary local-covariant characteristic counterterms the displayed factor
is already one on this pair.  Both endpoints are flat, the metric is identical,
and on every static four-dimensional slice the curvature two-forms have only
three-dimensional spatial legs, so

\[
 F\wedge F=0,
 \qquad \operatorname{tr}R\wedge R=0,
 \qquad e(TM_\beta)=0.
\]

The remaining possibilities are physical choices rather than ultraviolet
subtraction accidents: a discrete line-theory theta, an independent invertible
Spin-bordism counterterm, a nonlocal holonomy functional, or an overall phase.
The first is already fixed to \(p=0\) at Gate 604; \(\mathfrak N_0\) chooses
the trivial invertible character and fixes the constant by \(\ell_0^+=+1\).
Nonlocal holonomy functionals are outside the local counterterm class.
Observer-dependent \(d\tau\wedge{\rm CS}_3\) functionals are excluded by the
four-dimensional local-covariance rule rather than silently assigned a
coefficient.

Thus Gate 692 chooses a reproducible representative of the residual
normalization torsor.  It does not claim that this representative is selected
by the metric bundle.

The registered word “classify” in A8 is satisfied here as a taxonomy of the
admissible scheme choices that can affect this benchmark.  Gate 692 does not
compute the full residual Spin-bordism character group or prove an exhaustive
classification of every invertible phase theory; choosing its trivial
character is part of \(\mathfrak N_0\).

## 17. Relation to Gates 690 and 691

The Dai--Freed map is unitary and supplies only the phase.  Combining it with
Gate 691's separately constructed modulus gives the normalized compact fermion
ratio

\[
 \frac{Z_{F,W}}{Z_{F,0}}
 =\left|\operatorname{Det}^{\rm rel}_{\rm iter,AP}
       (D_{\beta,W,+},D_{\beta,0,+})\right|e^{i0}.
\]

Its action density obeys the already-proved identity

\[
 -{1\over\beta}\log\left|{Z_{F,W}\over Z_{F,0}}\right|
 =-{1\over2\beta}\log\det_{\zeta,{\rm rel}}
   (D_{\beta,+}^*D_{\beta,+}),
\]

which is Gate 690's finite-cylinder fermionic Gaussian density.  Gauge and
ghost blocks are real in the fixed-\(\xi=1\) reduced system, so the complete
Gate-690 BV Gaussian also carries phase \(+1\).

Since the normalized five-dimensional phase number is \(+1\) for every
\(\beta>0\), its numerical phase-only thermal-exhaustion limit is also \(+1\).
No canonical limit of the determinant-line maps across different \(\beta\)
is claimed without additional inter-\(\beta\) identifications.  This does **not** construct
an absolute determinant line, implementable Bogoliubov map or Fock vacuum on
\(\mathbb R\times\Sigma\).  Those remain separate noncompact problems, and
`S3-LOR` and `S5-BVOPEN` remain open.

## 18. Obligation adjudication

| Test | Result | Evidence |
|---|---|---|
| A1 | PASS | One Gate-604 \(P_\Delta\), explicit affine collar path, product five-bundle and connection; no gauge-equivalence claim. |
| A2 | PASS | Uniform AP gap \(\pi/\beta\) makes the whole four-dimensional family and adjoint invertible. |
| A3 | PASS | Correct inverse determinant lines, boundary orientation, product spin data and adiabatic tau line map are explicit. |
| A4 | PASS | The independently fixed positive frame has zero BF phase one-form by the conjugate Matsubara logarithmic-derivative pairing. |
| A5 | PASS | Dai--Freed/Freed identify the adiabatic cylinder tau with BF parallel transport; the direct domain-preserving five-dimensional eta and even-kernel pairing give the same value. |
| A6 | PASS | \(I_6=0\), both Witten parities even, for the full nonflat interpolation. |
| A7 | PASS | The individual-\(\mathbf{16}\) faithful-quotient character is trivial; glued path/filling differences have phase one. |
| A8 | PASS | \(\mathfrak N_0\), static characteristic-form vanishing, discrete \(p=0\), the chosen trivial invertible character and excluded noncovariant/nonlocal terms are explicit.  This is a scheme taxonomy on the declared admissible class, not a computation of the full residual bordism-character group. |
| A9 | PASS | \(\Phi^{\mathfrak N_0}_{W|0}=+1\); Gate-690 modulus relation and both dimensional/noncompact firewalls are retained. |

No preregistered kill fires.  The terminal registered outcome is EXIT P.

## 19. Certificate record

Reproduction:

```powershell
python scripts/692_five_dimensional_dai_freed_transport.py
```

Terminal certificate:

- computed/static checks: **27/27**;
- maintained-source assertions: **13/13** (reported separately and not
  relabelled as computations);
- verdict: **EXIT P -- NORMALIZED DAI--FREED TRANSPORT CONSTRUCTED**;
- result: `PT_DF(W|0)=+1 in N0; closed-3d rho=omega^2 remains separate`;
- `COMMON_ID=sc692-791190c507a50b744f4e`;
- `PAYLOAD_SHA256=791190c507a50b744f4ed780f23c983529899f7d26ea3fc215e62e3bb13d6e7d`;
- script SHA-256:
  `DB48EB07D741BA8CD6BE7D5AFB464C193A936FAC595E4B4FEA7461F6BD643059`.

The first certificate invocation returned **33/33 + 10/11** solely because a
source needle tried to match TeX-delimited `one-(16)` literally.  It was
replaced by four formatting-independent phrases from the same Gate-593
paragraph; no mathematical datum, tolerance, obligation, payload or exit was
changed.  A subsequent explicit Dai--Freed equation-(3.2) Quillen-frame
assertion brought that intermediate maintained-source total to 12/12.  The
terminal adversarial audit then reclassified the analytic eta, kernel-parity,
tau, BF-transport and path/filling conclusions as sourced written theorems
rather than executable computations; added a non-tautological full-boundary
block/sign/graph calculation; and added the combined-boundary Quillen-frame
and BF/DF path-law source assertion.  The final integrity-separated totals are
**27/27 computed/static + 13/13 sourced assertions**.  The same audit removed
an unnecessary draft claim that the five-dimensional kernel vanishes: the
proved and sufficient statement is that its AP Fourier sectors pair and its
dimension is even.  The payload, common ID, verdict and normalized phase did
not change.
