# Inverse-character extension and the \(\Delta\) field equation on the Wilson complement

**Proof round 2.** This note isolates the remaining global issue in the
inverse-character-dressed Pati--Salam breaking field.  The main conclusion is
sharper than “the bundle extension is open”:

1. the holonomy-cancelled **boundary vacuum line** always has an abstract
   trivial extension over \(W\);
2. the canonical \(\mathbb Z _3\) boundary cover does not extend over \(W\);
3. individual character lines do extend on the selected root-norm branch, but
   noncanonically and generally non-flatly;
4. what is not yet constructed is the factorized realization of the trivial
   vacuum line inside the prescribed bulk Pati--Salam \((4,1,2)\) bundle, with
   the APS/root line and the gauge connection cancelling as differential
   bundle data;
5. once a bulk field bundle is supplied, the positive matched EFT has a
   finite-action weak Dirichlet solution; a solution which stays everywhere
   on the rank-one, norm-\(w\) vacuum orbit exists precisely when the dressed
   vacuum section is parallel.

The last condition is stronger than topological triviality and much stronger
than trivial boundary holonomy.

## 1. Audited inputs and notation

Let

\[
 M=S^3/T^*,\qquad
 W=\overline{X\setminus P_{E_6}},\qquad
 \partial W=-M .
\]

Thus \(W\) is the compact Wilson complement used by the relative APS
construction.  This definition is stated in
`sm_from_lorentzian_metrics_standalone_clean.tex:3684-3688` and
`interface_work/family_boundary_bulk_map.md:60-105`.

Let \(E_\Delta^M\to M\) be the boundary bundle in the
\((\mathbf4,\mathbf1,\mathbf2)\) representation, and let

\[
 L_\Delta^M:=\mathbb C\Delta _0\subset E_\Delta^M,\qquad
 \Delta _0=w\,e_{R,+}\otimes e_\ell .
\]

The Wilson holonomy preserves this line but acts on its displayed generator by

\[
 W\Delta _0=\omega\Delta _0 .
\]

Write \(\ell _2\to M\) for the inverse-character flat line,
\(\chi _2=\chi _1^{-1}\), and set

\[
 \widehat L_M
 :=\ell _2\otimes L_\Delta^M
 \subset \ell _2\otimes E_\Delta^M .
\]

The boundary tensor

\[
 \widehat\Delta _0
 =s_{\chi _2}\otimes\Delta _0
\]

is invariant because \(\chi _2\chi _1=1\).  This is exactly the construction
in `interface_work/INTERFACE_THEOREMS_SYNTHESIS.md:239-276`.  That source also
correctly records that boundary invariance alone did not yet establish a
bulk field or its equation of motion.

Two distinctions will be maintained throughout:

- \(\widehat L_M\) is the **one-dimensional vacuum line** selected by
  \(\Delta _0\);
- \(\ell _2\otimes E_\Delta^M\) is the full rank-eight field bundle.

Triviality of the first does not construct an extension, Pati--Salam
reduction, or connection on the second.

The remaining audited facts are:

- \(H_1(M;\mathbb Z)\cong\mathbb Z _3\), and flat unitary lines are
  \(H^1(M;U(1))\cong\operatorname{Tor}H^2(M;\mathbb Z)\cong\mathbb Z _3\);
  see `I3_BOUNDARY_CHARACTER_GLUE_v94.md:96-115` and
  `sm_from_lorentzian_metrics_standalone_clean.tex:6511-6518`.
- The coefficient-line and spin\(^{c}\) determinant-line labels can differ by
  inversion because multiplication by two is inversion in \(\mathbb Z _3\);
  see `interface_work/family_boundary_bulk_map.md:108-124`.
- On the selected crepant-ADE/root-norm branch, the three global classes have
  boundary discriminant images exhausting \(H^2(M;\mathbb Z)\cong\mathbb Z_3\);
  see
  `sm_from_lorentzian_metrics_standalone_clean.tex:6562-6620`.
- The bulk square and the bulk connection are not fixed by primitive boundary
  torsion.  Explicit kernel shifts preserve the boundary class while changing
  the square by \(8ab\); see
  `sm_from_lorentzian_metrics_standalone_clean.tex:3761-3785`.
- The positive matched EFT and its rank-one potential are stated in
  `M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:23-73,107-134`; the additional
  portal terms occur at lines `158-189`.  The action is explicitly a matched
  EFT with new coefficients, not a consequence of the unmodified transferred
  spectral potential (`ibid.:393-410`).

## 2. Cover extension, line extension, and vacuum-line extension

### 2.1 The cover obstruction is a closed negative result

Let \(a_2\in H^1(M;\mathbb Z _3)\) be either primitive generator; inversion
only reverses the deck generator.  The principal \(\mathbb Z _3\)-cover
extends over \(W\) exactly when

\[
 a_2\in
 \operatorname{im}\!\left[
 H^1(W;\mathbb Z _3)\longrightarrow H^1(M;\mathbb Z _3)
 \right],
\]

or equivalently when

\[
 \delta_{\mathrm{cov}}a_2=0
 \quad\text{in}\quad H^2(W,M;\mathbb Z _3).
\]

For the present \(W\),

\[
 \boxed{\delta_{\mathrm{cov}}a_2\ne0.}
\]

Hence \(S^3/Q_8\to S^3/T^*\) has no bulk threefold-cover extension.  The
cohomological statement and its equivariant-integrality proof are in
`RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md:42-93`; the same theorem appears
in `sm_from_lorentzian_metrics_standalone_clean.tex:6429-6450`.

This no-go concerns a class in \(H^1(-;\mathbb Z _3)\).  It is not a no-go for
a possibly non-flat complex line.

### 2.2 Extension of the inverse-character line

For the Bockstein of

\[
 0\longrightarrow\mathbb Z
 \xrightarrow{\times3}\mathbb Z
 \longrightarrow\mathbb Z _3
 \longrightarrow0,
\]

one has

\[
 c_1(\ell _2)=\beta(a_2)\in H^2(M;\mathbb Z).
\]

A complex line \(L_2\to W\) with \(L_2|_M\cong\ell _2\) exists if and only if

\[
 c_1(\ell _2)\in
 \operatorname{im}\!\left[
 i^*:H^2(W;\mathbb Z)\longrightarrow H^2(M;\mathbb Z)
 \right],
\]

equivalently

\[
 \delta_{\mathrm{line}}c_1(\ell _2)=0
 \quad\text{in}\quad H^3(W,M;\mathbb Z).
\]

The implication

\[
 a_2\text{ extends as a }\mathbb Z _3\text{ class}
 \Longrightarrow
 \beta(a_2)\text{ extends as an integral class}
\]

holds by naturality of \(\beta\), but the converse does not.  A non-torsion
integral lift can restrict to the torsion boundary class and cannot be the
Chern class of a flat bulk line.  This is precisely why the cover no-go and
the line question must not be conflated.

The selected root-norm construction witnesses such individual integral lifts:
its three boundary images exhaust \(\mathbb Z _3\).  Thus, **within that
selected branch and after fixing the coefficient/determinant inversion
convention, an \(L_2\) exists**.  The lift is not canonical, and the local
sources do not classify all lifts modulo
\(\ker i^*\).  This status is stated explicitly in
`interface_work/family_boundary_bulk_map.md:228-271,486-494,994-1003`.

### 2.3 The cancelled boundary vacuum line has an unconditional abstract extension

The flat holonomy of \(\widehat L_M\) is

\[
 \operatorname{Hol}_{\widehat L_M}
 =\chi _2\chi _1=1.
\]

Therefore \(\widehat L_M\) is a flat-trivial line.  The displayed
\(\widehat\Delta _0/w\) gives a parallel unit trivialization
\(\tau_M:\widehat L_M\cong M\times\mathbb C\), unique up to one constant
phase because \(M\) is connected.  Consequently

\[
 \boxed{
 \widehat L^{\mathrm{abs}}:=W\times\mathbb C,\qquad
 \widehat L^{\mathrm{abs}}|_M
 \xrightarrow[\tau_M]{\;\cong\;}
 \widehat L_M
 }
\]

is always an abstract bulk extension of the tensor vacuum line.  No
cohomology calculation beyond the boundary holonomy cancellation is needed.

This observation closes the extension question only in the category of
abstract complex lines.  It does **not** yet provide:

1. a bulk Pati--Salam bundle \(E_\Delta^W\) restricting to \(E_\Delta^M\);
2. an extension \(L_\Delta^W\subset E_\Delta^W\) of the Wilson eigenspace;
3. an identification of the prescribed APS/root lift \(L_2\) with
   \((L_\Delta^W)^*\);
4. a connection on \(E_\Delta^W\) preserving the rank-one line and cancelling
   the connection on \(L_2\).

Those are the physical factorization data.

### 2.4 Exact factorized topological criterion

Suppose factor extensions have been chosen:

\[
 L_2|_M=\ell _2,\qquad
 L_\Delta^W|_M=L_\Delta^M,\qquad
 \widehat L_W=L_2\otimes L_\Delta^W .
\]

Write

\[
 x_2=c_1(L_2),\qquad x_\Delta=c_1(L_\Delta^W).
\]

The boundary cancellation gives

\[
 i^*(x_2+x_\Delta)=0.
\]

Let \(c_1(\widehat L_W,\tau_M)\in H^2(W,M;\mathbb Z)\) be the relative
first Chern class.  Since \(H_1(M;\mathbb Z)\) is finite,
\(H^1(M;\mathbb Z)=0\).  In the long exact sequence of \((W,M)\), the map

\[
 H^2(W,M;\mathbb Z)\longrightarrow H^2(W;\mathbb Z)
\]

is therefore injective.  It follows that

\[
 \boxed{
 c_1(\widehat L_W,\tau_M)=0
 \quad\Longleftrightarrow\quad
 x_2+x_\Delta=0\ \text{in }H^2(W;\mathbb Z).
 }
\]

Thus absolute cancellation also cancels the relative obstruction for this
boundary.  Equivalently, the prescribed boundary trivialization extends to a
nowhere-zero bulk section.

If an extension \(L_\Delta^W\) is supplied, the formal choice

\[
 L_2=(L_\Delta^W)^*
\]

closes the Chern-class condition exactly.  Conversely, if the selected
APS/root line \(L_2\) is regarded as prescribed, the minimal compatible choice
is

\[
 L_\Delta^W=L_2^*.
\]

The unresolved issue is not this algebraic cancellation.  It is constructing
an embedding

\[
 j:L_2^*\hookrightarrow E_\Delta^W
\]

whose image consists of decomposable rank-one \((4,1,2)\) tensors, restricts
to \(\mathbb C\Delta _0\), and is preserved by the physical connection.  This
is the bundle form of the required Standard-Model stabilizer reduction.

## 3. Three increasingly strong notions of triviality

For a Hermitian line \((L,A)\to W\) with boundary trivialization \(\tau_M\),
the following statements are different:

| Statement | Exact test | What it gives |
|---|---|---|
| Trivial combined boundary holonomy | \(\operatorname{Hol}_{A|_M}=1\) | A parallel boundary frame only |
| Topological triviality | \(c_1(L)=0\) | Some nowhere-zero bulk section |
| Triviality relative to \(\tau_M\) | \(c_1(L,\tau_M)=0\) | A nowhere-zero section extending the specified boundary frame |
| Parallel triviality for the specified connection | \(\operatorname{Hol}_A(\gamma)=1\) for every loop \(\gamma\subset W\) | A global nowhere-zero \(A\)-parallel section |

For the present \(M\), topological and relative triviality agree once the
boundary line is trivialized, by the injectivity just proved.  Parallel
triviality remains strictly stronger.  In curvature/holonomy form it is

\[
 F_A=0
\quad\text{and}\quad
 \operatorname{Hol}_A=1.
\]

Flatness alone is insufficient when \(W\) is not simply connected, and
\(c_1(L)=0\) alone says nothing about a specified connection.  For the
factorized vacuum line,

\[
 \widehat A=A_2\otimes A_\Delta,\qquad
 F_{\widehat A}=F_{A_2}+F_{A_\Delta}|_{L_\Delta^W}.
\]

Choosing \(L_\Delta^W=L_2^*\) and the dual connection
\(A_\Delta|_{L_\Delta^W}=A_2^*\) makes
\((\widehat L_W,\widehat A)\) parallel-trivial.  Boundary cancellation alone
does not force this bulk connection matching.

## 4. The matched positive \(\Delta\) equation

Work first in the \(\Delta\)-only background of the positive Euclidean matched
EFT.  Treat \(\Delta\) as a \(2_R\times4\) complex matrix and put

\[
 X=\Delta^\dagger\Delta,\qquad
 r=\operatorname{Tr}X,\qquad
 q=\frac12\left(r^2-\operatorname{Tr}X^2\right).
\]

On a Hermitian bulk field bundle with smooth unitary connection \(A\), the
relevant action is

\[
 S_\Delta[\Delta]
 =
 \int_W
 \left(
 |D_A\Delta|^2
 +\lambda_\Delta(r-w^2)^2
 +\kappa_\Delta q
 \right)\,\mathrm{dvol},
\qquad
 \lambda_\Delta,\kappa_\Delta>0.
\]

For an independent variation of \(\Delta^\dagger\),

\[
 \frac{\partial r}{\partial\Delta^\dagger}=\Delta,
\]

and

\[
 \frac{\partial q}{\partial\Delta^\dagger}
 =r\Delta-\Delta X
 =r\Delta-\Delta\Delta^\dagger\Delta .
\]

Hence the exact Euler--Lagrange equation is

\[
 \boxed{
 D_A^*D_A\Delta
 +2\lambda_\Delta(r-w^2)\Delta
 +\kappa_\Delta
  \left(r\Delta-\Delta\Delta^\dagger\Delta\right)
 =0 .
 }
\]

With the positive Euclidean convention
\(D_A^*D_A=-D_\mu D^\mu\), this is equivalently

\[
 -D_\mu D^\mu\Delta
 +2\lambda_\Delta(r-w^2)\Delta
 +\kappa_\Delta
  \left(r\Delta-\Delta\Delta^\dagger\Delta\right)
 =0 .
\]

### Boundary conditions

For the desired fixed boundary value, the correct variational problem is
Dirichlet:

\[
 \Delta|_M=\widehat\Delta _0,\qquad
 \delta\Delta|_M=0.
\]

If the boundary value is not fixed, integration by parts instead gives the
natural covariant Neumann condition

\[
 n^\mu D_\mu\Delta|_M=0.
\]

A parallel dressed vacuum satisfies the Neumann condition automatically and
also satisfies the Dirichlet problem when its trace is
\(\widehat\Delta _0\).  APS boundary conditions belong to the fermionic Dirac
problem and should not be imposed on this second-order scalar equation.

### The full matched EFT

The displayed equation is exact on a background for which the other
\(\Delta\)-sources vanish.  In the full action of
`M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:158-237`, it acquires, schematically,

\[
 +\lambda_{\Phi\Delta}
   \operatorname{Tr}(\Phi^\dagger\Phi)\Delta
 +\lambda_R(\Phi^\dagger\Phi)_R\Delta
 +\frac{\delta V_{\rm ct}}{\delta\Delta^\dagger}
 +\frac{\delta\mathcal L_Y}{\delta\Delta^\dagger}.
\]

Thus \(\Phi=0\), vanishing fermion backgrounds, and a counterterm prescription
stationary at the chosen vacuum are part of the rank-one test.  If the gauge
field is varied as well, it must satisfy its Yang--Mills equation.  A parallel
\(\Delta\) has zero scalar gauge current, but it does not by itself prove the
remaining gauge equation.

## 5. Existence of a finite-action solution versus existence of the vacuum

### Proposition 5.1: conditional weak Dirichlet existence

Assume only that a Hermitian bulk vector bundle
\(\widehat E_\Delta^W\to W\), a smooth unitary connection \(A\), and a boundary
identification

\[
 \widehat E_\Delta^W|_M\cong\ell _2\otimes E_\Delta^M
\]

have been supplied.  Then the positive \(\Delta\)-only action has a
finite-action weak minimizer with trace \(\widehat\Delta _0\), and that
minimizer solves the displayed Euler--Lagrange equation weakly.

#### Proof

A smooth boundary section of a given bulk vector bundle has an \(H^1\)
extension: extend it through a collar and multiply by a cutoff.  Hence the
affine Dirichlet space is nonempty.

The singular-value identity in
`M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:120-134` gives \(q\ge0\), so the
potential is nonnegative.  Moreover

\[
 (r-w^2)^2\ge\frac12r^2-w^4,
\]

and therefore the action controls the \(L^4\) norm as well as the covariant
\(H^1\) seminorm.  A minimizing sequence has a weakly convergent \(H^1\)
subsequence and a strongly \(L^2\), hence almost-everywhere, convergent
subsequence.  The kinetic term is weakly lower semicontinuous; the
nonnegative continuous potential is lower semicontinuous by Fatou's lemma.
The weak limit retains the fixed trace and minimizes the action.  Compactly
supported variations give the weak field equation. \(\square\)

Because the \(W\) used here is compact, finite \(H^1\) action is the relevant
notion of finite action.  A noncompact ALE version would require additional
decay/normalizability conditions that are not supplied by the present
sources.  Smoothness of the weak minimizer is a standard semilinear elliptic
regularity question; it is not needed for the topological conclusion and is
not claimed as an audited framework theorem here.

This proposition is an existence theorem for **some** field configuration.
It does not say that the solution stays on the symmetry-breaking vacuum orbit.

### Proposition 5.2: exact test for the constant rank-one vacuum

Let \(\Delta_v\) be a section which is pointwise rank one and satisfies
\(r=w^2\) everywhere.  Then

\[
 \Delta_v\Delta_v^\dagger\Delta_v=r\Delta_v,
\]

so every algebraic potential term in the \(\Delta\)-only field equation
vanishes.  The equation reduces to

\[
 D_A^*D_A\Delta_v=0.
\]

Since \(|\Delta_v|^2=w^2\) is constant, the Bochner identity implies

\[
 D_A^*D_A\Delta_v=0
\quad\Longleftrightarrow\quad
D_A\Delta_v=0.
\]

Consequently

\[
 \boxed{
 \text{a pointwise rank-one, norm-\(w\) vacuum solves the scalar equation}
 \iff
 \text{it is a global parallel section.}
 }
\]

When it exists, its action is zero and it is an absolute global minimizer,
because all terms in \(S_\Delta\) are nonnegative.  If the induced dressed
connection has nontrivial holonomy, no such pure-vacuum solution exists.  The
Dirichlet minimizer from Proposition 5.1 must then leave the vacuum orbit
somewhere (or pay positive gradient energy), and its action is positive.

This proves why “constant” cannot mean constant components in a convenient
boundary frame.  In a gauge bundle it must mean covariantly constant.

## 6. Strongest theorems

### Theorem U: unconditional statement from the present audited data

For the common boundary \(M=S^3/T^*\):

1. \(\widehat L_M=\ell _2\otimes\mathbb C\Delta _0\) has trivial flat
   holonomy and the boundary tensor \(\widehat\Delta _0\) is parallel;
2. after choosing that parallel boundary trivialization, the vacuum line has
   the abstract bulk extension \(W\times\mathbb C\);
3. the nonextension of \(S^3/Q_8\to S^3/T^*\) does not obstruct this abstract
   line extension or the selected non-flat root-line extensions;
4. the matched positive \(\Delta\)-sector has the Euler--Lagrange equation
   derived above;
5. any solution lying everywhere on the rank-one, norm-\(w\) orbit must be a
   global parallel section.

Items 1--2 do not construct the full Pati--Salam field bundle or embed the
abstract line in it.

### Theorem C: minimal conditional global-vacuum theorem

Assume:

1. a bulk faithful Pati--Salam bundle \(P_{\rm PS}^W\) and its associated
   \(E_\Delta^W=P_{\rm PS}^W\times_{(4,1,2)}\mathbb C^8\) extend the prescribed
   boundary field bundle;
2. the selected inverse-character APS/root line \(L_2\to W\) restricts to
   \(\ell _2\);
3. there is a decomposable rank-one line embedding
   \[
   j:L_2^*\hookrightarrow E_\Delta^W
   \]
   restricting to \(\mathbb C\Delta _0\subset E_\Delta^M\);
4. the Pati--Salam connection preserves \(j(L_2^*)\), and its induced
   connection is the dual of the chosen connection on \(L_2\);
5. the other matched-EFT fields and counterterms are stationary in the
   \(\Delta\) direction at the proposed background.

Then

\[
 \widehat L_W=L_2\otimes j(L_2^*)\cong W\times\mathbb C
\]

is parallel-trivial, and the evaluation section gives

\[
 \widehat\Delta=w\,\mathrm{id}_{L_2}
\in\Gamma(\widehat L_W)
\subset\Gamma(L_2\otimes E_\Delta^W).
\]

It has boundary value \(\widehat\Delta _0\), is smooth and finite-action,
solves the \(\Delta\) Euler--Lagrange equation, and is the zero-action global
minimum of the positive \(\Delta\)-sector.  If the remaining stabilizer
connection also solves its Yang--Mills equation, the pair solves the
source-free bosonic gauge-\(\Delta\) equations. \(\square\)

The theorem uses the smallest factorized datum possible: a single embedded
dual line.  It does not require an extending \(\mathbb Z _3\) cover.

### Conditional no-go

For any proposed factorized bulk realization, either of the following is a
decisive obstruction:

\[
 c_1(L_2\otimes L_\Delta^W,\tau_M)\ne0
\quad\Longrightarrow\quad
\text{no nowhere-zero extension of the specified vacuum line},
\]

or

\[
 \operatorname{Hol}_{A_2\otimes A_\Delta}\ne1
\quad\Longrightarrow\quad
\text{no global parallel rank-one vacuum}.
\]

The first is topological; the second is differential.  Neither obstruction is
computed by the boundary cancellation alone.  The current files contain no
construction of the embedding \(j\) or proof of the dual-connection condition,
so the global physical condensate is not yet unconditional.  Conversely, the
abstract boundary tensor line itself is not obstructed.

## 7. Exact missing datum

The remaining datum can be packaged as

\[
 \mathfrak B_\Delta
 =
 (P_{\rm PS}^W,A_{\rm PS};
  L_2,A_2;
  j:L_2^*\hookrightarrow E_\Delta^W),
\]

subject to

\[
 \begin{aligned}
 &i^*L_2\cong\ell _2,\\
 &i^*j(L_2^*)=\mathbb C\Delta _0,\\
 &j(L_2^*)\text{ consists of decomposable rank-one tensors},\\
 &j^*A_{\rm PS}=A_2^*,\\
 &\text{the other EFT source derivatives vanish at }\widehat\Delta .
 \end{aligned}
\]

In cohomology and connection language, the required checks are

\[
 i^*x_2=c_1(\ell _2),\qquad
 x_\Delta=-x_2,
\]

\[
 F_{A_2}+F_{A_\Delta}|_{j(L_2^*)}=0,
\qquad
 \operatorname{Hol}(A_2\otimes A_\Delta)=1.
\]

The root-norm construction supplies candidates for \(x_2\); it does not
supply the embedding or the connection equations.  This is the exact datum
needed to turn the automatic abstract trivial extension into the physical
\((4,1,2)\) condensate.

## 8. Proof-obligation ledger

| ID | Obligation | Status | Exact discharge condition |
|---|---|---|---|
| \(E_{\rm bdry}\) | Cancel the Wilson phase on the selected vacuum line | **Closed** | \(\chi _2\chi _1=1\) |
| \(E_{\rm abs}\) | Extend the cancelled tensor line abstractly | **Closed** | Use \(W\times\mathbb C\) with the boundary trivialization \(\tau_M\) |
| \(E_{\rm cov}\) | Extend the canonical \(T^*/Q_8\) cover | **Closed negative** | Impossible for current \(W\): \(\delta_{\rm cov}a_2\ne0\) |
| \(E_{\rm line}\) | Extend \(\ell _2\) as a complex line | **Exists on selected root branch; noncanonical** | Choose \(x_2\in H^2(W;\mathbb Z)\) with \(i^*x_2=c_1(\ell _2)\); classify choices modulo \(\ker i^*\) if canonicity is desired |
| \(E_{\rm PS}\) | Extend the physical Pati--Salam \(\Delta\) bundle and Wilson ray | **Open** | Construct \(P_{\rm PS}^W\) and \(j:L_2^*\hookrightarrow E_\Delta^W\) with the stated boundary value and rank-one image |
| \(E_{\rm diff}\) | Make the factorized tensor connection parallel-trivial | **Open** | Prove \(j^*A_{\rm PS}=A_2^*\), equivalently vanishing combined curvature and global holonomy |
| \(E_{\rm PDE}\) | Produce a finite-action scalar solution after the bundle is fixed | **Closed conditionally** | Proposition 5.1 gives a weak Dirichlet minimizer |
| \(E_{\rm vac}\) | Make that solution the everywhere rank-one SM-breaking vacuum | **Open precisely at \(E_{\rm PS}+E_{\rm diff}\)** | Apply Theorem C |
| \(E_{\rm coupled}\) | Solve the full gauge/scalar system | **Open** | Add the stabilizer Yang--Mills equation and verify all portal, Yukawa, and counterterm source derivatives |
| \(E_{\rm origin}\) | Derive the positive potential from the unmodified \(Y^{14}\) spectral action | **Open** | Provide an operator-level matching calculation; Gate 342 currently declares \(w,\lambda_\Delta,\kappa_\Delta\) and related coefficients as matched-EFT inputs |

## 9. Consequence for a standalone paper

A standalone paper can now make the following exact claim:

> The inverse boundary character cancels the Wilson phase and makes the
> selected boundary vacuum line flat-trivial.  That tensor line has an
> automatic abstract bulk extension.  If the chosen APS/root lift is realized
> as the dual of a connection-preserved, decomposable line in the bulk
> Pati--Salam \((4,1,2)\) bundle, the positive matched EFT admits a smooth
> zero-action parallel rank-one solution with the prescribed boundary value.
> Without that factorized bulk reduction and dual-connection datum, the
> positive action still has a conditional weak Dirichlet minimizer, but the
> framework has not proved that it is the global SM-breaking condensate.

The paper must then state separately that the positive rank-one action is a
matched EFT completion.  Identifying it with dynamics derived from the
unmodified \(Y^{14}\) spectral action remains a different proof obligation.
