# Independent allowed-coefficient RG gate (v94)

**Gate:** 741  
**Date:** 2026-08-28  
**Verification:** `scripts/741_independent_allowed_coefficient_rg.py`  
**Dependency:** Gate 736 and Gate 740 `EXIT O`

## 0. Executive verdict

**EXIT S -- EXACT SYMMETRY-BLOCK CLOSURE; NUMERICAL RG OBSTRUCTED.**

The exact deck grading gives a genuine all-orders RG theorem: in an
anomaly-free, deck-covariant renormalisation prescription, the Majorana,
Dirac and kinetic masks of Gate 736 are invariant subspaces.  A coefficient
of a forbidden operator has zero beta function when every charged
coefficient/spurion is zero.  This protects the zeros.

It does not determine the RG vector field inside the neutral subspace.
Consequently

\[
 \alpha=M_{\tau\mu},\quad \beta=M_{ee},\qquad a,b,c,
\]

and the six diagonal kinetic counterterm directions have independent flows.
No deck Ward identity makes \(\alpha=\beta\), fixes \(a:b:c\), or makes the
family anomalous dimensions equal.  Gate 740 does not select one complete
RG-active scalar/spurion action, so programme-specific one-loop coefficients
cannot be computed without inventing a model.

There is a useful but strictly conditional one-Higgs SM+3N corollary.  With
canonical fields and all three right-handed neutrinos active, it gives

\[
 16\pi^2\frac{d}{dt}\log\frac{\beta}{\alpha}
 =2|y_a|^2-|y_b|^2-|y_c|^2 .
\]

This is not the selected programme dynamics.  In particular it must not be
evolved over \(\log(\Lambda/M_3)\): that is an unbroken Pati--Salam interval,
outside the low-energy SM+3N domain.

## 1. Frozen dependency boundary

### 1.1 What Gate 736 actually proves

Gate 736 fixes the following and nothing stronger:

- the three-family fixed-background Pati--Salam matter content and regular
  deck charges (`DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md`, lines 45--66);
- independent diagonal \(L=(4,2,1)\) and \(R=(\bar4,1,2)\) kinetic classes
  (`ibid.`, lines 149--167);
- no unbroken Pati--Salam fermion mass, so both displayed mass textures are
  broken/descended operators (`ibid.`, lines 169--179);
- the general scalar/Yukawa neutrality rules, while refusing to guess missing
  scalar representations or deck charges (`ibid.`, lines 181--196);
- two independent neutral Majorana structures, \(M_{\tau\mu}\) and \(M_{ee}\)
  (`ibid.`, lines 198--225);
- three independent Dirac slots \(a,b,c\) (`ibid.`, lines 227--242).

The payload records `optional_scalar_basis_complete=false` and explicitly
demotes every allowed coefficient ratio, phase and wave-function universality
(`ibid.`, lines 369--382).

### 1.2 Gate 740 obstruction

Gate 740 freezes an input-sufficiency obstruction rather than a unique scalar
theory.  The archive contains inequivalent transferred, field-minimal,
optional-renormalisable and later two-sector scalar narratives.  It does not
commit, in one phase, all of:

1. scalar/spurion representations and deck charges;
2. the complete gauge-invariant operator basis and tensor contractions;
3. kinetic and coupling normalisations;
4. the vacuum alignment and the unbroken/broken deck interpretation;
5. the mass spectrum and threshold ordering;
6. a subtraction scheme and matching prescription.

In particular the monolith symbol \(M_R=y_M\langle\nu_R\rangle\) is not by
itself a committed four-dimensional gauge-invariant cubic.  The audited
Pati--Salam representation ledger rules out an \(RR\Delta\) singlet in the
minimal carrier branch; a quadratic \(\Delta\Delta\) carrier is
higher-dimensional (Gate 308,
`gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md`, lines
27--52 and 120--182).  The monolith does combine component-Wilson and family
charges as \(c_i=c_{\rm gauge}+q_i\) (paper, lines 32534--32543), while the
older action audit establishes that they are distinct actions whose
identification is an input.  What is missing is the scalar/spurion lift of
that diagonal action, its total charge, the VEV stabilizer and the
operator-level reconciliation: the scalar-16 \(\nu_R\) component is assigned Wilson
phase \(\omega^2\) (paper, lines 23105--23134), but no ledger says how that
phase relates to Gate 736's exact family grading.  Its VEV may therefore break
the exact deck premise or require a separately declared diagonal action; Gate
741 cannot choose between them.

Therefore Gate 740 licenses no extra named scalar/spurion coupling for an
explicit Gate-741 beta function.  No scalar representation, deck charge,
interaction tensor or threshold is added here.  Neutral scalar monomials
remain admissible abstract coordinates, but their beta functions are not
enumerable from the frozen data.

### 1.3 Scope

The exact theorem below assumes:

- the Gate-736 fixed-background perturbative local EFT;
- an exact, non-anomalous deck \(\mathbb Z_3\) Ward identity;
- a deck-covariant regulator, subtraction and finite renormalisation scheme;
- no charged VEV or fixed charged spurion in the phase being evolved;
- a fixed EFT field content between thresholds.

It is not a nonperturbative theorem and does not close `S3-LOR` or
`S5-BVOPEN`.

## 2. Coefficient ledger

Use \(D=\mu\,d/d\mu=d/dt\), \(t=\log\mu\).  In the ordered family basis
\((\tau,\mu,e)\), Gate 736 gives

\[
M_R=\begin{pmatrix}0&\alpha&0\\ \alpha&0&0\\0&0&\beta\end{pmatrix},
\qquad
m_D=\begin{pmatrix}0&0&a\\0&b&0\\c&0&0\end{pmatrix}.
\tag{2.1}
\]

Gate 736's \(a,b,c\) are descended mass coefficients.  In the unbroken
one-Higgs corollary of Section 6 introduce distinct dimensionless Yukawa
symbols \(y_a=\sqrt2a/v\), \(y_b=\sqrt2b/v\), and
\(y_c=\sqrt2c/v\).  If a running broken-phase VEV is used,
\(D\log m_{D,I}=D\log Y_{\nu,I}+D\log v\); that scheme-dependent common term
must be included rather than silently identifying mass and Yukawa RGEs.

For each irreducible Pati--Salam Weyl component introduce the diagonal kinetic
coordinates

\[
 K_L=\operatorname{diag}(K_{L\tau},K_{L\mu},K_{Le}),\qquad
 K_R=\operatorname{diag}(K_{R\tau},K_{R\mu},K_{Re}).
\tag{2.2}
\]

These six \(K\)'s are independent allowed counterterm directions, but they
are redundant field-redefinition directions rather than six new physical
observables.  A comparison of \(\alpha\) and \(\beta\), or of \(a,b,c\), is
meaningful only after canonical normalization in a declared scheme.

The eleven Gate-736 coordinates are therefore five texture coefficients plus
six redundant kinetic coordinates.  Gauge, theta, curvature and vacuum
couplings are spectators for the flavour question and are not relabelled as
predictions here.

### 2.1 Gate-740 conditional scalar/spurion supports

Gate 740 licenses three representation-level subsets, not one simultaneous
active action:

1. two continuous Pati--Salam singlet Yukawa channels through
   \(\Phi(1,2,2)\) and optional \(H_{15}(15,2,2)\);
2. six continuous component channels involving a \(\chi\)-type mediator;
3. the rank-four higher-dimensional projector support
   \[
   1,\quad R_\Delta/\Lambda_*^2,\quad C_\Delta/\Lambda_*^2,\quad
   R_\Delta C_\Delta/\Lambda_*^4.
   \tag{2.3}
   \]

Their only honest RG equations before a branch is selected are

\[
 D\mathbf Y_A=\boldsymbol\beta_A(mathbf Y,g,\lambda,C),\qquad
 D C_p=\sum_q\gamma_{pq}C_q+S_p,
\tag{2.4}
\]

where \(A\) runs over whichever Yukawa channels are actually active and
\(p,q\) run over the chosen EFT operator basis.  The matrices
\(\boldsymbol\beta_A,\gamma_{pq}\) and possible source terms \(S_p\) are
model-, scheme- and threshold-dependent.  Gate 740 supplies neither their
deck filter nor the scalar potential needed to calculate them.  Displayed
interface numbers such as a matching quartic are boundary data, not a beta
function.  Accordingly the complete active coupling set licensed for a
Gate-741 numerical flow is empty even though these conditional operator
supports are real.

## 3. All-orders selection-rule theorem

Let \(g^A\) denote all local couplings, including coefficients that are set to
zero, and let \(q_A\in\mathbb Z_3\) be the compensating deck charge of the
associated local operator.  Deck covariance of the renormalised effective
action implies equivariance of the RG vector field,

\[
 \beta^A(\omega^{q_B}g^B)=\omega^{q_A}\beta^A(g),
 \qquad \omega^3=1.
\tag{3.1}
\]

If every non-neutral coupling/spurion vanishes, every monomial available to a
counterterm has total charge zero.  Hence

\[
 \left.\beta^A\right|_{g^{q\ne0}=0}=0
 \quad(q_A\ne0).
\tag{3.2}
\]

Internal contractions do not change this conclusion because the two ends of
an internal line carry opposite charge.  Equation (3.2) is loop-order
independent.  It proves:

1. the four forbidden symmetric Majorana classes remain absent;
2. the six complementary Dirac entries remain absent;
3. the kinetic and anomalous-dimension matrices remain diagonal in the deck
   character basis.

It does **not** say that a neutral coefficient has a multiplicative beta
function.  Neutral operators can mix with other neutral operators, and an
allowed coefficient set to zero can be additively sourced.  For example,

\[
 D\alpha=F_\alpha(\alpha,\beta,a,b,c,K,g,\lambda,s),\qquad
 D\beta=F_\beta(\alpha,\beta,a,b,c,K,g,\lambda,s)
\tag{3.3}
\]

are independent deck-neutral functions.  The same is true of \(F_a,F_b,F_c\)
and the six kinetic beta functions.  Deck symmetry constrains their masks,
not their numerical equality.

If a charged spurion \(s_r\) is introduced, the correct theorem is graded
closure: a formerly forbidden coefficient can occur only multiplied by
spurions whose total charge compensates its operator charge.  Replacing such
a spurion by a nonzero VEV changes the phase and the premise; it is not a
radiative violation of (3.2).

## 4. Canonical normalization and every independent rate

Write hatted coefficients for a possibly noncanonical Wilsonian basis and

\[
 \kappa_F=D\log K_F .
\tag{4.1}
\]

For a monomial with field-incidence numbers \(N_{IF}\), its canonical
coefficient and logarithmic rate are

\[
 C_I^{\rm can}=\widehat C_I\prod_F K_F^{-N_{IF}/2},\qquad
 \Omega_I:=D\log C_I^{\rm can}
 =\rho_I-\frac12\sum_F N_{IF}\kappa_F,
\quad
 \rho_I:=D\log\widehat C_I .
\tag{4.2}
\]

This formula is a change of coordinates, not a loop calculation.  Scalar or
spurion legs must be added to \(N_{IF}\) once Gate 740 is replaced by a
complete model.

In the two-component Weyl convention the frozen fermion incidences are:

| coefficient | fermion legs | fermion-leg part of canonical logarithmic rate |
|---|---|---|
| \(\alpha\) | \(R_\tau R_\mu\) | \(\rho_\alpha-(\kappa_{R\tau}+\kappa_{R\mu})/2\) |
| \(\beta\) | \(R_eR_e\) | \(\rho_\beta-\kappa_{Re}\) |
| \(a\) | \(L_\tau R_e\) | \(\rho_a-(\kappa_{L\tau}+\kappa_{Re})/2\) |
| \(b\) | \(L_\mu R_\mu\) | \(\rho_b-(\kappa_{L\mu}+\kappa_{R\mu})/2\) |
| \(c\) | \(L_eR_\tau\) | \(\rho_c-(\kappa_{Le}+\kappa_{R\tau})/2\) |

If the scalar carriers/VEVs have already been absorbed into the descended
coefficients, the displayed rows give the complete field-normalisation term.
For an explicit dynamical scalar/spurion completion define
\(\Delta N_s^{IJ}=N_{Is}-N_{Js}\); every ratio below must additionally contain

\[
 -\frac12\sum_{s\in\text{scalar/spurion fields}}
 \Delta N_s^{IJ}\kappa_s .
\tag{4.2a}
\]

Different carriers for two neutral entries need not cancel.  Thus the
fermion-leg contribution to the Majorana ratio is

\[
D\log\frac{\alpha^{\rm can}}{\beta^{\rm can}}
=\rho_\alpha-\rho_\beta
-\frac12(\kappa_{R\tau}+\kappa_{R\mu}-2\kappa_{Re})
-\frac12\sum_s\Delta N_s^{\alpha\beta}\kappa_s,
\tag{4.3}
\]

and the three independent Dirac ratios obey

\[
\begin{aligned}
D\log\frac{a^{\rm can}}{b^{\rm can}}
 &=\rho_a-\rho_b-\frac12(
 \kappa_{L\tau}-\kappa_{L\mu}+\kappa_{Re}-\kappa_{R\mu})
 -\frac12\sum_s\Delta N_s^{ab}\kappa_s,\\
D\log\frac{a^{\rm can}}{c^{\rm can}}
 &=\rho_a-\rho_c-\frac12(
 \kappa_{L\tau}-\kappa_{Le}+\kappa_{Re}-\kappa_{R\tau})
 -\frac12\sum_s\Delta N_s^{ac}\kappa_s,\\
D\log\frac{b^{\rm can}}{c^{\rm can}}
 &=\rho_b-\rho_c-\frac12(
 \kappa_{L\mu}-\kappa_{Le}+\kappa_{R\mu}-\kappa_{R\tau})
 -\frac12\sum_s\Delta N_s^{bc}\kappa_s.
\end{aligned}
\tag{4.4}
\]

For the six kinetic coordinates themselves,

\[
 D K_F=\beta_{K_F},\qquad
 D\log\frac{K_F}{K_G}=\kappa_F-\kappa_G.
\tag{4.5}
\]

No equality among the \(\kappa_F\)'s follows from deck \(\mathbb Z_3\).
After the conventional scale-dependent field redefinition \(K_F\mapsto1\),
their content is carried by the six diagonal anomalous dimensions.  Equations
(4.2)--(4.4) are precisely why an unnormalised equality of mass-matrix entries
is not an RG statement.

The \(K_L,K_R\) of Gate 736 multiply complete irreducible Pati--Salam
multiplets.  At Pati--Salam breaking they split into Standard-Model-component
wave-function factors and receive finite matching corrections.  One must
match and recanonicalize those component fields; the six unbroken-phase
coordinates cannot be continued unchanged as six low-energy observables.

## 5. Ratios, phases and invariant submanifolds

### 5.1 Fixed-ratio theorem

For any two canonical complex coefficients with \(C_j\ne0\),

\[
 D\left(\frac{C_i}{C_j}\right)
 =\frac{\beta_i C_j-C_i\beta_j}{C_j^2}.
\tag{5.1}
\]

Assuming the RG initial-value problem has a unique local solution, the
fixed-ratio surface \(C_i=r_0C_j\) is invariant if and only if the RG vector
field is tangent to it:

\[
 \boxed{\left.(\beta_i-r_0\beta_j)\right|_{C_i=r_0C_j}=0.}
\tag{5.2}
\]

This is the necessary and sufficient condition.  In particular,

\[
 \alpha=\beta\ \hbox{ is RG invariant}
 \Longleftrightarrow
 \left.(\beta_\alpha-\beta_\beta)\right|_{\alpha=\beta}=0
\tag{5.3}
\]

in the same canonical basis and EFT phase.  Deck neutrality of both terms
does not imply (5.3).  An allowed zero \(C_i=0\) is invariant if and only if
\(\beta_i|_{C_i=0}=0\); unlike a forbidden charged zero, this condition is not
automatic.

### 5.2 Magnitudes and phases

For nonzero coefficients,

\[
\begin{aligned}
D\log\left|\frac{C_i}{C_j}\right|
 &=\operatorname{Re}\left(\frac{\beta_i}{C_i}
                         -\frac{\beta_j}{C_j}\right),\\
D\arg\left(\frac{C_i}{C_j}\right)
 &=\operatorname{Im}\left(\frac{\beta_i}{C_i}
                         -\frac{\beta_j}{C_j}\right).
\end{aligned}
\tag{5.4}
\]

The magnitude-equality surface is invariant if and only if

\[
 \left.\operatorname{Re}
 (\overline C_i\beta_i-\overline C_j\beta_j)
 \right|_{|C_i|=|C_j|}=0.
\tag{5.5}
\]

A fixed relative phase additionally requires the imaginary equation in
(5.4) to vanish along the trajectory.

Complex entry equality is not rephasing invariant.  Independent diagonal
field rephasings commute with the deck action.  The five coefficient-phase
incidence rows for \((\alpha,\beta,a,b,c)\) have exact rank five against the
six fermion field phases, so these five isolated phases contain no physical
rephasing invariant before scalar/spurion or other Yukawa interactions fix a
phase convention.  Magnitudes survive unitary rephasings, but still require
canonical normalization and are not protected by deck symmetry.

### 5.3 Kinetic equalities

The surface \(K_F=K_G\) is invariant if and only if

\[
 \left.(\beta_{K_F}-\beta_{K_G})\right|_{K_F=K_G}=0,
\tag{5.6}
\]

equivalently \(\kappa_F=\kappa_G\) on that surface.  An enhanced family
symmetry or an explicitly symmetric action can impose this; the regular
deck representation alone cannot.

## 6. Conditional one-Higgs SM+3N corollary

This subsection assumes, in addition to Gate 736:

1. the low-energy Standard Model with one Higgs doublet and three singlet
   right-handed neutrinos;
2. canonical fields in a mass-independent one-loop scheme;
3. \(Y_e=\operatorname{diag}(y_\tau,y_\mu,y_e)\) in the same ordered basis;
4. all three \(N\)'s are active and no extra scalar/spurion coupling is active;
5. with left-handed index on the left,
   \[
   Y_\nu=\begin{pmatrix}0&0&y_a\\0&y_b&0\\y_c&0&0\end{pmatrix},
   \qquad (y_a,y_b,y_c)=\frac{\sqrt2}{v}(a,b,c).
   \tag{6.0}
   \]

The standard one-loop equations in this convention are

\[
\begin{aligned}
16\pi^2 D Y_\nu
 &=\frac32(H_\nu-H_e)Y_\nu+(T-G_\nu)Y_\nu,\\
16\pi^2 D M_R
 &=H_N^T M_R+M_RH_N,
\end{aligned}
\tag{6.1}
\]

where \(H_\nu=Y_\nu Y_\nu^\dagger\),
\(H_e=Y_eY_e^\dagger\), \(H_N=Y_\nu^\dagger Y_\nu\),

\[
T=\operatorname{tr}(3H_u+3H_d+H_\nu+H_e),\qquad
G_\nu=\frac9{20}g_1^2+\frac94g_2^2.
\tag{6.2}
\]

Equation (6.1) is the Gate-341 convention and is a specialization of the
primary general/seesaw RGE literature cited in Section 9.

For the antidiagonal texture,

\[
H_\nu=\operatorname{diag}(|y_a|^2,|y_b|^2,|y_c|^2),\qquad
H_N=\operatorname{diag}(|y_c|^2,|y_b|^2,|y_a|^2).
\tag{6.3}
\]

The three independent Dirac coefficients therefore obey

\[
\begin{aligned}
16\pi^2D y_a&=\left[\frac32(|y_a|^2-|y_\tau|^2)+T-G_\nu\right]y_a,\\
16\pi^2D y_b&=\left[\frac32(|y_b|^2-|y_\mu|^2)+T-G_\nu\right]y_b,\\
16\pi^2D y_c&=\left[\frac32(|y_c|^2-|y_e|^2)+T-G_\nu\right]y_c.
\end{aligned}
\tag{6.4}
\]

Thus their one-loop phases are constant in this restricted branch, while

\[
16\pi^2D\log\frac{y_a}{y_b}
=\frac32\left(|y_a|^2-|y_b|^2-|y_\tau|^2+|y_\mu|^2\right),
\tag{6.5}
\]

with the other two ratios obtained cyclically.  For example, \(y_a=y_b\) is
tangent only if \(|y_\tau|=|y_\mu|\) along the equality trajectory.  The SM
charged-lepton Yukawas do not satisfy that condition.

For the Majorana entries, exact matrix multiplication gives

\[
\begin{aligned}
16\pi^2D\alpha&=(|y_b|^2+|y_c|^2)\alpha,\\
16\pi^2D\beta&=2|y_a|^2\beta,\\
16\pi^2D\log\frac{\beta}{\alpha}
 &=2|y_a|^2-|y_b|^2-|y_c|^2.
\end{aligned}
\tag{6.6}
\]

Hence \(\alpha=\beta\) is tangent along a particular SM+3N trajectory if
and only if

\[
 2|y_a|^2=|y_b|^2+|y_c|^2
\tag{6.7}
\]

holds at every scale on that trajectory.  Equality at one scale plus (6.7)
at only that scale is not a global theorem.  The real multiplicative rates in
(6.6) leave \(\arg(\beta/\alpha)\) constant at one loop in this branch.

This corollary is not the selected programme dynamics.  Extra scalars can
alter (6.1), and because \(\alpha\) and \(\beta\) are two neutral operator
classes the full scalar branches can mix them.  Gate 341 licenses its SM+3N
system only below the Pati--Salam matching scale and, for the Majorana
equation, above the active-\(N\) thresholds.  With the committed
\(M_R\sim M_3\), that overlap may be threshold-local or empty.  The tempting
SM+3N leading log from \(M_3\) to \(\Lambda\) must not be evolved over the
unbroken Pati--Salam interval.  No Gate-741 numerical leading-log prediction
is therefore quoted.

## 7. EFT phases and thresholds

Let \(\Phi_k(t)\) be the RG flow in EFT phase \(k\), and let
\(\mathcal M_k\) be the matching map at threshold \(\mu_k\):

\[
 C^{(k-1)}(\mu_k)=\mathcal M_k[C^{(k)}(\mu_k)].
\tag{7.1}
\]

### Threshold theorem

A relation submanifold \(\mathcal H\) is preserved through the entire
piecewise-EFT evolution if and only if:

1. every within-phase beta vector is tangent to the appropriate
   \(\mathcal H_k\); and
2. every matching map sends it into the next one,
   \(\mathcal M_k(\mathcal H_k)\subseteq\mathcal H_{k-1}\).

For additive matching in a common canonical basis,

\[
 \alpha^-=\alpha^++\Delta_\alpha,qquad
 \beta^-=\beta^++\Delta_\beta,
\tag{7.2}
\]

pre-threshold equality is preserved precisely when
\(\Delta_\alpha=\Delta_\beta\).  With finite wave-function matching, (7.2)
must first be converted to the same canonical basis.  Deck-covariant neutral
thresholds preserve the forbidden masks, but they need not preserve equality
inside the neutral sector.

Sequential heavy-neutrino thresholds replace parts of \(M_R,Y_\nu\) by
Weinberg-operator coefficients.  The running variables, phase conventions and
even the dimension of the active matrix change.  Therefore an
\(\alpha/\beta\) equation cannot simply be continued below a threshold.

### 7.1 Exact Takagi blocks and the admissible threshold order

For nonzero \(\alpha,\beta\), the texture itself fixes

\[
 M_R^\dagger M_R
 =\operatorname{diag}(|\alpha|^2,|\alpha|^2,|\beta|^2),
\qquad
 \operatorname{sing}(M_R)=(|\alpha|,|\alpha|,|\beta|).
\tag{7.3}
\]

The \(\tau\)-\(\mu\) sector is therefore an exactly degenerate
two-dimensional Takagi block.  The deck action is represented within that
block; selecting one arbitrary Takagi vector and integrating it out before
the other is basis-dependent and deck-noncovariant.  The pair must be matched
out together.  If \(|\alpha|=|\beta|\), all three singular values coincide and
the pair and singleton matching maps occur at the same physical threshold,
with no intervening RG interval.  They remain distinct deck-invariant
subspaces; degeneracy does not license arbitrary three-dimensional Takagi
mixing.

For the canonical descendant matrices, integrating the whole pair and
singleton at tree level gives the exact algebraic structures

\[
 m_D M_R^{-1}m_D^T
 =\begin{pmatrix}
 a^2/\beta&0&0\\
 0&0&bc/\alpha\\
 0&bc/\alpha&0
 \end{pmatrix},
 \qquad
 Y_\nu M_R^{-1}Y_\nu^T
 =\begin{pmatrix}
 y_a^2/\beta&0&0\\
 0&0&y_by_c/\alpha\\
 0&y_by_c/\alpha&0
 \end{pmatrix}.
\tag{7.4}
\]

Thus the singleton supplies the \(\tau\tau\) Weinberg entry proportional to
\(a^2/\beta\), while the degenerate pair jointly supplies the
\(\mu e/e\mu\) entries proportional to \(bc/\alpha\).  Overall signs and Higgs
factors follow the chosen Weinberg-operator convention.  This matching
identity does not license an interval of SM+3N running above the Pati--Salam
boundary.

### 7.2 Conditional below-all-\(N\) Weinberg evolution

After all three right-handed neutrinos have been integrated out, the
one-Higgs descendant is governed by Gate 341's equation

\[
16\pi^2D\kappa
=-\frac32(H_e\kappa+\kappa H_e^T)
 +(2T_\kappa-3g_2^2+\lambda)\kappa.
\tag{7.5}
\]

For diagonal \(Y_e\) and the two entries produced in (7.4), the
flavour-common term cancels from their ratio and

\[
16\pi^2D\log\frac{\kappa_{\tau\tau}}{\kappa_{\mu e}}
=-\frac32\left(2|y_\tau|^2-|y_\mu|^2-|y_e|^2\right).
\tag{7.6}
\]

Both entry phases are constant at this restricted one loop.  This result is
again conditional on the one-Higgs descendant and canonical fields.

If the singleton and the degenerate pair sit at different masses, the
interval between their thresholds is a hybrid EFT: it contains either the
active pair plus \(\kappa_{\tau\tau}\), or the active singleton plus
\(\kappa_{\mu e}\).  Its appropriate active-field beta functions and matching
must be used.  Neither the above-threshold \(\alpha/\beta\) equation nor the
below-all-\(N\) equation (7.6) can be continued through that mixed interval.

## 8. Exit and kill criteria

### EXIT R -- coefficient-resolved RG closure

This future exit requires one declared EFT phase with complete fields,
representations, deck charges, interaction tensors, normalisations, scheme,
vacuum, spectrum and threshold maps.  All one-loop beta functions must then
be derived and the chosen relation tested by (5.2) and Section 7.

### EXIT S -- current structural result

The all-orders selection masks close, but every numerical relation among
allowed neutral coefficients is demoted to matching data.  The SM+3N formulas
are a conditional descendant corollary only.

### EXIT O/X -- obstruction or integrity failure

Use `O` if even the symmetry-resolved coefficient ledger cannot be frozen;
use `X` if a dependency, payload, algebraic identity or source-integrity check
fails.  Gate 740's scalar-action obstruction does not erase Gate 736's frozen
coefficient ledger, so the present result is `S`, not `O`.

### Kill criteria

Stop a proposed numerical RGE calculation if any of the following occurs:

1. the scalar/spurion branch or symmetry-breaking phase is not unique;
2. a Majorana carrier is written without a gauge-singlet contraction;
3. a charged VEV is used while exact-deck protection is simultaneously
   claimed;
4. kinetic terms are compared before canonical normalization;
5. a low-energy beta function is integrated across an unbroken Pati--Salam
   interval;
6. a heavy threshold is crossed without a matching map;
7. an equality is called protected without checking the tangency condition;
8. a phase of an isolated entry is called physical without a rephasing
   invariant.

## 9. Primary technical sources and local dependencies

Primary sources only are used for technical RGE formulas:

1. M. E. Machacek and M. T. Vaughn, “Two-loop renormalization group
   equations in a general quantum field theory. I. Wave function
   renormalization,” *Nucl. Phys. B* **222** (1983) 83--103,
   [doi:10.1016/0550-3213(83)90610-7](https://doi.org/10.1016/0550-3213(83)90610-7).
2. M. E. Machacek and M. T. Vaughn, “Two-loop renormalization group
   equations in a general quantum field theory. II. Yukawa couplings,”
   *Nucl. Phys. B* **236** (1984) 221--232,
   [doi:10.1016/0550-3213(84)90533-9](https://doi.org/10.1016/0550-3213(84)90533-9).
3. M. Luo, H. Wang and Y. Xiao, “Two-loop Renormalization Group Equations in
   General Gauge Field Theories,” *Phys. Rev. D* **67** (2003) 065019,
   [arXiv:hep-ph/0211440](https://arxiv.org/abs/hep-ph/0211440), especially
   the inclusion of dimensionful fermion masses in a general theory.
4. S. Antusch, J. Kersten, M. Lindner, M. Ratz and M. A. Schmidt, “Running
   Neutrino Mass Parameters in See-Saw Scenarios,” *JHEP* **03** (2005) 024,
   [arXiv:hep-ph/0501272](https://arxiv.org/abs/hep-ph/0501272), for matrix
   neutrino RG evolution and sequential EFT matching at heavy thresholds.

Local inputs:

- `gates/700-799/DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md`, especially
  lines 45--114, 149--242 and 287--327;
- `gates/700-799/SCALAR_HIGGS_SPURION_LEDGER_GATE_v94.md`, especially
  lines 10--31, 210--249, 264--309 and 353--400, for the input-sufficiency
  obstruction, conditional scalar/spurion supports and author-choice ledger;
- `gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md`, lines
  27--52, 120--182 and 338--358, for the no-cubic/quadratic-carrier boundary;
- `paper/sm_from_lorentzian_metrics_standalone_clean.tex`, lines 23105--23134
  and 32534--32543, for the scalar-16 Wilson phase and combined fermion charge;
- `gates/300-399/MINIMAL_BOUNDARY_EFT_ONE_LOOP_RUNNING_GATE_v94.md`, lines
  37--104, 106--140 and 252--287, used only for the conditional SM+3N
  convention and its validity boundary.

## 10. Evaluation record

The certificate independently checks the three deck masks, the exact
five-by-six fermion-incidence rank, every canonical wave-function contribution
to the Majorana and Dirac ratios, the fixed-ratio tangency identity, the
complex-magnitude identity, threshold equality preservation, and the
conditional SM+3N matrix products.  It does not calculate a Feynman diagram or
promote the conditional descendant to a programme action.

### 10.1 Verdict

**EXIT S -- EXACT SYMMETRY-BLOCK CLOSURE; NUMERICAL RG OBSTRUCTED.**

### 10.2 Canonical payload

~~~json
{"all_orders_selection_closure":true,"allowed_dirac_coefficients":["a=mD_tau_e","b=mD_mu_mu","c=mD_e_tau"],"allowed_majorana_coefficients":["alpha=M_taumu","beta=M_ee"],"alpha_beta_complex_equality_basis_invariant":false,"alpha_beta_equality_rg_condition":"(beta_alpha-beta_beta)|_(alpha=beta)=0 in a fixed canonical basis","alpha_beta_magnitude_equality_rg_condition":"Re(conj(alpha)*beta_alpha-conj(beta)*beta_beta)=0 on |alpha|=|beta|","conditional_sm_plus_3N_corollary":{"H_N":"diag(|y_c|^2,|y_b|^2,|y_a|^2)","below_all_N_dlog_kappa_tautau_over_mue_16pi2":"-(3/2)*(2*|y_tau|^2-|y_mu|^2-|y_e|^2)","beta_alpha_16pi2":"(|y_b|^2+|y_c|^2)*alpha","beta_beta_16pi2":"2*|y_a|^2*beta","dlog_beta_over_alpha_16pi2":"2*|y_a|^2-|y_b|^2-|y_c|^2","licensed_as_programme_dynamics":false},"deck_forbidden_texture_beta_functions_vanish_on_exact_symmetric_subspace":true,"diagonal_kinetic_coefficients":["K_L_tau","K_L_mu","K_L_e","K_R_tau","K_R_mu","K_R_e"],"equality_not_implied_by_deck":["alpha=beta","a=b","a=c","b=c","K_A_i=K_A_j"],"exit":"S","gate":741,"gate740_conditional":true,"gate740_extra_scalar_spurion_license":{"complete_active_coupling_set":[],"conditional_continuous_yukawa_patterns":{"chi_mediator_component":6,"phi_h15_singlet":2},"conditional_projector_monomials":["1","R_Delta/Lambda_*^2","C_Delta/Lambda_*^2","R_Delta C_Delta/Lambda_*^4"],"numeric_beta_functions_licensed":false},"independent_coefficient_count_before_gate740_extensions":11,"kinetic_status":"six diagonal counterterm directions are redundant field-redefinition coordinates; their anomalous dimensions enter canonical normalization","numeric_one_loop_beta_functions_licensed":false,"numeric_one_loop_obstruction":"no single committed RG-active action fixes scalar/spurion representations and deck charges, all interaction tensors, normalisations, symmetry-breaking phase, scheme and threshold spectrum","phase_statement":"the five isolated bilinear/Yukawa coefficient phases have no rephasing invariant combination before scalar/spurion interactions fix a phase convention","ratio_rg_equation":"D(C_i/C_j)=(beta_i*C_j-C_i*beta_j)/C_j^2","takagi_threshold_blocks":{"fully_degenerate_condition":"|alpha|=|beta|","spectrum":["|alpha|","|alpha|","|beta|"],"tau_mu_pair":"integrate together as a two-dimensional deck-covariant block","tree_weinberg_support":"tau_tau=a^2/beta; mu_e=e_mu=bc/alpha"},"threshold_preservation":"each within-phase RG vector field is tangent to the relation and every matching map sends the relation submanifold into itself"}
~~~

### 10.3 Certificate record

- Gate-308 SHA-256: `a43822ca1de8a65f7283badec77228fb690a7c55d131c3f6033a7e7de8d28971`;
- Gate-341 SHA-256: `25eb9ec8f57b6868d22b912cf4ce8e889d073566eb466b1fea122bd4b75008dd`;
- Gate-736 SHA-256: `2c0fbbdf132747eb07d1e42cd8256161eff6503a3fa31b7e4ed01250092b55c9`;
- Gate-740 path and SHA-256:
  `gates/700-799/SCALAR_HIGGS_SPURION_LEDGER_GATE_v94.md`,
  `0be5f1ccd71c7aae804aeb989ba15bacb11a95c505f092a776ca7ca1c214e1f5`;
- script SHA-256: `1f682a669fd7e1c0bdd4809aeaba2c7ef07c2c51aca34a229689c73170c56407`;
- payload SHA-256: `c823a0e397f4548a31972c82c40ef382af7d915c811312976d2b2d701533d609`;
- common semantic ID: `sc741-c823a0e397f4548a3197`;
- certificate totals: **18/18 computed/static + 12/12 sourced/written
  assertions**;
- final registered verdict: **EXIT S -- EXACT SYMMETRY-BLOCK CLOSURE;
  NUMERICAL RG OBSTRUCTED**.
