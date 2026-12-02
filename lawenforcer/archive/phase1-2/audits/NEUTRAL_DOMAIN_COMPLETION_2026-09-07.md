# A full neutral Card domain, spectral identification and scoped Pfaffian phase

**2026-09-07. Constructive successor; declared finite-length flat graph.**

The complete neutral v2 characteristic can be realized by a self-adjoint augmented
graph operator with the actual far kinetic caps, complex spectral continuation,
local symmetric Majorana matrix and fixed S1/S2 frames. The construction below
closes the neutral **relative spectral magnitude** identification that remained
conditional in the preceding spectral supplement. It also supplies the grading
and Real structure needed to recover the physical Majorana spin count.

There is a useful correction to the earlier schematic lift: a minus-conjugate
hole cap cannot simply be substituted for the transpose cap used by the engine.
The local mass-pencil agreement did not prove that substitution. The successor
first constructs a conjugate *sheet* with the correct Weyl function, then builds
the complete spin/particle-hole operator. Its local mass matrix agrees with the
earlier one, but its entire bulk and domain are now specified.

The global result is deliberately precise. A positive relative Pfaffian convention
exists for the constructed free family on a fixed flat spin four-torus, with a
framed trivial gauge bundle, zero spacetime gauge connection and a nonzero base
momentum gap. The explicit 2-pi Wilson clutch has no orientation obstruction in
this category. This is not an anomaly theorem on all nonliftable quotient bundles,
and it does not fix a QCD topological phase of an interacting parent theory.

## 1. Fixed data and references to the actual Card

Use the Card and exact s trajectory of `CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md`
and `LARGE_W_ACTUAL_LIMIT_2026-09-07.py`, at fixed s in (0,1]. All edges have
positive length. Far kinetic matrices and the full local K are Hermitian positive;
the local M is complex symmetric. Bulk masses are real diagonal, and the two
long internal components have equal bulk masses. These premises are proved or
checked exactly in the continuous audit; this successor does not retune them.

The twelve mixed source slots are
(high nu_L, high N_R, long L_R, long N_L), three families each. Set

\[
 P=\operatorname{diag}(0_3,I_6,0_3),\quad Q=I-P,\quad\chi_J=Q-P,
\]
\[
 S_1=\begin{pmatrix}Q&P\\P&Q\end{pmatrix},\quad
 S_2=\begin{pmatrix}Q&-P\\-P&Q\end{pmatrix},\quad
 \tau_z=\operatorname{diag}(I_{12},-I_{12}),\quad
 \tau_x=\begin{pmatrix}0&I_{12}\\I_{12}&0\end{pmatrix}.
 \tag{1}
\]

Both S maps are real symmetric unitary involutions. The physical graph chirality
chi is +1 on L profiles and -1 on R profiles. Its junction source action is chi_J;
its complementary-trace action is -chi_J. The far source chirality is determined
separately by the actual far polarization, rather than copied from the junction.

The engine uses the local matrices returned by `local_kinetic_base` and
`local_mass`: in particular the right-sourced long-doublet kinetic block is
transposed and its all-left bridge is conjugated. These conventions are retained.

## 2. Physical cap, rephasing and complex-z conjugation

Start with the charged physical cap operator of the preceding supplement, before
adding the junction bridge. It includes all bulk L2 states and far kinetic states.
At the junction impose x_J=0 for its self-adjoint cap reference. Let its solution
map and physical Weyl function be gamma_ph(z), W_ph(z). Every far condition is
the physical positive-metric condition

\[
 y_F-zK_Fx_F=0.
 \tag{2}
\]

With the Green form used there, on a real cap resolvent set,
W_ph'(z)=-gamma_ph(z) dagger gamma_ph(z). The norm includes the far K_F states.
Moreover W_ph(bar z)=W_ph(z) dagger throughout the meromorphic continuation.

Perform the *unitary physical profile rephasing*

\[
 X_{\rm bulk}=\operatorname{diag}(I_L,iI_R),\qquad
 A_p=X_{\rm bulk}A_{\rm ph}X_{\rm bulk}^\dagger.
 \tag{3}
\]

At each endpoint the corresponding source matrix is
X_b=(I+chi_b)/2+i(I-chi_b)/2. Define both canonical traces by
x_p=X_b x_ph and y_p=X_b y_ph, with the field rephasing understood. This preserves
the Green form. The far kinetic matrices commute with X_F for this Card, so their
positive values are unchanged. The Weyl function is

\[
 W_p(z)=X_JW_{\rm ph}(z)X_J^\dagger.
 \tag{4}
\]

At z=iq, the raw transfer in Rhat=iR is exactly the engine transfer. Its all-left
complementary trace is y_all=i y_p. The original L/R complement would instead
be y_LR=i chi_J y_p. Thus, including the v2 right-source far signs,

\[
 W(q)=-D(q)^{-1}N(q)=iW_p(iq).
 \tag{5}
\]

This holds for complex q off cap poles, not only on the positive real axis. To
see it directly, the physical far equation transforms to
qK_F x_hat+y_all=0. For the polarized transfer its rows are
N=qK_F T11+T21 and D=qK_F T12+T22, with the v2 right complementary-row flips.
These are the exact formulas in `nd_from_polarized_transfer` and the installed
v2 polarizations. The checker independently constructs both physical and engine
caps for all three actual edges, including complex spectral arguments.

Now take the complex-conjugate operator bar(A_p) on the conjugate Hilbert space,
with conjugate far kinetic matrices, traces, differential coefficients and domain.
It has the **same sign** of the operator at this stage. Its Weyl function is

\[
 W_{\bar p}(z)=\overline{W_p(\overline z)}=W_p(z)^T.
 \tag{6}
\]

The second equality follows from self-adjoint Weyl reflection. Conjugating a
matrix at the same z instead would be an incorrect antiholomorphic prescription.
If a background bundle is later included, this copy carries the conjugate
representation and connection; a numerical transpose does not identify inequivalent
gauge bundles.

## 3. The full augmented sheet and its exact engine pencil

On the direct sum of the two cap spaces use
\(A_{b,0}=\operatorname{diag}(A_p,\overline{A_p})\), retaining their far states.
Rotate **both** junction trace maps by S2:

\[
 x_s=S_2\binom{x_p}{x_{\bar p}},\qquad
 y_s=S_2\binom{y_p}{y_{\bar p}},\qquad
 W_s(z)=S_2\operatorname{diag}(W_p(z),W_p(z)^T)S_2.
 \tag{7}
\]

This is a constant unitary boundary-coordinate transformation and preserves the
Green form exactly. No identification of opposite-chirality endpoint domains is
assumed. Add the junction Hilbert space with

\[
 K_s=\operatorname{diag}(K,K^T)>0,\qquad
 B_s=\begin{pmatrix}0&-i\overline M\\iM&0\end{pmatrix}=B_s^\dagger.
 \tag{8}
\]

The complete sheet operator A_s (with the positive scale parameter held fixed)
has domain v=x_s and boundary component
K_s^(-1)(B_s x_s+y_s). Its bulk and far components are those of A_b,0. The Green
form cancels the boundary contribution; joint source/complementary surjectivity
gives the adjoint domain. It is densely defined, self-adjoint and has compact
resolvent, by the same augmented-domain argument as the charged construction.

Let gamma_s include both cap solution maps and their far kinetic states. With
Gamma_s x=(gamma_s x,x), the physical Schur pencil obeys

\[
 F_s(z)=B_s+W_s(z)-zK_s,\qquad
 F_s'(z)=-\Gamma_s(z)^\dagger\Gamma_s(z)
 \quad(z\text{ real off cap poles}).
 \tag{9}
\]

Substituting (5) proves the full identity

\[
 iF_s(iq)=
 \begin{pmatrix}qK&\overline M\\-M&qK^T\end{pmatrix}
 +S_2\operatorname{diag}(W(q),W(q)^T)S_2.
 \tag{10}
\]

The right-hand side is **exactly** T S1 J S2 in equation (9) of the continuous
proof, where T=[[0,I],[-I,0]]. S1 is the engine's left-row/Grassmann frame;
S2 here is the common canonical source/complementary frame. They are not
interchangeable. Their constant determinant factors are retained, and have
unit modulus; for the present dimensions det(T S1) det(S2)=1.

The positive physical metric is K_s. Accretivity of iF_s(iq) follows independently
from the continuous proof, but is not being used as a substitute for (9).

## 4. Real involution, grading and the completed spin carrier

On the cap direct sum let T0 exchange the copies and conjugate. It squares to one
and commutes with A_b,0. Because S2 is real and commutes with tau_x, its source
action is still

\[
 \mathcal T_s=\tau_x\mathcal K,
 \quad\mathcal T_s K_s\mathcal T_s^{-1}=K_s,
 \quad\mathcal T_s B_s\mathcal T_s^{-1}=B_s.
 \tag{11}
\]

The symbol \(\mathcal K\) denotes ordinary conjugation, not the kinetic matrix. The
whole augmented A_s, including its domain, commutes with this Real involution.

The cap grading is Gamma0=diag(chi,-chi). It anticommutes with A_b,0. At the
junction an exact finite identity gives

\[
 S_2\operatorname{diag}(\chi_J,-\chi_J)S_2=\tau_z.
 \tag{12}
\]

The complementary trace has the opposite sign. Since K_s commutes with tau_z
and B_s anticommutes with tau_z, Gamma0 extends by tau_z to an operator Gamma_s
preserving the augmented domain and satisfying

\[
 \Gamma_s A_s\Gamma_s=-A_s,\quad
 \mathcal T_s\Gamma_s\mathcal T_s^{-1}=-\Gamma_s.
 \tag{13}
\]

This also explains the all-left structure. Decompose the sheet by Gamma_s and
identify its two eigenspaces by T_s. In such coordinates A_s has off-diagonal
blocks C and C dagger, and its Real symmetry gives C=C^T. It is consequently
the spectral representation of a symmetric Majorana mass operator on the
all-left Weyl carrier. A constant phase in C records the chosen i convention;
it does not change its singular masses.

Now supply the spin tensor epsilon=[[0,1],[-1,0]] and define the full operator

\[
 A_N=A_s\otimes i\epsilon,\quad
 \operatorname{Dom}A_N=\operatorname{Dom}A_s\otimes\mathbb C^2,
 \quad K_N=K_s\otimes I_2.
 \tag{14}
\]

The tensor acts on the **whole operator**, including the far and junction
boundary components. Its canonical complementary trace is
y_N=(I tensor i epsilon)y_s. The two epsilon eigenvalue sheets give A_s and
-A_s. On the full carrier the antiunitary C_N=tau_x tensor I_2 followed by
conjugation has

\[
 C_N^2=1,\quad C_NA_NC_N^{-1}=-A_N,
 \quad x_N(C_Nu)=C_Nx_N(u),\quad y_N(C_Nu)=-C_Ny_N(u).
 \tag{15}
\]

These are domain identities, not just local matrix relations. At the junction,

\[
 B_N=B_s\otimes i\epsilon
 =\begin{pmatrix}0&\overline M\otimes\epsilon\\
              (\overline M\otimes\epsilon)^\dagger&0\end{pmatrix}.
 \tag{16}
\]

Thus the earlier local BdG matrix is recovered exactly. What has been added is
its correct full cap/graded-sheet transport.

There is also an explicit relativistic spin check. With P_plus/minus the Gamma_s
projectors, set

\[
 H(\mathbf k)=A_s\otimes i\epsilon
       -P_+\otimes\sigma\!\cdot\!\mathbf k
       -P_-\otimes\overline{\sigma}\!\cdot\!\mathbf k.
 \tag{17}
\]

The symmetric mass form, Gamma_s anticommutation and
epsilon bar(sigma_j)=-sigma_j epsilon give
H(k)^2=A_s^2 tensor I_2+|k|^2. Spin rotations act as U on the plus carrier and
bar(U) on the minus carrier; U epsilon U^T=epsilon makes the mass term invariant.
This recovers the Weyl/Majorana kinetic representation rather than assigning
two arbitrary scalar degeneracies to an unrelated operator. A minimal curved-base
covariantization can now be declared for this carrier; its interactions and
nonminimal curvature couplings are still additional action data.

### A counterexample to the shortcut in the earlier schematic lift

For a minus-conjugate copy with unchanged conjugate traces, the Weyl function
would be -bar(W_p(-bar z)), rather than (6). Charged cap grading makes it
chi_J W_p(z)^T chi_J. At nontrivial Wilson mixing this differs from W_p(z)^T:
chi_J does not commute with the off-diagonal response. On the actual Card at
z=0.8i, theta=0.71, the operator-norm difference is about 0.468883.

That operator can itself be self-adjoint and particle-hole symmetric. The failure
is its identification with the engine if the corresponding chirality/domain
transport is omitted. The successor (7)-(16) supplies that transport explicitly.
No frozen engine is changed, and no sign-correct local mass matrix is discarded.

## 5. Full cap normalization and physical zero multiplicities

The cap reference for the sheet is A_cap,p direct sum bar(A_cap,p). On a cap
chart the augmented Krein formula and (9) give

\[
 \operatorname{Tr}[(A_s-z)^{-1}-(A_{{\rm cap},s}-z)^{-1}\oplus0]
       =-\partial_z\log\det F_s(z).
 \tag{18}
\]

The extended reference notation is exactly that of the charged supplement.
The cap resolvent derivative is supplied by the same Volterra-kernel calculation:
differentiate both the bulk fundamental solution and the far rows
P_y-zK_F P_x. The latter contributes the far boundary norm. Thus the full
characteristic is

\[
 C_s(z)=C_p(z)\,C_{\bar p}(z)\,\det F_s(z),
 \quad C_p=\det D_p,\quad
 C_{\bar p}(z)=\overline{C_p(\overline z)}.
 \tag{19}
\]

For clarity, equality of the cap normalization is proved directly here; it is
**not inferred merely from equality of the spectra**. In the original physical
frame and at real z, write the evolved junction-Dirichlet initial data as
\((x_F,y_F)=(U(z)a,V(z)a)\). The normalized bulk transfer, physical endpoint
polarizations and actual Wilson rotation are real, so U,V are real matrices.
Green isotropy of this solution subspace gives U^T V=V^T U. On a chart with
U invertible, H=VU^(-1) is therefore real symmetric. The actual cap denominator is

\[
 D_{\rm ph}(z)=V(z)-zK_FU(z)=[H(z)-zK_F]U(z).
 \tag{19a}
\]

Since K_F is Hermitian, H-zK_F is Hermitian for real z. Its determinant and
det U are real, so det D_ph(z) is real. This conclusion extends through U-chart
zeros by continuity; for each actual edge the nonsingular U charts are nonempty
and dense. The determinant itself is entire: the fundamental solution is
normalized to I at the junction, its generator has trace zero, and the far
rows are affine in z. Schwarz reflection consequently gives the exact analytic
identity det D_ph(bar z)=overline(det D_ph(z)).

The rephased cap denominator and the engine denominator have
D_p=D_all=X_F D_ph X_J dagger. Each actual edge has the same number of
right-source slots at its two ends; hence det X_F det X_J dagger=1. Thus, in
these *fixed normalized Card frames*, C_p=det D_ph and

\[
 \boxed{C_{\bar p}(z)=\overline{C_p(\overline z)}=C_p(z),\qquad
       {C_{\bar p}'(z)\over C_{\bar p}(z)}={C_p'(z)\over C_p(z)}.}
 \tag{19b}
\]

This fixes the individual analytic characteristic derivatives despite the
conjugate differential coefficients. The Volterra calculation used for (18)-(19)
includes the far K_F trace for each cap with its own conjugate norm. No trace of
an unregularized individual first-order resolvent is required. Antiunitary
isospectrality is consistent with (19b), but is not the normalization argument.
An unrelated z-dependent zero-free factor would violate the specified initial-data
and far-row normalization. A different constant frame phase must be recorded
separately; (19b) makes no assertion about an interacting eta counterterm.

The existing exact chart-free factorization is

\[
 \det X_{24}=\det(D_hD_l)^2\det J.
 \tag{20}
\]

Together (10), (19)-(19b) and (20) identify it with the full sheet characteristic
in the stated normalized Card frames. The remaining constant row determinants
are det(T S1) det(S2)=1 and i^24=1. This is a complex-spectral
normalization statement, not agreement at isolated real momenta. In particular the
theta-dependent long cap must be retained twice. High factors and the positive
s-family support congruences are theta blind and cancel in relative magnitudes.

At a real eigenvalue off cap poles, compression of (9) to ker F_s is strictly
negative because K_s>0. The determinant zero has order dim ker(A_s-z), by the
kernel/complement Schur argument in the charged supplement. At cap poles use a
regular cap chart or the uneliminated X24; artificial poles and zeros cancel.
The statement includes zero eigenvalues. T_s exchanges the Gamma_s zero-mode
subspaces, so the sheet zero multiplicity is even. It does not license omitting
zero-mode logarithms at q=0.

Consequently, for every fixed positive s and q,

\[
 \boxed{\partial_qR_N=q\operatorname{Tr}_{s}
  [(A_{s,\theta}^2+q^2)^{-1}-(A_{s,0}^2+q^2)^{-1}],}
\]
\[
 R_N=-\tfrac12\int_0^\infty{dt\over t}e^{-q^2t}
       \Delta\operatorname{Tr}_s e^{-tA_s^2}
 =\tfrac14\operatorname{Tr}_{\rm full}
   [\log(A_{N,\theta}^2+q^2)-\log(A_{N,0}^2+q^2)].
 \tag{21}
\]

The relative UV normalization and convergent tails are those already proved in
the continuous determinant note; no absolute trace subtraction is selected.
The full trace is twice the sheet trace. A single Majorana mass gives full
eigenvalues +m,+m,-m,-m and R_N=log(q^2+m^2). The Pfaffian reduction then gives
Xi_N=-R_N. Thus the established lepton combination remains Xi=-2R_e-R_N.

## 6. A concrete global phase statement on a restricted category

Define the category used for the following existence statement as follows:

* The base is a fixed flat Euclidean four-torus, with at least one antiperiodic
  spin direction. Its Fourier momenta obey |p|>=p_min>0.
* Use a framed trivial principal faithful-SM-quotient bundle and zero spacetime
  gauge connection. The graph Wilson datum is the specified internal endpoint
  rotation; this is not an assertion that it is an unbroken-SM holonomy.
* Keep the Card fields and coefficients constant on the base. Morphisms are
  changes of the displayed finite carrier frame and the explicitly given
  theta-to-theta+2pi endpoint identification. No arbitrary large spacetime gauge
  transformations, nontrivial quotient bundles, Pin structures or new spacetime
  boundaries are included.
* Fix a conjugate-paired free Majorana Gaussian regulator and its reference
  orientation once. This is a supplied measure convention for this new module,
  not a phase inherited from an unspecified parent.

In the Gamma_s decomposition the mass operator is complex symmetric. A finite
Majorana Gaussian with its conjugate variables can be Takagi-diagonalized; the
combined basis transformation has determinant det(U) det(bar U)=1. Its oriented
momentum determinant is therefore a product of positive factors
p^2+sigma_j^2, with the fixed reference sign. Equation (17) gives the same
positive square directly. The base spin gap prevents a zero even when a KK mass
crosses zero. Conjugate-paired regulators preserve this property.

At fixed q the exact relative magnitude is (21). The uniform exponential bound
on R_N makes its sum over the discrete four-dimensional Fourier momenta absolutely
convergent, since their counting grows only polynomially. The relative Pfaffian
can consequently be defined as the limit of these positive Gaussian ratios.
It is a nonvanishing positive section throughout the framed finite-s family.
This is an explicit orientation convention compatible with the constructed free
operator, rather than an assertion that every possible regulator has zero phase.
The construction does not show that this paired regulator extends as a
gauge-equivariant regulator over the unframed category of arbitrary spacetime
connections. The restricted existence statement must not be used to assert that
such an extension is anomaly free.

Under theta-to-theta+2pi the far Wilson rotation changes sign. The domain
identification multiplies its six far-source components and their appropriate
spin/conjugate partners by -1. Its finite Majorana carrier determinant is +1;
the endpoint frame change preserves the positive kinetic metric and the paired
Gaussian convention. The full characteristic is periodic as well. Thus the
explicit Wilson circle introduces no additional sign obstruction **in this
category and convention**. A zero Fourier mode, an unpaired regulator or extra
background topology would require a new argument.

This does not compute the determinant-line holonomy on a category of general
gauge fields. Such phases depend on the full exponentiated eta invariant and
gluing data, rather than pointwise spectral pairing; the relevant mathematical
framework is [Dai and Freed's determinant-line construction](https://arxiv.org/abs/hep-th/9405012).
Nor can the magnitude replace a nonperturbative anomaly calculation; see
[Witten and Yonekura's anomaly-inflow analysis](https://arxiv.org/abs/1909.08775).
The global fermion-path-integral issue is also explained in
[Witten's primary account](https://arxiv.org/abs/1508.04715).

For genuinely nonliftable quotient bundles, one must supply gauge-covariant
bundle-valued versions of all graph coefficients and source maps, verify the
full matter anomaly cancellation and evaluate the permitted loop/bordism phases.
The isolated neutral slice does not establish these for the whole programme.
In particular the flat category has no QCD instanton sector: positivity here
does not prove a physical strong-CP angle is zero. The protected-phase axion
module and its matching conditions remain separate.

## 7. Exact zero modes and the net lepton infrared logarithm

This strengthens the origin classification in
`GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_AUDIT.md` using the
established domain/characteristic bridge, without fitting positive-q values.
Fix any s in (0,1]. Write the four three-family blocks as U,H,L,N. The actual
all-left symmetric mass is

\[
 M_s=\begin{pmatrix}
 0&0&\Lambda_s&0\\
 0&H_0&0&\beta_s\\
 \Lambda_s^T&0&0&0\\
 0&\beta_s^T&0&N_0
 \end{pmatrix},\qquad
 \Lambda_s=\sqrt{s}\,\overline{\lambda_\ell},\quad \beta_s=\sqrt{s}B_0.
 \tag{22}
\]

Here H_0=diag(.4,.5,.6), N_0=diag(.7,.8,.9), and B_0 has only the
(1,1) entry .08+.03i. The determinant of the actual lambda_ell is the
positive product .07*.08*.09; its off-diagonal entries do not change that
product. These decimals display the Card entries; the checker treats the loaded
binary64 entries as exact Gaussian rationals.

At q=0 the high response is zero. Set c=cos(theta/2), u=sin(theta/2).
For the long cap use all-left x=(R_d,L_s), y=(-L_d,-R_s). The actual far
conditions become e^{-m}(c x_d-u y_s)=0 and
e^m(u y_d+c x_s)=0. Equal long doublet/singlet bulk masses make these equations
valid family by family; far kinetic terms vanish at q=0. Thus for u nonzero,

\[
 W_l(0,\theta)=\begin{pmatrix}0&-tI_3\\tI_3&0\end{pmatrix},
 \quad t=\cot(\theta/2),\qquad
 iF_s(0)=\begin{pmatrix}0&\overline{M_{\rm eff}}\\-M_{\rm eff}&0\end{pmatrix},
 \quad M_{\rm eff}=M_s-tC_{LN},
 \tag{23}
\]

where C_LN has identity in its L,N and N,L blocks and zero elsewhere.
Reorder M_eff with U,L first. Their invertible block is
[[0,Lambda_s],[Lambda_s^T,0]], whose inverse has zero L,L block. The
coupling of L to N therefore gives zero Schur correction to the remaining
H,N block. Consequently, for **every real t**,

\[
 \det M_{\rm eff}=-\det(\Lambda_s)^2\det M_6(s),\qquad
 M_6(s)=\begin{pmatrix}H_0&\sqrt{s}B_0\\\sqrt{s}B_0^T&N_0\end{pmatrix},
\]
\[
 \det M_6(s)=H_{22}H_{33}N_{22}N_{33}
  [H_{11}N_{11}-s(B_{0,11})^2]\ne0.
 \tag{24}
\]

The real part of the square bracket is at least .2745 for the displayed
decimals; its exact loaded-entry lower bound is greater than 1/4. The bridge
and M_6(s) are therefore invertible throughout 0<s<=1. There is no physical
neutral zero mode for any theta outside 2pi Z. This is a full cap/domain result,
not a gap inferred from the local Majorana pencil alone.

At theta in 2pi Z the cap equations instead give x_long=0 and y_high=0.
After invertible cap normalizations the remaining uneliminated sheet matrix,
on variables (x_high,y_long), has block form
[[B_HH,0],[B_LH,I_12]], where B denotes the sheet boundary mass in (8).
Its rank is 12+2 rank(H_0)=18. Thus its kernel has dimension six. The strictly
negative augmented crossing form already proved in section 5 makes this the
order of the characteristic zero as well. Congruences used to normalize the
positive s-family preserve these ranks. The collapsed s=0 operator is not
included in this assertion.

The charged count from section 8 of `ANGULAR_DERIVATIVE_CONTROL_2026-09-07.md`
is likewise six at theta in 2pi Z and zero otherwise. The conventions are:

| sector at theta=0 | physical massless fields | trace carrier zero multiplicity | coefficient in Xi_F |
|---|---:|---:|---:|
| charged | three Dirac fields | 6 in the signed KK carrier, before Pauli spin | -2 R_e |
| neutral | three Majorana fields | 6 in the sheet; 12 in the full spin/Nambu carrier | -R_N |

One Dirac field has two Weyl/KK slots and two Pauli spin states per slot.
One Majorana field has two sheet slots and four full spin/Nambu slots; the
Pfaffian halves the full determinant contribution. The 1/2 charged and 1/4
full-neutral trace relations in (21) and the charged supplement therefore give,
at every fixed positive s and fixed theta outside 2pi Z,

\[
 R_e(q,\theta)=-6\log q+O(1),\qquad
 R_N(q,\theta)=-6\log q+O(1),\qquad
 \boxed{\Xi_F(q,\theta)=18\log q+O(1).}
 \tag{25}
\]

At theta in 2pi Z the relative logarithms vanish identically. The fixed-angle
expansion (25) is not uniform as theta approaches these reference angles.
With the minimal curvature coupling and Einstein convention of
`EXACT_WILSON_GRAVITY_TRACE_2026-09-07.md`, its equation (3) now fixes

\[
 \boxed{\Delta\mathcal L_{E,\mathrm{curv}^2}
 =\frac{18}{16\pi^2}G_4\log\mu+O(1)\,G_4
 =-\frac{9}{8\pi^2}G_4\log(1/\mu)+O(1)\,G_4.}
 \tag{26}
\]

Here mu=q_IR is dimensionless (mu=L times the physical infrared mass), and
G_4=[5R_X^2/4-2|Ric_X|^2-7|Riem_X|^2/4]/360. The coefficient multiplying
G_4 tends to negative infinity; G_4 itself has no fixed sign on all backgrounds.
The charged and neutral lepton logarithms **add and cannot cancel**. Other
particle sectors may only be assessed from their own action-weighted counts.
The q^3 and q weights still make the potential and Einstein thresholds
infrared finite. A finite local all-modes curvature-squared action at mu=0
fails here: retain the light fields or the nonlocal curvature terms.

## 8. Verification and remaining physical scope

The companion checker reports 26 checks. It constructs physical caps
independently of the interval engine, compares their complex-z conjugate transport
and full characteristic, checks exact frame/Real/grading identities and verifies
the far-plus-junction Green derivative numerically. It also tests the explicit
wrong-cap shortcut, the relativistic spin square and the full 1/4 trace factor.
The complex-z cap/pencil comparisons are below 6e-16 in the checked cases; the
full-characteristic constant differs across the sampled z values by less than
7e-15. These are transcription checks of the analytic construction, not proofs
by sampling. The added q=0 checks use exact Gaussian rational elimination:
the normalized origin has rank 18, the Card bridges and singlet blocks have
the stated ranks, and the full s-family determinant bound is positive. Seven
exact evaluations certify the degree-at-most-six determinant polynomial in t;
the Schur argument (24) supplies its general identity and all-s extension.
The q=0 cap-to-effective-mass transcription error is below 9e-16. The net
lepton logarithm follows from these physical multiplicities and the existing
charged count, not from numerical logarithmic slopes.

No frozen engine or earlier report is edited. The result closes the finite-s
neutral spectral identification **for the supplied flat graph and measure scope**.
The collapsed s=0 operator, an unframed interacting gauge/Pin determinant line,
the metric-fibre-to-graph construction, selected physical coefficients and
observational CP/gravity predictions still require their own derivations.
