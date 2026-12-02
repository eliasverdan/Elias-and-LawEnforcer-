# Global fermion measure on faithful SM bundles, and the obstruction to a fixed neutral slice

**2026-09-07. Constructive successor with explicit scope.**

The full SM plus three sterile neutrinos admits a gauge- and spin-diffeomorphism-
consistent determinant-line trivialization on every closed oriented spin
four-manifold with any principal faithful-SM bundle. This includes nonliftable
bundles and large gauge transformations. A construction below handles nonbounding
four-manifolds by choosing reference phases in their bordism classes. It does not
make the determinant everywhere nonzero or positive, and does not determine its
physical colour theta character.

There is also a sharp obstruction: the fixed neutral projection and everywhere
broken Higgs frame of the flat Card cannot be continued unchanged to this whole
category. An allowed SU(2) instanton bundle on S4 has no nowhere-zero Higgs
section. We give covariant Yukawa and graph-boundary replacements that remain
defined at such zeros; they reproduce the Card rotation on a specified constant
Higgs patch but enlarge the background family. This is new completion data, not
a derivation of the graph from the metric fibre or of an elementary Higgs from
the Wilson variable.

## 1. The actual quotient bundles and all left-handed fields

Fix

\[
 G=[SU(3)\times SU(2)\times U(1)_{6Y}]/\mathbb Z_6
   \simeq S(U(3)\times U(2))\subset SU(5).
 \tag{1}
\]

The homomorphism is (g3,g2,z) -> diag(z^-2 g3,z^3 g2); its kernel is generated
by (exp(2pi i/3)I3,-I2,exp(i pi/3)). An arbitrary G bundle supplies Hermitian
bundles E,F of ranks 3,2 and a specified unit trivialization of det E tensor
det F. No separate hypercharge sixth-root line is assumed. Set V=E direct-sum F.

| left Weyl field | associated bundle | integer charge 6Y |
|---|---|---:|
| Q | E tensor F | 1 |
| u^c | exterior-square E | -4 |
| d^c | E dual | 2 |
| L | F dual | -3 |
| e^c | det F | 6 |
| n^c | trivial line | 0 |
| Higgs h (scalar) | F | 3 |

One generation is W=exterior-square V direct-sum V dual direct-sum 1, of
complex rank16. Use three copies with trivial family bundles. The physical
fermions are sections of S_plus tensor W; conjugate Grassmann integration
variables do not constitute an extra mirror generation. This convention fixes
the anomaly count. The extra sterile fields have no SM anomaly.

In the generator normalization of (1), a representation of colour triality t,
weak parity w and integer charge q descends precisely when 2t+3w+q=0 mod6.
All entries in the table pass. The SU(5) embedding here is a bundle construction
used to prove an anomaly statement; no SU(5) gauge bosons, proton-decay terms or
unification relation between Yukawa coefficients has been added.

## 2. Invariant operators and a covariant graph replacement

The canonical determinant trivialization and the Hermitian metrics give the
following invariant left-Weyl bilinears, with their antisymmetric spin contraction
understood:

\[
 Y_u\,[u^c\wedge Q\wedge h]_{\det E\otimes\det F}
 +Y_d\,d^c(Q\mathbin{\lrcorner}h^\flat)
 +Y_e\,e^c(L\wedge h^\flat)
 +Y_\nu\,n^c L(h)+\tfrac12 M_R n^c n^c+\mathrm{h.c.}
 \tag{2}
\]

Here h^flat is the metric-dual covector, and the first expression wedges the
three colour and two weak indices. The four Y matrices are arbitrary complex
family matrices; M_R is symmetric. Y has mass dimension zero and M_R dimension
one in canonical four-dimensional normalization. A direct active Majorana
constant is forbidden: L L is not an SM scalar. The invariant Weinberg operator
is (L(h))_i(L(h))_j/2Lambda, of dimension five. Hermitian gauge-singlet family
flavons may replace the Y matrices by covariant functions, without imposing
Hermiticity or reality on their resulting numerical Yukawas. Weak CP is allowed.

For a concrete graph realization pull each associated bundle back to each
interval X times [0,ell]. Use the usual covariant bulk Dirac action, positive
boundary Weyl kinetic forms, and graph trace maps that intertwine G. For the
quark completion one may choose one interval per Q,u^c,d^c representation and
generation with the opposite four-dimensional chirality set to zero at both
ends. Before Yukawa coupling each such interval has one left Weyl zero mode
(profile proportional to exp(my)) and massive vectorlike KK pairs. Add sterile
intervals or ordinary sterile boundary fields as desired. This is a declared
chiral boundary assignment, not a consequence of the neutral determinant.

At a finite gauge-covariant KK regulator cutoff the result is exactly the above
chiral SM representation plus vectorlike massive pairs. The regulator is chosen
from the zero-Yukawa graph operator, separately on whole G representations; it
never truncates only the neutral component of a weak doublet. Boundary values of
these fields enter (2). This gives a definite local four-dimensional regulated
action on every bundle. Each vectorlike pair can be regulated with a positive
real reference mass. Removing the graph UV cutoff requires the local
counterterms of its interacting five-dimensional/boundary EFT; this note does
not claim a UV-complete continuum path integral or that the finite cutoff
reproduces the untruncated Card magnitude exactly.

The augmented junction itself has a direct covariant formula. If boundary
source norm K_W has units of length, the canonical boundary field is
eta=K_W^(1/2) x and has dimension3/2. Write the symmetric canonical mass from
(2) as m(h):W -> W dual, and set b=K_W^(T/2) m(h) K_W^(1/2). Then b is
dimensionless and transforms as a symmetric bilinear. On W direct-sum W dual,

\[
 B=\begin{pmatrix}0&-i b^\dagger\\i b&0\end{pmatrix},\qquad
 K_N=\operatorname{diag}(K_W,K_W^T),\qquad
 A_\partial(x)=K_N^{-1}(Bx+y).
 \tag{3}
\]

The domain identifies the independent boundary state with its graph source
trace x. It is independent of b. For fixed smooth base data the same augmented
Green form as in the common-domain proof cancels, since B is Hermitian and K_N
positive. In local unitary frames b transforms as bar(rho) b rho^dagger, so (3)
and the conjugate source bundle glue correctly. Its extra spin tensor is the
one already proved in the neutral successor. This is a fibrewise graph-domain
statement; it is not a claim that chiral boundary conditions make the entire
Euclidean five-dimensional Dirac operator self-adjoint. The chiral determinant
and its positive square must be kept distinct.

There is a particularly explicit completion of the current long lepton cap.
Its physical doublet carrier is R_d=F dual and its two singlets are
R_s=1 direct-sum (det F) dual. Define

\[
 J_h=(\overline h,\epsilon h):R_s\longrightarrow R_d,\quad
 J_h^\dagger J_h=J_hJ_h^\dagger=|h|^2I_2.
 \tag{4}
\]

The local epsilon is the alternating tensor with epsilon12=1; its determinant-
line transformation is included in R_s. Under B2 in U(2), J transforms as
bar(B2) J diag(1,det B2), exactly the Hom(R_s,R_d) law. There is a smooth
compact-angle cap extension even at h=0. For r=|h| and supplied v>0 define

\[
 a_r=\cos\frac{\pi r}{2v},\qquad
 b_r=\frac{\sin(\pi r/(2v))}{r},\quad b_0=\frac\pi{2v},
 \qquad
 T_h=\begin{pmatrix}i a_r I_2&-b_rJ_h\\b_rJ_h^\dagger&-i a_r I_2\end{pmatrix},
\]
\[
 U_h(\theta)=\cos(\theta/2)I_4+\sin(\theta/2)T_h.
 \tag{4a}
\]

Both radial functions are analytic in r squared. The cross terms cancel,
a_r squared+b_r squared r squared=1, and hence T_h dagger=-T_h,
T_h squared=-I4 and trace T_h=0. Therefore U_h is gauge-equivariant, unitary
with determinant one, and U_h(theta+2pi)=-U_h(theta) at **every** h, including
zero. The same minus identity multiplies both far source and complement frames,
so the endpoint condition has the original 2pi clutch. For constant h=(v,0),
conjugation by diag(I2,-1,1) gives the actual Card rotation
[[cos(theta/2)I2,sin(theta/2)I2],[-sin(theta/2)I2,cos(theta/2)I2]].
Thus both charged and neutral cap rotations are recovered in that fixed frame.
The two
long bulk masses must coincide and the family coefficients must act trivially
on gauge indices, as they do in the current flat construction. Singlet and
doublet coefficients otherwise remain independent supplied inputs.

There is a material representation limit. In these source conventions the
physical Spin(5) symplectic form is Omega=diag(epsilon,-epsilon); the fixed
singlet rephase above changes it to diag(epsilon,epsilon). The off-diagonal
reference generator obeys T^T Omega+Omega T=0. At h=0, however,

\[
 T_0=\operatorname{diag}(iI_2,-iI_2),\qquad
 T_0^T\Omega+\Omega T_0=2i\operatorname{diag}(\epsilon,\epsilon)\ne0.
 \tag{4b}
\]

It is not even proportional to Omega, so the common U(1)_X generator does not
repair it. Equation (4a) supplies an additional SM-equivariant unitary boundary
endomorphism in SU(4), outside the original sp(2) plus common u(1)_X Lie algebra
away from the reference radii. It is a valid enlarged unitary cap/domain
completion; it has **not** been realized as the existing Spin(5) Wilson
connection. This boundary choice is not unique and does not add a second
physical Higgs by implication. Its relation to the physical Wilson/Higgs map
and its interacting action must be declared separately.

Conjugate transport must include the whole new complex cap. The doubled frame
is diag(U_h,bar U_h), which commutes with the canonical Real operation
tau_x times conjugation. For a self-adjoint physical cap its analytic Weyl
function obeys W_p(bar z)^dagger=W_p(z), so the conjugate cap is
bar W_p(bar z)=W_p(z)^T. It is not obtained by conjugating only the local mass
or evaluating bar W_p(z) without the conjugate spectral parameter. The checker
builds a full mixed cap at complex z and verifies this identity with (4a).
This is a domain/transport statement, not an independent calculation of the
interacting continuum determinant phase.

The existing family coefficients can be promoted to SM-singlet scalar fields
on their actual support: lambda_ell pairs a high F dual with a long F in the
all-left frame, lambda_e pairs det F with its dual, and the displayed Majorana
and mixed neutral-singlet blocks pair gauge singlets. The charged and neutral
copies of a weak-doublet kinetic/bulk coefficient must stay the same family
field. Arbitrary independent component coefficients, a generic active LL
Majorana block, or a direct doublet-singlet constant are not covariant singlet
promotions. The latter two require the Higgs contractions in (2). Singlet
promotion therefore does not supply the missing far-end Hom(R_s,R_d) map.

For varying h use (4a) in the covariant boundary action, including the transformed
boundary norm. If a moving frame is used, its four-dimensional derivative is
D_mu + U_h^-1 nabla_mu U_h. Dropping this connection term would not be the
same covariant action. The earlier amplitude-only choice
exp[(theta/(2v)) [[0,-J_h],[J_h dagger,0]]] remains a negative control: its
angle is theta |h|/(2v), and it loses the fixed clutch away from |h|=v.
Equation (4a) repairs that limitation by the explicitly added diagonal
deformation. The neutral-line obstruction below survives; it does not forbid
every compact-angle unitary extension.

## 3. A concrete obstruction to an unrestricted fixed neutral Card

A single neutral component of F dual is not a G subrepresentation: the rank-one
projector diag(1,0) fails to commute with weak rotations. A nonzero h selects a
neutral line and an electromagnetic reduction; the expression h/|h| used by a
fixed broken-phase frame is undefined at its zeros.

Take X=S4 with its spin structure, E trivial, and F the rank-two SU(2) instanton
bundle with integral c2(F)=1. This is an allowed faithful G bundle, even one
that lifts. If F had a nowhere-zero section it would split as 1 direct-sum L
using its Hermitian metric. Since H2(S4;Z)=0, L is trivial, forcing c2(F)=0,
a contradiction. Consequently no everywhere nonzero h, neutral line of that
form, or invertible J_h in (4) exists on this background. The same obstruction
rules out a global rank-one projection in F on S4.

Thus no extension preserving this fixed broken-phase Card and neutral split
can cover all allowed bundles. A full covariant action with h allowed to vanish
does cover them. The enlarged compact cap (4a) preserves theta's clutch, while
its generator, masses and mode decompositions change. In particular arg det of a local mass and an EFT that
integrates out all of its fields are not global coordinates on this category.
This does not assert that every covariant Dirac operator has a zero whenever h
vanishes at one point; the obstruction is to the claimed global split and
uniformly invertible mass premise.

## 4. Local and global anomaly calculation

For one generation the exact integer-charge sums are

\[
 A_{SU3^3}=2-1-1=0,\quad A_{SU3^2q}=2-4+2=0,\quad
 A_{SU2^2q}=3-3=0,
\]
\[
 A_{q^3}=6-192+24-54+216=0,\qquad
 A_{q\mathrm{grav}^2}=6-12+6-6+6=0.
 \tag{5}
\]

There are four weak doublets per generation, counting colour, so the ordinary
Witten sign is also even. These checks alone are not the global proof.

For arbitrary SU(5) Chern roots x_i with sum x_i=0,
sum_{i<j}(x_i+x_j)^3=sum_i x_i^3. The cubic character of exterior-square V
therefore cancels that of V dual; its degree-one character also vanishes.
The full six-form index density I6=[A-hat ch(W)]6 is identically zero. In the
spin AHSS for BSU(5), the only candidate in total degree5 is
H4(BSU5;Z2)=Z2. The differential from H6(BSU5;Z) is surjective because
Sq2(c2)=c3 mod2, eliminating it. Hence Omega5Spin(BSU5)=0. This calculation
and its SM restriction are established in
[Garcia-Etxebarria and Montero, section3.4](https://arxiv.org/abs/1808.00009).

Every G bundle induces an SU(5) bundle V, on four- or five-manifolds. On a
closed spin five-manifold Y the induced data bound a spin six-manifold Z with
an SU(5) bundle. Write xi=(eta+h_kernel)/2 for the reduced eta invariant of
the representation W. The APS relation gives

\[
 \exp(2\pi i\xi_W(Y))
 =\exp\left(2\pi i\int_Z I_6(W)\right)=1.
 \tag{6}
\]

The possible opposite sign convention in the anomaly exponent gives the same
identity. This applies to all closed five-manifolds, including mapping tori of
large gauge transformations and spin diffeomorphisms. Neither a real eta
invariant nor a paired local spectrum was used. Direct calculations also give
Omega5Spin(BG)=0 and Omega4Spin(BG)=Z4; see
[Davighi, Gripaios and Lohitsiri, equations4.45 and4.50](https://arxiv.org/html/1910.11277#S4.SS5).
The checker records these as sourced mathematical inputs; it does not pretend
to enumerate bundles or verify a bordism theorem numerically.

## 5. Trivialization on nonbounding four-manifolds

The determinant-line and gluing framework is that of
[Dai and Freed](https://arxiv.org/abs/hep-th/9405012). Merely writing a bounding
five-manifold for every X would be wrong. A concrete reference prescription
removes that gap.

Set x=c1(F)=-c1(E), and define the integral characteristic numbers

\[
 a=\int_Xc_2(E),\quad b=\int_Xc_2(F),\quad
 c=\frac12\int_Xx^2,\quad d=\frac1{48}\int_Xp_1(TX).
 \tag{7}
\]

Spin makes x squared even by the Wu formula, and d is integral by the spin
signature divisibility. Four explicit generators have independent unit values:
an SU(3) instanton on S4 for a, an SU(2) instanton on S4 for b,
S2 times S2 with F=L_x direct-sum 1 and E=L_-x direct-sum 1 direct-sum 1,
x the sum of the two unit two-classes, for c; and the appropriately oriented
K3 with trivial gauge bundle for d. The third example has c=1 and a=b=d=0
and generally has no sixth-root hypercharge line. Since Omega4Spin(BG)=Z4,
these four independent integral numbers identify the full bordism class:
the map is surjective and its rank-zero kernel in a free group is zero.

Choose a unit vector in the fermion anomaly line of each generator once,
and the dual for reversed orientation. Use tensor products for the reference
representative R(a,b,c,d). The difference X minus R bounds a spin G five-bordism.
The exponentiated eta gluing construction transports the reference vector to
the line at X. Two choices differ by a closed spin G five-manifold; (6) makes
that difference exactly one. Closed loops of connections and spin metrics
likewise have trivial holonomy. This supplies a monoidal, gauge-equivariant
trivialization with the chosen reference phases, including nonbounding X.
The super-line parity causes no additional interchange sign here: one generation
has index 4 integral ch2(V) minus 16 integral p1/24
=8c-4a-4b-32d, which is even. Three generations preserve this property.

Yukawa fields and other smooth zero-order masses do not change the anomalous
principal symbol. Keeping their full section spaces, including h=0, allows the
equivariant contraction (h,m)->t(h,m), 0<=t<=1, to identify their anomaly problem
with this one. A gauge-invariant scheme can therefore use this trivialization
through zero loci. The fermionic section itself may vanish there; no argument
of a zero determinant is assigned. Massive vectorlike additions have trivial
anomaly and can use their positive-reference regulator without changing (6).
This applies to the finite KK completion in section2 at every cutoff.

The result concerns the fermionic measure/anomaly line of the stated spin G
theory. It does not prove a nonperturbative ultraviolet construction of its
interacting infinite graph, an absolute renormalized determinant at arbitrary
energy, or the exact numerical phase of its determinant section. Taking the
absolute value of a chiral determinant would lose its smooth complex phase
and is not the supplied regulator. The positive paired-Gaussian convention of
the framed neutral torus is not promoted to positivity on this larger category.

## 6. What remains free, and the actual QCD matching interface

Different choices of the four reference phases already permit

\[
 Z[X,A,h]\longmapsto
 e^{i(\alpha_E a+\alpha_F b+\alpha_x c+\alpha_g d)}Z[X,A,h],
 \qquad \alpha_j\in\mathbb R/2\pi\mathbb Z.
 \tag{8}
\]

These are gauge- and diffeomorphism-invariant topological counterterms, not
anomalies. They preserve all flat trivial-bundle magnitude checks. Additional
ordinary field-dependent CP-odd local operators can also be present. Thus
anomaly cancellation cannot choose a physical theta angle or remove weak CP.

In the orientation/index convention of the protected-phase note the traceless
colour and weak charges are

\[
 Q_3=\int(\operatorname{ch}_2(E)-x^2/6)=\frac{2c}{3}-a,
 \qquad Q_2=\int(\operatorname{ch}_2(F)-x^2/4)=\frac c2-b.
 \tag{9}
\]

They may be fractional separately. On the S2 times S2 example, Q3=2/3 and
Q2=1/2. A 2pi shift of theta3 alone is therefore not a redundancy at fixed
other counterterms. This is why matching only a real-valued eta number or a
chosen quark determinant logarithm cannot settle all-bundle phase matching.

The ordinary massive colour-flavour formula theta_bar=theta3+arg det(Mu Md)
remains valid on the separately lifted QCD sector, with the common regulator
and anomaly convention fixed. More generally heavy/light elimination must
match the whole phase character and the full regulated Schur operator. Across
Higgs defects or a singular heavy block that split must be changed; (6) does
not rescue an invalid inverse.

The existing added PQ fermions in `PROTECTED_PHASE_MATCHING_2026-09-07.md`
have the exact index

\[
 3I(E)-I(\det E)-8I(1)=2c-3a=3Q_3.
 \tag{10}
\]

Consequently their compact-axion mass phase exp[i t(2c-3a)] is well-defined
for t modulo2pi on every spin G bundle. The present construction supplies the
previously assumed gauge-invariant light-sector measure for that **SM EFT**.
The shift-Ward argument can then remove an arbitrary constant coefficient
along Q3 under its stated exact-PQ assumptions. It does not remove the three
independent complementary topological characters, weak-CP sources, axion quality
violations or the need to keep core fermions when the PQ scalar vanishes.
An enlarged U(K) spectator parent, if adopted separately, requires its own
chiral embedding and matching; this theorem does not identify it with the
elementary PS or metric-fibre parent.

## 7. Verification and residual scope

The companion checker passes 24 checks. It performs exact quotient-charge and anomaly sums, the full SU(5)
cubic polynomial identity, explicit covariant Yukawa and Higgs-cap transcription
checks, a nonzero neutral-projector commutator, integer/fractional characteristic
examples and the PQ index identity. It additionally checks the repaired compact
clutch, reference Card rephase, whole conjugate transport and the Spin(5)
symplectic counterexample. Its JSON distinguishes analytic deductions
and sourced bordism inputs from numerical transcription witnesses.

Established: a global anomaly-line trivialization for the specified full SM
plus sterile matter on all closed oriented spin faithful bundles; an explicit
choice of reference phases; covariant operators and a regulated graph
completion; and a counterexample to extending the fixed neutral Card unchanged.
Still separate: unorientable/Pin or nonspin theories, extra gauged discrete/deck
symmetries, spacetime boundaries and their inflow, an interacting continuum graph
regulator and physical coefficient selection. None of these additional domains
is covered by replacing their structure group with Spin times G by notation.
