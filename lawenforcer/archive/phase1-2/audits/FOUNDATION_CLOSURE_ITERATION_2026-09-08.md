# Nonlinear iteration, a fixed-slab cutoff and uniqueness in the selected S2 chart

Date: 2026-09-08. New foundation closure successor. Earlier action, inverse, reference, canon and manuscript files are unchanged. The theory is the selected leading two-derivative classical S2 action; the ordinary bosonic body and its later finite-Grassmann hierarchy are distinct.

**Result.** In the selected positive graph/gauge chart, fully compatible smooth bosonic Cauchy data have a unique local smooth S2 solution, with continuous dependence relative to that compatible data class. The body and mixed inverse companions now supply fixed losses for the actual normalized residual. The fixed-slab cutoff in section 5 meets one finite Nash–Moser smallness test without making an assumption about shrinking-time constants. Section 6 proves uniqueness separately by the common-form energy estimate. The theorem retains every initial Gauss, Einstein and corner constraint; it does not assert that arbitrary near-reference data satisfy them.

## 1. Normalize the residual itself before differentiating

Use the exact complementary Routhian, fixed reference Coulomb slice, independent sigma coordinates, raw natural source tuple, complementary pressure and harmonic Einstein residual of [INVERSE_REDUCTION](FOUNDATION_INVERSE_REDUCTION_2026-09-08.md). Let E denote that residual map in a fixed physical chart, including the natural rows. The finite temporal multiplier is set to zero only after reduction. Its nine Gauss values are monitored initial constraints, not independent freely prescribed output functions. The harmonic subsidiary is likewise not an additional arbitrary source.

The gravitational row in that note is

\[
 E_g=M^2(G-D_g C)-T.
 \tag{1}
\]

For a covariant symmetric tensor S in four dimensions, define

\[
 T_g S=S-\tfrac12g\,\operatorname{tr}_g S,
 \qquad T_g^2=I,
 \qquad \widetilde E_g={2\over M^2}T_g E_g .
 \tag{2}
\]

Choose fixed minus signs on the matter variational rows to give their positive time-mass convention, including the corresponding pressure/source signs. These are part of the definition of the new residual map tilde-E, not multipliers inserted only into an estimate. Its zeros are exactly the old reduced zeros. Its metric principal term is minus g^(ab) partial_a partial_b on each metric component in the fixed coordinate frame. Near the selected reference its time mass and spatial wave form are positive in the ordinary component norm. This is a PDE energy norm, not positivity of the gravitational action's DeWitt form.

The derivative is, necessarily,

\[
 D\widetilde E_g[h]={2\over M^2}
       (T_g DE_g[h]+DT_g[h]E_g).
 \tag{3}
\]

The added term is zero order in h, with at most two local body derivatives in its coefficient and the existing integrated graph stress. Explicitly DT_g[h]S=−h tr_g(S)/2+g tr(g^(-1)h g^(-1)S)/2. It is retained off shell. The corresponding second derivative is

\[
 \begin{split}
 D^2\widetilde E_g[h,k]={2\over M^2}\big(&T_g D^2E_g[h,k]
       +DT_g[h]DE_g[k]+DT_g[k]DE_g[h]\\
       &+D^2T_g[h,k]E_g\big).
 \end{split}
 \tag{4}
\]

These terms use no higher differential order than the original second-order map. Cross metric/matter terms have at most first derivatives of the unknown variation after the Einstein-frame and harmonic choices. The pressure pairing remains fixed and linear. Averaging separately chosen body-dependent equation symmetrizers would not give the mean-value identity for E; section 6 instead averages derivatives of this explicitly defined tilde-E.

## 2. Fixed flat Banach scales and initial data

Fix one slab [0,T0] and a positive reference chart. Use ordinary component Sobolev norms on the four-dimensional spatial cylinders, independent boundary sigma on T3, and base fields on T3. Let Z_m be the sum of L2 norms of time/spatial derivatives of total order at most m, as in [INVERSE_ITERATION, (10)](FOUNDATION_INVERSE_ITERATION_2026-09-08.md). Set

\[
 \mathbb X_m=Z_{m+2}(U)\oplus Z_{m+1}(p),\qquad
 \mathbb Y_m=Z_m(f)\oplus
 \sum_{j+k\le m}L^2_tH^{k+1/2}_{\partial}(\partial_t^jh_N).
 \tag{5}
\]

Here the sum in a norm expression means the corresponding finite product norm. The positions contain the independent sigma, not its replacement by a bulk trace. Pressure has its actual fixed value rows and complementary normalization. Essential rows and the fixed Coulomb slice are built into the unknown spaces; physical natural rows are in the output. No independent pressure Neumann datum or finite Gauss output is appended.

Each space is the completion of smooth fields flat at t=0 with these fixed linear restrictions. Its intersection over m is smooth and flat, by component Sobolev embedding and the trace theorem; it is not a collection of arbitrary distributional boundary values. At finite grade only the time traces warranted by that grade are fixed. The highest-time position term is genuinely spatial H0. The universal extension, thin forbidden-value collar, weak Coulomb projection and signed causal all-moment kernel of INVERSE_ITERATION provide smoothing on these completions, including that H0 term. The same operators work at every grade. Natural sources retain their half-order baseline. All constants refer to this fixed slab.

Choose one fully compatible smooth initial datum and one smooth Borel curve U* realizing all its equation-generated jets, including the auxiliary and natural-row jets. A diagonal cutoff construction supplies such a curve for a fixed smooth jet sequence; a continuous linear section on arbitrary unrestricted jet lists is neither assumed nor needed. Choose T0 small enough once that U* remains in the positive chart. Translate the normalized map:

\[
 \mathcal F(v)=\widetilde E(U_*+v)-\widetilde E(U_*),
 \qquad R_* =\widetilde E(U_*),\qquad \mathcal F(0)=0.
 \tag{6}
\]

Pressure is included in v and in the formal curve. Compatibility implies that every bulk, independent-sigma and natural component of R* is flat. A formal initial jet sequence that fails an actual source or corner row does not acquire compatibility merely by applying Borel's theorem.

## 3. Quantitative second derivatives and the proved mixed inverse

The local S2 densities have finite differential order two in their Euler map. The only eliminated temporal field is the ordinary complementary Gauss solution alpha=L(U)^(-1) B(U,dot-U). Its first two parameter derivatives are

\[
 \alpha_h=L^{-1}(B_h-L_h\alpha),\qquad
 \alpha_{hk}=L^{-1}(B_{hk}-L_{hk}\alpha-L_h\alpha_k-L_k\alpha_h).
 \tag{7}
\]

The natural components of every source on the right are part of these equations. Time differentiation uses the same resolvent identities. The actual Wilson Hessian includes its ordered transport term; the new [REFERENCE_TAME proof](FOUNDATION_REFERENCE_TAME_2026-09-08.md) controls its operator and parameter variations without assigning smoothness to a diagonal-step kernel. Equations (3)–(4), the residual-contracted field-chart Hessian and the reduced-action Schur term are additional compulsory contributions.

For a coefficient/transport tuple a, the assembled spatial result has one-high-factor bounds for the local operator, its first two parameter derivatives and the ordinary Robin/cross maps. [CLOSURE_BODY, sections 3–7](FOUNDATION_CLOSURE_BODY_2026-09-08.md) now proves their physical mixed-time transfer. In its conservative coefficient version nu=20, with a fixed low body bound B0, it has the shape

\[
 \begin{split}
 A_m(U)&\le C_m(B_0)(1+\|U\|_{Z_{m+\nu}}),\\
 B_m(U;h)&\le C_m(B_0)\big[\|h\|_{Z_{m+\nu}}
       +(1+\|U\|_{Z_{m+\nu}})\|h\|_{Z_{b_0}}\big],
 \end{split}
 \tag{8}
\]

with the analogous second-direction bound containing only one high body/direction factor. The constants are uniform on the specified bounded low chart. The coefficient norm includes its fixed reserve of supremum derivatives; that reserve is paid once. The same grading includes alpha_t, the natural conormal, pressure and the highest pure-time weak Gauss input. At the latter rung a general H0 velocity is acted on by the weak map L^(-1)r* into H1; it is not assigned a classical normal trace.

There is a distinct, stronger finite-level mapping result, needed for the inverse theorem. Write Q_m(alpha)=sum_(j+k<=m)||alpha^(j)||L2H^(k+2)+||alpha^(m+1)||L2H1. The Sobolev-coefficient proof in CLOSURE_BODY section 4 maps U in Z_(m+2) continuously twice differentiably to Q_m, for m>=20. The natural output at time grade m uses alpha^(m) in H2 and its H^(1/2) normal trace. The top pure-time alpha^(m+1) is only H1; its value trace suffices for the independent sigma equation, and one interior derivative is L2. Thus tilde-E is C2 from X_m to Y_m at these finite levels. This conclusion does not infer C^(m+4) regularity from H^(m+2), and does not take the forbidden top normal trace.

Multiplication, the natural trace bound and the marked parameter identities (7) consequently give

\[
 \begin{split}
 \|\mathcal F''(v)[h,k]\|_{\mathbb Y_m}
 \le C_m\big[&\|h\|_{\mathbb X_{m+r}}\|k\|_{\mathbb X_{m_0}}
       +\|k\|_{\mathbb X_{m+r}}\|h\|_{\mathbb X_{m_0}}\\
       &+(1+\|v\|_{\mathbb X_{m+r'}})
            \|h\|_{\mathbb X_{m_0}}\|k\|_{\mathbb X_{m_0}}\big].
 \end{split}
 \tag{9}
\]

We take m0=30 and r=r'=20. The direct bound before converting to X has high body/direction index Z_(m+22) and fixed low direction Z32, with body constants controlled by Z30. The derivation places the two-derivative unknown in the high Sobolev slot or a differentiated coefficient in the high body slot; parameter identities (7) retain their order and source rows. The local two-jet terms, ordinary Green words and ordered Wilson products each have only one high factor. Equations (3)–(4) add no derivative order. This proves (9) with the stated conservative indices; no optimal loss is claimed.

The [joint time/base energy and normal reconstruction proof](FOUNDATION_CLOSURE_INVERSE_2026-09-08.md) supplies the unique normalized off-shell causal inverse at every smooth v in that neighborhood:

\[
 \mathcal F'(v)\Psi(v)g=g,\qquad
 \|\Psi(v)g\|_{\mathbb X_m}
 \le C_m\big[\|g\|_{\mathbb Y_{m+s}}
        +(1+\|v\|_{\mathbb X_{m+s'}})\|g\|_{\mathbb Y_{m_0}}\big].
 \tag{10}
\]

Its physical estimate is X_m(response)<=C_m(T0,gaps,||U||Z30)[||g||Y_(m+8)+(1+||U||Z_(m+30))||g||Y8]. Therefore (10) has s=8 and s'=28. The extra stiffness auxiliary is estimated in the companion and may be forgotten here; it is not an extra physical initial datum. The source is the full flat reduced evolution/natural tuple and need not satisfy a homogeneous physical Ward identity. The inverse includes the normalized-residual term (3), all moving conormal terms and the terminal weak pressure reconstruction. Multiplying an old inverse by T_g alone would omit one of these terms.

## 4. What the primary inverse theorems actually say

The primary [Secchi paper, assumptions 2.1–2.2, definition 2.3 and theorem 2.4](https://iris.unibs.it/bitstream/11379/483535/1/Nash-Moser-Secchi2.pdf) was checked directly. It uses integer Banach scales and requires all-grade smoothing, a tame second derivative and right inverses throughout a low-norm neighborhood. The abstract threshold, in the original grading, is

\[
 m_*\ge m_0+\max(r,r')+\max(s,s'),\qquad
 \|f\|_{\mathbb Y_{m_*+s+1}}\le\epsilon .
 \tag{11}
\]

For a literal application define Xhat_m=X_(m+30), Yhat_m=Y_(m+30). The nonlinear map is C2 at every nonnegative index in this reindexed scale. The low index is now zero, and the same losses 20,20,8,28 give target index 48 and source index 57 in the hat grading. Equivalently choose

\[
 m_*=78,\qquad \|f\|_{\mathbb Y_{87}}\le\epsilon .
 \tag{11a}
\]

There is no assertion that the nonlinear map is defined on arbitrary raw X0=qZ2 data. The fixed shift leaves the smoothing exponents unchanged and its low neighborhood is an open ball in X30. Constants may include finitely many norms of the one fixed U* at each grade. The constant low-source term in (10) is absorbed by the higher source norm after this shift.

Secchi gives existence; section 3.7 upgrades the same constructed solution for smoother f. Thus smooth forcing needs one finite smallness condition, not a fresh interval at each grade. Right-invertibility alone does not give uniqueness: F(x,y)=x has the smooth right inverse g to (g,0) but an entire line of zeros.

Hamilton's local inverse theorem instead requires tame Frechet spaces and a smooth tame family of two-sided derivative inverses; its right-inverse version asserts local surjectivity. The [primary Hamilton article](https://www.ams.org/journals/bull/1982-07-01/S0273-0979-1982-15004-2/S0273-0979-1982-15004-2.pdf), part III, distinguishes these hypotheses. This note uses Secchi for existence and the direct energy argument below for uniqueness. It does not infer all of Hamilton's structural hypotheses from the existence of a few smoothing estimates.

## 5. A fixed-slab cutoff removes the shrinking-threshold problem

Hold T0, the Borel curve, its low positive neighborhood and the constants in (9)–(11a) fixed. Choose a smooth cutoff chi on the nonnegative half-line, equal to one on [0,1] and zero on [2,infinity). For 0<delta<T0/2 put

\[
 f_\delta(t)=-\chi(t/\delta)R_*(t).
 \tag{12}
\]

For every fixed source grade K and every N, flatness gives

\[
 \|f_\delta\|_{\mathbb Y_K([0,T_0])}\le C_{K,N}\delta^N.
 \tag{13}
\]

Indeed a j-th time derivative is the sum over a<=j of delta^(-a) chi^(a)(t/delta) partial_t^(j-a)R*. Its support is in [0,2delta]. Apply Taylor's remainder of order N+a in the required spatial/boundary norm. It uses the residual derivative of order j+N and produces delta^(N+a), canceling the cutoff cost. Thus a sharper explicit bound is C_(K,N) delta^(N+1/2) times the finite supremum source seminorm of R* at total grade K+N. This proves (13), including the half-order natural components. Already N=1 gives a positive-power smallness bound from finitely many residual seminorms. Derivatives of the cutoff are not omitted.

Choose delta so that (11a) holds for f_delta with the **fixed** epsilon of the fixed slab. The proved estimates (9)–(10) and the all-grade smoothing therefore give one smooth flat v_delta on [0,T0] satisfying

\[
 \widetilde E(U_*+v_\delta)=(1-\chi(t/\delta))R_*(t).
 \tag{14}
\]

It follows that the physical reduced residual is zero on [0,delta]. The same smooth solution is restricted to that positive interval at every grade. Beyond delta equation (14) is a deliberately forced reduced equation, not the physical S2 evolution. No claim that flatness beats an arbitrary shrinking epsilon(T) is made. There is no need to estimate that function: the theorem is applied only on T0.

The initial Gauss, Einstein and corner data are unchanged because v_delta is flat. On the physical interval the finite Noether identity first gives the retained Gauss values zero, the cross-pressure inverse gives p=0, and the homogeneous harmonic subsidiary gives C=0. These steps use the complete natural pairing. They are asserted on [0,delta], where the forcing in (14) vanishes, not on the cutoff-forced continuation.

## 6. Uniqueness from averaged normalized derivatives

Suppose two smooth normalized reduced solutions U0,U1 lie in a common convex low chart and have the same Cauchy data. Write h=U1−U0 and interpolate U_tau=U0+tau h, with the analogous affine pressure path. The exact mean-value equation is

\[
 \int_0^1D\widetilde E(U_\tau,p_\tau)[h,\delta p]d\tau=0.
 \tag{15}
\]

Each derivative has the already constructed common-form realization on the same position V and Hilbert H: positive mass M_tau, symmetric stiffness K_tau, skew first-order map D_tau and bounded lower maps. A common shift makes K_tau coercive. The constants and time derivatives are bounded uniformly in tau on this compact smooth path. The normalization (2) makes the harmonic metric block part of the same positive componentwise wave convention; (3) adds only an allowed lower term. Fixed-slice testing kills the fixed pressure gradient.

The mixed stiffness bookkeeping is explicit. Choose the symmetric cross form specified by the matter row and its transpose. Any mismatch in the normalized metric row is a V-to-H lower map: a graph derivative or endpoint trace enters the integrated base stress, where it is bounded by the V norm. Conversely a metric variation introduces at most one derivative into the matter row. There is no new cross time mass or second metric derivative in that row in Einstein variables. Thus normalizing the metric has not been used to discard an asymmetric boundary distribution.

Bochner-average these operators over tau. Positivity, shifted coercivity, skewness and all required low operator/time bounds are preserved. The averaged operator need not equal the derivative at one body, and need not admit a finite auxiliary representation: the zero-data variational energy estimate uses only those common-form properties. Applying it to the smooth h with h(0)=h_t(0)=0 proves h=0. The fixed complementary pressure equation then gives delta-p=0. Thus uniqueness does not follow from a right inverse; it follows from the separately checked energy class for the derivative of the actual normalized map.

For the actual estimate write the averaged equation on the fixed slice as

\[
 \overline M h_{tt}+(\overline M_t+\overline D+\overline B)h_t
                  +\overline K h+\overline T_1h=0,
 \quad
 \mathscr H=\tfrac12\langle\overline M h_t,h_t\rangle
             +\tfrac12(\overline K+\lambda)(h,h).
 \tag{15a}
\]

Choose the common finite lambda so that this energy is equivalent to ||h_t||H squared plus ||h||V squared. Differentiation cancels the stiffness pairing and the skew term; M_t, K_t, B, T1 and the added lambda term give dH/dt<=C H. Their bounds are uniform in tau but may depend on finitely many norms of the two smooth bodies. Zero initial energy and Gronwall give the assertion. Since h is already smooth, this argument needs neither a new averaged elliptic regularity theorem nor an existence theorem for the averaged operator.

This also proves independence of the Borel choice. Two constructions with the same fully compatible initial datum solve the same physical reduced equation on their overlapping physical intervals, so the uniqueness argument identifies them there. It does not identify their deliberately forced continuations beyond those intervals. Physical uniqueness is in the chosen gauge chart; with the initial gauge convention fixed, reconstruction gives the corresponding local gauge-equivalence statement.

## 7. Continuous dependence without a universal Borel section

### 7.1 Fixed jets and smooth reduced forcing

Secchi's additional-regularity argument gives more than membership in each high space. At any fixed target grade, its finite bootstrap gives a uniform high solution bound when the common low threshold is met and the finitely many higher source/background seminorms used at that grade are bounded. It raises regularity of the same iteration and does not demand that those high source norms be small.

Consider a convergent sequence of smooth flat reduced forces with fixed initial jets, in this common low neighborhood. The corresponding solutions therefore have a uniform Z_L bound at each fixed L. Apply the averaged weak-form energy argument to their difference with its actual difference force. For a natural V-star force g use the lift z=(Kbar+lambda)^(-1)g, including its first two time derivatives; its compensating equation is the full source-lift identity of INVERSE_TAME, not a dropped boundary current. The low force norm Y8 is a conservative sufficient bound for those derivatives on the fixed slab. It gives

\[
 \|h\|_{Z_1}\le C\left(\|h(0)\|_V+\|h_t(0)\|_H
                         +\|g\|_{\mathbb Y_8}\right)=:C\varepsilon_1.
 \tag{16}
\]

The constants are uniform on the considered bounded family. At fixed jets the two initial differences are zero. For 1<=k<L, ordinary interpolation on the fixed spacetime cylinders gives

\[
 \|h\|_{Z_k}\le C_{k,L}\,
       (2B_L)^{(k-1)/(L-1)}
       \varepsilon_1^{(L-k)/(L-1)},\qquad
              \sup_n\|U_n\|_{Z_L}\le B_L.
 \tag{17}
\]

Hence the positions converge at every grade. The eliminated Gauss potentials converge by the body's continuous finite-level maps. The pressure then converges through its fixed complementary full-form equation and the continuous nonlinear residual map. No fictitious source is appended to pressure, and no averaged high-order spatial inverse was used. This proves continuous dependence in the fixed-jet smooth reduced source topology.

### 7.2 Compatible Cauchy families and sequence-adapted extensions

All Cauchy data here belong to the same fixed bundle, gauge and spin chart and satisfy the full Einstein/Gauss constraints and the entire source/corner recursion. The admissible set need not be an open subset of unconstrained data: the compact KID and finite charge restrictions remain. For a prescribed compatible smooth family with uniformly controlled Borel curves, the previous argument already gives a common local interval and continuous dependence.

The need for those curves does not force a universal continuous Borel operator. Suppose d_n converges to d_0 in the relative C-infinity topology of fully compatible initial data. For every fixed j its formal jet a_(j,n) converges in every fixed spatial seminorm, because the jet recursion consists of finite differentiation/composition and the continuous complementary Gauss maps. In particular sup_n||a_(j,n)||_k is finite for every fixed j,k.

Choose one decreasing sequence epsilon_j for this whole convergent sequence and form, in coordinates relative to the fixed reference,

\[
 U_{*,n}(t)=U_{ref}
       +\sum_{j=0}^\infty {t^j\over j!}
                  \chi_0(t/\epsilon_j)a_{j,n}.
 \tag{18}
\]

Here chi_0 is one near zero and compactly supported; the j=0 reference difference and the finitely many low terms have their declared jets. For j sufficiently large choose epsilon_j so that the j-th summand is at most 2^(-j), uniformly in n, in every mixed seminorm of order at most j/2. This is possible because differentiation to an order k<j leaves a positive power epsilon_j^(j-k); the finitely many sup_n jet norms at that step are finite. The tail converges uniformly in every fixed seminorm. Finite sums converge as n tends to infinity. Thus U_(*,n) converges to U_(*,0) in C-infinity and realizes the correct jets for every n. The fixed linear value/slice restrictions are preserved term by term.

This is a sequence-adapted construction, not a continuous linear section on the unrestricted product of all jet spaces. Uniqueness makes the eventual physical solution independent of this choice. Convergence of these curves gives a common positive slab, uniform finite low inverse/nonlinear constants and uniform residual bounds. Choose one cutoff delta in (12) for the family. At each higher grade their bounded smooth curves/residuals and the same regularity bootstrap give bounded solutions. Their difference force on the fixed slab is the difference of (1−chi_delta)R_(*,n), which converges smoothly; on [0,delta] it is zero. Equations (16)–(17) therefore prove convergence in every grade on that common physical interval.

The common local-existence constants require only finitely many background seminorms in the finite initial Nash–Moser induction and in its Y87 cutoff test. A relative neighborhood of one compatible datum can bound those finitely many formal initial jets. In (18) the remaining high-j tail can be made uniformly bounded in those particular seminorms independently of its other high norms. Hence the slab, low threshold and cutoff can be chosen uniformly in such a neighborhood. For any convergent sequence within it the preceding sequence-adapted construction additionally supplies the high bounds needed for (17). Since the compatible C-infinity data space is metrizable, this sequential argument gives continuous dependence in its relative topology. It does not prove that unconstrained initial data can be projected into that set.

## 8. The resulting local theorem and its limits

**Local S2 body theorem.** Fix the selected generic reference bundle/gauge sector, a positive kinetic/lapse/length chart, its uniform principal boundary margin and its finite reference complement. Let smooth Cauchy data lie in that chart and satisfy all initial Einstein, Gauss and equation-generated corner conditions. The normalized reduced equations have a smooth solution on a positive common interval, constructed with the fixed losses (9)–(11a) and the cutoff (12). The subsidiary identities restore the physical S2 equations on that interval. The solution is unique in the common gauge chart and depends continuously on fully compatible smooth data in the relative topology just described. No analyticity assumption is made.

The theorem is a local result for the actual bosonic fields, independent sigma and sourced relative-PQ system; it is not confined to a stationary or finite-dimensional invariant ansatz. Admissibility remains substantive. Earlier stationary and smooth Einstein–Maxwell embedded families supply nonempty examples, without implying arbitrary near-reference compact data are admissible.

The finite-Grassmann construction begins after this commuting bosonic body has been obtained. At each positive degree it solves the proved forced tangent/Dirac equations with their compatible initial sources and constraints; nilpotence makes the hierarchy finite. This is not a classical commuting-spinor replacement or a claim that arbitrary higher-degree initial constraints are automatically admissible.

The theorem has no uniform assertion at a degenerating kinetic matrix, collapsing complement gap, changing endpoint rank, or outside the chosen chart. It is neither an unrestricted higher-curvature evolution theorem nor a global-in-time result. Physical action selection, observed matching, radiative/global vacuum and PQ quality, and quantum construction remain outside this classical local closure.
