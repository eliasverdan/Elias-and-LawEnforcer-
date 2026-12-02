# Charged graph characteristic, augmented resolvent and relative heat trace

**2026-09-07. Bounded supplement to COMMON_GRAPH_OPERATOR_DOMAIN_2026-09-07.md.**

For the declared flat charged v2 Card, at every fixed positive finite short-edge
scale s, the full matching determinant is the characteristic of the constructed
self-adjoint augmented KK operator. Its relative logarithmic magnitude therefore
determines the complete relative KK heat trace. The proof below retains both the
far-end kinetic states and the cap determinant; neither is an optional factor.
It uses the actual transfer and matching matrices, not a sampled KK tower.

This closes a local **charged magnitude** identification within the supplied graph
construction. It does not select that graph from the metric fibre, prove a physical
Card, determine a global phase, or identify the algebraic s=0 limit with a new
collapsed-edge self-adjoint operator. The neutral sector's complete conjugate
cap/domain identification remains a stated extra step; section 7 separates its
already established algebra from that step.

## 1. Concrete objects and fixed scope

Use the physical differential expression, endpoint signs, positive boundary
inner products and augmented domains of the common-domain note:

\[
 D_y=\begin{pmatrix}0&-\partial_y-M\\\partial_y-M&0\end{pmatrix},\quad
 \langle\psi,D_y\phi\rangle-\langle D_y\psi,\phi\rangle
 =-\langle x_\psi,y_\phi\rangle+\langle y_\psi,x_\phi\rangle.
 \tag{1}
\]

The charged Card has real diagonal bulk M, strictly positive Hermitian far and
junction kinetic matrices, a Hermitian opposite-chirality junction bridge, and
independent high/long junction sources. The long doublet and singlet bulk masses
coincide. The far Wilson rotation is the real unitary matrix U(theta) in the
continuous proof. It acts on the two internal components in both physical
chiralities, and commutes with the long bulk mass.

All lengths are positive. The large-W trajectory with s in (0,1] preserves these
properties. We identify the weighted Hilbert spaces at different theta using
their fixed far-source labels and kinetic metric. No theta-dependent nonunitary
normalization is inserted into the physical inner product.

The charged source files used here are:

* `GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py`: `matrix_transfer`,
  `long_polarizations`, `nd_from_polarized_transfer`, `matching_parts`.
* `GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py`: `wentzell_signed`.
* `LARGE_W_ACTUAL_LIMIT_2026-09-07.py`: `ActualLimit.charged_matrix`, with its
  theta-independent support rescaling; equations (6)-(7) of its companion note.
* `CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md`, sections 2-5: exact charged
  cap/Schur factorization, actual positive Card inequalities and UV normalization.

The original unswitched v1 charged kinetic convention is not being certified.

## 2. A cap retains its own boundary kinetic norm

Temporarily cut the junction couplings. On each edge retain the **physical far
boundary kinetic state** and its condition

\[
 y_F+B_Fx_F-zK_Fx_F=0.
 \tag{2}
\]

For this Card B_F=0. At the junction impose x_J=0 to obtain the self-adjoint
cap-reference operator A_cap(theta). Its Hilbert space H_cap consists of the
bulk L2 space and the far boundary coordinates with their K_F norms. There is no
junction kinetic state in this reference space.

For z outside the cap spectrum, solve the bulk equation and (2) with arbitrary
junction source x. Define

\[
 \gamma(z)x=(\psi_z,x_F(\psi_z))\in H_{\rm cap},\qquad
 W(z)x=y_J(\psi_z).
 \tag{3}
\]

Here gamma is a solution map, not a resolvent. Applying (1) to solutions at z,w
and using their far conditions gives exactly

\[
 W(z)-W(w)^\dagger
 =-(z-\overline w)\gamma(w)^\dagger\gamma(z).
 \tag{4}
\]

The far endpoint contribution has moved to the left-hand side of the bulk
inner product: it is \(x_F(w)^\dagger K_Fx_F(z)\). Omitting it would give an
incorrect W derivative for eigenparameter-dependent far conditions. In particular,
for real z off the cap spectrum,

\[
 W(z)=W(z)^\dagger,\qquad W'(z)=-\gamma(z)^\dagger\gamma(z).
 \tag{5}
\]

Restore the junction kinetic state and bridge. Let K_J>0 and B_J=B_J dagger,
including both independent high and long source halves. Define

\[
 F(z)=B_J+W(z)-zK_J,\quad
 \Gamma(z)x=(\gamma(z)x,x)\in H_{\rm cap}\oplus(\mathbb C^d,K_J).
 \tag{6}
\]

It follows, with all adjoints using the indicated weighted norms, that

\[
 \boxed{F'(z)=-[\gamma(z)^\dagger\gamma(z)+K_J]
                  =-\Gamma(z)^\dagger\Gamma(z).}
 \tag{7}
\]

This sign agrees with a simple boundary-only pencil B_J-zK_J. It is the positive
physical norm, rather than a positivity claim about the Euclidean matching
matrix, that fixes spectral multiplicities below.

## 3. Krein formula and the cap contribution

Let A_theta denote the full augmented operator. On a common resolvent set its
resolvent satisfies

\[
 (A_\theta-z)^{-1}
 =\begin{pmatrix}(A_{\rm cap,\theta}-z)^{-1}&0\\0&0\end{pmatrix}
   +\Gamma_\theta(z)F_\theta(z)^{-1}
                      \Gamma_\theta(\overline z)^\dagger.
 \tag{8}
\]

To check the plus sign, solve first with x_J=0 for a given bulk/far source f.
Green's identity gives its junction trace
\(y_J=-\gamma(\overline z)^\dagger f\). With boundary forcing g the remaining
equation is
\(F(z)x=\gamma(\overline z)^\dagger f+K_Jg\), exactly (8). The zero in
the reference's junction block is an extended resolvent notation, not the
resolvent of a zero operator on that block. One may add the same auxiliary finite
reference resolvent on both sides of a relative comparison; it cancels.

The correction is finite rank. Taking its trace and using (7), first for real z
and then by holomorphic continuation, gives

\[
 \operatorname{Tr}\left[(A_\theta-z)^{-1}
       -((A_{\rm cap,\theta}-z)^{-1}\oplus0)\right]
 =-\partial_z\log\det F_\theta(z).
 \tag{9}
\]

For the Card let the cap relation, in a fixed endpoint initial-data frame, be

\[
 N_\theta(z)x_J+D_\theta(z)y_J=0.
 \tag{10}
\]

Its cap-reference characteristic is det D_theta: x_J=0 leaves D_theta y_J=0,
and the initial-data map is one-to-one. This statement includes the far boundary
state, since it is the trace of the same solution, with the kinetic term already
present in the far rows of (10).

Here is an explicit derivation of the cap normalization. Write
\(D_y=J_0\partial_y+V\), with
\(J_0=\left(\begin{smallmatrix}0&-I\\I&0\end{smallmatrix}\right)\).
Let T_z(y) be the fundamental solution with T_z(0)=I, and E the constant injection
of the free junction y_J data when x_J=0. Define
\(Y_z(y)=T_z(y)E\) and
\(R_\theta(z)=P_{y,F,\theta}+(B_F-zK_F)P_{x,F,\theta}\).
Then \(D_\theta(z)=R_\theta(z)Y_z(\ell)\), up to the already stated constant
endpoint frame factors. For forcing f in the bulk, put

\[
 (\mathcal P_z f)(y)=-\int_0^y
             T_z(y)T_z(u)^{-1}J_0 f(u)\,du.
\]

The solution with far boundary forcing g is exactly

\[
 \psi(y)=\mathcal P_zf(y)+Y_z(y)D_\theta(z)^{-1}
          [K_Fg-R_\theta(z)\mathcal P_zf(\ell)],\qquad
 v_F=P_{x,F,\theta}\psi(\ell).
\]

The same Volterra kernel P_z occurs at theta and zero and cancels in their
resolvent difference. Cyclically tracing the remaining bulk finite-rank kernel
gives \(-\operatorname{tr}[D_\theta^{-1}R_\theta\partial_zY_z(\ell)]\),
because variation of parameters gives

\[
 \partial_zY_z(\ell)=-\int_0^\ell
       T_z(\ell)T_z(u)^{-1}J_0Y_z(u)\,du.
\]

The far-boundary diagonal block contributes
\(\operatorname{tr}[D_\theta^{-1}K_FP_{x,F,\theta}Y_z(\ell)]\).
The weighted trace gives this same expression after conjugation by K_F^(1/2).
Since \(R_\theta'=-K_FP_{x,F,\theta}\), the sum of these two finite terms is
\(-\operatorname{tr}(D_\theta^{-1}D_\theta')\). Subtracting the reference
theta=0 therefore proves the relative cap identity

\[
 \operatorname{Tr}[(A_{\rm cap,\theta}-z)^{-1}
                     -(A_{\rm cap,0}-z)^{-1}]
 =-\partial_z\log{\det D_\theta(z)\over\det D_0(z)}.
 \tag{11}
\]

This calculation explicitly includes the far kinetic trace, rather than
identifying zeros alone. Initial-data frame and endpoint row changes are
constant in z for the Card, so their determinants have zero z derivative. The
physical evolution matrix has trace zero, and its normalized fundamental
determinant is one. Only differences of resolvents are traced: an individual
first-order Dirac resolvent in one dimension need not be trace class.

Combining (9) and (11) proves

\[
 \operatorname{Tr}[(A_\theta-z)^{-1}-(A_0-z)^{-1}]
 =-\partial_z\log{C_\theta(z)\over C_0(z)},\quad
 C_\theta(z)=\det D_\theta(z)\det F_\theta(z).
 \tag{12}
\]

If the cap depends on theta, its contribution in (11) must be included. It is
incorrect to apply (9) and quietly identify A_cap(theta) with A_cap(0).
Although (12) is written on an invertible cap chart, the full characteristic
extends through its artificial poles by the uneliminated matching matrix.

## 4. The actual charged v2 matrices are this full characteristic

Set z=iq, q>0, and Rhat=iR. The physical evolution becomes

\[
 \partial_y\binom L{\widehat R}
 =\begin{pmatrix}M&q\\q&-M\end{pmatrix}\binom L{\widehat R}.
 \tag{13}
\]

Its exponential is exactly `matrix_transfer`. In raw long-edge order
(L_d,L_s,Rhat_d,Rhat_s), `long_polarizations` takes the junction and far traces
of (1), with the Wilson rotation at the far end. Multiplying a left-source
boundary equation by i and writing a right source as Rhat gives the kinetic
coefficients +qK on left slots and -qK on right slots. An opposite-chirality
Hermitian bridge remains B_LR and B_LR dagger in these transformed equations.
These are precisely the keys negated by `wentzell_signed`. All these row and
column transformations are z-independent unitary phases, permutations or signs.

For a polarized transfer T with blocks T_ab, the transformed far equation is

\[
 [qZ_F^{\rm signed},I]T\binom{x_J}{y_J}=0,
 \quad N=qZ_F^{\rm signed}T_{11}+T_{21},\quad
 D=qZ_F^{\rm signed}T_{12}+T_{22}.
 \tag{14}
\]

This is exactly `nd_from_polarized_transfer`, separately for high and long edges.
Collecting the far equations (14) and the physical junction equations gives

\[
 M_{24}=\begin{pmatrix}
 N_h&0&D_h&0\\0&N_l&0&D_l\\
 qZ_h^{\rm signed}&\Lambda&I&0\\
 \Lambda^\dagger&qZ_l^{\rm signed}&0&I
 \end{pmatrix}.
 \tag{15}
\]

For the exact family the short arguments and s, sqrt(s) factors are those in
the large-W note. Its rescaled `charged_matrix` multiplies (15) by fixed
theta-independent row/column matrices and has determinant s^(-6) det M24. This
changes no relative logarithm at any fixed positive s and introduces no
z-dependent factor.

On an invertible cap chart, W=-D^(-1)N and elementary elimination gives

\[
 \det M_{24}
 =\det D_h\det D_l\det K_c,\qquad
 K_c=\begin{pmatrix}qZ_h^{\rm signed}&\Lambda\\
              \Lambda^\dagger&qZ_l^{\rm signed}\end{pmatrix}
              +\operatorname{diag}(W_h,W_l).
 \tag{16}
\]

Thus K_c is the physical F(iq) after exactly the constant charged-frame row and
column transformations above; D_h D_l is its cap characteristic in the same
frame. Equation (16), including its complete factors, is equation (5) of the
continuous proof. High factors are theta independent. Hence the actual engine
quantity

\[
 R_e(q,\theta)=\Delta_\theta\log|\det M_{24}|
 =\Delta_\theta\log|\det D_l|
       +\Delta_\theta\log|\det K_c|
 \tag{17}
\]

is the magnitude of (12), not merely a determinant sharing some sampled zeros.
This supplies the missing actual-Card correspondence for the charged sector.

## 5. Zero multiplicities, trace normalization and heat inversion

At a real eigenvalue z0 outside the cap spectrum, ker F(z0) maps bijectively
to ker(A_theta-z0) under Gamma. On that kernel the derivative (7) is strictly
negative, since K_J>0. Decompose the source space into the kernel and its
orthogonal complement and take the finite Schur determinant. Its kernel block
has a nondegenerate linear derivative. Therefore det F has a zero of order
dim ker(A_theta-z0). This is the actual physical spectral multiplicity; no
Jordan chains are hidden in the eigenparameter boundary condition.

At a cap eigenvalue, det D and det F separately have zeros or poles. Their
product is the holomorphic uneliminated characteristic (15). Choosing another
regular self-adjoint cap reference near that point, or applying the same Green
crossing form directly to (15), gives the same physical multiplicity. Spurious
cap zeros do not survive unless the full boundary problem has that eigenmode.
The argument includes z0=0; it does not replace the logarithm there by a primed
determinant without recording the changed zero-mode power.

Take the real part of i times (12) at z=iq. Since A is self-adjoint,

\[
 \boxed{\partial_qR_e(q,\theta)
  =q\operatorname{Tr}_{KK}\bigl[(A_\theta^2+q^2)^{-1}
                              -(A_0^2+q^2)^{-1}\bigr].}
 \tag{18}
\]

The KK trace here includes both signs of each nonzero charged mass and all zero
modes, but **no additional Pauli-spin multiplicity**. Use a relative trace of
logarithms, not a claim that the two operators commute. With
Delta K(t)=Tr_KK(exp(-t A_theta^2)-exp(-t A_0^2)),

\[
 R_e(q,\theta)=-\frac12\int_0^\infty{dt\over t}
                        e^{-q^2t}\Delta K(t).
 \tag{19}
\]

The trace-class resolvent difference proves the differentiated Laplace identity.
For the Card the local bulk and endpoint heat data at different theta are
unitarily equivalent: the long bulk mass commutes with U(theta), and the far
kinetic values are unchanged in their source labels. Consequently local UV heat
coefficients cancel in the relative trace. Together with q>0 this justifies
(19); equivalently one can define it by the differentiated relative trace and
the supplied UV normalization. The continuous proof establishes
R_e(q,theta) tending to zero exponentially, so the integration constant is fixed.
No arbitrary q-dependent zero-free factor can be inserted while retaining (12).

This identifies the entire charged relative spectrum for each fixed positive s.
It does not determine an absolute theta-independent spectral subtraction. The
algebraic s=0 determinant and its convergent integrals are separately proved;
calling it a heat trace of a collapsed graph requires a limiting operator/domain
construction, not merely setting an edge length to zero in this theorem.

## 6. Measure factors that are and are not fixed

The following bookkeeping is part of the identification:

* The far kinetic states enter gamma's norm and the cap characteristic. Junction
  states enter Gamma's norm. They are the traces of the same fermion and are not
  additional independent species.
* Passing from weighted boundary coordinates to orthonormal ones introduces the
  appropriate positive K^(1/2) factors. Their determinants are constant in z and,
  for this Card, theta independent in the declared source labels. The Wilson
  rotation and signed frame changes have unit determinant modulus. The s-family
  congruences are likewise theta blind at each fixed positive s.
* If a different construction uses theta-dependent nonunitary source coordinates,
  the Hilbert Gram determinant must be carried with them. Its constant-in-q
  relative contribution is fixed by the common UV normalization; an arbitrary
  finite theta-dependent counterterm is still a separate action input.
* A q-dependent change of boundary equations changes a coordinate determinant by
  its q-dependent Jacobian. It must be retained explicitly in (12), even when it
  has no zeros. Our identification uses the uneliminated raw-transfer equations;
  elimination factors are restored in (16).
* The two Pauli spin states and the fermion determinant sign are added when
  computing the four-dimensional action. With this KK convention one charged
  Dirac contribution is Xi_e=-2R_e. None of these magnitude identities chooses
  an eta exponent, anomalous counterterm or Pfaffian orientation.

## 7. Neutral algebra and the remaining identification

The existing continuous proof establishes, on its cap chart,

\[
 \det X_{24}=\det(D_hD_l)^2\det J,\quad
 R_N=2\Delta_\theta\log|\det D_l|
                     +\Delta_\theta\log|\det J|,
 \tag{20}
\]

with the fixed S1,S2 particle-hole frames and the stated T S1 J S2 accretive
matrix. The common-domain note constructs an explicit self-adjoint doubled
operator with antisymmetric Delta=bar(M) tensor epsilon_2. Its local boundary
pencil on the epsilon_2 eigenvalue -i sheet agrees with the engine mass/kinetic
block. Those are established facts.

To promote (20) to the neutral analogue of (12), one must additionally exhibit
the **whole** neutral cap problem as the conjugate physical bulk/far augmented
domain in that frame, for complex spectral z, and identify its cap-reference
determinant with the squared factor in (20). This includes the conjugate
representation, far kinetic metric, source and complementary-trace maps, and
their Green-form signs. A pointwise mass pencil and the algebraic factorization
alone do not prove it. This supplement does not silently fill in that transport.

The counting convention is unambiguous once that identification is supplied.
For the **full constructed neutral operator**, which already includes the two
epsilon_2 spin sheets and Nambu doubling,

\[
 R_N=\tfrac14\operatorname{Tr}_{\rm full}
       [\log(A_{N,\theta}^2+q^2)-\log(A_{N,0}^2+q^2)].
 \tag{21}
\]

Equivalently define the reduced KK trace as one half of the full trace. Then
R_N equals one half of that reduced log trace, in the convention of (19).
A single massive Majorana example has full eigenvalues +m,+m,-m,-m, whereas
its engine sheet has log determinant log(q^2+m^2); this fixes the factor in (21).
The Pfaffian then gives Xi_N=-R_N. Adding both an extra spin factor and a full
Nambu trace would double count; halving an already reduced Majorana action would
undercount.

Thus the charged finite-s relative heat identification closes within the explicit
flat graph model. Neutral full-domain transport, global phases, nonconstant
background interactions, and the metric-fibre/graph bridge remain separate work.
