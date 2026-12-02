# Gate 761A two-edge Real/Majorana and Pfaffian-line audit

**Date:** 2026-09-01  
**Status:** noncanonical structural audit; no frozen or canonical file changed  
**Rule:** inherited Card-A continuous data plus explicit discrete choices only;
no coefficient fit

## 1. Hard verdict

An explicit two-edge **representation-level** Real/Majorana lift exists.  It
is compatible with the coefficient-free graph-Hodge junction choice, the
charged Euclidean spin convention, a fixed Spin(5) component basis, the far
projectors, the version-2 partial particle--hole map and compensated particle
triality.  It adds no continuous parameter.

It is not yet a global physical determinant.  The actual quotient bundles,
the full doubled junction/cap operator domain and the non-liftable-quotient
eta holonomies have not been constructed.  Therefore the Pfaffian line is not
known to be orientable over the full gauge/Wilson configuration space.

The hard split is:

| target | result |
|---|---|
| covering-group and admitted-representation Real lift | **PASS** |
| fixed neutral Spin(5) Wilson/component map | **PASS** |
| graph-Hodge junction covariance with existing Z | **PASS**, after the explicit discrete Route-H choice |
| endpoint projector and finite cap algebra | **PASS** |
| neutral Majorana support and ordinary/refined triality arithmetic | **PASS** |
| regulated global triality action on the Pfaffian line | **NOT EVALUABLE** |
| literal claim that the old metric bundle or Card-A strings canonically select this lift | **FAIL** |
| full doubled Green/jump domain with the thin-contact regulator | **NOT EVALUABLE** |
| faithful-quotient Pfaffian-line orientability and eta holonomy | **NOT EVALUABLE** |
| extra continuous matched Gaussian datum beyond Card A | **NONE REQUIRED by every completed test** |
| overall physical two-edge Real/eta completion | **NOT EVALUABLE** |

Thus:

\[
 \boxed{\text{LOCAL REAL LIFT PASS;\quad CANONICAL INHERITANCE FAIL;\quad
 GLOBAL REAL/ETA COMPLETION NOT EVALUABLE}.}
\]

## 2. Explicit discrete choice of gauge groups and junction embeddings

Use integer charges \(y=6Y\) and \(x=6X\), and choose

\[
 H={SU(3)_c\times SU(2)_L\times U(1)_y\over\mathbb Z_6},
\]

\[
 G_w={SU(4)\times SU(2)_L\times SU(2)_R\over\mathbb Z_2},
\qquad
 G_H={SU(3)_c\times Spin(5)\times U(1)_x\over\mathbb Z_6}.
\]

The kernel generators are

\[
 z_H=(\omega_3,-1,e^{i\pi/3}),\qquad
 z_w=(-I_4,-I_2,-I_2),\qquad
 z_H^{\rm long}=(\omega_3,-1,e^{i\pi/3}).
\]

Fix the two junction maps by

\[
 \iota_w(g_3,g_2,e^{i\alpha})=
 \left(
 \operatorname{diag}(e^{i\alpha}g_3,e^{-3i\alpha}),
 g_2,e^{i6\alpha T_R^3}
 \right),
\tag{1}
\]

\[
 \iota_H(g_3,g_2,e^{i\alpha})=
 \left(
 g_3,\,
 (g_2,e^{i6\alpha T_R^3})\subset Spin(4)\subset Spin(5),\,
 e^{i\alpha}
 \right).
\tag{2}
\]

At \(\alpha=\pi/3\), (1) sends \(z_H\) to \(z_w\), while
(2) sends it to \(z_H^{\rm long}\).  Hence both maps descend to the displayed
faithful quotients.  The executable check also verifies that every admitted
high, long and junction representation is trivial under the corresponding
kernel.

Equations (1)--(2) register the previously missing algebraic embeddings.
They do not manufacture actual principal bundles or their non-liftable
\(\mathbb Z_6\) sectors.

## 3. Spacetime and internal Real structures

Retain

\[
 \epsilon=i\sigma_2,\qquad
 U_{5,\mathrm{Card}}=\operatorname{diag}(-\epsilon,+\epsilon),
\]

so the Euclidean spacetime-spin antiunitary

\[
 J_{\rm sp}=U_{5,\mathrm{Card}}K
\]

obeys \(J_{\rm sp}^2=-1\) and preserves the four base gamma matrices and
\(\gamma_\chi\).

For the internal Spin(5) spinor choose, with \(s_i\) acting on the weak
doublet and \(t_i\) on the two Spin(4)-chirality slots,

\[
 \Gamma_a=s_a\otimes t_2\quad(a=1,2,3),\qquad
 \Gamma_4=I_2\otimes t_1,\qquad
 \Gamma_5=I_2\otimes t_3.
\tag{3}
\]

The symplectic intertwiner

\[
 \Omega_5=\epsilon_s\otimes I_t
\]

satisfies

\[
 \Omega_5\Gamma_A^*\Omega_5^{-1}=\Gamma_A,\qquad
 \Omega_5\Omega_5^*=-I_4.
\tag{4}
\]

The Wilson action is now fixed, rather than guessed:

\[
 U_\theta=\exp[-\theta\Gamma_4\Gamma_5/2]
 =I_2\otimes
 \begin{pmatrix}
 \cos(\theta/2)&\sin(\theta/2)\\
 -\sin(\theta/2)&\cos(\theta/2)
 \end{pmatrix}.
\tag{5}
\]

It is exactly the charged-slice rotation, commutes with the Real structure
in (4), and preserves the two far Spin(4) projectors
\((1\pm\Gamma_5)/2\).

On a high multiplet, \(J_{\rm sp}^2=-1\) combines with the pseudoreal
fundamental of the relevant \(SU(2)_{L/R}\), whose square is also \(-1\).
On a long multiplet it combines with (4).  Thus the unitary parts

\[
 C_w=U_{5,\mathrm{Card}}\otimes\epsilon_{L/R},\qquad
 C_H=U_{5,\mathrm{Card}}\otimes\Omega_5
\]

obey

\[
 C_wC_w^*=+I,\qquad C_HC_H^*=+I.
\tag{6}
\]

Complex \(SU(4)\), colour and \(U(1)\) factors are handled without a mirror
fit by the canonical doubled bundle \(E\oplus\bar E\): the antiunitary
exchanges the two summands and conjugates the connection.  This construction
works for any complex representation and does not impose a bulk
particle--antiparticle twist on the undoubled gauge bundle.

## 4. Boundary Nambu Real map

In the mixed neutral order

\[
 (\nu_{hL},N_{hR},L^0_{lR},N_{lL}),
\]

let

\[
 P_R=\operatorname{diag}(0_3,I_3,I_3,0_3),\qquad P_L=I-P_R,
\]

\[
 Q=I_2\otimes P_L,\qquad E=\epsilon\otimes P_R,\qquad
 {\cal S}=\begin{pmatrix}Q&E\\-E&Q\end{pmatrix}.
\tag{7}
\]

Then

\[
 {\cal S}^T={\cal S}={\cal S}^{-1},\qquad
 {\cal S}^\dagger{\cal S}=I,\qquad\det{\cal S}=1.
\]

It leaves the two left slots in their particle/hole blocks and acts on
\(r=(N_{hR},L^0_{lR})\) by

\[
 r=\epsilon\bar n_r,\qquad\bar r=-\epsilon n_r.
\tag{8}
\]

Let

\[
 X=\begin{pmatrix}0&I_{24}\\I_{24}&0\end{pmatrix}
\]

be canonical Nambu exchange before (7).  In the all-left coordinates,

\[
 X_L={\cal S}X{\cal S}
 =\begin{pmatrix}0&R\\R&0\end{pmatrix},\qquad
 R=I_2\otimes(P_L-P_R),\qquad X_LX_L^*=I.
\tag{9}
\]

For the native lower-pairing minus, the local kernel obeys the Real skew
relation

\[
 {\cal A}(p)=-X_L{\cal A}(-p)^*X_L^T.
\tag{10}
\]

The one-channel consequence is

\[
 \operatorname{Pf}
 \begin{pmatrix}
 m\epsilon&-pI_2\\pI_2&-m^*\epsilon^*
 \end{pmatrix}
 =-(p^2+|m|^2).
\]

The machine audit verifies (3)--(10), including the exact transport of
Nambu exchange, at zero numerical residual apart from the quotient phase
roundoff \(6.7\times10^{-16}\).

## 5. Graph-Hodge junction compatibility

Choose Route H of the full BFV audit.  For every shared unbroken generator,
replace literal double \(A_5\)-Dirichlet by the graph-Hodge anti-Kirchhoff
degree-one plane and use the shifted junction connection

\[
 {\cal Q}_J=q_J+Z E_J.
\tag{11}
\]

This is a discrete structural choice.  The matrix \(Z\) is already in Card A.
No new coefficient is added.

All junction fermion covariant derivatives and contacts must use
\({\cal Q}_J\), not the old raw trace \(q_J\).  On the doubled fermion bundle
the connection is

\[
 \nabla_{\cal Q}^{\,N}=
 \operatorname{diag}(\nabla+\rho({\cal Q}_J),
                      \nabla-\rho({\cal Q}_J)^T).
\tag{12}
\]

Because \(Z\) is an \(H\)-intertwiner and the adjoint junction variables have
their usual real compact form, (12) is invariant under the Real exchange.
The broken relative sectors and the long Wilson-Higgs sector retain their
existing complementary projectors.

This proves local classical compatibility.  It does not evaluate the
coexact gauge/BFV determinant or prove the quantum master identity.

## 6. Cap and self-adjoint-domain split

At the projector level the lift passes:

- \(U_{5,\mathrm{Card}}\) preserves the spacetime chirality projectors;
- \(\Omega_5\) preserves the long Spin(4) projectors and Wilson rotation;
- the hole cap is the conjugate of the particle cap;
- direct-summing the ordinary cap with its conjugate, then applying
  \({\cal S}\), preserves maximal isotropy; and
- the version-2 chart-free identity
  \[
  \bar{\cal A}=R_L^T{\cal A}_{\rm red}R_L,\qquad
  \operatorname{Pf}\bar{\cal A}
  =\det D_s\,\operatorname{Pf}{\cal A}_{\rm red}
  \]
  is an exact congruence.

The physical operator-domain claim is nevertheless not evaluable.  Card A
contains identifiers such as synthetic-local-jump-v1 and
synthetic-nambu-domain-v1, not an actual doubled trace/jump map.  No common
thin-contact regulator has yet been shown to generate simultaneously the
kinetic contacts, Dirac bridges, Majorana contact, Green form and graph-Hodge
connection (11).  Strong ellipticity and maximal isotropy of that complete
regulated domain therefore remain unproved.

## 7. Majorana support and particle triality

The Majorana matrix acts only on the junction-neutral all-left singlets

\[
 (N_h^c,N_l).
\]

Under the faithful junction group and compensated particle triality these
slots are neutral.  Therefore every complex-symmetric Card-A matrix

\[
 M_6=\begin{pmatrix}M_{hh}&M_{hl}\\M_{hl}^T&M_{ll}\end{pmatrix}
\]

is allowed by gauge symmetry and triality.  The Nambu exchange maps
\(g_B\) to its conjugate action and hence commutes with the doubled
representation.  Ordinary high/long bridges join equal triality phases.

The existing anomaly audit also establishes, for three families:

- zero localized continuous anomaly polynomials at each endpoint;
- even weak-doublet parity;
- cancellation of the refined mod-nine compensated-triality class; and
- integral covering-group parity-anomaly half-levels with no required local
  Chern--Simons inflow.

Thus this Real lift does not force a spanning spectator or a
baryon-violating operator.  Triality permits \(M_6\); it still does not derive
its nonzero value or texture.  These are algebraic and anomaly-arithmetic
passes; the regulated action of triality on the global Pfaffian line remains
part of the unevaluated quotient eta problem.

## 8. Pfaffian line and eta prescription

A consistent candidate prescription needs only discrete data:

1. use the Card regulator mass signs and zero Chern--Simons representative;
2. orient the native free massive Pfaffian at \(\theta=0\);
3. continue that orientation along gapped paths; and
4. attach the exponentiated reduced eta invariant on the corresponding
   mapping cylinder or mapping torus.

For a closed loop \(\gamma\) in gauge/Wilson configuration space, the
orientation obstruction is

\[
 w_1(\operatorname{Pf})(\gamma)
 =\operatorname{ind}_2(D_{M_\gamma})
 =\operatorname{SF}(D_\gamma)\pmod2,
\tag{13}
\]

while the full phase holonomy is the corresponding exponentiated eta
invariant.  This determinant-line/holonomy relation is the content of the
[Dai--Freed theorem](https://arxiv.org/abs/hep-th/9405012); eta inflow also
detects global anomalies that a local anomaly polynomial can miss
([Witten--Yonekura](https://arxiv.org/abs/1909.08775)).

Current data do not evaluate (13).  In particular:

- the strings synthetic, synthetic-nambu-domain-v1 and
  synthetic-local-jump-v1 do not define an operator;
- the full principal bundles realizing (1)--(2), including non-liftable
  quotient sectors, are absent;
- no mod-two mapping-torus index has been computed for the large Wilson
  loop or the faithful-quotient gauge loops;
- the successful \(4225\)-point magnitude scan is not a global gap theorem;
  and
- magnitude periodicity does not determine Pfaffian sign holonomy.

Therefore a reference orientation can be **chosen**, but its path
independence and gauge invariance cannot yet be proved.  Card A does not
canonically orient the line merely by storing an orientation identifier.

## 9. Continuous versus discrete residue

No completed step requires a new continuous matched datum.

| residue | character |
|---|---|
| Route H rather than the literal projector or a junction BFV extension | discrete structural choice |
| gamma/component basis and signs of the Real intertwiners | basis convention |
| phases of irreducible Real intertwiners and family frames | continuous basis redundancy, absorbed by congruence of Card matrices |
| reference Pfaffian orientation | one discrete sign |
| regulator mass signs, eta branch, quotient lift and allowed CS counterterm | discrete or quantized |
| spectral-cut angle moved inside a fixed gap | continuous computational convention, with only discrete jumps at crossings |
| all masses, bridges and kinetic matrices | already serialized continuous Card-A data |

Hence

\[
 \boxed{\text{new continuous Real/Majorana matching coordinates}=0}
\]

for the candidate construction.  This is not yet a theorem that every
possible UV completion avoids an additional finite counterterm; that follows
only after the quotient eta/anomaly calculation.

## 10. Exact remaining data and next computation

To turn the local PASS into a global physical PASS, construct:

1. principal bundles
   \((P_w,P_H,P_J,\Phi_w,\Phi_H)\) realizing (1)--(2) on all liftable and
   non-liftable quotient sectors;
2. the regulated doubled Dirac Green form and full graph junction jump map,
   using \({\cal Q}_J\) in every matter contact;
3. a proof of maximal isotropy, strong ellipticity and a uniform Euclidean
   gap for that operator;
4. mapping-torus generators for the Wilson large-gauge loop, both faithful
   quotient gauge groups and compensated triality; and
5. their mod-two indices and exponentiated eta invariants with the Card
   regulator signs.

These are geometric, operator-domain and discrete-topological computations,
not a parameter fit.

## 11. Machine certificate

The independent script
audits/GATE761A_TWO_EDGE_REAL_LIFT_ALGEBRA_CHECK.py returns PASS for all
eleven registered finite checks:

- Spin(5) Clifford and pseudoreal identities;
- charged/neutral Wilson-component equality;
- Wilson and projector Real covariance;
- spacetime Real seed;
- high and long total Real square \(+1\);
- exact partial particle--hole congruence;
- native massive Majorana anchor; and
- faithful quotient kernel phases.

Its scope explicitly excludes the non-liftable quotient eta invariant,
strong ellipticity, global Pfaffian holonomy and regulator construction.

## 12. Provenance

| input | SHA-256 |
|---|---|
| audits/GATE761A_TWO_EDGE_REAL_LIFT_ALGEBRA_CHECK.py | 8026FCCCE494A8EEDEF52C73581AEC9F7BBACCDD1FCBEDA0A035E2492B632076 |
| workplans/GATE761A_NEUTRAL_SPIN_REAL_PROTOCOL_v2_NONCANONICAL.md | 63DD391B5259225737723F2F9A692B74966E35575ADA9CCC27B8E6FBFE1C7D1A |
| audits/GATE761A_CL77_REAL_AND_PFAFFIAN_INHERITANCE_AUDIT.md | 62D68BE8895DE77C0501178E000F6361DE762874C92A93011BBF7C7B32F8BCD5 |
| audits/GATE761A_FULL_BFV_CANONICAL_SHEAR_LIFT_AUDIT.md | A6CC8858390A671B5499CFC83ED600128B426509855C5FFBE5ACDE12593D23AA |
| audits/GATE759_COMPENSATED_TRIALITY_ANOMALY_AUDIT.md | D1536DE981A66D3EAA558A7294E9FDEFC0BF25B0A2B9B17EBCE7503102B6007A |
| gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md | DD387713E3316BD37DAA8F2ADA9DA236CA6C5B04B1764F1F259906F15F8D2328 |
| audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json | B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65 |
| audits/GATE761A_NEUTRAL_NATIVE_SIGN_NOFIT_RERUN_REPORT.md | ADB8BEC2B75D21B5D09C55CB3DE1E00E742C8870A970AA6E9DD371271FE7CE2E |
