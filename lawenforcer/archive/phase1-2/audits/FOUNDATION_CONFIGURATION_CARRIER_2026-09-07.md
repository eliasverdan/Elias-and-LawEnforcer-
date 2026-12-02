# Configuration groupoid and the metric-carrier compatibility theorem

7 September 2026. Bounded foundational derivation. No canonical document,
monolith, Card or earlier audit is changed. This note specifies a configuration
category and proves a topological restriction; it selects no action, measure or
quantum dynamics.

**Result.** Let X be an oriented spin four-manifold homotopy equivalent to an
oriented three-manifold, in particular a globally hyperbolic spacetime
X diffeomorphic to R x Sigma. For the faithful Standard Model group G and the
short-edge Pati--Salam group G_s used in UNIFIED_GRAPH_HIGGS, the induced bundle
P x_G G_s can be identified with the metric-induced compact spin-frame carrier
P_Delta(g,R) if and only if

\[
 \rho_2 c_1(\det F)=0\quad\hbox{in }H^2(X;\mathbb Z_2).
 \tag{1}
\]

Equivalently c_1(det F) belongs to 2H^2(X;Z), including torsion. Thus the
all-faithful-SM-bundle category of the previous graph construction is strictly
larger than its metric-carrier-compatible subcategory. Existence of an
identification is not a preferred identification, and does not turn an arbitrary
Pati--Salam connection into a connection induced from an SM connection.

## 1. Assumptions and the geometric carrier

Fix an oriented smooth X, a spin structure s_X on its oriented tangent frame
bundle, and a time-orientation convention. A geometric object consists of a
smooth time-oriented Lorentz metric g and a compact reduction R of the
orthogonal frame bundle of

\[
 V_g=\operatorname{Sym}^2T^*X,\qquad
 G_g(h,k)=\operatorname{tr}(g^{-1}hg^{-1}k)
       -\tfrac12\operatorname{tr}(g^{-1}h)\operatorname{tr}(g^{-1}k).
 \tag{2}
\]

This metric has signature (6,4). The spin structure induced on V_g, together
with R, gives the compact spin-frame bundle

\[
 P_\Delta(g,R),\qquad
 G_s=K_\Delta=
 \frac{\operatorname{Spin}(6)\times\operatorname{Spin}(4)}
 {\langle(-1,-1)\rangle}
 =\frac{SU(4)\times SU(2)_L\times SU(2)_R}
 {\langle(-I_4,-I_2,-I_2)\rangle}.
 \tag{3}
\]

The chosen lift and its map to the frame bundle should be retained in the
geometric data. Merely writing an abstract principal bundle forgets that map.
The fixed spin structure is transported by spin diffeomorphisms when g varies;
it is not independently reselected for each metric.

Here is a direct explanation of the product-cover lift recorded in the
corrected Gate 596. A time-oriented metric admits a unit timelike field n by
partition of unity inside its future timelike cone, followed by normalization.
This is an existence argument, not a natural observer selector. Write
TX=1 direct_sum H, with H oriented rank three. For the splitting induced by n,

\[
 V_-\simeq\mathbf1\oplus H,\qquad
 V_+\simeq\mathbf1\oplus\operatorname{Sym}^2_0H.
 \tag{4}
\]

Indeed the mixed time/space components give the negative H, the spatial
trace-free components give the positive five-dimensional representation, and
the two scalar trace components have one positive and one negative eigenvalue.
Since H is spin, its lifted Spin(3) frame bundle induces spin structures on
both bundles in (4): the corresponding homomorphisms into SO(4) and SO(6)
lift through their spin covers because Spin(3) is simply connected. The
maximal-definite-splitting space SO_0(6,4)/(SO(6)xSO(4)) is contractible, so a
general compact reduction R has the same lifting obstruction, namely zero.
The inherited lift may be transported to R; no new arbitrary H^1 spin choice
is required to prove existence. In particular

\[
 o_s(P_\Delta)=0\in H^2(X;\mathbb Z_2),
 \tag{5}
\]

where o_s is the obstruction to lifting a G_s bundle to its simply connected
product cover. This proof of (5) does not require a three-dimensional homotopy
type. The latter is used below to make (5) a complete bundle-classification
criterion. The fixed spin structure still matters for its lift/projection and
fermionic data, even when an underlying principal bundle is trivial.

The existence of a smooth Cauchy splitting for a globally hyperbolic spacetime
is established by [Bernal and Sanchez](https://arxiv.org/abs/gr-qc/0306108).
We use only its homotopy consequence X homotopy equivalent to Sigma; the proof
does not select a preferred foliation. See also the local contract rows
K4-VFTOPO, E4-VFHOME and S0-KREIN in
[FOUNDATION_CONTRACT](../canon/FOUNDATION_CONTRACT_v94.md), and the post-run
correction at the start of
[Gate 596](../gates/500-599/MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md).

## 2. The exact group embedding and its fundamental-group map

Use precisely the global groups and embedding in
[UNIFIED_GRAPH_HIGGS, equations (1)--(2)](UNIFIED_GRAPH_HIGGS_2026-09-07.md):

\[
 G=\frac{SU(3)\times SU(2)\times U(1)}
 {\langle(\omega_3,-I_2,e^{i\pi/3})\rangle}
 \simeq S(U(3)\times U(2)),
\]

\[
 \iota[g_3,g_2,z]
 =\left[\operatorname{diag}(zg_3,z^{-3}),\ g_2,
                  \operatorname{diag}(z^3,z^{-3})\right].
 \tag{6}
\]

The associated rank-three and rank-two unitary bundles are given by
E=z^{-2}g_3 and F=z^3g_2, with a specified trivialization of det E tensor det F.
Thus d=det F is a genuine line bundle; no sixth root of d is assumed.

The universal cover of G is SU(3)xSU(2)xR, using z=e^{it}. Its deck group is
generated by

\[
 k=(\omega_3,-I_2,\pi/3),\qquad \pi_1(G)=\mathbb Z.
\]

The map (6) lifts to the homomorphism into the product cover of G_s given by

\[
 \widetilde\iota(g_3,g_2,t)=
 \left(\operatorname{diag}(e^{it}g_3,e^{-3it}),\ g_2,
                 \operatorname{diag}(e^{3it},e^{-3it})\right).
 \tag{7}
\]

At the deck generator it has the exact value

\[
 \widetilde\iota(k)=(-I_4,-I_2,-I_2).
 \tag{8}
\]

The first equality uses e^{i pi/3} omega_3=-1; the final two phases are
e^{+i pi}=e^{-i pi}=-1. The product cover is simply connected, so its kernel
over G_s is exactly Z2. Equations (7)--(8) prove

\[
 \iota_*:\pi_1(G)=\mathbb Z\longrightarrow\pi_1(G_s)=\mathbb Z_2,
 \qquad m\longmapsto m\pmod2.
 \tag{9}
\]

Along a loop representing k, det F=e^{6it} winds once. Consequently c_1(d)
is the integral degree-two generator for BG, with this orientation convention.
Since BG is simply connected and pi_2(BG)=Z, its H^2 with Z2 coefficients is
Z2; the universal obstruction class of the product cover pulls back by B iota
to rho_2 c_1(d). Naturality now gives, on every paracompact base,

\[
 o_s(P\times_GG_s)=\rho_2c_1(d).
 \tag{10}
\]

An equivalent Cech proof lifts the G transition functions to its universal
cover. Their triple products are k^{n_abc}; the integer cocycle represents
c_1(d). Applying (7) gives the product-cover discrepancy
(-I_4,-I_2,-I_2)^{n_abc}, hence exactly the reduction of that cocycle modulo two.
This also proves (10) for torsion classes, without replacing cohomology by
integrals over two-cycles.

## 3. Complete classification on the globally hyperbolic topology

For a connected Lie group H, pi_1(BH)=0, pi_2(BH)=pi_1(H), and
pi_3(BH)=pi_2(H). For the groups here, pi_2(H)=0 directly: finite coverings do
not change pi_2, and SU(n) has pi_2=0 by the fibrations
SU(n-1)->SU(n)->S^{2n-1}, starting with SU(2)=S3. Therefore on a CW complex of
dimension at most three, obstruction theory gives

\[
 \operatorname{Bun}_G(X)/\cong\ \simeq H^2(X;\mathbb Z),\qquad
 \operatorname{Bun}_{G_s}(X)/\cong\ \simeq H^2(X;\mathbb Z_2).
 \tag{11}
\]

These invariants are respectively c_1(d) and o_s. To see completeness rather
than only necessity, the three-stage Postnikov truncation of BH is
K(pi_1(H),2): it has the same homotopy groups through degree three. Cellular
obstruction theory consequently classifies maps from a three-complex by that
degree-two class; there is no degree-three choice or obstruction. Smooth
principal bundles over X have the same classification as their classifying
maps, and X homotopy equivalent to Sigma permits applying this argument even
though X itself is four-dimensional. The underlying classifying-space and
obstruction machinery is described in
[Hatcher, Vector Bundles and K-Theory, sections 1.2 and 3.3](https://pi.math.cornell.edu/~hatcher/VBKT/VB.pdf)
and [Algebraic Topology, chapter 4](https://pi.math.cornell.edu/~hatcher/AT/ATpage.html).
The group-specific computations and criterion (10) are derived above.

Together (5), (10) and (11) prove (1). In fact P_Delta is a trivial principal
G_s bundle on this topology, although no framing or trivialization has been
selected. Its product-cover bundle is also trivial as an abstract principal
bundle, since the classifying space of that simply connected product has zero
homotopy groups through degree three. This does not trivialize a connection,
its holonomy, a specified reduction, or the spin-frame projection.

The coefficient exact sequence Z --2--> Z -> Z2 shows
ker rho_2=2H^2(X;Z); hence (1) is precisely divisibility by two. A selected
isomorphism Phi:P x_G G_s -> P_Delta pulls the inherited product-cover lift
back to the induced short bundle. Equivalently it selects a lift of P through
the pullback double cover

\[
 \widehat G=\{(g,u)\in G\times U(1):u^2=\det F(g)\}\longrightarrow G.
 \tag{12}
\]

Such lifts correspond to square-root data (ell, ell^2 isomorphic to d), and
form an H^1(X;Z2) torsor when they exist. This is the torsor of lifts with their
projection maps, not a statement that the underlying simply connected
principal bundles are nontrivial. If the SM construction has already fixed
such a lift, bare existence of Phi does not say an arbitrary Phi respects it:
one must impose equality of the pulled-back lift or explicitly choose a
lift-preserving identification. No new lift is needed when it is defined by
pullback through Phi in the first place.

### A concrete counterexample to unrestricted identification

Let X=R x (S2 x S1) with the product globally hyperbolic metric and a fixed
spin structure. Let L be the pullback of a line bundle of degree one on S2.
Set

\[
 F=L\oplus\mathbf1,\qquad
 E=L^{-1}\oplus\mathbf1\oplus\mathbf1.
 \tag{13}
\]

Their determinant product has its evident trivialization, so they define an
allowed faithful SM principal bundle. But c_1(det F) reduces to the nonzero
class on S2. Its short G_s extension has o_s nonzero and cannot be isomorphic
to P_Delta for any g,R in this spin category. The counterexample uses a valid
faithful bundle; it does not rely on a hypercharge-cover lift or on a singular
field. Replacing L by L^2 gives a nontrivial SM bundle with an isomorphic,
trivial short carrier, showing that compatibility does not force the entire
SM bundle to be trivial. If H^2(X;Z)=0, all SM bundles pass this particular
topological test. On spaces with torsion, equation (1), rather than a magnetic
flux integral alone, is the criterion.

## 4. The carrier-only configuration groupoid

The minimal candidate selected here uses the **isomorphism class of the
carrier**, not its pointwise soldering. A faithful SM bundle P is a reference
bundle for inducing the common graph. The condition is the existence predicate

\[
 [P\times_GG_s]=[P_\Delta(g,R)].
 \tag{14}
\]

An isomorphism Phi witnessing (14) is available by the theorem. It is not an
additional dynamical Higgs field, a preferred framing, or a literal map that
every gauge transformation must fix. One may work on the induced graph bundles
without choosing Phi at all. If a presentation on the metric carrier is useful,
transport every internal field and connection through the same Phi. Replacing
Phi by beta Phi transports every such datum by the same carrier automorphism
beta. This presentation equivalence is valid precisely because the candidate
does not use the intrinsic frame/soldering map in internal couplings.

Here is a direct groupoid definition that avoids restricting the gauge group
to automorphisms of P. For each admissible isomorphism class of reference P,
induce the short and long edge bundles Q_s,Q_l with their specified K endpoint
reductions as in UNIFIED_GRAPH_HIGGS. Objects are

\[
 (g,R;Q_s,Q_l,\mathcal A_s,\mathcal A_l,\Sigma_b,\text{matter and
 coefficient sections}),
 \quad [Q_s|_X]=[P_\Delta(g,R)],
 \tag{15}
\]

where Sigma_b is a section of the existing associated boundary coset bundle
(K_s x K_l)/G_diag. It is this sigma field, already present in the graph,
which transforms under the independent endpoint gauge groups. The reference
SM reduction specifies a construction of the bundle and its reference section;
it is not a requirement that gauge arrows fix that section.

An arrow between two such objects consists of a spin diffeomorphism
(f,tilde f) of X and general smooth edge-bundle isomorphisms beta_s,beta_l over
f x id on the intervals. Require f^*g'=g, f^*R'=R, the isomorphisms to carry the
named K endpoint reductions to the target reductions, and

\[
 \beta_e^*\mathcal A'_e=\mathcal A_e,
 \qquad \beta_b\cdot\Sigma_b=\Sigma'_b,
 \tag{16}
\]

with the corresponding transport of all matter and coefficient sections.
The coset action includes the quotient by its right G redundancy; it does
not require a global representative U. Composition is composition of these
maps. At f=id the gauge group is the full group of edge-bundle automorphisms
preserving the named K endpoint conditions, acting on Sigma_b. It is not
restricted to beta_e induced from an automorphism of P throughout the edge.
Isomorphisms and spin diffeomorphisms relate reference representatives in the
usual way; one need not choose a universal trivialization across components.
The objects also retain any explicitly chosen lift compatibility from section
3 if an application uses that stronger structure.

At the base-carrier level, an independent A is an arbitrary connection on
P_Delta, with affine tangent space Omega^1(ad P_Delta). In the graph version it
is the transported short-edge connection, or a specified restriction thereof,
and is counted once. Topological reduction to G does not require that A
preserve that reduction. In particular A=iota_*a for a single SM connection a
is not imposed. That extra equation would discard generic Pati--Salam
connections and is not the meaning of (14).

The carrier-only arrow convention is a physical selection, not a consequence
of the induced bundle. If an action instead retains an intrinsic geometric
Clifford/soldering map, its transformation under beta must be specified and
its invariance proved. An abstract carrier automorphism need not preserve that
map. Conversely, imposing the strict diagram
beta Phi=Phi'(alpha x_G G_s) with alpha only an SM-reference automorphism
would describe a smaller category. At fixed Phi it retains only automorphisms
preserving that G reduction; using only the Df-induced beta makes the
fixed-geometric-object isotropy smaller still. Neither restriction implements
the intended full graph gauge group. Different g,R objects are not declared
gauge equivalent merely because their abstract compact bundles are isomorphic.

## 5. Refinement to the common graph and exact scope

The groupoid (15)--(16) uses the same edge groups, endpoint reductions and
sigma target as the earlier common graph. The new restriction is solely (14).
Thus it is a restriction of the graph's allowed bundle category, not a
retraction of the earlier all-faithful-bundle classical construction or its
anomaly calculation. The original all-bundle category remains available if
an independent short carrier is permitted instead of demanding metric reuse.

When the full short graph connection is included, do not count the base A
as a second physical gauge field. Replace A by that graph connection, or use a
base reference A in an explicit decomposition of the graph connection with a
redundancy that leaves the total connection fixed. Choosing an interior-slice
restriction as A is another possible named convention; choosing the junction
restriction instead must respect its smaller endpoint gauge algebra.

Equation (1) is necessary and sufficient only for the ordinary bundle
isomorphism on the three-dimensional homotopy type. It does not classify
relative/framed bundles when temporal or spatial boundary trivializations are
held fixed, or erase instanton transitions between asymptotic vacua. It also
does not assert that a family of individually admissible objects has a
preferred globally continuous identification over its parameter space:
families and their automorphisms belong to the groupoid rather than only its
set of isomorphism classes. On a general closed four-manifold, (10) remains
necessary but is not sufficient to identify the short bundle with P_Delta;
degree-four characteristic data must also match. Thus the earlier all-bundle
anomaly results remain valid in their own category, while carrier reuse
restricts the physical background category and must be checked on any closed
Euclidean continuation separately.

For example, on the parallelizable spin four-torus with a constant Lorentz
metric and constant R, P_Delta is trivial. Take E trivial and an SU(2) bundle
F with c_2(F)=1 and det F trivial; such bundles exist because the four-stage
classifying space of SU(2) is K(Z,4). Then rho_2 c_1(det F)=0, but the genuine
SU(2)_L adjoint bundle of the short extension has p_1=-4c_2(F) nonzero, so it
cannot be the trivial short bundle. The four-torus example is deliberately
outside the globally hyperbolic category. It proves concretely why the
three-dimensional homotopy assumption cannot simply be removed.

**Foundational consequence.** There is now a precise nonempty configuration
category using the metric carrier and one common graph, but its objects are
(15), not merely Gamma(Y). It necessarily discards
the odd determinant-class sectors in the globally hyperbolic spin setting
unless an independent short carrier is allowed. Carrier-only matching is an
explicit existence condition; an isomorphism is a transport witness rather
than a new dynamical field. The independent connection, internal gauge-arrow
convention and graph fields are explicit configuration data. Neither this
topology theorem nor the groupoid chooses
their action, operator domain, quantum measure or observed vacuum.
