# Gate 761A inheritance audit: can the old Clifford Real structure fix the neutral domain?

**Date:** 2026-09-01  
**Scope:** scripts 209, 223, 321, 348--349; the current foundation and
two-domain ledgers; the provisional Gate-761A `Q=0` Nambu construction  
**Canonical effect:** none; no canonical, frozen Card-A, protocol or gate file
is changed  
**Decision:** **NO canonical full induction; YES to a conditional spinor-level
seed**

## 1. Decisive answer

The old metric-bundle Real structures do **not** canonically determine the
complete five-dimensional two-domain neutral Real map or its Pfaffian
orientation.

They do determine more than the current `N0-REAL` wording recognized.  In the
explicit tensor representation of script 223, the post-GHP antiunitary
factorizes into

\[
 J_+=J_5\widehat\otimes J_F,
 \qquad J_5^2=-1,\qquad J_F^2=+1.
\]

The four-component factor is a valid Euclidean five-dimensional spin Real
structure and fixes the two-component antisymmetric tensor used in a Weyl
particle--hole map, up to the interval-normal orientation and one harmless
overall antiunitary phase, provided every coefficient is transformed with the
same convention.

What is absent is the morphism that places this algebraic factor on the **new
physical edge bundles** of Gate 758.  In particular, nothing inherited from
scripts 209 or 223 supplies the long-edge custodial `Spin(5)` representation,
the short-edge charge-conjugating Pati--Salam automorphism, the two edge
supports and trace maps, the relative component phases that turn
`lambda_ell` into its all-left symmetric block, or a trivialization of the
five-dimensional Pfaffian line.  Those are precisely the load-bearing data.

Thus the full answer is

\[
 \boxed{\text{old Clifford data }\Longrightarrow\text{ a canonical Real
 class on the spin factor, not a canonical Gate-761A Real domain}},
\]

and

\[
 \boxed{\text{the Pfaffian magnitude can be defined after a declared port;
 its physical phase/orientation is still underived}.}
\]

## 2. The positive inheritance that is actually available

Script 223 uses

\[
 \Gamma_\mu=g_\mu\otimes1_{32},\qquad
 \Gamma_{a+4}=g_5\otimes g^F_a
\]

on the Euclidean `Cl(14)` module.  Its seven real generators are the two real
base generators and the five even-indexed real fibre generators.  Therefore
the displayed matrix part of `J_+=U_+K` factorizes exactly as

\[
 U_+=(g_0g_2g_5)\otimes
      (g^F_0g^F_2g^F_4g^F_6g^F_8)
     =U_5\otimes U_F .
\]

Direct multiplication gives

\[
 U_5U_5^*=-1_4,
 \qquad U_FU_F^*=+1_{32},
 \qquad U_+U_+^*=-1_{128}.
\]

On the matrices currently stored in script 223, the factorization residual
and both square residuals are exactly zero in double precision.

Let `epsilon=i sigma_2`, and use the charged-domain source convention
`Psi=(psi_L,psi_R)`.  The unique intertwiner between the ordered base gamma
matrices of script 223 and the ordered gamma matrices of the charged-domain
audit sends

\[
 g_5\longmapsto-\gamma_\chi,
 \qquad
 U_5\longmapsto
 U_{5,\mathrm{Card}}=
 \begin{pmatrix}-\epsilon&0\\0&\epsilon\end{pmatrix}.
\]

It obeys, exactly,

\[
 U_{5,\mathrm{Card}}\gamma_A^*
 U_{5,\mathrm{Card}}^{-1}=\gamma_A,
 \qquad
 U_{5,\mathrm{Card}}U_{5,\mathrm{Card}}^*=-1
\]

for the four Euclidean base gammas and `gamma_chi`.  The sign in
`g_5 -> -gamma_chi` can be absorbed by choosing the physical interval-normal
orientation; the old geometry does not choose that orientation for the new
edge.

This result repairs only the **spin-matrix subpart** of `N0-REAL`.  It also
explains why the provisional right-Weyl conversion uses `epsilon^2=-1`.
It does not justify identifying the provisional Nambu coordinate involution
`mathscr S^2=1` with the physical antiunitary itself.

The fibre factor is in the `J_F^2=+1`, KO-six class.  Script 349 constructs an
explicit unitary from the pre-GHP vertical Real pair to the one-family finite
particle/CPT pair, but only up to the finite kinematic gauge group.  This is a
strong candidate for a **high-edge** internal port.  It is not yet a port to
both Gate-758 edges.

## 3. Why the full induction fails

| mismatch | old result | datum needed by Gate 761A | decision |
|---|---|---|---|
| geometry | `Cl(7,7)` and post-GHP `Cl(14)` live on the metric-bundle total module | a physical `X^4 x I_w` and `X^4 x I_H`, with two outward normals and one junction | absent; Gate 752 proves the trace coordinate is not a physical fifth coordinate |
| collar | script 223 studies one formal fourteen-dimensional collar, choosing one of the old base gammas as normal | two graph-edge Dirac Green forms and their common four-dimensional trace space | formal collar naturality does not manufacture the graph domain |
| signature/bilinear | script 209 has `J^2=+1` on `Cl(7,7)` and, under a Majorana-bilinear reading, requires a symplectic flavour pairing | the Euclidean five-dimensional bulk uses sesquilinear Dirac fields and a boundary Nambu Pfaffian with symmetric family mass | the script-209 flavour `Omega` must not be imported; for three families it is not even a nondegenerate antisymmetric form |
| Euclidean Real class | script 223 gives `J_+^2=-1` and exchanges the two old fourteen-dimensional chiralities | a Real action on each new bulk representation and on its boundary source/complement polarization | the spin class ports, but the edge-bundle action does not |
| high gauge bundle | the finite KO-six module carries the derived particle/CPT and Pati--Salam kinematics | a Real lift of the complex `(4,2,1)+(4,1,2)` five-dimensional bundle and its boundary projectors | requires the missing outer gauge automorphism or an explicit doubled Real bundle, exactly as Gate 759 records |
| long gauge bundle | the current vertical algebra has only the old `Spin(6) x Spin(4)` carrier | `(3,4)_(1/6)+(1,4)_(-1/2)` under the separately declared `SU(3) x Spin(5) x U(1)_X` | no port exists: the old algebra has zero colourless `(1,4)` multiplicity and does not derive the custodial `Spin(5)` enlargement |
| support | the old Real operator acts on one total spinor module | separate high physical-family and long mediator copies, glued only through SM junction maps | no canonical copy/support functor or junction intertwiner is supplied |
| family | the old finite port is one-family and remains unique only up to its commuting kinematic gauge group | four independent family frames and general noncommuting bridge/kinetic matrices | no chosen real form on the family copies fixes their relative phases |
| neutral source map | old charge conjugation exchanges complete particle/CPT sectors | partial conversion of only `N_hR` and `L_lR^0`, with fixed `(x,y)` signs | no induced trace map fixes the partial particle--hole matrix |
| Pfaffian | the Real class makes an antisymmetric Gaussian possible | a number, continuously and gauge-invariantly oriented over Wilson/gauge configuration space | a Real structure gives a Pfaffian **line**, not its global trivialization |

The most important formulation guard is the third row.  Script 209 explicitly
distinguishes the manuscript's committed sesquilinear fermion functional from
an optional fourteen-dimensional Majorana-bilinear reading.  Its symplectic
flavour `Omega` belongs only to the latter.  The Gate-761A boundary Majorana
term is instead the standard two-component construction

\[
 \epsilon\otimes\widehat M,
 \qquad \epsilon^T=-\epsilon,
 \qquad \widehat M^T=\widehat M.
\]

The symmetry of `M` is compatible with the old reality classification, but
its entries, support and nonzero activation are not consequences of it.

## 4. The exact missing morphism

Let `F_w^dbl` and `F_H^dbl` be the particle/CPT-doubled one-family internal
carriers of the short and long edge.  A genuine inheritance theorem must
construct, rather than choose, unitary equivariant ports

\[
 I_w:S_{14}\longrightarrow S_5\otimes F_w^{\rm dbl},
 \qquad
 I_H:S_{14}\longrightarrow S_5\otimes F_H^{\rm dbl},
\tag{1}
\]

together with gauge automorphisms `alpha_w,alpha_H`, such that

\[
 I_eJ_+I_e^{-1}=J_5\otimes j_e,
 \qquad
 j_e\rho_e(g)j_e^{-1}=\rho_e(\alpha_e(g)),
\tag{2}
\]

and such that (2) preserves the endpoint projectors, Wilson action and the
outward-oriented Green form.  The junction restrictions must agree through
an SM-equivariant map `T_J`,

\[
 T_Jj_w=j_HT_J,
 \qquad
 j_eP_{e,f}j_e^{-1}=P_{e,f}^{c}.
\tag{3}
\]

For three families, (1)--(3) must also specify the Real form on the family
factor and commute with any exact deck action.  Merely copying `J_F` three
times leaves a `U(3)` frame freedom; the general Card-A matrices do not remove
it without using the matched coefficients themselves as selectors.

Restricting (3) to the neutral source traces must then derive all three items

\[
 E_R,\qquad
 C_\ell=s_\ell V_\nu^T\lambda_\ell^*V_L,
 \qquad
 U_\theta^{(0)},
\tag{4}
\]

where `E_R` is the partial particle--hole component map, `s_ell` is the fixed
Grassmann/orientation sign and `V_nu,V_L` are the component phase
intertwiners.  The provisional construction takes these matrices to their
simplest convention.  No old gate proves that convention, and changing the
relative phases in (4) changes interference with `M_hh,M_hl,M_ll`.

Equations (1)--(4), not another Clifford-table calculation, are the missing
Real-domain theorem.

## 5. Why no Pfaffian orientation follows

Script 223 proves local/formal collar intertwining and explicitly leaves the
global domain and low-energy packet open.  Script 321 likewise identifies a
KO-two Pfaffian orientation line and says its invariants live on mapping tori;
it does not provide a trivialization for the new two-domain family.

For Gate 761A one must still supply the Gate-755 operator tuple

\[
 (M_5,\mathrm{Spin},P_K,\tau,
   P_0,P_L,\operatorname{Dom}D,\mathcal R_{\rm reg}),
\]

plus

1. an oriented reference element in `Pf(D_theta=0)`;
2. a spectral cut and continuous spectral-flow rule;
3. regulator mass signs and one compatible Chern--Simons representative; and
4. a proof that the Pfaffian-line holonomy is trivial on every allowed
   faithful-quotient mapping-torus loop, or the explicit compensating
   invertible phase when it is not.

The previously computed endpoint anomaly polynomials and triality congruences
are necessary checks, but they do not determine this tuple.  Nor can the
orientation used in the older compact wall/vacuum problem be transplanted:
the manifold, bundle, field support, projector family and regulator are all
different.

The fixed matrix ordering in the provisional `48 x 48` boundary Pfaffian can
define a **local algebraic sign convention** after (1)--(4) are frozen.  It
does not settle the global eta phase.

## 6. Programme consequence and next target

The immediate neutral work can legitimately adopt the inherited matrix

\[
 U_{5,\mathrm{Card}}=\operatorname{diag}(-i\sigma_2,i\sigma_2)
\]

as a **declared port of the old Real class** and then test the positive
Pfaffian magnitude.  Such a computation would be a conditional Card-A slice,
not a no-fit derivation and not test `T8` completion.

The next derivational target is narrower and decisive:

> Construct an actual physical `Spin(6) x Spin(5)` two-edge/quotient bundle
> and prove an equivariant port (1)--(4), including its faithful mapping-torus
> eta class.

If that port exists, the neutral engine's local Real map and Pfaffian phase
can be inherited rather than chosen.  If no such port exists, the
two-domain theory remains a coherent matched EFT but its Majorana Real domain
is irreducible successor-theory data.

Nothing here selects a nonzero Majorana matrix, its scale or texture, changes
Gate 761, or licenses Gate 762.

## 7. Internal evidence

- `scripts/209_majorana_c_pairing_reality.py:18-34,160-208,318-377`
- `scripts/223_post_ghp_collar_charge_conjugation.py:9-12,108-120,189-192,324-348`
- `gates/200-299/SEVEN_SEVEN_POST_GHP_COLLAR_CONJUGATION_v94.md:1-16,20-40,116-137`
- `scripts/321_ko_anomaly.py:1-12,104-109`
- `scripts/348_order_zero_cartan_split_gate.py:1-43,383-393`
- `scripts/349_kinematic_intertwiner_gate.py:1-40,89-173`
- `gates/700-799/PHYSICAL_SELF_ADJOINT_DOMAIN_GATE_v94.md:1-40,150-187`
- `gates/700-799/FERMION_DOMAIN_AND_COMPENSATED_TRIALITY_GATE_v94.md:1-75,270-307`
- `gates/700-799/BOUNDARY_RG_AND_EQUIVARIANT_ETA_GATE_v94.md:169-216,228-259`
- `canon/FOUNDATION_CONTRACT_v94.md:209-219`
- `audits/GATE761A_QZERO_NEUTRAL_NAMBU_RESPONSE_DERIVATION.md:1-83,373-484,737-839`
