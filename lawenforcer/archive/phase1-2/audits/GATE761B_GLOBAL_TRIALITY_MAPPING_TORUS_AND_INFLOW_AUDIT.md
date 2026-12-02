# Gate 761B global triality mapping-torus and inflow audit

**Date:** 2026-09-01  
**Status:** noncanonical successor audit; no canonical or frozen file changed  
**Rule:** inherited two-edge spectrum and registered quotient embeddings only;
no spectator, bundle, Chern--Simons level or eta counterterm has been added  
**Companion certificate:**
`audits/GATE761B_GLOBAL_TRIALITY_MAPPING_TORUS_CERTIFICATE.py`

> **Later topology-general addendum.**  The subsequent
> `GATE761B_FAITHFUL_JOINT_QUOTIENT_SPLITTING_AND_ETA_REDUCTION_AUDIT.md`
> proves that the junction action group splits as `H x Z3`, admits arbitrary
> non-liftable `H` bundles independently of the finite bundle, and has zero
> four-dimensional joint gauge--triality Dai--Freed character on every such
> bundle.  It supersedes this audit's statement that the non-liftable joint
> endpoint character is not evaluable.  It does **not** supersede the open
> five-dimensional graph parity/eta representative or six-dimensional
> relative/cornered Pfaffian-holonomy problem.

## 1. Hard verdict

The inherited spectrum has no local anomaly obstruction and no anomaly on any
finite or gauge mapping-torus sector that can presently be constructed without
new UV geometry.  In particular:

- all continuous fixed-point anomaly polynomials vanish separately;
- the pure `Spin x Z3` and ninth-root `Spin x Z9` bordism characters vanish;
- the mixed weak-instanton/triality phase is nontrivial for one family and is
  exactly trivial for three families;
- every available Witten/USp mod-two index is even;
- every covering-group parity-anomaly half-level is integral; and
- the gauge-only eta character of every four-dimensional endpoint quotient
  bundle factors through the anomaly-free `Spin(10)` spinor.

There is nevertheless no full two-edge Pfaffian theorem.  The missing object
is not another charge sum.  It is the six-dimensional mapping torus of the
**five-dimensional graph operator**, including the doubled Green domain,
corner/junction conditions, faithful quotient bundle, Wilson-loop gluing and
regulator.  The joint non-liftable gauge/triality sectors also depend on a
global-form and line-operator choice which Card A does not contain.

The exact disposition is therefore

\[
 \boxed{\text{LOCAL + LIFTABLE + PURE-DISCRETE PASS;
 FULL QUOTIENT-GRAPH ETA NOT EVALUABLE}.}
\]

| target | result |
|---|---|
| continuous endpoint anomalies | **PASS**, zero separately |
| faithful gauge-only endpoint eta, including non-liftable endpoint quotient bundles | **PASS** by `Spin(10)` extension |
| pure `Omega_5^Spin(BZ3)` and `Omega_5^Spin(BZ9)` characters | **PASS**, zero per family |
| mixed triality mapping tori on liftable gauge bundles | **PASS for three families**; one family is anomalous |
| available weak and `Spin(5)=USp(4)` mod-two indices | **PASS**, even |
| covering-group parity-anomaly obstruction | **PASS**, all half-level sums are integral |
| required local Chern--Simons inflow | **ZERO** |
| nonzero quotient/discrete counterterm selected by inherited data | **NO** |
| effective parity/eta representative on faithful quotient bundles | **NOT EVALUABLE** without the regulator representation and quotient quantization law |
| non-liftable joint gauge/triality bordism character | **NOT EVALUABLE** |
| full Wilson-loop Pfaffian orientation of the five-dimensional graph operator | **NOT EVALUABLE** |
| unconditional all-order particle triality | **NOT YET PROVED** |

This is progress rather than a relabelling of Gate 759: it constructs the
mapping-torus problem, closes the pure finite bordism class, gives an explicit
anomaly-free continuous witness for every liftable mixed sector, and identifies
the three-family obstruction as a mixed weak-instanton phase.  It does not
pretend that these results orient an operator which has not yet been defined.

## 2. Two distinct anomaly problems

The previous audits mixed two dimensions which must be kept separate.

### 2.1 Four-dimensional endpoint or KK-reduced determinant

Let `X` be a closed spin four-manifold.  For a loop `gamma` of endpoint gauge
backgrounds, or for a finite transformation closing the endpoints of a path,
the mapping torus is

\[
 Y_\gamma={X\times[0,1]\over
 (x,1,P_1,\psi_1)\sim(x,0,\Phi_\gamma P_0,
 \rho(g_\gamma)\psi_0)} .                                      \tag{1}
\]

For a chiral complex character `R`, its anomaly is

\[
 \alpha_R[Y_\gamma,P]
 =\exp\!\left(2\pi i\,\bar\eta(D_{Y_\gamma,R})\right).        \tag{2}
\]

For a real Pfaffian family the sign obstruction is the corresponding mod-two
index/spectral flow.  Equations (1)--(2) are the correct setting for endpoint
localized anomalies, ordinary Witten anomalies and finite triality twists.
The Dai--Freed determinant-line construction and the mapping-torus gluing rule
are described in
[Dai--Freed](https://arxiv.org/abs/hep-th/9405012) and in the modern anomaly
formulation of
[Witten--Yonekura](https://arxiv.org/abs/1909.08775).

### 2.2 Full five-dimensional two-edge graph operator

The physical candidate is instead based on

\[
 M_X=(X\times I_w)\mathop{\cup}_{X\times J}(X\times I_H).       \tag{3}
\]

A loop of Wilson angles, graph domains and gauge backgrounds would require the
six-dimensional object

\[
 Z_\gamma={M_X\times[0,1]\over(1)\sim(0)\ \text{by the complete graph
 gluing map}} .                                                  \tag{4}
\]

Unlike (1), (4) has the interval boundaries, the shared junction and corners.
Its Dirac operator must include the Route-H/Wentzell gauge connection, the
actual doubled fermion trace/jump map, the cap, the Majorana contact and one
regulator.  Card strings such as `synthetic-local-jump-v1` are not this
operator.  Thus a five-dimensional Pfaffian line cannot be oriented by an
`Omega_5` endpoint calculation alone.

The results below close (1) wherever its bundle is defined.  They provide
necessary topological data for (4), but do not replace it.

## 3. Registered global groups and gauge-only quotient sectors

Retain the groups and junction maps of the two-edge Real audit:

\[
 H={SU(3)_c\times SU(2)_L\times U(1)_y\over\mathbb Z_6},
\]

\[
 G_w={SU(4)\times SU(2)_L\times SU(2)_R\over\mathbb Z_2},
 \qquad
 G_H={SU(3)_c\times Spin(5)\times U(1)_x\over\mathbb Z_6}.     \tag{5}
\]

The kernel generators are

\[
 z_w=(-I_4,-I_2,-I_2),\qquad
 z_6=(\omega_3,-1,e^{i\pi/3}).                                 \tag{6}
\]

At the far long endpoint the inherited subgroup is

\[
 K={SU(3)\times SU(2)_L\times SU(2)_R\times U(1)_x
 \over\langle(\omega_3,-1,-1,e^{i\pi/3})\rangle}.             \tag{7}
\]

The map

\[
 (g_3,g_L,g_R,e^{i\alpha})\longmapsto
 [\operatorname{diag}(e^{i\alpha}g_3,e^{-3i\alpha}),g_L,g_R]
 \in G_w                                                        \tag{8}
\]

sends the generator in (7) to `z_w`, so it descends.  The junction map already
registered in the Real audit also sends the junction `Z6` generator to
`z_w`.  Consequently

\[
 H\hookrightarrow G_w\hookrightarrow Spin(10),\qquad
 K\hookrightarrow G_w\hookrightarrow Spin(10).                 \tag{9}
\]

Every principal `H`, `K` or `G_w` bundle, including a bundle which does not
lift to the displayed product cover, therefore induces a `Spin(10)` bundle.
The endpoint characters are a `16` or its conjugate:

\[
 16\downarrow G_w=(4,2,1)+(\bar4,1,2).                          \tag{10}
\]

Since `Omega_5^Spin(BSpin(10))=0`, naturality makes the gauge-only endpoint
eta character trivial on **all** such quotient bundles.  This is the same
quotient-safe argument proved in
`gates/500-599/GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md`; it is stronger than
checking only the product cover.  The general bordism calculation and its
application to `Spin(10)`, Pati--Salam and the Standard Model are also given in
[Garcia-Etxebarria--Montero](https://arxiv.org/abs/1808.00009) and
[Davighi--Gripaios--Lohitsiri](https://arxiv.org/abs/1910.11277).

There is also an algebraic long-edge extension

\[
 G_H\hookrightarrow{Spin(6)\times Spin(5)\over\mathbb Z_2},
 \qquad
 (4,4)\oplus(\bar4,4)\subset 32_{Spin(11)},                    \tag{11}
\]

which explains why the Nambu-doubled representation admits a Real lift.
Equation (11) is only a representation extension.  No physical `Spin(11)`
bundle is inherited, and it does not compute the six-dimensional eta invariant
of (4).

## 4. Complete continuous fixed-point ledger

Use `y=6Y`, `x=6X` and `2T(fund)=1`.

### 4.1 Short Pati--Salam endpoint

Per family the all-left character is

\[
 (4,2,1)+(\bar4,1,2).
\]

Thus

\[
 A_{SU(4)^3}=2-2=0.                                             \tag{12}
\]

There is no perturbative cubic `SU(2)` anomaly.  Each weak factor has four
doublets per family and twelve for three families, so both Witten indices are
zero.

### 4.2 Junction

For

\[
 Q:(3,2)_1,\quad u^c:(\bar3,1)_{-4},\quad d^c:(\bar3,1)_2,
\quad L:(1,2)_{-3},\quad e^c:(1,1)_6,\quad N^c:(1,1)_0,
\]

the one-family coefficient vector is

\[
 (A_{SU(3)^3},A_{SU(3)^2y},A_{SU(2)^2y},A_{y^3},
 A_{\mathrm{grav}^2y})=(0,0,0,0,0).                            \tag{13}
\]

The high-edge character and the conjugate long-edge character therefore
vanish separately; cancellation between incident edges is not being used.

### 4.3 Far long endpoint

The one-family character is

\[
 (3,2,1)_1+(1,2,1)_{-3}
 +(\bar3,1,2)_{-1}+(1,1,2)_3.
\]

It gives

\[
 (A_{SU(3)^3},A_{SU(3)^2x},A_{SU(2)_L^2x},A_{SU(2)_R^2x},
 A_{x^3},A_{\mathrm{grav}^2x})=(0,0,0,0,0,0).                 \tag{14}
\]

Again both weak factors have twelve doublets for the frozen three families.

The orbifold literature warns that integrated cancellation is insufficient:
anomalies can remain at fixed points even when no chiral zero mode remains.
Equations (12)--(14) are stronger because the character at each side of each
fixed point is already zero before its conventional one-half localization
weight.  See
[Scrucca--Serone--Silvestrini--Zwirner](https://arxiv.org/abs/hep-th/0110073)
and
[von Gersdorff--Quiros](https://arxiv.org/abs/hep-th/0305024).

## 5. The compensated symmetry and its actual mapping torus

Let `b` denote the registered compensated operation.  On junction all-left
fermions it has the ninth-root charges

\[
 r_B(Q)=4,\qquad r_B(u^c)=r_B(d^c)=-4,\qquad
 r_B(L)=r_B(e^c)=r_B(N^c)=0.                                  \tag{15}
\]

Its cube is the colour-centre transformation on every admitted field:

\[
 b^3=c_3.                                                       \tag{16}
\]

Thus `b` is not an independent ordinary `Z9` global symmetry.  It is a
ninth-root lift of a physical order-three operation after quotienting by gauge
transformations.  The minimal action group presented by the registered
representation would be

\[
 \widehat{\mathcal G}_J=
 {H\times\langle b\rangle_{\mathbb Z_9}\over
  \langle(c_3^{-1},b^3)\rangle}.                               \tag{17}
\]

Equation (17) states the relation already obeyed by the fields; it does not
declare that every principal bundle for this group belongs to the physical
path integral.  That further choice depends on the genuine-line lattice and
UV global form.

On a liftable gauge bundle, the triality mapping-torus phase is

\[
 {\cal A}_b(X,P)=
 \exp\!\left[{2\pi i\over9}
 \sum_s r_s\,\operatorname{Ind}D_{X,R_s}(P)\right].             \tag{18}
\]

At the Pati--Salam endpoint `b` differs from the ordinary particle phase by a
gauge transformation, so the corresponding expression uses the signed
`Z3` charges `(+1,-1)` on the two Pati--Salam chiral summands.

For any gauge-invariant local operator, (15)--(16) imply

\[
 {\cal O}_{\Delta B}\longmapsto\omega_3^{\Delta B}{\cal O}_{\Delta B}.
                                                                    \tag{19}
\]

Hence `Delta B=1,2` operators are forbidden and `Delta B=3` is allowed if the
quantum symmetry defined by (17) exists.  The neutral Majorana slots have
`r_B=0`, so their contact matrix is invariant.

## 6. Pure finite bordism and the three-family mixed phase

For odd `n`, the `Spin x Z_n` anomaly of four-dimensional Weyl fermions is
determined by

\[
 \alpha_n=
 \left({n^2+3n+2\over6n}\Delta s_3,
       {2\over n}\Delta s_1\right)\pmod1.                      \tag{20}
\]

For `n=3`, `Omega_5^Spin(BZ3)=Z9`.  For `n=9`,

\[
 \Omega_5^{Spin}(B\mathbb Z_9)=\mathbb Z_{27}\oplus\mathbb Z_3. \tag{21}
\]

These formulae and groups are derived by
[Hsieh](https://arxiv.org/abs/1808.02881).

For the ordinary particle charges there are eight `+1` and eight `-1` Weyl
components per family.  For (15) there are six charge-`4`, six charge-`-4`
and four neutral components.  Therefore

\[
 \Delta s_1=\Delta s_3=0                                      \tag{22}
\]

in the signed convention, and (20) is `(0,0)` for both `n=3` and `n=9`.
Using canonical residues gives the same answer:

\[
 (\Delta s_1,\Delta s_3)_{Z3}=(24,72),\qquad
 (\Delta s_1,\Delta s_3)_{Z9}=(54,1134),                      \tag{23}
\]

whose two eta characters are integers.  Thus the **pure** finite bordism
class is already zero per family.

The genuine three-family condition is mixed.  A unit `SU(2)_L` instanton
gives

\[
 A_{SU(2)_L^2-r_B}=3\times4=12                                \tag{24}
\]

per family.  Hence

\[
 {\cal A}_{b}^{N_f=1}=e^{2\pi i12/9}=\omega_3,
 \qquad
 {\cal A}_{b}^{N_f=3}=e^{2\pi i36/9}=1.                       \tag{25}
\]

At a Pati--Salam endpoint the ordinary particle-phase coefficients are
`(+4,-4)` for `SU(2)_L` and `SU(2)_R`; their one-family phases are inverse and
each becomes one for three families.  At the far endpoint the compensated
coefficients are `(+12,-12)` per family.  The localized half-coefficients are
`+18` and `-18` for three families and remain zero modulo nine.

This sharpens the earlier Gate-759 wording.  The known modulo-nine baryon-
triality phenomenon is real, and three families are essential here, but for
the **actual charges (15)** the pure `BZ9` class vanishes.  The nontrivial
one-family phase in this card is the mixed weak-instanton mapping torus, not a
pure lens-space generator.  The general Dai--Freed baryon-triality context is
discussed by
[Garcia-Etxebarria--Montero](https://arxiv.org/abs/1808.00009), but the charge
table has been recomputed here rather than copied from their MSSM example.

## 7. Exact continuous witnesses for every liftable mixed sector

There is a useful no-new-matter existence proof.  Assign an auxiliary integer
charge `t` to the three SM+`N^c` families as follows:

| family | `Q` | `u^c` | `d^c` | `L` | `e^c` | `N^c` |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4 | -4 | -4 | -18 | 18 | 18 |
| 2 | 4 | -4 | -4 | -9 | 9 | 9 |
| 3 | 4 | -4 | -4 | -9 | 9 | 9 |

Every entry reduces modulo nine to (15).  Direct calculation gives

\[
 (A_{SU(3)^2t},A_{SU(2)^2t},A_{y^2t},A_{yt^2},
 A_{\mathrm{grav}^2t},A_{t^3})=(0,0,0,0,0,0).                \tag{26}
\]

At the Pati--Salam endpoint, charges

\[
 a=(1,1,-2),\qquad b=(-1,-1,2)                                \tag{27}
\]

on the three copies of `(4,2,1)` and `(bar4,1,2)` reduce to the ordinary
particle `Z3` charges and likewise cancel every continuous anomaly exactly.

Equations (26)--(27) are **mathematical extension witnesses**, not new gauge
symmetries, flavour fits or Card coefficients.  They prove that the finite
character is the restriction of an anomaly-free continuous character on every
bundle which lifts to the displayed product covers.  In index language, the
weighted sum in (18) is exactly zero on those backgrounds.  They do not decide
which non-liftable bundles of (17) the UV theory sums over.

## 8. Available mod-two indices

The mod-two ledger is now complete at the representation level:

| loop or group | inherited multiplicity | index mod two |
|---|---:|---:|
| `SU(2)_L` at a complete-family endpoint | `3 x 4=12` doublets | 0 |
| `SU(2)_R` where present | `3 x 4=12` doublets | 0 |
| `Spin(5)=USp(4)` fundamental character on the long edge | `3 x (3+1)=12` fundamentals | 0 |
| pure `Z3` or `Z9` sector | bordism is entirely 3-primary | no nonzero homomorphism to `Z2` |

The `USp(4)` entry tests the only available cover-level Witten generator for
the Wilson carrier: `Omega_5^Spin(BUSp(4))=Z2`, but twelve fundamentals give
the trivial character.  The group and mod-two interpretation are reviewed in
section 3.2 of
[Garcia-Etxebarria--Montero](https://arxiv.org/abs/1808.00009).

This removes an algebraic mod-two obstruction.  It is not the mod-two index of
the full cornered operator (4), because that operator and its closing gauge
map do not yet exist.

## 9. Chern--Simons and inflow decision

The covering-group five-dimensional parity half-levels of the frozen bulk
Dirac fields are

\[
\begin{array}{c|rrrrrr}
&SU(4)^3&SU(3)^3&x^3&xSU(3)^2&xSpin(5)^2&x\,\mathrm{grav}^2\\ \hline
\tfrac12\sum_{\rm bulk}&6&6&-144&6&0&0.
\end{array}                                                     \tag{28}
\]

Every entry is integral.  This proves that the covering representation has no
fractional parity-anomaly obstruction.  It does **not** select the effective
integer representative on the faithful quotient.  More precisely:

1. no fractional covering-group Chern--Simons level or spectator is forced;
2. because the localized continuous anomaly vector is zero at each end, no
   ordinary gauge Chern--Simons inflow is required; and
3. adding a nonzero triality-dependent invertible phase would stack a new
   topological theory and is not licensed by the no-fit rule.

The zero Chern--Simons polynomial belongs to every quantization lattice, but
that tautology is not yet a zero-effective-level theorem for the regulated
fermion determinant.  Reaching zero from the induced integral cover levels
can require integer counterterms, and the correlated faithful-quotient
quantization law has not been computed.  Gate 761A proposed using the Card
mass-sign convention and the zero representative as a candidate prescription;
Card A does not supply the actual regulator representation, eta branch or
allowed quotient counterterm which would prove that prescription exists on
all non-liftable bundles.  The effective quotient parity/eta representative is
therefore **not selected and not evaluable**.  A nonzero term whose boundary
variation is nontrivial would create a Ward defect unless new boundary data
were supplied.

In five-dimensional orbifold theories, Chern--Simons/Green--Schwarz inflow can
cancel globally vanishing localized anomalies, not an arbitrary surviving
four-dimensional anomaly; see
[von Gersdorff--Quiros](https://arxiv.org/abs/hep-th/0305024).  The present
localized vector is `(0,0)`, so there is nothing for such an inflow to cancel.

## 10. The exact non-liftable and Wilson-loop remainder

### 10.1 Joint quotient/triality bundles

A non-liftable bundle for (17) is not just an `H` bundle plus an independent
flat `Z3` line.  Its transition functions share the central relation (16).
Equivalently, the obstruction to lifting the combined bundle to
`H x Z9` correlates the colour-centre flux with the finite twist.  The local
field kernel does not decide:

- the genuine Wilson/'t Hooft line lattice;
- the discrete theta sector;
- which combined obstruction classes are summed over; or
- the induced gluing of those classes through both edges.

The inherited files contain no principal bundle realizing this data.  Hence
the character on the genuinely non-liftable part of
`Omega_5^Spin(B widehat{G}_J)` is **not evaluable**.  The gauge-only projection
is already closed by (9); only the correlated finite/gauge sector remains.

### 10.2 Wilson loop

The fixed Spin(5) action obeys

\[
 U_\theta=\exp[-\theta\Gamma_4\Gamma_5/2],\qquad
 U_{2\pi}=-I_4.                                                  \tag{29}
\]

Thus the assumed `2 pi` loop closes fermions only after a central Spin(5)
gauge transformation.  In the faithful long group that centre is tied by
`z_6` to colour and `U(1)_x`.  On the trivial/liftable cover, the available
`USp(4)` mod-two test is zero by the twelve-fundamental count.  What is still
missing is:

1. an actual allowed gauge map along the interval which implements (29) at
   both projectors and at the junction;
2. its lift to every admitted non-liftable `G_H` bundle;
3. the doubled fermion Green/jump domain transported by that map;
4. a uniform gap, so spectral transport never meets a zero; and
5. the eta/mod-two index of the resulting six-dimensional object (4).

Magnitude periodicity under `theta -> theta+2 pi` and the finite `4225`-point
gap scan do not supply these data.  Therefore the full Wilson-loop Pfaffian
orientation remains **NOT EVALUABLE**, even though no cover-level anomaly has
been found.

## 11. Consequence for particle triality and the baryon zero ideal

The strongest justified statement is now:

\[
 \boxed{\text{compensated particle triality is globally non-anomalous on
 every constructed endpoint, pure-discrete and liftable mapping-torus
 sector}.}                                                       \tag{30}
\]

It is not yet justified to replace “every constructed sector” by “the full
two-edge quantum theory.”  Consequently the `Delta B=1,2` coefficient ideal
remains an exact zero **conditional on** the missing joint-quotient and graph
eta completion.  No anomaly calculation currently generates a baryon
operator or forces a cross-edge spectator.

The Majorana conclusion is independent: `N^c` is neutral and triality permits
the Card matrix, but neither anomaly cancellation nor (30) derives a nonzero
matrix, its scale or its texture.

## 12. Next decisive construction

No further charge-table calculation is needed.  The next target is a single
geometric/operator certificate:

1. declare the physical global form of (17), its genuine lines and allowed
   obstruction classes, without adding a fitted topological term;
2. construct principal bundles on (3)--(4) compatible with both junction
   embeddings and the `2 pi` Wilson gluing;
3. replace the synthetic jump identifiers by the actual doubled
   Route-H/Wentzell Dirac domain and prove maximal isotropy/strong ellipticity;
4. compute the eta or mod-two character on generators of the resulting
   quotient graph bordism group; and
5. test whether the zero-effective-level candidate is admitted by the same
   quotient regulator; do not introduce a quantized alternative unless that
   computation forces it.

If this character is one, the Pfaffian line can be oriented from the free
massive reference and particle triality becomes an unconditional Ward
identity.  If it is nontrivial, the current no-new-sector theory fails; an
invertible inflow phase would be a new UV datum, not a free repair.

## 13. Machine certificate and provenance

The companion pure-Python certificate returns `29/29 PASS`.  It checks:

- all three continuous endpoint vectors;
- ordinary and compensated discrete coefficients;
- both Hsieh finite bordism characters, in signed and canonical residues;
- the one-family failure and three-family cancellation of the weak mapping
  torus;
- the two continuous charge-lift witnesses;
- faithful-kernel phases;
- weak and `Spin(5)` mod-two parities; and
- every covering-group parity half-level in (28).

| input | SHA-256 |
|---|---|
| `audits/GATE759_COMPENSATED_TRIALITY_ANOMALY_AUDIT.md` | `D1536DE981A66D3EAA558A7294E9FDEFC0BF25B0A2B9B17EBCE7503102B6007A` |
| `audits/GATE761A_TWO_EDGE_REAL_MAJORANA_AND_PFAFFIAN_LINE_AUDIT.md` | `7E75EA3D6D8E62C5BF15F2DC0062E612BBABAA04CCF03EF8145BA6E1A7B62FF8` |
| `audits/GATE761A_TWO_EDGE_REAL_LIFT_ALGEBRA_CHECK.py` | `8026FCCCE494A8EEDEF52C73581AEC9F7BBACCDD1FCBEDA0A035E2492B632076` |
| `gates/500-599/GLOBAL_QUANTUM_ANOMALY_COMPLETION_v94.md` | `A34EF2620AD8BD0C9A9189ED3D8C310CA3053C87770A4FFBE91704C2EBBC47D8` |
| `audits/GATE761B_GLOBAL_TRIALITY_MAPPING_TORUS_CERTIFICATE.py` | `39D6DD372B41DAD53C5127BEFE8D6EF53AD2F161674B63883F3E5A3FA1E077A4` |

The final audit file hashes itself only after completion and is intentionally
not used as an input to its own reasoning.
