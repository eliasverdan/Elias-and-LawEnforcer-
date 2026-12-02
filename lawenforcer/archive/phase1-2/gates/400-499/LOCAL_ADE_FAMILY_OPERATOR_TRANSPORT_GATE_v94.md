# Local ADE family-operator transport gate (v94)

**Date:** 2026-08-04  
**Primary certificate:** `scripts/438_local_ade_family_operator_transport.py` — **30/30 PASS**  
**Purpose:** decide whether the three local ADE/APS family lines can become the
four-dimensional physical family operator without assuming the global product
cover

\[
\mathbb R\times(S^3/Q_8)\longrightarrow
\mathbb R\times(S^3/T^*).
\]

## 1. Executive verdict

The local route works as a mathematically clean product construction, but it is
not an unconditional derivation of physical matter multiplicity.

The first result is a load-bearing source correction.  If
\(P=P_{-E_6}\) denotes the negative ADE cap, then the committed localization
theorem gives

\[
\ker D^+_{P,a,\mathrm{APS}}
=
\operatorname{coker}D^+_{P,a,\mathrm{APS}}
=0,
\qquad a\in\mathbb Z_3.
\]

Therefore the literal source proposed in the preceding work,
\(\bigoplus_a\ker D^+_{P,a,\mathrm{APS}}\), is zero.  Its only transport map
is the zero map.

The three rank-one family spaces instead live on the **Wilson complement and
canonical completed-wall/transmission operator**:

\[
K_a=\ker A_a
=\operatorname{Ran}P_{0,a},
\qquad
K_{\mathrm{ADE}}=K_0\oplus K_1\oplus K_2\simeq\mathbb C^3.
\]

For this corrected source the verdict is:

| Question | Verdict | Reason |
|---|---|---|
| Literal negative-cap kernel map | **NO-GO** | Its source is zero. |
| Canonical wall/transmission family space | **DERIVED** at fixed wall | The later wall, rigidity and coercivity gates give three rank-one kernel projectors. |
| Nonzero canonical map from the three scalar lines into a pre-existing one-family \(V_{16}\) atom | **NO-GO** | Pati–Salam has no invariant vector in \(V_{16}\); after tensoring by \(V_{16}\), a map back to one copy cannot be injective. |
| Four-dimensional external product over arbitrary spacetime | **DERIVED as a mathematical construction** | A fixed finite Hilbert space can be tensored with the physical spinor/matter bundle; locality, reality and the product-operator identities follow. |
| Identification of the analytic index with physical family multiplicity | **CONDITIONAL** | It requires a physical analytic-index/product principle not forced by the local geometry. |
| Need for global \(S^3/T^*\) cosmic topology | **NO-GO as a necessity claim** | No global spacetime cover enters the local external-product construction. |

**Overall local-transport verdict: CONDITIONAL.**  The minimal viable route
has two structural clauses and, if the normalized Haar/isometric realization
is included, **zero new continuous kinematic inputs**.  It frees particle-family
kinematics from global cosmic topology, but it does not derive Yukawa
coefficients, Majorana activation or realistic mixing.

## 2. Precise source and status guard

Three operators must not be conflated:

1. the negative-cap APS operator, whose kernel and cokernel vanish;
2. the canonical completed-wall/transmission operator, whose three positive
   chiral kernel ranges are rank one;
3. the separately named outward-APS realization on the complement, for which
   the honest general formula is
   \((\dim\ker,\dim\operatorname{coker})=(1+r_a,r_a)\).

The result in this gate uses item 2.  Equality of item 3 with the canonical
transmission realization is not silently assumed and remains **OPEN** unless a
domain-equivalence theorem is supplied.

The corrected internal family object is

\[
K_{\mathrm{ADE}}
=\bigoplus_{a=0}^2K_a,
\qquad
R=\operatorname{diag}(1,\omega,\omega^2),
\qquad
J_K e_a=e_{-a},
\]

with its relative \(L^2\) metric.  This is an internal coefficient space.  It
is not a three-dimensional spatial submanifold and its auxiliary APS chirality
is not the physical four-dimensional Weyl chirality.

## 3. Dependency diagram

```mermaid
flowchart TD
    A["negative E6 cap"] --> A0["cap kernels vanish"]
    A0 --> N0["literal cap transport: zero map"]

    W["Wilson complement + canonical completed wall"] --> K["K_ADE = K0 + K1 + K2, rank 3"]
    C["boundary cover S3/Q8 -> S3/T*"] --> H["regular Z3 object + normalized Haar metric"]
    H --> K

    K --> Q["physical analytic-index/product postulate"]
    V["Cartan-spin V16 atom"] --> Q
    X["arbitrary globally hyperbolic spin spacetime X"] --> Q
    Q --> E["(V16 + V16bar) tensor K_ADE over X"]
    E --> D["D_X tensor 1 + gamma5 tensor P Phi P"]
    F["fixed-vacuum Feshbach theorem"] --> D

    K --> NG["no natural map into a pre-existing one-family atom"]
    D --> O["local three-family operator; no global cosmic cover"]
    D --> U["Yukawa scale/mixing and Majorana activation still open"]
```

## 4. No-go theorem for direct transport

### 4.1 Scalar kernel lines cannot become a matter atom directly

The local kernel lines are Pati–Salam scalars.  The committed matter carrier is

\[
V_{16}=(4,2,1)\oplus(\overline4,1,2),
\]

which contains no Pati–Salam singlet.  Hence

\[
\operatorname{Hom}_{\mathrm{PS}}
(K_{\mathrm{ADE}}\otimes\mathbf1,V_{16})
=K_{\mathrm{ADE}}^*\otimes V_{16}^{\mathrm{PS}}
=0.
\]

Thus geometry cannot turn a scalar wall zero mode into a spinorial matter atom
without supplying the \(V_{16}\) factor externally.

### 4.2 Three copies cannot be compressed into a pre-existing one-family copy

After \(V_{16}\) is supplied, Morita/Schur covariance gives maps of the form

\[
1_{V_{16}}\otimes A:
V_{16}\otimes K_{\mathrm{ADE}}
\longrightarrow
V_{16}\otimes F.
\]

If \(\dim F=1\), the rank is at most 16 and the kernel has dimension at least
32.  More generally, \(\dim F<3\) cannot carry all three copies.  If
\(\dim F=3\), an isomorphism can exist, but rank three has already been put
into the target.  This is not a derivation of rank three from a one-family
target.

### 4.3 Naturality forces a source-only map to vanish

The three unlabelled rank-one kernel lines admit independent phase
automorphisms.  If the target has no matching family action, naturality would
require

\[
T U=T
\]

for every such source automorphism \(U\).  Varying the three phases forces all
three columns of \(T\) to vanish.  A nonzero natural map appears only after the
target is itself equipped with, and identified as, the same family
coefficient.

### 4.4 Neither a bulk cover nor extension by zero repairs the problem

The boundary threefold cover does not extend as an untwisted cover over the
Wilson complement: its relative obstruction is nonzero.  Consequently a bulk
cover pushforward on \(W\) is unavailable.

Extension by zero from the three-dimensional link into four-dimensional
\(L^2\) matter is also zero: a nonzero field supported on a measure-zero
hypersurface is distributional, not an ordinary bulk \(L^2\) fermion.  A
defect Feshbach coupling can create defect-localized modes or a nonlocal Schur
complement, but it cannot create three ordinary bulk families without a
rank-three bulk coefficient or profile already being supplied.

## 5. Minimal viable topology-independent construction

Let \(X\) be any globally hyperbolic spin spacetime.  Keep the selected
internal wall vacuum fixed and form the constant internal family over \(X\):

\[
\pi:X\times X_0\longrightarrow X,
\qquad
\mathscr B_{\mathrm{ADE}}=\bigoplus_{a=0}^2\mathscr B_{0,a}.
\]

Because the canonical complementary cokernels vanish, its analytic index is
represented by an actual Hermitian rank-three bundle rather than only a
virtual class:

\[
K_X=X\times K_{\mathrm{ADE}}.
\]

Define

\[
E_{\mathrm{mat}}^{\mathrm{loc}}
=(V_{16}\oplus\overline V_{16})\otimes K_X,
\qquad
\dim_{\mathbb C}E_{\mathrm{mat}}^{\mathrm{loc}}=96,
\]

and the microscopic fixed-vacuum operator

\[
D_{\mathrm{micro},\varepsilon}
=D_X\otimes1
+\gamma_5\otimes
\left(\varepsilon^{-1}\mathscr B_{\mathrm{ADE}}+\Phi\right).
\]

For the kernel projector \(P\), fixed-vacuum constancy gives
\([P,D_X]=0\).  The already-proved Feshbach estimate then yields

\[
D_{\mathrm{low}}
=D_X^{E_F}+\gamma_5\otimes D_F,
\qquad
D_F=P\Phi P,
\]

with the established \(O(\varepsilon)\) norm-resolvent and Riesz-projector
control.

This construction is local and covariant relative to the fixed internal
background: a spacetime embedding acts on the spinor factor and as
\(1_{K_{\mathrm{ADE}}}\) on the coefficient.  For a spacetime scalar \(f\),

\[
[D_{\mathrm{low}},f]
=[D_X,f]\otimes1_{K_{\mathrm{ADE}}},
\]

so the commutative fluctuation calculus creates no family gauge component.
Reality pairs \(a\leftrightarrow-a\), and kernel-frame changes act by unitary
conjugation and preserve the spectrum.

No assumption \(X\simeq\mathbb R\times S^3/T^*\) occurs here.

## 6. The exact new physical input

The minimal postulate can be stated as follows.

> **Local ADE physical-index principle \(P_{\mathrm{ADE}}^{\mathrm{mat}}\).**
> The physical fermion functor is the real graded analytic index of the
> canonical \(E_6\) completed-wall family, evaluated on the full normalized
> regular object and externally tensored with the Cartan–spin \(V_{16}\) atom.

This compact statement contains two irreducible field-content decisions:

1. **regular-object selection:** retain all three character sectors, rather
   than evaluating in one sector;
2. **physical-index identification:** interpret their analytic index as the
   physical multiplicity of the \(V_{16}\) matter atom.

They may be packaged as one postulate, but the input ledger should count two
structural clauses.  Neither is a tunable real number.

The previous nondegeneracy declarations \(\operatorname{rank}M_R=3\) and
\(\kappa Y_\nu\ne0\) are not needed to obtain the kinematic rank three on this
local route.  They remain separate neutrino/activation assumptions.

## 7. Normalization and automorphisms

The boundary finite cover has the unique normalized positive deck-invariant
conditional expectation

\[
E_p(f)=\frac13\sum_{p(y)=x}f(y).
\]

Under the physical pushforward principle this fixes the sheet metric and
normalized trace, and the Fourier transform gives equal norms on
\(K_0,K_1,K_2\).  It therefore adds no continuous kinematic input.

Symmetry alone is weaker.  Deck covariance and reality permit

\[
G=g_0P_0+g_1(P_1+P_2),
\qquad g_0,g_1>0.
\]

After overall field normalization, one ratio \(g_0/g_1\) remains.  Thus the
input count is:

| Construction | Structural inputs | New continuous kinematic inputs |
|---|---:|---:|
| Geometry alone, no physical-index rule | 0 | no physical transport exists |
| Local product with regular selection and physical identification, but no Haar matching | 2 | 1 ratio \(g_0/g_1\) |
| \(P_{\mathrm{ADE}}^{\mathrm{mat}}\) including normalized Haar/isometric matching | 2 | **0** |

The Haar metric fixes a carrier normalization, not the coefficient of
\(\Phi\).  Rescaling \(\Phi\mapsto c\Phi\) preserves locality, reality, grading
and deck covariance while changing the Yukawa/mass spectrum.  The absolute
finite-operator scale is therefore not derived by transport.

## 8. Predictive content and robustness

The local route makes several clean statements.

- Three-family **kinematics** can be independent of global cosmic topology.
- The balanced carrier has exactly 96 complex states at the stated finite
  level.
- Family-universal free kinetic and gauge couplings follow because the
  observable algebra acts as \(1_K\).
- Exact deck-equivariant family operators lie in a commuting
  diagonal/circulant algebra.  This does **not** generate realistic CKM or PMNS
  mixing by itself.  Mixing requires a species-sensitive microscopic
  \(\Phi\), a mediator carrying both physical and ALE labels, or controlled
  deck breaking.
- A varying internal vacuum would generate the projected
  Berry/Bismut–Freed connection \(P\nabla P\), but that extension retains the
  declared varying-vacuum hypotheses and may introduce an unwanted family
  connection.

Radiatively, equality of the neutral and primitive kinetic normalizations is
stable only if the full microscopic symmetry implementing Haar/isometric
matching is preserved.  Once family-breaking interactions are admitted, the
local EFT allows independent counterterms
\(Z_0P_0+Z_c(P_1+P_2)\); absent a Ward identity, the ratio returns as a matching
coefficient.

For a general connected closed oriented spatial three-manifold \(\Sigma\),
\(H^3(\Sigma;\mathbb Z)=\mathbb Z\) is torsion-free, so the Brauer obstruction
does not force \(\Sigma=S^3/T^*\).  Possible module splittings nevertheless
form a \(\operatorname{Pic}(X)=H^2(\Sigma;\mathbb Z)\) torsor.  Outside the
binary-tetrahedral branch an independently unfixed line-bundle class may
remain if the physical spin/Y14 construction has not already selected it.

## 9. What has and has not been derived

**Derived:**

- the correction from cap kernels to canonical wall/transmission kernels;
- the local regular rank-three Hilbert carrier at fixed selected wall;
- the normalized Haar metric once finite-cover physical pushforward is
  adopted;
- the topology-independent external product construction;
- locality, Pati–Salam covariance, reality pairing, carrier dimension and
  fixed-vacuum product/Feshbach form;
- the no-go for direct scalar-to-matter transport, compression into a
  pre-existing one-family atom, bulk-cover transport over \(W\), and ordinary
  extension by zero.

**Not derived:**

- why nature must use the full regular analytic index as physical matter;
- a canonical outward-APS/transmission domain equality;
- nonzero Majorana activation;
- the absolute normalization or species-dependent profile of \(\Phi\);
- realistic CKM/PMNS mixing;
- a varying-vacuum Berry connection;
- any global cosmic topology.

## 10. Verification scope

`scripts/438_local_ade_family_operator_transport.py` is a deterministic
finite-algebra proof/consistency certificate.  It verifies the regular
\(\mathbb Z_3\) projectors, Haar weights, reality pairing, commutant and phase
ambiguity, the one-ratio metric freedom without Haar matching, the
Pati–Salam/Morita rank obstruction, the 96-state count, product-operator
identities, locality, unitary frame covariance and the unfixed \(\Phi\) scale.

The analytic cap/wall kernel ranks and the infinite-dimensional Feshbach gap
are consumed from their existing authoritative gates; script 438 does not
pretend to re-prove those PDE statements by finite matrices.

## 11. Next highest-leverage calculation

The next decisive local calculation is not another transport isomorphism.  It
is to compute a microscopic boundary-to-matter two-point function or relative
determinant Hessian whose residue simultaneously:

1. has rank three on the canonical wall index;
2. selects the full regular object rather than one character evaluation;
3. fixes the Haar/isometric normalization; and
4. produces a species-sensitive noncommuting \(P\Phi P\) without inserting a
   family spurion by hand.

A full-rank normalized residue would derive
\(P_{\mathrm{ADE}}^{\mathrm{mat}}\).  A rank-one or commuting residue would
certify that the postulate is irreducible and redirect work to controlled
deck-breaking or mediator sectors.

## 12. Proposed propagation list — not executed

After author approval, propagate the certified result to:

1. `LARGE_SCALE_TOPOLOGY_TRANSPORT_GATE_v94.md`, replacing the open local-map
   question by this conditional theorem;
2. `COVER_PUSHFORWARD_IDENTIFICATION_GATE_v94.md`, restricting its global
   product-cover theorem to the global branch and cross-referencing the local
   alternative;
3. `BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md`, correcting every literal
   cap-kernel source and separating transmission from outward APS;
4. `PHYSICAL_HAAR_PUSHFORWARD_CORRESPONDENCE_GATE_v94.md`, recording the local
   physical-index principle and the metric-ratio alternative;
5. the monolith, stocktake, prediction ledger and current-state ledger only in
   a separately authorized propagation pass.


---

## Postscript (2026-08-04, gate 441: the SS11 fork is RESOLVED to branch 2)

`BOUNDARY_MATTER_RESIDUE_GATE_v94.md` (script 441, 27/27) executed the SS11 calculation.  COVARIANCE-DIAGONALITY THEOREM: every deck-covariant Hermitian J-real residue on K_ADE lies in the abelian two-parameter family h0 P0 + h1 (P1+P2); criterion (4) (species-sensitive noncommuting P Phi P) is IMPOSSIBLE for the entire committed class, and species sensitivity is constructively equivalent to deck breaking.  Criteria (1)-(2) pass at the committed-data level (eta ledger nonzero in every sector); criterion (3) is a two-branch zero-continuous-input fork (Haar ratio 1 vs eta-weighted 167/25).  P_ADE^mat is therefore certified IRREDUCIBLE; work on family structure redirects to the declared deck-breaking/mediator sector, where the committed flavour chain already operates.

## Postscript 2 (2026-08-04, gate 442: the SS2 domain caveat is DISCHARGED)

`APS_TRANSMISSION_DOMAIN_EQUIVALENCE_GATE_v94.md` (script 442, 20/20): in the product-collar reduction the outward-APS/transmission discrepancy space has dimension dim ker A_a exactly, and the committed record forces ker A_a = 0 in every character sector (zero-free round Dirac spectrum +-(3/2+k), Friedrich 9/4, quotient sub-multiset; Lichnerowicz and the wall coercivity gap as independent routes).  Hence r_a = 0, both realizations give (1, 0) per sector, and the actual-bundle representation of the analytic index used in SS5 is realization-independent.  The "honest general formula (1+r_a, r_a)" of SS2 remains correct as bookkeeping; its committed evaluation is (1, 0).
