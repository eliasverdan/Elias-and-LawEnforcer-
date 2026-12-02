# Gate 753B geometric activation / no-fit audit (noncanonical draft)

**Status:** audit working paper only.  This file does not alter the canonical
ledger or Gate 753.

**Question.**  Can a physical quotient, defect, or compact-cycle geometry make
the renormalized radial coefficient of

\[
 r=\Delta^\dagger\Delta
\]

strictly negative at an intrinsic scale of order `w`, without choosing a finite
counterterm or matching datum to obtain that answer?

## 1. Decisive local-counterterm theorem

Let `Delta` be an ordinary local defect scalar and suppose `r` is invariant
under every exact Ward symmetry.  Then any renormalized effective action
`Gamma_ren` can be replaced by

\[
 \Gamma'_{\rm ren}=\Gamma_{\rm ren}
       +c\,M^2\int_{D}r
\]

for arbitrary finite real `c`, with `M` any licensed physical matching scale.
The replacement preserves locality, the frozen gauge group, deck triality,
the rank ideal, and every topological sector.  It shifts the Hessian at the
origin by `c M^2` and can reverse its sign.

> **LOCAL-SCALAR AMBIGUITY THEOREM.**  Geometry, an index, a heat coefficient,
> a loop determinant, or an anomaly can determine the sign of the
> **renormalized** `Delta` mass only if an exact identity either (i) forbids
> `r`, (ii) makes `r` redundant, or (iii) ties it to a coefficient fixed by
> independently derived data.  A declared subtraction prescription is not
> such an identity.

Equivalently, a relative determinant can remove the ambiguity only if every
local heat coefficient has zero `Delta^2` variation.  An ordinary local
amplitude fails this test because `r` itself is a licensed local invariant.

There are two clean escape classes:

1. an exact symmetry makes `r` non-invariant (shift, higher-dimensional gauge,
   or exact Weyl symmetry without a compensator); or
2. `Delta` is not an ordinary scalar but a connection/holonomy coordinate, so
   its local mass is forbidden and its potential is either nonlocal or tied to
   gauge curvature.

Everything below is tested against this theorem, not merely for a suggestive
negative bare contribution.

## 2. Candidate audit

### 2.1 Domain wall, index and topological zero mode

A Jackiw--Rebbi/Callias/domain-wall index guarantees a fermion zero mode after
one supplies a scalar mass profile with opposite nonzero asymptotic signs.  It
does not generate that profile.  The sign-changing scalar vacuum and its scale
are hypotheses of the index problem.  The zero section remains in the local
configuration space, and selecting a nonzero winding sector is a
superselection input.

The same circularity applies to a normalized map into a vacuum sphere.  Its
degree is defined only after the radial field has been constrained away from
zero.  If the field is allowed to range in the ambient linear representation,
the map can pass through zero and the degree does not furnish a radial mass.

The committed ALE branch is even less favourable: its scalar curvature is
zero, and the audited Weitzenboeck argument gives no forced localized spinor
kernel in the relevant sector.  A Seiberg--Witten monopole sector could be a
different architecture, but it would require a derived Spin-c structure,
nonzero basic class, supersymmetric/topological action and chamber.  None is
current.  The monopole equations would also not remove an independently
licensed non-supersymmetric `r` counterterm after those hypotheses are relaxed.

**Verdict:** topology can protect a mode after activation; it does not activate
the ordinary scalar.

### 2.2 Eta invariant, spectral flow and anomaly inflow

APS eta and spectral flow control a determinant phase, index, or parity-odd
Chern--Simons/Wess--Zumino term.  The radial mass is the parity-even real
second variation.  The present tangential family is gapped at `Delta=0`, and
charge-conjugate crossings cancel.  Gate 301's zero endpoint is admissible.

Even if a fixed-pole anomaly quantizes a chiral multiplicity, integrating out
the required modes fixes only the anomalous variation.  The invariant
parity-even functional may still be shifted by `c M^2 r`.  This is the standard
homogeneous-solution freedom of the anomaly equation.

For every deck charge `q_Delta`,

\[
 q(r)=q(\Delta^\dagger)+q(\Delta)=-q_\Delta+q_\Delta=0\pmod 3.
\]

Thus particle triality itself explicitly permits the neutral radial
counterterm.

**Verdict:** anomaly data can constrain phases and localized matter, not the
finite invariant radial coefficient.

### 2.3 Curvature, extrinsic curvature and boundary spectral action

Terms such as `R r`, `K^2 r`, `K_ab K^ab r`, `n.grad(K) r`, or `Lambda K r`
are local invariants.  Unless an exact conformal Ward identity fixes the
complete conformal Laplacian/Robin pair, their finite coefficients are
matching data.  The current flat product has `R=K=0`; the ALE metric is
scalar-flat; the fibre value `R_F=-36` has no licensed pullback to the defect
radial operator.

The exact conformal/Yamabe mechanism is a legitimate conditional escape.  If
`Delta` were an exact conformal scalar, a plain `m^2 r` term were forbidden,
and a derived defect had negative first conformal-Laplacian eigenvalue, then
geometry would supply a negative quadratic mode.  The v94 action is not an
exact Weyl theory: it contains Einstein--Hilbert and cutoff scales, while a
compensator would permit `chi^2 r` and reopen the coefficient.  No current
defect of negative Yamabe type is derived.

For a boundary spectral triple, a negative cutoff-moment contribution is a
bare coefficient unless the triple and renormalization principle remove the
finite `r` freedom.  The standard self-adjoint local boundary calculation
already gives zero `Tr(chi E_r)` and a nonnegative minimal Robin square.

**Verdict:** no current curvature or boundary-triple sign theorem.

### 2.4 Threshold supertrace, supersymmetry and dimensional transmutation

A threshold expression such as

\[
 \delta m_\Delta^2\sim {1\over16\pi^2}
       \operatorname{Str}\bigl(c_iM_i^2\log(M_i^2/\mu^2)\bigr)
\]

has a sign only after the complete spectrum, domains and couplings are fixed.
Cancellation of a divergence does not by itself forbid a finite `r`
counterterm.  The committed `90=90` counting is not a supercharge and does not
give `Str M^2=0` with the required spin couplings.

Exact supersymmetry could relate the radial coefficient to a derived F- or
D-term.  An FI potential would give `m^2=-g^2 xi`, but `xi` is itself an
allowed coefficient until quantized flux plus the full supersymmetric action
derive it.  Those structures are absent.

Coleman--Weinberg dimensional transmutation removes an input mass only if an
exact symmetry forbids it.  Classical scale invariance in a hard-cutoff
Wilsonian theory is merely the condition `m^2=0`; the generated scale depends
on a boundary coupling and renormalization scale.  A genuinely composite
order parameter in an asymptotically free sector would evade the elementary
counterterm, but it introduces a new strong gauge sector.  The current NJL
route has zero bare four-fermion source and needs the separately chosen
supercritical condition `G4 Lambda^2 > 169.0486`.

**Verdict:** every current version relocates the fit.

## 3. The MM `S4/T*` and fixed-pole anomaly cascade

### 3.1 What the MM degree actually fixes

The paper's MM candidate uses a gravitational Higgs

\[
 \Phi:S^4\longrightarrow SO(5)/SO(4)\simeq S^4,
 \qquad \deg\Phi=k,
\]

and selects the `k=1` BPST/MM instanton.  This integer fixes a topological
sector and a normalizable profile.  It does not fix the radial potential of
the Pati--Salam scalar `Delta`:

- the MM field is a five-component gravitational coset/metric section, while
  `Delta` is in `(bar 4,1,2_R)`; Gate 301 finds no intertwiner between the
  relevant Majorana representations;
- the MM norm is constrained, `|Phi|=ell`, so its nonzero radius is imposed in
  the first-order variable rather than generated by a tachyon;
- `ell` is an undetermined de Sitter integration constant in the canonical
  discussion;
- degree `k` is defined after the target vacuum sphere and its nonzero norm
  have been selected.  It cannot be used to prove the radial activation that
  makes that target meaningful.

### 3.2 Exact MM sign

Gate 301 gives the Pauli block

\[
 M=n_a\sigma_a,
 \qquad
 (D+\Gamma M)^\dagger(D+\Gamma M)=D^\dagger D+M^\dagger M,
\]

or, level by level,

\[
 D_k^2=(\lambda_k^2+c_k^2)1.
\]

The trace-class determinant is

\[
 \Delta S={1\over2}\sum_kd_k^{T^*}
       \log\left(1+{c_k^2\over\lambda_k^2}\right)>0.
\]

If `c_k` were made linear in a candidate `Delta` amplitude, its quadratic
coefficient would be positive.  The topological degree can fix the existence
or multiplicity of the MM channel; it cannot reverse the algebraic
`+M^dagger M` sign.  Thus the actual MM block opens a gap rather than causing a
tachyon.

### 3.3 Why the two fixed poles do not help

The suspended `T*` quotient has two fixed poles.  Gate 455 computes the exact
graviton--ghost cone coefficient

\[
 C_{\rm gh}(T^*)=-{1543\over1728}\ne0
\]

and proves that a finite point-supported coupling `c_T*(mu)` is required.  The
finite value is not fixed by the fixed-point character.  This is a direct
worked example of the same obstruction, not an escape from it.

Adding `Delta` at a pole permits the additional neutral local term

\[
 c_{T^*,r}(\mu)\,r\big|_{p_*}.
\]

An anomaly cascade can determine the non-invariant descent term, but
`c_{T*,r}` belongs to the invariant homogeneous solution.  A quantized number
of pole modes fixes neither their parity-even threshold sign nor their
Yukawa/gauge coupling magnitudes.  The finite neutral counterterm survives.

There is also no ordinary magnetic-flux escape on the smooth MM `S4` itself:
`H_2(S4)=0`.  The suspended quotient has torsion inherited from
`H_1(S3/T*)=Z3`, which supports flat discrete data rather than a nonzero de
Rham two-form flux.  Resolving a `T*` pole creates exceptional two-spheres, but
their nonzero areas are resolution moduli not presently fixed.  At the exact
singular quotient their areas collapse.

> **MM/FIXED-POLE NO-GO.**  With the current MM `S4/T*` data, topological
> degree gives a sector, the Pauli block gives a positive square, and the fixed
> poles expose rather than remove finite localized counterterms.  No negative
> renormalized `Delta` mass follows.

## 4. A genuine no-fit escape class: gauge connection on a fluxed two-cycle

There is one candidate that passes the counterterm test in principle, but it
changes the ontology of `Delta`.

Suppose `Delta` is a charged off-diagonal component of a
higher-dimensional gauge connection `A_m` on a **closed**, factorized compact
two-cycle of area `A=L^2`.  Higher-dimensional gauge transformations act
inhomogeneously on `A_m`, so a standalone local term `A_m^dagger A_m` is not
gauge invariant.  The two-derivative action is instead

\[
 S=-{1\over2}\int\operatorname{Tr}F_{MN}F^{MN}.
\]

For a Cartan magnetic background `F_56=f`, flux quantization gives

\[
 {qg\over2\pi}\int F={qg f A\over2\pi}=N\in\mathbb Z.
\]

The charged internal-helicity-one gauge mode has the Landau/gyromagnetic
spectrum

\[
 \delta M_q^2=(2n+1)|qgf|+2qgf\Sigma,
 \qquad \Sigma=\pm1.
\]

For the lowest aligned mode (`n=0`) one obtains exactly

\[
 \boxed{m_\Delta^2=-|qgf|=-{2\pi|N|\over A}}.
\]

The sign comes from the fixed spin-one gyromagnetic term.  The magnitude is
set by the area and integer flux; the gauge coupling cancels by flux
quantization.  This result is exhibited explicitly as `m^2=-g f` in the
six-dimensional `SU(2)` calculation of Franken,
[arXiv:2203.03307](https://arxiv.org/abs/2203.03307), equations (54),
(67), together with the quantization condition (4).  Tachyon condensation in
magnetic compactifications is also treated in
[Buchmuller--Dudas--Tatsuta](https://arxiv.org/abs/2010.10891).

This mechanism meets the three desired structural tests at leading
two-derivative order:

1. **counterterm protection:** the bulk Ward identity forbids an isolated
   `r`; renormalization of `Tr F^2` changes the common gauge normalization, not
   the relative negative Hessian direction;
2. **negative sign:** the gyromagnetic coefficient is fixed by gauge
   invariance;
3. **intrinsic scale:** primitive flux and a derived area give
   `|m^2|=2 pi/A`.

It is not enough merely to call an ordinary scalar a gauge component.  The
certificate must derive the connection, its transformation law, cycle,
bundle, flux, domain and quotient projection.  On an orbifold boundary the
reduced symmetry can permit a brane mass; a residual shift Ward identity must
be proved.  A closed smooth cycle is the clean version.

### 4.1 Scale consistency

For target potential

\[
 V=m_\Delta^2r+\lambda_\Delta r^2,
 \qquad m_\Delta^2=-2\lambda_\Delta w^2,
\]

primitive unit flux requires

\[
 M_c=A^{-1/2}=w\sqrt{\lambda_\Delta/\pi}.
\]

At `lambda_Delta=1` and the committed `w`, this is approximately
`M_c=3.17e9 GeV`, genuinely order `w`, not a small fitted ratio.  Relative to
`Lambda_det=7.445e14 GeV`, `M_c/Lambda_det` is about `4.25e-6` and
`|m^2|/Lambda_det^2` is about `1.14e-10`.  Natural higher-derivative
corrections are correspondingly tiny if their Wilson coefficients are not
enhanced.

This is only a consistency check.  Choosing `A` from this equation to reproduce
`w` would be a fit.  The area and flux must be derived independently and the
resulting `w` predicted.

### 4.2 Representation feasibility and current obstruction

A representation-theoretic route exists in principle:

\[
 78_{E_6}=45_0+1_0+16+\overline{16},
\]

and

\[
 16\downarrow_{SU(4)\times SU(2)_L\times SU(2)_R}
 =(4,2,1)+(\bar4,1,2).
\]

Thus a `Delta`-like right doublet can occur among internal components of an
`E6` gauge connection.  This is only a feasibility observation.  The present
physical connection is Pati--Salam valued, whose adjoint contains no
`(bar4,1,2)`, and the current `E6` role is lattice/ALE/McKay data rather than a
licensed physical `E6` Yang--Mills connection.

The current record also lacks:

- a derived closed factorized two-cycle with nonzero fixed area;
- a derived primitive flux in a specified generator;
- a combined quotient/flux projector leaving exactly the intended
  `Delta` multiplet and no unwanted left or additional tachyons;
- proof that localized operators preserve the higher-dimensional shift Ward
  identity;
- the full quartic and global endpoint of tachyon condensation;
- the anomaly/inflow and particle-triality audit after the enlarged gauge
  ontology.

The exceptional two-spheres in a resolved `E6` ALE cap are the closest
programme-native geometric lead.  They are not yet a solution: their areas are
blow-up/Kahler moduli, and selecting a resolution/flux sector is additional
data until the quotient dynamics fixes both.

## 5. Holonomy versus flux

A flat Wilson-line/Hosotani scalar is the other connection escape.  Local heat
coefficients are independent of a flat holonomy, so the holonomy-dependent
effective potential is finite/nonlocal.  Large gauge invariance supplies the
protection; see Hosotani,
[arXiv:hep-ph/0607064](https://arxiv.org/abs/hep-ph/0607064).

This route removes the finite `r` counterterm, but it does **not** by itself fix
the negative sign.  Gauge and fermion representations, boundary phases and
the full spectrum determine the curvature of the Hosotani potential, and
changing the matter census can flip it.  The flux route is stronger because
the tree-level spin-one gyromagnetic term fixes a negative mode once the
nonzero flux is derived.

## 6. Exact present verdict

> **EXIT O / 753B-LOCALSCALAR remains forced for the current v94 branch.**
> Every domain-wall, eta, MM, fixed-pole, curvature, threshold,
> transmutation, and ordinary boundary-spectral-triple candidate either has a
> nonnegative/zero current Hessian or leaves the finite neutral `r`
> counterterm free.

> **Conditional escape `753B-FLUXCONNECTION` is real.**  A derived
> higher-dimensional gauge connection on a closed fluxed two-cycle gives the
> exact leading result `m_Delta^2=-2 pi |N|/A` and forbids an independent bulk
> radial mass.  It is new architecture until the physical connection, cycle,
> area, flux and quotient projection are derived from the metric bundle.

This is a useful course change because it identifies a mechanism that genuinely
passes the no-fit test rather than another way of assigning a negative
coefficient.  It does not license importing the missing geometry.

## 7. Proposed certificate design

A successor `753B` certificate should contain these fail-closed blocks.

| block | mandatory checks |
|---|---|
| `A` ambiguity | enumerate exact symmetries; prove `r` allowed for the local-scalar branch; explicitly reverse the Hessian by a finite invariant counterterm |
| `M` MM | reproduce `D_k^2=lambda_k^2+c_k^2`; positive determinant Taylor coefficient; representation mismatch; `|Phi|=ell` constraint and underived `ell` |
| `P` poles/anomaly | reproduce `C_gh(T*)=-1543/1728`; verify point matching is unfilled; prove `q(r)=0 mod 3`; separate anomaly descent from invariant homogeneous terms |
| `D` defects | domain-wall/index premises include nonzero asymptotic mass; zero section not excluded; no circular use of winding |
| `C` curvature | flat/ALE scalar-flat regressions; conformal escape only if exact Weyl Ward identity and negative eigenvalue are independently proved |
| `H` holonomy | local heat coefficients independent of flat holonomy; sign withheld until complete spectrum fixes it |
| `F` flux algebra | flux quantization; Landau-helicity spectrum; exact lowest `m^2=-2 pi |N|/A`; degeneracy `|N|`; coupling cancellation |
| `W` Ward | background-field BRST identity forbids bulk `A_m^2`; inspect every fixed locus/boundary for a surviving shift symmetry and localized mass |
| `E` embedding | derive—not assume—the higher gauge algebra; branch its adjoint; show the intended `(bar4,1,2)` mode and conjugate; project all unwanted tachyons |
| `G` geometry | derive a closed cycle, its area and primitive flux without using `w`; reject collapsed or free-area resolutions |
| `Q` endpoint | compute the gauge-fixed Hessian, quartic, global tachyon-condensed vacuum, residual group, rank ideal and particle triality |
| `S` scale | predict `w`; verify all modes below cutoff; bound higher-derivative corrections and backreaction |
| `V` verdict | current exit remains `O` unless every `W/E/G/Q` premise passes; conditional flux result must never be reported as current derivation |

The companion noncanonical probe is
`tmp/753b_geometric_activation_probe.py`.

