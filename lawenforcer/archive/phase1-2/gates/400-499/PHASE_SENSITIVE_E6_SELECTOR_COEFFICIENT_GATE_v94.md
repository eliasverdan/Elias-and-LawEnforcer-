# Phase-sensitive E6 selector-coefficient and stationary-orbit gate (v94)

**Registration fixed on 2026-08-04 before the first Script-468 certificate
run.**

**Planned certificate:**
`scripts/468_phase_sensitive_e6_selector_coefficients.py`

## 1. Question and scope

Does the committed completed-wall action supply the first phase-sensitive
coefficients needed to select a unit hyperkahler/Kahler direction and a signed
generic finite-E6 resolution ray? If it does not, what does the smallest
Weyl-invariant framed potential actually select, for every coefficient
choice?

Script 468 separates three logically different problems:

1. the full unframed FI triplet
   (Z\in V_{E_6}\otimes\mathbb R^3_{\rm HK}), with
   (W(E_6)\times SO(3)_{\rm HK}) symmetry;
2. a framed real slice (Z=x\otimes e), after a unit vector
   (e\in S^2_{\rm HK}) has been supplied; and
3. the physical smooth-family admission problem of Gate 465.

A stationary orbit on the framed slice is not a physical vacuum unless the
frame, coefficients, matching scheme and generic smooth chamber are derived.
No measured mass, mixing angle, ordering or other empirical target enters.

## 2. Committed source boundary

The current source record contains no nonzero
(SO(3)_{\rm HK})-covariant vector:

- the invariant covector space on the FI normal is zero;
- a gauge-singlet mediator can source only quadratic centre/traceless ALE
  currents unless a new hyperkahler polarization or locking field is added;
- the physical (S,A,\Delta,H) fields carry no hyperkahler-triplet index;
- identifying an internal (SU(2)_R) triplet with (SO(3)_{\rm HK}) requires
  an absent bifundamental spurion or condensate;
- cap flux breaks the deck action but supplies no hyperkahler vector; and
- fixed-link torsion/eta data are weights or phases, not FI first jets.

The existing conditional matter-to-FI and two-mediator constructions contain
free source couplings. The unpaired-normal determinant fixes no normalized
physical coefficient, while the strict transferred positive finite trace
selects the zero matter block and is not matched to the physical FI action.
The dim-at-most-four boundary counterterm census contains no degree-five or
degree-six FI potential coefficient.

Accordingly the framed coefficients below are tested as a conditional
invariant-theory branch, not treated as derived parameters.

## 3. Exact E6 invariant normalization

Consume the common-ID Script-467 package. Let (A) be its E6 Cartan matrix,
(mathcal O_{27}) the minuscule weight orbit in physical weight
normalization, and

\[
 I_2(x)=x^TAx,
 \qquad
 I_5(x)=\frac1{60}\sum_{w\in\mathcal O_{27}}(w^TAx)^5.
\]

This agrees with Script 467's stored integer representative: its orbit is
stored as (3w), and the raw degree-five polynomial is divided by
(14580=3^5\cdot60).

Extend the exact invariant-ring census through degree six. The W-invariant
homogeneous dimensions must be

\[
 (0,1,0,1,1,2),\qquad d=1,\ldots,6.
\]

Besides (I_2^3), construct the primitive orbit sextic

\[
 I_6(x)=\frac1{4374}
 \sum_{w_3\in3\mathcal O_{27}}(w_3^TAx)^6.
\]

The script must derive the content (4374), verify that (I_6) has 191
nonzero monomials out of 462, is positive away from the origin, and is
linearly independent of (I_2^3). Thus setting its coefficient to zero is an
explicit minimal radial-sextic restriction, not the general sextic EFT.

## 4. Full unframed FI-triplet census

For (g\in W(E_6)), let (z) denote the torus weight of the spin-one
representation of (SO(3)). The power traces on
(V_{E_6}\otimes\mathbb R^3) are

\[
 p_k(g;z)=\operatorname{tr}(g^k)(z^{-k}+1+z^k).
\]

Compute the complete-symmetric characters recursively,

\[
 h_0=1,
 \qquad
 h_d=\frac1d\sum_{k=1}^d p_kh_{d-k}.
\]

For integer-spin (SO(3)) representations, the singlet multiplicity is the
weight-zero multiplicity minus the weight-one multiplicity. Average that
difference over all 51840 Weyl elements. Through degree twelve the registered
target is

\[
 \dim\mathbb R[V_{E_6}\otimes\mathbb R^3]^{W(E_6)\times SO(3)}_d
 =(0,1,0,2,0,4,0,8,0,17,2,39).
\]

In particular, the framed (I_5) has no unframed degree-five scalar
extension. Without an external frame, all odd invariant spaces through degree
nine vanish; the first intrinsic odd space is two-dimensional at degree
eleven and needs degree-twelve stabilization. No coefficient in that
eleven/twelve sector is supplied by the current action.

At low even degree, verify an explicit independent basis:

\[
 G=Z^TAZ,
\]

\[
 d=2:\ \operatorname{tr}G,
\]

\[
 d=4:\ (\operatorname{tr}G)^2,\ \operatorname{tr}(G^2),
\]

and at degree six the three Gram invariants plus

\[
 K_6(Z)=\sum_{w_3\in3\mathcal O_{27}}
 \left(\sum_{a=1}^3(w_3^TAZ_a)^2\right)^3.
\]

Their deterministic evaluation matrices must have ranks one, two and four.

## 5. Sharp framed I5 theorem

On the (I_2(n)=1) sphere, minuscule weights have norm
(R=2/\sqrt3). Put

\[
 u_w=\frac{\langle w,n\rangle}{R}.
\]

The orbit moments to be verified are

\[
 \sum u_w=0,
 \quad \sum u_w^2=\frac92,
 \quad \sum u_w^3=0,
 \quad \sum u_w^4=\frac{27}{16}.
\]

For (-1\le u\le1),

\[
 (1-u)(u-\tfrac14)^2(u+\tfrac12)^2\ge0.
\]

Summing its expanded form over the orbit and applying the same inequality to
(-n) must prove the global sharp bound

\[
 \boxed{1728I_5(x)^2\le I_2(x)^5}.
\]

Equality must be classified exactly. The root values are
(1,1/4,-1/2) with multiplicities (1,16,10), forcing (n) onto one of
the two dual 27-element minuscule Weyl orbits.

## 6. Orbit geometry and Hessian

Use the integral representatives

\[
 x_+=(4,5,6,4,2,3)=3\omega_0,
 \qquad
 x_-=(2,4,6,5,4,3)=3\omega_4.
\]

They obey

\[
 I_2(x_\pm)=12,
 \qquad I_5(x_\pm)=\pm12.
\]

Their stabilizer has order (51840/27=1920). Each representative is fixed
by a D5 parabolic, is orthogonal to 40 roots, and lies on five secondary root
walls. Therefore these are partial-resolution/D5-singular rays, not generic
smooth E6 chambers.

Because there is no invariant cubic, (I_5) is harmonic. The exact spherical
tangent Hessian eigenvalues at (n_\pm=x_\pm/\sqrt{12}) must be

\[
 \mp\frac{\sqrt3}{8}
\]

with multiplicity five. The independent sextic has

\[
 I_6(n_\pm)=\frac{11}{24},
 \qquad
 \operatorname{Hess}_{S^5}I_6|_{n_\pm}=-\frac32\,\mathrm{Id}_{\rm tan}.
\]

This gives an exact sextic-coefficient sensitivity test.

The Script-467 equal-area interior vector

\[
 \rho=(8,15,21,15,8,11),\qquad A\rho=\mathbf1,
\]

must also be checked. It has (I_5(\rho)=0) but nonzero nonradial
(I_5) gradient, and hence is not stationary in any radial-plus-(I_5)
potential with nonzero (I_5) coefficient.

## 7. Exact global-minimum diagram and registered stationary branches

After a unit hyperkahler frame vector has been supplied, consider only the
registered minimal radial-sextic branch

\[
 V_{a,b,c}(x)=aI_2(x)+bI_5(x)+cI_2(x)^3.
\]

For (c>0) and (b\ne0), define

\[
 F_0=\frac{\sqrt3}{72},
 \qquad B=|b|F_0,
 \qquad \widehat A=\frac{ac^3}{B^4}.
\]

The sharp angular theorem reduces global minimization exactly to

\[
 v(r)=ar^2-Br^5+cr^6.
\]

Nonzero stationary radii obey

\[
 2a-5Br^3+6cr^4=0.
\]

The radial and five tangent Hessian eigenvalues are

\[
 \lambda_r=3r^3(8cr-5B),
 \qquad
 \lambda_{\rm tan}=9Br^3.
\]

The exact thresholds are

\[
 \widehat A_t=\frac{27}{256},
 \qquad
 \widehat A_c=\frac{625}{4096}.
\]

The selected 27-orbit is global for
(widehat A<\widehat A_t), degenerate with the origin at
(widehat A_t), metastable for
(widehat A_t<\widehat A<\widehat A_c), radial-null at
(widehat A_c), and absent above (widehat A_c). The sign of (b)
chooses the dual minuscule orbit.

For (0<\widehat A<\widehat A_c), the smaller positive radial root is an
index-one radial saddle and the larger root is the nonzero local minimum
(global or metastable according to the threshold above).  When (a<0), the
opposite angular minuscule orbit has one positive stationary radius with a
positive radial eigenvalue and five negative tangent eigenvalues.  The sharp
bound classifies the global angular minima; it is not, by itself, an
exhaustive census of every projective critical orbit of (I_5).

For (b=0,c>0), the branch gives the origin for (a\ge0), or an
(S^5)-degenerate nonzero shell for (a<0). For (c<0), or for
(c=0,b\ne0), the potential is unbounded. These cases must be serialized
without silently assuming boundedness.

For (c=0,b=0), (a>0) gives the origin, (a=0) is identically flat, and
(a<0) is unbounded.

The coefficient-independent geometric conclusion is the central test:

> for every bounded coefficient choice, the global-minimum set of this
> minimal branch is assembled from the origin, a continuously degenerate set
> (an angular shell, or all field space in the identically flat case), and/or
> a 27-orbit on a D5 secondary wall. At coexistence it is the union of the
> origin and that orbit. It never globally selects an isolated generic smooth
> E6 ray.

## 8. Sextic and outer-automorphism scope rails

The diagram involution

\[
 \tau=(0\ 4)(1\ 3)
\]

must preserve (A), exchange the two minuscule orbits, flip (I_5), and
preserve (I_2,I_6). If the physical quotient is the full
(W(E_6)\rtimes\mathbb Z_2), then (b=0) is forced. The current record
contains conjugate-character/Galois involutions but does not identify this
specific diagram involution as a physical quotient on the marked FI chamber;
the W-only and full-automorphism branches remain separate.

Adding (dI_6) changes the selected-orbit tangent eigenvalue by
(-\tfrac32dr^4), while on that ray it also replaces the radial sextic
coefficient by (c_{\rm eff}=c+11d/24).  Tangent positivity is therefore only
a necessary local check: (d) also changes radial stationarity, boundedness and
global angular competition. Since (d) is unmatched, Script 468 may not
promote the radial-sextic phase diagram to the complete EFT.

## 9. Serialized package

Script 468 writes only under

`invariant_potential_data/sc468_e6_selector/`.

The seven common-ID artifacts are:

1. `manifest.json`;
2. `full_fi_molien_haar.npz`;
3. `framed_invariant_basis.npz`;
4. `sharp_i5_orbit_geometry.npz`;
5. `conditional_phase_diagram.json`;
6. `coefficient_provenance.json`; and
7. `hashes.json`.

The manifest must state

\[
 \texttt{physical_selector_derived=false},\quad
 \texttt{smooth_generic_ray_selected=false},\quad
 \texttt{new_model_datum_admitted=false},\quad
 \texttt{family_data_written=false}.
\]

All arrays are deterministic, carry one package ID and are hashed. No
empirical target is allowed.

The exact rational stationary fixtures, threshold numerators/denominators and
root classifications are serialized inside `conditional_phase_diagram.json`;
the orbit, root, stabilizer and Hessian witnesses are serialized inside
`sharp_i5_orbit_geometry.npz`.

## 10. Certificate tiers

### S -- sources and provenance

Audit the absent hyperkahler spurion, conditional mediator/intertwiner
couplings, determinant nonidentifiability, dim-at-most-four census, strict
zero branch, Gate-467 package and physical 0/8 family.

### M -- Molien-Haar full-triplet census

Compute the exact dimensions through degree twelve, verify recurrence and
Haar integrality, and construct the low even-degree basis.

### I -- framed invariant basis

Reproduce (I_2,I_5), construct primitive (I_6), verify contents,
invariance, positivity and sextic independence.

### B -- sharp bound and equality locus

Verify orbit moments, the pointwise polynomial inequality, the global sharp
bound and the two equality orbits.

### O -- orbit geometry

Verify stabilizers, D5 roots/walls, spherical Hessians, outer automorphism and
the nonstationary equal-area ray.

### P -- phase diagram

Verify stationarity, Hessian formulae, thresholds, exact fixtures,
boundedness cases and the coefficient-independent secondary-wall conclusion.

### C -- completeness and coefficient sensitivity

Separate the radial (I_2^3) restriction from the independent (I_6), and
the framed degree-five branch from the unframed degree-eleven/twelve route.

### A -- artifacts and admission

Verify seven common-ID artifacts, hashes, byte reproducibility, false
promotion flags and an unchanged `family_data/` snapshot.

### V -- verdict

State the strongest scoped result without treating a conditional invariant
potential as the physical completed-wall action.

## 11. Predeclared exits

1. **Exit 1 -- matched generic smooth selector.** A committed frame,
   coefficients and scheme select a gapped chamber-interior orbit and the
   Gate-465 package passes.
2. **Exit 2 -- conditional generic selector.** The registered conditional
   branch selects a generic smooth orbit, but physical provenance is absent.
3. **Exit 3 -- minimal-selector secondary-wall obstruction.** The exact
   global-minimum diagram closes, but every isolated nonzero global minimum
   of the minimal branch is a D5 secondary-wall orbit; nonisolated branches
   are shells or the identically flat field space. The frame and complete
   sextic/higher coefficients are absent, so no physical family is promoted.
4. **Exit 4 -- source or invariant-algebra inconsistency.** The Script-467
   package, invariant dimensions, sharp bound, orbit geometry or prior source
   statements fail to compose.
5. **Exit 5 -- external coefficient/family package with unresolved
   provenance.** Candidate files exist, but matching, outer-automorphism,
   frame, scheme or branch provenance is not fixed.

Exit 3 is a no-go only for the registered
(I_2+I_5+I_2^3) selector. Primitive (I_6), higher basic invariants, an
intrinsic degree-eleven term, or a new locking spurion can evade it and must be
tested as separately matched action data.

## 12. Certified result (Script 468)

**147/147 checks pass. Exit 3 -- minimal-selector secondary-wall
obstruction.** The committed-source audit finds no nonzero
\(SO(3)_{\rm HK}\) vector and no matched phase-sensitive FI coefficient
package. Existing matter-to-FI and mediator constructions remain conditional
EFT branches with free source couplings; the determinant branches do not fix
a normalized physical coefficient; and the dimension-at-most-four boundary
counterterm census cannot supply degree-five or degree-six FI terms.

The exact full-triplet Molien--Haar dimensions in degrees one through twelve
are

\[
 (0,1,0,2,0,4,0,8,0,17,2,39).
\]

Thus the framed \(I_5\) has no unframed degree-five scalar extension: every
odd invariant space through degree nine vanishes, and the first intrinsic odd
space is two-dimensional at degree eleven. On a supplied framed slice the
dimensions through degree six are

\[
 (0,1,0,1,1,2).
\]

The second sextic generator is constructed explicitly. Its raw orbit
polynomial has content 4374, its primitive form has 191 nonzero monomials
out of 462, it is positive away from the origin, and it is independent of
\(I_2^3\). Therefore the radial sextic used in the registered minimal branch
is a genuine restriction, not the complete sextic EFT.

The exact orbit moments and pointwise majorant prove the sharp theorem

\[
 \boxed{1728 I_5(x)^2\le I_2(x)^5}.
\]

Equality occurs precisely on the two dual 27-element minuscule Weyl orbits.
Their integral representatives satisfy

\[
 x_+=(4,5,6,4,2,3),\qquad
 x_-=(2,4,6,5,4,3),
\]

\[
 I_2(x_\pm)=12,\qquad I_5(x_\pm)=\pm12,
 \qquad I_6(x_\pm/\sqrt{12})=\frac{11}{24}.
\]

Each orbit has stabilizer 1920. Exactly 40 \(E_6\) roots are orthogonal to a
representative and five simple-root areas vanish, so the selected rays have a
\(D_5\) parabolic stabilizer and lie on secondary partial-resolution walls;
they are not generic smooth \(E_6\) chamber rays. Cartan-metric constrained
Hessians reproduce the fivefold spherical eigenvalues
\(\mp\sqrt{3}/8\) for \(I_5\) and \(-3/2\) for \(I_6\). The diagram involution
\((0\;4)(1\;3)\) preserves \(I_2,I_6\), exchanges the dual orbits and flips
\(I_5\); whether that involution is a physical FI quotient remains unresolved.

For the conditional branch

\[
 V=aI_2+bI_5+cI_2^3,
\]

the sharp theorem reduces the global problem exactly to
\(v(r)=ar^2-Br^5+cr^6\), with \(B=|b|\sqrt3/72\). The coexistence and
saddle-node thresholds are

\[
 \widehat A_t=\frac{27}{256},
 \qquad
 \widehat A_c=\frac{625}{4096}.
\]

The smaller positive radial root is an index-one saddle; the larger is the
nonzero local-minimum branch, global below the coexistence threshold and
metastable above it until the fold. When \(a<0\), the opposite minuscule orbit
also carries an index-five saddle. The exact global conclusion is:

> for every bounded coefficient choice, the global-minimum set is assembled
> from the origin, a continuously degenerate set (an angular shell, or all
> field space for the identically flat potential), and/or one of the two
> \(D_5\)-wall 27-orbits. At coexistence it is the union of the origin and the
> selected orbit. The registered minimal branch never globally selects an
> isolated generic smooth \(E_6\) ray.

This statement does not claim an exhaustive census of every projective
\(I_5\) saddle. Moreover, adding \(dI_6\) shifts the minuscule tangent
eigenvalue by \(-3dr^4/2\) and replaces the ray's radial sextic coefficient by
\(c+11d/24\); it changes boundedness and global angular competition as well.
The one-point degree-at-most-six value/gradient/Hessian map has rank four,
with exact null coefficient vectors
\((1,-6,8,19,-48)\) and \((1,-6,-8,19,-48)\) on the dual orbits. Even perfect
one-point two-jet data therefore do not identify all five framed coefficients.

The Script-467 equal-area ray obeys \(I_5(\rho)=0\) but has the nonradial
coordinate gradient

\[
 \nabla I_5(\rho)=(120,48,0,-48,-120,0),
\]

so it is not stationary for a radial-plus-\(I_5\) potential with nonzero odd
coefficient. Seven deterministic common-ID artifacts are written under
`invariant_potential_data/sc468_e6_selector/`. They contain no empirical
target, admit no new model datum, leave `family_data/` byte-for-byte unchanged
and leave the Gate-465 physical family at 0/8. No five-vector, solar phase,
ordering or isolated physical vacuum is promoted.
