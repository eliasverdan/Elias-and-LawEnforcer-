# Does the selected vacuum fix the polarized K3 datum?

## Executive verdict

**No, not in the sense required to define the smooth relative APS operator.**

The present selected-vacuum package fixes, or assumes fixed within the chosen
configuration sector,

- the marked K3 topological sector and spin\({}^c\) determinant classes;
- the relevant \(E_6\) cap/Wilson component and boundary characters;
- an oriented positive period three-plane \(\Sigma\); and
- the collapsed condition \(\Sigma\perp E_6\).

These data select the **orbifold endpoint** of the ADE geometry.  Even if
\(\Sigma\), together with a volume normalization, is taken to determine the
underlying hyperkahler orbifold metric up to the expected equivalences, it
does not select

1. a distinguished complex structure, equivalently a Kahler direction in
   the hyperkahler two-sphere;
2. a signed generic FI/resolution ray leaving the common \(E_6\) wall;
3. an effective orientation of the root classes;
4. a smooth polarized K3 representative; or
5. the product collar, interior line connections and Fredholm domains needed
   for one actual operator.

Consequently the smooth operator used by the proposed compression theorem is
not yet a derived object of the selected vacuum.  For the **smooth route**, a
polarized/resolved K3 datum must be recorded as an additional geometric input.
It can later be demoted to an auxiliary regulator only if a chamber-independent
\(\varepsilon\downarrow0\) theorem is proved.  The alternative is to avoid
that input by constructing a canonical singular/orbifold Fredholm realization
directly at the wall.

This adjudicates Gate C0 of
`BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md`.

---

## 1. The datum the APS construction actually needs

For the smooth Dolbeault/Dirac route, write the required polarized geometric
datum schematically as

\[
 \mathfrak P_{\mathrm{sm}}
 =\bigl(X,I,[\omega_\varepsilon],\iota_{E_6},
        \{u_a,E_a,h_a\}_{a=0}^2\bigr).
\]

Here:

- \((X,I)\) is a smooth marked complex K3 surface;
- \([\omega_\varepsilon]\) is a Kahler class in a definite smooth chamber,
  including the scale \(\varepsilon>0\) if the operator depends on it;
- \(\iota_{E_6}\) is the marked resolved \(E_6\) configuration, including
  which simple roots are effective;
- \(u_a\in H^{1,1}(X;\mathbb Z)\) are the three selected root classes;
- \(E_a\) are their holomorphic line representatives; and
- \(h_a\) are normalized Hermitian metrics, whose Chern connections will be
  used in the spin\({}^c\) operators.

Here "polarized" is used in the differential-geometric sense of a selected
Kahler class.  If the manuscript intends the stricter algebraic-geometric
meaning, \([\omega_\varepsilon]\) should instead be replaced by the first
Chern class of a specified ample line bundle.

This is still not the full operator datum.  One must in addition fix

\[
 \mathfrak O_{\mathrm{APS}}
 =\bigl(W,g_W,\{A_a\},\text{collar},\nu,
        \{P_{\mathrm{APS},a},P_{\mathrm{APS},a}^{\mathrm{ad}}\}\bigr),
\]

where \(W\) is the cap complement and the last entries include the actual
closed domains.  A polarized K3 can canonically supply much of this package:
Yau's theorem gives the Ricci-flat metric in a fixed Kahler class, and a
holomorphic line with normalized Hermitian--Einstein metric gives a Chern
connection up to unitary gauge.  The truncation radius and exact product
collar, however, remain operator choices unless the vacuum construction
selects them or a deformation-invariance theorem removes them.

Thus the question has two layers:

\[
 \text{selected vacuum}
 \stackrel{?}{\longrightarrow}\mathfrak P_{\mathrm{sm}}
 \stackrel{?}{\longrightarrow}\mathfrak O_{\mathrm{APS}}.
\]

The first arrow already fails for the current selected-vacuum theorem.  The
second has also not yet been constructed.

---

## 2. Dependency audit

| Datum | Current status | Consequence for compression |
|---|---|---|
| K3 topology and marking | Fixed in the determinant-active configuration sector | Enough to name lattice classes, not an operator |
| Spin\({}^c\) determinant/root classes | Fixed topologically, with the three boundary-character sectors | Fixes the APS index ledger, not kernel or cokernel dimensions |
| \(E_6\) cap/Wilson component | Selected at the stable-saddle component level | Fixes the topological cap type and boundary problem class |
| Oriented positive three-plane \(\Sigma\) | Fixed as part of the configuration sector | Can encode the hyperkahler metric/orbifold point after scale is fixed, but has no distinguished unit vector |
| Period condition | \(\Sigma\perp E_6\) | Forces all exceptional periods to vanish: the common FI wall \(\zeta=0\) |
| Complex structure \(I\) | Not selected within the hyperkahler sphere | No canonical \((1,1)\)/holomorphic realization for the proposed Dolbeault proof |
| Kahler polarization | Not selected | No distinguished real Kahler form or smooth Yau metric in a resolved chamber |
| Signed resolution ray/chamber | Not selected; the small-tilt bounds are sign-blind | No choice of smooth side of the wall |
| Effective root orientation | Not selected globally | The needed rigid effective/anti-effective line statement remains conditional |
| Interior \(g_W,A_a\) | Only a compatible class is described | No definite unperturbed \(D^+_{W,a}\) exists in the present theorem stack |
| Collar and adjoint APS domain | Abstract analytic atlas, not one displayed realization | Adjoint coercivity is not yet a proposition about a fixed operator |

The important logical distinction is that the definition of the global
configuration sector **includes** a K3 marking, determinant line and period
three-plane.  This makes them fixed data of that moduli problem; it does not
show that the bare metric-bundle theory dynamically derives their numerical
values.  The later stable-saddle theorem proves existence and component-level
isolation, while expressly stopping short of uniqueness of all continuous
hyperkahler resolution parameters.

Likewise, calling a particular full minimizer \(x_*\) “the selected vacuum”
would tautologically select whatever representative is contained in \(x_*\).
But the current theorem does not exhibit a canonical \(x_*\), prove that all
minimizers give unitarily equivalent relative operators, or extract
\(\mathfrak P_{\mathrm{sm}}\) from it.  Choosing such a representative now is
therefore an additional choice, not an existing derived result.

---

## 3. Polarization no-go from the residual symmetry

### Proposition 3.1 (the three-plane does not canonically polarize K3)

Let the current geometric datum depend on the oriented positive subspace
\(\Sigma\subset H^2(X;\mathbb R)\), but not on an oriented orthonormal frame
of \(\Sigma\).  Then there is no canonical, frame-independent assignment

\[
 \Sigma\longmapsto J\in S(\Sigma),
\]

where \(J\) is to be the normalized Kahler class of a distinguished member of
the hyperkahler sphere.

#### Proof

Changing the orthonormal hyperkahler frame acts by \(SO(3)\) on \(\Sigma\)
and leaves the oriented subspace \(\Sigma\) unchanged.  The same group acts
transitively on the unit sphere \(S(\Sigma)\cong S^2\).  A canonical assignment
depending only on \(\Sigma\) would have to be fixed by this entire \(SO(3)\)
action, but the standard action has no fixed unit vector. \(\square\)

The marked \(E_6\) lattice does not break this symmetry at the selected point:
every root lies in \(\Sigma^\perp\), so rotating the frame inside \(\Sigma\)
preserves both \(\Sigma\) and the orthogonality condition.

### Proposition 3.2 (the collapsed endpoint does not select a resolution ray)

Under \(\Sigma\perp E_6\), the Kronheimer period/FI parameters
\(\boldsymbol\zeta\in\delta^\perp\otimes\mathbb R^3\) satisfy

\[
 \zeta_i^\alpha\propto\int_{C_i}\omega_\alpha=0
 \qquad\text{for every exceptional root }C_i.
\]

Hence the selected datum is the origin \(\boldsymbol\zeta=0\), which lies on
every root wall.  After a complex structure is chosen, a holomorphic Kahler
resolution takes a real FI ray of the form
\(\boldsymbol\zeta=\varepsilon(\eta,0,0)\), up to the convention for the
hyperkahler frame.  The generic signed \(\eta\in\delta^\perp\) is extra
information unless the theory supplies a nonzero first derivative in the FI
directions.  In particular, a bound invariant under
\(\eta\mapsto-\eta\) cannot select the orientation of that ray. \(\square\)

### Corollary 3.3 (smooth selected-operator no-go)

There is no canonical construction of the smooth polarized datum
\(\mathfrak P_{\mathrm{sm}}\), and therefore no canonical smooth relative APS
operator \(A_a\), from the presently stated selected-vacuum invariants alone.
The index class remains well defined, but the claims

\[
 \ker A_a^*=0,
 \qquad \dim\ker A_a=1,
\]

are not yet statements about a uniquely selected unperturbed operator.

This is a forcedness result, not merely an absence-of-formula result: the
residual \(SO(3)\) and wall symmetries forbid the missing choices from being
canonical functions of the currently retained invariants.

---

## 4. Minimal additional input for the smooth route

The cleanest single addition is:

> **Polarized-resolution premise \(C_{\mathrm{pol}}\).**  The selected
> geometric sector is supplied with a marked smooth polarized K3
> \((X,I,[\omega_\varepsilon])\) resolving the chosen \(E_6\) wall, including
> a generic signed FI ray, an effective simple-root orientation, and the
> holomorphic root lines \(E_a\) whose squares are the selected determinant
> lines.

This premise should be called geometric input unless one of the following is
later proved:

1. the vacuum action has a unique minimizer in the hyperkahler-frame and FI
   directions and derives \(C_{\mathrm{pol}}\); or
2. all compatible choices give canonically unitarily equivalent compressed
   triples; or
3. the \(\varepsilon\downarrow0\) limit exists and is independent of the
   hyperkahler direction and FI chamber.

After \(C_{\mathrm{pol}}\), the remaining realization premise is:

> **APS-realization premise \(C_{\mathrm{op}}\).**  Use the Ricci-flat metric
> and normalized Chern connections induced by \(C_{\mathrm{pol}}\), choose the
> cap truncation and productization, and fix the normal convention, tangential
> operators, APS projectors and adjoint domains.  Prove that the boundary gap
> survives these operations.

Only after both premises is the adjoint-coercivity target well posed:

\[
 \|A_a^*\phi\|^2\ge \varepsilon_a\|\phi\|^2,
 \qquad
 \phi\in\operatorname{Dom}(A_a^*),
 \qquad \varepsilon_a>0.
\]

---

## 5. Alternative with no polarization as physical input

There is a principled route that preserves the stronger “derived from the
bundle” claim.  Work directly at the selected orbifold point and replace
\(C_{\mathrm{pol}}\) by a singular realization theorem:

1. construct the marked K3 orbifold and the three orbifold/reflexive root
   lines at \(\zeta=0\);
2. define the coupled orbifold Dirac operators on the regular locus;
3. select a canonical self-adjoint/Fredholm extension at each ADE singularity
   (and prove uniqueness if that is claimed);
4. impose the relative boundary APS condition on the cap complement;
5. prove a direct adjoint estimate uniformly through the singular end; and
6. prove that any smooth resolutions \(\zeta=\varepsilon\eta\) converge to
   this operator in a topology strong enough to control the zero-mode
   projector, independently of \(\eta\).

If these steps succeed, a polarization is only a regulator and need not be a
physical input.  None of them is presently established for the Wilson
operators, so they cannot yet support the compression theorem.

---

## 6. Revised Gate C0 and immediate next theorem

Gate C0 should now be split as follows:

| Gate | Required result | Status |
|---|---|---|
| C0a | Derive a polarization, prove chamber independence, or state \(C_{\mathrm{pol}}\) | **Adjudicated:** not derived; premise required for current smooth route |
| C0b | Construct \((W,g_W,E_a,A_a)\) from the chosen route | Open |
| C0c | Fix collar, normal convention and exact operator/adjoint APS domains | Open |
| C1 | Prove positive adjoint coercivity for those fixed operators | Open |

For the current smooth strategy, the next workable theorem is therefore:

> **Conditional selected-operator construction.**  Assuming
> \(C_{\mathrm{pol}}\), there is a definite gauge-equivalence class of
> Ricci-flat/Chern-coupled relative Dirac data on the cap complement.  After a
> specified collar productization, it defines closed Fredholm operators
> \(A_a\) of APS index one and their Green-form adjoints.

The proof must explicitly track the productization/transgression term and show
that the already-established tangential spectral gap is not crossed.  Once
this construction is written, the coercivity problem becomes concrete rather
than schematic.

---

## 7. Source anchors

- `sm_from_lorentzian_metrics_standalone_clean.tex:4087-4167` defines the
  global configuration data, including the fixed K3 marking, determinant line
  and period three-plane.
- `sm_from_lorentzian_metrics_standalone_clean.tex:4842-4860` proves existence
  of minimizers, not uniqueness of a complete geometric representative.
- `sm_from_lorentzian_metrics_standalone_clean.tex:5075-5127` gives local and
  component-level isolation while excluding uniqueness of all continuous
  hyperkahler resolution parameters.
- `sm_from_lorentzian_metrics_standalone_clean.tex:5484-5505` derives the
  collapsed condition \(\Sigma\perp E_6\).
- `Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md:1-46` identifies this condition
  with the common FI wall and proves that the small-tilt result is sign-blind.
- `Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md:98-168` records the missing
  Kahler orientation, effective marking and resolution ray, together with the
  chamber-independent alternative.
- `interface_work/proof_round2/wilson_cokernel_vanishing.md:31-75` audits the
  missing definite metric and connection.
- `interface_work/proof_round2/wilson_cokernel_vanishing.md:308-385` gives the
  conditional smooth-K3 Dolbeault vanishing calculation and explains why it
  cannot be evaluated directly at the collapsed wall.
- `interface_work/proof_round2/wilson_cokernel_vanishing.md:469-550` lists the
  exact operator and adjoint-coercivity obligations.

## Final adjudication

\[
 \boxed{
 \text{The existing selected vacuum does not fix the polarized smooth K3
 datum required by the APS compression route.}
 }
\]

This negative verdict remains correct for an exact polarized smooth K3 chosen
directly by the vacuum.  The subsequent orbifold route has, however, achieved
the alternative stated above.  The fixed-wall operator, chamberwise
fixed-divisor coercivity and the resolvent-smoothed convergence of the
cutoff-preglued Kronheimer--McKay regulators are proved in
'CANONICAL_ORBIFOLD_COMPRESSION_GATE_v94.md' and
'VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md'.  Consequently
\(C_{\mathrm{pol}}\) is no longer a physical premise for the fixed-wall
compression theorem.  It is needed only if one insists on a separately
specified exact Ricci-flat/action-selected smooth representative.
