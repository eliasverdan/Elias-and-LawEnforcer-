# Gate 708: HTL/Bodeker compact sphaleron bath boundary (v94)

## 0. Registered question and expected verdict

Gate 707 proved that the fixed-radius Gaussian transverse Yang--Mills force
kernel is countable pure point and has no absolutely-continuous Ohmic part.
It also derived a formal decompactification coefficient, but showed that this
coefficient is not a controlled sphaleron bath in the Gate-694 metastable
regime.

Gate 708 asks two deliberately separate questions.

1. Can ordinary interactions broaden Gate 707's gauge-singlet occupation
   line sufficiently fast while the compact sphaleron remains exponentially
   rare?
2. Can the independently matched high-temperature adjoint-color plasma of
   Arnold--Son--Yaffe/Bodeker supply a conditional local bath for the active
   \(SU(2)_L\) connection?

The two mechanisms must never be identified or added over overlapping
Wilsonian modes.  The preregistered expected verdict is

> **EXIT C -- DECLARED HTL/BODEKER COLOR BATH; CONDITIONAL COMPACT PROJECTION, RATE OPEN.**

This exit is positive only after an explicit declaration of a hot,
weakly-coupled, pure-\(SU(2)_L\), trivial-hard-holonomy plasma and a disjoint
Wilsonian matching.  It derives a controlled asymptotic scale wedge, the
leading-log color conductivity, horizontal fluctuation--dissipation
projection and local overdamped sphaleron growth.  It does **not** derive an
exact finite-\(R\) bath, an autonomous one-coordinate stochastic dynamics, a
matched static determinant, a recrossing plateau or a physical rate.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique canonical
payload where present, for Gates 604, 690, 693, 694, 701, 705, 706 and 707.
The load-bearing roles are:

- Gate 604: \(S^3_R/T^*\) and the faithful quotient geometry;
- Gate 690: physical transverse versus longitudinal/ghost separation;
- Gates 693--694: the compact sphaleron, barrier and fixed-background
  determinant scope;
- Gate 701: the homogeneous \(L^2\) metric and mode split;
- Gate 705: the still-open continuum residual comparison normalization;
- Gate 706: the Lorentzian reaction coordinate \(h\), its mass, barrier and
  the no-rate theorem for the five homogeneous modes;
- Gate 707: the exact fixed-\(R\) transverse force spectrum, its singlet
  elastic line and the no-Ohmic classification.

Exactly one Gate-708 note and one `708_*.py` executable may exist.  The
executable must read and hash, but never import or execute, upstream scripts.
No `canon/compact_sphaleron_sk_bath_witness.json` may be present.  Appearance
of such a file makes this frozen certificate EXIT X and requires a separately
preregistered successor; a JSON assertion may never auto-upgrade this gate.

## 2. Dimensionless hierarchy and the exact wedge

Write

\[
  g:=g_L,
  \qquad T:=\beta^{-1},
  \qquad L:=\log(1/g),
  \qquad y:=g^2TR,
\]

with \(0<g<e^{-1}\).  Gate 706 fixes

\[
 B={\pi^2\over8g^2R},
 \qquad
 M_h={\pi^2R\over4g^2},
 \qquad
 \Omega_b^2={4B\over M_h}={2\over R^2}.
\]

Therefore

\[
 \boxed{\beta B={\pi^2\over8y}}.
\]

The high-barrier condition is \(y\ll1\).  For the declared pure-\(SU(2)\)
plasma, \(C_A=2\), and the leading-log color-randomization rate is

\[
 \gamma_{1,\mathrm{LL}}
 ={C_Ag^2T\over4\pi}L
 ={g^2T\over2\pi}L.
\]

The compact locality condition \(k:=R^{-1}\ll\gamma_1\) is

\[
 \gamma_{1,\mathrm{LL}}R={yL\over2\pi}\gg1.
\]

The simultaneous asymptotic window is therefore

\[
 \boxed{{2\pi\over L}\ll y\ll1.}
\]

Coefficient-free power counting is \(L^{-1}\ll y\ll1\).  It is nonempty:
with \(g_N=e^{-N}\), \(L_N=N\), and \(y_N=N^{-1/2}\),

\[
 \beta B={\pi^2\sqrt N\over8}\longrightarrow\infty,
 \qquad
 \gamma_1R={\sqrt N\over2\pi}\longrightarrow\infty.
\]

The remaining leading ratios are

\[
 {g_3^2\over k}=y,
 \qquad
 {k\over m_D}=\sqrt{3\over2}{g\over y},
 \qquad
 {k\over T}={g^2\over y}.
\]

Thus the same wedge controls static three-dimensional loops and the locality
of adjoint color relaxation.  It is a rare **semisoft** magnetic saddle:
\(g^2T\ll k\ll\gamma_1\), not the usual statement \(k\sim g^2T\).

## 3. The singlet-linewidth no-go

Gate 707's elastic occupation line is gauge singlet, but that representation
statement alone does **not** fix its interacting linewidth.  Suppose a declared
smooth, gauge-invariant color-singlet transport moment or number-changing
channel has, for a fixed integer \(q\),

\[
 {\Gamma_{\rm sing}\over T}=O(g^4L^q).
\]

Since \(TR=y/g^2\),

\[
 \boxed{\Gamma_{\rm sing}R=O(g^2yL^q)\longrightarrow0.}
\]

The limit follows throughout \(0<y<1\), because \(g^2L^q\to0\).  On the
balanced witness it is \(O(e^{-2N}N^{q-1/2})\).  Such a declared smooth channel
cannot smear the \(1/R\) compact spacing before recurrence.

This is not a no-go for every conceivable external bath, large-\(N\) limit or
rate scaling.  It is the exact obstruction for the **conditionally declared**
fixed-polylogarithmic \(g^4T\) smooth singlet kinetics registered here.  No
claim is made for a sharply resolved hard-mode occupation width: soft
small-angle scattering can relax such an occupation on an \(O(g^2T)\) scale.
Nor may the distinct \(g^2TL\) adjoint color-randomization eigenvalue
\(\gamma_1\) be assigned to the singlet line solely from its magnitude.  A
matching theorem for Gate 707's interacting line remains open.

## 4. Declared Theory-2 adjoint collision model

Let

\[
 \langle f\rangle_v:=\int_{S^2}{d\Omega_v\over4\pi}f(v).
\]

The declared Arnold--Yaffe Theory-2 variables are a classical adjoint color
distribution \(W(x,v,t)\), an adjoint soft connection, and adjoint Gaussian
noise.  On the constrained space

\[
 \langle W\rangle_v=0,
\]

the leading-log equations are

\[
 v\!\cdot\!D W-v\!\cdot\!E=-\widehat C W+\xi,
 \qquad
 D\times B=m_D^2\langle vW\rangle_v,
\]

\[
 \langle\xi(v,x,t)\xi(v',x',t')\rangle
 ={2T\over m_D^2}C(v,v')
 \delta(t-t')\delta_{\operatorname{ad}P}(x,x').
\]

Here \(\delta_{\operatorname{ad}P}\) is, conditionally, the identity
distribution of the adjoint bundle over \(S^3_R/T^*\).  The flat-space
leading-log angular kernel is

\[
 C(v,v')=\gamma_1\left[
 \delta_{S^2}(v-v')
 -{4\over\pi}{(v\!\cdot\!v')^2\over
 \sqrt{1-(v\!\cdot\!v')^2}}
 \right].
\]

With normalized angular measure, the second term integrates to one on a
constant, so \(\widehat C\) annihilates the \(\ell=0\) sector.  It vanishes on a
linear spherical harmonic by oddness, so the \(\ell=1\) eigenvalue is
\(\gamma_1\).  All inverses below are pseudoinverses on
\(\langle W\rangle_v=0\); an unconstrained inverse is a hard failure.

## 5. Theory 3 and the leading-log conductivity

For

\[
 \omega\ll k\ll\gamma_1,
\]

Theory 2 reduces to the declared first-order color-conductivity equation

\[
 \boxed{\sigma E=D\times B+\zeta},
 \qquad
 \boxed{\langle\zeta(x,t)\otimes\zeta(x',t')\rangle
 =2\sigma T\,\delta(t-t')\,
 \boldsymbol\delta_{T^*\Sigma\otimes\operatorname{ad}P}(x,x')}.
\]

The bold kernel is the single global identity distribution on
\(T^*\Sigma\otimes\operatorname{ad}P\).  Symbols
\(\delta_{ij}\delta^{ab}\delta_\Sigma(x,x')\) may be used only for its
components in a declared local orthonormal bundle frame, never as a second
global delta factor.

The \(\ell=1\) pseudoinverse gives, at leading logarithmic order,

\[
 \boxed{\sigma_{\mathrm{LL}}={m_D^2\over3\gamma_{1,\mathrm{LL}}}}.
\]

In the Arnold--Son--Yaffe notation \(m_D^2=3m_{\rm pl}^2\), so their
\(m_{\rm pl}^2/\gamma_1\) coefficient is the same expression.  With
\(A_0=0\), \(E=-\dot A\); converting between their gradient-flow sign and the
displayed \(\sigma E=D\times B+\zeta\) convention also reverses the noise
symbol, without changing its covariance.

To prevent the historical namespace collision, define explicitly

\[
 \boxed{\gamma_{B98}:={4\pi m_D^2\over
 3C_Ag^2TL}
 =\sigma_{\mathrm{LL}}
 ={m_D^2\over3\gamma_{1,\mathrm{LL}}}},
\]

where \(\gamma_{B98}\) is Bödeker's 1998 conductivity coefficient and
\(\gamma_1\) is the distinct adjoint color-randomization eigenvalue.

For the explicitly declared pure-\(SU(2)\) matter content,

\[
 m_D^2={2\over3}g^2T^2,
 \qquad
 \boxed{\sigma_{\mathrm{LL}}={4\pi T\over9L}}.
\]

These are leading-log asymptotic identities, not exact all-orders equalities.
With \(\alpha:=g^2/(4\pi)\), the Arnold--Yaffe convention gives the
next-to-leading-logarithmic result

\[
 \sigma^{-1}={3C_A\alpha T\over m_D^2}
 \left[
  \log{m_D\over\gamma_{\rm LL}(\mu)}+3.0410\ldots
  +O(L^{-1})
 \right],
 \qquad
 \gamma_{\rm LL}(\mu)\simeq
 C_A\alpha T\log{m_D\over\mu},
 \qquad \mu\sim\gamma_1.
\]

The matching scale and constant belong to that stated convention and lie
beyond the Gate-708 computed leading-log coefficient.

Bödeker's earlier Maxwell equation still contains \(-\partial_tE\).  The
first-order SPDE used here is only the result after his scale reduction.  No
inertial square-root growth law is imported into Theory 3.

## 6. Compact and Wilson-sector declaration

The cited primary theories are derived for a flat, infinite, hot,
weakly-coupled plasma.  This gate makes the following conditional declaration
and nothing stronger:

1. \(TR\to\infty\) in the wedge of Section 2, so local hard and semihard
   matching is asymptotically flat;
2. the hard matching uses the trivial thermal holonomy and the pure active
   \(SU(2)_L\) content displayed above;
3. the flat spatial deltas are replaced by
   \(\delta_{\operatorname{ad}P}\) for Theory 2 and the identity distribution
   \(\boldsymbol\delta_{T^*\Sigma\otimes\operatorname{ad}P}\) for Theory 3;
4. \(R\gamma_1\gg1\), so the local collision length is small compared with
   the compact radius;
5. the scalar conductivity is declared unchanged at leading local order.

This is not a proof of exact finite-volume, \(T^*\)-deck-projected or
twisted-Wilson matching.  A broken or gapped Wilson sector can require a
matrix conductivity and a new Debye calculation.  The faithful matter
content of the full benchmark is not silently included in the pure-\(SU(2)\)
coefficient.

The frequency entering \(\omega\ll k\) is the overdamped frequency derived
below, not the bare barrier curvature \(\Omega_b\sim1/R\).

## 7. Horizontal reaction projection

Use the canonical connection \(A_{\rm can}=A/g\).  Let

\[
 e_i={\partial A_{{\rm can},i}\over\partial h}-D_i\epsilon_h
\]

be the Gauss-horizontal tangent to the Gate-706 sphaleron coordinate, with

\[
 D^\dagger e=0,
 \qquad
 (D^\dagger D)\epsilon_h
 =D^\dagger {\partial A_{\rm can}\over\partial h}.
\]

The inverse of \(D^\dagger D\) is taken only on the complement of its
stabilizer zero modes.  The trace and spatial-volume convention is exactly the
one used for Gate 706's homogeneous \(L^2\) metric.  Define

\[
 M_h=\int_\Sigma -2\operatorname{tr}(e_ie_i)
 ={\pi^2R\over4g^2},
\]

and, for a general matched conductivity operator,

\[
 \Gamma_h=\int_\Sigma -2\operatorname{tr}(e_i\,\sigma^{ij}e_j).
\]

Projecting the declared SPDE gives the conditional Galerkin/Mori equation

\[
 \boxed{\Gamma_h\dot h+V'(h)=\xi_h},
 \qquad
 \boxed{\langle\xi_h(t)\xi_h(t')\rangle
 =2T\Gamma_h\delta(t-t')}.
\]

For scalar \(\sigma\), \(\Gamma_h=\sigma M_h\).  With

\[
 V(h)=B(1-h^2)^2,
 \qquad V''(0)=-4B=-M_h\Omega_b^2,
\]

the local outgoing solution is

\[
 \boxed{\lambda_B={M_h\Omega_b^2\over\Gamma_h}}
\]

and hence

\[
 \boxed{\lambda_{B,\mathrm{LL}}={2\over\sigma_{\mathrm{LL}}R^2}
 ={9L\over2\pi TR^2}},
 \qquad
 \lambda_BR={9g^2L\over2\pi y}\longrightarrow0.
\]

Thus \(\lambda_B/k\to0\), establishing the \(\omega\ll k\) condition in the
balanced wedge.  The inertial root
\((\sqrt{\gamma^2+4\Omega_b^2}-\gamma)/2\) is not a Theory-3 result.

The same balanced witness gives the ordered hierarchy

\[
 T\gg m_D\gg\gamma_1\gg\mu_R\gg R^{-1}\gg\lambda_B,
\]

with \(m_DR\), \(TR\) and \(\sigma R\) divergent and
\(\lambda_B/\gamma_1=9g^2/y^2\to0\).  This is the local-flat, overdamped
control; it is not a finite-volume white-noise theorem.

For the deterministic projected equation,

\[
 {dH\over dt}=-\Gamma_h\dot h^2\le0,
\]

which fixes the dissipative sign paired with the covariance above.

Local adjoint white noise does not preserve the one-dimensional homogeneous
slice.  The displayed equation is a conditional horizontal projection, not
an exact autonomous reduction of the full SPDE.  An invariant-manifold or
Mori memory theorem would be additional work.

## 8. Wilsonian non-overlap and influence-functional rule

Let \(P_{\rm sys}\) contain exactly the Gate-706 reaction and five shape
modes, and let \(K_\perp\) be Gate 707's nonnegative physical transverse
frequency operator on the stable non-system complement
\((1-P_{\rm sys})\mathcal H\).  Define the asymptotic matching scale

\[
 \mu_R:=\sqrt{\gamma_1/R},
\]

with equality assigned to the upper spectral interval, and set

\[
 P_<=P_{\rm sys}
 +\mathbf1_{[0,\mu_R)}(K_\perp),
 \qquad
 P_>=\mathbf1_{[\mu_R,\infty)}(K_\perp).
\]

On the active reaction-plus-transverse sector these projectors satisfy

\[
 P_<+P_>=1,
 \qquad P_<P_>=0.
\]

Moreover,

\[
 \mu_RR=\sqrt{\gamma_1R}\longrightarrow\infty,
 \qquad
 {\mu_R\over\gamma_1}
 ={1\over\sqrt{\gamma_1R}}\longrightarrow0.
\]

Thus every fixed compact Gate-707 label is eventually retained, every
retained stable tower mode lies inside the Theory-3 locality range, and the
complete remaining label set is assigned once to \(P_>\).  The Gate-706
reaction and shape modes are retained once.  Any Gate-707 tower mode assigned
to \(P_>\) is represented through the matched influence functional and may
not also appear in an added Gate-707 memory kernel.  Conversely, a mode
retained explicitly in \(P_<\) is not absorbed into \(\sigma\).

The exhaustive \(P_>\) is a **bookkeeping projector**, not a claim that every
frequency above \(\mu_R\) lies in Theory 3.  It extends through collision,
Debye and hard scales and therefore requires a tiered microscopic influence
matching; only its eligible low-frequency part may be represented by the
local Bödeker conductivity.  The hard and semihard plasma modes already
integrated into \(\sigma\) are not a second copy of Gate 707's compact spatial
tower.

The static free-energy/determinant correction and the dissipative kernel
generated by \(P_>\) are matched outputs of the same influence functional.
It is forbidden to multiply the unchanged Gate-694 four-dimensional
determinant by \(\lambda_B\) without recomputing the dimensionally reduced
static factor.  AMY color-singlet kinetic distributions are matching inputs
for other transport sectors; they are not a second bath to add to the
adjoint Bödeker noise.

Ghosts, longitudinal gauge variables and retained-\(B\) auxiliaries remain BV
bookkeeping, not positive bath oscillators.

## 9. What the conditional result does and does not close

Gate 708 positively establishes, under its declaration:

- the exact asymptotic compatibility window \(2\pi/L\ll y\ll1\);
- failure of a conditionally declared smooth fixed-polylog \(g^4T\) singlet
  transport channel to broaden Gate 707, without classifying sharply resolved
  \(O(g^2T)\) occupation widths;
- the leading-log adjoint collision nullspace and \(\ell=1\) conductivity;
- a local-flat compact adjoint noise declaration with FDT;
- the horizontal friction/noise projection and the local first-order growth
  \(\lambda_B=2/(\sigma R^2)\).

It does not establish:

- a Lorentzian BV or Schwinger--Keldysh derivation of the bath;
- exact \(S^3/T^*\), faithful-matter or nontrivial-Wilson matching;
- closure of the one-coordinate stochastic equation under full noise;
- the matched three-dimensional static determinant and counterterms;
- the residual orbit/zero-mode normalization left open by Gate 705;
- a quasistationary basin, absorbing product state or recrossing plateau;
- a physical sphaleron rate, selected vacuum or irreversible programme exit.

## 10. Registered exits

- **EXIT A -- programme-derived stochastic rate:** a compact faithful
  Schwinger--Keldysh/BV matching constructs the disjoint influence functional,
  conductivity, static three-dimensional free energy/determinant, horizontal
  stochastic reduction, residual normalization, metastable state and
  recrossing plateau, yielding a regulator-independent rate.
- **EXIT C -- declared HTL/Bödeker color bath:** the source-matched pure-
  \(SU(2)\) leading-log bath, asymptotic compact declaration, non-overlap rule,
  FDT projection and local \(\lambda_B\) hold, while determinant, plateau,
  normalization and physical rate remain open.  This is the expected exit.
- **EXIT N -- singlet broadening no-go only:** the hierarchy obstruction holds,
  but no admissible color-bath declaration/projection is supplied.
- **EXIT O -- reduction or hierarchy obstruction:** the collision nullspace,
  asymptotic wedge, horizontal projection or non-overlap construction fails.
- **EXIT X -- integrity or scope failure:** a source, arithmetic, hash,
  payload, witness or hard-firewall check fails.

## 11. Hard kills

- **K1:** identify the gauge-singlet Gate-707 occupation line with the adjoint
  \(W\) distribution or assign it the color-randomization linewidth.
- **K2:** call \(\sigma\), \(\gamma_1\), and Bödeker's historical \(\gamma_B\)
  the same quantity.
- **K3:** invert \(\widehat C\) without removing its \(\ell=0\) kernel.
- **K4:** call \(m_D^2/(3\gamma_1)\) an exact all-orders conductivity.
- **K5:** use bare \(\Omega_b\) rather than the overdamped \(\lambda_B\) in
  the Theory-3 frequency hierarchy.
- **K6:** impose \(R^{-1}\ll g^2T\); this contradicts the high-barrier
  semisoft regime rather than proving it.
- **K7:** claim exact finite-\(R\), deck-projected or twisted-Wilson white noise
  from a flat-space primary source.
- **K8:** treat longitudinal noise, ghosts or BV auxiliaries as physical bath
  degrees of freedom.
- **K9:** add the full Gate-707 memory kernel to a conductivity that already
  integrated the same modes, or add AMY and Bödeker collision baths
  independently.
- **K10:** reuse the unchanged Gate-694 determinant with \(\lambda_B\) as a
  completed dissipative prefactor.
- **K11:** claim exact autonomous one-coordinate evolution under local adjoint
  noise.
- **K12:** import an inertial Kramers/Grote--Hynes root into the first-order
  Theory-3 SPDE.
- **K13:** claim Gate-705 normalization, a recrossing plateau, selected vacuum
  or physical rate is closed.
- **K14:** use Bödeker's equation retaining \(-\partial_tE\) as though it were
  already the overdamped first-order SPDE.
- **K15:** allow a witness JSON to auto-upgrade this frozen gate.

## 12. Executable certificate obligations

The standard-library executable must independently check at least:

1. collision freedom, unique markers and frozen dependency hashes/payloads;
2. \(B\), \(M_h\), \(\Omega_b^2\), \(y\) and \(\beta B\);
3. the general fixed-\(q\) smooth-singlet-linewidth limit, its conditional
   scope, the sharply resolved \(O(g^2T)\) caveat, and an exact negative
   control that incorrectly assigns the adjoint \(g^2TL\) eigenvalue;
4. the exact witness \(g_N=e^{-N},y_N=N^{-1/2}\) and every hierarchy ratio;
5. the pure-\(SU(2)\) \(m_D^2\), \(\gamma_1\), \(\sigma\) and their dimensions;
6. the angular kernel's \(\ell=0\) nullspace and \(\ell=1\) eigenvalue from exact
   moments, not assigned eigenvalues;
7. the constrained pseudoinverse and Theory-2 to Theory-3 conductivity;
8. the adjoint-versus-singlet representation distinction;
9. the compact adjoint identity-kernel declaration and a Wilson-sector
   mutation that forces rematching;
10. the off-stabilizer Gauss-horizontal projector, Gate-706 \(M_h\) convention,
    \(\Gamma_h\), dissipative sign and projected FDT;
11. \(\lambda_B=2/(\sigma R^2)\), \(\lambda_B/k\to0\), and rejection of the
    inertial square-root mutation;
12. the spectral scale \(\mu_R\), disjoint projectors \(P_<,P_>\), the
    complete Gate-707 label census and an overlap/equality mutation;
13. joint static/dissipative influence matching and rejection of unchanged
    Gate-694 determinant multiplication;
14. the absence of the compact SK/BV witness and every rate/normalization
    denial;
15. reachable A/C/N/O/X branches with live C derived from evidence;
16. an evidence-derived canonical payload, semantic mutations, exact hashes,
    tail and EOF.

Hard-coded expected values, prose-only source needles, finite samples called
all-parameter proofs, and payload booleans copied from expected EXIT C do not
count as computed evidence.

## 13. Primary-source and scope register

The evaluation must pin the following uses narrowly.

- D. Bödeker, arXiv:hep-ph/9801430v2: the leading-log conductivity coefficient
  (Eq. 38), scale reduction (Eqs. 44--45), overdamped first-order equation
  (Eq. 49), and noise normalization (Eq. 42).  Eq. 39 alone is not the
  first-order SPDE because it retains \(-\partial_0E\).
- P. Arnold, D. Son and L. Yaffe, arXiv:hep-ph/9810216, Eqs. (2.9a,b),
  (2.14)--(2.15) and (3.43)--(3.45): the adjoint Boltzmann--Langevin and
  ultrasoft stochastic effective theories.  These are hot weak-coupling
  flat-space results, not compact matching theorems.
- P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13) and
  (26)--(27): Theory-2/Theory-3 domains, collision kernel, FDT and the matched
  conductivity.  The paper explicitly identifies \(W\) as adjoint/color and
  excludes color-neutral distributions from this effective theory.
- P. Arnold, G. Moore and L. Yaffe, arXiv:hep-ph/0209353v3, Eq. (18),
  Eqs. (19), (23), and Sections I.2--I.3 items 9--10: color-singlet effective
  kinetic distributions and \(2\leftrightarrow2\),
  \(1\leftrightarrow2\) collision structure.  It is a matching/scope
  comparator, not an additive adjoint bath or a source of the projected
  sphaleron friction.  Its discussion following Eq. (1.9), including footnote
  13, also prevents a false inference: a sharply resolved hard-mode occupancy
  can have an \(O(g^2T)\) soft-scattering width, whereas the registered
  \(g^4T\) statement concerns smooth transport/large-angle moments after
  gain--loss cancellations.

None of these sources proves the faithful \(S^3/T^*\) Wilson-sector matching,
the horizontal one-coordinate closure, a BV/Schwinger--Keldysh influence
functional for this benchmark, or its physical rate.

## 14. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, declaration_status, active_bath_representation,
singlet_broadening_result, g, L, y, hierarchy_window, balanced_witness,
barrier_exponent, k_over_gamma, k_over_mD, dynamic_frequency_over_k,
collision_kernel, collision_l0, collision_l1, collision_inverse_scope,
matter_content, mD_squared_LL, gamma1_LL, sigma_LL, conductivity_accuracy,
compact_matching_status, spatial_noise_kernel, Wilson_holonomy_status,
horizontal_tangent, reaction_mass, projected_friction, projected_noise,
lambda_B, one_coordinate_closure, wilsonian_split, split_scale,
retained_projector, integrated_projector, overlap_allowed,
Gate707_memory_added, Gate694_determinant_reused,
matched_static_determinant, recrossing_plateau, physical_rate_derived,
Gate705_normalization_closed, S18_RESLINE_closed, S3_LOR_closed,
S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT C the proposed new row is
`S26-HTLBATH [COND/OPEN]` and all full-rate, normalization and selected-vacuum
fields remain false/open.  Payload construction must be driven by live
scientific predicates and must reject source-state mutations.

## 15. Canon consequence and next admissible gate

If EXIT C survives evaluation, the restricted canon consequence is:

> A declared pure-\(SU(2)_L\) high-temperature adjoint color plasma has a
> nonempty asymptotic window in which the compact sphaleron is rare while
> color relaxation is local.  Leading-log HTL/Bodeker matching then gives a
> conditional compact horizontal FDT projection and local first-order growth
> \(\lambda_B=2/(\sigma R^2)\).  This bath is distinct from, and may not be
> double-counted with, Gate 707's singlet pure-point kernel.  Exact compact
> faithful matching, the static dissipative determinant, residual
> normalization, recrossing plateau and physical rate remain open.

The next admissible positive gate must construct the faithful compact
Schwinger--Keldysh/BV matching: full matter-dependent Debye/conductivity data,
Wilson/deck projection, a common static-and-dissipative influence functional,
horizontal stochastic reduction, thermal counterterms and regulator
independence.  Only a later gate may ask for a normalized reactive-flux
plateau and rate.

Do not propagate canon in Gate 708's implementation turn.

## 16. Evaluation record

### 16.1 Frozen input and dependency adjudication

Evaluated 2026-08-23.  The registered prefix has SHA-256
`231ffdd327d52a113add732f817e3550cb61ce0a8f4fd2b3166305a314f60766`.
The executable reads and hashes upstream scripts but never imports or executes them.
Every declared upstream note and script is byte-pinned, and the unique
canonical payloads of Gates 701, 705, 706 and 707 are re-parsed with
duplicate-key rejection and re-serialized before their hashes are compared.
Gates 604, 690, 693 and 694 carry no canonical payload and are pinned by
bytes only.

Gate 604 supplies \(S^3_R/T^*\) and the faithful quotient geometry.  Gate 690
supplies the physical transverse versus longitudinal/ghost separation, so no
longitudinal or ghost variable is promoted to a bath oscillator.  Gates 693
and 694 fix the compact sphaleron, its barrier and the fixed-background
determinant scope; the Gate-694 determinant is not a dissipative prefactor.
Gate 701 supplies the homogeneous \(L^2\) metric and mode split.  Gate 705
leaves the continuum residual comparison normalization open; its payload
fields `continuum_physical_normalization_derived`,
`S18_RESLINE_scalar_closed`, `S3_LOR_closed`, `S5_BVOPEN_closed` and
`vacuum_selected` are read as false.  Gate 706 supplies the reaction
coordinate \(h\), the exact gauged mechanics, the
`{gauge_removed: 3, reaction: 1, shape: 5}` mode split and the scalar
barrier data `B=pi^2/(8*g_L^2*R)`, `M_h=pi^2*R/(4*g_L^2)`,
`Omega_b=sqrt(2)/R`, `omega_0=2/R`; its normalization, rate and vacuum
fields are read as false.  Gate 707 supplies the fixed-\(R\) transverse
force spectrum, its elastic zero line recorded as
`finite-temperature conserved-number line; not dissipation`, and the
no-Ohmic classification; its normalization, rate and vacuum fields are read
as false.  The exits H/N/N/N of Gates 701/705/706/707 are checked as payload
values, not assumed.

### 16.2 Exact scale algebra and the asymptotic wedge

All scale relations are computed as exact Laurent monomials over the formal
variables \(g,T,R,L,\pi\) with mass dimensions \((0,1,-1,0,0)\).  From the
Gate-706 barrier data the script derives

\[
 \Omega_b^2={4B\over M_h}={2\over R^2},
 \qquad
 y=g^2TR,
 \qquad
 \beta B={\pi^2\over8y},
\]

without substituting the registered results.  The balanced witness
\(g_N=e^{-N}\), \(L_N=N\), \(y_N=N^{-1/2}\) is represented in the exact
asymptotic class \(Ce^{aN}N^b\), whose limit is classified by the sign of
\(a\) and then of \(b\).  In that class the script proves
\(yL\to\infty\), \(y\to0\), \(\beta B\to\infty\), \(\gamma_1R\to\infty\),
\(g_3^2/k=y\to0\), \(k/m_D\to0\), \(k/T\to0\), \(k/\gamma_1\to0\),
\(TR\to\infty\), \(T/m_D\to\infty\), \(m_D/\gamma_1\to\infty\),
\(m_DR\to\infty\), \(\sigma R\to\infty\) and \(\lambda_B/\gamma_1\to0\).
This establishes the nonempty asymptotic window \(2\pi/L\ll y\ll1\) and the
semisoft ordering \(g^2T\ll k\ll\gamma_1\).  It is an exact witness for the
wedge, not a claim that every point of the wedge has been sampled.

### 16.3 Singlet-linewidth theorem and negative control

The conditionally declared smooth, gauge-invariant, color-singlet transport
channel with \(\Gamma_{\rm sing}/T=O(g^4L^q)\) gives, on the balanced
witness, \(\Gamma_{\rm sing}R=O(e^{-2N}N^{q-1/2})\).  The script represents
this as the fixed-logarithmic-power family \(Ce^{-2N}N^{q-1/2}\) and
classifies its limit as zero for every fixed integer \(q\) from the sign of
the exponential rate alone; a mutation that sets the exponential rate to zero
is reported as \(q\)-dependent, so the theorem rests on \(g^2\to0\) and not
on polylogarithmic bookkeeping.  The explicit specializations
\(q\in\{-7,-1,0,1,8,37\}\) are regressions, not the proof.

The negative control assigns the adjoint color-randomization scaling
\(g^2TL\) to the same line: then \(\Gamma R=yL/(2\pi)\to\infty\), which
would wrongly broaden the compact spacing.  The script requires this
mutation to reverse the conclusion, and reads Gate 707's zero atom as a
gauge singlet conserved-number line rather than dissipation.  No statement
is made about a sharply resolved hard-mode occupation width, which can relax
on the \(O(g^2T)\) soft-scattering scale.

### 16.4 Collision kernel, constrained pseudoinverse and pure-\(SU(2)\) coefficients

The normalized angular moments of the leading-log kernel are computed
exactly: with \(u=v\cdot v'\),

\[
 {4\over\pi}\Big\langle{u^{2n}\over\sqrt{1-u^2}}\Big\rangle_v
 =2\,{\binom{2n}{n}\over4^n},
\]

so the constant function has kernel moment one and the \(\ell=0\)
eigenvalue of \(\widehat C\) is exactly zero, while odd moments vanish and
the \(\ell=1\) eigenvalue is exactly \(\gamma_1\).  The inverse is taken as
the Moore--Penrose pseudoinverse on \(\langle W\rangle_v=0\): the diagonal
model \(\operatorname{diag}(0,1,1,1)\gamma_1\) has pseudoinverse
\(\operatorname{diag}(0,1,1,1)/\gamma_1\), both products reproduce the
constrained projector, and the zero eigenvalue proves that an unconstrained
inverse is singular.  The Theory-3 coefficient follows from the exact
\(\ell=1\) current moment \(\langle v_iv_j\rangle_v=\delta_{ij}/3\), giving
\(\sigma=m_D^2/(3\gamma_1)\), which equals the Arnold--Son--Yaffe form
\(m_{\rm pl}^2/\gamma_1\) with \(m_D^2=3m_{\rm pl}^2\).

For \(C_A=2\) and the declared pure active \(SU(2)_L\) content the exact
monomial algebra gives

\[
 m_D^2={2\over3}g^2T^2,
 \qquad
 \gamma_1={g^2TL\over2\pi},
 \qquad
 \sigma={4\pi T\over9L},
\]

with \(m_D^2\) of mass dimension two, \(\gamma_1\) and \(\sigma\) of mass
dimension one, and \(\gamma_{B98}=4\pi m_D^2/(3C_Ag^2TL)=\sigma\ne\gamma_1\).
These are leading-log asymptotic identities; the next-to-leading-log
constant and matching scale are not computed.

### 16.5 Representation distinction and the compact declaration

The adjoint generators \((t^a)_{bc}=\epsilon_{abc}\) have quadratic Casimir
\(2\cdot\mathbf1_3\) and the singlet has Casimir zero, so the adjoint
\(W\) of Theory 2 and Gate 707's gauge-singlet occupation line are
inequivalent \(SU(2)\) representations and must not be identified.  The
compact declaration is typed as geometry \(S^3_R/T^*\), Theory-2 kernel
\(\delta_{\operatorname{ad}P}\) (fibre dimension three), Theory-3 kernel
\(\boldsymbol\delta_{T^*\Sigma\otimes\operatorname{ad}P}\) (fibre dimension
nine), trivial hard holonomy, pure active \(SU(2)_L\) content, scalar
conductivity, conditional leading-local leading-log accuracy and no exact
finite-volume claim.  A broken or gapped Wilson sector mutation and a
mutation writing the Theory-3 kernel as three global delta factors are both
rejected, so either forces rematching rather than silently reusing the
scalar \(\sigma\).

### 16.6 Horizontal projection, FDT, first-order growth and inertial rejection

In an exact finite Gram model the raw tangent \((1,1,0)\) and gauge
direction \((1,0,0)\) give \(D^\dagger D=1\), \(\epsilon_h=1\) and the
Gauss-horizontal tangent \(e=(0,1,0)\) with \(D^\dagger e=0\); the zero-norm
stabilizer direction is excluded from the inversion and the horizontal
projector is idempotent.  With the Gate-706 Gram convention
\(M_h=\pi^2R/(4g^2)\), the scalar conductivity gives \(\Gamma_h=\sigma M_h\)
of mass dimension zero.  Contracting the typed nine-dimensional
vector-adjoint identity with the normalized tangent gives the projected
noise covariance \(2T\Gamma_h\) of mass dimension one; the \(E=-\dot A\)
sign bridge squares to one and leaves the covariance unchanged, and the
deterministic balance \(dH/dt=-\Gamma_h\dot h^2\le0\) fixes the dissipative
sign.  The first-order outgoing law is

\[
 \lambda_B={2\over\sigma R^2}={9L\over2\pi TR^2},
\]

with \(\lambda_BR=9g^2L/(2\pi y)\to0\) and
\(\lambda_B/\gamma_1=9g^2/y^2\to0\); hence \(\lambda_B/k\to0\), and the
Theory-3 condition \(\omega\ll k\) is met by the overdamped frequency, not
by the bare \(\Omega_b\).  An exact test point
\((m,\gamma,\kappa)=(1,3,4)\) separates the inertial square-root root
\((\sqrt{25}-3)/2=1\) from the first-order root \(4/3\); the inertial
residual does not vanish in the first-order balance, so the square-root
mutation is rejected.  Local adjoint noise does not preserve the
one-dimensional slice: the projected equation is a conditional
Galerkin/Mori projection, not an exact autonomous reduction.

### 16.7 Wilsonian split, label census and influence rule

The split scale is \(\mu_R=\sqrt{\gamma_1/R}\), with
\(\mu_RR=\sqrt{\gamma_1R}\to\infty\) and \(\mu_R/\gamma_1\to0\).  On the
stable non-system complement \((1-P_{\rm sys})\mathcal H\) the projectors
\(P_<=P_{\rm sys}+\mathbf1_{[0,\mu_R)}(K_\perp)\) and
\(P_>=\mathbf1_{[\mu_R,\infty)}(K_\perp)\) are idempotent, orthogonal and
sum to the identity; the half-open convention assigns spectral equality to
\(P_>\), and a mutation that double-counts the system block is not a
projector.  The complete Gate-707 label census is rederived from the closed
residue formula \(m_0(12a+r)=a+(1,0,0,1,1,0)_r\), whose affine recurrence is
checked on one representative per residue class, and from the five
\(\sigma\) Gauss coefficients \((1,1,2,1,1)\); the low census
\((1,0):(-2,1,0,1)\), \((2,1):(2,3,3,0)\), \((3,2):(10,5,0,5)\),
\((5,-2):(26,3,0,3)\) and a shell regression to \(n=240\) confirm it.  Every
fixed compact label is eventually retained, and the full ordering
\(T\gg m_D\gg\gamma_1\gg\mu_R\gg R^{-1}\gg\lambda_B\) holds on the witness.

The static determinant correction and the dissipative kernel are outputs of
the same influence functional.  The unchanged Gate-694 determinant is not
multiplied by \(\lambda_B\), the Gate-707 memory kernel is not added to a
conductivity that already integrated those modes, and no AMY singlet bath is
added to the adjoint noise; each of these mutations is rejected.  The
exhaustive \(P_>\) is a bookkeeping projector whose Theory-3 representation
is restricted to its eligible low-frequency tier.

### 16.8 Source firewall, scope denials and exit

D. Bödeker, arXiv:hep-ph/9801430v2, is used for the leading-log conductivity
coefficient, Eq. (38), the scale reduction, Eqs. (44)--(45), the noise
normalization, Eq. (42), and the overdamped first-order equation, Eq. (49);
Eq. (39) retains \(-\partial_0E\) and is not the first-order SPDE.
P. Arnold, D. Son and L. Yaffe, arXiv:hep-ph/9810216, Eqs. (2.9a,b),
(2.14)--(2.15) and (3.43)--(3.45), supply the adjoint Boltzmann--Langevin and
ultrasoft stochastic theories as hot weak-coupling flat-space results.
P. Arnold and L. Yaffe, arXiv:hep-ph/9912305, Eqs. (4)--(13) and (26)--(27),
supply the Theory-2/Theory-3 domains, collision kernel, FDT and matched
conductivity for an adjoint color distribution.  P. Arnold, G. Moore and
L. Yaffe, arXiv:hep-ph/0209353v3, Eq. (18), Eqs. (19), (23), and
Sections I.2--I.3 items 9--10, are a color-singlet kinetic comparator and the
source of the sharply-resolved-width caveat; they are not an additive bath.
None of these sources proves faithful \(S^3/T^*\) Wilson-sector matching,
horizontal one-coordinate closure, a BV/Schwinger--Keldysh influence
functional for this benchmark or its physical rate.

The forbidden `canon/compact_sphaleron_sk_bath_witness.json` is absent.  All
upstream normalization, rate and vacuum fields remain false, and the payload
keeps the matched static determinant, recrossing plateau, Gate-705
normalization, `S18-RESLINE`, `S3-LOR`, full `S5-BVOPEN`, selected vacuum
and physical rate open.  The A/C/N/O/X branches are all reachable from the
evidence state machine, the live verdict is derived from computed science and
open-rate evidence, and payload, source-state, formula and hash mutations
each regenerate a different valid payload or are rejected.  The truthful
result is therefore

> **EXIT C -- DECLARED HTL/BODEKER COLOR BATH; CONDITIONAL COMPACT PROJECTION, RATE OPEN.**

The proposed canon consequence is the new row `S26-HTLBATH [COND/OPEN]`;
this evaluation does not propagate it.  A later propagation turn may name
that row in a canon or ledger file only while quoting the common semantic ID
recorded below; the certificate re-scans `canon/` and `ledger/` and fails on
any unattributed occurrence.

### 16.9 Canonical payload

```json
{"B_formula":"pi^2/(8*g^2*R)","Gate694_determinant_reused":false,"Gate705_normalization_closed":false,"Gate707_memory_added":false,"L":"log(1/g)","Omega_b_squared":"2/R^2","S18_RESLINE_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"Wilson_holonomy_status":"trivial hard holonomy declared; broken/gapped sectors require rematching","active_bath_representation":"adjoint SU(2)_L color W; distinct from Gate-707 singlet occupation","balanced_witness":"g_N=exp(-1*N), L_N=N, y_N=N^-1/2","barrier_exponent":"pi^2/(8*g^2*T*R) -> infinity","bath_declaration_live":true,"collision_derived":true,"collision_inverse_scope":"Moore-Penrose inverse on <W>_v=0 only","collision_kernel":"gamma1[delta_S2-(4/pi)u^2/sqrt(1-u^2)]","collision_l0":"0","collision_l1":"1*gamma1","compact_declaration_valid":true,"compact_matching_status":"conditional local-flat declaration; not exact finite-R/deck/Wilson matching","conductivity_accuracy":"leading-log asymptotic; NLL constant/scale not computed","conductivity_derived":true,"declaration_status":"declared hot weakly-coupled pure-SU2 trivial-hard-holonomy plasma","derived_facts_sha256":"4b697dbac4715d11438dda376a6c1d4baeb0441cff8d7906f070af9f8577ae31","dynamic_frequency_over_k":"9*L/(2*pi*T*R) -> zero","exit":"C","g":"g_L with 0<g<exp(-1)","gamma1_LL":"g^2*T*L/(2*pi)","gate":708,"hierarchy_window":"2*pi/L << y << 1","horizontal_projection_valid":true,"horizontal_tangent":"e_i=partial_h A_can,i-D_i epsilon_h","influence_rule_valid":true,"integrated_projector":"1_[mu_R,infinity)(K_perp on (1-P_sys)H)","integrated_sector_scope":"multiscale influence; Theory3 only on its eligible low-frequency tier","k_over_gamma":"2*pi/(g^2*T*R*L) -> zero","k_over_mD":"sqrt(3/(2*g^2*T^2*R^2)) -> zero","lambda_B":"9*L/(2*pi*T*R^2)","mD_squared_LL":"2*g^2*T^2/3","matched_static_determinant":false,"matter_content":"pure active SU(2)_L, C_A=2","new_row":"S26-HTLBATH [COND/OPEN]","nonoverlap_valid":true,"one_coordinate_closure":"open: conditional Galerkin/Mori projection only","overlap_allowed":false,"physical_rate_derived":false,"programme_bath_derived":false,"projected_friction":"pi^3*T*R/(9*g^2*L)","projected_noise":"2*pi^3*T^2*R/(9*g^2*L)","rate_inputs_complete":false,"rate_scope_denials_live":true,"reaction_mass":"pi^2*R/(4*g^2)","recrossing_plateau":false,"representations_distinct":true,"retained_projector":"P_sys + 1_[0,mu_R)(K_perp on (1-P_sys)H)","scope":"conditional compact horizontal HTL/Bodeker color bath boundary","selected_vacuum":false,"sigma_LL":"4*pi*T/(9*L)","singlet_broadening_result":"conditional smooth gauge-invariant singlet transport: exp(-2*N)*N^(q-1/2) -> zero for fixed q; sharply resolved O(g^2*T) hard-mode widths excluded","singlet_no_go":true,"source_rate_denials":true,"spatial_noise_kernel":"identity(T*Sigma tensor adP); Theory-2 uses identity(adP)","split_scale":"sqrt(g^2*T*L/(2*pi*R)), equality assigned to P_>","wedge_nonempty":true,"wilsonian_split":"m0 residues={\"0\":1,\"2\":0,\"4\":0,\"6\":1,\"8\":1,\"10\":0}; sigma coefficients={\"-2\":1,\"-1\":1,\"0\":2,\"1\":1,\"2\":1}; complete stable non-system labels assigned once","y":"g^2*T*R"}
```

### 16.10 Certificate record

- registration-prefix SHA-256: `231ffdd327d52a113add732f817e3550cb61ce0a8f4fd2b3166305a314f60766`;
- evaluation-proof SHA-256: `4124478d4c4dae10f40c3fd6bf1ecf8f2e07a7256ec05c1421cfd2a3a542a000`;
- script SHA-256: `d040a4a870d65c6bbf8e4ca5bbe3dac1413e9ddac953f4c25dd2cc13cd7c4762`;
- payload SHA-256: `ebe353453e9360aad0c8dff1ee3a3eb6c96003ec4465e3b0adf53e1d228fbaba`;
- common semantic ID: `sc708-ebe353453e9360aad0c8`;
- certificate totals: **32/32 computed/static + 15/15 sourced/written assertions**;
- final registered verdict:
  **EXIT C -- DECLARED HTL/BODEKER COLOR BATH; CONDITIONAL COMPACT PROJECTION, RATE OPEN**.
