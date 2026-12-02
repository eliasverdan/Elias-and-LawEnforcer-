# Gate 761B common relative heat regulator and Higgs-UV audit

Date: 2026-09-01  
Status: **noncanonical conditional structural theorem; free-flat `K=0` fixed-angle continuum radial endpoints supplied, four certified integrate-first meshes fail, residual/non-Abelian promotion open**  
Canonical/frozen files changed: none  
Decision code: `761B-LOCAL-HEAT-COEFFICIENTS-WILSON-BLIND-CONDITIONAL__FREE-FLAT-FIXED-ANGLE-RADIAL-ENDPOINTS-PASS__FOUR-CERTIFIED-MESHES-INTEGRATE-FIRST-FAIL__RESIDUAL-NONABELIAN-OPEN`

## 1. Hard result

There is a precise common-regulator route that does not add a Higgs mass
counterterm or a fitted cap factor.

Assume that the complete Route-H gauge/BFV operator and the charged and
neutral fermion operators have been given:

1. local gauge-covariant bulk and vertex domains;
2. one fixed-rank, gapped stability chamber;
3. coherent Wilson transport of every trace map, projector, action form and
   boundary measure; and
4. a common proper-time cutoff with the same zero-mode priming at `theta` and
   at zero.

Then every local short-time coefficient is independent of the flat Wilson
angle.  Consequently all power and logarithmic ultraviolet terms cancel in
the relative functional `V(theta)-V(0)`.  The remaining Wilson dependence is
nonlocal.  In particular, the regulator cannot generate a divergent local
operator

\[
 w^n A_5^2\qquad(n>0)                                      \tag{1}
\]

or a local `w^2 H^dagger H` counterterm.  This statement by itself does not
exclude a finite Wilson-dependent threshold whose large-`w` asymptotics grows
like a positive power of `w`; excluding that possibility requires the
separate uniform-decoupling target stated in Section 5.

This is a conditional theorem about the regulator once the full domains
exist.  The later
`GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_AUDIT.md` constructs the
full free flat gauge quartet in one representation-resolved finite action
regulator and verifies its common-cutoff Hodge/Ward pairing.  The subsequent
`GATE761B_FLAT_BFV_CONTINUUM_LIMIT_AUDIT.md` proves the mesh-independent
physical-`Q` transverse and reduced-coexact operator limits and convergence
of the complete free-flat `K=0` gauge/BFV heat integrand on every compact
positive-proper-time interval, uniformly in `q>=0`.  The later
`GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_AND_UV_ORDER_AUDIT.md` gives the exact
finite endpoint Schur/Forman identity, proves the relative-determinant limit
at every fixed `q>0` in all three free sectors for one displayed generic pair
(with pairwise extension while endpoint ranks and residual treatment stay
fixed), and proves an integrable polynomial-times-`exp(-2qL_H)` tail for the
resulting continuum determinant.  It also finds a regulator-order
obstruction on every certified mesh `N=1,2,4,8`: a nonzero
`a_(1,h)/q^2` Wilson term makes each unbounded four-momentum integral diverge.
No all-finite-`N` theorem is claimed.  The free-flat result is therefore a
controlled **continuum-first ultraviolet-tail candidate**, not a license for
the complete Wilson integral or for integrating the finite mesh.  The low-
momentum Gaussian endpoint is subsequently shown to be integrable as well:
same-nullity pairs are bounded and enhanced/generic pairs have only a
`+/-9 log q` threshold.  That does not supply the residual BV/Haar scalar,
joint angle uniformity, the non-Abelian Ward identity, neutral global gap or
Pfaffian phase.

| target | verdict |
|---|---|
| one common relative proper-time prescription | **DEFINED** |
| equality of local heat coefficients at `theta` and zero | **PASS under coherent local unitary transport** |
| divergent local positive-power-`w` Wilson-Higgs counterterm | **EXCLUDED under the theorem hypotheses** |
| finite nonlocal positive-power-`w` Wilson curvature | **EXCLUDED by the later uniform-response theorem under H1--H6; current one-point Card does not verify those hypotheses** |
| running of allowed bulk, tangential and `F_(mu5)` kinetic terms | **ALLOWED** |
| finite nonlocal Wilson potential | **ALLOWED and not forced to vanish** |
| full mixed-order Wentzell/BFV determinant | **FREE-FLAT `K=0` PAIRWISE CONTINUUM LIMIT PASS AT FIXED `q>0`; COMPLETE INTEGRAL AND NON-ABELIAN/RESIDUAL PROMOTION OPEN** |
| uniform `q` control | **CONTINUUM LARGE-`q` TAIL PASS FOR THE DISPLAYED GENERIC PAIR; INTEGRATE-FIRST FAILS ON `N=1,2,4,8`; ALL-`N` CLAIM OPEN** |
| fixed-angle `q->0` radial density | **PASS: bounded within one nullity type and only `+/-9 log q` across the enhancement threshold; joint `(q,theta)` uniformity open** |
| Pfaffian eta phase | **SEPARATE GLOBAL PROBLEM: abstract even-crossing pairing is conditional; the physical relative mod-two index and eta/CS character remain uncomputed** |

## 2. One regulator for all determinant magnitudes

For every positive realified bosonic block use

\[
 \log\Det'_{\rm rel}{\mathbb L}
 =-\lim_{\epsilon\downarrow0}
 \int_\epsilon^\infty{dt\over t}
 \left[
  \operatorname{Tr}'e^{-t\mathbb L_\theta}
  -\operatorname{Tr}'e^{-t\mathbb L_0}
 \right].                                                   \tag{2}
\]

For a charged Dirac magnitude use the same cutoff on `D^dagger D`, with its
standard one-half power.  For a Majorana magnitude, the power of the doubled
positive operator must be the one obtained from the declared Nambu/Real
doubling and Pfaffian convention; it is not an independently selectable
weight.  The Pfaffian phase is not manufactured from (2).  It is supplied, if
possible, by one continuously transported orientation and the reduced eta
invariant.  The already certified fermion multiplicity ledger must be applied
after this convention is fixed.

The action-derived finite-lattice theorem in
`GATE761B_ACTION_DERIVED_Q_CAP_GAUSSIAN_AUDIT.md` fixes the bosonic physical-
`Q` cap in this logic.  It removes any freedom to multiply a sector by a
Wilson-dependent cap normalization.  Absolute measure constants may differ
between statistics, but they are angle independent and cancel before the
sectors are summed.

Zero modes must be primed by one residual-BV prescription.  Deleting a zero
at one angle and retaining it at another is not the relative determinant (2).
The later q=0 ledger now fixes the ranks: `(h0,h1)=(9,1)` generically and
`(12,4)` on the enhancement strata, with constant index eight and orbit
Jacobian shape `C|sin(theta)|^3`.  What remains is the scalar stratified
pushforward relating the continuum field measure, faithful stabilizer Haar
measure and Higgs collective coordinates.

## 3. Why the local ultraviolet terms cannot see the Wilson line

The Wilson background has vanishing local field strength.  On every small
bulk or vertex neighbourhood it can be gauged away.  In the gauge where the
angle is stored in boundary data, coherent transport has the form

\[
 j_\theta=R_\theta j_0,
 \qquad
 Z_\theta=R_\theta Z_0R_\theta^\dagger,
 \qquad
 K_\theta=K_0,                                               \tag{3}
\]

with the contragredient action on conormals and the analogous transformations
for ghosts and fermions.  Therefore every local heat invariant is either
unchanged or related to its zero-angle value by a trace of a unitary
conjugation.  Its trace is identical.

Equivalently, a short-time path that stays in one local chart cannot measure a
holonomy.  Wilson dependence first appears in paths that propagate between
distinct boundary charts and hence have positive geometric length.  When the
completed operator admits the standard off-diagonal Gaussian heat-kernel
bound, the relative trace obeys for small `t`

\[
 \left|\operatorname{Tr}'e^{-t\mathbb L_\theta}
       -\operatorname{Tr}'e^{-t\mathbb L_0}\right|
 \le C_Nt^N
 \quad\hbox{for every fixed }N,                              \tag{4}
\]

and in the constant-coefficient interval charts it is exponentially bounded
by `C t^{-a} exp[-d^2/(c t)]`, where `d>0` is the shortest Wilson-sensitive
closed propagation length.  Either form makes the lower endpoint of (2)
finite.

Equation (4) is not asserted here for the still-undefined full mixed-order
BFV operator.  It is the exact estimate that its heat construction must
prove.  In the free-flat `K=0` sector the later endpoint-transfer theorem
supplies the equivalent determinant-space statement directly: after taking
the fifth-direction continuum limit at fixed `q`, Wilson dependence is
bounded by a polynomial times `exp(-2qL_H)`.  This closes the ultraviolet end
of that iterated continuum determinant, but not its non-Abelian promotion.

## 4. What may still run

Wilson blindness of the local divergent part does not freeze the whole EFT.
The following local operators are allowed and generally run:

- the six bulk gauge kinetic coefficients;
- tangential boundary gauge kinetics;
- the action forms in `F_(mu5) N_perp F^(mu5)` and their derived conormal
  shears;
- boundary fermion kinetic matrices;
- Dirac bridges and the allowed Majorana matrix; and
- higher-derivative gauge-covariant operators in the declared truncation.

These terms can change the canonical Higgs residue and the finite Wilson
potential.  They cannot create (1), because an undifferentiated local `A_5`
is not invariant under the remnant boundary shift.  Thus the zero beta ideal
for a local positive-power-`w` Higgs mass and the nonzero beta functions of
the allowed kinetic ledger are compatible statements.

The minimal outer/Real `E6` corner no longer derives the allowed Majorana
item in this ledger.  Its order-four relaxation reaches the faithful
Standard-Model group but gives a self-conjugate mirror/wrong `27` spectrum;
its neutral carrier permits a contact without forcing a nonzero value or
scale, and its raw family phases are basis-removable.  Any UV derivation must
therefore use a genuinely different chiral index/exact-SM embedding.
Otherwise the Majorana matrix remains matched EFT data, or the theory takes
the Dirac branch.  None of these provenance choices changes the conditional
local heat theorem.

## 5. Relation to high-scale sequestering

The short high-scale edge has no Wilson-Higgs zero mode and no field spanning
both edge interiors.  A divergent loop supported wholly on that edge is
therefore local and angle blind; it cancels in (2).  To depend on the Wilson
angle, a contribution must enter the long carrier through the junction and
complete a nonlocal propagation.

That proves the local part of insulation, but positivity of the DtN/Wentzell
response alone does not prove the required large-`w` statement for the finite
determinant.  The later
`GATE761B_UNIFORM_HIGH_SCALE_RESPONSE_DECOUPLING_AUDIT.md` now supplies the
mathematical theorem.  For the complete response it assumes angle-blind
passivity, a quantitative low-momentum limiting response, a nonzero long
Wilson-sensitive propagation length, coherent caps/zero modes and a uniform
positive canonical Higgs residue.  Under those independently testable
hypotheses it proves

\[
 \sup_\theta |V_w(\theta)-V_\infty(\theta)|\longrightarrow0
 \quad (w\longrightarrow\infty),                            \tag{5}
\]

with `V_infty=O(L^{-4})`, or a stronger decaying bound.  It must also show
that the canonically normalized Higgs residue has no compensating positive
power of `w`.  A useful proof must be uniform in momentum: low momentum sees
the limiting junction condition, while momenta of order `w` or larger must
pay the nonzero propagation length needed to measure the Wilson holonomy.
The theorem performs the required low/high-momentum split and proves the
integral-interchange and differentiated curvature bounds.  It also shows
exactly how a `W`-scaling bridge, a moving pole, an indefinite full Schur
response or a collapsing Higgs residue would invalidate the firewall.

The present synthetic Card does **not** yet pass that theorem.  The later
`GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json` supplies one predeclared
candidate continuation of the one-point Card and states the coefficient
powers as the short edge shrinks.  Those powers are regularity assumptions,
not parent-derived consequences of support, and the Card's fixed cutoff does
not control the formal `W -> infinity` limit.  The successor still lacks the
complete BFV response and coherent priming.  The later Wilson-Higgs residue
audit does prove the uniform classical physical-Schur input
`zeta_H^tree>=2`; it does not prove the fully renormalized BRST-invariant H6
bound.  Thus a finite `w^2` curvature is excluded for the theorem's class,
but not yet for the current candidate family.

This is the structural insulation mechanism sought by the programme:

\[
 \boxed{\text{high-scale local divergences renormalize the response, not a
 local Wilson-Higgs mass}.}                                 \tag{6}
\]

It remains conditional on the complete Ward-preserving regulator.  A finite
collar or a new transporter spanning the two interiors would change the local
category and invalidate the proof until separately audited.

## 6. Exact remaining obligations

To promote this theorem to the Wilson-potential engine, the programme still
must:

1. make the regulator order explicit: either complete the free-flat
   continuum-first prescription by adjoining the still-missing residual
   scalar and joint-angle control to the now-proved low- and high-momentum
   radial tails and promote the whole object to the non-Abelian background
   with its Ward identity, or supply a common
   four- and five-dimensional covariant regulator/subtraction that converges
   to the same answer; the finite fifth-direction mesh alone may not be
   integrated over unbounded four-momentum;
2. use the now-certified no-fit standard-trace sidecar consistently in every
   gauge block, while retaining the honest statement that its cross-factor
   trace normalization is a successor convention rather than a parent
   derivation;
3. promote the now-certified q=0 ranks, positive-spectrum pairing and
   retained-`B` cancellation to one stratified residual-BV orbit measure
   through the three-ghost/three-Higgs stabilizer jump;
4. test the now-serialized no-fit candidate `large_W_family` against H1--H6
   of the uniform response-decoupling theorem for every complete gauge and
   fermion block, including the canonical Higgs kinetic Schur complement and
   a regulator valid along the trajectory;
5. retain the now-complete punctured neutral strip `0<=q<=0.03`, complete
   bridge `8<=q<=11` and uniform `q>=11` tail.  The pole-free native third
   chart certifies 3,520 of the former 33,766 compact residual cells, giving
   compact coverage `0.9940099716186522` (`99.40099716186522%`).  Close the
   remaining 30,246 cells, of area `0.005990028381347573`
   (`0.5990028381347573%`), in the same nine q-strips inside `0.03<=q<=8`;
   the fourth strip now starts at `q=4.6026318359375`.  These cells are unknown,
   not zero evidence.  The exact bounded `48 x 48` projective BFV/Forman
   characteristic now removes transfer grading before cap assembly and
   preserves the native zero set.  Its bounded pilot certifies selected
   parents in strips 1--5 but leaves selected parents in strips 6--9 open; it
   did not run the official atlas and changes none of the preceding numbers.
   The selected fixed `46+2` and `44+4` Schur charts do not descend as ordinary
   matrices in `u=sin^2(theta/2)` on strip 6 because they carry signed
   transition data and a chart pole at `u=0`.  This does not obstruct their
   determinant or a projective/twisted descent.  Next prove reflection and
   `2 pi` symmetry and finite even trigonometric degree for the exact scalar
   `det Khat`, then certify its polynomial in `cos(theta)` through overlapping
   regular Schur charts; retain a transition-covariant twisted two-mode proof
   as the alternative.  Do not run a brute full atlas or use an ordinary
   fixed-chart `u` matrix.  Separately finish the Minkowski residue
   classification;
   and
6. extend the now-explicit flat/liftable `2 pi` closing map to the complete
   doubled topology-general graph domain and evaluate the five-/six-
   dimensional eta/Pfaffian transport with its regulator and corner data.
   The abstract real/complex/quaternionic pairing lemma is conditional on
   full operator/domain/closing/face/regulator equivariance.  Because the
   neutral census has both `s(L)=1` and `s(N^c)=0`, it does not license a
   physical nontrivial-`Z3` excision.  The exact relation is
   `w1(Pf)=ind2(relative)`; that relative index, the corner/taming terms and
   the regulator eta/CS character remain uncomputed.  The localized
   continuous anomaly stays zero at its already-certified fixed-face scope,
   which does not supply the missing orientation.

Only after those steps may the preregistered potential be integrated.  This
audit changes no Card coefficient and uses no observed Higgs or electroweak
datum.
