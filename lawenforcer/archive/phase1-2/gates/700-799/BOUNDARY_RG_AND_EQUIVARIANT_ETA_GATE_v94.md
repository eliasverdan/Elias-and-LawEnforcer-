# Gate 755: boundary RG ideals and equivariant quotient-eta audit (v94)

**Date:** 2026-08-28  
**Certificate:** `scripts/755_boundary_rg_and_equivariant_eta.py`  
**Workplan:** `workplans/DOMAIN_ACTIVATION_LOCALITY_RG_GATES752_755_WORKPLAN.md`  
**Dependency:** Gate 751, `sc751-747e8379d52ff78b89c9`  
**Status:** **EXIT O / 755-DOMAIN -- TWO EXACT RG ZERO IDEALS SURVIVE, BUT THE COMPLETE BOUNDARY BETA SYSTEM AND EQUIVARIANT QUOTIENT ETA PHASE ARE NOT DEFINED UNTIL THE PHYSICAL DOMAIN AND MEDIATOR CONTENT ARE DERIVED**

## 1. Executive result

The fourth requested derivation splits into a positive structural theorem and a hard
domain-of-definition obstruction.

Two zero sets are exact, conditional on the declared local five-dimensional gauge theory
and its anomaly-free regulator:

1. the coefficient of every **local undifferentiated Wilson-Higgs potential** is zero and
   has zero beta function, because such a term is not in the local BRST/Ward cohomology;
2. every **particle-triality-charged baryon operator** has zero coefficient and zero beta
   function, because the finite `Z3_PA` character of the frozen Gate-750 spectrum is
   trivial endpoint by endpoint.

These are not tuned boundary conditions.  They are invariant ideals of the RG vector
field.  They remain true at every scale at which the same field content, local domain and
Ward-preserving regulator apply.

The neutral defect mass is different.  `Delta^dagger Delta` is allowed by every surviving
symmetry, so

\[
 \mu\frac{d m_\Delta^2}{d\mu}
 =\gamma_\Delta m_\Delta^2+S_\Delta(g_5,L^{-1},M_a,\lambda_b,\ldots).
\]

There is no Ward identity requiring the additive source `S_Delta` to vanish or fixing its
sign.  Therefore `m_Delta^2=0`, still less `m_Delta^2<0`, is not an RG theorem.  Gate 755
cannot manufacture Gate 753 activation from symmetry.

The endpoint anomaly arithmetic also remains clean, but a **full equivariant quotient eta
number cannot presently be computed**.  An eta invariant is a function of an actual
operator on an actual global domain.  V94 has not supplied the physical five-manifold,
the non-liftable quotient-bundle sectors, the automorphism lift on those sectors, the
self-adjoint boundary projector or the regulator mass signs.  Hence the missing phase is
not an unevaluated integral with known inputs; its argument has not yet been defined.

## 2. The independent coefficient ledger

The following is the minimal ledger needed even before irrelevant operators are added.
It deliberately distinguishes mandatory local coordinates from finite nonlocal
functionals.

| sector | independent coordinates at minimum | symmetry status | RG consequence |
|---|---|---|---|
| bulk gauge/fermion action | `g5`, bulk kinetic normalizations, allowed bulk masses and any flavour/mixing tensors | neutral and allowed | five-dimensional EFT requires an infinite higher-dimensional tower unless a UV spectral action fixes it |
| UV boundary gauge action | `z3,z1,zL,zR` for the four unbroken simple/abelian factors | neutral and allowed | additively generated boundary counterterms |
| projected defect scalar | `Z_Delta,m_Delta^2,lambda_Delta` | neutral and allowed | zero/sign of `m_Delta^2` is unprotected |
| boundary fermion kinetics | at least one Hermitian family matrix for each surviving quark/lepton and left/right block | neutral and allowed | canonical normalization enters every Yukawa/Majorana beta function |
| composite Majorana vertex | a complex symmetric family tensor multiplying `R^c R^c Delta Delta/Lambda`; two entries `(alpha,beta)` only if the separate exact family deck is supplied | `Z3_PA` neutral | allowed zeros and ratios are not protected without the deck/action |
| coset-Higgs boundary kinetic term | `z5 tr(F_mu5 F^mu5)` | allowed by the remnant shift | wave-function renormalization survives although the local mass does not |
| high-scale kinetic dressing | coefficients of `(Delta^dagger Delta)^n tr(F_mu5 F^mu5)/Lambda^(2n+1)` | neutral and allowed | an infinite tower exists in the Wilsonian EFT; after activation it can contain positive powers of `w` in kinetic normalization |
| local Wilson-Higgs potential | coefficients of local `A5^2`, `(A5^2)^2`, or `w^n A5^2` terms | forbidden by the inhomogeneous boundary shift | coefficient and beta function vanish in a Ward-preserving local scheme |
| finite Wilson functional | Fourier coefficients in the finite determinant-generated `F(theta_H)` | gauge invariant and nonlocal | calculable only after spectrum, domain and `L` are fixed; not a local counterterm |
| primitive bilocal portal | independent kernels coupling `Delta^dagger Delta` to an open/closed Wilson line | allowed unless microscopic locality excludes them | no finite complete coefficient ledger exists without the locality axiom |
| baryon operators | every `Delta B=1,2` coefficient | charged under compensated `Z3_PA` at the aligned vacuum | exact zero ideal if the vacuum and regulator preserve the finite Ward identity |
| five-dimensional gauge CS term | quantized integer `k4` for the `SU(4)` cubic invariant | particle-triality neutral | no continuous beta; discrete threshold/regulator jumps only |

This table establishes a useful obstruction.  Before Gate 752 chooses a local physical
domain, there are two inequivalent theories:

- a microscopic local theory, in which primitive bilocal counterterms are absent and the
  Wilson potential is a finite prediction of the bulk determinant; and
- a general boundary EFT, in which symmetry permits independent bilocal kernels and the
  coefficient space is not finite without an operator-order prescription.

The metric-bundle data currently select neither.  Consequently a complete numerical beta
system is not licensed.  This is the boundary analogue of Gate 741's allowed-neutral-
coefficient obstruction, not a failure of the two exact zero ideals.

## 3. Exact RG theorem for the two protected ideals

Let `g^A` denote all local couplings and let `s_5` be the BRST operator of the physical
five-dimensional domain.  Local divergent counterterms lie in the local cohomology
`H^0(s_5|d)`.

For a broken generator the endpoint parameter obeys

\[
 \epsilon^{\hat a}|_\partial=0,
 \qquad
 \partial_5\epsilon^{\hat a}|_\partial\ \hbox{arbitrary},
 \qquad
 \delta A_5^{\hat a}|_\partial=\partial_5\epsilon^{\hat a}|_\partial+\cdots.
\]

Therefore a local polynomial containing an undifferentiated `A5` is not BRST closed.
Writing `c_H` for any such coefficient,

\[
 c_H=0\quad\Longrightarrow\quad\beta_{c_H}=0.
\]

This is the all-orders counterterm statement established for five-dimensional orbifold
gauge theory in [von Gersdorff--Irges--Quiros](https://arxiv.org/abs/hep-ph/0206029).
Their explicit bulk/brane calculation also finds that brane Higgs masses vanish while
wave-function effects remain
([hep-th/0204223](https://arxiv.org/abs/hep-th/0204223)).

For the finite particle phase, equivariance of the RG vector field gives

\[
 \beta_A(\omega^{q_B}g^B)=\omega^{q_A}\beta_A(g),
 \qquad \omega^3=1.
\]

On the exact-symmetry subspace, every coefficient with `q_A != 0` therefore has

\[
 \left.\beta_A\right|_{g^{q\ne0}=0}=0.
\]

At the compensated rank-one vacuum the charge on gauge singlets is `4B mod 3`, so every
`Delta B=1,2` coefficient belongs to this ideal.  The theorem requires the Gate-748
vacuum antecedent and Ward-preserving threshold maps; it does not derive that vacuum.

No corresponding argument exists for neutral allowed coordinates.  For example,

\[
 \beta_{m_\Delta^2}|_{m_\Delta^2=0}=S_\Delta
\]

is generically nonzero, and a boundary kinetic term may be generated even when its bare
coefficient is zero.  An equality between allowed Majorana entries is invariant only if
the full beta vector is tangent to that equality, exactly as in Gate 741.

Locality supplies one more conditional fact: divergent counterterms are local, so they
cannot generate a primitive bilocal Wilson operator if none is present in the microscopic
action.  Finite propagation around the interval still generates the nonlocal Hosotani
functional.  Thus “not a local counterterm” does not mean “zero effective potential.”

## 4. Thresholds and the Chern--Simons coordinate

The `SU(4)` parity-anomaly arithmetic from Gate 751 is

\[
 \frac12 A_{SU(4)}((4,4_5))
 =\frac12\dim(4_5)A(4)=2
\]

per five-dimensional Dirac field.  Six fields give

\[
 k_{\rm induced}=12,
\]

which is integral and divisible by four.  `Spin(5)` has no cubic invariant.  Between
fermion mass-sign crossings a quantized CS coordinate is topological and has no ordinary
continuous beta function.  At a crossing it can jump by the quantized parity-anomaly
increment.  Which paired regulator or counterterm representative is selected is not
fixed by the present action, but no CS inflow is needed for particle triality because the
localized anomaly vector is already zero.

An ordinary gauge CS functional is `Z3_PA` neutral.  It could redistribute a globally
vanishing continuous gauge anomaly, as in the orbifold analyses
[hep-th/0110073](https://arxiv.org/abs/hep-th/0110073) and
[hep-th/0305024](https://arxiv.org/abs/hep-th/0305024), but it could not cancel a
nontrivial discrete triality character.  That would require a `Z3`-dependent invertible
phase.

## 5. What the eta audit can and cannot close

There are two related global phases:

1. the four-dimensional endpoint determinant line is tested on five-dimensional mapping
   tori by an exponentiated eta invariant; and
2. the five-dimensional bulk parity anomaly is represented by a six-dimensional index/
   CS extension.

Both require a specified tuple

\[
 (M_5,\,\mathrm{Spin},\,P_{K_{\Delta,5}},\,\tau,\,
  {\cal P}_0,{\cal P}_L,\,\operatorname{Dom}D,\,\mathcal R_{\rm reg}).
\]

Here `P_K` must include non-liftable bundles for

\[
 K_{\Delta,5}=
 [\operatorname{Spin}(6)\times\operatorname{Spin}(5)]/
 \langle(-1,-1)\rangle,
\]

and `tau` is the endpoint automorphism.  Gate 750 supplies representation-level
normalizer intertwiners, but v94 does not supply the physical `M5`, all quotient bundle
sectors, their equivariant lift, a self-adjoint domain or regulator mass signs.  The
symbol

\[
 \exp(2\pi i\,\bar\eta(D_{M_5,P,\tau}))
\]

therefore has no unique current argument.

The part that can be evaluated passes:

- at the colour/lepton end the two parity insertions cancel exactly;
- at the Pati--Salam end they form three complete anomaly-free families;
- `S1=72=0 mod 3`, `S3=216=0 mod 9`, and the mixed finite coefficients
  `(18,12,24)` vanish modulo three;
- each weak factor has twelve doublets; and
- the cover CS shift is `12`, with no tested fractional quotient obstruction.

This is a conditional local/liftable-sector pass, not the full equivariant quotient
certificate.  The distinction follows the Dai--Freed treatment of global and discrete
anomalies in [arXiv:1808.00009](https://arxiv.org/abs/1808.00009) and
[arXiv:1808.02881](https://arxiv.org/abs/1808.02881).

## 6. Mediator audit rule

The defect scalar itself is anomaly inert.  A local composite Majorana operator needs no
new chiral mediator in the frozen EFT, but it is nonrenormalizable.  Any proposed
renormalizable UV completion must declare every boundary/bulk mediator, its global
representation, parity, `Z3_PA` charge and mass sign.  Those data add kinetic, Yukawa,
threshold and possible CS coordinates and must be reinserted into both the RG and eta
ledgers.  Vectorlike pairs are not simply assumed harmless on an orbifold: their endpoint
parities determine their localized characters.

## 7. Decision

The exact result is

\[
 \boxed{\text{EXIT O / 755-DOMAIN}.}
\]

Gate 755 derives the two symmetry-protected RG ideals but cannot close the requested
complete quantum evolution:

- local positive-power-`w` Higgs masses remain exactly zero in a local Ward-preserving
  domain;
- `Delta B=1,2` coefficients remain exactly zero once the compensated vacuum and finite
  Ward identity exist;
- the neutral `Delta` radial mass, kinetic dressings and allowed Majorana coefficients
  are independent and can be additively renormalized;
- a finite complete coefficient basis depends on the locality, power-counting and
  mediator choices; and
- the full equivariant quotient eta phase is undefined until Gate 752 supplies its
  geometric/operator tuple.

No coefficient was fitted, no CS level was chosen to cancel an anomaly, and no Higgs
mass, Majorana scale or proton lifetime is predicted.

## Machine-readable payload

~~~json
{"anomaly":{"continuous_parent_PA_U1_preserved":false,"cover_CS_level_six_diracs":12,"endpoint_gauged_and_Z3PA_characters_trivial":true,"full_equivariant_quotient_eta_derived":false,"liftable_sector_fractional_obstruction_found":false,"new_mediator_eta_audited":false,"particle_triality_CS_inflow_required":false},"coefficients":{"complete_finite_boundary_basis_derived":false,"complete_numeric_beta_system_derived":false,"family_majorana_tensor_without_deck":"complex symmetric 3x3","majorana_entries_with_supplied_exact_deck":["alpha","beta"],"mandatory_neutral_classes":["boundary gauge kinetics","Delta kinetic","Delta mass squared","Delta quartic","boundary fermion kinetics","Majorana tensor","F_mu5 kinetic","Delta-norm F_mu5 kinetic tower","finite Wilson functional","quantized SU4 CS level"],"primitive_bilocal_excluded_only_with_microscopic_locality":true},"decision":{"exit":"O","failure_mode":"755-DOMAIN","next":"supply the Gate-752 physical self-adjoint quotient-orbifold domain and any Gate-753 mediators, then compute the heat-kernel/beta vector and equivariant eta phase","status":"two exact RG zero ideals; full boundary running and quotient eta not defined"},"dependency":{"gate751_common_id":"sc751-747e8379d52ff78b89c9"},"rg":{"allowed_neutral_zero_is_generically_invariant":false,"baryon_DeltaB_1_2_zero_ideal":"conditional exact under compensated anomaly-free Z3_PA","CS_continuous_beta_between_thresholds":0,"local_A5_potential_zero_ideal":"conditional exact under local 5D Ward identity","local_divergences_generate_primitive_bilocals":false,"neutral_Delta_mass_can_have_additive_source":true,"wavefunction_terms_can_run":true},"scope":{"coefficient_fit_performed":false,"higgs_mass_predicted":false,"majorana_scale_predicted":false,"proton_lifetime_computed":false}}
~~~

**VERDICT: EXIT O / 755-DOMAIN.**
