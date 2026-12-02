# Gate 761B common regulator and subtraction contract v1

**Date:** 2026-09-03  
**Current status (2026-09-07 correction):** noncanonical contract with OPEN lepton integrability and uniform-response obligations. The lepton script supplies finite-sample diagnostics, not a UV/IR theorem. The gauge history below retains its explicitly limited finite-cutoff and pilot scope; no all-sector closure follows.  
**Canonical/frozen files changed:** none  
**Current decision code:** `761B-REGULATOR-CONTRACT__LEPTON-INTEGRABILITY-NOT-CERTIFIED__GAUGE-CONTINUUM-FIRST-PRESCRIPTION-CONDITIONAL`  
**Superseded decision code (2026-09-03; retained as history):**
`761B-REGULATOR-CONTRACT-V1__LEPTON-SECTORS-NEED-NO-REGULATOR-IN-THE-RELATIVE-FUNCTIONAL-CERTIFIED__GAUGE-SECTOR-CONTINUUM-FIRST-DECLARED__NON-ABELIAN-WARD-AND-RESIDUAL-PUSHFORWARD-REMAIN`

## 1. What the stop line asks for

The assembly protocol's stop line requires "a common regulator/subtraction
contract for every sector" and, for the gauge sector, either a proof of the
continuum-first order for the non-Abelian/residual problem or a genuinely
common covariant 4D+5D regulator.  This document is that contract.  It fixes
one rule for how every sector enters the relative functional
`V(theta) - V(0)`, states which parts are proved and which are declared, and
adds no coefficient.

## 2. The contract

Every sector enters through a theta-subtracted logarithmic response
`R_s(q, theta) = log|det_s(q, theta)| - log|det_s(q, 0)|` at fixed Euclidean
four-momentum `q`, and the potential is the four-dimensional radial integral
of the weighted sum (protocol eqs. 1, 2, 6).  The contract has three clauses.

**Clause A (common reference).**  The only subtraction is the `theta = 0`
reference at the same `q`, the same Card, the same zero-mode prescription
and the same chart.  No sector receives a separate counterterm, cutoff or
normalization.

**Clause B (order of limits).**  For any sector that requires a
fifth-dimensional regulator, the regulator is removed at fixed `q` first and
the continuum relative response is integrated over `q` afterwards
(continuum-first).  The integrate-first order is not licensed: the
boundary-transfer audit shows it fails on every certified mesh.

**Clause B' (matching of local divergences).**  A `theta`-blind local
divergence of a kinetic coefficient (the five-dimensional `F_{mu 5}^2`
renormalization found by the derivative-background pilot) is a
renormalization of the corresponding Card coupling; it is subtracted at the
Card's matching scale `mu* = 1/L` by the measured asymptote, in the same
scheme for every sector, and is never absorbed angle by angle.

**Clause C (integrability obligations).**  Each sector must supply, before it
is admitted to the sum, (i) zero-freeness of its characteristic for `q > 0`
at every angle, (ii) an explicit ultraviolet bound
`|R_s| <= C_s (1+q)^m e^{-2qL}` for `q >= q_0`, and (iii) a certified
infrared factorization at the origin with at most logarithmic growth of
`R_s`.

## 3. Lepton sectors: finite diagnostics; clause C remains open

[GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_CERTIFICATE.py](GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_CERTIFICATE.py)
evaluates the neutral Nambu block and the charged `Q = -1` matching matrix
under v2, with 50-digit arithmetic on an independent transcription. Its
schema-version-2 result has analytical status `NOT_CERTIFIED`, even when
the unchanged sampled checks pass. The former statement that this script
verifies clause C is withdrawn.

- Hash-pinned zero-set inputs retain their own domains and hypotheses.
  Reading their status strings does not independently establish or enlarge
  those domains.
- Long-edge round-trip suppression motivates an exponential estimate, but
  the complete determinant ratio also depends on inverse junction operators
  and endpoint conditioning. The recorded `C_{N,2}` and `C_{e,2}` are maxima
  at **40 integer q values and four angles**. They are not continuous
  suprema. The former `0.0149` tail bound is an envelope extrapolation from
  those samples and must not be used as an upper bound or integration error.
- Four positive q values at two angles give finite infrared log slopes.
  Their proximity to `-6` does not prove the asymptotic remainder, joint
  q/theta control, or a domain-complete integrability statement.

To discharge clause C, supply a continuous-domain estimate for the complete
responses and their relevant inverses, a controlled ultraviolet tail and
infrared remainder, and an explicit composition of the zero-set domains.
The required absolute-integrability and regulator-independence conclusions
remain open here. Clauses A and B continue as declared rules; no exemption
for leptons has been proved by this calculation. The coloured sectors were
not evaluated by this script.

## 4. Gauge sector: declared prescription and remaining obligations

For the Route-H gauge/BFV sector the certified state is (boundary-transfer,
continuum-limit, low-`q` and heat-regulator audits): the free flat `K = 0`
quartet has one representation-resolved finite regulator; its relative
determinant converges at every fixed `q > 0` to an action-derived continuum
endpoint problem; that continuum relative determinant has an integrable
`polynomial x e^{-2qL_H}` tail and integrable fixed-angle radial endpoints at
`q = 0`; and on every certified finite mesh the unbounded `q`-integral
diverges through a Wilson-dependent `a_1/q^2` tail.

**Declaration.**  This contract adopts clause B for the gauge sector: the
gauge response `R_G(q, theta)` entering protocol eq. 4 is the continuum
relative determinant at fixed `q`, and the momentum integral is taken
afterwards.  This is the boundary-transfer audit's option 1.  It is a choice
of regulator definition, made before any potential is evaluated, and it
introduces no matching coefficient.

**Obligations that remain before `R_G` may enter the sum** (none of them
is discharged by this document):

1. the non-Abelian background Ward identity for the continuum-first
   boundary determinant, with the interacting operator built from one
   action (the free-flat Hodge/Ward intertwiner does not survive the naive
   promotion `d -> D_A`) -- **sharpened on 2026-09-03**
   ([GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md), section 4):
   with lattice-covariant transporters the bulk quartet plus ghosts is
   exactly Ward intertwined at every mesh (gauge-parameter independence of
   the constant-angle `theta`-dependence to `1e-13`), and the whole failure
   sits in the frozen coexact Wentzell term `C`: `P^T C P != 0` (rank 10),
   so the `theta`-dependence of the constant-angle functional is
   gauge-fixing dependent at order one (`V''` differs by `54%` between
   `xi = 1` and `3`).  **Derived and closed at the constant-twist level on
   2026-09-04**
   ([GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_AUDIT.md](GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_AUDIT.md)):
   the Card's junction boundary states act on every polarization of
   `A_mu`, the longitudinal `sigma` carries them like the transverse ones,
   and `a5` has no independent junction term (`F_55 = 0`); with the frozen
   ghost the consistent quartet is exactly Ward intertwined (`S_inv'' D = 0`
   to `5e-17`, `G D = -m0^-1 K_gh` to `2e-16`) and exactly gauge-parameter
   independent (`xi`-spread `5e-12`).  The frozen `+p^2 C` is a gauge-fixing
   artefact; the gauge Wilson response is `R_G = 3/2 W_T + const`.  What
   remained of obligation 1 was the derivative background.  **Closed on
   2026-09-04** by
   [GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_AUDIT.md](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_AUDIT.md):
   the quadratic form is now the exact expansion of ONE gauge-invariant
   lattice action, and its gauge invariance is verified at FINITE AMPLITUDE in
   position space (`2.4e-9` worst over amplitudes, wavenumbers and
   perpendicular momenta), together with the correct off-shell identity
   `S^(2)(a, delta_1 phi) + S^(1)(delta_2(a, phi)) = 0` -- `S'' D = 0` is false
   here because a varying angle is not a solution.  The decisive consequence
   test, `gamma_2(0) = V''/4` pointwise and exactly `xi`-independent, holds to
   `2.0e-13`.  The non-Abelian background Ward obligation is therefore
   discharged for the electroweak block at finite cutoff.
   **Corrected on 2026-09-07** by [GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_AUDIT.md](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_AUDIT.md): the first certificate's mode-space Hessian completed the curvature bilinears `C1 = (h/2)<phi_F ad a5, d_x a5>` and `C3 = <phi_F ad a5, U R a_x>` within each mode block (`X + X^dag`) instead of across the block pair (`(X^{(n,m)} + X^{(m,n)}^dag)/2`); with `phi_F` odd in the mode shift the `(0, +-1)` blocks were wrong in sign and weight, the Hessian was not Hermitian and missed the action at `O(eps k)` (mode-space against position-space action: `1e-3` to `7e-2` at orders `eps^1, eps^2`; corrected blocks `1e-7`, exactly Hermitian); T1, the `eps = 0` check and the position-space Ward identity were blind to it by construction.  The action, its
   finite-amplitude gauge invariance, the off-shell identity and T1 stand; every
   `k != 0` number is re-derived on four meshes with the full quadrature: raw `zeta_1^G` = `-0.365, -0.341` (`theta_0 = 0.71`, `xi = 1, 3`) and `-0.350, -0.332` (`1.37`); tail `c` = `-0.431, -0.695`; subtracted at `mu* = 1/L`: `-0.154, +0.001` and `-0.138, +0.010`; `zeta_H = 2 + zeta_1^G + zeta_1^F` = `+1.832, +1.987` and `+1.853, +2.000`; family point `W = 4 W_0` `W`-independent to `0.1%`; meshes `{6, 12, 18, 24}`, `80`-point quadrature; integrate-first raw values by mesh (`theta_0 = 0.71`, `xi = 1`, `k = 0.1`): `-0.480`, `-0.410`, `-0.388`, `-0.378`.
   The `zeta_H`-within-`4%` statement of 2026-09-04 is withdrawn.  The Nielsen test: the `4 x 2` momentum rule the first-round protocol used is not converged (off by `0.18` in raw `zeta_1^G` at `nl = 6`, reversing the sign of the `xi`-difference; the `5 x 4` rule is within `0.014` of `8 x 8`), so on the `80`-node rule the raw `xi`-difference `zeta_1(xi=3) - zeta_1(xi=1)` is `+0.036` (`nl = 6`), `+0.029` (`nl = 12`) with a `theta`-spread of `0.031`, and the subtracted `xi`-difference is a `theta`-blind constant `+0.182` -> `+0.167` -> `+0.155`/`+0.148` (continuum-first at `theta_0 = 0.71`/`1.37`, raw difference only `+0.025`/`+0.018`): the gauge dependence of the subtracted residue is the gauge dependence of the sharp-cutoff power divergence that the scheme subtracts. Under a sharp four-momentum cutoff the identity acquires a `theta`-blind gauge-dependent constant, so the circle-average criterion is undecidable and its FAIL at every rule and mesh is not evidence against the identity; clause B' must be supplemented by a finite renormalisation condition on the kinetic term before `zeta_1^G` can be quoted across gauges.
2. the stratified residual BV/Haar/collective-coordinate pushforward
   through the enhancement points `theta in pi Z`, where `(h^0, h^1)` jumps
   from `(9, 1)` to `(12, 4)`; a prime on selected zero modes is not that
   pushforward -- **discharged for the potential density on 2026-09-03**
   by [GATE761B_GAUGE_ZERO_FIBRE_EXCISION_AUDIT.md](GATE761B_GAUGE_ZERO_FIBRE_EXCISION_AUDIT.md):
   the ball `|p| <= delta` contributes `O(delta^4 log(1/delta))` to the
   continuum-first density uniformly in `theta` (`1.9e-13` at `delta = 1e-3`),
   so the exact fibre and any Haar/collective normalization of its zero
   modes enter only as a `theta`-independent `(1/Vol) log(const) -> 0`; the
   scalar remains a finite-volume partition-function normalization, unused
   by the protocol;
3. joint control as `q -> 0` and `theta -> pi Z` together (fixed-angle
   endpoints are proved; the joint limit is not) -- **closed for the
   free-flat quartet on 2026-09-03** by
   [GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_AUDIT.md](GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_AUDIT.md):
   no eigenvalue is primed at `q > 0`, the near-kernel eigenvalues obey
   `(2/3) q^2 <= lambda <= 1.62 ((2/3) q^2 + (1/6) sin^2 theta)`, and the
   integrated response is continuous through `pi Z` (jump `4.7e-8`) and
   even about `pi`; the exact `q = 0` fibre has measure zero for the density;
4. the derivative-background pilot `theta(x) = theta_0 + epsilon cos(kx)`
   with full off-shell Slavnov--Taylor identities at finite cutoff, which is
   also what H6 needs -- **run on 2026-09-03** for the electroweak block,
   [GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md):
   exact lattice gauge covariance, bulk/twist equivalence and Hodge pairing
   at finite cutoff; continuum-first one-loop residue with raw value `theta_0=0.71`: `-0.748`, `theta_0=1.37`: `-0.713`
   at the grid cutoff, a `theta`-blind linear cutoff dependence (`-0.078` per
   unit cutoff) that renormalizes `k_long` through the local `F_mu5^2` term, and
   subtracted values `+0.009`, `+0.043` at the matching scale `mu* = 1/L`.  The
   subtraction is a declared scheme that every sector must share; Nielsen
   control beyond Feynman gauge and the full Card remain.  The pilot also
   exhibits the finite-mesh tail obstruction directly: integrate-first values
   drift with the mesh while the continuum-first value is stable.
   **Fermion sectors, 2026-09-03**
   ([GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md](GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md)):
   the neutral, charged, up and down blocks run in the same construction
   and scheme under v2, with exact transcription and bulk/twist equivalence.
   Clause B' acquires a rider: the `k^2` coefficient must be read in the
   shift-invariant connected form `(1/2) sum_n [F(q0,qn) + F(qn,q0) -
   F(q0,q0) - F(qn,qn)]`, because the `|p|`-growing far-end Wentzell pieces
   give a sharp four-momentum cutoff a routing-dependent `O(Lambda^3 k^2)`
   surface artefact (the gauge pilot carries it too: at `nl=6` the naive tail
   is `-1.42` against a connected `-0.98` to `-0.75`, so the gauge pilot is
   re-read in the connected form).  Fermion result: `zeta_1^F` =
   `-0.0139`, `-0.0093` raw, `-0.0141`, `-0.0095` at `mu*`, no fermion linear
   cutoff term, `W`-independent to `0.5%`.  Coloured sectors zero-free under
   v2 at grid level.  **Gauge re-read in the connected form, four meshes,
   2026-09-03 evening:** the routing artefact sits in the gauge tail too
   (`c` = `-1.112` connected against `-1.541` naive), so `zeta_1^G` at
   `mu*` is `-0.265`, `-0.230` (superseding `+0.009`, `+0.043`) and the
   combined pilot value is `zeta_H` = `1.721`, `1.761`: positive,
   `W`-independent to `0.07%`, finite `theta`-dependence `0.035`.
   **Exact action (2026-09-04) and its correction (2026-09-07):** the exact-action
   certificate replaced the pilot Hessian altogether; its first mode-space assembly
   was found non-Hermitian at `O(eps k)` and corrected in [GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_AUDIT.md](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_AUDIT.md), so the
   current gauge values are those quoted under obligation 1 above (`-0.154, +0.001` and
   `-0.138, +0.010` subtracted, `zeta_H` `+1.832, +1.987` and `+1.853, +2.000`); the pilot's
   `-0.265, -0.230` and the first certificate's `+0.014/-0.042` are both superseded.

Until these are supplied, the gauge sector is admitted to the contract as a
declared prescription with an open proof, and the protocol stays
`NOT EXECUTABLE` on this bullet. The reopened lepton clause-C obligations in
section 3 must also be discharged before the full-sector assembly.

## 5. Interaction with the Pfaffian orientation

The contract's regulator representative also enters the conditional
Pfaffian reduction `w_1(Pf) = SF_C mod 2`. The boundary-pencil and
physical-spectral-flow results retain their stated scope; the full relative
domain and complex eta/CS phase are separate obligations. Any regulator
adopted for the fermions must preserve the Real/Nambu structure and satisfy
the required crossing and domain conditions. The unsupported claim that
leptons require no regulator cannot discharge these conditions trivially.

## 6. Proof hygiene

No coefficient, threshold or grid criterion changes.  The declaration in
section 4 is a definition of the gauge-sector prescription made before any
potential evaluation; it cannot be revised after inspecting `V(theta)`.  The
lepton statements are finite-sample diagnostics with hash-pinned inputs;
the integrability contract is not certified. The pre-correction version is
preserved in `tmp/whole_construction_repair_2026-09-07/algebra_certificates/`.

## 7. Artifact identifiers

| artifact | SHA-256 |
|---|---|
| [lepton UV/IR contract certificate](GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_CERTIFICATE.py) | recorded in the remaining-dynamics ledger |
| [lepton UV/IR contract result](GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_RESULT.json) | recorded in the remaining-dynamics ledger |
| [boundary-transfer and UV-order audit](GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_AND_UV_ORDER_AUDIT.md) | frozen |
| [low-q relative determinant audit](GATE761B_FLAT_BFV_LOW_Q_RELATIVE_DETERMINANT_AUDIT.md) | frozen |
| [common relative heat regulator audit](GATE761B_COMMON_RELATIVE_HEAT_REGULATOR_AND_HIGGS_UV_AUDIT.md) | frozen |
