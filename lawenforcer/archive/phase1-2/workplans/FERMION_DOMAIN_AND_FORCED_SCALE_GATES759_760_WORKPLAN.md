# Gates 759--760 workplan: fermion domain and forced scale

**Date:** 2026-08-31  
**Dependency:** Gate 758, `EXIT R / 758-TWO-DOMAIN-NOSCALE`  
**Mode:** prospective two-gate audit, minimal field content, no fit

## Purpose

Gate 758 established a useful bosonic result: on a fixed background, a short
Pati--Salam breaking interval and a separate long Wilson-Higgs interval can
remove every local positive-power-`w` Higgs mass channel.  It did not supply a
complete fermion domain, a derived Majorana mechanism, localized anomaly
closure, or a clock that fixes the long interval.

The present sequence tests those missing statements in dependency order.

1. **Gate 759** asks whether the minimal fermion/domain completion is selected
   and quantum-consistent.
2. **Gate 760** asks whether that *same fixed theory*, without adding matter to
   improve a beta function, forces dimensional transmutation and fixes the low
   length/compositeness scale.
3. A numerical Hosotani/electroweak calculation is licensed only if both gates
   pass.  A failed dependency is a result, not permission to tune around it.

## Frozen two-domain theory

Retain the complete Gate-758 bosonic architecture.

- The short edge is `I_w=[-ell_w,0]` with
  `(Spin(6) x Spin(4))/Z_2`, full Pati--Salam symmetry at `-ell_w`, and the
  Standard Model at the shared junction.
- The long edge is `I_H=[0,L]` with
  `SU(3)_c x Spin(5) x U(1)_X`, the Standard Model at the junction, and
  `SU(3)_c x Spin(4) x U(1)_X` at `L`.
- Only the Standard-Model boundary connection is shared.  There is no field
  spanning both intervals and no primitive bilocal portal.
- The four even `Spin(5)/Spin(4)` components of `A_5` are the sole scalar zero
  modes.
- Six independent bulk gauge couplings (three on each edge), every allowed
  boundary kinetic coefficient, `ell_w`, and `L` remain independent unless a
  proved symmetry relates them.

### Frozen minimal fermion candidate

On the high edge place three copies of

\[
 \Psi_L^i\sim(4,2,1),\qquad
 \Psi_R^i\sim(4,1,2),\qquad i=1,2,3,
\]

as five-dimensional Dirac fields, with chiral interval domains intended to
leave exactly one all-left Pati--Salam family
`(4,2,1) + (bar 4,1,2)` per copy.  The distinction between a 5D Dirac
representation and the conjugated all-left 4D zero mode must be kept explicit.

On the long edge allow only the minimal vectorlike Wilson-line mediators

\[
 Q_i\sim(3,4)_{1/6},\qquad L_i\sim(1,4)_{-1/2},
\]

with boundary conditions giving no additional chiral zero modes.  Junction
mixings may couple these mediators to the high-edge Standard-Model boundary
values.  Every allowed bulk mass matrix and junction mixing matrix is an
independent coefficient; it may not be set to a convenient value without an
exact selection rule.

No spectator, mirror, brane fermion, scalar, strong sector, or
beta-function-changing multiplet may be added after seeing a failure.

### Frozen triality and Majorana target

Retain particle triality

\[
 q(L,R^c,H)=(1,2,0)\pmod 3
\]

and the Gate-758 compensated colour-centre element.  The right-handed-neutrino
component is Standard-Model neutral.  A charge-conjugating maximal-isotropic
boundary condition may be tested, but its twist or projector must be induced
by an already present deck/centre/domain operation.  In particular:

- an order-three phase `alpha=1/3` may not simply be chosen;
- a finite boundary Majorana mass is an independent coefficient, not a
  geometric derivation;
- if the regular family representation contains an invariant character and
  hence a zero mode, that is a failure of the proposed forced gap; and
- the charge-conjugating domain must preserve the complete gauge
  representation, self-adjointness, triality, and the regulated determinant.

## Gate 759: exact fermion/domain/anomaly closure

### Registered calculations

1. Write the endpoint projector for every high- and long-edge fermion
   component, including charge conjugates.
2. Solve the corresponding one-dimensional Dirac spectra.  Count chiral zero
   modes, vectorlike towers, unintended light exotics, and the proposed
   neutral-fermion gap.
3. Check the Green boundary form and prove that the combined domain is
   maximal isotropic/self-adjoint.
4. Exhibit every local junction Yukawa bridge and list its independent
   matrices.  Determine whether it creates a `w`-dependent light pole,
   singular kinetic normalization, or a field effectively spanning both
   domains.
5. Recompute four-dimensional perturbative and global anomalies for the zero
   modes.
6. Compute the anomaly localized at each separate endpoint and on both sides
   of the shared junction.  Include parity-anomaly/eta contributions and the
   quantization of any Chern--Simons inflow.
7. Test whether the compensated particle-triality operation preserves every
   projector, junction term, regulator mass, eta phase, and inflow term.
8. Re-run the Higgs firewall with the actual fermion spectrum: no light pole or
   normalization factor may regenerate an unsuppressed `w^p H^dagger H` term
   for any `p>0`.

### Gate-759 pass standard

A pass requires all of the following, without a new discretionary choice:

- exactly three Standard-Model chiral families and no unwanted light exotic;
- a complete self-adjoint domain;
- a nonzero Majorana activation or an explicitly accepted Dirac-neutrino
  prediction, selected by the frozen structure rather than chosen by hand;
- local anomaly and quantized-inflow closure at every fixed boundary;
- exact particle triality on the regulated quantum theory; and
- preservation of the Gate-758 positive-power-`w` zero theorem.

### Gate-759 kills and exits

- **K759-SPEC:** wrong zero-mode count or an unavoidable light exotic.
- **K759-DOM:** incomplete/non-self-adjoint charge-conjugating domain.
- **K759-MAJ:** the desired nonzero neutral gap needs a selected twist,
  projector, or boundary mass.
- **K759-ANOM:** a localized anomaly needs new matter or an arbitrarily chosen
  inflow coefficient.
- **K759-Z3:** triality fails on a boundary condition, determinant, or inflow.
- **K759-W:** a fermion bridge opens a positive-power-`w` Higgs channel.

`EXIT D` means the full fermion/domain quantum theory is derived.  `EXIT C`
means it is mathematically complete but rests on a single named already
declared external premise.  `EXIT R` means a coherent EFT exists but the
Majorana/domain or coefficient choice is not forced.  `EXIT O` means an
unavoidable spectrum, anomaly, triality, or firewall kill fires.  `EXIT X`
means the audit is not reproducible.

## Gate 760: forced transmutation and low scale

Gate 760 is evaluated on the Gate-759 field and boundary-condition card as
frozen above.  It does not change the theory.

### Registered calculations

1. Compute the one- and, where needed, two-loop bulk/4D effective beta
   coefficients for every non-Abelian factor with all thresholds and boundary
   parities displayed.
2. Identify whether any sector is asymptotically free and capable of producing

\[
 \Lambda=\mu_{\rm UV}\exp\!\left[-\frac{8\pi^2}
 {b_0 g^2(\mu_{\rm UV})}\right]
\]

   from data already fixed by the metric-bundle construction.
3. Audit the provenance of `mu_UV`, every UV coupling, threshold, bulk mass,
   brane kinetic term, and matching constant.  An exponential hierarchy is not
   a prediction when its exponent is an independent input.
4. If a composite interpretation is claimed, prove that the forced condensate
   has the required stable `Spin(5)->Spin(4)` alignment and no unwanted
   Goldstones or relevant deformations.
5. If a literal interval is claimed, derive rather than posit a map
   `L^{-1}=c_L Lambda`, including `c_L` and radion stabilization.
6. Only after those tests pass, insert the Gate-759 spectra into the finite
   Wilson-line determinant, compute the Hosotani potential and its Hessian, run
   the independent coefficients to the low scale, and compare the resulting
   electroweak vacuum with observation as an output.

### Gate-760 no-fit rule

The measured weak scale, Higgs mass, top mass, neutrino masses, or desired
hierarchy may not determine a UV gauge coupling, beta coefficient, threshold,
bulk mass, brane term, `L`, or matching factor.  Matter may not be added or
removed to obtain asymptotic freedom or a desired Hosotani minimum.

### Gate-760 kills and exits

- **K760-AF:** no forced asymptotically free clock exists in the frozen theory.
- **K760-UV:** the transmutation exponent contains an underived UV coupling.
- **K760-TH:** thresholds or beta-function matter are freely adjustable.
- **K760-MAP:** no derived relation maps the strong scale to `L^{-1}`.
- **K760-VAC:** the forced condensate/Hosotani vacuum has the wrong alignment
  or is unstable.
- **K760-FIT:** an observed low-energy value is used to select an input.

`EXIT D` requires a parameter-free clock, scale map, and stable vacuum.
`EXIT C` permits only a named geometric normalization already external to the
programme, with no phenomenological fit.  `EXIT R` records a natural but
unpredicted low scale.  `EXIT O` records that no forced clock or map exists.
`EXIT X` records failed reproducibility.

## Computation licence

The full numerical Hosotani/electroweak calculation is run only for
`759 in {D,C}` **and** `760 in {D,C}`.  `R` does not license a claimed
prediction: free fermion masses/mixings or a free transmutation exponent can
place the minimum almost anywhere.  If either gate returns `R`, `O`, or `X`,
the certificate must instead name the first failed dependency and explicitly
record that the downstream computation was not performed.

