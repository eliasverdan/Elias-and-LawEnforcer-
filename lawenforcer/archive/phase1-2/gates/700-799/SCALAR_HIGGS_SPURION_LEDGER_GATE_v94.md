# Scalar/Higgs/spurion provenance and operator-sufficiency gate (v94)

**Gate:** 740  
**Date:** 2026-08-28  
**Certificate:** `scripts/740_scalar_higgs_spurion_ledger.py`  
**Consumes:** Gates 306, 308, 309, 342, 347, 398, 415, 428, 429, 444,
447, 462, 699, 731, 733 and 736; the monolith and the foundation contract  
**Exit:** **O — INPUT-SUFFICIENCY OBSTRUCTION.**

## 0. Outcome

The repository does **not** presently license one unique, deck-resolved,
counterterm-closed scalar/Yukawa action from which scalar beta functions,
Majorana activation, VEV selection and threshold matching can all be run.
No single recorded branch fixes simultaneously

1. the active scalar ontology and light-Higgs identity;
2. every scalar's continuous representation, reality, multiplicity, kinetic
   normalization and total deck lift;
3. the family copy and alignment that carries each VEV;
4. a gauge-invariant Majorana carrier and its equivariant generation tensor;
5. a renormalization-closed operator basis in one declared symmetry phase; and
6. the physical spectrum, rotations, thresholds, profiles and matching
   normalization.

This is a **hard obstruction to sufficiency of the present input record**, not
a theorem that no consistent completion exists.  Several declared
completions exist, but they are different branches and none is licensed as the
unique dynamics of the metric-bundle programme.  Filling the eight author
choices in section 9 can move this gate to a declared-model exit; deriving
those choices and their matching data would be a stronger closure.

The foundation contract already makes this epistemic status explicit:
the physical bundle, connection, coefficient bundle, propagating chiral
multiplet and coupling data are physical axioms
(`canon/FOUNDATION_CONTRACT_v94.md:97`).

## 1. Scope and charge firewall

This audit covers the active v94 canon, monolith, gate and script corpus.
Archive/back-up copies and generated verification products are not treated as
independent commitments.  The executable pins 54 unique source statements in
23 live source files and checks the ledger, charge arithmetic, continuous
representation obstructions and branch sufficiency deterministically.

Two distinct order-three actions must not be conflated:

- the gauge/Wilson component character; and
- the regular-family/boundary-deck character.

The monolith explicitly combines them diagonally,

\[
c_i=c_{\rm gauge}+q_i\pmod 3,
\]

at `paper/sm_from_lorentzian_metrics_standalone_clean.tex:32534-32543`.
Script 155 proves that the underlying actions are distinct
(`scripts/155_phase2b_z3_centre_forcing.py:112-146`), while canon records their
physical identification as the I3 input
(`canon/CURRENT_STATE_LEDGER.md:3284-3288`).  The obstruction below is
therefore **not** uncertainty about whether the actions are distinct.  It is
the absent lift of both actions to every scalar, coefficient line, operator
and VEV, together with the absent total/diagonal charge ledger in each EFT
phase.

The finite deck grading has no infinitesimal local BRST ghost.  It is used here
as an exact selection rule on local operators.  A charged VEV changes the
vacuum-phase premise of Gate 736; it is not a perturbative violation of an
otherwise neutral vertex (`gates/700-799/DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md:181-196`).

## 2. Scalar and Higgs field ledger

Status vocabulary: **D** derived; **A** axiom/declared input; **C** conditional
branch; **U** unspecified; **X** conflicting or superseded.  A row may carry
more than one label because representation data can be derived while its
dynamics remains an input.

**Engineering-dimension and kinetic convention.**  A canonically normalized
propagating 4D scalar has engineering dimension one.  Gate 342 writes
positive canonical kinetic terms for `Phi_EFT` and `Delta_EFT`
(`gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:107-116`).
Transferred, AX-PHYS and optional-branch normalizations remain unspecified
unless the row names an explicit normalization.  Background, nonlocal and
pure matching objects have no local-field engineering dimension in the EFT
census.  The composite `H=(k^R)^*Delta Delta` has dimension two; mass-matrix
entries have dimension one; dimensionless Yukawa coefficients have dimension
zero.  These conventions do not turn an absent kinetic term into a declared
propagating field.

| field/symbol | continuous representation | Lorentz/reality | deck lift | family data | VEV/alignment | phase/threshold | operator role | provenance | status |
|---|---|---|---|---|---|---|---|---|---|
| `sigma_g / H_10` | `Spin(10) 10 -> (6,1,1)+(1,2,2)` | metric-derived internal spin-0 order parameter; nonpropagating | U | none | `g_p=2 vhat`, neutral `(m_L,m_R)=(-1/2,+1/2)` slot; `|vhat|~1` in Planck units | EW order-parameter step after B-L breaking | algebraic EW breaking and `16_f 16_f 10` Dirac source | monolith `8929`, `9311`, `21610-21620` | rep/alignment D; local dynamics and deck U |
| `h_nu subset nu=chi in 16_s` | `16 -> (4,2,1)+(4bar,1,2)`; Higgs slot `(1,2)_{-1/2}` | complex bosonic spacetime scalar in `S_F^+` | displayed Higgs slot `q_W=0`; family/diagonal lift incomplete | monolith makes multiplicity branch data; Classical-BV table declares three `nu_i` | 246 GeV assignment is advocated, not derived by AX-PHYS | light SM phase | propagating 125 GeV candidate; `16_f16_f16_s` Yukawa absent | monolith `23007`, `23026`, `23122`, `32614`; Gate 428 `gates/400-499/TWO_SECTOR_HIGGS_GATE_v94.md:45-53`; Classical BV `gates/200-299/CLASSICAL_BV_CLOSURE_GATE_v94.md:116-126` | field A; multiplicity/VEV X/C; no-Yukawa hard for stated Spin(10) reps |
| `m_coset` | 24 real directions in PS `(6,2,2)` | propagating 4D scalars in the monolith | component lift U | none | no selected VEV; any nonzero VEV breaks colour | GUT/compactification scale | coloured heavy scalar spectrum; radiative potential | monolith `21615-21620`, `21982-22032` | rep/count D; potential and matching incomplete |
| `a_W` Wilson moduli | eight modes; SM `(3,1)_{-2/3}+(3bar,1)_{2/3}+(1,1)_{+1}+(1,1)_{-1}` | monolith calls them propagating 4D scalars | component lift U | none | chosen Wilson locus is background input | monolith: GUT scale | Hosotani/Wilson fluctuations; no Higgs doublet | monolith `21615-21620`, `21956-21975`, `22696`; Classical BV `gates/200-299/CLASSICAL_BV_CLOSURE_GATE_v94.md:128-129` | **X:** propagating-heavy in monolith, background/matching in Classical BV |
| `u_trace` | PS `K` singlet | wrong-sign heavy trace/conformal scalar in historical enlarged BV complex | U | none | none licensed | `M_u/Lambda=sqrt(189)>1` | historical Morse variable only; trace bubble is matching data absent a new phase | Classical BV `gates/200-299/CLASSICAL_BV_CLOSURE_GATE_v94.md:3-10,123` | **excluded** from the physical below-cutoff BRST complex; never count in active EFT betas |
| `nu_R^s subset nu=chi` | `(4bar,1,2)` component; SM `(1,1)_0` | complex bosonic scalar component | displayed component `q_W=2`; if three family copies exist, total charges are `(2,0,1)` | VEV copy/alignment U | claimed `<nu_R^(0)>~1/(y_M R)` and `M_R=y_M<nu_R>~1/R` | PS/B-L threshold near `M_KK` | claimed B-L breaking/Majorana scale | monolith `8996-9013`, `23026`, `23122-23134` | C/X: charged-VEV collision and no licensed 4D cubic |
| `phi` | `(1,2_L,2_R)` (source convention `(2_R,2bar_L,1)`) | complex finite-inner-fluctuation bidoublet | U | Yukawa tensors carry generation | reachable global branch `phi=sqrt(mu)/(k_u+k_d) I_2` | transferred finite spectral parent | composite Dirac scalar channel | `gates/200-299/Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:7-21,209-220` | calculus D; desired vacuum fails in this polynomial |
| `Delta_spec` | `(4,1,2)` (source convention `(2_R,1_L,4)`) | complex `2x4` finite-inner-fluctuation scalar | U; do not assume neutral or identify with `nu_R^s` | `k^R` is an external symmetric generation tensor | rank-one nonzero extrema are saddles; reachable global branch has `Delta=0` | transferred finite spectral parent | quadratic carrier `H=(k^R)^* Delta Delta` | Y14 `7-21`; Gate 308 `gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md:27-54` | rep D; vacuum/equivariance U or failed |
| `Sigma` | `(1,1,1+15)` | complex/endormorphism finite scalar | U | none | `Sigma=0` on reachable global branch | transferred finite spectral parent | quark/lepton splitting in composite Dirac field `S` | Y14 `7-21,209-220` | calculus D; not in field-minimal matched branch |
| `Phi_EFT` | `(1,2,2)` | propagating complex bidoublet | U | four generation matrices multiply projector monomials | one light doublet selected on a tuned decoupling surface | `M3`; heavy doublet integrated nearby | Dirac Yukawas/light Higgs | `gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:9-21,158-189` | declared positive EFT; identity with `sigma_g` or `phi` U |
| `Delta_EFT` | `(4,1,2)` | propagating complex `2x4` scalar | U | none | `Delta_0=w e_{R,+} tensor e_l`; stable rank-one orbit for positive quartics | `w~M3`; radial/triplet modes nearby | PS-to-SM breaking; `R_Delta,C_Delta` projectors | Gate 342 `9-42,54-73,215-252,378-390` | declared; `w`, couplings and Majorana activation are inputs/absent |
| `sigma_z,sigma_ss` | two `(1,1,1)` | two real massive boundary scalars | deck/Galois-even singlet channels | map to `C_0L,S_12` tensors | no selected VEV; positive mass matrix/source terms | `M3` boundary-mediator thresholds | ALE/species Schur thresholds | `gates/300-399/BOUNDARY_MEDIATOR_CORRESPONDENCE_GATE_v94.md:77`; Gate 342 `9-21` | consistent new EFT content; masses/sources not derived |
| `H_15^(347)` | `(15,2,2)` | complex adjoint bidoublet | U | `Y_15,tilde Y_15` arbitrary generation matrices | declared four-doublet rotation `(c_u,c_d,s_u,s_d)` | optional heavy matching completion | GJ `1:-3` splitting/heavy thresholds | `gates/300-399/RENORMALIZABLE_H15_SECOND_BIDOUBLET_GATE_v94.md:56-59,82-146,170-203` | C: optional declared branch; mapping to later portal field not stated |
| `H_15^(portal)` | `(15,2,2)` | heavy complex adjoint bidoublet | U | parent portal/Yukawa tensors not completely enumerated | no independent alignment supplied | later RG/threshold inventory at `M3/MKK` | scalar threshold and GJ splitting | monolith `27697-27720`, `30495-30508` | **X:** called committed in RG inventory but absent from derived spectrum; no explicit map to `H_15^(347)` |
| `Phi_gen=rho(0,1,1)` | SM singlet below PS equalizer | real collective scalar; auxiliary at matching, loop-kinetic if activated | lives in `q=1 direct-sum q=2`, not one eigenline | fixed `C_0L` bridge direction | nonzero only in a supercritical domain; bare source zero | conditional low-energy boundary EFT | charged Majorana bridge | Gate 306 `gates/300-399/POINTED_MCKAY_MAJORANA_BRIDGE_COMPLETION_v94.md:5-74`; Gate 309 `gates/300-399/BOUNDARY_EFT_GENERATION_FIELD_DERIVATION_v94.md:69,326` | direction/support D; coefficient/activation U |
| `xi` | gauge-singlet Wilson coefficient; optional scalar realization | minimally a nondynamical complex spurion | odd under pointed inversion; no definite `Z3` eigencharge | multiplies `X=diag(0,1,-1)` with species residues | fixed `|xi|e^{i phi}` | below mediator matching | physical CP/oriented flavour | `gates/300-399/MINIMAL_BOUNDARY_EFT_CP_PREDICTIVITY_GATE_v94.md:13` | new magnitude and phase; not derived |
| `h_a,h_nu` | two SM `SU(2)_L` doublets after descent | active/order-parameter plus inert/propagating effective scalars | `h_nu` displayed neutral; `h_a` U; sector `U(1)^2` is not deck | none | `h_phys=n h_a+sqrt(1-n^2)h_nu`, `n^2=0.5486` | boundary-to-`MKK` interface | physical mixture, `kappa_x`, `m12^2` | Gates 428/429; `gates/400-499/KAPPA_X_INTERFACE_GATE_v94.md:13`; `gates/400-499/MIXING_MASS_INTERFACE_GATE_v94.md:114` | `kappa_x` D; `m12^2` remains cap/matching datum |
| `A_int^(q)` KK scalar | broken `SU(4)` adjoint/leptoquark components | 4D scalar from internal co-exact one-form | conjugate `q=1,2` pair | flat-family overlaps universal | none | lightest charged scalar `M=4 M_KK` | massive charged mediator candidate | `gates/700-799/GAUGE_TOWER_EIGENVALUE_GATE_v94.md:91-118` | spectrum D; vertices preserve total deck charge |
| `s_inv` optional | boundary/SM singlet, Weyl-invariant channel | one added real scalar mediator | no `Z3` eigencharge assigned | invariant moment-map direction | no committed VEV; exchange must be supercritical | boundary mediator scale | conditional rank-one selector/vacuum repair | `gates/400-499/MEDIATOR_EXISTENCE_GATE_v94.md:12-63` | sufficient if added, absent from bare data |

The most RG-relevant inventory conflict is therefore explicit: the monolith
counts `24 coset + 8 Wilson` as 32 propagating heavy scalars
(`paper/...tex:21615-21620`), whereas the Classical-BV physical complex keeps
the 24 coset fields, treats the Wilson line as background/matching data
(`...CLASSICAL_BV_CLOSURE...:116-129`), and explicitly removes the historical
trace mode from the below-cutoff theory (`ibid.:3-10`).  Above-threshold beta
coefficients cannot be frozen until the author selects the active inventory
and threshold order.

## 3. Spurion, coefficient and composite ledger

| symbol | continuous type | Lorentz/EFT type | deck status | family structure | operator role | provenance/status |
|---|---|---|---|---|---|---|
| `H=(k^R)^*Delta Delta` | `(3,10)+(1,6)` in `Sym^2(2,4)` | quadratic scalar composite in dimension-five Majorana carrier | requires `q_Delta` and equivariant `q(k^R)`; both U | `k^R in Sym_3(C)` input | `psi_R psi_R Delta Delta/Lambda` | Gate 308 `27-54`; continuous carrier D, deck basis U |
| `R_Delta,C_Delta; P_R,P_l` | endomorphisms of `2_R` and `4` | neutral local composites when made as `Delta Delta^dagger` | neutral composite does not determine `q_Delta` | four matrices `Y_0,Y_R,Y_4,Y_R4` | dimension-six/eight projector Yukawa lift | Gate 342 `215-252`; unique four-sector basis D, coefficients/scale inputs |
| `k^nu,k^e,k^u,k^d,k^R` | generation coefficient tensors | zero-order couplings | no equivariant line assigned to `k^R` | four `M_3(C)` Dirac tensors and symmetric `k^R` | transferred composites `S,H` | Y14 `43-59`; Gate 308 `54`; inputs |
| `Y_1,tildeY_1,Y_15,tildeY_15` | generation tensors | renormalizable Yukawas | cannot deck-filter without scalar/coupling charges | four arbitrary complex `3x3` matrices | map to `Y_u,Y_d,Y_nu,Y_e` | Gate 347 `172-203`; continuous declared basis, nonpredictive |
| `M_taumu,M_ee; a,b,c` | broken-phase SM singlet coefficients | **dimension-one** Majorana/Dirac mass entries after VEV insertion | exact neutral masks fixed by `c_R=(1,2,0)` and the Dirac rule | two independent Majorana plus three independent Dirac entries | exact-deck texture basis | Gate 736 `198-242`; never identify `a,b,c` with dimensionless `Y_nu` absent a VEV normalization |
| `epsilon_inst=e^{-S_frac}` | continuous singlet | nonperturbative amplitude, not a local field | insertion power compensates charge deficit | entry-dependent monomial | forbidden-slot population | Gate 733 `gates/700-799/FRACTIONAL_INSTANTON_ACTION_GATE_v94.md:64`; magnitude D, solar lift insufficient in committed branch |
| `F_cap`/cap overlap | topological spin-c flux | boundary/nonlocal geometric datum | opens `q=1,2` channels | five unidentified overlap slots | wall Majorana and mixing candidate | Gate 447 `37,87`; Gate 462 `gates/400-499/SELECTED_SPATIAL_OPERATOR_PACKAGE_GATE_v94.md:133`; channel D, normalization/profile absent |
| `Delta_rad` (Gate-729 notation) | mode-sector insertion, **not** PS scalar `Delta` | assumed complex mass spurion | `q=2` and conjugate | universal mode insertion | purported perturbative forbidden-slot source | superseded by Gate 731 exact perturbative charge conservation; unlicensed under exact deck |
| `kappa_x,m12^2,Z6,kappa_Delta` | SM/PS scalar-interface coefficients | quartic, mass squared, threshold mixing, rank-one selector | only `kappa_x` manifestly neutral; other required lifts incomplete | none | Higgs quartic/mixing/vacuum matching | `kappa_x=0.0285835` D; `m12^2=0.9952w^2` target but cap normalization absent; `kappa_Delta` conditional |

## 4. The charged `nu_R` VEV collision

The following statements coexist in the committed text:

1. a bosonic scalar `nu in 16` is introduced
   (`paper/...standalone_clean.tex:23007-23013`);
2. its SM Higgs component has displayed Wilson/deck phase `1`, while its
   scalar `nu_R` component has phase `omega^2`
   (`ibid.:23122-23134`);
3. a boundary VEV `<nu_R^(0)>` is used linearly in
   `M_R=y_M<nu_R^(0)>~1/R` (`ibid.:8994-9013`); and
4. the fermionic right-handed neutrino charges are the diagonal sums
   `c=(1,2,0)` in `(tau,mu,e)` order (`ibid.:32534-32562`).

For an exact unbroken deck symmetry, the neutral Majorana mass space is

\[
M_R=\alpha(E_{\tau\mu}+E_{\mu\tau})+\beta E_{ee}.
\]

A scalar component of charge `q_s=2` has stabilizer
`{g in Z3 | g q_s=0}={0}`.  A nonzero VEV of that component therefore leaves
no nontrivial unbroken `Z3`; below the VEV, Gate 736's unbroken-deck texture
must be replaced by a broken/spurion analysis.  Moreover, a hypothetical
one-scalar cubic obeys `c_i+c_j+2=0`, which permits `(tau,e)` and `(mu,mu)`,
not the committed neutral mass mask `(tau,mu)` and `(e,e)`.

There are three algebraic exits, but none is committed:

- if three scalar copies with family charges `(0,1,2)` are declared, their
  diagonal charges are `(2,0,1)`; choosing the family-`q=1` copy gives a
  neutral VEV;
- a coefficient line of charge `1` can compensate a charge-`2` scalar and
  restore the original mask algebraically; or
- deck symmetry can be declared spontaneously/explicitly broken below the
  VEV and the exact-zero claims withdrawn in that phase.

None repairs the continuous obstruction to the **linear** formula.  The proof
is Gate **308**, not Gate 306: three `SU(2)_R` doublets contain no singlet and
the `SU(4)` centre also excludes `4x4x4` and `4x4x4bar`, so no elementary
`psi_R psi_R Delta` cubic exists
(`gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md:27-36`).
The first carrier is the two-scalar composite
`psi_R psi_R Delta Delta/Lambda`, with channels `(3,10)` and `(1,6)`
(`ibid.:36-54`), and `k^R` remains an input symmetric tensor.  Gate 306 proves
only the pointed `C_0L` direction and nonzero support, while explicitly
leaving the coefficient unproved
(`gates/300-399/POINTED_MCKAY_MAJORANA_BRIDGE_COMPLETION_v94.md:5-74`).
Gate 342 then records Majorana activation as absent
(`gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:378-390`).

Consequently `M_R=y_M<nu_R>` can at most be shorthand for a separately
declared broken-phase or higher-dimensional matching relation.  It is not a
licensed gauge-invariant renormalizable 4D operator in the recorded field
theory.  Nor may `Delta_spec`, `Delta_EFT` and the displayed scalar
`nu_R^s` be identified without an explicit field map and deck lift.

## 5. Independent invariant bases actually licensed

### 5.1 Renormalizable local terms

No complete deck-resolved scalar/Yukawa basis is licensed across the live
theory.  The strongest complete **subsets** are:

1. **Gate-736 fixed minimal field content.**  For any later specified scalar
   `phi_r`, a local term must be a Lorentz scalar, continuous PS singlet,
   dimension at most four and total diagonal deck charge zero.  The explicit
   rules are
   `-a+r+b=0` for `bar(Psi_a) phi_r Psi_b`,
   `a+b+r=0` for `Psi_a Psi_b phi_r`, and
   `sum r_i=0` for scalar monomials.  Because the optional scalar reps and
   charges are absent, Gate 736 itself refuses to enumerate their full
   potential (`...DECK_Z3_LOCAL_BRST...:102-114,181-196`).

2. **Gate-398 continuous-gauge Yukawa census for the declared
   `Phi+H15+chi` inventory.**  The only `Phi/H15` singlet patterns are

   ```text
   (4,2,1).(4bar,1,2).Phi(1,2,2)
   (4,2,1).(4bar,1,2).H15(15,2,2)
   ```

   and the six `16-45-chi` component patterns are

   ```text
   (4,2,1).(1,3,1).chi-bar(4bar,2,1)
   (4,2,1).(15,1,1).chi-bar(4bar,2,1)
   (4,2,1).(6,2,2).chi-bar(4,1,2)
   (4bar,1,2).(1,1,3).chi-bar(4,1,2)
   (4bar,1,2).(15,1,1).chi-bar(4,1,2)
   (4bar,1,2).(6,2,2).chi-bar(4bar,2,1).
   ```

   Gate 398 proves no `45-45-Phi`, `45-45-H15`, `16-45-Phi` or
   `16-45-H15` invariant (`gates/300-399/YUKAWA_45_DISPLAY_GATE_v94.md:29`).
   Gate 428 independently excludes `16_f16_f16_s` by Spin(10) `Z4`
   n-ality (`...TWO_SECTOR_HIGGS_GATE...:48-53`).  These are continuous
   representation statements.  They are not yet a deck-filtered basis.

3. **Gate-347 declared general `Phi+H15` branch.**  The renormalizable Yukawa
   action has four arbitrary matrices

   \[
   -\bar F_L(Y_1\Phi+\widetilde Y_1\widetilde\Phi
      +Y_{15}H+\widetilde Y_{15}\widetilde H)F_R+\mathrm{h.c.}
   \]

   and maps generically onto all four low-energy Yukawa matrices.  It is an
   existence completion with 72 real Yukawa inputs, not a prediction
   (`...RENORMALIZABLE_H15...:170-203`).  Its tensor potential is complete
   only in the matching-relevant colour-singlet four-doublet sector
   (`ibid.:82-146`); the file says that a fully general parent PS potential
   would add coefficients.  Thus it is not the full parent PS counterterm
   basis and has no scalar/coupling deck ledger.

4. **Gate-342 declared minimal matched potential.**  It displays
   `lambda_Delta(r-w^2)^2+kappa_Delta q`, the two bidoublet quartics, two
   `Phi-Delta` portals, the mediator quadratic/source terms and `V_ct`
   (`...M3_MINIMAL...:158-189`).  The catch-all `V_ct` acknowledges the
   counterterm closure obligation; the coefficient list, deck lift and
   Majorana activation are not derived (`ibid.:73,378-390`).

The transferred `phi,Delta,Sigma` polynomial is complete in its finite
spectral calculus, but it is a Euclidean cutoff spectral-action polynomial,
not a counterterm-complete local Lorentzian EFT
(`gates/200-299/Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:294-317`).
It must not be counted as the missing renormalizable local basis.

### 5.2 Higher-dimensional local carriers

Two independent complete sub-results are licensed:

- **Dirac projector algebra:** after the declared rank-one `Delta_EFT` VEV,
  every four-species tuple has the unique basis

  \[
  \{1,\;R_\Delta/\Lambda_*^2,\;C_\Delta/\Lambda_*^2,
       \;R_\Delta C_\Delta/\Lambda_*^4\}
  \quad\longrightarrow\quad
  \{1,P_R,P_\ell,P_RP_\ell\}.
  \]

  The evaluation matrix on the four binary species sectors has determinant
  `1` and rank `4`; Gate 342 gives the unique coefficient transform
  (`...M3_MINIMAL...:215-252`).  The four generation matrices and
  `Lambda_*` remain inputs.

- **Majorana carrier:** for `Delta in (4,1,2)`, the first continuous PS
  carrier is dimension five,
  `psi_R psi_R Delta Delta/Lambda`, in the two channels
  `(3,10)` and `(1,6)` (`...CUBIC_VERTEX...:27-54`).  A complete
  deck-resolved basis cannot be given until `q_Delta`, the family lift and the
  equivariant line of `k^R` are declared.

`epsilon_inst` and cap flux are respectively nonperturbative and
boundary/nonlocal insertions.  They are not additional local spurion
monomials in the renormalizable census.

## 6. Exact-deck broken-phase texture basis

Under Gate 736's exact unbroken-deck premise, the complete neutral
broken-phase mass spaces are

\[
M_R=\begin{pmatrix}0&\alpha&0\\\alpha&0&0\\0&0&\beta\end{pmatrix},
\qquad
m_D=\begin{pmatrix}0&0&a\\0&b&0\\c&0&0\end{pmatrix}.
\]

The two Majorana entries and the three Dirac **mass** entries are independent.
All complementary zeros are perturbatively stable while the exact premise
holds; equalities, ratios and phases are not protected
(`gates/700-799/DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md:198-242`).  This is a
complete texture basis, not a UV scalar/Yukawa completion.

## 7. Conflicts and branch-sufficiency matrix

| branch | local field ontology | total scalar/coupling deck lift | family/VEV alignment | counterterm-closed local basis | Majorana activation | spectrum/threshold profiles | adjudication |
|---|---:|---:|---:|---:|---:|---:|---|
| Gate 699/736 minimal | no | no | no | no scalar extension basis | no | no | exact texture theorem only |
| transferred `phi,Delta,Sigma` | finite-calculus fields only | no | no | no: finite spectral polynomial is not local EFT | carrier yes, activation no | no | vacuum has `Delta=0`; desired rank-one extrema are saddles |
| Gate-342 minimal matched EFT | yes for its declared fields | no | no | partial plus `V_ct` | explicitly absent | no | viable declared EFT, insufficient for unique RG/matching |
| Gate-347 `H15` completion | optional/mapping open | no | declared light rotation only | complete only post-breaking colour-singlet four-doublet sector | no | witness thresholds, not derived profiles | existence without predictivity |
| later `H15` portal/RG branch | conflicts with derived spectrum | no | no | no full parent potential | no | partial threshold rhetoric | cannot silently identify with Gate 347 |
| cap/two-sector branch | no common ontology | no | no | no | channel open only | spatial package `0/5` | numerical running not licensed |

The individual no-go statements in sections 4–5 are hard under their stated
representations and symmetry phase.  The failed finite-polynomial vacuum,
missing cap coefficients, optional mediator and nonpredictive `H15` fit are
contingent branch results.  The umbrella verdict remains record-level input
sufficiency, not impossibility of completion.

## 8. Hard versus contingent conclusions

**Hard under stated premises**

- no elementary `psi_R psi_R Delta` cubic for `Delta in (4,1,2)`;
- no `16_f16_f16_s` singlet for a scalar `16_s`;
- the four Gate-398 `45`/bidoublet Yukawa classes are absent;
- a nonzero charge-2 VEV has trivial `Z3` stabilizer;
- exact-deck neutral mass masks contain exactly two Majorana and three Dirac
  entries; and
- the present record cannot determine a unique deck-resolved action because
  required input columns are empty or conflicting.

**Contingent, repairable by new declared data**

- `Delta=0` is the global minimum only for the tested transferred polynomial;
- the Gate-347 general branch is viable but nonpredictive;
- the cap opens charge channels but has no normalized overlap/profile map;
- the two-sector `m12^2` and scalar thresholds are not derived;
- a neutral family-shifted VEV, charged coefficient line or explicitly broken
  deck phase can resolve the charged-VEV bookkeeping; and
- an added `(10,1,3)` or its conjugate according to Weyl convention (possibly
  inside a `126`), the dimension-five `RRDeltaDelta` carrier, or a
  reduced-symmetry brane operator can supply a gauge-invariant Majorana route.

## 9. Minimum author choices required to move O to a declared/closed branch

1. Select one scalar ontology, the light-Higgs identity and explicit
   exclusions/identifications among `sigma_g`, `nu/chi`, `phi/Phi`, `Delta`,
   `H15`, coset and Wilson modes.
2. For every active scalar, declare multiplicity, reality, kinetic
   normalization, `q_W`, `q_fam`, total `q_diag`, and which copy carries each
   VEV.
3. Select a gauge-invariant Majorana carrier: `RRDeltaDelta/Lambda` with its
   contraction/tensor, an added `(10,1,3)` or its conjugate according to Weyl
   convention (possibly inside a `126`), or a reduced-symmetry brane operator.
   Retire the bare linear `y_M<nu_R>` relation if none is supplied.
4. Select the post-VEV deck realization: a neutral family-shifted VEV, a
   charged coefficient line with an explicit Ward identity, or a broken deck
   phase with its former exact zeros withdrawn.
5. Freeze a counterterm-closed operator basis at a stated EFT dimension and
   symmetry phase.
6. Supply the full spectrum, scalar rotations and threshold order, including
   heavy scalar and Majorana Takagi blocks.
7. Fix field/operator normalization and the renormalization and threshold-
   matching schemes.
8. Give matching-scale boundary values and distinguish dimension-one `m_D`
   entries from dimensionless `Y_nu` couplings.

Completing 1–5 yields a reproducible **declared model** suitable for symbolic
RG work.  Completing 6–8 as well yields the inputs needed for thresholded
numerical matching.  A derivation claim additionally requires provenance for
each chosen datum; this gate does not manufacture it.

## 10. Reproduction and sealed payload

Run from the v94 repository root:

```text
python scripts/740_scalar_higgs_spurion_ledger.py
```

Expected result after sealing: all checks pass.  The certificate uses only the
Python standard library.  It locates each source sentence uniquely, verifies
the two charge masks and VEV stabilizer, proves the continuous no-cubic centre
and `SU(2)` tests, checks independence of the four projector monomials, pins
the continuous Yukawa census, and verifies that no recorded branch meets all
sufficiency columns.

Pre-integration payload (retained as an audit trace; no longer the active
machine-readable block):

```json-old
{"canon_edited":false,"charged_nuR_collision":{"charge_convention":"the two Z3 actions are distinct; total fermion charge is the committed diagonal sum c_i=c_gauge+q_i","committed_mass_mask":[[false,true,false],[true,false,false],[false,false,true]],"family_shifted_charges":[2,0,1],"one_scalar_cubic_mask":[[false,false,true],[false,true,false],[true,false,false]],"possible_escapes_not_committed":["select the q=1 family copy so the scalar component is deck neutral","supply an equivariant kR/coupling line with the required charge and redo the broken-phase Ward identity","declare deck broken below the VEV and withdraw exact-deck zero protection there"],"scalar_component_charge":2,"vev_stabilizer":[0]},"complete_branch":null,"continuous_yukawa_basis":{"chi_mediator_component_patterns":6,"forbidden_patterns":["45.45.Phi","45.45.H15","16.45.Phi","16.45.H15","psi_R.psi_R.Delta","16_f.16_f.16_s"],"phi_h15_singlet_patterns":2},"critical_source_lines":{"ax_phys":{"line":97,"path":"canon/FOUNDATION_CONTRACT_v94.md"},"bv_trace_removed":{"line":7,"path":"gates/200-299/CLASSICAL_BV_CLOSURE_GATE_v94.md"},"composite_majorana":{"line":51,"path":"gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md"},"distinct_z3_actions":{"line":114,"path":"scripts/155_phase2b_z3_centre_forcing.py"},"gate306_direction":{"line":5,"path":"gates/300-399/POINTED_MCKAY_MAJORANA_BRIDGE_COMPLETION_v94.md"},"i3_identification_input":{"line":3284,"path":"canon/CURRENT_STATE_LEDGER.md"},"kr_input":{"line":54,"path":"gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md"},"majorana_absent":{"line":390,"path":"gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md"},"mr_vev_formula":{"line":9008,"path":"paper/sm_from_lorentzian_metrics_standalone_clean.tex"},"no_cubic":{"line":27,"path":"gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md"},"nu_r_scalar_charge":{"line":23134,"path":"paper/sm_from_lorentzian_metrics_standalone_clean.tex"},"scalar_missing":{"line":105,"path":"gates/700-799/DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md"},"spatial_absent":{"line":133,"path":"gates/400-499/SELECTED_SPATIAL_OPERATOR_PACKAGE_GATE_v94.md"},"two_z3_total_charge":{"line":32536,"path":"paper/sm_from_lorentzian_metrics_standalone_clean.tex"}},"exit":"O","field_rows":19,"gate":740,"hard_obstruction":"no single committed branch fixes scalar identity, deck charges, family/VEV alignment, a renormalization-closed operator basis, Majorana activation, and physical threshold/profile data","higher_dimensional_basis":{"majorana_first_carrier":"Sym^2(2,4)=(3,10)+(1,6), hence psi_R psi_R Delta Delta","projector_monomials":["1","R_Delta/Lambda_*^2","C_Delta/Lambda_*^2","R_Delta C_Delta/Lambda_*^4"],"rank":4},"ledger_sha256":"13ab05e0309702012890147da47186a285fd5ecdcec1f636668a426bbf47317b","minimum_author_choices":["select one scalar ontology, the light-Higgs identity, and explicit exclusions/identifications among sigma_g, nu/chi, phi/Phi, Delta, H15, coset and Wilson modes","declare multiplicity, reality, kinetic normalization, q_W, q_fam, q_diag, and the VEV-carrying copy for every active scalar","select a gauge-invariant Majorana carrier: RRDeltaDelta/Lambda with its tensor, an added (10,1,3) or its conjugate according to Weyl convention, possibly inside a 126, or a reduced-symmetry brane operator; retire the bare linear yM<nu_R> formula if no such carrier is supplied","choose the post-VEV deck realization: neutral family-shifted VEV, charged coefficient line, or explicitly broken deck","freeze a counterterm-closed operator basis at a stated EFT dimension and symmetry phase","supply the full spectrum, scalar rotations and threshold order, including heavy-scalar and Majorana Takagi blocks","fix field/operator normalization plus renormalization and threshold-matching schemes","provide boundary values at the matching scale and distinguish dimension-one m_D entries from dimensionless Y_nu couplings"],"not_a_no_go":"consistent declared completions exist; the obstruction is to deriving or running one unique deck-resolved dynamics from the present record","scope":"provenance-complete scalar/Higgs/VEV/spurion/Yukawa ledger and actually licensed invariant subsets","source_bundle_sha256":"b89046cb9fdf74f87111131c8b7b87ef278398704395b1007b1c718b6020e64c","source_count":23,"source_line_map_sha256":"0edb22ee8aab4e57c645d1e13fd43935d044a0bb1b8f244ada26e242761026c2","source_needles":54,"spurion_rows":9,"status_edited":false}
```

Canonical sealed payload after append-only canon integration (one line, sorted
keys, compact JSON):

```json
{"canon_edited":false,"charged_nuR_collision":{"charge_convention":"the two Z3 actions are distinct; total fermion charge is the committed diagonal sum c_i=c_gauge+q_i","committed_mass_mask":[[false,true,false],[true,false,false],[false,false,true]],"family_shifted_charges":[2,0,1],"one_scalar_cubic_mask":[[false,false,true],[false,true,false],[true,false,false]],"possible_escapes_not_committed":["select the q=1 family copy so the scalar component is deck neutral","supply an equivariant kR/coupling line with the required charge and redo the broken-phase Ward identity","declare deck broken below the VEV and withdraw exact-deck zero protection there"],"scalar_component_charge":2,"vev_stabilizer":[0]},"complete_branch":null,"continuous_yukawa_basis":{"chi_mediator_component_patterns":6,"forbidden_patterns":["45.45.Phi","45.45.H15","16.45.Phi","16.45.H15","psi_R.psi_R.Delta","16_f.16_f.16_s"],"phi_h15_singlet_patterns":2},"critical_source_lines":{"ax_phys":{"line":102,"path":"canon/FOUNDATION_CONTRACT_v94.md"},"bv_trace_removed":{"line":7,"path":"gates/200-299/CLASSICAL_BV_CLOSURE_GATE_v94.md"},"composite_majorana":{"line":51,"path":"gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md"},"distinct_z3_actions":{"line":114,"path":"scripts/155_phase2b_z3_centre_forcing.py"},"gate306_direction":{"line":5,"path":"gates/300-399/POINTED_MCKAY_MAJORANA_BRIDGE_COMPLETION_v94.md"},"i3_identification_input":{"line":3305,"path":"canon/CURRENT_STATE_LEDGER.md"},"kr_input":{"line":54,"path":"gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md"},"majorana_absent":{"line":390,"path":"gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md"},"mr_vev_formula":{"line":9008,"path":"paper/sm_from_lorentzian_metrics_standalone_clean.tex"},"no_cubic":{"line":27,"path":"gates/300-399/CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md"},"nu_r_scalar_charge":{"line":23134,"path":"paper/sm_from_lorentzian_metrics_standalone_clean.tex"},"scalar_missing":{"line":105,"path":"gates/700-799/DECK_Z3_LOCAL_BRST_COHOMOLOGY_GATE_v94.md"},"spatial_absent":{"line":133,"path":"gates/400-499/SELECTED_SPATIAL_OPERATOR_PACKAGE_GATE_v94.md"},"two_z3_total_charge":{"line":32536,"path":"paper/sm_from_lorentzian_metrics_standalone_clean.tex"}},"exit":"O","field_rows":19,"gate":740,"hard_obstruction":"no single committed branch fixes scalar identity, deck charges, family/VEV alignment, a renormalization-closed operator basis, Majorana activation, and physical threshold/profile data","higher_dimensional_basis":{"majorana_first_carrier":"Sym^2(2,4)=(3,10)+(1,6), hence psi_R psi_R Delta Delta","projector_monomials":["1","R_Delta/Lambda_*^2","C_Delta/Lambda_*^2","R_Delta C_Delta/Lambda_*^4"],"rank":4},"ledger_sha256":"13ab05e0309702012890147da47186a285fd5ecdcec1f636668a426bbf47317b","minimum_author_choices":["select one scalar ontology, the light-Higgs identity, and explicit exclusions/identifications among sigma_g, nu/chi, phi/Phi, Delta, H15, coset and Wilson modes","declare multiplicity, reality, kinetic normalization, q_W, q_fam, q_diag, and the VEV-carrying copy for every active scalar","select a gauge-invariant Majorana carrier: RRDeltaDelta/Lambda with its tensor, an added (10,1,3) or its conjugate according to Weyl convention, possibly inside a 126, or a reduced-symmetry brane operator; retire the bare linear yM<nu_R> formula if no such carrier is supplied","choose the post-VEV deck realization: neutral family-shifted VEV, charged coefficient line, or explicitly broken deck","freeze a counterterm-closed operator basis at a stated EFT dimension and symmetry phase","supply the full spectrum, scalar rotations and threshold order, including heavy-scalar and Majorana Takagi blocks","fix field/operator normalization plus renormalization and threshold-matching schemes","provide boundary values at the matching scale and distinguish dimension-one m_D entries from dimensionless Y_nu couplings"],"not_a_no_go":"consistent declared completions exist; the obstruction is to deriving or running one unique deck-resolved dynamics from the present record","scope":"provenance-complete scalar/Higgs/VEV/spurion/Yukawa ledger and actually licensed invariant subsets","source_bundle_sha256":"175364940013417ad97f7f37b061c2ba1ea738b8ae608ed0a1cb85f6597360ae","source_count":23,"source_line_map_sha256":"45ab45d444b7d7d71aa8022915647e0725212b281579b7d9ea6c97788779ff7e","source_needles":54,"spurion_rows":9,"status_edited":false}
```

`PAYLOAD_SHA256 = bfee18532efbe7ed3e9a48ebdbf2f7d7eb6ee60a2bd8d988cf44f536c3e168fd`  
`COMMON_ID = sc740-bfee18532efbe7ed3e9a`

No canon, global ledger, workplan or STATUS file was edited by this gate.
