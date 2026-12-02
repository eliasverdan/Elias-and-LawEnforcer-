# Gate 726: programme bath application III -- the resonant window and the reheating floor (v94)

## 0. Registered question, premise correction, and expected verdict

Gate 725's squeeze verdict was framed against the reheating window
\(T_{\rm rh}\in[0.98,2.32]\times10^9\) GeV.  That window was Gate 485's
output, and script 486 (`M_EFF_DERIVATION_GATE_v94.md`) had already
closed the anomaly-tower synthesis negative on 2026-08-05: the derived
`M_eff = 1.212e14 GeV` fired both registered kills (**EXIT M3, DEAD**),
and 485's concordance "was conditional on a window" the derived number
does not reach.  **The premise correction registered here:** the
surviving committed constraint is the monolith's predating cosmological
input \(T_{\rm rh}\sim10^9\)--\(10^{11}\) GeV (required jointly by
leptogenesis and \(\rho_3\) dark-matter production); the narrow window
carries no surviving derivation, and row `S43-ETABARYON`'s premise is
annotated accordingly in the propagation turn.  Gate 726 then asks:
**over the surviving committed window, what does the committed texture
require of \(T_{\rm rh}\), and can the resonant pseudo-Dirac channel
reach the observed \(\eta_B\)?**  Preregistered findings, frozen from
the prototype before evaluation:

1. **The hierarchical floor.**  With the stability-controlled
   efficiency (exponential integrator; the prior RK4 was unstable for
   \(z_{\rm rh}\lesssim1.3\) and is superseded), \(\kappa(z_{\rm rh})\)
   is monotone decreasing with saturation
   \(\kappa_{\rm sat}=0.0864\in[0.083,0.090]\).  The hierarchical
   \(M_{ee}\) channel at the Davidson--Ibarra ceiling is viable **iff**
   \(M_{ee}\gtrsim4.6\times10^9\) GeV (the mass where the required
   efficiency equals saturation; \(M_{ee}=3\times10^9\) is dead at any
   \(T_{\rm rh}\)) **and** \(T_{\rm rh}\) exceeds the derived floor:

   | \(M_{ee}\) (GeV) | required \(\kappa\) | \(z_*\) | \(T_{\rm rh}\) floor (GeV) |
   |---|---|---|---|
   | 5.6e9 | 7.03e-2 | 1.33 | 4.22e9 |
   | 1e10  | 3.94e-2 | 2.37 | 4.23e9 |
   | 2e10  | 1.97e-2 | 3.20 | 6.26e9 |
   | 5e10  | 7.88e-3 | 4.08 | 1.23e10 |
   | 1e11  | 3.94e-3 | 4.67 | 2.14e10 |

   The floor minimum is **\(T_{\rm rh}\ge4.2\times10^9\) GeV** (at
   \(M_{ee}\approx5.6\)--\(10\times10^9\)) -- a derived structural
   constraint strictly inside the surviving committed window.
2. **The CP-triviality theorem.**  A heavy-sector Z3-breaking spurion
   alone (\(\mu e^{i\varphi}\) in \(M_{\tau\tau}\) or \(M_{\mu\mu}\))
   is CP-trivial: every texture entry of \(m_D\) has a private row and
   column, so the constructive rephasing
   \(\alpha=-\arg M_{\tau\tau}/2\), \(\beta=-\arg M_{\tau\mu}-\alpha\),
   \(\gamma=-\arg M_{ee}/2\) plus row phases renders every coupling
   real: the resonant asymmetry vanishes identically (numerically
   \(|\varepsilon|<10^{-15}\) over the frozen scan; measured
   \(8\times10^{-20}\)).  **Leptogenesis from this texture requires
   Z3 breaking in the Dirac sector.**
3. **The Dirac-side resonant window.**  With a single Dirac spurion
   \(d_D e^{i\psi}\) in the Z3-forbidden \((e_L,\mu_R)\) slot
   calibrated to the committed solar lifting
   (\(\delta_{\rm sol}=\Delta m^2_{21}/2m_3^2=1.27\times10^{-2}\),
   \(d_D/\sqrt{bc}\in[3\times10^{-3},1.2\times10^{-2}]\): a
   perturbative breaking), and the heavy splitting \(\mu\) free below
   \(10^{-4}M\): the exact perturbed-Takagi resonant asymmetry
   (Pilaftsis self-energy form, regulator \(M_i\Gamma_j\), scheme band
   declared \([1/2,2]\)) reaches, on the frozen scan lattice,
   \(\varepsilon_{\max}(r{=}3)=5.4\times10^{-3}\in[4.5,6.5]\times10^{-3}\)
   (and the mirror at \(r=1/3\)), while \(r=1\) is texture-suppressed
   (\(\varepsilon_{\max}\le10^{-6}\)).  With the pair-channel washout
   (\(K_{\rm tot}=(m_3/m_*)(r{+}1/r)\); \(\kappa=1.52\times10^{-3}\) at
   \(r{=}1\), \(8.6\times10^{-4}\) at \(r{=}3\), flat for
   \(z_{\rm rh}\le4.3\) and \(\ge6\times10^{-4}\) at
   \(z_{\rm rh}=10.2\)), the ceiling of
   \(\eta_B/\eta_B^{\rm obs}\) is \(110\in[80,140]\) at \(|r-1|\sim
   O(1)\): **the resonant channel reaches the observed asymmetry with
   two orders of margin**, its required asymmetry
   \(\varepsilon_{\rm req}=4.9\times10^{-5}\in[4.5,5.3]\times10^{-5}\)
   sitting far below the ceiling, and its reheating floor is only
   \(T_{\rm rh}\gtrsim M/10\) -- essentially the whole committed
   window.
4. **What remains free.**  The Dirac-spurion phases \((\psi,\varphi)\)
   and the ratio \(r=|b/c|\) are underived (the assignment ambiguity
   the monolith leaves open); the resonant verdict is a ceiling-and-
   requirement map over them, not a prediction.  The heavy splitting
   \(\mu\) is bounded but not fixed.

The preregistered expected verdict is

> **EXIT F -- TWO ROUTES WITH DERIVED FLOORS: OVER THE SURVIVING COMMITTED REHEATING WINDOW, THE HIERARCHICAL CHANNEL IS VIABLE ONLY FOR M_EE ABOVE 4.6E9 GEV WITH T_RH ABOVE THE DERIVED FLOOR CURVE (MINIMUM 4.2E9 GEV); HEAVY-SECTOR Z3 BREAKING ALONE IS CP-TRIVIAL (THEOREM), SO LEPTOGENESIS REQUIRES DIRAC-SECTOR Z3 BREAKING; AND THE DIRAC-SIDE RESONANT PAIR CHANNEL, CALIBRATED TO THE COMMITTED SOLAR LIFTING, REACHES THE OBSERVED ETA_B WITH TWO ORDERS OF MARGIN AND A REHEATING FLOOR NEAR M/10 -- THE BARYON CHAIN IS VIABLE INSIDE THE COMMITTED CONSTRAINTS, WITH THE BREAKING PHASES AND THE B/C RATIO AS THE REMAINING FREEDOM; S43'S NARROW-WINDOW PREMISE IS CORRECTED PER SCRIPT 486'S DEATH.**

No \(\eta_B\) prediction is asserted; no CP phase is derived.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique
canonical payload, for Gates 724 and 725, and the note and script
bytes (no canonical payload: pre-payload era) of script 486's
`M_EFF_DERIVATION_GATE_v94.md`.  The monolith's committed window and
the current-state ledger's narrow-window record are quoted by verbatim
needles (presence-checked, not byte-pinned).

Exactly one Gate-726 note and one `726_*.py` executable may exist.
No `canon/eta_floor_witness.json` may be present; its appearance makes
this certificate EXIT X.

## 2. Frozen numerical battery

- **integrator:** the exponential (unconditionally stable) update
  \(y_{n+1}=ye^{-\lambda h}+hg\varphi_1(\lambda h)\) for
  \(y=N_N-N_N^{\rm eq}\) with \(\lambda=zD\),
  \(g=-dN^{\rm eq}/d\ln z=0.375z^3K_1\), and the analogous washout
  update for \(N_{B-L}\); midpoint Bessel kernels, 2000 log-steps to
  \(z_{\rm end}=40\); validation: reproduces Gate 725's frozen
  \(\kappa(1.293)=7.12\times10^{-2}\) and
  \(\kappa(4.31)=6.08\times10^{-3}\) within 2% and agrees at
  \(z_{\rm rh}=10.2\) within 25% (deep-suppressed tail); step-doubling
  \(\le10^{-3}\); \(\kappa(z_{\rm rh})\) monotone decreasing on the
  frozen grid \(z_{\rm rh}\in\{0.05,0.2,0.5,1.0,1.3,1.6,2.2,3.0\}\);
- **floors:** each frozen \((M,z_*)\) row verified by
  \(|\kappa(z_*)-\kappa_{\rm req}(M)|\le5\%\,\kappa_{\rm req}\); the
  non-viability of \(M=3\times10^9\)
  (\(\kappa_{\rm req}=0.131>\kappa_{\rm sat}\)); the viability-edge
  mass \(M_{\min}=3\times10^9\cdot0.1313/\kappa_{\rm sat}
  \in[4.3,4.9]\times10^9\) GeV;
- **Takagi controls:** exact orthogonal-complement construction; the
  off-diagonal of \(U^TM_RU\) below \(10^{-8}M\) at every scan point;
  singular values against the closed form
  \(\sigma_\pm^2=M^2+\mu^2/2\pm\mu\sqrt{M^2+\mu^2/4}\) (real case)
  within \(10^{-10}\);
- **CP-triviality:** the constructive rephasing leaves every entry
  real within \(10^{-13}\) at three random phase draws;
  \(|\varepsilon|<10^{-15}\) over the frozen single-spurion scan
  (\(r\in\{3,1/3\}\), both scenarios, \(\mu/M\in\{3\times10^{-3},
  10^{-2},3\times10^{-2}\}\), \(\varphi\in\{0.4,1.1,2.3\}\));
- **two-spurion ceiling:** \(d_D\) calibrated per \(\psi\) by
  bisection to \(\delta_{\rm sol}\) within \(10^{-6}\); the frozen
  lattice \(\psi,\varphi\in\{k\pi/8\}\), scenarios
  \(\{\tau\tau,\mu\mu\}\), \(\mu/\Gamma_0\in\{0.3,1,3,10,100\}\);
  ceiling brackets as in section 0; pair-efficiency brackets
  \(\kappa(K{=}101)\in[1.4,1.7]\times10^{-3}\) and
  \(\kappa(K{=}168)\in[0.78,0.95]\times10^{-3}\) on the plateau, both
  \(\ge6\times10^{-4}\) at \(z_{\rm rh}=10.2\);
- **map verdicts:** \(\varepsilon_{\rm req}\) and the
  \(\eta/\eta^{\rm obs}\) ceiling brackets of section 0; the
  \(r=1\) suppression.

## 3. What the result does and does not close

Gate 726 positively establishes: the premise correction; the
stability-controlled hierarchical floor curve with its viability-edge
mass; the CP-triviality theorem for heavy-sector breaking; the
Dirac-side resonant ceiling-and-requirement map under the committed
solar-lifting calibration; the two-route verdict.

It does not establish: any \(\eta_B\) prediction; the values of the
breaking phases, the \(b/c\) ratio, or the heavy splitting \(\mu\);
the microscopic origin of the Dirac-sector Z3 breaking (the named
successor: the deck-sector mechanism that generates the forbidden
entry); flavour-resolved refinements beyond the declared \([1/2,2]\)
bands (efficiency and regulator); any change to `S18-RESLINE`,
`S23-RESMEAS`, `S3-LOR`, `S5-BVOPEN`.

## 4. Registered exits

- **EXIT F -- two routes with derived floors:** the expected exit.
- **EXIT N -- map failure:** a floor, ceiling or verdict bracket
  fails.
- **EXIT O -- control failure:** an integrator validation, Takagi
  control or rephasing residual fails.
- **EXIT X -- integrity or scope failure.**

## 5. Hard kills

- **K1:** assert an \(\eta_B\) prediction or a derived phase.
- **K2:** treat the dead narrow window as a constraint, or edit
  Gate 725's note.
- **K3:** derive the floors with the superseded unstable integrator.
- **K4:** allow a witness JSON to auto-upgrade this frozen gate.

## 6. Executable certificate obligations

The standard-library executable must independently check at least:
collision freedom and the envelope; the dependency pins (724/725 with
payloads, 486 bytes-only) with the death, conditional-window,
no-knob and monolith needles; the integrator validation battery; the
floor verifications and the viability-edge mass; the Takagi and
rephasing controls; the single-spurion noise bound; the calibrated
two-spurion ceiling and pair-efficiency brackets; the requirement and
margin verdicts; the scope denials; the attribution-conditional
`S44-ETAFLOOR` scan; reachable F/N/O/X branches; the canonical
payload, mutations, hashes, tail and EOF.

## 7. Primary-source and scope register

- A. Pilaftsis, arXiv:hep-ph/9707235: the resonant self-energy CP
  asymmetry with regulator \(M_i\Gamma_j\); the scheme band
  \([1/2,2]\) is declared, not derived.
- NuFIT/PDG: \(\Delta m^2_{21}=7.42\times10^{-5}\) eV\(^2\), entering
  only through \(\delta_{\rm sol}\).
- Script 486 / `M_EFF_DERIVATION_GATE_v94.md`: the death of the
  anomaly-tower synthesis (**EXIT M3, DEAD**, `M_eff = 1.212e14 GeV`,
  "No knob exists"), quoted as the premise correction's source.
- The monolith's committed window (`$10^{9}$--$10^{11}$~GeV`,
  "cosmological input") and Gates 724/725: internal.

## 8. Canonical payload contract

The unique canonical JSON object must record at least:

```text
gate, exit, scope, premise_correction, surviving_window,
integrator_note, kappa_saturation, hierarchical_floor_table,
floor_minimum, viability_edge_mass, cp_triviality_theorem,
dirac_breaking_required, spurion_calibration, resonant_ceiling,
resonant_requirement, resonant_margin, r1_suppression,
pair_efficiency, resonant_floor, remaining_freedom, successor,
eta_B_predicted, physical_rate_derived, rate_correction_applied,
Gate705_normalization_closed, S18_RESLINE_closed, S23_RESMEAS_closed,
S3_LOR_closed, S5_BVOPEN_closed, selected_vacuum, new_row
```

On EXIT F the proposed new row is `S44-ETAFLOOR [COND]`, with the
phase, ratio, splitting and breaking-origin fields open.

## 9. Canon consequence and next admissible gate

If EXIT F survives evaluation, the restricted canon consequence is:

> The baryon chain is viable inside the surviving committed
> constraints, and its requirements are now derived: the hierarchical
> channel needs \(M_{ee}\gtrsim4.6\times10^9\) GeV and
> \(T_{\rm rh}\ge4.2\times10^9\) GeV (the derived floor curve); the
> resonant pair channel -- which exists **only** if the deck Z3
> symmetry breaks in the Dirac sector, heavy-sector breaking being
> CP-trivial by theorem -- reaches the observed \(\eta_B\) with two
> orders of margin once the Dirac spurion supplies the committed solar
> lifting, and needs only \(T_{\rm rh}\gtrsim M/10\).  Gate 725's
> squeeze is re-scoped: its narrow window was the dead synthesis's
> output (script 486), and the squeeze statement survives only as the
> restriction of these maps to that historical window.  The breaking
> phases, the \(b/c\) ratio and the microscopic origin of the
> Dirac-sector breaking are the named remaining freedom.

The next admissible gate is the deck-sector origin of the Dirac Z3
breaking.

Do not propagate canon in Gate 726's implementation turn.  A later
propagation turn may name the proposed row only while quoting this
certificate's common semantic ID.

## 10. Evaluation record

Registration frozen 2026-08-26.  The registration prefix has SHA-256
`abe1294df97d7394aafe116d74fae6081f6257fb5c19421f8026c6994b583ac2`,
pinned inside `scripts/726_resonant_window_reheating_floor.py`, which
pins the note and script bytes and the unique canonical payloads of
Gates 724 and 725, and the note and script bytes of script 486.

### 10.1 Registered sources and the premise correction

Script 486's `M_EFF_DERIVATION_GATE_v94.md` records **EXIT M3, DEAD**
with the derived `M_eff = 1.212e14 GeV`: the anomaly-tower synthesis
CLOSES NEGATIVE ("No knob exists"), and 485's concordance -- the
source of Gate 725's narrow window -- "was conditional on a window"
the derived number does not reach.  The surviving committed constraint
is the monolith's predating reheating input
`$10^{9}$--$10^{11}$~GeV` (a "cosmological input" required jointly by
leptogenesis and dark-matter production).  The resonant asymmetry is
sourced to A. Pilaftsis, `arXiv:hep-ph/9707235` (self-energy form,
regulator \(M_i\Gamma_j\), scheme band declared); the solar splitting
to `Delta m^2_21 = 7.42e-5 eV^2` (NuFIT/PDG); Gate 725 supplies the
requirement map `eps_req = eta_obs/(0.01460 kappa)`.

### 10.2 Floors, theorem, ceiling

The exponential integrator reproduces Gate 725's frozen efficiencies
within 2% (\(\kappa(1.293)=7.124\times10^{-2}\)) with step-doubling
\(3\times10^{-5}\), and supersedes the prior RK4 (unstable below
\(z_{\rm rh}\approx1.3\)).  Saturation \(\kappa_{\rm sat}=0.0864\);
the floor table verifies within 5% with minimum
\(T_{\rm rh}\ge4.22\times10^9\) GeV and viability-edge mass
\(M_{ee}=4.56\times10^9\) GeV (\(M=3\times10^9\) dead at any
\(T_{\rm rh}\)).  The CP-triviality theorem holds: the constructive
rephasing renders every coupling real within \(10^{-13}\), and the
single-spurion scan gives \(|\varepsilon|\le8.3\times10^{-20}\).  The
Dirac-side two-spurion ceiling, calibrated to
\(\delta_{\rm sol}=1.27\times10^{-2}\), reaches
\(\varepsilon_{\max}(r{=}3)=5.39\times10^{-3}\) (mirror at \(r=1/3\);
\(r=1\) suppressed to \(2.3\times10^{-7}\)); with the pair
efficiencies (\(1.52\times10^{-3}\) and \(8.56\times10^{-4}\), both
above \(6\times10^{-4}\) at \(z_{\rm rh}=10.2\)) the requirement is
\(\varepsilon_{\rm req}=4.90\times10^{-5}\) and the ceiling margin is
\(\eta_B/\eta_B^{\rm obs}=110\).

### 10.3 Verdict

All fifteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT F -- TWO ROUTES WITH DERIVED FLOORS: OVER THE SURVIVING COMMITTED REHEATING WINDOW, THE HIERARCHICAL CHANNEL IS VIABLE ONLY FOR M_EE ABOVE 4.6E9 GEV WITH T_RH ABOVE THE DERIVED FLOOR CURVE (MINIMUM 4.2E9 GEV); HEAVY-SECTOR Z3 BREAKING ALONE IS CP-TRIVIAL (THEOREM), SO LEPTOGENESIS REQUIRES DIRAC-SECTOR Z3 BREAKING; AND THE DIRAC-SIDE RESONANT PAIR CHANNEL, CALIBRATED TO THE COMMITTED SOLAR LIFTING, REACHES THE OBSERVED ETA_B WITH TWO ORDERS OF MARGIN AND A REHEATING FLOOR NEAR M/10 -- THE BARYON CHAIN IS VIABLE INSIDE THE COMMITTED CONSTRAINTS, WITH THE BREAKING PHASES AND THE B/C RATIO AS THE REMAINING FREEDOM; S43'S NARROW-WINDOW PREMISE IS CORRECTED PER SCRIPT 486'S DEATH.**

The registered canonical payload:

```json
{"Gate705_normalization_closed":false,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"cp_triviality_theorem":"a heavy-sector Z3-breaking spurion alone is CP-trivial: every m_D texture entry has a private row and column, so the constructive rephasing renders all couplings real; |eps| < 1e-15 verified over the frozen scan","dirac_breaking_required":"leptogenesis from the committed texture requires Z3 breaking in the Dirac sector","eta_B_predicted":false,"exit":"F","floor_minimum":"T_rh >= 4.2e9 GeV, attained at M_ee = 5.6..10e9 GeV","gate":726,"hierarchical_floor_table":"T_rh floors at the DI ceiling: 4.22e9 (M=5.6e9), 4.23e9 (1e10), 6.26e9 (2e10), 1.23e10 (5e10), 2.14e10 (1e11) GeV","integrator_note":"the prior RK4 solver was unstable for z_rh < 1.3 (stiff relaxation tail) and is superseded by the exponential integrator; all Gate-725 frozen values reconfirmed within 2%","kappa_saturation":"kappa_sat = 0.0864 in [0.083, 0.090]; kappa(z_rh) monotone decreasing","new_row":"S44-ETAFLOOR [COND]","pair_efficiency":"kappa(K_tot=101) = 1.52e-3, kappa(K_tot=168) = 8.6e-4, flat for z_rh <= 4.3 and >= 6e-4 at z_rh = 10.2","physical_rate_derived":false,"premise_correction":"Gate 725's narrow window [0.98, 2.32]e9 GeV was Gate 485's output; script 486 closed that synthesis negative (EXIT M3, M_eff = 1.212e14 GeV): the surviving committed constraint is the monolith's predating T_rh ~ 1e9-1e11 GeV cosmological input","r1_suppression":"at |b| = |c| the texture-Im factor (|c|^2-|b|^2) vanishes and the ceiling collapses","rate_correction_applied":false,"remaining_freedom":"the breaking phases (psi, phi), the ratio r = |b/c|, the heavy splitting mu below 1e-4 M, and the microscopic origin of the Dirac-sector Z3 breaking","resonant_ceiling":"eps_max(r=3) = 5.4e-3 in [4.5, 6.5]e-3 on the frozen lattice (mirror at r=1/3); r=1 texture-suppressed below 1e-6","resonant_floor":"T_rh >= ~M/10: the resonant channel is viable over essentially the whole surviving committed window","resonant_margin":"eta/eta_obs ceiling = 110 in [80, 140]: the resonant channel reaches the observed asymmetry with two orders of margin at |r-1| ~ O(1)","resonant_requirement":"eps_req = 4.9e-5 in [4.5, 5.3]e-5 with the pair-channel efficiency","scope":"the resonant window and the reheating floor: premise correction per script 486, hierarchical floor curve, CP-triviality theorem, Dirac-side resonant ceiling under the committed solar lifting","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","spurion_calibration":"d_D e^{i psi} in the forbidden (e_L, mu_R) slot calibrated to delta_sol = Dm2_21/(2 m_3^2) = 1.27e-2; d_D/sqrt(bc) in [3e-3, 1.2e-2]: perturbative","successor":"the deck-sector origin of the Dirac Z3 breaking","surviving_window":"T_rh in [1e9, 1e11] GeV, required jointly by leptogenesis and rho_3 dark-matter production","viability_edge_mass":"the hierarchical channel is dead at any T_rh below M_ee = 4.6e9 GeV in [4.3, 4.9]e9 (M = 3e9 requires kappa = 0.131 > saturation)"}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `abe1294df97d7394aafe116d74fae6081f6257fb5c19421f8026c6994b583ac2`;
- evaluation-proof SHA-256: `c9358c089510355e3324e52dd22057cb09663a3e2f9e8deefe117e7dddf6d4ae`;
- script SHA-256: `eac8ed3cf273cd9a2f68b45039fe7010ad5651034ef524f07160b46890d30245`;
- payload SHA-256: `34c9e74c6ea0aa35b2c9c9d0d677e443d767fec2c1b13e4c4b72e4f10d8a3058`;
- common semantic ID: `sc726-34c9e74c6ea0aa35b2c9`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT F -- TWO ROUTES WITH DERIVED FLOORS: OVER THE SURVIVING COMMITTED REHEATING WINDOW, THE HIERARCHICAL CHANNEL IS VIABLE ONLY FOR M_EE ABOVE 4.6E9 GEV WITH T_RH ABOVE THE DERIVED FLOOR CURVE (MINIMUM 4.2E9 GEV); HEAVY-SECTOR Z3 BREAKING ALONE IS CP-TRIVIAL (THEOREM), SO LEPTOGENESIS REQUIRES DIRAC-SECTOR Z3 BREAKING; AND THE DIRAC-SIDE RESONANT PAIR CHANNEL, CALIBRATED TO THE COMMITTED SOLAR LIFTING, REACHES THE OBSERVED ETA_B WITH TWO ORDERS OF MARGIN AND A REHEATING FLOOR NEAR M/10 -- THE BARYON CHAIN IS VIABLE INSIDE THE COMMITTED CONSTRAINTS, WITH THE BREAKING PHASES AND THE B/C RATIO AS THE REMAINING FREEDOM; S43'S NARROW-WINDOW PREMISE IS CORRECTED PER SCRIPT 486'S DEATH**.
