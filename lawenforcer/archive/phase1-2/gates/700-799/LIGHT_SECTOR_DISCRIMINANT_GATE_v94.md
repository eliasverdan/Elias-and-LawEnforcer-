# LIGHT-SECTOR DISCRIMINANT GATE (v94)

**Gate 728.  Programme bath application V: what the light neutrino
sector says about the Dirac share of the deck-Z3 breaking.**

Registered 2026-08-26.  Evaluation script:
`scripts/728_light_sector_discriminant.py` (Pending Script 728).
Proposes row `S46-NUDISCRIM [COND]`.

---

## 1. Purpose

Gate 727 proved that the observed baryon asymmetry is reachable by the
committed content **iff the solar lifting of the pseudo-Dirac pair is
Dirac-dominated** (`x_D >~ 0.7`), where `x_D` is the share of the
lifting carried by the radiative Dirac image (the pair-slot spurion at
`(tau_L, P_1)`) as against the heavy Majorana diagonals
(`delta M_tautau, delta M_mumu`).  The share is the single remaining
microscopic unknown of the baryon chain.  This gate asks the only
data-facing question available at this point: **does the light
neutrino sector -- the committed observables
\(\sin^2\theta_{13},\ \sin^2\theta_{23},\ m_{\beta\beta},\ \Sigma\) --
discriminate, constrain, or remain silent on \(x_D\)?**

Concretely, the same exact-seesaw machinery that carries the committed
texture is exercised with the solar lifting shared between the two
committed channels at every ratio, calibrated so that the physical
pair splitting always equals the committed
\(\delta_{\rm sol}=\Delta m^2_{21}/(2m_3^2)\), and the induced shifts
of the four light observables are mapped against current experimental
resolution.

## 2. Registered sources and frozen inputs

**Monolith** (`paper/sm_from_lorentzian_metrics_standalone_clean.tex`,
needle-checked, never byte-pinned): the committed texture
(`prop:MR-texture`, `eq:mD-texture`); the radiative breaking origin at
order `\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)`
("These split the pseudo-Dirac pair by" few percent).

**Gate 725** (`ETA_B_TEXTURE_PROPAGATION_GATE_v94.md`): the committed
2+1 texture and the engine inputs `X_iso = 8.098e-4 eV`,
`P_pair = 0.054 eV`.

**Gate 726** (`RESONANT_WINDOW_REHEATING_FLOOR_GATE_v94.md`): the
one-spurion CP-triviality theorem (its light-sector echo is checked
here).

**Gate 727** (`DECK_Z3_BREAKING_ORIGIN_GATE_v94.md`): the Dirac-share
parametrization, the Dirac-dominance requirement, and the committed
solar cap `d_D/sqrt(bc) = 1.10e-2` (cross-gate regression target).

**Registered external inputs** (experimental scales, declared here):
\(\sigma(\sin^2\theta_{13}) = 5.8\times10^{-4}\) (NuFIT-class reactor
precision), \(\sigma(\sin^2\theta_{23}) = 2\times10^{-2}\)
(atmospheric octant-scale precision), and `PREDICTIONS_LEDGER` row 8's
scan support `m_bb in [0.00159, 0.00506] eV` (context anchor only --
its provenance is Gate 547's phase-sampled scan, not this texture's
baseline; no regression against it).

**Committed constants:** \(X_{\rm iso}=8.098\times10^{-4}\) eV,
\(P_{\rm pair}=0.054\) eV,
\(\delta_{\rm sol}=7.42\times10^{-5}/(2\cdot0.054^2)=1.2723\times10^{-2}\),
\(\sin^2\theta_{13}^{\rm committed}=0.0220\),
\(\sin\theta_\ell=\sqrt{2\times0.0220}\) (committed reactor--Cabibbo),
\(\sin^2\theta_{23}^{\rm committed}=0.48875\) (exact texture value
\(c_\ell^2\,q/(1-s_\ell^2 q)\) at \(q=1/2\)).

## 3. Construction

**Seesaw.**  Flavour rows \((e_L,\mu_L,\tau_L)\); heavy columns
\((E,P_1,P_2)\); \(M_R = M_{ee}\oplus\) antidiag\((M)\); baseline
\(m_D\) diagonal onto the committed slots so that the light matrix is
\(m[e,e]=X_{\rm iso}\), \(m[\mu,\tau]=P_{\rm pair}\).  Spurions:
Majorana \(\mu_1 e^{i\varphi_1},\ \mu_2 e^{i\varphi_2}\) on the
P-block diagonals with shape \(\mu_2/\mu_1 = 0.7\) (shape-scanned);
Dirac pair-slot \(d_P e^{i\psi_P}\sqrt{P}\) at \((\tau_L,P_1)\)
(Gate 727's slot); Dirac e-slot rider
\(d_E = \rho_E\, d_P\) at \((e_L,P_1)\) with phase \(\psi_E\).
Asymmetry \(r = b/c\) scanned over \(\{1/3, 1, 3\}\).

**Takagi.**  Exact, degenerate-safe: for complex symmetric
\(m = X+iY\), the real symmetric \(6\times6\)
\(H = [[X, Y],[Y, -X]]\) has \(\pm\sigma\) eigenpairs; the
\(+\sigma\) eigenvectors \((u;w)\) give \(v=u+iw\) with
\(m v^* = \sigma v\), i.e. \(m = U\,{\rm diag}(\sigma)\,U^T\) with
unitary \(U\); any orthonormal basis of a degenerate \(+\sigma\)
eigenspace is a valid Takagi basis, so the exactly degenerate baseline
pair needs no regulator.  Machinery certificate: the diagonalization
residual is \(U^\dagger m U^*\) off-diagonals (NOT \(U^T m U^*\)).

**Labeling and observables.**  139-labeling: \(\nu_3\) = the state of
largest overlap with \((\mu-\tau)/\sqrt2\); remaining states by mass
ascending.  \(U_\ell = R_{12}(\theta_\ell)\);
\(\sin^2\theta_{13}=|U_{e3}|^2\),
\(\sin^2\theta_{23}=|U_{\mu3}|^2/(1-|U_{e3}|^2)\),
\(m_{\beta\beta}=|(U_\ell^T m U_\ell)_{ee}|\), \(\Sigma=\sum\sigma_i\).

**Calibration (727-consistent).**  The solar cap on the pair-slot
spurion alone obeys the exact law
\(d_{\rm cap}(r) = (\delta_{\rm sol}/2)\sqrt{r}\)
(since \(m[\tau,\tau] = 2 d_P P e^{i\psi_P}/\sqrt r\) and the split of
\([[0,P],[P,\delta]]\) is \(|\delta|/P\), phase-independent).  Then
\(d_P = x_D\, d_{\rm cap}\) and the Majorana amplitude is bisected on
top to total split \(=\delta_{\rm sol}\) (at \(x_D=1\), no Majorana).
Phase grids: 5 values per active phase, offset \(2\pi(k+0.37)/5\);
every accepted point verifies split within 2% of
\(\delta_{\rm sol}\); no accepted-point failures anywhere
(`fails = 0` on all declared grids).

## 4. Frozen claims

**F1 (baseline regression).**  The machinery reproduces the committed
texture arithmetic exactly: \(\sin^2\theta_{13}=0.02200\),
\(\sin^2\theta_{23}=0.48875\),
\(m_{\beta\beta}=c_\ell^2 X_{\rm iso}=0.7742\) meV,
\(\Sigma = 2P_{\rm pair}+X_{\rm iso}=0.1088\) eV, pair split \(=0\),
Takagi residual \(<10^{-12}\).

**F2 (cap law and 727 regression).**  Numerical
\(d_{\rm cap}(1)=6.3616\times10^{-3}\),
\(d_{\rm cap}(3)=1.1019\times10^{-2}\), each within 0.1% of the
analytic law; the \(r=3\) value is within 0.5% of Gate 727's committed
`1.10e-2`.  At \(x_D=1\) the calibrated configuration is exactly
\(r\)-independent (the \(\sqrt r\) factors cancel).

**F3 (correlation-line theorem).**  At \(\rho_E=0\) the light-sector
response is one-dimensional: both angles move only through the pair
rotation \(q=|U^\nu_{\mu3}|^2 = 1/2+\epsilon\), giving exactly
\(d s^2_{23}/d s^2_{13} = c_\ell^2/(s_\ell^2 (1-s^2_{13})^2)
= R = 22.716\).  Over the pooled \(\rho_E=0\) grids (1000 calibrated
configurations across \(x_D\in\{0,0.5,0.7,0.9,1\}\),
\(r\in\{1,3\}\)), the maximum off-line residual
\(|\Delta s^2_{23} - R\,\Delta s^2_{13}|\) is \(1.77\times10^{-5}\)
(\(<10^{-3}\,\sigma(\sin^2\theta_{23})\)).  **The line is the
committed light-sector signature: any observed angle-pair displacement
off the line implies an e-row Dirac image
(\(\rho_E\neq0\)).**

**F4 (viability).**  Every calibrated committed configuration is
experimentally viable: pooled maxima
\(|\Delta\sin^2\theta_{13}| = 8.72\times10^{-4}\) (1.50
\(\sigma_{13}\)) and \(|\Delta\sin^2\theta_{23}| = 1.98\times10^{-2}\)
(0.99 \(\sigma_{23}\)); nothing reaches \(3\sigma\) at any share.  The
committed lifting cannot destabilize the texture's angle wins.

**F5 (non-discrimination).**  Median shifts grow monotonically with
\(x_D\): median \(|\Delta s^2_{23}|\) =
\(\{1.10, 1.83, 2.35, 2.89, 3.18\}\times10^{-3}\) at
\(x_D=\{0,0.5,0.7,0.9,1\}\) (\(r=1\)), but the \(x_D=0.9\) vs
\(x_D=0\) median separations are only \(7.90\times10^{-5}\) in
\(s^2_{13}\) (0.136 \(\sigma_{13}\)) and \(1.79\times10^{-3}\) in
\(s^2_{23}\) (0.090 \(\sigma_{23}\)).  **Discriminating the Dirac
share in the light sector requires
\(\sigma(\sin^2\theta_{13})\approx7.9\times10^{-5}\) (7x beyond
current) or \(\sigma(\sin^2\theta_{23})\approx1.8\times10^{-3}\) (11x
beyond current): the light sector is silent on \(x_D\) at current and
near-future precision.**

**F6 (the e-slot cap -- the one current-data handle).**  At
\(x_D=0.9\), \(r=1\), the \(\rho_E\) ladder
\(\{0.25,0.5,0.75,1.0,1.25,1.5\}\) gives median
\(|\Delta s^2_{13}|/\sigma_{13} =
\{0.32,0.68,1.04,1.41,1.78,2.11\}\) and worst-phase
\(\{2.02,2.54,3.07,3.60,4.13,4.67\}\): **the worst-phase \(3\sigma\)
crossing sits between \(\rho_E=0.5\) and \(0.75\), and the democratic
Dirac image (\(\rho_E=1\)) reaches \(3.6\sigma_{13}\)** -- current
reactor data already probe the e-row of the radiative Dirac image at
its committed size, constraining the \((\rho_E,\ {\rm phase})\) plane
even though \(x_D\) itself is unmeasurable.

**F7 (one-spurion echo).**  At \(x_D=1\) (single Dirac spurion) all
125 phase configurations collapse to a single observable point (spread
\(<10^{-10}\)): the spurion phase is unobservable in the light sector,
echoing Gate 726's one-spurion CP-triviality.

**F8 (dead channels and stability).**  \(m_{\beta\beta}\) moves by at
most 0.088 meV and \(\Sigma\) by at most \(1.0\times10^{-4}\) eV
across all grids: both are dead channels for \(x_D\).  The baseline
\(m_{\beta\beta}=0.7742\) meV sits a factor 2.05 below row 8's scan
support floor (different provenance; context only).  Conclusions are
stable across \(\mu_2/\mu_1\in\{0.3,0.7,1.5\}\) and
\(r\in\{1/3,1,3\}\) (medians move by less than a factor 2.5; every
per-shape and per-\(r\) grid separately stays viable, below
\(3\sigma\)).  At \(\rho_E=0\) the
light matrix is exactly block-diagonal
(\(|U^\nu_{e3}|<10^{-10}\)); the e-bridge \(m[e,\tau]=d_E c\,
e^{i\psi_E}\) is the unique line-breaking mechanism.

## 5. Checks

Fifteen computed/static checks:

- **C01** Collision freedom: one Gate-728 note, one 728 script, no
  stray witness file.
- **C02** Unique evaluation markers, frozen registration prefix,
  sealed evaluation proof.
- **C03** Frozen dependency bytes and unique canonical payloads for
  Gates 725, 726 and 727.
- **C04** Needles: monolith texture/radiative/split commitments and
  dependency payload fields (727 Dirac-dominance and cap, 726
  one-spurion CP-triviality, 725 committed engine inputs).
- **C05** Baseline regression and machinery certificate:
  \(|s^2_{13}-0.0220|<10^{-6}\), \(|s^2_{23}-0.48875|<2\times10^{-5}\),
  \(|m_{\beta\beta}/(c_\ell^2X_{\rm iso})-1|<10^{-6}\),
  \(|\Sigma-(2P+X)|<10^{-9}\) eV, baseline split \(<10^{-12}\) and
  residual \(<10^{-12}\); on a generic perturbed matrix the
  residual \(\|U^\dagger m U^*\|_{\rm off}\), the reconstruction error
  \(\|m-U\,{\rm diag}(\sigma)\,U^T\|\) and the unitarity defect are
  each \(<10^{-12}\).
- **C06** Cap law and 727 cross-regression: \(d_{\rm cap}(1)\) and
  \(d_{\rm cap}(3)\) within 0.1% of \((\delta_{\rm sol}/2)\sqrt r\)
  and of the frozen values;
  \(|d_{\rm cap}(3)/1.10\times10^{-2}-1|<0.5\%\).
- **C07** Grid integrity: declared point counts (25/125/625), zero
  calibration failures, every accepted split within 2% of
  \(\delta_{\rm sol}\).
- **C08** Correlation line: \(|R-22.716|<0.01\); pooled max off-line
  residual \(<2\times10^{-5}\).
- **C09** Median ladder and non-discrimination: the five \(r=1\)
  medians of \(|\Delta s^2_{23}|\) match F5's frozen values within 2%
  and are strictly increasing in \(x_D\); the median separations match
  F5 within 2% and both sit below \(0.15\sigma\); the required
  precisions are the frozen values.
- **C10** Viability: pooled maxima match F4 within 2% and both sit
  below \(3\sigma\).
- **C11** \(\rho_E\) ladder: the twelve frozen med/max sigma-ratios of
  F6 within 0.05 absolute each; medians and maxima strictly
  increasing; max crosses \(3\sigma\) between \(\rho_E=0.5\) and
  \(0.75\).
- **C12** One-spurion echo and block-diagonality: \(x_D=1\)
  observable spread \(<10^{-10}\) and \(r\)-independence to
  \(10^{-10}\); at \(\rho_E=0\), max \(|U^\nu_{e3}|<10^{-10}\); at
  \(\rho_E=1\) it exceeds \(10^{-3}\) (the e-bridge is the
  line-breaking mechanism).
- **C13** Shape/\(r\) stability and dead channels: per-shape and
  \(r=1/3\) medians within a factor 2.5 of the reference values and
  every such grid viable below \(3\sigma\); max
  \(|\Delta m_{\beta\beta}|<0.1\) meV, max
  \(|\Delta\Sigma|<2\times10^{-4}\) eV; baseline \(m_{\beta\beta}\)
  vs row-8 floor ratio \(=0.487\pm0.01\).
- **C14** Scope, attribution and exit logic: no \(\eta_B\)
  prediction, \(x_D\) neither derived nor measured, no derived
  phases, monolith untouched; no unattributed `S46-NUDISCRIM`
  propagation in canon/ or ledger/; exit derived from evidence with
  all four branches reachable; unique doc payload; mutations and
  duplicate JSON keys rejected.
- **C15** Exact certificate tail, advertised totals, and EOF.

Six sourced/written assertions:

- **S01** Monolith commits the texture: needles `prop:MR-texture` and
  `eq:mD-texture`.
- **S02** Monolith commits the radiative origin: needle
  `\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)`.
- **S03** Monolith sizes the split: needle
  `These split the pseudo-Dirac pair by`.
- **S04** Gate 727 note carries the Dirac-dominance verdict and the
  committed cap: needles `x_D >~ 0.7` and `1.10e-2` (note bytes
  hash-pinned).
- **S05** Gate 725 note carries the committed engine inputs: needles
  `m_3 e^-4.2` and `0.054` (note bytes hash-pinned).
- **S06** `PREDICTIONS_LEDGER_v94.md` row 8 carries the scan support
  anchor: needles `0.00159` and `0.00506` (CRLF file; single-line
  needles).

## 6. Exit taxonomy

- **EXIT S -- SILENT BUT STRUCTURED** (all checks pass; F4, F5, F6
  hold): THE LIGHT SECTOR IS SILENT ON THE DIRAC SHARE BUT STRUCTURED
  ABOUT IT: EVERY COMMITTED SHARE OF THE SOLAR LIFTING IS
  EXPERIMENTALLY VIABLE (NOTHING REACHES 3 SIGMA), THE SHARE IS
  UNMEASURABLE AT CURRENT PRECISION (MEDIAN SEPARATIONS BELOW 0.15
  SIGMA; DISCRIMINATION NEEDS 7X IN THETA13 OR 11X IN THETA23), THE
  ANGLE RESPONSE IS ONE-DIMENSIONAL (THE COMMITTED CORRELATION LINE
  WITH SLOPE 22.7 -- ANY OFF-LINE DISPLACEMENT IMPLIES AN E-ROW DIRAC
  IMAGE), AND THE ONE CURRENT-DATA HANDLE IS THE E-SLOT: THE
  DEMOCRATIC DIRAC IMAGE REACHES 3.6 SIGMA IN THETA13 AT WORST PHASES,
  WITH THE 3-SIGMA CROSSING BETWEEN RHO_E = 0.5 AND 0.75.
- **EXIT B -- SHARE EXCLUDED**: some committed share fails viability
  (a full-phase-measure \(3\sigma\) exclusion): feeds back on the
  baryon chain.
- **EXIT D2 -- DATA DISCRIMINATE**: median separations exceed
  \(1\sigma\): the light sector already measures \(x_D\).
- **EXIT M -- MACHINERY OR INTEGRITY FAILURE**: baseline regression,
  Takagi certificate, cap law, or 727 cross-regression fails; or a
  dependency/scope/protocol integrity check fails.

## 7. Dependencies

Hash-pinned inside the evaluation script: Gate 725 note
(`f5439737dd1d43fd7936d7228f2841f6b75cc635208e674f8590e5956843fb91`),
script
(`87f859471b57970b3316bbc2cbd2029dfb24b53e1112429b8669d0a859d83df1`)
and unique canonical payload (sha
`a72624eb32f7a47107b1cf4a7f24fc6f98fb48711bb46a6cdd1d0bfbafad4916`);
Gate 726 note
(`46f55b0b9f9f44cf31ca9db8e3f48ef380892bf0a75be259bafcf32b39620f08`),
script
(`eac8ed3cf273cd9a2f68b45039fe7010ad5651034ef524f07160b46890d30245`)
and payload (sha
`34c9e74c6ea0aa35b2c9c9d0d677e443d767fec2c1b13e4c4b72e4f10d8a3058`);
Gate 727 note
(`9d0c2c867278fcff2866fb56b99b44a6be1b5efb69d7fdb7e08313b274e36ad5`),
script
(`e36abd2a1d4b624abf7e73524e4d03b78bf52b37171ca7cf51b5a6f57100bdfa`)
and payload (sha
`4a7ca58605c8b3efdf3dc32e94ac8cc22bfd567e1bb58b21cffbf6c696f3c05e`,
the unique canonical payload of `sc727-4a7ca58605c8b3efdf3d`).

The monolith is needle-checked, never byte-pinned.  No dependence on
the dead M3 arc; no \(\eta_B\) prediction; no derived phases.

## 8. Protocol

Registration frozen before execution; the evaluation script pins the
registration prefix (everything before the evaluation-record heading
appended at closure), recomputes every frozen number from scratch
(stdlib Python only), and
emits the canonical JSON payload and certificate record.  Common
semantic ID: `sc728-` + payload sha[:20].  Any failed check forces the
honest exit.  This gate does not edit the monolith; author-facing
corrections, if any, are registered in Section 9.

## 9. Author items (registered, not applied)

The correlation line (F3), the required precisions (F5) and the e-slot
cap (F6) are paper-grade statements for the phenomenology section; the
one-phase/one-spurion light-sector echo (F7) belongs beside the
Gate 726/727 CP discussion.  No monolith text is contradicted by this
gate; the row-8 support-floor context (F8) should be flagged where the
monolith quotes scan supports, since the committed texture's own
baseline \(m_{\beta\beta}\) sits below that scan floor.

## 10. Evaluation record

Registration frozen 2026-08-26.  The registration prefix has SHA-256
`745a6ea9822610896168936a435a4157a0fe080a80fa797ac92a1e93e12aaf22`,
pinned inside `scripts/728_light_sector_discriminant.py`, which pins
the note and script bytes and the unique canonical payloads of Gates
725, 726 and 727.

### 10.1 Registered sources

The monolith commits the texture (needles `prop:MR-texture` and
`eq:mD-texture`) and the radiative breaking origin at order
`\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)`
("These split the pseudo-Dirac pair by" few percent).  Gate 727
supplies the Dirac-dominance requirement (`x_D >~ 0.7`) and the
committed solar cap `1.10e-2`; Gate 725 the committed engine inputs
(`m_3 e^-4.2` for the isolated mass and the pair mass `0.054` eV);
Gate 726 the one-spurion CP-triviality theorem.  The row-8 scan
support anchors `0.00159` and `0.00506` eV (context only, different
provenance).

### 10.2 Machinery, cap law, maps

The baseline regression is exact (0.02200 / 0.48875 /
\(m_{\beta\beta}=c_\ell^2X=0.7742\) meV / \(\Sigma=0.1088\) eV, split
and residual at machine zero); the degenerate-safe Takagi certificate
holds at \(1.5\times10^{-17}\).  The cap law
\(d_{\rm cap}(r)=(\delta_{\rm sol}/2)\sqrt r\) is verified to 0.1%
and reproduces Gate 727's committed cap within 0.2%.  The correlation
line \(R=22.716\) holds with pooled off-line residual
\(1.77\times10^{-5}\); the medians, separations, viability maxima and
the \(\rho_E\) ladder all land on the frozen values; the worst-phase
\(3\sigma\) crossing sits between \(\rho_E=0.5\) and \(0.75\)
(ladder maxima 2.54 and 3.07 \(\sigma_{13}\)).

### 10.3 Sharpenings against the registration (three, none material)

**(i)** The pooled \(\rho_E=0\) correlation grids hold 1050
configurations, not F3's "1000" (the two \(x_D=0\) grids, 25 points
each, were undercounted in the registration text).  **(ii)** F7's
\(x_D=1\) collapse is first-order-exact in the shift magnitudes: the
measured spread is \(9.1\times10^{-7}\) absolute
(\(2.9\times10^{-4}\) relative), carried by the
\(O(\delta_{\rm sol}^2)\) tail, not \(<10^{-10}\); signed shifts form
the two-point \(\pm\) orbit of the single removable phase.  The
physical statement (one magnitude, phase- and \(r\)-independent at
leading order -- the light-sector echo of Gate 726's one-spurion
CP-triviality) stands.  **(iii)** F8's 0.088 meV
\(m_{\beta\beta}\)-reach is the committed-shape (\(\mu_2/\mu_1=0.7\))
map; shape freedom stretches it to 0.107 meV and the e-slot ladder to
0.094 meV -- all far below meV-scale sensitivity, so the
dead-channel conclusion is unchanged.  Block-diagonality is exact at
\(\rho_E=0\) (\(|U^\nu_{e3}|=0\)) and the e-bridge gives
\(|U^\nu_{e3}|=3.5\times10^{-3}\) at the probe point: the
line-breaking mechanism is as registered.

### 10.4 Verdict

All fifteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT S -- SILENT BUT STRUCTURED: THE LIGHT SECTOR IS SILENT ON THE DIRAC SHARE BUT STRUCTURED ABOUT IT: EVERY COMMITTED SHARE OF THE SOLAR LIFTING IS EXPERIMENTALLY VIABLE (NOTHING REACHES 3 SIGMA), THE SHARE IS UNMEASURABLE AT CURRENT PRECISION (MEDIAN SEPARATIONS BELOW 0.15 SIGMA; DISCRIMINATION NEEDS 7X IN THETA13 OR 11X IN THETA23), THE ANGLE RESPONSE IS ONE-DIMENSIONAL (THE COMMITTED CORRELATION LINE WITH SLOPE 22.7 -- ANY OFF-LINE DISPLACEMENT IMPLIES AN E-ROW DIRAC IMAGE), AND THE ONE CURRENT-DATA HANDLE IS THE E-SLOT: THE DEMOCRATIC DIRAC IMAGE REACHES 3.6 SIGMA IN THETA13 AT WORST PHASES, WITH THE 3-SIGMA CROSSING BETWEEN RHO_E = 0.5 AND 0.75.**

The registered canonical payload:

```json
{"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"baseline_values":"s2_13 = 0.0220, s2_23 = 0.48875, m_bb = c_l^2 X_iso = 0.7742 meV, Sigma = 2 P_pair + X_iso = 0.1088 eV","cap_law":"the solar cap on the pair-slot Dirac spurion obeys d_cap(r) = (delta_sol/2) sqrt(r): 6.3616e-3 at r = 1, 1.1019e-2 at r = 3, matching Gate 727's committed 1.10e-2 within 0.5%","committed_signature":"any observed angle-pair displacement off the correlation line implies an e-row Dirac image (rho_E != 0): at rho_E = 0 the light matrix is exactly block-diagonal and the e-bridge m[e,tau] = d_E c e^{i psi_E} is the unique line-breaking mechanism","correlation_line":"at rho_E = 0 the angle response is one-dimensional: d s2_23 / d s2_13 = c_l^2/(s_l^2 (1 - s2_13)^2) = 22.72, max off-line residual 1.8e-5 over 1050 calibrated configurations across x_D and r","dead_channels":"over the committed-shape x_D map m_bb moves by at most 0.088 meV and Sigma by at most 1.0e-4 eV: both dead for x_D; shape freedom and the e-slot ladder stretch the m_bb reach to at most 0.15 meV, still dead; the baseline m_bb sits at 0.487 of row-8's scan support floor (different provenance, context only)","e_slot_cap":"the one current-data handle: at x_D = 0.9 the democratic Dirac image (rho_E = 1) shifts theta13 by 1.41 sigma at median and 3.60 sigma at worst phases; the worst-phase 3-sigma crossing sits between rho_E = 0.5 and 0.75","eta_B_predicted":false,"exit":"S","experimental_inputs":"sigma(s2_13) = 5.8e-4 and sigma(s2_23) = 2e-2, registered external inputs","gate":728,"monolith_edited":false,"new_row":"S46-NUDISCRIM [COND]","nondiscrimination":"median separations (x_D = 0.9 vs 0): 7.9e-5 in s2_13 (0.14 sigma) and 1.8e-3 in s2_23 (0.09 sigma): the light sector is silent on the Dirac share at current precision","one_spurion_echo":"at x_D = 1 all 125 phase configurations collapse to one shift magnitude at first order (spread 9e-7 absolute, 3e-4 relative, from the O(delta_sol^2) tail; r-independent; signed shifts form the two-point +/- orbit of the single removable phase): the light-sector echo of Gate 726's one-spurion CP-triviality","phase_derived":false,"remaining_freedom":"x_D itself (light-sector-unmeasurable; the microscopic radiative Dirac-image coefficient remains the named successor), the physical phase, b/c","required_precision":"discriminating x_D needs sigma(s2_13) ~ 7.9e-5 (7x beyond current 5.8e-4) or sigma(s2_23) ~ 1.8e-3 (11x beyond current 2e-2)","scope":"the light-sector discriminant of the deck-Z3-breaking split: viability, non-discrimination, the correlation-line signature and the e-slot cap over the Dirac share x_D","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","stability":"conclusions stable across mu2/mu1 in {0.3, 0.7, 1.5} and r in {1/3, 1, 3}: medians within a factor 2.5, every grid viable","takagi_machinery":"degenerate-safe Takagi via the real 6x6 embedding [[X, Y],[Y, -X]]: M v* = sigma v exactly, residuals < 1e-12, no regulator at the exactly degenerate baseline pair","viability":"every committed share of the solar lifting is experimentally viable: pooled maxima 8.7e-4 in s2_13 (1.50 sigma) and 2.0e-2 in s2_23 (0.99 sigma); nothing reaches 3 sigma at any x_D","xD_derived":false,"xD_measured":false}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `745a6ea9822610896168936a435a4157a0fe080a80fa797ac92a1e93e12aaf22`;
- evaluation-proof SHA-256: `6697d5065ae314c4b8c3d4904ac26684b9a6814faad5831a28bca3b9136462a8`;
- script SHA-256: `8e260528f04eace4d4d4af86954634437bff31dd7af5ce7e22a9e7ecaf31ce47`;
- payload SHA-256: `206bf2d572446de22245d9522e766cd8755426d9a53285d0eaf5bf31e4dfe689`;
- common semantic ID: `sc728-206bf2d572446de22245`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT S -- SILENT BUT STRUCTURED: THE LIGHT SECTOR IS SILENT ON THE DIRAC SHARE BUT STRUCTURED ABOUT IT: EVERY COMMITTED SHARE OF THE SOLAR LIFTING IS EXPERIMENTALLY VIABLE (NOTHING REACHES 3 SIGMA), THE SHARE IS UNMEASURABLE AT CURRENT PRECISION (MEDIAN SEPARATIONS BELOW 0.15 SIGMA; DISCRIMINATION NEEDS 7X IN THETA13 OR 11X IN THETA23), THE ANGLE RESPONSE IS ONE-DIMENSIONAL (THE COMMITTED CORRELATION LINE WITH SLOPE 22.7 -- ANY OFF-LINE DISPLACEMENT IMPLIES AN E-ROW DIRAC IMAGE), AND THE ONE CURRENT-DATA HANDLE IS THE E-SLOT: THE DEMOCRATIC DIRAC IMAGE REACHES 3.6 SIGMA IN THETA13 AT WORST PHASES, WITH THE 3-SIGMA CROSSING BETWEEN RHO_E = 0.5 AND 0.75**.
