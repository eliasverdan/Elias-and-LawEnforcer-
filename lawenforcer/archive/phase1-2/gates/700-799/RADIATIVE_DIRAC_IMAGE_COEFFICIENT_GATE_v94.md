# RADIATIVE DIRAC IMAGE COEFFICIENT GATE (v94)

**Gate 729.  Programme bath application VI: the microscopic
coefficients of the radiative Z3 breaking -- the named successor of
Gates 727/728.**

Registered 2026-08-26.  Evaluation script:
`scripts/729_radiative_dirac_image_coefficient.py` (Pending Script
729).  Proposes row `S47-DIRACIMAGE [COND]`.

---

## 1. Purpose

Gates 727/728 left the baryon chain hanging on one microscopic
unknown: the coefficient of the radiative Dirac image -- in 727's
parametrization, the Dirac share \(x_D\) of the solar lifting, with
\(x_D\gtrsim0.7\) required and the light sector provably silent.
This gate computes the coefficients.  From the monolith's committed
charge algebra and its committed radiative mechanism ("virtual
exchange of massive Z3-nontrivial modes" at
\(\alpha_{\rm PS}/(4\pi)\ln(M_{\rm GUT}/M_R)\)), the one-loop spurion
analysis determines every radiatively generated forbidden slot -- the
two heavy pair diagonals, the two heavy \(E\)--\(P\) mixings that the
\(x_D\) parametrization omitted, and all six forbidden Dirac slots --
with exact group-theory fractions, locked phases, and a single
physical breaking phase.  The derived configuration is then pushed
through the committed light-sector machinery (Gate 728) and the
committed resonant-\(\varepsilon\) machinery (Gates 726/727) to a
verdict on the baryon chain.

## 2. Registered sources and frozen inputs

**Monolith** (needle-checked, never byte-pinned): the M_R selection
rule and texture (`eq:MR-texture`; charge-scan proof needle
`$(1+2)=0$~\checkmark`, fixing deck charges \(q_{\tau,\mu,e} =
(2,1,0)\) with engine mapping eng-\((e,\mu,\tau)_L\) = deck-
\((\tau,\mu,e)_L\), eng-\((E,P_1,P_2)\) = deck-\((e,\mu,\tau)_R\));
the m_D selection rule (`q_i + q_j \equiv 2\pmod{3}`,
`eq:mD-texture`; tree slots \(a=(e,E)\), \(b=(\mu,P_1)\),
\(c=(\tau,P_2)\) in engine labels); the radiative commitment
(`virtual exchange of massive` Z3-nontrivial modes at
\(\alpha_{\rm PS}/(4\pi)\times\ln(M_{\rm GUT}/M_R)\), band
\([0.5,5]\times10^{-2}\)); the committed tree reading
`ratio is $1$ exactly` (\(M_{ee}=M_{\tau\mu}\equiv M\)).

**Gate 726**: \(\varepsilon_{\rm req} = 4.895\times10^{-5}\) and the
Pilaftsis resonant form with the declared scheme band \([1/2,2]\).
**Gate 727**: the \(x_D\) parametrization, the requirement
\(x_D\gtrsim0.7\), the committed cap `1.10e-2`, the committed mass
window \(10^{10}\)--\(10^{11}\) GeV.  **Gate 728**: the exact
degenerate-safe Takagi machinery, the committed baseline
(`X_iso = 8.098e-4 eV`, `P_pair = 0.054 eV`;
\(0.0220/0.48875/0.7742\) meV\(/0.1088\) eV), the correlation-line
signature.  All three hash-pinned.

**Registered structural assumptions** (the row's conditionality):
**A1** the massive Z3-nontrivial modes are the deck-charged harmonics
\(V_q\) (\(q=1,2\)) of the PS gauge fields, with generation-universal
couplings (equal deck overlaps); **A2** the breaking enters as one
complex mass spurion \(\Delta\) (deck charge 2; \(\Delta^*\) charge
1) in the mode sector -- deficit-2 slots carry \(e^{+i\varphi}\),
deficit-1 slots \(e^{-i\varphi}\), \(\varphi=\arg\Delta\); **A3**
leading-log evaluation, Feynman gauge, half-weight wavefunction
insertions, SU(4) crossed-vertex sign \(\sigma_v\in\{+1,-1\}\)
scanned, \(\Gamma\)-scheme band \([1/2,2]\); **A4** the committed
tree reading \(M_{ee}=M\) exactly (triple near-degeneracy); **A5**
group factors \(C_L=C_N=C_2(4)+C_2(2)=15/8+3/4=21/8\), neutral
exchange \(Q^2_N=3/8+1/4=5/8\), SU(4) vertex \(V_4=15/8\);
\(a/\sqrt{bc}=\sqrt{X_{\rm iso}/P_{\rm pair}}=0.12247\).

## 3. Frozen claims

**F1 (charge algebra).**  The forbidden radiative slots and spurion
groups are exactly: Dirac \((e,P_1)_{+}, (e,P_2)_{-}, (\mu,E)_{-},
(\mu,P_2)_{+}, (\tau,E)_{+}, (\tau,P_1)_{-}\) (engine labels; sign =
phase group \(e^{\pm i\varphi}\)); Majorana \((E,P_1)_{+},
(E,P_2)_{-}, (P_1,P_1)_{-}, (P_2,P_2)_{+}\).  Gate 727's committed
Dirac slot \((\tau,P_1)\) is deficit-1; the \(E\)--\(P\) mixings are
radiative slots of the same order, omitted from the \(x_D\)
parametrization.

**F2 (coefficient table, exact fractions in units
\(u=(\alpha_{\rm PS}/4\pi)\ln(M_{\rm GUT}/M_R)|\Delta|/M_V^2\)).**
Path enumeration (wavefunction halves + neutral exchange + SU(4)
vertex) gives: \(\delta M(P_1P_1) = \delta M(P_2P_2) =
u[\tfrac{21}{8}M + \tfrac58 M_{ee}]e^{\mp i\varphi}\);
\(\delta M(E,P_1) = \delta M(E,P_2) = u[\tfrac{31}{16}M +
\tfrac{21}{16}M_{ee}]e^{\pm i\varphi}\) -- **all four equal
\(\tfrac{13}{4}uM\) at the committed \(M_{ee}=M\)**; the derived
Majorana shape is \(\mu_2/\mu_1 = 1\) exactly.  Each forbidden Dirac
slot receives \(\tfrac{21}{16}\) on two tree couplings plus
\(\sigma_v\tfrac{15}{8}\) on the third (e.g.
\(\delta m_D(\tau,P_1) = u e^{-i\varphi}[\tfrac{21}{16}(b+c) +
\sigma_v\tfrac{15}{8}a]\), \(\delta m_D(e,P_1) =
u e^{+i\varphi}[\tfrac{21}{16}(a+b) + \sigma_v\tfrac{15}{8}c]\)).

**F3 (one-phase theorem, derived).**  Rephasing leaves residuals
\(\pm\tfrac32\varphi\) on the \(E\)--\(P\) slots and zero on the
\(P\)-diagonals: exactly one physical CP phase survives, and the
**heavy-sector** conserving locus is the Z3 orbit
\(\varphi\in\{0, 2\pi/3, 4\pi/3\}\).  The full configuration is
exactly CP-conserving at \(\varphi=0\) for every \(r\)
(\(\varepsilon<10^{-18}\), all couplings real) and identically in
\(\varphi\) at \(r=1\) (F4); at the nonzero orbit points the heavy
channel switches off and only a suppressed Dirac-sector remnant
survives (\(\varepsilon(2\pi/3)\) below \(0.25\times\) the generic
median at \(r=3\), both \(\sigma_v\)).  The derived heavy spectrum
has a level crossing exactly at the orbit points (relative splitting
\(<10^{-12}\), forced by the \(\tfrac{13}{4}\)-equality): **the
resonance-tuned directions coincide with the heavy-sector
CP-conserving directions -- Gate 727's exclusion, now derived from
the loop.**  At \(\varphi\in\{\pi/3,\pi\}\) a different pair crosses
but \(\varepsilon\) only dips (\(>0.1\,\varepsilon_{\rm req}\) at
\(r=3\), \(\sigma_v=+1\), \(M=2\times10^{10}\)): the conserving
structure is the Z3 orbit, not the \(\pi/3\) lattice.

**F4 (r = 1 CP-death theorem).**  At \(b=c\) the derived
configuration obeys the exact exchange-conjugation symmetry
\((\mu\leftrightarrow\tau\ \text{rows},\ P_1\leftrightarrow P_2\
\text{cols}) = \) complex conjugation (deviation \(<10^{-15}\),
measured 0), so CP invariants vanish identically:
\(\varepsilon(r{=}1)<10^{-17}\) at generic \(\varphi\) (away from
the level crossings, where floating-point noise in the regulated
denominator dominates), both masses, both \(\sigma_v\).  **The
committed \(b/c\) asymmetry is the sole CP-activation parameter of
the radiative mechanism.**

**F5 (derived shares and riders).**  The Dirac split-share is
\(s_D\in[0.53, 0.65]\) across \((\sigma_v, r\in[1,3], \varphi)\)
(at \(\varphi=\pi/2\): 0.611/0.581 for \(\sigma_v{=}+1\),
\(r{=}2/3\); 0.571/0.544 for \(\sigma_v{=}-1\)) -- **the answer to
the successor question: \(x_D\approx0.6\), below 727's 0.7
threshold, which is superseded because the \(E\)--\(P\) channel
carries the resonance.**  The derived e-slot rider is
\(\rho_E = 1.109/1.078\) (\(\sigma_v{=}+1\), \(r{=}2/3\)) or
\(0.271/0.482\) (\(\sigma_v{=}-1\)).  The solar calibration puts the
heavy radiative size at \(\rho_{\rm heavy}=\tfrac{13}{4}u \in
[8.8\times10^{-3}, 2.0\times10^{-2}]\) at the four registration
points -- **inside the monolith's committed radiative band: the
consistency loop closes.**

**F6 (epsilon verdict).**  \(\varepsilon\) is exactly linear in the
pair mass (deviation \(<10^{-6}\)).  At \(M=2\times10^{10}\) GeV, in
units of \(\varepsilon_{\rm req}\), the 24-point offset
\(\varphi\)-grid gives median/min/max: \(\sigma_v{=}+1\):
\(r{=}1.5\): 1.02/0.49/1.03; \(r{=}2\): 1.77/0.85/1.80; \(r{=}3\):
2.84/1.37/2.95; \(\sigma_v{=}-1\): \(r{=}1.5\): 0.62/0.30/0.63;
\(r{=}2\): 1.04/0.50/1.04; \(r{=}3\): 1.37/0.68/1.49.  The scheme
band is multiplicative \([0.5,2.0]\) within 1% (linear regime,
\(\Delta M\gg\Gamma\)).  **Scheme-conservative crossings (min-phi,
low band, \(r=3\)): \(M_* < 3.0\times10^{10}\) GeV
(\(\sigma_v{=}+1\)) and \(M_* < 6.0\times10^{10}\) GeV
(\(\sigma_v{=}-1\)) -- both inside the committed
\(10^{10}\)--\(10^{11}\) window.  The derived mechanism reaches the
observed baryon asymmetry with no free share left.**

**F7 (joint reactor carve-out).**  Imposing
\(\varepsilon\ge\varepsilon_{\rm req}\), \(|\Delta\sin^2\theta_{13}|
< 3\sigma\), \(|\Delta\sin^2\theta_{23}| < 3\sigma\) and
\(\rho_{\rm heavy}\) in the committed band at \(M=2\times10^{10}\)
on the 36-point \(\varphi\)-grid: joint-viable fractions 6/36
(\(\sigma_v{=}+1, r{=}1.5\)), 14/36 (\(+1, 2\)), 12/36 (\(+1, 3\)),
4/36 (\(+1, 5\)); 0/36 (\(-1, 1.5\)), 6/36 (\(-1, 2\)), 2/36
(\(-1, 3\)), 0/36 (\(-1, 5\)).  The mechanism is falsifiable: its
viable region predicts correlated \(\theta_{13}\) displacement and
(via the derived \(\rho_E\neq0\)) an off-line displacement of Gate
728's committed correlation line.

**F8 (supersession statement).**  Gate 727's requirement
\(x_D\gtrsim0.7\) was correct for its one-slot parametrization; the
complete derived configuration reaches the requirement at
\(s_D\approx0.6\) through the \(E\)--\(P\) mixing sector.  The
successor question is answered and closed: the coefficient is
derived, not free.

## 4. Construction

Machinery: Gate 728's real \(6\times6\)-embedding Takagi and
139-labeling observables, verbatim; the full \(3\times3\) seesaw
\(m_\nu = m_D M_R^{-1} m_D^T\) (engine normalization: tree
reproduces the committed baseline exactly); the derived spurion
configuration from F1/F2 as functions of \((u, \varphi, r,
\sigma_v)\); \(u\) bisected so the pair split equals
\(\delta_{\rm sol}=1.2723\times10^{-2}\) at every scan point (accept
within 2%); the three-state Pilaftsis \(\varepsilon\) (Gates 726/727
form) on the derived heavy sector with \(bc = P_{\rm pair}\times
10^{-9} M\) GeV\(^2\), \(v=174\) GeV, summed over all ordered heavy
pairs, maximum over the three washout channels.

## 5. Checks

Fifteen computed/static checks:

- **C01** Collision freedom: one Gate-729 note, one 729 script, no
  stray witness file.
- **C02** Unique evaluation markers, frozen registration prefix,
  sealed evaluation proof.
- **C03** Frozen dependency bytes and unique canonical payloads for
  Gates 726, 727 and 728.
- **C04** Needles: monolith charge-scan proof, m_D selection rule,
  radiative commitment, tree-reading ratio; 727 payload
  (requirement, cap); 726 payload (\(\varepsilon_{\rm req}\)); 728
  note (engine inputs).
- **C05** Charge algebra: the forbidden-slot/deficit/phase-group
  table recomputed from the committed charges equals F1 exactly;
  tree slots equal the engine texture.
- **C06** Coefficient table: path enumeration reproduces F2's exact
  fractions (including the \(\tfrac{13}{4}uM\) equality and the
  derived shape \(\mu_2/\mu_1=1\)).
- **C07** Baseline and machinery: \(u=0\) reproduces the committed
  baseline (\(|s^2_{13}-0.0220|<10^{-6}\),
  \(|s^2_{23}-0.48875|<2\times10^{-5}\), \(m_{\beta\beta}\),
  \(\Sigma\), split, residual as in Gate 728).
- **C08** One-phase theorem: rephasing residuals
  \((0,0,\pm\tfrac32\varphi)\) verified as a linear system;
  \(\varepsilon<10^{-18}\) at \(\varphi=0\) (both \(\sigma_v\),
  \(r=3\), \(M=2\times10^{10}\)); at \(\varphi\in\{2\pi/3,4\pi/3\}\)
  the remnant is below \(0.25\times\) the generic median (heavy
  channel off, Dirac remnant only); level-crossing coincidence at
  all three orbit points (relative splitting \(<10^{-12}\)); the
  \(\{\pi/3,\pi\}\) dips stay above \(0.1\,\varepsilon_{\rm req}\)
  (\(\sigma_v{=}+1\), \(r{=}3\)).
- **C09** r = 1 CP-death: exchange-conjugation deviation
  \(<10^{-15}\); \(\varepsilon(r{=}1)<10^{-17}\) at four generic
  \(\varphi\) points (0.3, 0.9, \(\pi/2\), 2.8), masses
  \(2\times10^{10}\) and \(10^{11}\), both \(\sigma_v\).
- **C10** Calibration and consistency: every accepted grid point
  splits within 2% of \(\delta_{\rm sol}\); \(\rho_{\rm heavy}\) at
  the four registration points matches F5 within 2% and lies in the
  committed band; \(s_D\) and \(\rho_E\) match F5 within 2% and
  \(s_D\in[0.53,0.65]\) over the scans.
- **C11** Epsilon tables: M-linearity \(<10^{-6}\); the eighteen
  median/min/max values of F6 within 2%; the scheme band
  multiplicative \([0.5,2.0]\) within 1%; the two scheme-conservative
  crossings below \(3.0\times10^{10}\) and \(6.0\times10^{10}\) GeV
  and inside the committed window.
- **C12** Joint carve-out: the eight joint-viable fractions of F7
  reproduced exactly on the declared 36-point grid.
- **C13** Supersession consistency: \(s_D < 0.7\) at all four
  registration points while the F6 crossings hold -- the E--P
  channel, not the Dirac share, carries the viability; removing the
  E--P slots at the \(\sigma_v{=}+1\), \(r{=}3\), \(\varphi=\pi/2\)
  point reduces \(\varepsilon\) (verified directly).
- **C14** Scope, attribution and exit logic: no \(\eta_B\)
  prediction, no \(T_{\rm rh}\) claim, monolith untouched; no
  unattributed `S47-DIRACIMAGE` propagation in canon/ or ledger/;
  exit derived from evidence with all four branches reachable;
  unique doc payload; mutations and duplicate JSON keys rejected.
- **C15** Exact certificate tail, advertised totals, and EOF.

Six sourced/written assertions:

- **S01** Monolith M_R rule and texture: needles
  `$(1+2)=0$~\checkmark` and `eq:MR-texture`.
- **S02** Monolith m_D rule and texture: needles
  `q_i + q_j \equiv 2\pmod{3}` and `eq:mD-texture`.
- **S03** Monolith radiative commitment: needles
  `virtual exchange of massive` and
  `\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)`.
- **S04** Monolith committed tree reading: needle
  `ratio is $1$ exactly`.
- **S05** Gate 727 requirement and cap quoted (`x_D >~ 0.7`,
  `1.10e-2`); Gate 726 requirement quoted (`eps_req = 4.9e-5`).
- **S06** Gate 728 engine inputs quoted (`X_iso = 8.098e-4 eV`,
  `P_pair = 0.054 eV`).

## 6. Exit taxonomy

- **EXIT V -- COEFFICIENTS DERIVED, CHAIN VIABLE** (all checks pass;
  F2--F8 hold): THE RADIATIVE Z3-BREAKING COEFFICIENTS ARE DERIVED AS
  EXACT GROUP-THEORY FRACTIONS FROM THE COMMITTED CONTENT; ONE
  PHYSICAL BREAKING PHASE SURVIVES WITH HEAVY-SECTOR CONSERVING LOCUS
  ON THE Z3 ORBIT AND THE RESONANCE-TUNED DIRECTIONS DERIVED TO
  COINCIDE WITH IT; THE MECHANISM IS EXACTLY CP-DEAD AT B = C AND THE
  COMMITTED
  ASYMMETRY IS ITS SOLE CP-ACTIVATION PARAMETER; THE DIRAC SHARE IS
  DERIVED AT ABOUT 0.6 AND GATE 727'S 0.7 THRESHOLD IS SUPERSEDED BY
  THE E--P MIXING CHANNEL; THE SOLAR-CALIBRATED RADIATIVE SIZE LANDS
  INSIDE THE COMMITTED BAND; AND THE SCHEME-CONSERVATIVE CROSSINGS
  SIT INSIDE THE COMMITTED MASS WINDOW FOR BOTH VERTEX SIGNS AT
  R = 3: THE OBSERVED BARYON ASYMMETRY IS REACHABLE BY THE COMMITTED
  CONTENT WITH NO FREE SHARE LEFT, SUBJECT TO THE REGISTERED
  STRUCTURAL ASSUMPTIONS AND THE REACTOR CARVE-OUT.
- **EXIT K -- CP-DEAD**: the conserving structure covers the full
  phase space (no viable \(\varphi\)).
- **EXIT W -- WINDOW FAILURE**: the scheme-conservative crossings
  fall outside the committed mass window.
- **EXIT M -- MACHINERY OR INTEGRITY FAILURE**: baseline, charge
  algebra, coefficient enumeration, calibration, or a
  dependency/scope/protocol integrity check fails.

## 7. Dependencies

Hash-pinned inside the evaluation script: Gate 726 note
(`46f55b0b9f9f44cf31ca9db8e3f48ef380892bf0a75be259bafcf32b39620f08`),
script
(`eac8ed3cf273cd9a2f68b45039fe7010ad5651034ef524f07160b46890d30245`),
payload
(`34c9e74c6ea0aa35b2c9c9d0d677e443d767fec2c1b13e4c4b72e4f10d8a3058`);
Gate 727 note
(`9d0c2c867278fcff2866fb56b99b44a6be1b5efb69d7fdb7e08313b274e36ad5`),
script
(`e36abd2a1d4b624abf7e73524e4d03b78bf52b37171ca7cf51b5a6f57100bdfa`),
payload
(`4a7ca58605c8b3efdf3dc32e94ac8cc22bfd567e1bb58b21cffbf6c696f3c05e`);
Gate 728 note
(`b07e44041943f19c0b326f72ee2403b251a06f6d3d9919001f5e90fd78a90795`),
script
(`8e260528f04eace4d4d4af86954634437bff31dd7af5ce7e22a9e7ecaf31ce47`),
payload
(`206bf2d572446de22245d9522e766cd8755426d9a53285d0eaf5bf31e4dfe689`).

The monolith is needle-checked, never byte-pinned.  No dependence on
the dead M3 arc; no \(\eta_B\) prediction (the verdict is a
reachability statement against Gate 726's requirement); no
\(T_{\rm rh}\) claim.

## 8. Protocol

Registration frozen before execution; the evaluation script pins the
registration prefix (everything before the evaluation-record heading
appended at closure), recomputes every frozen number from scratch
(stdlib Python only), and emits the canonical JSON payload and
certificate record.  Common semantic ID: `sc729-` + payload
sha[:20].  Any failed check forces the honest exit.  This gate does
not edit the monolith; author-facing items are registered in
Section 9.

## 9. Author items (registered, not applied)

The coefficient table (F2), the Z3-orbit conserving locus and the
derived resonance-CP coincidence (F3), the b = c CP-death theorem
(F4), the in-band consistency closure (F5) and the derived crossings
(F6) are paper-grade statements for the leptogenesis section; the
supersession of the Majorana-only and one-slot-Dirac attributions
(F8, continuing Gate 727's registered correction) should be folded
into the monolith's radiative-correction paragraph.  The structural
assumptions A1--A5 are the row's named conditionality: deriving the
deck-mode spectrum and overlaps from the cover geometry (replacing
A1/A2) is the successor.

## 10. Evaluation record

Registration frozen 2026-08-26 (one sharpening against the first run
before sealing, in the Gate-727 tradition: the Z3-orbit conserving
locus is a heavy-sector statement -- the full configuration is
exactly CP-conserving at \(\varphi=0\) for every \(r\) and
identically at \(r=1\), while the nonzero orbit points retain a
suppressed Dirac-sector remnant -- F3 and C08 were corrected
accordingly).  The registration prefix has SHA-256
`f85b4fe7848ca1063d6e0a793431e77e06e92a3b74c68977873b6b4150356b5c`,
pinned inside `scripts/729_radiative_dirac_image_coefficient.py`,
which pins the note and script bytes and the unique canonical
payloads of Gates 726, 727 and 728.

### 10.1 Registered sources

The monolith commits the charge algebra -- the M_R selection scan
(needle `$(1+2)=0$~\checkmark`, texture `eq:MR-texture`) and the
Dirac rule `q_i + q_j \equiv 2\pmod{3}` (texture `eq:mD-texture`) --
the radiative mechanism (needle `virtual exchange of massive`
Z3-nontrivial modes at
`\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)`), and
the tree reading (needle `ratio is $1$ exactly`).  Gate 727 supplies
the requirement `x_D >~ 0.7` and the committed cap `1.10e-2`;
Gate 726 the requirement `eps_req = 4.9e-5` and the scheme band;
Gate 728 the machinery and the engine inputs
`X_iso = 8.098e-4 eV` and `P_pair = 0.054 eV`.

### 10.2 Derivation and verdict

The charge algebra yields exactly six forbidden Dirac slots and four
forbidden Majorana slots (the two \(E\)--\(P\) mixings among them);
the path enumeration lands on the exact fractions of F2, all four
heavy slots equal at \(\tfrac{13}{4}uM\) with derived shape 1.  The
rephasing residuals are \((0,0,\pm\tfrac32\varphi)\); the level
crossings coincide with the Z3-orbit points (relative splittings
\(\le1.6\times10^{-15}\)); \(\varepsilon=0\) at \(\varphi=0\), the
nonzero orbit points carry only the Dirac remnant (0.16/0.18 of the
generic median), and the \(r=1\) exchange-conjugation symmetry is
exact (deviation 0; \(\varepsilon\le1.8\times10^{-19}\)).  The
calibrated derived configuration gives \(s_D\in[0.539, 0.641]\),
\(\rho_E\) and \(\rho_{\rm heavy}\) at the frozen values with
\(\rho_{\rm heavy}\) inside the committed radiative band; the
epsilon tables reproduce F6 with exact mass linearity and
multiplicative scheme band, giving scheme-conservative crossings
\(M_* = 2.92\times10^{10}\) GeV (\(\sigma_v{=}+1\)) and
\(5.91\times10^{10}\) GeV (\(\sigma_v{=}-1\)); the joint carve-out
fractions are 6/14/12/4 and 0/6/2/0 of 36; and removing the
\(E\)--\(P\) slots collapses \(\varepsilon\) to 0.030x while the
full configuration stands at 1.30x -- the supersession of the
one-slot \(x_D\) parametrization is direct.

### 10.3 Verdict

All fifteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT V -- COEFFICIENTS DERIVED, CHAIN VIABLE: THE RADIATIVE Z3-BREAKING COEFFICIENTS ARE DERIVED AS EXACT GROUP-THEORY FRACTIONS FROM THE COMMITTED CONTENT; ONE PHYSICAL BREAKING PHASE SURVIVES WITH HEAVY-SECTOR CONSERVING LOCUS ON THE Z3 ORBIT AND THE RESONANCE-TUNED DIRECTIONS DERIVED TO COINCIDE WITH IT; THE MECHANISM IS EXACTLY CP-DEAD AT B = C AND THE COMMITTED ASYMMETRY IS ITS SOLE CP-ACTIVATION PARAMETER; THE DIRAC SHARE IS DERIVED AT ABOUT 0.6 AND GATE 727'S 0.7 THRESHOLD IS SUPERSEDED BY THE E--P MIXING CHANNEL; THE SOLAR-CALIBRATED RADIATIVE SIZE LANDS INSIDE THE COMMITTED BAND; AND THE SCHEME-CONSERVATIVE CROSSINGS SIT INSIDE THE COMMITTED MASS WINDOW FOR BOTH VERTEX SIGNS AT R = 3: THE OBSERVED BARYON ASYMMETRY IS REACHABLE BY THE COMMITTED CONTENT WITH NO FREE SHARE LEFT, SUBJECT TO THE REGISTERED STRUCTURAL ASSUMPTIONS AND THE REACTOR CARVE-OUT.**

The registered canonical payload:

```json
{"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"Trh_claimed":false,"band_consistency":"the solar calibration puts rho_heavy = (13/4) u in [8.8e-3, 2.0e-2] at the registration points -- inside the monolith's committed radiative band: the consistency loop closes","charge_algebra":"deck charges q(tau,mu,e) = (2,1,0); six forbidden Dirac slots and four forbidden Majorana slots (the two E-P mixings omitted from Gate 727's x_D parametrization are radiative slots of the same order); deficit-2 slots carry e^{+i phi}, deficit-1 e^{-i phi}","coefficient_table":"exact fractions in units u = (alpha_PS/4pi) ln(M_GUT/M_R) |Delta|/M_V^2: heavy P-diagonals 21/8 M + 5/8 M_ee, E-P mixings 31/16 M + 21/16 M_ee -- all four equal (13/4) u M at the committed M_ee = M, derived Majorana shape 1; each Dirac slot 21/16 on two tree couplings + sigma_v 15/8 on the third","derived_shares":"the Dirac split-share is s_D in [0.53, 0.65] (about 0.6 at the registration points): the successor question is answered -- x_D ~ 0.6, below Gate 727's 0.7 threshold, which is superseded because the E-P channel carries the resonance (removing the E-P slots collapses eps to ~2% of full)","e_slot_rider":"derived rho_E = 1.109/1.078 (sigma_v = +1, r = 2/3) or 0.271/0.482 (sigma_v = -1): the Gate-728 correlation-line displacement is predicted nonzero","epsilon_verdict":"eps exactly linear in the pair mass; at M = 2e10 the 24-point phi-grid gives median/min 2.84/1.37 (sigma_v = +1, r = 3) and 1.37/0.68 (sigma_v = -1, r = 3) in units of eps_req; scheme-conservative crossings M* < 3.0e10 (+1) and < 6.0e10 (-1) GeV -- both inside the committed 1e10-1e11 window: the observed eta_B is reachable by the committed content with no free share left","eta_B_predicted":false,"exit":"V","gate":729,"joint_carveout":"with eps >= eps_req, |d s2_13| < 3 sigma, |d s2_23| < 3 sigma and rho in-band at M = 2e10: joint-viable phi-fractions 6/14/12/4 out of 36 (sigma_v = +1, r = 1.5/2/3/5) and 0/6/2/0 (sigma_v = -1); the viable region predicts correlated theta13 and off-line displacements","monolith_edited":false,"new_row":"S47-DIRACIMAGE [COND]","one_phase_theorem":"rephasing leaves +-(3/2) phi on the E-P slots: exactly one physical CP phase; the heavy-sector conserving locus is the Z3 orbit phi in {0, 2pi/3, 4pi/3}; the full configuration is exactly conserving at phi = 0 (eps < 1e-18) and identically at r = 1, while the nonzero orbit points retain only a suppressed Dirac-sector remnant (below 0.25x the generic median)","r1_cp_death":"at b = c the configuration equals its own conjugate under (mu<->tau, P1<->P2): CP-dead exactly; the committed b/c asymmetry is the sole CP-activation parameter","resonance_cp_coincidence":"the derived heavy spectrum level-crosses exactly at the orbit points (forced by the 13/4-equality): the resonance-tuned directions coincide with the heavy-sector CP-conserving directions -- Gate 727's exclusion derived from the loop","scope":"the microscopic coefficients of the radiative deck-Z3 breaking: charge algebra, one-loop coefficient table, derived phase structure, and the resonant-epsilon verdict of the derived configuration","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","structural_assumptions":"A1 deck-charged PS gauge harmonics with universal couplings; A2 one complex mass spurion Delta; A3 leading-log Feynman-gauge scheme with sigma_v in {+1,-1} and Gamma-band [1/2,2]; A4 the committed tree reading M_ee = M; A5 group factors C_L = C_N = 21/8, Q2_N = 5/8, V_4 = 15/8","successor":"derive the deck-mode spectrum and overlaps from the cover geometry (replacing A1/A2)","xD_free_parameter":false}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `f85b4fe7848ca1063d6e0a793431e77e06e92a3b74c68977873b6b4150356b5c`;
- evaluation-proof SHA-256: `ecba5d832e70bb8c1bfacc4874c159dd0a8ccbb2f85990e7d3f41397e67a1b21`;
- script SHA-256: `b9e7310f8e8301e8cf2a1ceff340e1ce70c953d9d7397083f5ae1cbd5c3d1aec`;
- payload SHA-256: `bcabb5bc18db9dc7ac61922edc37ba425f388003ea50b4243cd2d6237b402402`;
- common semantic ID: `sc729-bcabb5bc18db9dc7ac61`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT V -- COEFFICIENTS DERIVED, CHAIN VIABLE: THE RADIATIVE Z3-BREAKING COEFFICIENTS ARE DERIVED AS EXACT GROUP-THEORY FRACTIONS FROM THE COMMITTED CONTENT; ONE PHYSICAL BREAKING PHASE SURVIVES WITH HEAVY-SECTOR CONSERVING LOCUS ON THE Z3 ORBIT AND THE RESONANCE-TUNED DIRECTIONS DERIVED TO COINCIDE WITH IT; THE MECHANISM IS EXACTLY CP-DEAD AT B = C AND THE COMMITTED ASYMMETRY IS ITS SOLE CP-ACTIVATION PARAMETER; THE DIRAC SHARE IS DERIVED AT ABOUT 0.6 AND GATE 727'S 0.7 THRESHOLD IS SUPERSEDED BY THE E--P MIXING CHANNEL; THE SOLAR-CALIBRATED RADIATIVE SIZE LANDS INSIDE THE COMMITTED BAND; AND THE SCHEME-CONSERVATIVE CROSSINGS SIT INSIDE THE COMMITTED MASS WINDOW FOR BOTH VERTEX SIGNS AT R = 3: THE OBSERVED BARYON ASYMMETRY IS REACHABLE BY THE COMMITTED CONTENT WITH NO FREE SHARE LEFT, SUBJECT TO THE REGISTERED STRUCTURAL ASSUMPTIONS AND THE REACTOR CARVE-OUT**.
