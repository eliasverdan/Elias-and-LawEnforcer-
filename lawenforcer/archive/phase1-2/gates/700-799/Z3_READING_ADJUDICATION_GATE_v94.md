# Z3 READING ADJUDICATION GATE (v94)

**Gate 732.  Programme bath application IX: adjudicating the two
readings of the deck Z3 from committed content, and pricing the
solar lifting against every channel that survives.**

Registered 2026-08-26.  Evaluation script:
`scripts/732_z3_reading_adjudication.py` (Pending Script 732).
Proposes row `S50-READINGADJ [COND]`.

---

## 1. Purpose

Gate 731 proved that no perturbative exchange can violate the deck-Z3
grading, and registered the resulting tension between the monolith's
gauge-invariance justification of the \(M_R\) texture and its claim
that radiative corrections violate exact Z3 invariance.  It left the
choice of reading as an open author item.

That framing was too weak.  **The monolith already assigns the two
readings, sector by sector**, in the paragraph Gate 729 pinned for a
different purpose: the \(\nu_R\) sector is committed to *flat*
deck-character profiles with **no per-wavefunction \(e^{-S}\)
factors**, while the \(\epsilon^{q}\) per-wavefunction suppression is
`rule used for the \emph{Dirac} entries`.  The forbidden entries that
lift the pseudo-Dirac pair -- \(\delta M_{\tau\tau}\),
\(\delta M_{\mu\mu}\) -- live in the \(\nu_R\) sector, where the
committed reading is the exact one.  This gate reads that assignment
off the source, applies Gate 731's theorem where the assignment puts
it, and prices \(\delta_{\rm sol}\) against every channel that
survives.

## 2. Registered sources and frozen inputs

**Monolith** (needle-checked, never byte-pinned).  The sector
assignment: `no per-wavefunction $e^{-S}$` for the \(\nu_R\) profiles
with `ratio is $1$ exactly`, against the alternative in which each
`wavefunction individually carries an $\epsilon^{q}$ suppression`,
which is the `rule used for the \emph{Dirac} entries` and would drive
the ratio `to $\epsilon^{\pm3}$ and flip the ordering`.  The
sub-leading instanton sectors `populate the remaining matrix
positions`.  The radiative claim `violate exact $\Z_3$ invariance` and
the instanton size `e^{-S_{\mathrm{frac}}}\sim 10^{-4}`.

**Gate 731** (hash-pinned): the perturbative-exactness theorem
(`1089` vertices, `zero violations`) and the registered author item
that the reading `must be declared once`.  **Gates 729, 730**
(hash-pinned): the charge algebra of the forbidden slots, the
calibrated \(\rho_{\rm heavy}\) band, and the inverted spurion band.

**Committed constants:** \(\delta_{\rm sol}=1.2723\times10^{-2}\),
\(e^{-S_{\rm frac}}=10^{-4}\) (so \(S_{\rm frac}=9.2103\)),
\(\rho_{\rm heavy}\in[8.871\times10^{-3},1.959\times10^{-2}]\)
(Gate 729), \(|\Delta|/M_V^2\in[0.0595,0.1483]\) (Gate 730).

**Declared reading R7** (this gate's only new one): the monolith's
sector assignment is normative -- where it states a reading for a
sector, that reading governs that sector's forbidden entries.

## 3. Frozen claims

**F1 (the assignment is in the source).**  The monolith names both
readings in one paragraph and assigns them to different sectors: flat
profiles with no per-wavefunction \(e^{-S}\) for \(\nu_R\) (giving
\(M_{ee}/M_{\tau\mu}=1\) exactly), and \(\epsilon^{q}\)
per-wavefunction suppression for the Dirac entries.  Both halves are
present verbatim and are distinct strings.  **The reading question is
therefore not open: it is answered differently for the two sectors.**

**F2 (the theorem applies where it matters).**  The pseudo-Dirac
lifting requires a diagonal \(M_R\) entry: with only the allowed
\(M_{\tau\mu}\) the block is \(\begin{psmallmatrix}0&M\\
M&0\end{psmallmatrix}\) and is exactly degenerate.  The needed
entries \(M_R^{\tau\tau}\) and \(M_R^{\mu\mu}\) carry deck deficits 1
and 2 and live in the \(\nu_R\) sector, where F1 commits the exact
reading.  Gate 731's theorem therefore applies without further
assumption: **the forbidden \(M_R\) entries are exactly zero to all
orders in perturbation theory**, and the monolith's
\(\alpha_{\rm PS}/(4\pi)\ln(M_{\rm GUT}/M_R)\) estimate for
\(\delta M_{\tau\tau},\delta M_{\mu\mu}\) has no support.

**F3 (the surviving channels, priced).**  Three channels survive the
assignment, and all three land at the same order:

| channel | sector / reading | size relative to the allowed entry |
|---|---|---|
| \(M_R\) instanton | \(\nu_R\) / exact | \(e^{-S_{\rm frac}}=10^{-4}\) |
| Dirac forbidden, deficit 1 | \(m_D\) / \(\epsilon^{q}\) | \(e^{-S_{\rm frac}}=10^{-4}\) |
| Dirac forbidden, deficit 2 | \(m_D\) / \(\epsilon^{q}\) | \(e^{-2S_{\rm frac}}=10^{-8}\) |

The best available is \(10^{-4}\).  Note the second row is the
monolith's own mechanism for the charged-lepton matrix, where
sub-leading instanton sectors `populate the remaining matrix
positions` at \(e^{-2S},e^{-3S}\).

**F4 (the shortfall).**  Against
\(\delta_{\rm sol}=1.2723\times10^{-2}\) the best committed channel is
short by a factor **127.23**.  Closing the gap by making the
instanton cheaper requires
\(S_{\rm frac}\le-\ln\delta_{\rm sol}=4.3644\), i.e. **at most
0.4739 of the committed \(S_{\rm frac}=9.2103\)** -- the fractional
instanton action would have to be less than half its committed value.

**F5 (the alternative branch is not a perturbation).**  Switching the
\(\nu_R\) sector to the \(\epsilon^{q}\) reading -- the only way to
license a per-wavefunction suppression there -- drives
\(M_{ee}/M_{\tau\mu}\) to \(\epsilon^{\pm3}\).  At
\(\epsilon=10^{-4}\) that is \(10^{\mp12}\), and since
\(X_{\rm iso}=a^2/M_{ee}\) the committed isolated mass moves by
**twelve orders of magnitude**.  The 2+1 engine inputs used by every
gate from 725 to 731 (\(X_{\rm iso}=8.098\times10^{-4}\) eV,
\(P_{\rm pair}=0.054\) eV) do not survive that switch.  Both branches
of the assignment are therefore costly: the committed one forbids the
lifting, the alternative one destroys the texture.

**F6 (what this does and does not touch).**  Gates 727--731 are
conditional on the lifting *existing* at \(\delta_{\rm sol}\), which
they take as a datum and calibrate to; their structural results --
the coefficient table, the one-phase and CP-death theorems, the
tower, the universality theorem, the caps -- are untouched.  What
fails is the *source*: Gate 727's observation that
\(\delta_{\rm sol}\) lies inside the radiative band
\([0.5,5]\times10^{-2}\) is a statement about the band's arithmetic,
not about an available mechanism.  Priced against the calibrated
requirements: Gate 729's \(\rho_{\rm heavy}\) band needs
\(89\)--\(196\times\) more than \(10^{-4}\), and Gate 730's
\(|\Delta|/M_V^2\) band needs \(595\)--\(1483\times\) more.

**F7 (the correction to Gate 731's framing).**  Gate 731 registered
the reading as an item the author `must be declared once`.  That is
superseded: the author has already declared it, per sector, and the
declaration forbids the radiative lifting.  The live question is not
*which reading* but *what supplies \(\delta_{\rm sol}\)* -- and the
answer must come from outside the committed content, or from a
fractional instanton action less than half the committed one.

## 4. Construction

Stdlib only, and deliberately thin: the physics content is the
sourced assignment plus arithmetic.  The gate re-derives the deck
deficits of the forbidden \(M_R\) slots from the committed charges
(Gate 729's algebra), re-runs Gate 731's grading closure over all
1089 vertices, prices the three surviving channels, and computes the
shortfall, the rescue threshold and the alternative-branch cost.  No
new dynamical assumption is introduced; R7 is the only new declared
reading.

## 5. Checks

Fifteen computed/static checks:

- **C01** Collision freedom: one Gate-732 note, one 732 script, no
  stray witness file.
- **C02** Unique evaluation markers, frozen registration prefix,
  sealed evaluation proof.
- **C03** Frozen dependency bytes and canonical payloads for Gates
  729, 730 and 731.
- **C04** Needles: both halves of the sector assignment, the
  ordering-flip cost, the sub-leading instanton population, the
  radiative claim, the instanton size, and Gate 731's theorem tokens.
- **C05** Assignment distinctness: the flat-\(\nu_R\) and
  \(\epsilon^{q}\)-Dirac strings are both present, are distinct, and
  the flat one co-occurs with `ratio is $1$ exactly`.
- **C06** Deficits: \(M_R^{\tau\tau}\) and \(M_R^{\mu\mu}\) carry deck
  deficits 1 and 2 respectively under the committed charges, and
  \(M_{\tau\mu}\), \(M_{ee}\) carry deficit 0.
- **C07** Degeneracy: the antidiagonal block with only the allowed
  entry has exactly equal singular values (split \(<10^{-15}\)), so a
  forbidden diagonal entry is necessary for any lifting.
- **C08** Grading closure re-run: all 1089 vertices with \(k=2,\dots,6\)
  deck characters give exactly \(\delta(\sum a\equiv0)\); zero
  violations.
- **C09** Channel table: the three surviving sizes are
  \(10^{-4},10^{-4},10^{-8}\) and the maximum is \(10^{-4}\).
- **C10** Shortfall: \(\delta_{\rm sol}/10^{-4}=127.23\) within 1%.
- **C11** Rescue threshold: \(-\ln\delta_{\rm sol}=4.3644\) within
  \(10^{-3}\), \(S_{\rm frac}=9.2103\) within \(10^{-3}\), ratio
  \(0.4739\) within \(10^{-3}\), and the threshold strictly below the
  committed value.
- **C12** Alternative-branch cost: \(\epsilon^{\pm3}=10^{\mp12}\) and
  the induced \(\log_{10}\) shift in \(X_{\rm iso}=a^2/M_{ee}\) is
  \(\pm12\) exactly.
- **C13** Chain pricing: Gate 729's \(\rho_{\rm heavy}\) band over
  \(10^{-4}\) gives \([88.7,195.9]\) and Gate 730's spurion band gives
  \([595,1483]\), each within 1%; the structural payload fields of
  Gates 727--731 are unaffected (their conditionality is on the
  lifting's value, not its source).
- **C14** Scope, attribution and exit logic: no \(\eta_B\) prediction,
  no monolith edit, no new dynamical assumption, the missing source
  named rather than supplied; no unattributed `S50-READINGADJ`
  propagation in canon/ or ledger/; exit derived from evidence with
  all four branches reachable; unique doc payload; mutations and
  duplicate JSON keys rejected.
- **C15** Exact certificate tail, advertised totals, and EOF.

Six sourced/written assertions:

- **S01** Flat \(\nu_R\) reading: needles `no per-wavefunction $e^{-S}$`
  and `ratio is $1$ exactly`.
- **S02** Dirac reading: needles
  `wavefunction individually carries an $\epsilon^{q}$ suppression`
  and `rule used for the \emph{Dirac} entries`.
- **S03** Alternative-branch cost: needle
  `to $\epsilon^{\pm3}$ and flip the ordering`.
- **S04** Sub-leading instanton population: needle
  `populate the remaining matrix positions`.
- **S05** Radiative claim and instanton size: needles
  `violate exact $\Z_3$ invariance` and
  `e^{-S_{\mathrm{frac}}}\sim 10^{-4}`.
- **S06** Gate 731's theorem quoted: needles `1089` and
  `zero violations`.

## 6. Exit taxonomy

- **EXIT R -- READING ADJUDICATED, SOURCE MISSING** (all checks pass;
  F1--F7 hold): THE MONOLITH ALREADY ASSIGNS THE TWO READINGS SECTOR
  BY SECTOR -- FLAT DECK-CHARACTER PROFILES WITH NO PER-WAVEFUNCTION
  SUPPRESSION FOR THE NU_R SECTOR, THE EPSILON-Q RULE FOR THE DIRAC
  ENTRIES -- SO THE READING QUESTION GATE 731 REGISTERED AS OPEN IS
  ALREADY ANSWERED, AND ANSWERED WITH THE EXACT READING IN EXACTLY
  THE SECTOR WHERE THE PSEUDO-DIRAC LIFTING LIVES; GATE 731'S
  EXACTNESS THEOREM THEREFORE APPLIES WITHOUT FURTHER ASSUMPTION AND
  THE FORBIDDEN M_R ENTRIES ARE EXACTLY ZERO TO ALL PERTURBATIVE
  ORDERS, LEAVING THREE COMMITTED CHANNELS THAT ALL LAND AT OR BELOW
  1E-4 AND FALL SHORT OF THE SOLAR SPLITTING BY A FACTOR 127; CLOSING
  THE GAP WOULD REQUIRE A FRACTIONAL INSTANTON ACTION BELOW HALF ITS
  COMMITTED VALUE, WHILE SWITCHING THE NU_R SECTOR TO THE OTHER
  READING MOVES THE ISOLATED MASS BY TWELVE ORDERS AND DESTROYS THE
  2+1 ENGINE INPUTS USED BY EVERY GATE FROM 725 ONWARD: THE
  STRUCTURAL RESULTS OF GATES 727--731 STAND, BUT THE SOLAR LIFTING
  HAS NO COMMITTED SOURCE, AND THAT -- NOT THE CHOICE OF READING --
  IS THE LIVE OPEN ITEM.
- **EXIT S -- SOURCE SUFFICIENT**: some surviving committed channel
  reaches \(\delta_{\rm sol}\).
- **EXIT U -- UNDECIDED**: the sector assignment is absent or does not
  distinguish the two readings.
- **EXIT M -- MACHINERY OR INTEGRITY FAILURE**: the deficits, the
  degeneracy, the grading closure, or a dependency/scope/protocol
  check fails.

## 7. Dependencies

Hash-pinned inside the evaluation script: Gate 729 note
(`e531ddf248467f7abd89c7f1f1fd06e22a306627e1c7a292268abda5f3805b85`);
Gate 730 note
(`1ed72c737ecc4ab7917e6ae80a27eb9432008354db3728548b178b82a680d11e`);
Gate 731 note
(`229f016ed32fc6e583a1ebd56f0dd6984a4fd09d1c8c819fcece9d802797ffed`)
and script
(`7f4116f19ac7d4c5b40a22d75901e5a8c87a125d5b02b2b83dd7109d62fd0743`).
The canonical payloads are re-read from the notes at run time and
pinned by their common IDs `sc729-bcabb5bc18db9dc7ac61`,
`sc730-8cd088b6ce01fc2c4e39` and `sc731-4c21116bb8305f403d7d`.

The monolith is needle-checked, never byte-pinned.  No \(\eta_B\)
prediction; no new dynamical assumption; the missing source is named,
not supplied.

## 8. Protocol

Registration frozen before execution; the evaluation script pins the
registration prefix (everything before the evaluation-record heading
appended at closure), recomputes every frozen number from scratch
(stdlib Python only), and emits the canonical JSON payload and
certificate record.  Common semantic ID: `sc732-` + payload sha[:20].
Any failed check forces the honest exit.  This gate does not edit the
monolith; author-facing items are registered in Section 9.

## 9. Author items (registered, not applied)

**Principal item.**  The sentence asserting that radiative corrections
`violate exact $\Z_3$ invariance` should be withdrawn or rewritten:
under the monolith's own \(\nu_R\)-sector reading it is forbidden by
F2, and the estimate it carries
(\(\delta m/m\sim\alpha/4\pi\sim\) few %) is unsupported.  The
paragraph's own alternative -- sub-leading instanton effects -- is the
only committed channel, and it is 127 times too small.

**Consequent item.**  The solar splitting needs a source.  Three
routes are visible from committed content, each with a price: reduce
\(S_{\rm frac}\) below 4.36 (less than half the committed value);
abandon flat \(\nu_R\) profiles and rebuild the 2+1 engine inputs
(F5); or introduce a Z3-breaking sector that the current content does
not contain.  Naming which route the programme takes is the successor
to this gate, and it is upstream of everything in Gates 725--731.

## 10. Evaluation record

Registration frozen 2026-08-26; no frozen claim required correction
against the first run.  The registration prefix has SHA-256
`5a05432502ff8082446168f99fadb6b9bec9ebd4adb68213f300021d01050edf`,
pinned inside `scripts/732_z3_reading_adjudication.py`, which pins the
note bytes and common IDs of Gates 729, 730 and 731 and the script
bytes of Gate 731.

### 10.1 Registered sources

The monolith's sector assignment is a single paragraph.  The
\(\nu_R\) profiles are committed flat -- `no per-wavefunction $e^{-S}$`
-- with `ratio is $1$ exactly`; the alternative, in which each
`wavefunction individually carries an $\epsilon^{q}$ suppression`, is
identified as the `rule used for the \emph{Dirac} entries` and would
drive the ratio `to $\epsilon^{\pm3}$ and flip the ordering`.  The
sub-leading instanton sectors
`populate the remaining matrix positions`.  The radiative claim is `violate exact $\Z_3$ invariance`
and the instanton size `e^{-S_{\mathrm{frac}}}\sim 10^{-4}`.  Gate 731
supplies the exactness theorem (`1089` vertices, `zero violations`).

### 10.2 The adjudication

The two reading-strings occur exactly once each, are distinct, and sit
161 bytes apart with `ratio is $1$ exactly` between them: the
assignment is made in one place and made differently for the two
sectors.  The forbidden \(M_R\) entries carry deck deficits 1
(\(\tau\tau\)) and 2 (\(\mu\mu\)) while \(M_{\tau\mu}\) and
\(M_{ee}\) carry 0, and the allowed-only antidiagonal block is exactly
degenerate (split 0): a forbidden diagonal entry is necessary for any
lifting, and it lives in the sector committed to the exact reading.
Gate 731's theorem re-runs here with zero violations over all 1089
vertices.

### 10.3 The pricing

The three surviving channels are \(10^{-4}\), \(10^{-4}\) and
\(10^{-8}\); the best is \(10^{-4}\) against
\(\delta_{\rm sol}=1.2723\times10^{-2}\), a shortfall of
**127.23**.  The instanton rescue needs \(S_{\rm frac}\le4.3644\)
against the committed \(9.2103\) -- a ratio of \(0.4739\).  The
alternative branch drives \(M_{ee}/M_{\tau\mu}\) to \(10^{-12}\),
moving \(X_{\rm iso}\) by exactly twelve orders.  Priced against the
calibrated requirements, Gate 729's \(\rho_{\rm heavy}\) band needs
\(88.7\)--\(195.9\times\) more than \(10^{-4}\) and Gate 730's spurion
band \(595\)--\(1483\times\) more; the upstream structural payloads
are untouched.

### 10.4 Verdict

All fifteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT R -- READING ADJUDICATED, SOURCE MISSING: THE MONOLITH ALREADY ASSIGNS THE TWO READINGS SECTOR BY SECTOR -- FLAT DECK-CHARACTER PROFILES WITH NO PER-WAVEFUNCTION SUPPRESSION FOR THE NU_R SECTOR, THE EPSILON-Q RULE FOR THE DIRAC ENTRIES -- SO THE READING QUESTION GATE 731 REGISTERED AS OPEN IS ALREADY ANSWERED, AND ANSWERED WITH THE EXACT READING IN EXACTLY THE SECTOR WHERE THE PSEUDO-DIRAC LIFTING LIVES; GATE 731'S EXACTNESS THEOREM THEREFORE APPLIES WITHOUT FURTHER ASSUMPTION AND THE FORBIDDEN M_R ENTRIES ARE EXACTLY ZERO TO ALL PERTURBATIVE ORDERS, LEAVING THREE COMMITTED CHANNELS THAT ALL LAND AT OR BELOW 1E-4 AND FALL SHORT OF THE SOLAR SPLITTING BY A FACTOR 127; CLOSING THE GAP WOULD REQUIRE A FRACTIONAL INSTANTON ACTION BELOW HALF ITS COMMITTED VALUE, WHILE SWITCHING THE NU_R SECTOR TO THE OTHER READING MOVES THE ISOLATED MASS BY TWELVE ORDERS AND DESTROYS THE 2+1 ENGINE INPUTS USED BY EVERY GATE FROM 725 ONWARD: THE STRUCTURAL RESULTS OF GATES 727--731 STAND, BUT THE SOLAR LIFTING HAS NO COMMITTED SOURCE, AND THAT -- NOT THE CHOICE OF READING -- IS THE LIVE OPEN ITEM.**

The registered canonical payload:

```json
{"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"alternative_branch_cost":"switching the nu_R sector to the epsilon^q reading drives M_ee/M_taumu to epsilon^{+-3} = 1e-12, moving X_iso = a^2/M_ee by twelve orders: the 2+1 engine inputs used by every gate from 725 to 731 do not survive that switch","chain_impact":"Gates 727-731 calibrate to the lifting as a datum, so their structural results (the coefficient table, the one-phase and CP-death theorems, the exact tower, the universality theorem, the caps) are untouched; what fails is the SOURCE -- Gate 729's rho_heavy band needs 89-196x more than 1e-4 and Gate 730's spurion band 595-1483x","declared_reading_R7":"the monolith's sector assignment is normative: where it states a reading for a sector, that reading governs that sector's forbidden entries","eta_B_predicted":false,"exit":"R","gate":732,"gate731_framing_superseded":"Gate 731 registered the reading as an item the author must declare once; the author has already declared it per sector, and the declaration forbids the radiative lifting -- the live question is not which reading but what supplies delta_sol","monolith_edited":false,"new_dynamical_assumption":false,"new_row":"S50-READINGADJ [COND]","radiative_estimate_unsupported":"the monolith's alpha_PS/(4pi) ln(M_GUT/M_R) estimate for delta M_tautau, delta M_mumu has no support under its own nu_R-sector reading","rescue_threshold":"closing the gap through the instanton requires S_frac <= 4.3644 against the committed 9.2103, i.e. at most 0.4739 of it -- less than half the committed fractional instanton action","scope":"adjudicating the two readings of the deck Z3 from committed content and pricing the solar lifting against every channel that survives","sector_assignment":"the monolith assigns the readings sector by sector in one paragraph: FLAT deck-character profiles with no per-wavefunction e^-S for the nu_R sector (giving M_ee/M_taumu = 1 exactly), and the epsilon^q per-wavefunction suppression as the rule used for the DIRAC entries -- so the reading question Gate 731 registered as open is already answered, differently for the two sectors","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","shortfall":"the best committed channel falls short of delta_sol = 1.2723e-2 by a factor 127.23","source_supplied":false,"successor":"name the route the programme takes for the solar lifting: reduce S_frac below 4.36, abandon flat nu_R profiles and rebuild the 2+1 engine inputs, or introduce a Z3-breaking sector the current content does not contain","surviving_channels":"M_R instanton at e^-S_frac = 1e-4; Dirac forbidden deficit-1 at e^-S_frac = 1e-4; Dirac forbidden deficit-2 at e^-2S_frac = 1e-8 -- best available 1e-4, the same order the monolith itself uses for sub-leading instanton sectors populating the remaining matrix positions","theorem_applies":"the pseudo-Dirac lifting needs a diagonal M_R entry (with only the allowed M_taumu the antidiagonal block is exactly degenerate); M_R^tautau and M_R^mumu carry deck deficits 1 and 2 and live in the nu_R sector, where the committed reading is the exact one -- so Gate 731's exactness theorem applies without further assumption and the forbidden M_R entries are exactly zero to all perturbative orders"}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `5a05432502ff8082446168f99fadb6b9bec9ebd4adb68213f300021d01050edf`;
- evaluation-proof SHA-256: `b7a6a0381eb968f2535b9f53614b3a2d3d76e961790715751e9ad95dd51db5f6`;
- script SHA-256: `c27eccc3166e83d7b512f3c2aa189ebcfc8869c62422b7468540e6df8e8048aa`;
- payload SHA-256: `12d111a55be7403f8d26da2a0f9251ea3b5f90fcd49b9c1b3e08134be3b4d9b4`;
- common semantic ID: `sc732-12d111a55be7403f8d26`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT R -- READING ADJUDICATED, SOURCE MISSING: THE MONOLITH ALREADY ASSIGNS THE TWO READINGS SECTOR BY SECTOR -- FLAT DECK-CHARACTER PROFILES WITH NO PER-WAVEFUNCTION SUPPRESSION FOR THE NU_R SECTOR, THE EPSILON-Q RULE FOR THE DIRAC ENTRIES -- SO THE READING QUESTION GATE 731 REGISTERED AS OPEN IS ALREADY ANSWERED, AND ANSWERED WITH THE EXACT READING IN EXACTLY THE SECTOR WHERE THE PSEUDO-DIRAC LIFTING LIVES; GATE 731'S EXACTNESS THEOREM THEREFORE APPLIES WITHOUT FURTHER ASSUMPTION AND THE FORBIDDEN M_R ENTRIES ARE EXACTLY ZERO TO ALL PERTURBATIVE ORDERS, LEAVING THREE COMMITTED CHANNELS THAT ALL LAND AT OR BELOW 1E-4 AND FALL SHORT OF THE SOLAR SPLITTING BY A FACTOR 127; CLOSING THE GAP WOULD REQUIRE A FRACTIONAL INSTANTON ACTION BELOW HALF ITS COMMITTED VALUE, WHILE SWITCHING THE NU_R SECTOR TO THE OTHER READING MOVES THE ISOLATED MASS BY TWELVE ORDERS AND DESTROYS THE 2+1 ENGINE INPUTS USED BY EVERY GATE FROM 725 ONWARD: THE STRUCTURAL RESULTS OF GATES 727--731 STAND, BUT THE SOLAR LIFTING HAS NO COMMITTED SOURCE, AND THAT -- NOT THE CHOICE OF READING -- IS THE LIVE OPEN ITEM**.
