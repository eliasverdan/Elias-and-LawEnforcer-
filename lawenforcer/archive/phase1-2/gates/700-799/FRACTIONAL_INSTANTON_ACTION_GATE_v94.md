# FRACTIONAL INSTANTON ACTION GATE (v94)

**Gate 733.  Programme bath application X: pricing route 1 -- can the
fractional instanton action be made small enough to source the solar
lifting?**

Registered 2026-08-26.  Evaluation script:
`scripts/733_fractional_instanton_action.py` (Pending Script 733).
Proposes row `S51-SFRACCLOSED [COND]`.

---

## 1. Purpose

Gate 732 left three routes for the missing solar lifting and priced
none of them.  Route 1 was: reduce \(S_{\rm frac}\) below 4.36, so
that the fractional instanton is cheap enough to supply
\(\delta_{\rm sol}=1.2723\times10^{-2}\).  This gate prices it.

The answer turns on a fact Gate 732 did not use: **\(S_{\rm frac}\) is
not an estimate in this programme, it is derived.**  The monolith
gives it in closed form, evaluates it at a named coupling, derives its
prefactor by counting group elements, and ties the same exponential to
a fitted observable.  Each of those is a knob route 1 would have to
turn, and each turns out to be pinned.

The gate also corrects Gate 732's own arithmetic: the
\(e^{-S_{\rm frac}}\sim10^{-4}\) that Gate 732 (and Gate 727 before
it) used is the value at a coupling the monolith explicitly labels
**retired**.

## 2. Registered sources and frozen inputs

**Monolith** (needle-checked, never byte-pinned).  The derivation
`S_{\mathrm{frac}} = \frac{8\pi^2}{|T^*|\,g^2}` evaluated as
`= \frac{8\pi^2}{24\,g^2}\approx 7.5` at the determinant-slaved
Pati--Salam coupling `(g\approx 0.663)`, with the note that
`the retired value $g\approx 0.58$` gave \(S_{\rm frac}\approx9.63\);
the vanishing one-loop beta function -- `vanishes: $b_0=0$` -- for
\(SU(4)\) with \(3\times\mathbf{16}\oplus2\times\mathbf{45}\); the
derived prefactor `N_\omega=|T^*|/3=8` counting the \(T^*\) elements
projecting to \(\omega\); the resulting down-type prediction
`\approx 4.5\times 10^{-3}\,y_t`; and the stale statement
`e^{-S_{\mathrm{frac}}}\sim 10^{-4}` used downstream.  The alternative
normalisation `\alpha_{\mathrm{PS}}\approx 1/25` is carried as a band
endpoint.

**Gate 732** (hash-pinned): the route enumeration, the threshold
\(S_{\rm frac}\le4.3644\), and the shortfall figure `127` that this
gate corrects.  **Gates 730, 731** (hash-pinned): the \(T^*\)
construction whose coset count verifies \(N_\omega\), and the
exactness theorem that makes the instanton the only channel.

**Committed constants:** \(\delta_{\rm sol}=1.2723\times10^{-2}\),
\(|T^*|=24\), \(g_{\rm PS}(M_3)=0.663\), observed
\(m_b/m_t\approx10^{-2}\) at the GUT scale.

## 3. Frozen claims

**F1 (\(S_{\rm frac}\) is derived, not estimated).**
\(S_{\rm frac}=8\pi^2/(|T^*|g^2)=8\pi^2/(24g^2)\).  At the committed
determinant-slaved coupling \(g=0.663\) this is \(7.4843\)
(the monolith's own "\(\approx7.5\)"), giving
\(e^{-S_{\rm frac}}=5.6183\times10^{-4}\).  The derived down-type
ratio \(N_\omega e^{-S_{\rm frac}}=8\times5.6183\times10^{-4}
=4.495\times10^{-3}\) reproduces the monolith's stated
\(4.5\times10^{-3}\) to 0.2%: **the formula and the coupling are
mutually consistent and independently anchored.**

**F2 (the downstream \(10^{-4}\) is stale).**  The retired coupling
\(g\approx0.58\) gives \(S_{\rm frac}=9.78\) and
\(e^{-S_{\rm frac}}=5.66\times10^{-5}\) -- the monolith's quoted
retired \(S_{\rm frac}\approx9.63\) corresponds to \(g=0.5845\).
**That, not the committed coupling, is the origin of the
\(e^{-S_{\rm frac}}\sim10^{-4}\) figure** used by Gate 727 and
inherited by Gate 732.

**F3 (correction to Gate 732).**  At the committed coupling the
instanton channel is \(5.6183\times10^{-4}\) and the shortfall against
\(\delta_{\rm sol}\) is **22.65**, not 127.2.  At the alternative
`\alpha_{\mathrm{PS}}\approx 1/25` normalisation (\(g=0.7090\),
\(S_{\rm frac}=6.5450\)) it is **8.85**.  The honest band is
**[8.85, 22.65]**, and 127.2 is recovered only at the retired value.
Gate 732's structural conclusion is unchanged -- the lifting is still
unsourced -- but by one order, not two.

**F4 (the route-1 threshold in coupling terms).**  \(S_{\rm frac}\le
4.3644\) requires \(g\ge0.86822\): the coupling must rise by
**1.3095** in \(g\) and **1.7149** in \(g^2\) from the committed
0.663.

**F5 (the running escape is closed).**  The monolith derives
\(b_0=0\) for \(SU(4)\) with the committed content: **the one-loop
beta function vanishes, so \(g\) does not run at one loop** and no
choice of the scale at which the instanton exponent is evaluated can
supply the required increase.  The coupling is additionally
determinant-slaved -- fixed by the determinant condition, not free.

**F6 (the prefactor escape is closed).**  \(N_\omega=|T^*|/3=8\) is
derived as the count of \(T^*\) elements projecting to \(\omega\), and
is verified independently here by the coset census of the committed
\(T^*\) construction: exactly 8 elements in each of the three cosets.
The prefactor is not an adjustable \(O(1)\).

**F7 (the observable escape is closed -- the decisive one).**  The
same exponential sets the down-type Yukawa: at the committed
\(S_{\rm frac}\), \(y_d/y_t=4.495\times10^{-3}\), already about
\(2.2\times\) **below** the observed \(m_b/m_t\approx10^{-2}\).  At
the route-1 threshold the same formula gives
\(y_d/y_t=N_\omega\delta_{\rm sol}=0.1018\) -- **\(10.18\times\)
above** the observed ratio.  **Making the instanton cheap enough to
source the solar splitting overshoots the bottom-quark mass by an
order of magnitude**, in a quantity the programme already fits.

**F8 (verdict).**  Route 1 is closed.  Every knob in
\(N_\omega e^{-8\pi^2/(|T^*|g^2)}\) is derived -- the group order
\(|T^*|=24\), the prefactor \(N_\omega=8\), and the coupling
(determinant-slaved with \(b_0=0\)) -- and the one direction that
would close the \(22.65\times\) gap breaks \(m_b/m_t\) by
\(10.2\times\).  The residual shortfall stands at \([8.85,22.65]\),
and route 1 cannot absorb it.

## 4. Construction

Stdlib only; the content is the sourced derivation plus arithmetic.
The gate evaluates \(S_{\rm frac}\) at the committed, alternative and
retired couplings, reproduces the monolith's own \(\approx7.5\) and
\(4.5\times10^{-3}\), recomputes the shortfall band, inverts the
threshold to a coupling, verifies \(N_\omega\) by the coset census of
the committed \(T^*\) construction, and prices the \(m_b/m_t\)
overshoot.  Monotonicity of \(S_{\rm frac}\) in \(g^2\) is checked so
that the three knobs are exhaustive.

## 5. Checks

Fifteen computed/static checks:

- **C01** Collision freedom: one Gate-733 note, one 733 script, no
  stray witness file.
- **C02** Unique evaluation markers, frozen registration prefix,
  sealed evaluation proof.
- **C03** Frozen dependency bytes and canonical payloads for Gates
  730, 731 and 732.
- **C04** Needles: the \(S_{\rm frac}\) formula and its evaluation,
  the committed and retired couplings, \(b_0=0\), \(N_\omega\), the
  down-type prediction, the stale \(10^{-4}\), and Gate 732's `127`.
- **C05** Committed evaluation: \(S_{\rm frac}(0.663)=7.4843\) within
  0.5% of the monolith's \(\approx7.5\);
  \(e^{-S_{\rm frac}}=5.6183\times10^{-4}\);
  \(N_\omega e^{-S_{\rm frac}}=4.495\times10^{-3}\) within 1% of the
  monolith's \(4.5\times10^{-3}\).
- **C06** Retired evaluation: \(S_{\rm frac}(0.58)=9.78\) and
  \(e^{-S}=5.66\times10^{-5}\); the monolith's quoted retired
  \(9.63\) inverts to \(g=0.5845\) within 0.5%; \(e^{-9.63}\) is
  within a factor 2 of \(10^{-4}\), identifying the stale source.
- **C07** Shortfall band: 22.65 at the committed coupling and 8.85 at
  the \(\alpha_{\rm PS}=1/25\) normalisation, each within 1%; the band
  \([8.85,22.65]\) excludes 127.2, which is recovered only at
  \(e^{-S}=10^{-4}\) (within 1%).
- **C08** Threshold inversion: \(S_{\rm frac}\le4.3644\) gives
  \(g\ge0.86822\) within \(10^{-4}\), a rise of 1.3095 in \(g\) and
  1.7149 in \(g^2\), each within \(10^{-3}\).
- **C09** Running escape: the \(b_0=0\) needle is present, and the
  gate's arithmetic uses a single scale-independent \(g\) (no running
  term enters any frozen number).
- **C10** Prefactor escape: the committed \(T^*\) construction has 24
  elements in three cosets of 8, so \(N_\omega=|T^*|/3=8\) exactly.
- **C11** Observable cost: \(y_d/y_t\) at the threshold equals
  \(N_\omega\delta_{\rm sol}=0.1018\) within 1%, which is 10.18 times
  the observed \(10^{-2}\) within 1%; and the committed value sits
  \(2.22\times\) below it.
- **C12** Exhaustiveness: \(S_{\rm frac}\) is strictly decreasing in
  \(g^2\) over a scan, and depends on nothing but \(|T^*|\) and
  \(g^2\); with \(N_\omega\) the channel size has exactly three
  inputs, all derived.
- **C13** Verdict logic: the shortfall band lies strictly above 1, the
  threshold coupling exceeds the committed one, and the threshold's
  \(m_b/m_t\) exceeds the observed value by more than 3 -- route 1
  fails on both the coupling and the observable.
- **C14** Scope, attribution and exit logic: no \(\eta_B\) prediction,
  no monolith edit, no new coupling asserted, Gate 732's figure
  corrected rather than silently replaced; no unattributed
  `S51-SFRACCLOSED` propagation in canon/ or ledger/; exit derived
  from evidence with all four branches reachable; unique doc payload;
  mutations and duplicate JSON keys rejected.
- **C15** Exact certificate tail, advertised totals, and EOF.

Six sourced/written assertions:

- **S01** The derivation: needles
  `S_{\mathrm{frac}} = \frac{8\pi^2}{|T^*|\,g^2}` and
  `= \frac{8\pi^2}{24\,g^2}\approx 7.5`.
- **S02** The committed coupling: needle `(g\approx 0.663)`.
- **S03** The retired coupling: needle
  `the retired value $g\approx 0.58$`.
- **S04** The vanishing beta function: needle `vanishes: $b_0=0$`.
- **S05** The prefactor and prediction: needles `N_\omega=|T^*|/3=8`
  and `\approx 4.5\times 10^{-3}\,y_t`.
- **S06** The stale figure and the corrected gate: needles
  `e^{-S_{\mathrm{frac}}}\sim 10^{-4}` and, in Gate 732's note, `127`.

## 6. Exit taxonomy

- **EXIT C -- ROUTE CLOSED** (all checks pass; F1--F8 hold): THE
  FRACTIONAL INSTANTON ACTION IS DERIVED, NOT ESTIMATED, AND EVERY
  KNOB IN IT IS PINNED: THE GROUP ORDER IS 24, THE PREFACTOR IS THE
  DERIVED ELEMENT COUNT 8, AND THE COUPLING IS DETERMINANT-SLAVED
  WITH A VANISHING ONE-LOOP BETA FUNCTION SO IT CANNOT BE MOVED BY
  ANY CHOICE OF SCALE; AT THE COMMITTED COUPLING THE CHANNEL IS
  5.6E-4 AND THE SHORTFALL AGAINST THE SOLAR SPLITTING IS 22.65, NOT
  THE 127 GATE 732 INHERITED FROM THE RETIRED COUPLING, SO THE
  HONEST BAND IS 8.85 TO 22.65; AND THE ONE DIRECTION THAT WOULD
  CLOSE THAT GAP IS BLOCKED BY AN OBSERVABLE THE PROGRAMME ALREADY
  FITS, SINCE THE SAME EXPONENTIAL SETS THE DOWN-TYPE YUKAWA AND
  DRIVING IT TO THE THRESHOLD RAISES M_B OVER M_T TO 0.102, TEN TIMES
  THE OBSERVED RATIO: ROUTE 1 CANNOT SOURCE THE SOLAR LIFTING, AND
  THE MISSING FACTOR OF ORDER TWENTY MUST COME FROM ELSEWHERE.
- **EXIT O -- ROUTE OPEN**: the threshold is reachable within the
  derived inputs.
- **EXIT P -- PARTIAL**: one knob is genuinely free, so the route is
  neither open nor closed.
- **EXIT M -- MACHINERY OR INTEGRITY FAILURE**: the evaluation, the
  coset census, the threshold inversion, or a dependency/scope/
  protocol check fails.

## 7. Dependencies

Hash-pinned inside the evaluation script: Gate 730 note
(`1ed72c737ecc4ab7917e6ae80a27eb9432008354db3728548b178b82a680d11e`);
Gate 731 note
(`229f016ed32fc6e583a1ebd56f0dd6984a4fd09d1c8c819fcece9d802797ffed`);
Gate 732 note, pinned at run time by its common ID
`sc732-12d111a55be7403f8d26`.  The canonical payloads are re-read from
the notes and pinned by the common IDs
`sc730-8cd088b6ce01fc2c4e39`, `sc731-4c21116bb8305f403d7d` and
`sc732-12d111a55be7403f8d26`.

The monolith is needle-checked, never byte-pinned.  No \(\eta_B\)
prediction; no new coupling value is asserted -- the committed and
retired values are read off the source and evaluated.

## 8. Protocol

Registration frozen before execution; the evaluation script pins the
registration prefix (everything before the evaluation-record heading
appended at closure), recomputes every frozen number from scratch
(stdlib Python only), and emits the canonical JSON payload and
certificate record.  Common semantic ID: `sc733-` + payload sha[:20].
Any failed check forces the honest exit.  This gate does not edit the
monolith; author-facing items are registered in Section 9.

## 9. Author items (registered, not applied)

**Principal item.**  The three occurrences of
`e^{-S_{\mathrm{frac}}}\sim 10^{-4}` are stale: they correspond to the
retired \(g\approx0.58\), while the committed determinant-slaved
\(g\approx0.663\) gives \(5.6\times10^{-4}\).  Every downstream use of
the \(10^{-4}\) figure -- including the charged-lepton mixing estimate
and Gate 727's instanton channel -- should be re-evaluated at the
committed coupling.  This gate corrects Gate 732's shortfall on that
basis.

**Consequent item.**  With route 1 closed, the surviving routes for
the solar lifting are the two Gate 732 named that this gate did not
price: abandoning the flat \(\nu_R\) profiles (which moves
\(X_{\rm iso}\) by twelve orders and requires rebuilding the 2+1
engine inputs), or introducing a Z3-breaking sector the current
content does not contain.  Pricing the second -- what minimal added
content would supply a factor of order twenty without disturbing
\(m_b/m_t\) -- is the successor to this gate.

## 10. Evaluation record

Registration frozen 2026-08-26; no frozen claim required correction
against the first run.  The registration prefix has SHA-256
`66a6aa7099715e3cc05a5ad5a0088827d8b1028568039848c413200be39a4a30`,
pinned inside `scripts/733_fractional_instanton_action.py`, which pins
the note bytes and common IDs of Gates 730, 731 and 732.

### 10.1 Registered sources

The monolith derives the action as
`S_{\mathrm{frac}} = \frac{8\pi^2}{|T^*|\,g^2}`
and evaluates it as
`= \frac{8\pi^2}{24\,g^2}\approx 7.5`
at the determinant-slaved Pati--Salam coupling
`(g\approx 0.663)`,
noting that
`the retired value $g\approx 0.58$`
gave \(S_{\rm frac}\approx9.63\).  The one-loop beta function of
\(SU(4)\) with the committed content
`vanishes: $b_0=0$`.
The prefactor is derived as
`N_\omega=|T^*|/3=8`,
giving the down-type prediction
`\approx 4.5\times 10^{-3}\,y_t`.
The statement used downstream is
`e^{-S_{\mathrm{frac}}}\sim 10^{-4}`,
and the figure this gate corrects is Gate 732's `127`.  The
alternative normalisation is `\alpha_{\mathrm{PS}}\approx 1/25`.

### 10.2 The evaluation

At the committed coupling \(S_{\rm frac}=7.4843\) (the monolith's
\(\approx7.5\)) and \(e^{-S_{\rm frac}}=5.6183\times10^{-4}\); the
derived down-type ratio \(8\times5.6183\times10^{-4}=4.495\times
10^{-3}\) reproduces the monolith's own \(4.5\times10^{-3}\) to 0.2%,
so formula and coupling are mutually anchored.  The retired coupling
gives \(S_{\rm frac}=9.780\) and \(e^{-S}=5.66\times10^{-5}\), and the
monolith's quoted retired \(9.63\) inverts to \(g=0.5845\) with
\(e^{-9.63}=6.57\times10^{-5}\): **that is the origin of the
\(10^{-4}\) figure**, not the committed coupling.

### 10.3 The pricing and the closure

The shortfall against \(\delta_{\rm sol}\) is 22.65 at the committed
coupling and 8.85 at the \(1/25\) normalisation; 127.2 is recovered
only at the stale value.  The route-1 threshold
\(S_{\rm frac}\le4.3644\) inverts to \(g\ge0.86822\), a rise of
1.3095 in \(g\).  All three knobs are pinned: the group order is 24,
the coset census gives \([8,8,8]\) so \(N_\omega=8\) exactly, and the
beta function vanishes so no scale choice moves \(g\).  The decisive
constraint is the observable: at the threshold
\(y_d/y_t=8\delta_{\rm sol}=0.1018\), which is \(10.18\times\) the
observed \(m_b/m_t\approx10^{-2}\), while the committed value already
sits \(2.22\times\) below it.

### 10.4 Verdict

All fifteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT C -- ROUTE CLOSED: THE FRACTIONAL INSTANTON ACTION IS DERIVED, NOT ESTIMATED, AND EVERY KNOB IN IT IS PINNED: THE GROUP ORDER IS 24, THE PREFACTOR IS THE DERIVED ELEMENT COUNT 8, AND THE COUPLING IS DETERMINANT-SLAVED WITH A VANISHING ONE-LOOP BETA FUNCTION SO IT CANNOT BE MOVED BY ANY CHOICE OF SCALE; AT THE COMMITTED COUPLING THE CHANNEL IS 5.6E-4 AND THE SHORTFALL AGAINST THE SOLAR SPLITTING IS 22.65, NOT THE 127 GATE 732 INHERITED FROM THE RETIRED COUPLING, SO THE HONEST BAND IS 8.85 TO 22.65; AND THE ONE DIRECTION THAT WOULD CLOSE THAT GAP IS BLOCKED BY AN OBSERVABLE THE PROGRAMME ALREADY FITS, SINCE THE SAME EXPONENTIAL SETS THE DOWN-TYPE YUKAWA AND DRIVING IT TO THE THRESHOLD RAISES M_B OVER M_T TO 0.102, TEN TIMES THE OBSERVED RATIO: ROUTE 1 CANNOT SOURCE THE SOLAR LIFTING, AND THE MISSING FACTOR OF ORDER TWENTY MUST COME FROM ELSEWHERE.**

The registered canonical payload:

```json
{"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"S_frac_derived":"S_frac = 8 pi^2 / (|T*| g^2) = 8 pi^2 / (24 g^2) is derived in the monolith, not estimated; at the committed determinant-slaved g_PS(M_3) = 0.663 it is 7.4843 (the monolith's own 7.5), giving e^-S_frac = 5.6183e-4","eta_B_predicted":false,"exit":"C","gate":733,"gate732_correction":"at the committed coupling the shortfall against delta_sol = 1.2723e-2 is 22.65, not the 127.2 Gate 732 inherited from the retired value; at the alpha_PS = 1/25 normalisation it is 8.85, so the honest band is [8.85, 22.65] -- Gate 732's structural conclusion is unchanged but the gap is one order, not two","independent_anchor":"the derived down-type ratio N_omega e^-S_frac = 8 x 5.6183e-4 = 4.495e-3 reproduces the monolith's stated 4.5e-3 to 0.2%: formula and coupling are mutually consistent","monolith_edited":false,"new_coupling_asserted":false,"new_row":"S51-SFRACCLOSED [COND]","observable_escape_closed":"the same exponential sets the down-type Yukawa: at the committed S_frac, y_d/y_t = 4.495e-3, already 2.22x below the observed m_b/m_t ~ 1e-2; at the route-1 threshold it becomes N_omega delta_sol = 0.1018, i.e. 10.18x ABOVE the observed ratio -- making the instanton cheap enough for the solar splitting overshoots the bottom-quark mass by an order of magnitude","prefactor_escape_closed":"N_omega = |T*|/3 = 8 is derived as the count of T* elements projecting to omega, verified here by the coset census of the committed construction (24 elements in three cosets of 8): not an adjustable O(1)","residual_shortfall":"the missing factor stands at [8.85, 22.65] and must come from elsewhere","running_escape_closed":"the monolith derives b_0 = 0 for SU(4) with 3x16 + 2x45, so g does not run at one loop and no choice of the scale at which the instanton exponent is evaluated can supply the increase; the coupling is additionally determinant-slaved","scope":"pricing route 1: whether the fractional instanton action can be made small enough to source the solar lifting","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","source_supplied":false,"stale_figure_identified":"the e^-S_frac ~ 1e-4 used downstream corresponds to the RETIRED coupling g ~ 0.58 (S_frac = 9.78, e^-S = 5.66e-5; the monolith's quoted retired 9.63 inverts to g = 0.5845) -- the monolith itself labels that coupling retired","successor":"price the remaining routes Gate 732 named: abandoning the flat nu_R profiles (twelve orders in X_iso, engine inputs rebuilt), or the minimal added content that would supply a factor of order twenty without disturbing m_b/m_t","threshold_in_coupling":"S_frac <= 4.3644 requires g >= 0.86822: a rise of 1.3095 in g and 1.7149 in g^2 from the committed 0.663","verdict":"route 1 is CLOSED: every knob in N_omega e^{-8 pi^2/(|T*| g^2)} is derived (group order 24, prefactor 8, determinant-slaved coupling with vanishing beta function) and the one direction that would close the gap breaks m_b/m_t by 10.2x"}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `66a6aa7099715e3cc05a5ad5a0088827d8b1028568039848c413200be39a4a30`;
- evaluation-proof SHA-256: `c2d5029d22e245d10ce37194aa5484f7d1ae393f3b99ff04a201e947a266da9e`;
- script SHA-256: `9fb397c5d65d02abdacaa4724b72125ed4c8d804165a200a0bd1420d2992dacb`;
- payload SHA-256: `63b6378ff6213e9b53770094148fd0d056960a2f2509be35fcb13a8e135ff283`;
- common semantic ID: `sc733-63b6378ff6213e9b5377`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT C -- ROUTE CLOSED: THE FRACTIONAL INSTANTON ACTION IS DERIVED, NOT ESTIMATED, AND EVERY KNOB IN IT IS PINNED: THE GROUP ORDER IS 24, THE PREFACTOR IS THE DERIVED ELEMENT COUNT 8, AND THE COUPLING IS DETERMINANT-SLAVED WITH A VANISHING ONE-LOOP BETA FUNCTION SO IT CANNOT BE MOVED BY ANY CHOICE OF SCALE; AT THE COMMITTED COUPLING THE CHANNEL IS 5.6E-4 AND THE SHORTFALL AGAINST THE SOLAR SPLITTING IS 22.65, NOT THE 127 GATE 732 INHERITED FROM THE RETIRED COUPLING, SO THE HONEST BAND IS 8.85 TO 22.65; AND THE ONE DIRECTION THAT WOULD CLOSE THAT GAP IS BLOCKED BY AN OBSERVABLE THE PROGRAMME ALREADY FITS, SINCE THE SAME EXPONENTIAL SETS THE DOWN-TYPE YUKAWA AND DRIVING IT TO THE THRESHOLD RAISES M_B OVER M_T TO 0.102, TEN TIMES THE OBSERVED RATIO: ROUTE 1 CANNOT SOURCE THE SOLAR LIFTING, AND THE MISSING FACTOR OF ORDER TWENTY MUST COME FROM ELSEWHERE**.
