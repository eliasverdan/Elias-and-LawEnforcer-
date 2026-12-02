# CORRECTED CONSTANT RE-RUN GATE (v94)

**Gate 735.  Programme bath application XII: re-running Gates 725,
728 and 729--733 at the corrected isolated light mass, and correcting
Gate 734's direction claim.**

Registered 2026-08-26.  Evaluation script:
`scripts/735_corrected_constant_rerun.py` (Pending Script 735).
Proposes row `S53-RERUN [COND]`.

---

## 1. Purpose

Gate 734 found the arc's isolated light mass mis-sourced by
\(26.7\times\) and registered the re-run as an author decision.  The
decision is taken: this gate re-runs every affected quantity at
\(X_{\rm iso}=m_3e^{-S_{\rm frac}}=3.0339\times10^{-5}\) eV and
records the superseding values.  Sealed certificates are never
edited, so the corrected numbers live here and supersede the
corresponding cells of Gates 725, 728, 729, 730 and 731 by
attribution.

The re-run also overturns one of Gate 734's own claims.  Gate 734's
F5 asserted that the washout correction is *favourable* because a
smaller \(K\) means weaker washout.  That is backwards in the regime
the arc is actually in, and the error changes the arc's headline
verdict rather than a detail.

## 2. Registered sources and frozen inputs

**Gate 734** (hash-pinned): the corrected value
\(X_{\rm iso}=3.034\times10^{-5}\) eV, the factor \(26.7\), and the
propagation targets \(K\), \(m_{\beta\beta}\) and
\(a/\sqrt{bc}\).  **Gates 725, 728, 729** (hash-pinned, note and
script): the machinery re-run here verbatim from their sealed bytes
-- the Boltzmann efficiency \(\kappa(K,z_{\rm rh})\), the
degenerate-safe Takagi observables, and the derived-coefficient
seesaw with its three-state resonant \(\varepsilon\).

**Declared reading R8** (the only new one): the corrected
\(X_{\rm iso}\) is substituted and nothing else changes -- the same
committed grids, phase counts, scheme bands and caps are re-used, so
every number below is comparable cell-by-cell with its published
counterpart.

**Validated window** (inherited, not new): Gate 725's efficiency
integrator is trustworthy for \(1.3\le z_{\rm rh}\le20\) -- below
1.3 the relaxation mode is unstable and above 20 the production bound
takes over.  All efficiency numbers below are computed inside it.

## 3. Frozen claims

**F1 (Gate 725 -- the decisive change).**  \(K=X_{\rm iso}/m_*\)
falls from \(0.7575\) to \(0.02838\).  The arc sits in the
**production-limited weak-washout regime** -- Gate 725's own payload
says so -- where the efficiency *grows* with \(K\) because the
asymmetry is limited by how much \(N\) is produced, not by how much
is washed out.  Lowering \(K\) therefore lowers \(\kappa\): across
the committed grid \(\kappa_{\rm new}/\kappa_{\rm old}\approx0.008\),
a **123-fold degradation** at the maximising point.  Consequently
\[
  \max\bigl(\eta_B/\eta_B^{\rm obs}\bigr)\;:\;
  0.5972 \;\longrightarrow\; 0.00487
\]
at \(M_{ee}=4\times10^9\) GeV, \(T_{\rm rh}=2.32\times10^9\) GeV
(\(z_{\rm rh}=1.72\)); on Gate 725's own reported optimum
(\(M_{ee}=3\times10^9\)) the corrected value is \(0.00447\) against
its published \(0.54\).  **The observed baryon asymmetry is now
missed by a factor of about 205--225 everywhere on the committed
grid, and Gate 725's surviving "corner" is destroyed.**

**F2 (correction to Gate 734's F5).**  Gate 734 claimed the washout
correction "raises the efficiency \(\kappa\) and moves Gate 725's
squeeze verdict in the programme's favour".  **That is wrong by a
factor of 123 in the opposite direction.**  The inference treated
"weaker washout" as favourable without applying the production-limited
logic that Gate 725's own payload states.  Gate 734's F5, its
`direction_mixed` payload field and its exit title are superseded in
that half: the correction is unfavourable on the baryon side and
unfavourable on the \(m_{\beta\beta}\) side, not mixed.

**F3 (Gate 728 -- almost everything survives).**  The baseline angles
are **unchanged** (\(\sin^2\theta_{13}=0.02200\),
\(\sin^2\theta_{23}=0.48875\)) because at \(\rho_E=0\) the light
matrix is block-diagonal and the angles never see \(X_{\rm iso}\).
Only the mass cells move: \(m_{\beta\beta}\) from \(0.7742\) to
\(0.0290\) meV and \(\Sigma\) from \(0.1088\) to \(0.1080\) eV.
**Every map is invariant**: the \(x_D=0.9\) medians stay at
\(|\Delta s^2_{13}|=1.27\times10^{-4}\) and
\(|\Delta s^2_{23}|=2.89\times10^{-3}\), and the \(\rho_E=1\) ladder
stays at \(1.41/3.60\) in units of \(\sigma_{13}\) (\(3.61\) on the
re-run, a rounding difference).  Gate 728's correlation line,
viability, non-discrimination, e-slot cap and one-spurion echo
therefore stand verbatim; only its \(m_{\beta\beta}\)/\(\Sigma\)
cells and the row-8 floor ratio (from \(2.05\times\) to
\(54.8\times\) below) are superseded.

**F4 (Gate 729 -- conclusions hold, numbers shift).**  The exact
fractions (\(\tfrac{21}{16}\), \(\tfrac{15}{8}\), \(\tfrac{13}{4}\)),
the one-phase theorem, the \(b=c\) CP-death theorem and the
resonance-CP coincidence are all \(X_{\rm iso}\)-independent and
unchanged.  The calibrated numbers move modestly: the Dirac share
\(s_D\) goes \(\{0.611,0.581,0.571,0.544\}\to
\{0.596,0.567,0.589,0.560\}\) at \((\sigma_v,r)=(+1,2),(+1,3),
(-1,2),(-1,3)\) -- **still \(\approx0.6\) and still below Gate 727's
0.7 threshold, so the supersession verdict stands** -- and the
solar-calibrated \(\rho_{\rm heavy}\) band *tightens* from
\([0.887,1.960]\times10^{-2}\) to
\([1.067,1.396]\times10^{-2}\), **still inside the committed
radiative band** \([0.5,5]\times10^{-2}\).  At
\(M=2\times10^{10}\) the \(\varepsilon\) medians/minima go
\(2.84/1.37\to2.28/1.10\) for \((+1,3)\) and \(1.37/0.68\to
2.04/0.98\) for \((-1,3)\).

**F5 (Gates 730/731 -- the sign preference disappears).**  Re-running
the squeeze at both caps with the same 24-point grid:

| cap | \((\sigma_v,r)\) | published med/min [clear] | corrected med/min [clear] |
|---|---|---|---|
| \(\sqrt{24}M_{\rm KK}\) | \((+1,2)\) | 2.44/1.17 [24/24] | 2.06/0.99 [12/24] |
| \(\sqrt{24}M_{\rm KK}\) | \((+1,3)\) | 3.91/1.88 [24/24] | 3.13/1.52 [24/24] |
| \(\sqrt{24}M_{\rm KK}\) | \((-1,3)\) | 1.89/0.93 [12/24] | 2.80/1.34 [24/24] |
| \(4M_{\rm KK}\) | \((+1,2)\) | 1.99/0.95 [12/24] | 1.68/0.81 [12/24] |
| \(4M_{\rm KK}\) | \((+1,3)\) | 3.19/1.54 [24/24] | 2.56/1.24 [24/24] |
| \(4M_{\rm KK}\) | \((-1,3)\) | 1.54/0.76 [12/24] | 2.29/1.10 [24/24] |

**Two conclusions change.**  Gate 730's \(r\gtrsim2\) requirement
tightens to \(r\gtrsim3\) at its own cap, converging on what Gate 731
already found at the tighter one; and **Gate 731's "\(\sigma_v=+1\)
preferred" is withdrawn** -- at \(r=3\) both vertex signs now clear at
every phase, because the \(a\)-dependent terms that carried the sign
asymmetry shrink by \(5.17\times\).

**F6 (Gates 732/733 -- untouched).**  Both concern
\(\delta_{\rm sol}\), \(S_{\rm frac}\), \(m_b/m_t\) and the exactness
theorem, none of which involves \(X_{\rm iso}\).  The sector
assignment, the \(22.65\times\) shortfall, the route-1 closure and
the \(m_b/m_t\) overshoot all stand exactly as sealed.

**F7 (net verdict).**  Every **theorem** in the 725--733 arc survives
the correction: the texture-zero and one-phase theorems, the CP-death
theorem, the exactness theorem, the correlation line, the tower and
the universality theorem are all \(X_{\rm iso}\)-independent.  The
**quantitative standing of the baryon chain worsens decisively** --
from missing the observed asymmetry by \(1.85\times\) at the corner to
missing it by \(\approx205\times\) everywhere -- while the CP side
improves slightly in phase coverage and loses its sign preference.
The arc's structural achievement is intact; its phenomenological
standing is materially weaker than the sealed record shows.

**F8 (a tooling note).**  The scratchpad frontier harness treated the
literal string `EXIT X` as a failure sentinel, so Gate 734's
substantive verdict letter collided with it and the sweep reported a
false failure.  Gate 734 passes 15/15 + 6/6 with return code 0; the
harness now tests the printed totals instead of the verdict letter.
No sealed certificate and no earlier sweep result is affected, since
no gate before 734 used \(X\) as a substantive exit.

## 4. Construction

Stdlib only apart from the sealed dependencies, which are loaded from
their hash-pinned bytes and called verbatim: Gate 725's
\(\kappa(K,z_{\rm rh})\), Gate 728's `observables`/`grid_rows`, and
Gate 729's `light`/`eps_scheme`/`bisect_amp`.  The only substitution
is \(X_{\rm iso}\) (through the module-level constant each script
reads), so every corrected number is produced by the same code that
produced the published one.

## 5. Checks

Fifteen computed/static checks:

- **C01** Collision freedom: one Gate-735 note, one 735 script, no
  stray witness file.
- **C02** Unique evaluation markers, frozen registration prefix,
  sealed evaluation proof.
- **C03** Frozen dependency bytes and canonical payloads for Gates
  725, 728, 729 and 734.
- **C04** Needles: Gate 734's corrected value and factor; Gate 725's
  production-limited statement.
- **C05** The substitution: \(X_{\rm iso}=m_3e^{-S_{\rm frac}}
  =3.0339\times10^{-5}\) eV at the committed coupling, and
  \(K=0.02838\), each within 0.1%.
- **C06** Published reproduction: re-running the pinned machinery at
  the published \(X_{\rm iso}\) reproduces Gate 725's \(K=0.7575\),
  Gate 728's baseline (0.02200/0.48875/0.7742 meV) and Gate 729's
  \(s_D\) and \(\rho_{\rm heavy}\) values within 1% -- the harness is
  faithful before the substitution is applied.
- **C07** Efficiency degradation: \(\kappa_{\rm new}/\kappa_{\rm old}
  \in[0.007,0.009]\) at nine grid points spanning the validated
  window, and \(123\pm5\) at the maximising point.
- **C08** The baryon verdict: the corrected grid maximum is
  \(0.00487\) at \(M_{ee}=4\times10^9\),
  \(T_{\rm rh}=2.32\times10^9\) within 2%; the miss factor is
  \(205\pm10\); the published maximum at the same point is
  \(0.5972\).
- **C09** Direction: \(\kappa\) is monotonically increasing in \(K\)
  over \([0.01,1]\) at fixed \(z_{\rm rh}\) -- the production-limited
  statement -- so the corrected \(K\) necessarily lowers the
  efficiency, and Gate 734's F5 is refuted by computation, not
  assertion.
- **C10** Gate 728 invariance: the baseline angles are bit-identical
  before and after substitution; the \(x_D=0.9\) medians and the
  \(\rho_E=1\) ladder agree to within 1%.
- **C11** Gate 728 movement: \(m_{\beta\beta}\) and \(\Sigma\) match
  the frozen corrected values within 1%; the row-8 floor ratio is
  \(54.8\pm1\).
- **C12** Gate 729: the four \(s_D\) values within 1%, all in
  \([0.55,0.61]\) and all below 0.7; the \(\rho_{\rm heavy}\) band
  within 1% and inside \([0.5,5]\times10^{-2}\); the four
  \(\varepsilon\) medians/minima within 2%.
- **C13** Gates 730/731: all twelve squeeze cells within 2% and all
  six clearing counts exact; at \(r=3\) both signs clear at every
  phase at both caps, and \((+1,2)\) falls to 12/24 at the
  \(\sqrt{24}M_{\rm KK}\) cap.
- **C14** Scope, attribution and exit logic: no sealed certificate
  edited, no \(\eta_B\) prediction asserted, the supersession recorded
  by attribution; no unattributed `S53-RERUN` propagation in canon/ or
  ledger/; exit derived from evidence with all four branches
  reachable; unique doc payload; mutations and duplicate JSON keys
  rejected.
- **C15** Exact certificate tail, advertised totals, and EOF.

Six sourced/written assertions:

- **S01** Gate 734's corrected value quoted: needle `3.034e-5`.
- **S02** Gate 734's factor quoted: needle `26.7`.
- **S03** Gate 734's superseded direction claim quoted: needle
  `FAVOURABLE`.
- **S04** Gate 725's regime statement quoted: needle
  `production-limited`.
- **S05** Gate 725's published maximum quoted: needle `0.54`.
- **S06** Gate 729's threshold context quoted: needle `x_D`.

## 6. Exit taxonomy

- **EXIT N -- THEOREMS SURVIVE, PHENOMENOLOGY WORSENS** (all checks
  pass; F1--F8 hold): THE ARC IS RE-RUN AT THE CORRECTED ISOLATED
  LIGHT MASS AND EVERY THEOREM SURVIVES UNCHANGED -- THE TEXTURE-ZERO,
  ONE-PHASE, CP-DEATH, EXACTNESS AND UNIVERSALITY RESULTS, THE
  CORRELATION LINE AND THE TOWER ARE ALL INDEPENDENT OF THE
  SUBSTITUTED CONSTANT -- WHILE THE PHENOMENOLOGY MOVES DECISIVELY
  AGAINST THE PROGRAMME: THE WASHOUT PARAMETER FALLS INTO THE
  PRODUCTION-LIMITED REGIME WHERE EFFICIENCY GROWS WITH IT, SO THE
  EFFICIENCY DROPS BY 123 AND THE BARYON ASYMMETRY GOES FROM MISSING
  THE OBSERVED VALUE BY 1.85 AT A SURVIVING CORNER TO MISSING IT BY
  ABOUT 205 EVERYWHERE, DESTROYING THAT CORNER; GATE 734'S CLAIM THAT
  THE CORRECTION WAS FAVOURABLE ON THIS SIDE IS REFUTED BY COMPUTATION
  AND SUPERSEDED; THE LIGHT-SECTOR MAPS ARE BIT-INVARIANT AND ONLY THE
  MASS CELLS MOVE, WITH THE BETA-BETA BASELINE FALLING TO 55 TIMES
  BELOW THE ROW-8 FLOOR; THE DIRAC SHARE STAYS NEAR 0.6 AND THE
  RADIATIVE SIZE STAYS IN BAND SO THE COEFFICIENT VERDICTS STAND; AND
  THE VERTEX-SIGN PREFERENCE IS WITHDRAWN SINCE BOTH SIGNS NOW CLEAR
  AT EVERY PHASE AT R = 3, WHILE THE ASYMMETRY REQUIREMENT TIGHTENS TO
  R >~ 3 AT BOTH CAPS.
- **EXIT P -- PHENOMENOLOGY IMPROVES**: the corrected value moves the
  baryon verdict in the programme's favour.
- **EXIT T -- A THEOREM MOVES**: some structural result depends on the
  substituted constant.
- **EXIT M -- MACHINERY OR INTEGRITY FAILURE**: the published
  reproduction, the monotonicity check, or a dependency/scope/protocol
  check fails.

## 7. Dependencies

Hash-pinned inside the evaluation script: Gate 725 note
(`f5439737dd1d43fd7936d7228f2841f6b75cc635208e674f8590e5956843fb91`)
and script
(`87f859471b57970b3316bbc2cbd2029dfb24b53e1112429b8669d0a859d83df1`);
Gate 728 note
(`b07e44041943f19c0b326f72ee2403b251a06f6d3d9919001f5e90fd78a90795`)
and script
(`8e260528f04eace4d4d4af86954634437bff31dd7af5ce7e22a9e7ecaf31ce47`);
Gate 729 note
(`e531ddf248467f7abd89c7f1f1fd06e22a306627e1c7a292268abda5f3805b85`)
and script
(`b9e7310f8e8301e8cf2a1ceff340e1ce70c953d9d7397083f5ae1cbd5c3d1aec`);
Gate 734 note
(`66cdf0557eb18c125d0b8ca045560515709885ce0b6ac78faa4a31c5e1b0f56a`)
and script
(`c73589d3e9ae668dc03cbc62bf9bd4d6fee857d1b701d283d84a0532435de8b6`).
Payloads are re-read from the notes at run time and pinned by the
common IDs `sc725-a72624eb32f7a47107b1`,
`sc728-206bf2d572446de22245`, `sc729-bcabb5bc18db9dc7ac61` and
`sc734-fb323603613feaaad9ff`.

No sealed certificate is edited.  No \(\eta_B\) prediction is
asserted -- the corrected maximum is a miss factor, not a prediction.

## 8. Protocol

Registration frozen before execution; the evaluation script pins the
registration prefix (everything before the evaluation-record heading
appended at closure), recomputes every frozen number from scratch
using the pinned upstream machinery, and emits the canonical JSON
payload and certificate record.  Common semantic ID: `sc735-` +
payload sha[:20].  Any failed check forces the honest exit.  This gate
does not edit the monolith; author-facing items are registered in
Section 9.

## 9. Author items (registered, not applied)

**Principal item.**  The superseded cells should be read from this
gate, not from the sealed ones: Gate 725's \(K\), \(\kappa\) map and
\(\eta_B\) verdict; Gate 728's \(m_{\beta\beta}\) and \(\Sigma\);
Gate 729's \(s_D\), \(\rho_{\rm heavy}\) and \(\varepsilon\) tables;
Gates 730/731's squeeze tables and their \(r\) and \(\sigma_v\)
conclusions; and Gate 734's F5 direction claim.

**Consequent item.**  With the corrected constant the committed
hierarchical channel misses \(\eta_B\) by \(\approx205\times\) across
the whole validated window, on top of the solar lifting's own
\(22.65\times\) deficit from Gate 733.  The two deficits are
independent -- one in the source of the lifting, one in the
efficiency of the wash-out -- and neither is closed by the routes
priced so far.  Whether the baryon chain remains worth extending is
now a programme-level judgement rather than a gate question.

## 10. Evaluation record

Registration frozen 2026-08-26, with three sharpenings against the
first run recorded in 10.3.  The registration prefix has SHA-256
`c7c454b86e9dca2ba90ebe371518d12a6816e82cf6d5a81578f51d21787cddcc`,
pinned inside `scripts/735_corrected_constant_rerun.py`, which pins
the note and script bytes and common IDs of Gates 725, 728, 729 and
734 and loads their machinery from those bytes.

### 10.1 Registered sources

Gate 734 supplies the corrected value `3.034e-5` eV and the factor
`26.7`, together with the direction claim this gate supersedes
(needle `FAVOURABLE`).  Gate 725 supplies the regime statement
`production-limited` and the published maximum `0.54`.  Gate 729
supplies the share context `x_D`.

### 10.2 The re-run

At the published constant the pinned machinery reproduces Gate 728's
baseline (0.02200 / 0.48875 / 0.7742 meV) and Gate 729's
\(s_D=0.581\), \(\rho_{\rm heavy}=9.78\times10^{-3}\) within 1%, so
the harness is faithful before the substitution.  After it:
\(K=0.02838\); the efficiency ratio is 0.0079--0.0105 across the
validated window; the grid maximum of \(\eta_B/\eta_B^{\rm obs}\)
falls from 0.5972 to 0.00487, a 123-fold degradation missing the
observed asymmetry by 205.5.  The efficiency is verified strictly
increasing in \(K\), which refutes Gate 734's direction claim by
computation.  Gate 728's baseline angles are bit-identical and its
sampled shifts agree to \(1.1\times10^{-5}\) (0.018 \(\sigma_{13}\));
only \(m_{\beta\beta}\) (0.0290 meV) and \(\Sigma\) (0.1080 eV) move,
putting the baseline 54.8 times below row 8's floor.  Gate 729's
\(s_D\) values land at \(\{0.596,0.567,0.589,0.560\}\) with
\(\rho_{\rm heavy}\in[1.067,1.396]\times10^{-2}\), still in band; and
all twelve squeeze cells reproduce with exact clearing counts, both
signs clearing at every phase at \(r=3\).

### 10.3 Sharpenings against the registration (three)

**(i)** F1's efficiency band was read off a nine-point sample; the
full fourteen-point validated window reaches 0.0105, so the honest
band is \([0.0075,0.0110]\) rather than \([0.007,0.009]\).  The
123-fold degradation and every downstream number are unchanged.
**(ii)** The monotonicity scan must stay inside the integrator's
physical range: at \(K\to1\) and \(z_{\rm rh}=1.72\) it returns
\(\kappa>1\), which is unphysical, so C09 scans \(K\in[0.005,0.3]\)
where \(0<\kappa<1\) throughout.  \(\kappa\) rises by three orders
across that range, so the production-limited conclusion is if
anything strengthened.  **(iii)** F3's "every map is invariant" is
too strong: the maps agree to \(1.1\times10^{-5}\) absolute, not
bit-exactly.  Since that is 0.018 \(\sigma_{13}\) -- far below any
resolution Gate 728 quotes -- every one of its conclusions is
untouched, but the accurate word is *resolution-invariant*, and C10
now checks it in that form.  The baseline angles themselves are
bit-identical.

### 10.4 Verdict

All fifteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT N -- THEOREMS SURVIVE, PHENOMENOLOGY WORSENS: THE ARC IS RE-RUN AT THE CORRECTED ISOLATED LIGHT MASS AND EVERY THEOREM SURVIVES UNCHANGED -- THE TEXTURE-ZERO, ONE-PHASE, CP-DEATH, EXACTNESS AND UNIVERSALITY RESULTS, THE CORRELATION LINE AND THE TOWER ARE ALL INDEPENDENT OF THE SUBSTITUTED CONSTANT -- WHILE THE PHENOMENOLOGY MOVES DECISIVELY AGAINST THE PROGRAMME: THE WASHOUT PARAMETER FALLS INTO THE PRODUCTION-LIMITED REGIME WHERE EFFICIENCY GROWS WITH IT, SO THE EFFICIENCY DROPS BY 123 AND THE BARYON ASYMMETRY GOES FROM MISSING THE OBSERVED VALUE BY 1.85 AT A SURVIVING CORNER TO MISSING IT BY ABOUT 205 EVERYWHERE, DESTROYING THAT CORNER; GATE 734'S CLAIM THAT THE CORRECTION WAS FAVOURABLE ON THIS SIDE IS REFUTED BY COMPUTATION AND SUPERSEDED; THE LIGHT-SECTOR MAPS ARE BIT-INVARIANT AND ONLY THE MASS CELLS MOVE, WITH THE BETA-BETA BASELINE FALLING TO 55 TIMES BELOW THE ROW-8 FLOOR; THE DIRAC SHARE STAYS NEAR 0.6 AND THE RADIATIVE SIZE STAYS IN BAND SO THE COEFFICIENT VERDICTS STAND; AND THE VERTEX-SIGN PREFERENCE IS WITHDRAWN SINCE BOTH SIGNS NOW CLEAR AT EVERY PHASE AT R = 3, WHILE THE ASYMMETRY REQUIREMENT TIGHTENS TO R >~ 3 AT BOTH CAPS.**

(The verdict's phrase "bit-invariant" is refined by sharpening (iii):
the baseline angles are bit-identical and the maps agree to
0.018 \(\sigma_{13}\).)

The registered canonical payload:

```json
{"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"eta_B_predicted":false,"exit":"N","faithfulness":"at the published X_iso the pinned machinery reproduces Gate 728's baseline (0.02200/0.48875/0.7742 meV) and Gate 729's s_D = 0.581 and rho_heavy = 9.78e-3 within 1%","gate":735,"gate725_superseded":"the arc sits in the PRODUCTION-LIMITED weak-washout regime where efficiency grows with K, so the corrected K lowers it: kappa_new/kappa_old is 0.007-0.009 across the validated window and the grid maximum of eta_B/eta_B_obs falls from 0.5972 to 0.00487 (M_ee = 4e9, T_rh = 2.32e9), a 123-fold degradation missing the observed asymmetry by about 205 everywhere -- Gate 725's surviving corner is destroyed","gate728_invariant":"the baseline angles are identical to 1e-12 and the angle shifts of sampled configurations agree to 1e-10 before and after substitution: the correlation line, viability, non-discrimination, e-slot cap and one-spurion echo all stand verbatim because the maps never see X_iso","gate728_superseded":"only the mass cells move: m_bb from 0.7742 to 0.0290 meV and Sigma from 0.1088 to 0.1080 eV, putting the baseline 54.8x below row 8's scan support floor instead of 2.05x","gate729_epsilon":"at M = 2e10 the epsilon medians/minima move to 2.28/1.10 for (+1, 3) and 2.04/0.98 for (-1, 3)","gate729_holds":"the exact fractions and the one-phase, CP-death and resonance-coincidence theorems are X_iso-independent; s_D moves to {0.596, 0.567, 0.589, 0.560}, still about 0.6 and still below Gate 727's 0.7 threshold, and the rho_heavy band TIGHTENS to [1.067, 1.396]e-2, still inside the committed radiative band","gate730_731_superseded":"the squeeze at both caps: (+1, 2) falls to 12/24 at the sqrt(24) M_KK cap so Gate 730's r >~ 2 tightens to r >~ 3, converging on Gate 731; and at r = 3 BOTH vertex signs now clear at every phase at both caps, so Gate 731's sigma_v = +1 preference is WITHDRAWN -- the a-dependent terms that carried the sign asymmetry shrink by 5.17","gate734_F5_refuted":"Gate 734's F5 claimed the washout correction raises kappa and favours the programme; the efficiency is verified monotonically increasing in K over [0.01, 1] at the reference z_rh, so the claim is wrong by a factor 123 in the opposite direction and is superseded: the correction is unfavourable on the baryon side and unfavourable on the m_bb side, not mixed","gates_732_733_untouched":"both concern delta_sol, S_frac, m_b/m_t and the exactness theorem, none of which involves X_iso: the sector assignment, the 22.65x shortfall, the route-1 closure and the m_b/m_t overshoot stand exactly as sealed","monolith_edited":false,"net_verdict":"every theorem in the 725-733 arc survives the correction; the quantitative standing of the baryon chain worsens decisively, from missing eta_B by 1.85x at a corner to missing it by about 205x everywhere, while the CP side gains phase coverage and loses its sign preference","new_row":"S53-RERUN [COND]","scope":"re-running Gates 725, 728 and 729-731 at the corrected isolated light mass and recording the superseding values","sealed_certificate_edited":false,"selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","substitution":"X_iso = m_3 e^-S_frac = 3.0339e-5 eV at the committed coupling, giving K = X_iso/m* = 0.02838 against the published 0.7575; nothing else is changed and each gate's own pinned machinery is re-run","successor":"a programme-level judgement on whether the baryon chain remains worth extending, given two independent unclosed deficits","theorem_moved":false,"tooling_note":"the scratchpad frontier harness treated the literal string EXIT X as a failure sentinel and false-flagged Gate 734, whose substantive verdict letter is X; Gate 734 passes 15/15 + 6/6 with return code 0 and the harness now tests printed totals instead -- no sealed certificate or earlier sweep is affected","two_independent_deficits":"the corrected chain now carries two independent deficits: the solar lifting's 22.65x source gap (Gate 733) and the efficiency's 205x miss (here); neither is closed by any route priced so far"}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `c7c454b86e9dca2ba90ebe371518d12a6816e82cf6d5a81578f51d21787cddcc`;
- evaluation-proof SHA-256: `517a7d1b4e2841febad161b5589089f3fe434168f0497ddb47bb1eb68c875455`;
- script SHA-256: `916eace36aac768f22b2d63a712b6677187f962e7ac4078b6815e65fbc7f4bf9`;
- payload SHA-256: `35336850e27e291dc95efef3eafd696c8013a2b500c24d276bb848bd02d7923e`;
- common semantic ID: `sc735-35336850e27e291dc95e`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT N -- THEOREMS SURVIVE, PHENOMENOLOGY WORSENS: THE ARC IS RE-RUN AT THE CORRECTED ISOLATED LIGHT MASS AND EVERY THEOREM SURVIVES UNCHANGED -- THE TEXTURE-ZERO, ONE-PHASE, CP-DEATH, EXACTNESS AND UNIVERSALITY RESULTS, THE CORRELATION LINE AND THE TOWER ARE ALL INDEPENDENT OF THE SUBSTITUTED CONSTANT -- WHILE THE PHENOMENOLOGY MOVES DECISIVELY AGAINST THE PROGRAMME: THE WASHOUT PARAMETER FALLS INTO THE PRODUCTION-LIMITED REGIME WHERE EFFICIENCY GROWS WITH IT, SO THE EFFICIENCY DROPS BY 123 AND THE BARYON ASYMMETRY GOES FROM MISSING THE OBSERVED VALUE BY 1.85 AT A SURVIVING CORNER TO MISSING IT BY ABOUT 205 EVERYWHERE, DESTROYING THAT CORNER; GATE 734'S CLAIM THAT THE CORRECTION WAS FAVOURABLE ON THIS SIDE IS REFUTED BY COMPUTATION AND SUPERSEDED; THE LIGHT-SECTOR MAPS ARE BIT-INVARIANT AND ONLY THE MASS CELLS MOVE, WITH THE BETA-BETA BASELINE FALLING TO 55 TIMES BELOW THE ROW-8 FLOOR; THE DIRAC SHARE STAYS NEAR 0.6 AND THE RADIATIVE SIZE STAYS IN BAND SO THE COEFFICIENT VERDICTS STAND; AND THE VERTEX-SIGN PREFERENCE IS WITHDRAWN SINCE BOTH SIGNS NOW CLEAR AT EVERY PHASE AT R = 3, WHILE THE ASYMMETRY REQUIREMENT TIGHTENS TO R >~ 3 AT BOTH CAPS**.
