# COMMITTED CONSTANTS AUDIT GATE (v94)

**Gate 734.  Programme bath application XI: auditing every committed
constant the 725--733 arc rides on against its own derivation.**

Registered 2026-08-26.  Evaluation script:
`scripts/734_committed_constants_audit.py` (Pending Script 734).
Proposes row `S52-CONSTAUDIT [COND]`.

---

## 1. Purpose

Gate 733 found that a needle-quoted constant -- \(e^{-S_{\rm frac}}\)
-- was not the committed value but the value at a coupling the
monolith labels retired, and that the error had propagated through
Gates 727 and 732.  That raises an obvious question about the rest of
the arc's inputs, none of which were traced to a derivation when they
were adopted: they were read off as quoted numbers.

This gate traces each of them.  For every constant that Gates 725--733
treat as committed, it asks: does the monolith *derive* it, and if so,
does the quoted value match the derivation evaluated at the committed
inputs?

One constant fails, and it fails by a factor that the declared
\(O(1)\) freedom cannot absorb.

## 2. Registered sources and frozen inputs

**Monolith** (needle-checked, never byte-pinned).  The neutrino
overlap scaling
`a=A\epsilon^2,\qquad c=C\epsilon^2,\qquad b=B\epsilon`
with `\epsilon=e^{-S_{\mathrm{frac}}}\ll1`, and the ratio it implies
(`\label{eq:nu-pair-iso-ratio}`), stated
`with $A,B,C=O(1)$ and $M_{ee}/M_{\tau\mu}=O(1)$`.  The
\(SU(2)_R\) comparison
`S_{\mathrm{frac}}(\SU(2)_R)=8\pi^2/(36g^2)\approx 4.2` built on
`\mathrm{CS}_{\SU(2)_R}(W_R)=1/36`.  The committed coupling
`(g\approx 0.663)` and the alternative normalisation
`\alpha_{\mathrm{PS}}\approx 1/25`.

**Gate 733** (hash-pinned): the derivation
\(S_{\rm frac}=8\pi^2/(|T^*|g^2)\), its committed evaluation
\(7.4843\) and \(e^{-S_{\rm frac}}=5.6183\times10^{-4}\), and the
staleness finding.  **Gate 725** (hash-pinned): the arc's adoption of
the value, needles `m_3 e^-4.2` and `8.098`.

**Committed constants under audit:** \(X_{\rm iso}\),
\(P_{\rm pair}=0.054\) eV, \(M_{\rm KK}=5.61\times10^9\) GeV,
\(\delta_{\rm sol}=1.2723\times10^{-2}\),
\(m_*=1.069\times10^{-3}\) eV, the sphaleron bridge \(28/79\),
\(|T^*|=24\), \(N_\omega=8\), and the coupling normalisation.

## 3. Frozen claims

**F1 (\(X_{\rm iso}\) is not an independent constant).**  The monolith
fixes the isolated light mass through the overlap scaling: with
\(a=A\epsilon^2\), \(c=C\epsilon^2\), \(b=B\epsilon\) and
\(\epsilon=e^{-S_{\rm frac}}\), the seesaw eigenvalues
\(m_{\rm iso}=a^2/M_{ee}\), \(m_{\rm pair}=bc/M_{\tau\mu}\) give
\[
  \frac{m_{\rm iso}}{m_{\rm pair}}
  = \frac{|A|^2}{|BC|}\,\frac{|M_{\tau\mu}|}{|M_{ee}|}\;\epsilon ,
\]
i.e. \(X_{\rm iso}=m_3\,\epsilon\) up to the declared \(O(1)\)
factors.  **\(X_{\rm iso}\) therefore inherits \(S_{\rm frac}\)
exactly, and \(\epsilon\) is the same \(SU(4)\) fractional-instanton
factor Gate 733 pinned** -- the monolith says the scaling is the one
"already used in the charged hierarchy sector".

**F2 (the value used matches no committed coupling).**  Gates
725--733 use \(X_{\rm iso}=m_3e^{-4.2}=8.098\times10^{-4}\) eV, i.e.
\(\epsilon=e^{-4.2}=1.500\times10^{-2}\), i.e. \(S_{\rm frac}=4.2\).
Reproducing \(4.2\) requires \(g=0.8850\) from the \(SU(4)\) action
(\({\rm CS}=1/24\)) or \(g=0.7226\) from the \(SU(2)_R\) action
(\({\rm CS}=1/36\)).  **Neither is a committed coupling** (committed
\(g=0.663\); retired \(0.58\); the \(1/25\) normalisation \(0.709\)).
The only occurrence of \(4.2\) in the monolith is the \(SU(2)_R\)
comparison -- **a different instanton from the one \(\epsilon\)
denotes**, and one which at the committed coupling would itself give
\(4.9895\), not \(4.2\).

**F3 (the correct value, and the size of the error).**  At the
committed coupling \(\epsilon=e^{-7.4843}=5.6183\times10^{-4}\) and
\[
  X_{\rm iso}=m_3\epsilon=3.034\times10^{-5}\ \text{eV},
\]
**26.7 times smaller** than the value in use.  Closing that gap inside
the declared freedom would require
\(|A|^2|M_{\tau\mu}|/(|BC||M_{ee}|)=26.7\), which is not \(O(1)\):
**the discrepancy cannot be absorbed by the stated \(O(1)\)
factors.**  For completeness the retired coupling gives
\(3.056\times10^{-6}\) eV and the \(SU(2)_R\) action at the committed
coupling \(3.677\times10^{-4}\) eV; the four candidates span two
orders of magnitude.

**F4 (propagation into the arc).**  \(X_{\rm iso}\) enters the arc at
three places, and the corrected value moves each:

| quantity | as used | at the committed \(\epsilon\) | factor |
|---|---|---|---|
| washout \(K=X_{\rm iso}/m_*\) (Gate 725) | 0.7575 | 0.0284 | 26.7 |
| baseline \(m_{\beta\beta}=c_\ell^2X_{\rm iso}\) (Gate 728) | 0.7741 meV | 0.0290 meV | 26.7 |
| \(a/\sqrt{bc}=\sqrt{X_{\rm iso}/P_{\rm pair}}\) (Gates 729--733) | 0.12246 | 0.02370 | 5.17 |

\(\Sigma=2P_{\rm pair}+X_{\rm iso}\) is essentially unmoved
(0.1088 to 0.1080 eV).

**F5 (the impacts point in opposite directions).**  The washout
correction is **favourable**: \(K=0.0284\) is far weaker washout than
\(K=0.7575\), which raises the efficiency \(\kappa\) and moves
Gate 725's squeeze verdict in the programme's favour.  The
\(m_{\beta\beta}\) correction is **unfavourable**: Gate 728 recorded
the committed baseline sitting \(2.05\times\) below row 8's scan
support floor of \(1.59\times10^{-3}\) eV; at the corrected value it
sits \(55\times\) below.  The audit therefore does not simply weaken
the arc -- it redistributes, and the redistribution has to be computed,
not asserted.

**F6 (the remaining constants).**  Audited against their sources and
found sound, with one qualification:
\(P_{\rm pair}=m_3=0.054\) eV (the monolith's own value at the stated
8% level); \(M_{\rm KK}=5.61\times10^9\) GeV (consistent at four
independent sites); \(\delta_{\rm sol}=\Delta m^2_{21}/(2m_3^2)
=1.2723\times10^{-2}\) (measured splitting over the committed
\(m_3\)); \(m_*=1.069\times10^{-3}\) eV (standard form);
the sphaleron bridge \(28/79\) (exact, Gate 724); \(|T^*|=24\) and
\(N_\omega=8\) (derived and census-verified, Gates 730/733).  The
qualification is the coupling normalisation: the committed
\(g=0.663\) corresponds to \(\alpha=1/28.59\), against the separately
quoted `\alpha_{\mathrm{PS}}\approx 1/25` -- a 14.4% inconsistency in
\(\alpha\) (7% in \(g\)) which Gates 730 and 733 already carried as a
declared band rather than resolving.

**F7 (verdict and scope).**  Exactly one audited constant is
mis-sourced, and it is load-bearing: \(X_{\rm iso}\) is off by
\(26.7\times\) because it was evaluated at an action belonging to no
committed coupling and, in its only monolith occurrence, to a
different instanton.  The arc's structural results are unaffected --
they are theorems about textures, gradings and towers -- but the
**numerics of Gates 725, 728 and 729--733 ride on \(X_{\rm iso}\) and
would move under correction.**  Re-running them is an author decision:
this gate quantifies the error and its propagation, and does not
re-open sealed certificates.

## 4. Construction

Stdlib only.  The gate recomputes \(\epsilon\) and \(X_{\rm iso}\) at
each candidate action and coupling, inverts \(4.2\) to the couplings
that would produce it under both Chern--Simons normalisations,
computes the \(O(1)\) factor that would be needed to absorb the gap,
propagates the corrected \(X_{\rm iso}\) into the three arc
quantities, and checks the remaining constants against their sources.

## 5. Checks

Fifteen computed/static checks:

- **C01** Collision freedom: one Gate-734 note, one 734 script, no
  stray witness file.
- **C02** Unique evaluation markers, frozen registration prefix,
  sealed evaluation proof.
- **C03** Frozen dependency bytes and canonical payloads for Gates 725
  and 733.
- **C04** Needles: the overlap scaling and its \(O(1)\) statement, the
  pair/iso ratio label, the \(SU(2)_R\) comparison and its
  Chern--Simons value, the committed coupling, the \(1/25\)
  normalisation, and Gate 725's adoption of `m_3 e^-4.2`.
- **C05** The ratio identity: with \(a=A\epsilon^2\),
  \(c=C\epsilon^2\), \(b=B\epsilon\), the seesaw eigenvalues give
  \(m_{\rm iso}/m_{\rm pair}=\epsilon\) exactly at
  \(A=B=C=1\) and \(M_{ee}=M_{\tau\mu}\), verified symbolically on the
  committed textures to \(10^{-12}\).
- **C06** The used value: \(e^{-4.2}=1.500\times10^{-2}\) and
  \(m_3e^{-4.2}=8.098\times10^{-4}\) eV, matching Gate 725's adopted
  number within 0.1%.
- **C07** Inversion: \(S=4.2\) requires \(g=0.8850\) under
  \({\rm CS}=1/24\) and \(g=0.7226\) under \({\rm CS}=1/36\), each
  within \(10^{-3}\); neither is within 5% of any committed coupling
  (0.663, 0.58, 0.709).
- **C08** The \(SU(2)_R\) action at the committed coupling is
  \(4.9895\), not 4.2 (within \(10^{-3}\)), so even the group
  substitution does not reproduce the used value.
- **C09** The corrected value: \(\epsilon=5.6183\times10^{-4}\) and
  \(X_{\rm iso}=3.034\times10^{-5}\) eV within 0.1%; the ratio to the
  used value is \(26.7\) within 1%.
- **C10** The \(O(1)\) test: the absorbing factor equals the ratio
  \(26.7\), which exceeds 10 -- outside any reasonable reading of the
  declared \(O(1)\).
- **C11** Propagation: \(K=0.0284\), \(m_{\beta\beta}=0.0290\) meV and
  \(a/\sqrt{bc}=0.02370\) at the corrected value, each within 1% of
  the frozen numbers; \(\Sigma\) moves by less than 1%.
- **C12** Direction: the corrected \(K\) is smaller (weaker washout,
  favourable) while the corrected \(m_{\beta\beta}\) moves from
  \(2.05\times\) to \(55\times\) below row 8's floor (unfavourable),
  each within 2%.
- **C13** The remaining constants: \(\delta_{\rm sol}\) recomputed
  from \(7.42\times10^{-5}\) and \(m_3\) to \(10^{-4}\); the bridge
  \(28/79\) exact as a rational; \(|T^*|=24\) with a census of three
  cosets of 8; the coupling normalisation mismatch equal to 14.4% in
  \(\alpha\) and 7.0% in \(g\), each within 0.5%.
- **C14** Scope, attribution and exit logic: no sealed certificate
  re-opened, no monolith edit, no corrected re-run asserted as a
  result; no unattributed `S52-CONSTAUDIT` propagation in canon/ or
  ledger/; exit derived from evidence with all four branches
  reachable; unique doc payload; mutations and duplicate JSON keys
  rejected.
- **C15** Exact certificate tail, advertised totals, and EOF.

Six sourced/written assertions:

- **S01** The overlap scaling: needles
  `a=A\epsilon^2,\qquad c=C\epsilon^2,\qquad b=B\epsilon` and
  `\epsilon=e^{-S_{\mathrm{frac}}}\ll1`.
- **S02** The declared freedom: needle
  `with $A,B,C=O(1)$ and $M_{ee}/M_{\tau\mu}=O(1)$`.
- **S03** The \(SU(2)_R\) comparison: needles
  `S_{\mathrm{frac}}(\SU(2)_R)=8\pi^2/(36g^2)\approx 4.2` and
  `\mathrm{CS}_{\SU(2)_R}(W_R)=1/36`.
- **S04** The committed coupling: needle `(g\approx 0.663)`.
- **S05** The alternative normalisation: needle
  `\alpha_{\mathrm{PS}}\approx 1/25`.
- **S06** The arc's adoption: needles `m_3 e^-4.2` and `8.098` in
  Gate 725's note.

## 6. Exit taxonomy

- **EXIT X -- ONE CONSTANT MIS-SOURCED** (all checks pass; F1--F7
  hold): THE AUDIT TRACES EVERY COMMITTED CONSTANT THE 725--733 ARC
  RIDES ON BACK TO ITS DERIVATION AND FINDS EXACTLY ONE MIS-SOURCED:
  THE ISOLATED LIGHT MASS IS NOT AN INDEPENDENT INPUT BUT
  M_3 TIMES THE SAME SU(4) FRACTIONAL-INSTANTON FACTOR GATE 733
  PINNED, AND THE VALUE IN USE CORRESPONDS TO AN ACTION OF 4.2 WHICH
  NO COMMITTED COUPLING PRODUCES UNDER EITHER CHERN--SIMONS
  NORMALISATION -- ITS ONLY OCCURRENCE IN THE SOURCE BEING A
  DIFFERENT INSTANTON ENTIRELY; AT THE COMMITTED COUPLING THE
  ISOLATED MASS IS 3.03E-5 EV RATHER THAN 8.10E-4 EV, A FACTOR 26.7
  THAT THE DECLARED O(1) FREEDOM CANNOT ABSORB, AND IT PROPAGATES
  INTO THE WASHOUT PARAMETER, THE BETA-BETA BASELINE AND THE DIRAC
  SLOT NORMALISATION -- FAVOURABLY IN THE FIRST, UNFAVOURABLY IN THE
  SECOND: THE ARC'S THEOREMS ARE UNTOUCHED BUT ITS NUMERICS FROM
  GATE 725 ONWARD WOULD MOVE UNDER CORRECTION, WHICH IS AN AUTHOR
  DECISION AND NOT TAKEN HERE; EVERY OTHER AUDITED CONSTANT IS SOUND
  EXCEPT THE COUPLING NORMALISATION, WHICH CARRIES A 14 PERCENT
  INTERNAL INCONSISTENCY ALREADY CARRIED AS A DECLARED BAND.
- **EXIT K -- ALL CONSTANTS SOUND**: every audited constant matches
  its derivation at the committed inputs.
- **EXIT W -- WIDESPREAD**: more than one load-bearing constant is
  mis-sourced.
- **EXIT M -- MACHINERY OR INTEGRITY FAILURE**: the ratio identity,
  the inversion, the propagation, or a dependency/scope/protocol
  check fails.

## 7. Dependencies

Hash-pinned inside the evaluation script: Gate 725 note
(`f5439737dd1d43fd7936d7228f2841f6b75cc635208e674f8590e5956843fb91`);
Gate 733 note
(`0dcbbbeab36f1868f55192f8079b93b4f01fa24ff12278ae21b3c5c5f34da15b`)
and script
(`9fb397c5d65d02abdacaa4724b72125ed4c8d804165a200a0bd1420d2992dacb`).
The canonical payloads are re-read from the notes at run time and
pinned by the common IDs `sc725-a72624eb32f7a47107b1` and
`sc733-63b6378ff6213e9b5377`.

The monolith is needle-checked, never byte-pinned.  No sealed
certificate is re-opened; no corrected re-run is asserted as a result.

## 8. Protocol

Registration frozen before execution; the evaluation script pins the
registration prefix (everything before the evaluation-record heading
appended at closure), recomputes every frozen number from scratch
(stdlib Python only), and emits the canonical JSON payload and
certificate record.  Common semantic ID: `sc734-` + payload sha[:20].
Any failed check forces the honest exit.  This gate does not edit the
monolith; author-facing items are registered in Section 9.

## 9. Author items (registered, not applied)

**Principal item.**  \(X_{\rm iso}=m_3e^{-4.2}\) should be replaced by
\(m_3e^{-S_{\rm frac}}\) evaluated at the committed coupling, or the
\(4.2\) should be given a source.  As it stands the arc's isolated
light mass is 26.7 times its own derivation's value, and the only
\(4.2\) in the monolith belongs to the \(SU(2)_R\) instanton, whose
Chern--Simons invariant (1/36) differs from the one the neutrino
scaling uses (1/24).

**Consequent item.**  Gates 725, 728 and 729--733 should be re-run at
the corrected value before their numerics are quoted further.  The
expected direction is mixed: weaker washout helps the baryon side,
while \(m_{\beta\beta}\) falls further below row 8's scan support.
The re-run is not performed here.

**Standing item.**  The coupling normalisation should be resolved once:
\(g=0.663\) and \(\alpha_{\rm PS}\approx1/25\) differ by 14.4% in
\(\alpha\), and both are currently quoted as committed.

## 10. Evaluation record

Registration frozen 2026-08-26, with one sharpening against the first
run recorded in 10.3 below.  The registration prefix has SHA-256
`71868aff99b17b572cf8c115d0145ac7efd30e3b7c2cfadfc06103ddf0c85cb4`,
pinned inside `scripts/734_committed_constants_audit.py`, which pins
the note bytes and common IDs of Gates 725 and 733 and the script
bytes of Gate 733.

### 10.1 Registered sources

The monolith fixes the neutrino overlap scaling as
`a=A\epsilon^2,\qquad c=C\epsilon^2,\qquad b=B\epsilon`
with
`\epsilon=e^{-S_{\mathrm{frac}}}\ll1`,
stated
`with $A,B,C=O(1)$ and $M_{ee}/M_{\tau\mu}=O(1)$`,
and draws from it the ratio at `\label{eq:nu-pair-iso-ratio}`.  The
separate \(SU(2)_R\) comparison is
`S_{\mathrm{frac}}(\SU(2)_R)=8\pi^2/(36g^2)\approx 4.2`
built on
`\mathrm{CS}_{\SU(2)_R}(W_R)=1/36`.
The committed coupling is
`(g\approx 0.663)`
and the alternative normalisation
`\alpha_{\mathrm{PS}}\approx 1/25`.
Gate 725 adopted the value through `m_3 e^-4.2` and `8.098`.

### 10.2 The audit

The ratio identity is exact: at unit \(O(1)\) factors the committed
textures give \(m_{\rm iso}/m_{\rm pair}=\epsilon\) to \(10^{-12}\),
so \(X_{\rm iso}=m_3\epsilon\) inherits \(S_{\rm frac}\).  The value
in use reproduces \(8.098\times10^{-4}\) eV from \(e^{-4.2}\); at the
committed coupling \(\epsilon=5.6183\times10^{-4}\) and
\(X_{\rm iso}=3.034\times10^{-5}\) eV, a factor \(26.69\) which the
declared \(O(1)\) freedom cannot absorb.  Propagation: \(K\) from
0.7575 to 0.0284, \(m_{\beta\beta}\) from 0.7741 to 0.0290 meV,
\(a/\sqrt{bc}\) from 0.12246 to 0.02370, \(\Sigma\) essentially
unmoved -- the first favourable, the second moving row 8's floor ratio
from \(2.05\times\) to \(54.8\times\).  Every other audited constant
checks out, with the coupling normalisation carrying a 14.4%
inconsistency in \(\alpha\) (7.0% in \(g\)).

### 10.3 Sharpening against the registration (one, and it strengthens
the finding)

F2 asserted that neither inverted coupling is committed.  The run
shows the \(CS=1/24\) inversion \(g=0.8850\) indeed reaches none
(24.8% above the highest committed value), **but the \(CS=1/36\)
inversion \(g=0.7226\) sits within 2% of the \(1/25\) normalisation's
\(0.7090\), whose \(SU(2)_R\) action is \(4.3634\) -- 3.9% from the
used \(4.2\).**  The provenance of the number is therefore identified
rather than merely absent: it is the \(SU(2)_R\) instanton evaluated
at the \(1/25\) normalisation.  Since \(\epsilon\) denotes the
\(CS=1/24\) instanton -- the monolith's own "scaling already used in
the charged hierarchy sector" -- this makes the diagnosis a
**wrong-instanton substitution at a recognisable normalisation**, a
sharper statement than F2's, and C07 records it in that form.

### 10.4 Verdict

All fifteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT X -- ONE CONSTANT MIS-SOURCED: THE AUDIT TRACES EVERY COMMITTED CONSTANT THE 725--733 ARC RIDES ON BACK TO ITS DERIVATION AND FINDS EXACTLY ONE MIS-SOURCED: THE ISOLATED LIGHT MASS IS NOT AN INDEPENDENT INPUT BUT M_3 TIMES THE SAME SU(4) FRACTIONAL-INSTANTON FACTOR GATE 733 PINNED, AND THE VALUE IN USE CORRESPONDS TO AN ACTION OF 4.2 WHICH NO COMMITTED COUPLING PRODUCES UNDER EITHER CHERN--SIMONS NORMALISATION -- ITS ONLY OCCURRENCE IN THE SOURCE BEING A DIFFERENT INSTANTON ENTIRELY; AT THE COMMITTED COUPLING THE ISOLATED MASS IS 3.03E-5 EV RATHER THAN 8.10E-4 EV, A FACTOR 26.7 THAT THE DECLARED O(1) FREEDOM CANNOT ABSORB, AND IT PROPAGATES INTO THE WASHOUT PARAMETER, THE BETA-BETA BASELINE AND THE DIRAC SLOT NORMALISATION -- FAVOURABLY IN THE FIRST, UNFAVOURABLY IN THE SECOND: THE ARC'S THEOREMS ARE UNTOUCHED BUT ITS NUMERICS FROM GATE 725 ONWARD WOULD MOVE UNDER CORRECTION, WHICH IS AN AUTHOR DECISION AND NOT TAKEN HERE; EVERY OTHER AUDITED CONSTANT IS SOUND EXCEPT THE COUPLING NORMALISATION, WHICH CARRIES A 14 PERCENT INTERNAL INCONSISTENCY ALREADY CARRIED AS A DECLARED BAND.**

The registered canonical payload:

```json
{"O1_test_fails":"absorbing the gap inside the declared freedom would require |A|^2 M_taumu/(|BC| M_ee) = 26.7, which is not O(1): the discrepancy cannot be absorbed by the stated factors","S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"X_iso_not_independent":"the monolith fixes the isolated light mass through the overlap scaling a = A eps^2, c = C eps^2, b = B eps with eps = e^-S_frac: the seesaw eigenvalues give m_iso/m_pair = (|A|^2/|BC|)(M_taumu/M_ee) eps, so X_iso = m_3 eps up to the declared O(1) factors and inherits S_frac exactly","corrected_rerun_asserted":false,"corrected_value":"at the committed coupling eps = 5.6183e-4 and X_iso = m_3 eps = 3.034e-5 eV -- 26.7 times smaller than the value in use","coupling_normalisation_qualification":"the committed g = 0.663 corresponds to alpha = 1/28.59 against the separately quoted alpha_PS ~ 1/25: a 14.4% inconsistency in alpha (7.0% in g), carried by Gates 730 and 733 as a declared band rather than resolved","direction_mixed":"the washout correction is FAVOURABLE (much weaker washout raises the efficiency and moves Gate 725's squeeze in the programme's favour) while the m_bb correction is UNFAVOURABLE (from 2.05x to 55x below row 8's scan support floor): the audit redistributes rather than simply weakens","eta_B_predicted":false,"exit":"X","gate":734,"monolith_edited":false,"new_row":"S52-CONSTAUDIT [COND]","propagation":"K = X_iso/m* goes 0.7575 -> 0.0284 (Gate 725); the m_bb baseline c_l^2 X_iso goes 0.7741 -> 0.0290 meV (Gate 728); a/sqrt(bc) = sqrt(X_iso/P_pair) goes 0.12246 -> 0.02370 (Gates 729-733); Sigma is essentially unmoved","remaining_constants_sound":"P_pair = m_3 = 0.054 eV at the stated 8% level; M_KK = 5.61e9 GeV consistent at four sites; delta_sol = 1.2723e-2; m* = 1.069e-3 eV; the sphaleron bridge 28/79 exact; |T*| = 24 and N_omega = 8 derived and census-verified","rerun_not_performed":"re-running the affected gates at the corrected value is an author decision; this gate quantifies the error and its propagation and does not re-open sealed certificates","scope":"auditing every committed constant the 725-733 arc rides on against its own derivation","sealed_certificate_reopened":false,"selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","successor":"decide whether to re-run Gates 725, 728 and 729-733 at X_iso = m_3 e^-S_frac, or to source the 4.2","used_value_unsourced":"Gates 725-733 use X_iso = m_3 e^-4.2 = 8.098e-4 eV, i.e. S_frac = 4.2, which requires g = 0.8850 under CS = 1/24 or g = 0.7226 under CS = 1/36 -- neither a committed coupling (0.663 committed, 0.58 retired, 0.709 at the 1/25 normalisation); the only 4.2 in the monolith is the SU(2)_R comparison, a DIFFERENT instanton, which at the committed coupling would itself give 4.9895","verdict":"exactly one audited constant is mis-sourced and it is load-bearing; the arc's THEOREMS are unaffected but the NUMERICS of Gates 725, 728 and 729-733 ride on X_iso and would move under correction"}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `71868aff99b17b572cf8c115d0145ac7efd30e3b7c2cfadfc06103ddf0c85cb4`;
- evaluation-proof SHA-256: `07b4e7a4f23812b8037efaabcec11849a3382e1859a6e7ef9cbad6e555b3dbb7`;
- script SHA-256: `c73589d3e9ae668dc03cbc62bf9bd4d6fee857d1b701d283d84a0532435de8b6`;
- payload SHA-256: `fb323603613feaaad9ffa3d479f75a7fec08178bfdf0534d04cd6928bb9424d1`;
- common semantic ID: `sc734-fb323603613feaaad9ff`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT X -- ONE CONSTANT MIS-SOURCED: THE AUDIT TRACES EVERY COMMITTED CONSTANT THE 725--733 ARC RIDES ON BACK TO ITS DERIVATION AND FINDS EXACTLY ONE MIS-SOURCED: THE ISOLATED LIGHT MASS IS NOT AN INDEPENDENT INPUT BUT M_3 TIMES THE SAME SU(4) FRACTIONAL-INSTANTON FACTOR GATE 733 PINNED, AND THE VALUE IN USE CORRESPONDS TO AN ACTION OF 4.2 WHICH NO COMMITTED COUPLING PRODUCES UNDER EITHER CHERN--SIMONS NORMALISATION -- ITS ONLY OCCURRENCE IN THE SOURCE BEING A DIFFERENT INSTANTON ENTIRELY; AT THE COMMITTED COUPLING THE ISOLATED MASS IS 3.03E-5 EV RATHER THAN 8.10E-4 EV, A FACTOR 26.7 THAT THE DECLARED O(1) FREEDOM CANNOT ABSORB, AND IT PROPAGATES INTO THE WASHOUT PARAMETER, THE BETA-BETA BASELINE AND THE DIRAC SLOT NORMALISATION -- FAVOURABLY IN THE FIRST, UNFAVOURABLY IN THE SECOND: THE ARC'S THEOREMS ARE UNTOUCHED BUT ITS NUMERICS FROM GATE 725 ONWARD WOULD MOVE UNDER CORRECTION, WHICH IS AN AUTHOR DECISION AND NOT TAKEN HERE; EVERY OTHER AUDITED CONSTANT IS SOUND EXCEPT THE COUPLING NORMALISATION, WHICH CARRIES A 14 PERCENT INTERNAL INCONSISTENCY ALREADY CARRIED AS A DECLARED BAND**.
