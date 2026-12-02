# DECK MODE SPECTRUM GATE (v94)

**Gate 730.  Programme bath application VII: the deck-mode spectrum
and overlaps from the cover geometry -- the named successor of
Gate 729, discharging its structural assumptions A1 and A2.**

Registered 2026-08-26.  Evaluation script:
`scripts/730_deck_mode_spectrum.py` (Pending Script 730).  Proposes
row `S48-DECKSPECTRUM [COND]`.

---

## 1. Purpose

Gate 729 derived the radiative Z3-breaking coefficients as exact
group-theory fractions, leaving its conditionality concentrated in two
structural assumptions about the mediator sector: **A1** (the massive
Z3-nontrivial modes are deck-charged harmonics with
generation-universal couplings) and **A2** (the breaking enters as one
complex mass spurion of deck charge 2, with the deficit-2/deficit-1
slots carrying \(e^{\pm i\varphi}\)).  Both were assumptions about the
cover geometry.  This gate computes that geometry.

The committed link is \(S^3/T^*\) with abelianisation
\(T^*/Q_8\cong\Z_3\) -- the deck charge **is** the abelianisation
character.  The deck-charged harmonic content of the cover is therefore
an exact character computation on the 24 unit quaternions of \(T^*\),
already certified level-by-level in the committed apparatus
(`396_cover_pushforward_identification.py`).  Running it in the
charged sectors settles A1 and A2, fixes the mediator mass in units of
the committed KK scale, converts Gate 729's calibrated spurion size
into a bounded ratio, and -- because effective-operator validity
requires the mediator to be heavier than what it dresses -- imposes a
new **upper** bound on the pseudo-Dirac pair mass that Gate 729 could
not see.

## 2. Registered sources and frozen inputs

**Monolith** (needle-checked, never byte-pinned): the boundary link and
its abelianisation (`T^*/Q_8\cong\Z_3`); the family module
(`K\cong\chi_0\oplus\chi_1\oplus\chi_2`); the certified harmonic
identity
(`\dim V_n^{Q_8}=\sum_a\operatorname{mult}(\chi_a,V_n|_{T^*})`); the
committed KK scale (`M_{\mathrm{KK}}=5.61\times10^{9}\,\mathrm{GeV}`)
with \(M_R\sim1/R\sim M_{\mathrm{KK}}\) (`eq:MR-orb`, needle
`\sim\; M_{\mathrm{KK}}\;\sim\; 10^{10}~\mathrm{GeV}`); the scale
ledger (`=\sqrt{135}\,e^{-57/4}\Lambda` and
`M_X=\sqrt{p(2q-p)}\Lambda=\sqrt{189}\Lambda`); the Pati--Salam
coupling (`\alpha_{\mathrm{PS}}\approx 1/25`).

**Script 396** (byte-pinned): the committed \(T^*\) construction --
24 exact unit quaternions, \(Q_8\) normal, coset label
\(c(g)\in\Z_3\) on the transversal \(\{1,w,w^2\}\), and the Chebyshev
\(SU(2)\) character \(\chi_n\) -- reused verbatim.

**Gate 729** (hash-pinned): the assumptions A1--A5 under repair, the
calibrated heavy radiative size
\(\rho_{\rm heavy}=\tfrac{13}{4}u\in[8.871\times10^{-3},
1.959\times10^{-2}]\), the requirement
\(\varepsilon_{\rm req}=4.895\times10^{-5}\) inherited from Gate 726,
and the phase/\(r\)/\(\sigma_v\) machinery, reused verbatim for the
squeeze table.  **Gates 727, 728** (hash-pinned): the upstream chain.

**Declared readings** (the row's residual conditionality): **R1**
\(M_{\mathrm{KK}}\equiv 1/R_3\), the inverse curvature radius of
\(S^3/T^*\) (the monolith's `~1/R ~ M_KK`), not a mode eigenvalue;
**R2** the deck group acts on \(S^3=SU(2)\) by left translation;
**R3** level-to-mass in the scalar normalisation
\(\lambda_n=n(n+2)/R_3^2\), with the spin/curvature shift carried as a
declared band \(M_V^2=(24+c)/R_3^2\), \(|c|\le8\); **R4**
\(L=\ln(M_X/M_R)\) with the committed ledger scales; **R5** the
effective-operator ordering \(M_X>M_V\ge M_R\) (a mediator must be
heavier than what it dresses).

## 3. Frozen claims

**F1 (even-level rule).**  No odd \(SU(2)\) level carries any
one-dimensional \(T^*\) character: \(-1\in Q_8\) acts on \(V_n\) as
\((-1)^n\) while every \(\chi_a\) is trivial on \(Q_8\).  Verified
exactly for \(n\le60\): the entire deck-charge-carrying tower --
neutral and charged alike -- is the **even** sub-tower.

**F2 (conjugate-pair structure -- A2's phase locking derived).**
\(\operatorname{mult}(\chi_1,V_n|_{T^*})=
\operatorname{mult}(\chi_2,V_n|_{T^*})\) for every \(n\le60\), as an
exact rational identity (the coset sums obey \(S_1=S_2\) because the
\(SU(2)\) characters are rational on \(T^*\)).  Charged modes therefore
always come as complex conjugate pairs, and the \(e^{+i\varphi}\) /
\(e^{-i\varphi}\) assignment to deficit-2 / deficit-1 slots is
**forced by the spectrum, not assumed**.

**F3 (one complex spurion -- A2 derived).**  The lowest charged level
is \(n=4\) with multiplicity exactly \((m_1,m_2)=(1,1)\): **a single
complex conjugate pair.**  The charged tower continues
\((n,m_1)=(4,1),(8,1),(10,1),(12,1),(14,1),(16,2),(18,1),(20,2),\dots\)
The first correction to the single-spurion truncation is the \(n=8\)
pair, suppressed in mass-squared by \(24/80=0.30\).  A2 is derived,
with its correction size quantified.

**F4 (spin-independence).**  The deck acts by left translation and the
left-invariant frame is left-translation invariant, so for any tensor
tower the deck action is carried entirely by the scalar function
factor: the level table F1--F3 is **common to scalar, vector and
gauge-field towers**; only the eigenvalue normalisation is
tower-dependent (R3).  Checked as an identity on the level-\(n\)
function space \(V_n\otimes V_n\), whose charged multiplicity is
\((n+1)\times\operatorname{mult}(\chi_a,V_n|_{T^*})\) with the
spectator factor \((n+1)\) independent of \(a\).

**F5 (generation universality -- A1 derived, and branch-robust).**  On
the committed character branch the family module is
\(K\cong\chi_0\oplus\chi_1\oplus\chi_2\); the group factor of the
triple overlap \(\int\psi_i^*\psi_j V_q\) is the multiplicity of the
trivial character in \(\chi_i^*\chi_j\chi_q\), which is
\(\delta(q\equiv i-j)\) with value **exactly 1** for all nine
\((i,j)\) pairs -- spread ratio exactly \(1.000000000000\).  Because
the family line bundles are **flat**, the radial profile \(|\psi_i|\)
is common to all three generations, so the full overlaps are exactly
generation-universal.  Counterfactual robustness: on the
\(T^*\)-triplet branch the \(\chi_1\)-intertwiner inside
\(\tau^*\otimes\tau\) (\(\tau=V_2|_{T^*}\), multiplicity 1) has exactly
nine nonzero entries, **all of magnitude \(1/3\)**, supported on the
diagonal generation pairs, trace 1: universality holds on that branch
too.  A1's universality is derived and does not depend on the
character/triplet branch bit.

**F6 (mediator mass).**  \(M_V^2=\lambda_4=24/R_3^2\), so
\(M_V=\sqrt{24}\,M_{\mathrm{KK}}=4.8990\,M_{\mathrm{KK}}
=2.7483\times10^{10}\) GeV at the committed
\(M_{\mathrm{KK}}=5.61\times10^{9}\) GeV.  The lowest neutral massive
mode sits at \(\lambda_6=48/R_3^2\): **the charged mediator is lighter
than every neutral massive mode, by exactly \(\sqrt2\) in mass** --
the Z3-breaking exchange is the lightest massive excitation of the
whole tower, so no neutral mode can dominate over it.  Declared band
(R3): \(M_V\in[2.244,3.173]\times10^{10}\) GeV for \(|c|\le8\).

**F7 (spurion magnitude bounded -- A2's size derived from
calibration).**  \(L=\tfrac{57}{4}+\tfrac12\ln(189/135)=14.4182\) at
\(M_R=M_{\mathrm{KK}}\) (12.770 at \(M_R=5.2\,M_{\mathrm{KK}}\)), and
\(\alpha_{\rm PS}/4\pi=3.18310\times10^{-3}\).  Inverting Gate 729's
calibrated \(\rho_{\rm heavy}\) band through
\(u=(\alpha_{\rm PS}/4\pi)L\,|\Delta|/M_V^2\) gives
\[
  |\Delta|/M_V^2\in[0.0595,\,0.1483],\qquad
  \sqrt{|\Delta|}/M_V\in[0.244,\,0.385]
\]
across the \(L\) band -- a **6--15% perturbation**, independent of the
R3 curvature shift (the ratio is what the calibration fixes).  Gate
729's spurion expansion is therefore self-consistent, and its
magnitude is bounded rather than free.

**F8 (the EFT squeeze -- the new constraint).**  R5 requires
\(M_R\le M_V\), which Gate 729 could not impose because \(M_V\) was
assumed.  With F6 this caps the pseudo-Dirac pair mass at
\(2.7483\times10^{10}\) GeV, while Gate 729 requires \(M_R\ge M_*\).
At the cap \(M_R=M_V\), the 24-point \(\varphi\)-grid gives
\(\varepsilon/\varepsilon_{\rm req}\) (central scheme median/min, and
count clearing the requirement; then the low scheme edge):

| \(\sigma_v\), \(r\) | central med/min | clear | low-band med/min | clear |
|---|---|---|---|---|
| \(+1\), 1.5 | 1.40 / 0.67 | 12/24 | 0.70 / 0.34 | 0/24 |
| \(+1\), 2.0 | 2.44 / 1.17 | 24/24 | 1.22 / 0.58 | 12/24 |
| \(+1\), 3.0 | 3.91 / 1.88 | 24/24 | 1.95 / 0.94 | 12/24 |
| \(-1\), 1.5 | 0.86 / 0.41 | 0/24 | 0.43 / 0.21 | 0/24 |
| \(-1\), 2.0 | 1.43 / 0.68 | 12/24 | 0.71 / 0.34 | 0/24 |
| \(-1\), 3.0 | 1.89 / 0.93 | 12/24 | 0.94 / 0.46 | 6/24 |

**Consequences.**  (i) The chain survives, but only at the top of its
mass range: the committed \(M_{\mathrm{KK}}\) forces
\(M_R\approx\sqrt{24}\,M_{\mathrm{KK}}\), i.e. the \(O(1)\) coefficient
in `eq:MR-orb`'s \(M_R\sim1/R\) must be \(\approx5\), and cannot exceed
\(\sqrt{24}\).  (ii) \(\sigma_v=+1\) with \(r\ge2\) clears at **every**
phase at central scheme; \(r=1.5\) fails at the low scheme edge for
both signs.  **The derived spectrum therefore adds a requirement Gate
729 did not have: \(r\gtrsim2\), with \(\sigma_v=+1\) preferred.**
(iii) Gate 729's fully conservative crossing
\(M_*=2.92\times10^{10}\) GeV lies 6% **above** the central cap and
inside the declared band \([2.244,3.173]\times10^{10}\): the
conservative corner is closed-to-marginal, so the surviving region is
central-scheme-or-better -- a two-sided squeeze on a chain that
previously had only a floor.

## 4. Construction

Stdlib only.  The \(T^*\) group, coset labels and Chebyshev characters
are Gate 396's committed construction, re-derived in exact
`Fraction` arithmetic; multiplicities are the exact rationals
\(m_0=(S_0+2S_1)/24\), \(m_1=m_2=(S_0-S_1)/24\) with
\(S_c=\sum_{c(g)=c}\chi_n(g)\).  The triplet counterfactual uses the
explicit \(SO(3)\) images of the 24 quaternions and the rank-one
group-averaged projector onto \(\chi_1\) inside \(\tau\otimes\tau\).
The squeeze table calls Gate 729's certificate functions verbatim
(calibration to \(\delta_{\rm sol}\) at each \(\varphi\), then the
three-state Pilaftsis \(\varepsilon\) at \(M=M_V\), central and
\(\Gamma\)-halved schemes).

## 5. Checks

Fifteen computed/static checks:

- **C01** Collision freedom: one Gate-730 note, one 730 script, no
  stray witness file.
- **C02** Unique evaluation markers, frozen registration prefix,
  sealed evaluation proof.
- **C03** Frozen dependency bytes and unique canonical payloads for
  Gates 727, 728 and 729; frozen script bytes for Gate 396.
- **C04** Needles: monolith link/abelianisation, family module,
  harmonic identity, \(M_{\mathrm{KK}}\), `eq:MR-orb`, scale ledger,
  \(\alpha_{\rm PS}\); Gate 729 payload assumptions and band.
- **C05** Group construction: 24 distinct unit quaternions, \(Q_8\)
  normal of index 3, coset labels 8/8/8, and the reconstruction of
  Gate 396's pointwise induced-character identity (3 on \(Q_8\), 0
  off it).
- **C06** Multiplicity integrality and the committed identity
  \(\dim V_n^{Q_8}=\sum_a m_a\) for \(n\le60\), every \(m_a\) an exact
  non-negative integer (Gate 396's certified statement, re-derived in
  exact rationals with no floating point).
- **C07** Even-level rule (F1): every odd \(n\le60\) has
  \(m_0=m_1=m_2=0\).
- **C08** Conjugate-pair identity (F2): \(S_1=S_2\) exactly and
  \(m_1=m_2\) for every \(n\le60\).
- **C09** Lowest charged level (F3): \(n_{\min}=4\) with
  \((m_1,m_2)=(1,1)\); the charged list through \(n=20\) matches the
  frozen sequence; the next charged level is \(n=8\) with
  \(\lambda_4/\lambda_8=24/80=0.30\).
- **C10** Neutral comparison (F6): lowest nonzero neutral level 6,
  \(\lambda_6=48\), \(M_V/M_{\rm neutral}=1/\sqrt2\) within
  \(10^{-12}\); spectator-degeneracy factorisation (F4) exact.
- **C11** Universality (F5): all nine \((i,j)\) pairs allowed with a
  unique \(q\equiv i-j\) and group factor 1 to \(10^{-12}\), spread
  ratio 1; triplet counterfactual has exactly nine nonzero
  intertwiner entries, all \(1/3\) to \(10^{-9}\), trace 1, supported
  on the diagonal pairs.
- **C12** Scale ledger (F6, F7): \(L=14.4182\) and \(M_V=2.7483\times
  10^{10}\) GeV within 0.1% of the frozen values; the curvature band
  endpoints \(2.244/3.173\times10^{10}\) within 0.1%.
- **C13** Spurion bound (F7): the inverted band
  \(|\Delta|/M_V^2\in[0.0595,0.1483]\) within 2% of frozen, strictly
  inside \((0,1)\) -- the perturbative-spurion consistency condition
  -- and invariant under the R3 curvature shift.
- **C14** Squeeze table (F8): all twenty-four entries of the six rows
  reproduced within 2% (medians and minima) with the clearing counts
  exact; \(M_*/M_V=1.062\) for the conservative
  \(\sigma_v{=}+1\) corner, inside the declared band; plus scope,
  attribution-conditional propagation, exit branches, unique doc
  payload, mutations and duplicate keys rejected.
- **C15** Exact certificate tail, advertised totals, and EOF.

Six sourced/written assertions:

- **S01** Monolith link and abelianisation: needle
  `T^*/Q_8\cong\Z_3`.
- **S02** Monolith family module and harmonic identity: needles
  `K\cong\chi_0\oplus\chi_1\oplus\chi_2` and
  `\dim V_n^{Q_8}=\sum_a\operatorname{mult}(\chi_a,V_n|_{T^*})`.
- **S03** Monolith KK scale and its slaving: needles
  `M_{\mathrm{KK}}=5.61\times10^{9}\,\mathrm{GeV}` and
  `\sim\; M_{\mathrm{KK}}\;\sim\; 10^{10}~\mathrm{GeV}`.
- **S04** Monolith scale ledger: needles
  `=\sqrt{135}\,e^{-57/4}\Lambda` and
  `M_X=\sqrt{p(2q-p)}\Lambda=\sqrt{189}\Lambda`.
- **S05** Monolith Pati--Salam coupling: needle
  `\alpha_{\mathrm{PS}}\approx 1/25`.
- **S06** Gate 729 assumptions and calibrated band quoted:
  needles `A1 deck-charged PS gauge harmonics` and `13/4`.

## 6. Exit taxonomy

- **EXIT G -- GEOMETRY DERIVED, WINDOW SQUEEZED** (all checks pass;
  F1--F8 hold): THE DECK-MODE SPECTRUM IS DERIVED FROM THE COMMITTED
  COVER GEOMETRY AND DISCHARGES GATE 729'S STRUCTURAL ASSUMPTIONS:
  THE DECK-CHARGED TOWER IS THE EVEN SUB-TOWER, CHARGED MODES COME IN
  CONJUGATE PAIRS SO THE PHASE LOCKING IS FORCED, THE LOWEST CHARGED
  LEVEL CARRIES EXACTLY ONE COMPLEX PAIR SO THE SINGLE-SPURION
  TRUNCATION IS DERIVED WITH ITS CORRECTION SUPPRESSED BY 0.30, THE
  LEVEL TABLE IS SPIN-INDEPENDENT, AND THE COUPLINGS ARE EXACTLY
  GENERATION-UNIVERSAL ON BOTH COMMITTED BRANCHES BECAUSE THE FAMILY
  BUNDLES ARE FLAT; THE MEDIATOR IS THE LIGHTEST MASSIVE MODE OF THE
  WHOLE TOWER AT SQRT(24) TIMES THE COMMITTED KK SCALE, WHICH BOUNDS
  THE SPURION AT 6--15 PERCENT OF ITS MASS SQUARED (PERTURBATIVE, SO
  GATE 729'S EXPANSION IS SELF-CONSISTENT) AND CAPS THE PSEUDO-DIRAC
  PAIR MASS FROM ABOVE FOR THE FIRST TIME: THE BARYON CHAIN SURVIVES
  ONLY AT THE TOP OF ITS MASS RANGE, WITH THE ORBIFOLD O(1)
  COEFFICIENT NEAR 5, AND NOW ADDITIONALLY REQUIRES R >~ 2 WITH
  SIGMA_V = +1 PREFERRED.
- **EXIT N -- NO CHARGED TOWER**: the charged sectors are empty or the
  lowest charged level carries multiplicity above one (A2 fails).
- **EXIT C -- WINDOW CLOSED**: no phase clears the requirement at the
  derived cap for any declared \((\sigma_v,r)\).
- **EXIT M -- MACHINERY OR INTEGRITY FAILURE**: group construction,
  multiplicity integrality, the committed harmonic identity, the
  scale ledger, or a dependency/scope/protocol check fails.

## 7. Dependencies

Hash-pinned inside the evaluation script: Gate 727 note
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
(`206bf2d572446de22245d9522e766cd8755426d9a53285d0eaf5bf31e4dfe689`);
Gate 729 note
(`e531ddf248467f7abd89c7f1f1fd06e22a306627e1c7a292268abda5f3805b85`),
script
(`b9e7310f8e8301e8cf2a1ceff340e1ce70c953d9d7397083f5ae1cbd5c3d1aec`),
payload (the unique canonical payload of
`sc729-bcabb5bc18db9dc7ac61`, re-read from the note at run time);
and `scripts/396_cover_pushforward_identification.py`
(`0a60a2a09cf5f78cb7fd4684e2ad4fb7c988f059dde09b9af96af348d4198504`),
whose canonical payload predates the payload convention and is
therefore pinned by script bytes and needle only.

The monolith is needle-checked, never byte-pinned.  No \(\eta_B\)
prediction; no claim on the K3/ADE branch bit; the \(O(1)\) orbifold
coefficient is constrained, not derived.

## 8. Protocol

Registration frozen before execution; the evaluation script pins the
registration prefix (everything before the evaluation-record heading
appended at closure), recomputes every frozen number from scratch
(stdlib Python only), and emits the canonical JSON payload and
certificate record.  Common semantic ID: `sc730-` + payload sha[:20].
Any failed check forces the honest exit.  This gate does not edit the
monolith; author-facing items are registered in Section 9.

## 9. Author items (registered, not applied)

The even-level rule (F1), the conjugate-pair identity (F2), the
single-spurion derivation (F3), the flat-bundle universality theorem
(F5) and the mediator-is-lightest result (F6) are paper-grade
statements for the deck/Wilson section.  The squeeze (F8) is a
correction of emphasis for the leptogenesis discussion: the orbifold
relation \(M_R\sim1/R\) must be read with an \(O(1)\) coefficient near
5 and bounded by \(\sqrt{24}\), and the \(b/c\) asymmetry must exceed
about 2.  The residual conditionality is now the declared readings
R1--R5 rather than free structure; the successor is the direct
gauge-tower eigenvalue computation on \(S^3/T^*\) (replacing R3's
curvature band) together with the microscopic origin of \(|\Delta|\).

## 10. Evaluation record

Registration frozen 2026-08-26; no claim required correction against
the first run.  The registration prefix has SHA-256
`eccbb6e5db1e0d0c7c9d1fa86b6b8b65dd59565f7a500e37515fc3560d255e7f`,
pinned inside `scripts/730_deck_mode_spectrum.py`, which pins the note
and script bytes and the unique canonical payloads of Gates 727, 728
and 729, and the script bytes of Gate 396.

### 10.1 Registered sources

The monolith commits the boundary link and its abelianisation
-- `T^*/Q_8\cong\Z_3` -- the family module
`K\cong\chi_0\oplus\chi_1\oplus\chi_2`, and the certified harmonic
identity
`\dim V_n^{Q_8}=\sum_a\operatorname{mult}(\chi_a,V_n|_{T^*})`.
The committed KK scale is
`M_{\mathrm{KK}}=5.61\times10^{9}\,\mathrm{GeV}`, slaved through
`eq:MR-orb`'s
`\sim\; M_{\mathrm{KK}}\;\sim\; 10^{10}~\mathrm{GeV}`;
the scale ledger gives `=\sqrt{135}\,e^{-57/4}\Lambda` for the Wilson
threshold and `M_X=\sqrt{p(2q-p)}\Lambda=\sqrt{189}\Lambda` for the
trace threshold; the Pati--Salam coupling is
`\alpha_{\mathrm{PS}}\approx 1/25`.  Gate 729 supplies the assumptions
under repair (`A1 deck-charged PS gauge harmonics`) and the calibrated
heavy radiative size through its `13/4` equality.

### 10.2 The derived spectrum

The exact rational character computation on the committed \(T^*\)
construction gives: multiplicity integrality and the committed
identity for every \(n\le60\); the even-level rule (every odd level
carries no one-dimensional character); the conjugate-pair identity
\(S_1=S_2\) at every level; and the charged tower
\((4,1),(8,1),(10,1),(12,1),(14,1),(16,2),(18,1),(20,2),\dots\)  The
lowest charged level is \(n=4\) with multiplicity exactly \((1,1)\) --
**one complex conjugate pair, so Gate 729's single-spurion truncation
and its \(e^{\pm i\varphi}\) phase locking are both derived**, the
first correction suppressed by \(24/80=0.30\).  The lowest neutral
massive level is \(n=6\), so the charged mediator is the lightest
massive excitation of the tower (\(1/\sqrt2\) in mass).  All nine
generation pairs couple with group factor exactly 1 (spread ratio 1),
and the \(T^*\)-triplet counterfactual gives nine intertwiner entries
all equal to \(1/3\) on the diagonal pairs with trace 1: universality
is derived and branch-robust.

### 10.3 Scales, spurion, squeeze

\(L=14.4182\), \(\alpha_{\rm PS}/4\pi=3.1831\times10^{-3}\),
\(M_V=\sqrt{24}\,M_{\mathrm{KK}}=2.7483\times10^{10}\) GeV with the
declared curvature band \([2.244,3.173]\times10^{10}\).  Inverting
Gate 729's calibration gives \(|\Delta|/M_V^2\in[0.0595,0.1483]\),
strictly inside \((0,1)\): the spurion expansion is self-consistent
and its magnitude bounded.  The squeeze table reproduces at
\(M_R=M_V\) with all clearing counts exact and every median/minimum
inside 2% of the frozen two-decimal values (worst deviation 1.72%, the
\(\sigma_v=-1\), \(r=1.5\) low-band minimum -- a rounding artefact of
the frozen display, the computation itself being deterministic).  Only
\((\sigma_v,r)=(+1,2)\) and \((+1,3)\) clear at every phase.

### 10.4 Verdict

All fifteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT G -- GEOMETRY DERIVED, WINDOW SQUEEZED: THE DECK-MODE SPECTRUM IS DERIVED FROM THE COMMITTED COVER GEOMETRY AND DISCHARGES GATE 729'S STRUCTURAL ASSUMPTIONS: THE DECK-CHARGED TOWER IS THE EVEN SUB-TOWER, CHARGED MODES COME IN CONJUGATE PAIRS SO THE PHASE LOCKING IS FORCED, THE LOWEST CHARGED LEVEL CARRIES EXACTLY ONE COMPLEX PAIR SO THE SINGLE-SPURION TRUNCATION IS DERIVED WITH ITS CORRECTION SUPPRESSED BY 0.30, THE LEVEL TABLE IS SPIN-INDEPENDENT, AND THE COUPLINGS ARE EXACTLY GENERATION-UNIVERSAL ON BOTH COMMITTED BRANCHES BECAUSE THE FAMILY BUNDLES ARE FLAT; THE MEDIATOR IS THE LIGHTEST MASSIVE MODE OF THE WHOLE TOWER AT SQRT(24) TIMES THE COMMITTED KK SCALE, WHICH BOUNDS THE SPURION AT 6--15 PERCENT OF ITS MASS SQUARED (PERTURBATIVE, SO GATE 729'S EXPANSION IS SELF-CONSISTENT) AND CAPS THE PSEUDO-DIRAC PAIR MASS FROM ABOVE FOR THE FIRST TIME: THE BARYON CHAIN SURVIVES ONLY AT THE TOP OF ITS MASS RANGE, WITH THE ORBIFOLD O(1) COEFFICIENT NEAR 5, AND NOW ADDITIONALLY REQUIRES R >~ 2 WITH SIGMA_V = +1 PREFERRED.**

The registered canonical payload:

```json
{"A1_discharged":true,"A2_discharged":true,"S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"Trh_claimed":false,"branch_bit_claimed":false,"charged_tower":"(n, mult) = (4,1), (8,1), (10,1), (12,1), (14,1), (16,2), (18,1), (20,2), ... on the even sub-tower","conjugate_pair_identity":"mult(chi_1, V_n) = mult(chi_2, V_n) for every n <= 60 as an exact rational identity: charged modes always come in complex conjugate pairs, so Gate 729's A2 phase locking (e^{+i phi} on deficit-2, e^{-i phi} on deficit-1) is forced by the spectrum, not assumed","conservative_corner":"Gate 729's fully conservative crossing M_* = 2.92e10 GeV sits 1.062x above the central cap and inside the declared curvature band [2.244, 3.173]e10: the conservative corner is closed-to-marginal, so the surviving region is central-scheme-or-better","deck_charge_identification":"the deck charge is the abelianisation character of T*/Q_8 = Z_3, so the charged-mode content is an exact character computation on the 24 unit quaternions (Gate 396's committed construction, re-derived in exact rationals)","declared_readings":"R1 M_KK = 1/R_3 (inverse curvature radius, not a mode eigenvalue); R2 left-translation deck action; R3 scalar level-to-mass with the declared curvature band |c| <= 8; R4 L = ln(M_X/M_R) on the committed ledger; R5 the effective-operator ordering M_X > M_V >= M_R","eft_squeeze":"effective-operator validity requires M_R <= M_V, a cap Gate 729 could not impose; at M_R = M_V the 24-point phi-grid gives central-scheme median/min and clearing counts (sigma_v, r): (+1, 1.5) 1.40/0.67 12/24; (+1, 2) 2.44/1.17 24/24; (+1, 3) 3.91/1.88 24/24; (-1, 1.5) 0.86/0.41 0/24; (-1, 2) 1.43/0.68 12/24; (-1, 3) 1.89/0.93 12/24 -- the low scheme edge is exactly half of each","eta_B_predicted":false,"even_level_rule":"no odd SU(2) level carries any one-dimensional T* character (the centre -1 in Q_8 acts as (-1)^n): the entire deck-charge-carrying tower is the even sub-tower, verified exactly for n <= 60","exit":"G","gate":730,"mediator_mass":"M_V^2 = lambda_4 = 24/R_3^2, i.e. M_V = sqrt(24) M_KK = 4.8990 M_KK = 2.7483e10 GeV at the committed M_KK = 5.61e9 GeV; the lowest neutral massive mode sits at lambda_6 = 48, so the charged mediator is the LIGHTEST massive excitation of the whole tower (lighter by exactly sqrt(2) in mass)","monolith_edited":false,"new_requirement":"the derived spectrum adds a requirement Gate 729 did not have: r >~ 2 with sigma_v = +1 preferred (r = 1.5 fails at the low scheme edge for both signs); and the committed M_KK forces the pair mass to the top of its range, M_R ~ sqrt(24) M_KK, so the O(1) coefficient in eq:MR-orb's M_R ~ 1/R must be about 5 and cannot exceed sqrt(24)","new_row":"S48-DECKSPECTRUM [COND]","orbifold_O1_derived":false,"scope":"the deck-mode spectrum and overlaps of the committed cover geometry: the deck-charged harmonic tower, the generation-universality theorem, the mediator mass, the bounded spurion magnitude, and the effective-operator squeeze on the pair mass","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","single_spurion_derived":"the lowest charged level is n = 4 with multiplicity exactly (1,1) -- ONE complex conjugate pair: Gate 729's A2 single-spurion truncation is derived, with its first correction (the n = 8 pair) suppressed in mass-squared by 24/80 = 0.30","spin_independence":"the deck acts by left translation and the left-invariant frame is left-translation invariant, so the deck-charge content is carried entirely by the scalar function factor: the level table is common to scalar, vector and gauge-field towers, with the spectator degeneracy (n+1) factoring out of every charge sector","spurion_bounded":"with L = 57/4 + ln(189/135)/2 = 14.4182 and alpha_PS/4pi = 3.1831e-3, inverting Gate 729's calibrated rho_heavy band gives |Delta|/M_V^2 in [0.0595, 0.1483] (sqrt|Delta|/M_V in [0.244, 0.385]) -- a 6-15% perturbation, curvature-shift independent: Gate 729's spurion expansion is self-consistent and its magnitude is bounded, not free","successor":"the direct gauge-tower eigenvalue computation on S^3/T* (replacing R3's curvature band) together with the microscopic origin of |Delta|","universality_branch_robust":"on the T*-triplet counterfactual branch the chi_1 intertwiner inside tau* (x) tau has exactly nine nonzero entries, all of magnitude 1/3, supported on the diagonal generation pairs, trace 1: universality holds there too and does not depend on the character/triplet branch bit","universality_theorem":"Gate 729's A1 universality is DERIVED: the group factor of every allowed generation pair is exactly 1 (nine pairs, unique q = i - j, spread ratio 1), and because the family line bundles are flat the radial profile is common to all three generations, so the couplings are exactly generation-universal"}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `eccbb6e5db1e0d0c7c9d1fa86b6b8b65dd59565f7a500e37515fc3560d255e7f`;
- evaluation-proof SHA-256: `04ad4b3ca1317cc05516515855b2e7d9c715d9c6aa8b7a7dbe92c149c6d4417c`;
- script SHA-256: `fb34e6ce2e1d0e64178f0fcf0c12a8b07ef37a83533bb63171aa5e9600ba5dce`;
- payload SHA-256: `8cd088b6ce01fc2c4e39f44105687e290a9465b97f33b2a0ec06057e2feb1eb5`;
- common semantic ID: `sc730-8cd088b6ce01fc2c4e39`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT G -- GEOMETRY DERIVED, WINDOW SQUEEZED: THE DECK-MODE SPECTRUM IS DERIVED FROM THE COMMITTED COVER GEOMETRY AND DISCHARGES GATE 729'S STRUCTURAL ASSUMPTIONS: THE DECK-CHARGED TOWER IS THE EVEN SUB-TOWER, CHARGED MODES COME IN CONJUGATE PAIRS SO THE PHASE LOCKING IS FORCED, THE LOWEST CHARGED LEVEL CARRIES EXACTLY ONE COMPLEX PAIR SO THE SINGLE-SPURION TRUNCATION IS DERIVED WITH ITS CORRECTION SUPPRESSED BY 0.30, THE LEVEL TABLE IS SPIN-INDEPENDENT, AND THE COUPLINGS ARE EXACTLY GENERATION-UNIVERSAL ON BOTH COMMITTED BRANCHES BECAUSE THE FAMILY BUNDLES ARE FLAT; THE MEDIATOR IS THE LIGHTEST MASSIVE MODE OF THE WHOLE TOWER AT SQRT(24) TIMES THE COMMITTED KK SCALE, WHICH BOUNDS THE SPURION AT 6--15 PERCENT OF ITS MASS SQUARED (PERTURBATIVE, SO GATE 729'S EXPANSION IS SELF-CONSISTENT) AND CAPS THE PSEUDO-DIRAC PAIR MASS FROM ABOVE FOR THE FIRST TIME: THE BARYON CHAIN SURVIVES ONLY AT THE TOP OF ITS MASS RANGE, WITH THE ORBIFOLD O(1) COEFFICIENT NEAR 5, AND NOW ADDITIONALLY REQUIRES R >~ 2 WITH SIGMA_V = +1 PREFERRED**.
