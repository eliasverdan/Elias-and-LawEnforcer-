# GAUGE TOWER EIGENVALUE GATE (v94)

**Gate 731.  Programme bath application VIII: the exact gauge-tower
eigenvalues on \(S^3/T^*\) and the microscopic origin of the
Z3-breaking spurion -- the named successor of Gate 730.**

Registered 2026-08-26.  Evaluation script:
`scripts/731_gauge_tower_eigenvalues.py` (Pending Script 731).
Proposes row `S49-TOWEREXACT [COND]`.

---

## 1. Purpose

Gate 730 derived the deck-charged harmonic content of the cover and
discharged Gate 729's assumptions A1 and A2, leaving two named items:
**(i)** the direct gauge-tower eigenvalue computation, to replace
declared reading R3's curvature band \(M_V^2=(24+c)/R_3^2\),
\(|c|\le8\), by an exact number; and **(ii)** the microscopic origin
of the spurion magnitude \(|\Delta|\), which Gate 730 could only bound
by inverting the solar calibration.  This gate does both.

Item (i) is a finite Lie-theoretic computation: in the left-invariant
frame the gauge field on \(S^3=SU(2)\) splits into a 4D-vector tower
carrying scalar harmonics and two internal (4D-scalar) towers carried
by co-exact 1-forms, and the deck charge is carried by the left factor
in every case (Gate 730's F4).  Item (ii) turns out to be a structural
question rather than a numerical one, and answering it exposes a
tension between two committed readings of the Z3 that the programme
has been carrying since Gate 727.

## 2. Registered sources and frozen inputs

**Monolith** (needle-checked, never byte-pinned): the M_R selection
rule justified by **gauge invariance** -- needle
`Gauge invariance requires $c_i+c_j\equiv 0\pmod{3}$`; the radiative
claim `violate exact $\Z_3$ invariance` at order
`\alpha_{\mathrm{PS}}/(4\pi)\times\ln(M_{\mathrm{GUT}}/M_R)`; the
instanton alternative
`instanton effects distinguishing $\omega$ from~$\omega^2$` at
`e^{-S_{\mathrm{frac}}}\sim 10^{-4}`; the committed Wilson line
`W_4=\mathrm{diag}(\omega,\omega,\omega,1)`.

**Gate 730** (hash-pinned): the deck-charged level table
(\(n_{\min}=4\), multiplicities \((1,1)\), the even sub-tower), the
spin-independence theorem F4, the committed KK scale reading
\(M_{\mathrm{KK}}=1/R_3=5.61\times10^{9}\) GeV, the frozen mediator
mass `sqrt(24)` \(M_{\mathrm{KK}}\) with its band endpoint `2.244`,
and the inverted spurion band starting `0.0595`.  **Gates 728, 729**
(hash-pinned): the upstream chain and the \(\varepsilon\) machinery,
reused verbatim.

**Declared readings carried forward:** R1 (\(M_{\mathrm{KK}}=1/R_3\)),
R2 (left-translation deck action), R4 (\(L=\ln(M_X/M_R)\)), R5 (the
effective-operator ordering).  **R3 is retired by this gate.**  New
declared reading **R6**: the 4D mass-squared of a KK gauge mode is the
eigenvalue of the Hodge Laplacian of its internal profile (scalar
harmonic for the 4D-vector components, co-exact 1-form for the
internal components), in the bi-invariant normalisation fixed by the
scalar spectrum \(n(n+2)/R_3^2\).

## 3. Frozen claims

**F1 (the exact 1-form spectrum).**  In the left-invariant frame the
curl operator is \(*d = 2\,T\!\cdot\!S + 2\) with \(T\) the right
\(SU(2)\) generators (\(L_a=-2iT_a\), normalised by
\(-\sum_aL_a^2=4T^2=n(n+2)\)) and \(S\) the spin-1 acting on the frame
index.  On the sector of total right spin \(j_R\) inside
\(V_j\otimes V_1\) its eigenvalue is
\(j_R(j_R+1)-j(j+1)\), giving exactly three towers at level
\(n=2j\):

| sector | curl | Hodge \(\Delta\) | content |
|---|---|---|---|
| \(j_R=j+1\) | \(n+2\) | \((n+2)^2\) | co-exact 1-forms |
| \(j_R=j\) | \(0\) | \(n(n+2)\) | exact 1-forms (gauge/eaten) |
| \(j_R=j-1\) | \(-n\) | \(n^2\) | co-exact 1-forms |

Verified by explicit matrix construction of \(2T\!\cdot\!S+2\) for
every \(n\le8\): the distinct eigenvalues are exactly
\(\{-n,0,n+2\}\) (only \(\{0,n+2\}\) at \(n=1\) and \(\{n+2\}\) at
\(n=0\), where the \(j_R=j-1\) sector does not exist).

**F2 (R3 retired -- the curvature band collapses to a point).**  The
mediator of Gates 729/730 is the 4D-vector KK gauge boson, whose
internal profile is a scalar harmonic; its mass-squared is therefore
exactly \(n(n+2)/R_3^2\), i.e. **\(c=0\) exactly**.  Gate 730's F6
value is confirmed with no band:
\(M_V=\sqrt{24}\,M_{\mathrm{KK}}=2.7483\times10^{10}\) GeV.

**F3 (the true lightest deck-charged state).**  The \(j_R=j-1\)
internal tower puts a deck-charged 4D scalar at
\(M^2=n^2/R_3^2\), i.e. \(M=4M_{\mathrm{KK}}
=2.2440\times10^{10}\) GeV at \(n=4\) -- lighter than the gauge boson
by exactly \(4/\sqrt{24}=0.81650\), and coinciding **exactly** with
the lower endpoint of Gate 730's declared band.  The full \(n=4\)
charged multiplet is
\(\{M^2\}=\{16,24,36\}/R_3^2\).

**F4 (mediator identification).**  With the committed Wilson line the
physical gauge-mode multiplicity at level \(n\) is exactly
\(15m_0+6m_1\) per unit spectator degeneracy, where \((m_0,m_1)\) are
Gate 730's multiplicities: verified for every \(n\le20\).  The
adjoint characters are \(\chi_{\rm Ad}(W_4^c)=21,12,12\) for
\(c=0,1,2\).  **The deck-charged mediators are therefore exactly the
six leptoquark components of the broken \(SU(4)\)** (the \((3,\bar3)\)
pair carrying colour-centre charge), and at the lowest charged level
\(n=4\) there are exactly six of them; the deck-neutral sector carries
the full unbroken adjoint.

**F5 (perturbative-exactness theorem).**  Every vertex of the
KK-reduced theory is an integral over the base of a product of
sections of the flat family bundles; the base integral of a product of
deck characters \(\chi_{a_1}\cdots\chi_{a_k}\) is the \(T^*\)-average,
which equals \(1\) when \(\sum_ia_i\equiv0\pmod3\) and \(0\)
otherwise.  Exhaustive verification over all \(3^2+3^3+3^4+3^5+3^6
=1089\) vertices with \(k=2,\dots,6\) characters: **zero violations.**
Hence the deck-Z3 grading is conserved at every order in perturbation
theory, and **no exchange of deck-charged modes -- however massive,
however many loops -- can generate a deck-Z3-violating operator such
as \(\delta M_{\tau\tau}\) or \(\delta M_{\mu\mu}\).**

**F6 (the reading tension, quantified).**  The monolith justifies the
\(M_R\) texture by *gauge invariance* (`Gauge invariance requires
$c_i+c_j\equiv 0\pmod{3}$`) and, four paragraphs later, states that
radiative corrections `violate exact $\Z_3$ invariance`.  By F5 these
cannot both hold: if the Z3 is the exact (gauged, character) grading
that the texture proof and Gate 730's universality theorem use, loops
preserve it identically.  The two readings give:

- **Reading A (exact/gauged grading).**  The only committed breaking
  is the monolith's own alternative, `instanton effects
  distinguishing $\omega$ from~$\omega^2$` at
  \(e^{-S_{\rm frac}}\sim10^{-4}\).  Against
  \(\delta_{\rm sol}=1.2723\times10^{-2}\) this is short by a factor
  **127**, and against Gate 730's required
  \(|\Delta|/M_V^2\in[0.0595,0.1483]\) short by **595--1483**.  The
  solar lifting is then unexplained by committed content and the
  Gate 727--730 baryon chain has no source.
- **Reading B (instanton-hierarchy selection rule).**  "Forbidden"
  entries are suppressed rather than zero, loops populate them at
  \((\alpha_{\rm PS}/4\pi)L=4.5895\times10^{-2}\), which exceeds
  \(\delta_{\rm sol}\) by **3.61** and reproduces Gates 727--730
  exactly.

**The baryon chain is therefore conditional on Reading B, and Gate
730's universality theorem is stated under Reading A.**  Both survive
only because universality constrains the *magnitudes of allowed*
couplings while the breaking concerns *forbidden* ones -- but the
Z3's status must be declared once, and the monolith currently declares
it both ways.  This is registered as the gate's principal author item.

**F7 (the tightened squeeze).**  \(\varepsilon\) is linear in the pair
mass, so the caps of F2 and F3 give two squeeze tables from Gate 730's
values.  At the gauge-boson cap the Gate 730 table stands unchanged
(\((\sigma_v,r)=(+1,2)\) and \((+1,3)\) clear at every phase).  At the
absolute cap \(M_R\le4M_{\mathrm{KK}}\) every entry scales by
\(0.81650\), giving central-scheme median/min:

| \(\sigma_v\), \(r\) | med / min | all-phase? |
|---|---|---|
| \(+1\), 1.5 | 1.147 / 0.549 | no |
| \(+1\), 2.0 | 1.991 / 0.954 | no |
| \(+1\), 3.0 | 3.189 / 1.538 | **yes** |
| \(-1\), 1.5 | 0.699 / 0.337 | no |
| \(-1\), 2.0 | 1.166 / 0.556 | no |
| \(-1\), 3.0 | 1.542 / 0.759 | no |

**If the internal-component tower enters the effective-operator
ordering, the chain's asymmetry requirement tightens from Gate 730's
\(r\gtrsim2\) to \(r\gtrsim3\), and only \(\sigma_v=+1\) survives at
every phase.**  The \((+1,2)\) row misses by 4.6% at its worst phase,
so the tightening is genuine but marginal.

## 4. Construction

Stdlib only.  The spin-\(j\) generators are built explicitly and the
curl operator \(2T\!\cdot\!S+2\) is diagonalised by complex Jacobi on
\(V_j\otimes V_1\) for every \(n\le8\); the closed form
\(j_R(j_R+1)-j(j+1)\) is checked against it.  Gate 730's exact
rational multiplicity machinery is re-derived (24 unit quaternions,
coset labels, Chebyshev characters).  The Wilson-twisted multiplicity
uses \(\chi_{15}(U)=|\operatorname{tr}U|^2-1\) at
\(U=W_4^{c}\) plus the untwisted \(SU(2)_{L,R}\) adjoints.  The
grading closure is an exhaustive loop over all character tuples with
\(k=2,\dots,6\).  The squeeze table calls Gate 729's certificate
functions verbatim at \(M=4M_{\mathrm{KK}}\).

## 5. Checks

Fifteen computed/static checks:

- **C01** Collision freedom: one Gate-731 note, one 731 script, no
  stray witness file.
- **C02** Unique evaluation markers, frozen registration prefix,
  sealed evaluation proof.
- **C03** Frozen dependency bytes and unique canonical payloads for
  Gates 728, 729 and 730.
- **C04** Needles: the monolith's gauge-invariance justification, the
  radiative claim, the instanton alternative, \(e^{-S_{\rm frac}}\),
  the Wilson line; Gate 730's frozen values.
- **C05** Curl spectrum: explicit diagonalisation of
  \(2T\!\cdot\!S+2\) on \(V_j\otimes V_1\) reproduces
  \(\{-n,0,n+2\}\) to \(10^{-8}\) for every \(n\le8\) (with the
  \(n\le1\) sectors correctly absent), and the closed form
  \(j_R(j_R+1)-j(j+1)\) holds identically for \(n\le39\).
- **C06** Tower assignment: the \(j_R=j\) sector has curl 0 (exact
  forms) and Hodge eigenvalue \(n(n+2)\) matching the scalar tower;
  the two co-exact towers give \((n+2)^2\) and \(n^2\).
- **C07** R3 retirement (F2): the gauge-boson eigenvalue at the lowest
  charged level is exactly 24, so \(c=0\); \(M_V=2.7483\times10^{10}\)
  GeV within 0.1% of Gate 730's frozen value.
- **C08** Lightest charged state (F3): \(M=4M_{\mathrm{KK}}
  =2.2440\times10^{10}\) GeV within 0.1%, ratio \(0.81650\) within
  \(10^{-5}\), and equal to Gate 730's band lower endpoint within
  0.1%; the \(n=4\) charged multiplet is \(\{16,24,36\}\).
- **C09** Wilson characters: \(\chi_{\rm Ad}(W_4^c)=21,12,12\) exactly
  for \(c=0,1,2\), and \(\det W_4=1\).
- **C10** Mediator identification (F4): the physical multiplicity
  equals \(15m_0+6m_1\) for every \(n\le20\) to \(10^{-9}\); the
  charged multiplicity at \(n=4\) is exactly 6.
- **C11** Grading closure (F5): all 1089 vertices with \(k=2,\dots,6\)
  give exactly \(\delta(\sum a\equiv0)\) to \(10^{-9}\); zero
  violations.
- **C12** Reading arithmetic (F6): \(\delta_{\rm sol}/e^{-S_{\rm
  frac}}=127.2\) within 1%; \(0.0595/10^{-4}=595\) and
  \(0.1483/10^{-4}=1483\) within 1%;
  \((\alpha_{\rm PS}/4\pi)L=4.5895\times10^{-2}\) within 0.1% and
  \(3.61\times\delta_{\rm sol}\) within 1%; Reading A fails and
  Reading B succeeds against \(\delta_{\rm sol}\).
- **C13** Tightened squeeze (F7): the six median/min pairs at
  \(M=4M_{\mathrm{KK}}\) within 2% of the frozen values; exactly one
  row (\(\sigma_v=+1\), \(r=3\)) clears at every phase; the
  \((+1,2)\) row misses by \(4.6\%\pm1\%\) at its worst phase.
- **C14** Scope, attribution and exit logic: no \(\eta_B\)
  prediction, no branch-bit claim, no monolith edit, the Z3 reading
  registered as an author item rather than decided; no unattributed
  `S49-TOWEREXACT` propagation in canon/ or ledger/; exit derived from
  evidence with all four branches reachable; unique doc payload;
  mutations and duplicate JSON keys rejected.
- **C15** Exact certificate tail, advertised totals, and EOF.

Six sourced/written assertions:

- **S01** Monolith gauge-invariance justification: needle
  `Gauge invariance requires $c_i+c_j\equiv 0\pmod{3}$`.
- **S02** Monolith radiative claim: needle
  `violate exact $\Z_3$ invariance`.
- **S03** Monolith instanton alternative: needle
  `instanton effects distinguishing $\omega$ from~$\omega^2$`.
- **S04** Monolith instanton size: needle
  `e^{-S_{\mathrm{frac}}}\sim 10^{-4}`.
- **S05** Monolith Wilson line: needle
  `W_4=\mathrm{diag}(\omega,\omega,\omega,1)`.
- **S06** Gate 730 frozen values quoted: needles `sqrt(24)`, `2.244`
  and `0.0595`.

## 6. Exit taxonomy

- **EXIT T -- TOWER EXACT, READING FORCED** (all checks pass; F1--F7
  hold): THE GAUGE TOWER ON THE COVER IS COMPUTED EXACTLY -- THREE
  TOWERS WITH HODGE EIGENVALUES N(N+2), (N+2)^2 AND N^2, THE DECK
  CHARGE CARRIED BY THE LEFT FACTOR IN EVERY CASE -- SO GATE 730'S
  CURVATURE BAND IS RETIRED WITH C = 0 EXACTLY AND THE MEDIATOR MASS
  IS SQRT(24) TIMES THE KK SCALE WITH NO RESIDUAL FREEDOM; THE TRUE
  LIGHTEST DECK-CHARGED STATE IS AN INTERNAL-COMPONENT SCALAR AT FOUR
  TIMES THE KK SCALE, EXACTLY THE OLD BAND ENDPOINT, WHICH TIGHTENS
  THE ASYMMETRY REQUIREMENT FROM R >~ 2 TO R >~ 3; THE DECK-CHARGED
  MEDIATORS ARE IDENTIFIED AS THE SIX LEPTOQUARK COMPONENTS OF THE
  BROKEN SU(4) THROUGH THE EXACT MULTIPLICITY 15 M0 + 6 M1; AND THE
  PERTURBATIVE-EXACTNESS THEOREM SHOWS THAT NO EXCHANGE OF
  DECK-CHARGED MODES CAN EVER VIOLATE THE DECK-Z3 GRADING, SO THE
  MONOLITH'S GAUGE-INVARIANCE JUSTIFICATION AND ITS RADIATIVE
  VIOLATION CLAIM CANNOT BOTH HOLD: UNDER THE EXACT READING THE ONLY
  COMMITTED BREAKING IS THE INSTANTON CHANNEL, SHORT OF THE SOLAR
  SPLITTING BY A FACTOR 127 AND OF THE REQUIRED SPURION BY 595 TO
  1483, WHILE UNDER THE SELECTION-RULE READING THE RADIATIVE CHANNEL
  EXCEEDS THE SOLAR SPLITTING BY 3.61 AND REPRODUCES GATES 727--730:
  THE BARYON CHAIN IS CONDITIONAL ON THE SELECTION-RULE READING, WHICH
  THE AUTHOR MUST NOW DECLARE ONCE.
- **EXIT A -- BOTH READINGS VIABLE**: the committed instanton size
  covers \(\delta_{\rm sol}\) (would require
  \(e^{-S_{\rm frac}}\gtrsim1.3\times10^{-2}\)).
- **EXIT D -- CHAIN DEAD**: neither reading supplies
  \(\delta_{\rm sol}\).
- **EXIT M -- MACHINERY OR INTEGRITY FAILURE**: the curl spectrum,
  the tower assignment, the Wilson characters, the grading closure, or
  a dependency/scope/protocol check fails.

## 7. Dependencies

Hash-pinned inside the evaluation script: Gate 728 note
(`b07e44041943f19c0b326f72ee2403b251a06f6d3d9919001f5e90fd78a90795`),
script
(`8e260528f04eace4d4d4af86954634437bff31dd7af5ce7e22a9e7ecaf31ce47`),
payload
(`206bf2d572446de22245d9522e766cd8755426d9a53285d0eaf5bf31e4dfe689`);
Gate 729 note
(`e531ddf248467f7abd89c7f1f1fd06e22a306627e1c7a292268abda5f3805b85`),
script
(`b9e7310f8e8301e8cf2a1ceff340e1ce70c953d9d7397083f5ae1cbd5c3d1aec`);
Gate 730 note
(`1ed72c737ecc4ab7917e6ae80a27eb9432008354db3728548b178b82a680d11e`),
script
(`fb34e6ce2e1d0e64178f0fcf0c12a8b07ef37a83533bb63171aa5e9600ba5dce`).
The Gate 729 and Gate 730 canonical payloads are re-read from their
notes at run time and pinned by their common IDs
`sc729-bcabb5bc18db9dc7ac61` and `sc730-8cd088b6ce01fc2c4e39`.

The monolith is needle-checked, never byte-pinned.  No \(\eta_B\)
prediction; the Z3 reading is registered, not decided; no claim on the
K3/ADE branch bit.

## 8. Protocol

Registration frozen before execution; the evaluation script pins the
registration prefix (everything before the evaluation-record heading
appended at closure), recomputes every frozen number from scratch
(stdlib Python only), and emits the canonical JSON payload and
certificate record.  Common semantic ID: `sc731-` + payload sha[:20].
Any failed check forces the honest exit.  This gate does not edit the
monolith; author-facing items are registered in Section 9.

## 9. Author items (registered, not applied)

**Principal item.**  The Z3's status must be declared once.  The
texture proof's `Gauge invariance requires $c_i+c_j\equiv 0\pmod{3}$`
and the splitting mechanism's `violate exact $\Z_3$ invariance` are
incompatible by F5.  If the Z3 is gauged/exact, the radiative sentence
must be withdrawn and the solar lifting re-sourced (the committed
instanton channel is 127 times too small); if it is an
instanton-hierarchy selection rule, the texture proof's appeal to
gauge invariance must be softened to a suppression statement, and
Gates 727--730 stand as written.  The programme's baryon chain
currently assumes the second.

**Secondary items.**  The exact tower table (F1), the retirement of
the curvature band (F2), the leptoquark identification of the
mediators through \(15m_0+6m_1\) (F4), and the internal-component
state at \(4M_{\mathrm{KK}}\) with its tightened asymmetry
requirement (F3, F7) are paper-grade statements for the deck/Wilson
and leptogenesis sections.  The successor, should Reading B be
declared, is the coefficient of the instanton-hierarchy suppression
for the forbidden \(M_R\) entries -- the object that Reading B makes
finite and Reading A makes zero.

## 10. Evaluation record

Registration frozen 2026-08-26; no frozen claim required correction
against the first run (one script-level bug was fixed before sealing:
the C05 expectation set wrongly asserted a \(j_R=j\) sector at
\(n=0\), where \(V_0\otimes V_1=V_1\) has only \(j_R=j+1\) -- the
registration text already stated the correct exclusions).  The
registration prefix has SHA-256
`7d288fdda85d1a582b04f6203d9e4dcd94294f29a670990517ea717a93bf71e3`,
pinned inside `scripts/731_gauge_tower_eigenvalues.py`, which pins the
note and script bytes of Gates 728, 729 and 730 and their canonical
payloads (Gates 729 and 730 by common ID).

### 10.1 Registered sources

The monolith justifies the \(M_R\) texture by gauge invariance --
`Gauge invariance requires $c_i+c_j\equiv 0\pmod{3}$` -- and states
that radiative corrections `violate exact $\Z_3$ invariance`; its
alternative breaking channel is
`instanton effects distinguishing $\omega$ from~$\omega^2$` at
`e^{-S_{\mathrm{frac}}}\sim 10^{-4}`, and the committed Wilson line is
`W_4=\mathrm{diag}(\omega,\omega,\omega,1)`.  Gate 730 supplies the
deck-charged level table and the frozen values `sqrt(24)`, `2.244`
and `0.0595`.

### 10.2 The exact tower

Explicit diagonalisation of \(2T\!\cdot\!S+2\) on \(V_j\otimes V_1\)
reproduces \(\{-n,0,n+2\}\) for every \(n\le8\) (with the \(j_R=j\)
and \(j_R=j-1\) sectors correctly absent at \(n=0\) and \(n\le1\)),
and the closed form \(j_R(j_R+1)-j(j+1)\) holds identically for
\(n\le39\).  The gauge-boson channel is therefore exactly
\(n(n+2)/R_3^2\): **\(c=0\) exactly, and Gate 730's declared curvature
band collapses to the point \(M_V=2.7483\times10^{10}\) GeV.**  The
\(j_R=j-1\) internal tower puts a deck-charged scalar at
\(4M_{\mathrm{KK}}=2.2440\times10^{10}\) GeV -- ratio 0.81650, exactly
the old band endpoint -- with the \(n=4\) charged multiplet
\(\{16,24,36\}\).  The Wilson characters are \(21,12,12\) and the
physical multiplicity is exactly \(15m_0+6m_1\) for every \(n\le20\),
with exactly six charged states at \(n=4\): the mediators are the
leptoquark components of the broken \(SU(4)\).

### 10.3 The exactness theorem and the reading tension

All 1089 vertices with \(k=2,\dots,6\) deck characters give exactly
\(\delta(\sum a\equiv0)\): zero violations.  Perturbative exchange
cannot violate the deck-Z3 grading at any order.  The two committed
readings then separate sharply: the instanton channel is
\(127.2\times\) below \(\delta_{\rm sol}=1.2723\times10^{-2}\) and
\(595\)--\(1483\times\) below Gate 730's required spurion, while the
radiative channel at \((\alpha_{\rm PS}/4\pi)L=4.5895\times10^{-2}\)
is \(3.61\times\) above \(\delta_{\rm sol}\).  The tightened squeeze
at \(M_R=4M_{\mathrm{KK}}\) reproduces the six frozen median/min pairs
within 2%, with exactly one row (\(\sigma_v=+1\), \(r=3\)) clearing at
every phase and the \((+1,2)\) row missing by 4.6%.

### 10.4 Verdict

All fifteen computed/static checks and six sourced/written assertions
pass.  The evidence state selects

> **EXIT T -- TOWER EXACT, READING FORCED: THE GAUGE TOWER ON THE COVER IS COMPUTED EXACTLY -- THREE TOWERS WITH HODGE EIGENVALUES N(N+2), (N+2)^2 AND N^2, THE DECK CHARGE CARRIED BY THE LEFT FACTOR IN EVERY CASE -- SO GATE 730'S CURVATURE BAND IS RETIRED WITH C = 0 EXACTLY AND THE MEDIATOR MASS IS SQRT(24) TIMES THE KK SCALE WITH NO RESIDUAL FREEDOM; THE TRUE LIGHTEST DECK-CHARGED STATE IS AN INTERNAL-COMPONENT SCALAR AT FOUR TIMES THE KK SCALE, EXACTLY THE OLD BAND ENDPOINT, WHICH TIGHTENS THE ASYMMETRY REQUIREMENT FROM R >~ 2 TO R >~ 3; THE DECK-CHARGED MEDIATORS ARE IDENTIFIED AS THE SIX LEPTOQUARK COMPONENTS OF THE BROKEN SU(4) THROUGH THE EXACT MULTIPLICITY 15 M0 + 6 M1; AND THE PERTURBATIVE-EXACTNESS THEOREM SHOWS THAT NO EXCHANGE OF DECK-CHARGED MODES CAN EVER VIOLATE THE DECK-Z3 GRADING, SO THE MONOLITH'S GAUGE-INVARIANCE JUSTIFICATION AND ITS RADIATIVE VIOLATION CLAIM CANNOT BOTH HOLD: UNDER THE EXACT READING THE ONLY COMMITTED BREAKING IS THE INSTANTON CHANNEL, SHORT OF THE SOLAR SPLITTING BY A FACTOR 127 AND OF THE REQUIRED SPURION BY 595 TO 1483, WHILE UNDER THE SELECTION-RULE READING THE RADIATIVE CHANNEL EXCEEDS THE SOLAR SPLITTING BY 3.61 AND REPRODUCES GATES 727--730: THE BARYON CHAIN IS CONDITIONAL ON THE SELECTION-RULE READING, WHICH THE AUTHOR MUST NOW DECLARE ONCE.**

The registered canonical payload:

```json
{"R3_retired":"the mediator of Gates 729/730 is the 4D-vector KK gauge boson whose internal profile is a scalar harmonic, so its mass-squared is exactly n(n+2)/R_3^2: the curvature shift is c = 0 EXACTLY and Gate 730's declared band collapses to the point M_V = sqrt(24) M_KK = 2.7483e10 GeV","S18_RESLINE_closed":false,"S23_RESMEAS_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"Z3_status_decided":false,"branch_bit_claimed":false,"chain_conditionality":"the baryon chain is conditional on Reading B while Gate 730's universality theorem is stated under Reading A; both survive only because universality constrains the magnitudes of ALLOWED couplings while the breaking concerns FORBIDDEN ones -- the Z3's status must be declared once, and the monolith currently declares it both ways","declared_readings":"R1, R2, R4, R5 carried forward from Gate 730; R3 is RETIRED by this gate; new R6 fixes the 4D mass-squared of a KK gauge mode as the Hodge eigenvalue of its internal profile in the bi-invariant normalisation","eta_B_predicted":false,"exactness_theorem":"every geometric vertex is a base integral of a product of deck characters, whose T*-average is delta(sum a = 0 mod 3) with value exactly 1; exhaustive over all 1089 vertices with k = 2..6 characters, zero violations: the deck-Z3 grading is conserved at EVERY order in perturbation theory, so no exchange of deck-charged modes can generate delta M_tautau or delta M_mumu","exit":"T","gate":731,"lightest_charged_state":"the j_R = j-1 internal tower puts a deck-charged 4D scalar at M = 4 M_KK = 2.2440e10 GeV, lighter than the gauge boson by exactly 4/sqrt(24) = 0.81650 and coinciding with the lower endpoint of Gate 730's declared band; the n = 4 charged multiplet is {16, 24, 36}/R_3^2","mediator_identification":"with the committed Wilson line chi_Ad(W_4^c) = 21, 12, 12 and the physical multiplicity is exactly 15 m0 + 6 m1 per unit spectator degeneracy (verified n <= 20): the deck-charged mediators are precisely the six leptoquark components of the broken SU(4), and at n = 4 there are exactly six of them","monolith_edited":false,"new_requirement":"if the internal-component tower enters the effective-operator ordering, the chain's asymmetry requirement tightens from Gate 730's r >~ 2 to r >~ 3 and only sigma_v = +1 survives at every phase; the (+1, 2) row misses by 4.6% at its worst phase, so the tightening is genuine but marginal","new_row":"S49-TOWEREXACT [COND]","one_form_spectrum":"in the left-invariant frame the curl is 2 T.S + 2 with eigenvalue j_R(j_R+1) - j(j+1) on V_j (x) V_1: three towers at level n = 2j -- j_R = j+1 gives curl n+2 and Hodge (n+2)^2 (co-exact), j_R = j gives curl 0 and Hodge n(n+2) (exact forms), j_R = j-1 gives curl -n and Hodge n^2 (co-exact); verified by explicit diagonalisation for n <= 8","reading_A":"exact/gauged grading: the only committed breaking is the instanton channel at e^-S_frac ~ 1e-4, which is 127x below delta_sol = 1.2723e-2 and 595-1483x below Gate 730's required |Delta|/M_V^2 -- the solar lifting would be unexplained by committed content and the Gate 727-730 chain would have no source","reading_B":"instanton-hierarchy selection rule: forbidden entries are suppressed rather than zero and loops populate them at (alpha_PS/4pi) L = 4.5895e-2, which exceeds delta_sol by 3.61 and reproduces Gates 727-730 exactly","reading_tension":"the monolith justifies the M_R texture by GAUGE INVARIANCE and four paragraphs later says radiative corrections VIOLATE EXACT Z3 INVARIANCE; by the exactness theorem these cannot both hold","scope":"the exact gauge-tower eigenvalues on S^3/T* and the microscopic origin of the Z3-breaking spurion: the three 1-form towers, the retirement of Gate 730's curvature band, the lightest deck-charged state, the leptoquark mediator identification, the perturbative-exactness theorem, and the quantified tension between the monolith's two readings of the Z3","selected_vacuum":"K_Delta=(SU(4)xSU(2)_LxSU(2)_R)/Z_2 with W_604","successor":"should Reading B be declared, the coefficient of the instanton-hierarchy suppression for the forbidden M_R entries -- the object Reading B makes finite and Reading A makes zero","tightened_squeeze":"eps is linear in the pair mass, so at the absolute cap M_R <= 4 M_KK every Gate 730 entry scales by 0.81650: central-scheme median/min become (+1, 1.5) 1.147/0.549; (+1, 2) 1.991/0.954; (+1, 3) 3.189/1.538; (-1, 1.5) 0.699/0.337; (-1, 2) 1.166/0.556; (-1, 3) 1.542/0.759 -- only (+1, 3) clears at every phase"}
```

### 10.8 Certificate record

- registration-prefix SHA-256: `7d288fdda85d1a582b04f6203d9e4dcd94294f29a670990517ea717a93bf71e3`;
- evaluation-proof SHA-256: `ef4019891c06ccdf640bd3a8ef3fd6e882557b7581d5d9476147b1650812c287`;
- script SHA-256: `7f4116f19ac7d4c5b40a22d75901e5a8c87a125d5b02b2b83dd7109d62fd0743`;
- payload SHA-256: `4c21116bb8305f403d7d4ded2b48da9ad67f53def47907a54422ddf15edc0561`;
- common semantic ID: `sc731-4c21116bb8305f403d7d`;
- certificate totals: **15/15 computed/static + 6/6 sourced/written assertions**;
- final registered verdict:
  **EXIT T -- TOWER EXACT, READING FORCED: THE GAUGE TOWER ON THE COVER IS COMPUTED EXACTLY -- THREE TOWERS WITH HODGE EIGENVALUES N(N+2), (N+2)^2 AND N^2, THE DECK CHARGE CARRIED BY THE LEFT FACTOR IN EVERY CASE -- SO GATE 730'S CURVATURE BAND IS RETIRED WITH C = 0 EXACTLY AND THE MEDIATOR MASS IS SQRT(24) TIMES THE KK SCALE WITH NO RESIDUAL FREEDOM; THE TRUE LIGHTEST DECK-CHARGED STATE IS AN INTERNAL-COMPONENT SCALAR AT FOUR TIMES THE KK SCALE, EXACTLY THE OLD BAND ENDPOINT, WHICH TIGHTENS THE ASYMMETRY REQUIREMENT FROM R >~ 2 TO R >~ 3; THE DECK-CHARGED MEDIATORS ARE IDENTIFIED AS THE SIX LEPTOQUARK COMPONENTS OF THE BROKEN SU(4) THROUGH THE EXACT MULTIPLICITY 15 M0 + 6 M1; AND THE PERTURBATIVE-EXACTNESS THEOREM SHOWS THAT NO EXCHANGE OF DECK-CHARGED MODES CAN EVER VIOLATE THE DECK-Z3 GRADING, SO THE MONOLITH'S GAUGE-INVARIANCE JUSTIFICATION AND ITS RADIATIVE VIOLATION CLAIM CANNOT BOTH HOLD: UNDER THE EXACT READING THE ONLY COMMITTED BREAKING IS THE INSTANTON CHANNEL, SHORT OF THE SOLAR SPLITTING BY A FACTOR 127 AND OF THE REQUIRED SPURION BY 595 TO 1483, WHILE UNDER THE SELECTION-RULE READING THE RADIATIVE CHANNEL EXCEEDS THE SOLAR SPLITTING BY 3.61 AND REPRODUCES GATES 727--730: THE BARYON CHAIN IS CONDITIONAL ON THE SELECTION-RULE READING, WHICH THE AUTHOR MUST NOW DECLARE ONCE**.
