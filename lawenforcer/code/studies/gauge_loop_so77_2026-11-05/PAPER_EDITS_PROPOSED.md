# Proposed edits to crux_paper/crux.tex after the gauge-loop and Spin(7,7) tests (6 Nov 2026)

**Status: APPLIED on 6 Nov 2026.** The author wrote: "Yes, draft it and make the earlier proposed changes too if
applicable". Tiers A and B were applied as written below, with these additions:
- a sentence in Remark sign:neutral on Workstreams 5 and 6;
- a tests-table row "W5, W6";
- W4/W6 clauses in the SO77/N row and the third H8 row;
- a new Remark led:rem:kinds, "Inputs, premises and data", in the ledger section.

The diff is `crux_paper/working/apply_gauge_loop_so77_edits_2026-11-06.diff`. The rebuild is clean: 82 pp, no
warnings. The referee read is in `crux_paper/working/referee_gauge_loop_so77_edits_2026-11-06.txt`. Not committed.

**Referee read and fixes (6 Nov).** The referee read raised 3 must-fix and 12 should-fix items, plus minors. All must-fix
and should-fix items were applied (diff: `crux_paper/working/apply_referee_fixes_2026-11-06.diff`).
- The Spin(7,7) sentence had used W6's point S3, which W4's correction withdraws, and an old factor of three. It now
  gives the most favourable point: about 3×10¹⁵ GeV, or 4×10¹⁵ on the soft criterion, against a class-N window edge of
  6.5–7.9×10¹⁵ GeV, "at least 1.5 times higher" (W5C M1; REPORT §11).
- The ledger remark had said the gauge loops give the wrong doublet sign. They do not split the doublets; the wrong sign
  comes from the Majorana–Dirac Yukawa box (W1 R9).
- Four unedited sentences that the new remark contradicted are rescoped: the introduction's "Sign" topic sentence, the
  §sign roadmap, §10.7's opening and its "Apart from the loop tilts", and §15.2's (a).
- The remaining items:
  - scope (the grid's lowest Λ_b; Majorana couplings ≥ 0.4; the 52 non-perturbative points; the log-level reading
    clause; the sextet not run);
  - Li's sign is the whole bit on the decuplet, from the proof of Proposition prop:dressing;
  - the verdict words quoted in the tests rows; Test N renamed SO77-N, against the null-direction space N; W5C listed;
  - the H13 door; open problem 2; the source-table rows;
  - the Gildener–Weinberg reference, checked against INSPIRE.
- The record's door list (`../dynamics_blueprint_2026-10/NOTE.md` §3.1) has a 6 Nov update for H8 and H13, so the
  paper's "doors as they stand on 6 November" matches it.
- The abstract was then shortened to 1,915 characters, under arXiv's 1,920. Its fourth branch now reads "...or pick it
  only when it is put in by hand or without a controlled right-handed scale".
- Skipped: m16, moving the remark out of §10.6 (the author's call); m17, the pre-existing long-table glue messages,
  which are noted in the README.
- Rebuild: 83 pp, clean. Not committed.

Originally: not applied. The paper is the author's; these were proposals for the author to accept, change or reject. Line numbers
refer to crux.tex as committed in a99c0d2. Every claim below is in REPORT.md and below the markers of
working/W1_PROTOCOL.txt and working/W2_PROTOCOL.txt, refereed (working/referee_w1.txt, working/referee_p0_w2.txt).

## Why the paper is affected

Workstream 1 found a dynamics that picks the vacuum direction without a ghost and without a declared sign: one-loop
gauge running from a quartic that is zero or shape-neutral at Λ_b, on the decuplet-only carrier. It selects D5 at all
1296 grid points, in either reading (the cutoff's Λ² terms are norms on each irreducible multiplet, Schur). It gives no
vacuum at a tuned m_R, and its radiative (Gildener–Weinberg) vacuum reaches the m_R band only at Λ_b = 10¹⁶ GeV with
λ_N ≈ 0.6–1, near the Landau pole and above tree unitarity: a formal one-loop pass with no robust content.

Four statements of the paper are now incomplete as worded:
- the abstract's three branches ("cannot see it, see it and prefer another vacuum, or pick it only when it is put in
  by hand");
- the introduction's "in neither reading do the loops make one heavy state preferable to several";
- §sign's "Without a ghost or a declared sign, no dynamics tested sets both signs of the bit";
- §rigid's "with one exception" and "the only structure tested that gives the right sign without a ghost".

Each was true of the record up to 4 Nov. The fixes below scope them and add the new case. Tier A is the minimum (record
the tests); tier B keeps the paper's summary claims accurate. Tier B without tier A is not possible, because B cites the
new remark.

## Tier A: record the two tests

**A1. New remark in §sign, after the bidoublet paragraph (insert after l.2691, before `\subsection{What the sign results say}`).**

```latex
\begin{remark}[Gauge loops from a shape-neutral start]\label{sign:neutral}
Drop the spectral boundary condition. At a scale \(\Lambda_b\) take the quartic couplings zero, or a multiple
\(\lambda_N\) of the squared total norm of the scalars, which does not depend on the shape of the mass. Take complex
\((\mathbf{10},\mathbf1,\mathbf3)\), \((\mathbf{10},\mathbf3,\mathbf1)\) and \((\mathbf1,\mathbf2,\mathbf2)\), exact parity
and three families. One-loop running then makes D5, or its parity image, the minimum of the quartic on the unit sphere
at every point of a frozen grid of 1296 boundary conditions with \(10^{16}\)~GeV \(\le\Lambda_b\le\) the reduced Planck
mass, with no tachyon~\cite{Record}. On this carrier the direction does not depend on the reading: a momentum cutoff's
\(\Lambda^2\) terms are gauge-invariant quadratic forms, so on each irreducible multiplet they are multiples of the
norm. The reading dependence of Remark~\ref{sign:loops} enters through the sextet part of E.

The quartic along D5 is negative at \(m_R\) at every grid point, so there is no minimum at a tuned right-handed scale.
With classical scale invariance, the Gildener--Weinberg minimum along D5 puts \(M_{W_R}\) within \([0.6,1.7]\,m_R\) only
at \(\Lambda_b=10^{16}\)~GeV, with \(\lambda_N\approx0.6\)--\(1\). There the norm coupling is within an e-fold of its
one-loop Landau pole and above its tree-unitarity bound, and two-loop gauge running with a factor-two change of scale
moves every such point out of the band.

The doublet splitting and the \((\mathbf{15},\mathbf2,\mathbf2)\) ordering come out with the wrong sign. All of this
holds for any left--right-symmetric Pati--Salam model with this content.
\end{remark}
```

**A2. Table of pre-registered tests (Appendix app:tests).** After the row `RO, BT\newline 18~Oct ...` (l.3827–3828):

```latex
GL\(^\dagger\)\newline 5~Nov & Do gauge loops from a shape-neutral start select D5, and at what scale? & D5 at every
point, no tachyon; no vacuum at \(m_R\) in either tuned reading (K2); GW-PASS, a formal one-loop pass with no robust
content, in the band only at \(\Lambda_b=10^{16}\)~GeV and \(\lambda_N\approx0.6\)--\(1\); input~(i) CONDITIONAL on three
premises, with no fall in the count & \ref{sec:sign}, \ref{sec:ledger}\\
```

After the row `HLS\newline 28~Sep ...` (l.3813):

```latex
SO77, N\newline 5--6~Nov & A \(\Spin(7,7)\) gauge theory with a soldered Lorentzian plane and a majorant; its spectrum and
scales & Kinematics hold (one family, no mirror). SO77: FAIL (K6) with equal couplings below the soldering scale.
N: REFORMULATION; health GHOST-BELOW-CUTOFF (healthy with an auxiliary gravitational connection; ghosts at
0.4--0.75\,\(M/\sqrt{|\kappa|}\) with tree-level Yang--Mills terms for it). Its own one-loop terms keep it auxiliary
below the reduced Planck mass at central parameters, with torsion tachyons at that edge. With exact parity, which is
invariance under spatial reflections, the boosts decouple from fermions. One-scale breaking at the Planck mass
accommodates the couplings & \ref{sec:gauge}\\
```
(Updated 6 Nov after Workstreams 3 and 4, which answered the specialist questions in-house at the author's request and
tested the class's naturality.)

**A3. Doors (Appendix app:doors), third H8 row (l.3676–3677).**

Now:
```latex
H8 & The same, dropped by a reduction to the compact part with a majorant: a coset sigma model, a soldering field &
MODEL-BUILDING: couplings declared, no numbers & Record\\
```
Proposed:
```latex
H8 & The same, dropped by a reduction to the compact part with a majorant: a coset sigma model, a soldering field &
MODEL-BUILDING: couplings declared, no numbers. The explicit \(\Spin(7,7)\) class with a soldered plane is healthy as an
effective theory with an auxiliary gravitational connection, and fits the couplings only by declared block
coefficients (Tests~SO77,~N) & Record\\
```
and in l.3601 `doors as they stand on 4~November~2026` → `doors as they stand on 6~November~2026`.

## Tier B: keep the summary claims accurate

**B1. Abstract (l.105–107).**

Now:
```latex
We also show why the
dynamics we tested cannot supply the condition: they cannot see it, they see it and prefer another vacuum, or they
pick it only when it is put in by hand. The geometry fixes what a generation is, not how it behaves.
```
Proposed:
```latex
We also show why the
dynamics we tested cannot supply the condition: they cannot see it, they see it and prefer another vacuum, they pick it
only when it is put in by hand, or, like one-loop gauge running from a shape-neutral start, they pick its direction but
reach the right-handed scale only where that running is no longer under control. The geometry fixes what a generation
is, not how it behaves.
```

**B2. Introduction (l.248–249).**

Now:
```latex
Loops of bosons tilt the choice towards the Standard Model configuration in the reading standard in spectral phenomenology, by about a tenth of the quartic coupling, and away from it under a momentum cutoff, by that coupling or more;
the sign is a choice of scheme, and in neither reading do the loops make one heavy state preferable to several.
```
Proposed:
```latex
On top of the spectral boundary condition, loops of bosons tilt the choice towards the Standard Model configuration in the reading standard in spectral phenomenology, by about a tenth of the quartic coupling, and away from it under a momentum cutoff, by that coupling or more;
the sign is a choice of scheme, and in neither reading do the loops make one heavy state preferable to several. Started
instead from a potential that does not depend on the shape of the mass, the gauge loops alone select the Standard Model
direction, in either reading on the decuplet alone. The potential they produce has no minimum at a tuned right-handed
scale, and its radiative minimum reaches that scale only near the Landau pole of the scalar self-coupling~\cite{Record}.
```

**B3. §sign summary (l.2703).**

Now:
```latex
Without a ghost or a declared sign, no dynamics tested sets both signs of the bit.
```
Proposed:
```latex
Without a ghost or a declared sign, no dynamics tested sets both signs of the bit at the right-handed scale. Gauge loops
from a shape-neutral start, on the decuplet alone, set the direction, but give no vacuum there that survives the
one-loop uncertainty (Remark~\ref{sign:neutral}).
```

**B4. §rigid opening (l.2709–2713).**

Now:
```latex
Where the dynamics of Sections~\ref{sec:blind} and~\ref{sec:sign} see the vacuum datum, they prefer another configuration,
with one exception: the exchange of heavy bosons coupled to the adjoint currents of the Majorana field, which at tree level
lowers the energy by the squares of those currents and can make D5 the minimum, in the narrow windows of
Section~\ref{sec:datum}. Apart from small loop tilts (Section~\ref{sec:sign}), it is the only structure tested that gives the
right sign without a ghost,
```
Proposed:
```latex
Where the dynamics of Sections~\ref{sec:blind} and~\ref{sec:sign} see the vacuum datum, they prefer another configuration,
with two exceptions. Gauge loops from a shape-neutral start set the direction but no vacuum at the right-handed scale
(Remark~\ref{sign:neutral}). The other is the exchange of heavy bosons coupled to the adjoint currents of the Majorana
field, which at tree level lowers the energy by the squares of those currents and can make D5 the minimum, in the narrow
windows of Section~\ref{sec:datum}. Apart from the loops of Section~\ref{sec:sign}, it is the only structure tested that
gives the right sign without a ghost,
```

**B5. Ledger, input (i) (l.3307–3308).**

Now:
```latex
(i) The Majorana vacuum, Assumption~\ref{ass:vacuum}: one condition. & No dynamics tested sets it; for ghost-free cutoffs the
spectral action prefers to spread the Majorana mass (Sections~\ref{sec:blind}--\ref{sec:rigid}).\\\addlinespace[2pt]
```
Proposed:
```latex
(i) The Majorana vacuum, Assumption~\ref{ass:vacuum}: one condition. & No dynamics tested sets it; for ghost-free cutoffs the
spectral action prefers to spread the Majorana mass, and gauge loops from a shape-neutral start set its direction but no
vacuum at \(m_R\) that survives the one-loop uncertainty (Sections~\ref{sec:blind}--\ref{sec:rigid}).\\\addlinespace[2pt]
```

**B6. Conclusion (l.3557–3560).**

Now:
```latex
Model is one condition, one heavy right-handed neutrino per family, and the dynamics tested cannot see it, see it and prefer
another configuration, or select it only when the selecting structure is declared
(Sections~\ref{sec:datum}--\ref{sec:rigid}).
```
Proposed:
```latex
Model is one condition, one heavy right-handed neutrino per family, and the dynamics tested cannot see it, see it and prefer
another configuration, or select it only when the selecting structure is declared. The one exception, gauge loops from a
shape-neutral start, selects its direction but not its scale (Sections~\ref{sec:datum}--\ref{sec:rigid}).
```

## After applying

- Rebuild (the README's build command). Check for undefined references (sign:neutral) and overfull boxes; the tests
  table and the H8 row are in narrow columns.
- The practice for this paper is a referee read of every change: one read of tiers A and B against REPORT.md.
- PAPERS.md and the README's open list are untouched by these edits.
