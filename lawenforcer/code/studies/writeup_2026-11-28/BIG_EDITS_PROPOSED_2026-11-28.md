# Proposed edits to `big_paper/big.tex` (28 November 2026, revised after refereeing)

*DRAFT for the main session. Nothing here has been applied: `big.tex`, the S8/S8b sources and every other existing file
are untouched. Referee: `working/REFEREE_WU.txt` (SOUND WITH CORRECTIONS, 3 MUST, 11 SHOULD, 13 minor). The text as
refereed is `working/BIG_EDITS_PROPOSED_2026-11-28_as_refereed.md`. `DISPOSITIONS_WU.txt` lists how each item was
applied, and it takes precedence over this file. Every number carries a `% [R: file]` comment for the referee. Paths are
relative to `spectral_route_2026-09/notes/`.*

## 0. How to use this file

**Update of 29 Nov (Test SP).** `../strip_predictions_sp_2026-11-28/DISPOSITIONS_SP.txt` (refereed) and the 29 Nov addendum
to `DISPOSITIONS_WR.txt` are folded in. The changes:
- B4 replaces the Test SP placeholder with a paragraph on what stays put across the strip.
- B5 conditions the WR row and adds an SP row.
- B6 adds the SP folder.
- B4, B8 (S3 and the "sharpest" paragraph), B10 and B12 now say the strip was mapped with K1's neutrino inputs held, not
  jointly.
- T3, T4 and T6 give the top-mass edge as a band, M_t ≤ M_t*(pF). Earlier copies are in
  `working/*_pre_SP.md`.

**Two sets of edits.**
- **B1-B12, the base edits.** They need nothing from Tests THM or THM2, and they read correctly and build on their own.
- **T1-T8, marked [THM2-DEPENDENT].** These carry every sentence, table row, clause and reference that rests on THM or
  THM2. Apply them only after the author decides to include the top-mass bound and its precondition is met (below).
  Several T anchors are text that B edits create, so **apply all B edits first, then the T edits, each in the order
  listed.**

Each edit gives an anchor and its full replacement, which repeats the anchor where it is kept. Every anchor occurs exactly
once at the moment its edit is applied (checked by script, section 5). Line numbers refer to the current `big.tex` (6004
lines).

**Precondition for T1-T8 (referee M2).** `test_thm_nnlo_2026-11-26/` has no dispositions file. Its `REPORT_THM2.txt` still
gives 172.45 GeV (superseded by `REFEREE_THM2.txt` M1: 172.63). The folder, like `test_thm_2026-11-26/`, is another
session's uncommitted work. Before any T edit goes in, the owning session should write `DISPOSITIONS_THM2.txt` accepting
REFEREE_THM2 M1 (central value 172.63, slope 0.368, σ_tot 0.36), S1-S3 and m1-m3, and the folders should be committed.
Whether BIG carries the bound at all is the author's decision, still pending.

**Where the benchmark lives.** The light-Higgs benchmark is in Remark `sign:neutral` (Part IV, l. 3989-4131), where the
24 Nov scripts put it, not in Part V. The edits keep that placement, and E2b's paragraphs now go after the remark's Z₃
paragraph (referee S8). **The author decides** whether to make the referee's recommended follow-up: a subsection
`decl:sub:benchmark` at the end of `sec:declared` (Part V, under README decision D2, model building) holding the 24 Nov
benchmark paragraphs and B4's second and third paragraphs, with the Remark keeping its selection content, B4's first
paragraph and a one-line pointer. That subsection would use lines after 1800 only and sit at the end of a section, so no
external number would move. It is not drafted here.

**Rules kept.** Own work is cited only as `\cite{Record}`. There is no author conviction. GU is not cited; the existing
Weinstein credit (l. 347, 1189) is untouched. External keys: `PDG2024`, `PDG2026` and `Buttazzo2013` (all existing), plus
one new key, `Marquard2015` (T8, THM2-dependent). No new macro or package.

**S8 and the papers that copy from `big.tex`.**
- `standalone_papers/S8_why_metrics/tools/assemble.py` copies `%%BIG a-b%%` line ranges: 625-802, 803-825, 833-859,
  863-1107, 1161-1233, 1251-1397, 1416, 1417-1495 and 1760-1800. It also copies BIG's preamble and copies bibitems by key.
- S8b copies the preamble and bibitems; SHORT copies bibitems.
- The first changed line is 2799 in both builds. So **no S8 range moves or changes content**, the preamble is untouched,
  and the one new bibitem (T8) is copied only into a paper that cites its key, which none does.

**Numbering** (test builds). Additions: §`sup:sub:deeper` = 23.5, Table `sup:tab:closures` = 11. Moves: `door:tab` 11 → 12,
`tests:table` 12 → 13, `src:table` 13 → 14. Unchanged: §`sup:sub:open` 23.4 (SHORT cites "Sec. 23.4"), Remark
`sign:neutral` 18.19, Table `led:tab:inputs` 10, §`sec:conclusion` 24. No paper cites a number that moves (referee §2).

---

## 1. Base edits (B1-B12)

### B1. Remark `sign:neutral`: where the running was computed with the sextet (l. 4002) [referee S1]

Anchor:
```
Remark~\ref{sign:loops} enters through the sextet part of E; with the sextet the running was not computed. The
```
Replace with:
```latex
Remark~\ref{sign:loops} enters through the sextet part of E; with the sextet the running was later computed in one
reading, on the row \(\Lambda_b=10^{16}\)~GeV, at six further points and at the points of the benchmark below, and
D5 stays first there~\cite{Record}. The
```
% source: DISPOSITIONS_FG_SX SX-6 (full 1e16 row with global searches, 6 further points; one reading).

### B2. Remark `sign:neutral`: the inflation verdict with the measured Higgs mass is a two-loop statement (l. 4116-4117) [M1, base part]

Anchor (two lines):
```
With the measured Higgs mass the history fails at every scale
choice, and would need a top quark about \(0.2\)~GeV (\(0.7\sigma\)) lighter than the central value (Checks~IH
```
Replace with:
```latex
With the measured Higgs mass and two-loop Standard Model running the history fails at every scale
choice, and would need a top quark about \(0.2\)~GeV (\(0.7\sigma\)) lighter than the central value (Checks~IH
```

### B3. §`br:sub:glnt`: the same qualifier, and the sextet point (l. 2799) [M1, base part]

Anchor:
```
keep it (Checks~VC, IH and~IH-R)~\cite{Record}.
```
Replace with:
```latex
keep it (Checks~VC, IH and~IH-R)~\cite{Record}. The top-quark statement is one of two-loop Standard Model running.
At the point adopted after the colour sextet was included the checks of the light Higgs in inflation give the same
verdicts; that D5 survives the reheating was not rechecked there (Remark~\ref{sign:neutral}).
```
% [R: benchmark_sextet_riders_2026-11-26/DISPOSITIONS_RIDERS.txt l.13-17 (VC-H, IH, IH-R at H_b), l.34 (VC-T not verified)]

### B4. Remark `sign:neutral`: the sextet, H_b and the map, after the Z₃ paragraph (l. 4130) [S2, S3, S8, m10]

Anchor:
```
\(\Spin(7,7)\) sentences, holds for any left--right-symmetric Pati--Salam model with these contents and this symmetry.
```
Replace with:
```latex
\(\Spin(7,7)\) sentences, holds for any left--right-symmetric Pati--Salam model with these contents and this symmetry.

The record then dropped the premise that excludes the colour sextet \((\mathbf6,\mathbf1,\mathbf1)\), which with the two
decuplets and the \((\mathbf{15},\mathbf2,\mathbf2)\) fills a multiplet of dimension \(126\) of \(\SO(10)\), and put one
sextet in the decuplets' norm~\cite{Record}. D5 and its mirror stay the lowest pair found at every point run, and the
sextet is not tachyonic. What changes is the scale. At the first point's \(\Lambda_b=1.5\times10^{15}\)~GeV the sextet
raises \(M_{W_R}\) by \(9.7\%\), and under the record's criterion for the band of \(M_{W_R}\) the window of starting
scales moves down rigidly, by a factor \(0.79\)--\(0.81\) with one sextet and \(0.65\)--\(0.67\) with one on each side
(computed at \(\lambda_N=100\)). So excluding the sextet hid a shift of scale, not a failure of the selection.
% [R: fibre_group_start_2026-11-25/DISPOSITIONS_FG_SX.txt l.32-41 (SEL-HOLDS, SX-SCALE-SHIFT; SX-2 table at lambda_N = 100;
%     windows at lambda_N = 1 not checked, l.49-50); benchmark_sextet_bs_2026-11-25/DISPOSITIONS_BS.txt l.8-9 (BS1(a): +9.7 %,
%     sextet at 0.820 M_WR, no tachyon)]
With \(\Lambda_b\) re-declared at \(1.375\times10^{15}\)~GeV the point keeps \(M_{W_R}=1.144\,m_R\), with D5 and its mirror
the lowest of \(127\) starts, a Higgs mass of \(124.95\)~GeV, \(123.99\)--\(125.90\)~GeV over the record's variation rows,
and the neutrino fit of the \(124.75\)~GeV point with its Majorana couplings unchanged; the margin at the top of the
scale row narrows from \(0.37\) to \(0.17\)~GeV. The record adopts this point, H\(_b\), as its benchmark. Its results
assume that sextet number is conserved, which keeps the quartic couplings linear in the sextet at zero; that replaces
the premise of no sextet by another premise, and no item is added: seven remain hard (Test~BS).
% [R: DISPOSITIONS_BS l.10, l.49-52 (H_b: Lambda_b 1.3750e15, BS2H-PASS, M_h 124.95, V0-V7 123.99-125.90, 127 starts,
%     M_WR 1.144 m_R, N6 to 0.013 %, scale row 0.17 inside vs K1 0.37); l.15-20, l.46 (sextet number); l.60-62 (no item
%     beyond K1's; 7 hard). added_items_reaudit_aar_2026-11-24/DISPOSITIONS_AAR.txt (T_hard = 7)]
At H\(_b\) the matchings beyond one loop hold as at the first point: \(123.3\)--\(125.2\)~GeV at fixed two-loop order
along the tree light direction, with the thinnest margin \(1.13\)~GeV, \(125.0\)--\(125.4\)~GeV along the one-loop light
direction, and \(125.5\)--\(126.3\)~GeV with the improved matching along that direction (\(124.8\)--\(126.0\)~GeV along
the tree direction). The light doublet is again tachyonic during inflation, and whether the history survives inflation
is again undecided at the record's precision: the improved matching passes at two of its three scale choices and fails
at the third by \(0.14\)~GeV. That D5 survives the reheating, shown at the first point, was not rechecked with the
sextet~\cite{Record}.
% [R: DISPOSITIONS_RIDERS l.9-17 (BV-HOLDS 123.33-125.15, margin 1.13; LD 125.04/125.35, 125.28, 124.96; LD-RI
%     125.50/126.07/126.29; RI aligned 125.52/125.97/124.81; VC-H -0.410; IHR k=1/2 -0.136, k=1,2 +0.47/+0.65); l.34]

One point says little about how much the accommodation depends on its weights. Write the boundary quartic as
\((\sqrt{\lambda_N}\,A+\sqrt{p_F}\,F+\sqrt{p_S}\,S)^2\), with \(A\), \(F\) and \(S\) the squared norms of the decuplets,
the bidoublet and the \((\mathbf{15},\mathbf2,\mathbf2)\); at H\(_b\), \(\lambda_N=1\), \(p_F=0.3\) and \(p_S=0.9\). With
\(\lambda_N=1\), the up--down mixing held, the fit to the third family re-solved and the vacuum searched at each of \(160\)
points, the record mapped the plane of \(p_F\) and \(p_S\) (Test~WR)~\cite{Record}. Read by its seven flags, the
benchmark works on one connected region, about \(0.14\le p_F\le0.44\) and \(0.55\le p_S\le1.45\), with one corner the
grid did not close. Read by the stricter standing, with every variation row also inside the window, it works on a strip,
\(p_F\approx0.18\)--\(0.33\) for \(p_S\approx0.95\)--\(1.45\), narrowing to \(0.27\)--\(0.33\) at \(p_S=0.9\), with no point
below \(p_S\approx0.87\): at most about a quarter of the first region. H\(_b\) lies at the strip's lower tip, and the
weight of the bidoublet is the tight number; equal weights for the \((\mathbf{15},\mathbf2,\mathbf2)\) and the decuplets,
\(p_S=\lambda_N\), lie inside the strip. Equal weights for the bidoublet and the \((\mathbf{15},\mathbf2,\mathbf2)\) can
pass the flags, with a Higgs mass of \(123.19\)~GeV at \(p_F=p_S=0.575\), but miss the standing there by \(4.8\)~GeV, and
the norm that does not see the multiplets at all, \(p_F=p_S=\lambda_N\), fails, with \(111.6\)~GeV. The whole map holds
the neutrino inputs of the first point fixed, and with them held the neutrino condition of the fit fails at seven of the
nine points of the strip tested later, so the map holds with those inputs held, not jointly with the neutrino side; a
joint re-fit could move the Higgs mass by more than the thinnest margins. With that condition the accommodation holds on
a region of declared weights rather than at one tuned point, and the region excludes the shape-neutral norm over all the
scalars. The map was made at \(\lambda_N=1\) with the portals at one.
% [R: form: status_summary_2026-11-25/NOTE.md l.48, SPEC_ENTRY.md S3; DISPOSITIONS_WR l.14-33 (160 points; R-FLAGS
%     ~pF 0.14-0.44 x pS 0.55-1.45 + open corner; R-STANDING pF ~0.18-0.33 for pS ~0.95-1.45, 0.27-0.33 at 0.9, floor ~0.87;
%     H_b at tip; area ratio 0.25-0.27, an upper bound; tie inside; (0.575, 0.575) M_h 123.19, misses standing by 4.8;
%     (1, 1) M_h 111.6); DISPOSITIONS_WR ADDENDUM 29 Nov and strip_predictions_sp_2026-11-28/DISPOSITIONS_SP.txt M1
%     (K1's neutrino inputs held; N6 fails at 7 of 9 strip points; joint re-fit could move M_h beyond the thinnest margins)]

With the same neutrino inputs held, the record then asked which outputs stay put across the strip, at nine of its points
(Test~SP)~\cite{Record}. Under that condition the labels of the two-loop and improved matchings hold at every point, and
the shape of the heavy spectrum stays put: \(M_{Z'}/M_{W_R}=2.297\)--\(2.304\), the scalon at \(0.657\)--\(0.663\,M_{W_R}\)
and the sextet at \(0.774\)--\(0.820\,M_{W_R}\). So, only just, does the matched Higgs mass that survival through inflation
requires, \(125.09\)--\(125.64\)~GeV. The rest moves with the weights: the absolute scales (\(M_{W_R}/m_R=1.14\)--\(1.63\),
monopoles at \(2.1\)--\(3.0\times10^{15}\)~GeV), the second doublet and the gap to the next orbit, the matched Higgs mass
itself (\(124.2\)--\(127.2\)~GeV), the light doublet's effective curvature coupling (\(-0.058\) to \(+0.001\)) and with it
the sign of its mass during inflation, tachyonic at H\(_b\) but undetermined at \((p_F,p_S)=(0.2,1.0)\), the verdict on the
history, which survives at \(p_F\le0.27\), is marginal at \(0.30\) and fails at \(0.33\), and the joint consistency of the
neutrino side. The heavy-neutrino masses and the other numbers of the neutrino fit are its inputs, held fixed, not
outputs. The stable ratios are properties of the class only with the neutrino inputs held; they lie at
\(10^{13}\)--\(10^{16}\)~GeV and none is observable. None of this lowers the count: the sextet replaces one
premise by another, and the map measures where the declared weights may lie without fixing them.
% [R: strip_predictions_sp_2026-11-28/DISPOSITIONS_SP.txt RESULT AS CORRECTED (9 strip points; STABLE: two-loop labels,
%     M_Z'/M_WR 2.297-2.304, scalon 0.657-0.663, sextet 0.774-0.820, M_h,req 125.09-125.64 (S2); DEPENDENT: M_WR/m_R
%     1.14-1.63, monopole 2.1-3.0e15, second doublet, next-orbit gap, matched M_h 124.2-127.2, xi_eff -0.058..+0.001,
%     VC-H -0.65..+0.04 with sign undetermined at (0.2, 1.0) (S3), IH-R HOLDS pF <= 0.27 / MARGINAL 0.30 / FAILS 0.33, N6);
%     M1, M2 (neutrino numbers are inputs). "10^13-10^16 GeV, not observable": prediction_search_2026-11-26/NOTE.md
%     headline (unrefereed).]
```

### B5. Table `tests:table`: four rows after VC/IH/IH-R (l. 5552) [S2; Test SP, 29 Nov]

Anchor:
```
\ref{br:sec:thermal}, \ref{sec:sign}\\
```
Replace with:
```latex
\ref{br:sec:thermal}, \ref{sec:sign}\\
V-6, BS\(^\dagger\)\newline 25--26~Nov & Does the selection survive the colour sextet; does the benchmark hold with it? &
V-6: SEL-HOLDS and SX-SCALE-SHIFT: D5 first at every point run; the window of \(\Lambda_b\) moves down by
\(\times0.79\)--\(0.81\) (one sextet) or \(\times0.65\)--\(0.67\) (one on each side), at \(\lambda_N=100\). BS: BS-PASS,
\(M_{W_R}\) \(+9.7\%\) at \(\Lambda_b=1.5\times10^{15}\)~GeV, \(1.1445\,m_R\) at \(1.375\times10^{15}\)~GeV; there
BS2H-PASS, joint with the neutrino fit at once, \(124.95\)~GeV (H\(_b\), adopted); sextet number assumed &
\ref{sec:sign}\\
% [R: DISPOSITIONS_FG_SX l.32-41; DISPOSITIONS_BS l.8-10, l.49-52]
BV, LD, RI, VC-H, IH, IH-R at H\(_b\)\(^\dagger\)\newline 26~Nov & Do the later checks hold with the sextet? & BV-HOLDS,
\(123.33\)--\(125.15\)~GeV; LD-HOLDS; RI-HOLDS; the light doublet tachyonic in inflation; IH-MARGINAL; IHR-MARGINAL,
one scale choice failing by \(0.14\)~GeV. No label changes against the first point; that D5 survives the reheating
was not rechecked & \ref{sec:sign}\\
% [R: DISPOSITIONS_RIDERS l.9-17, l.34]
WR\(^\dagger\)\newline 27~Nov & On which weights of the bidoublet and of the \((\mathbf{15},\mathbf2,\mathbf2)\) does H\(_b\)
work? & By the flags, one region, \(p_F\approx0.14\)--\(0.44\), \(p_S\approx0.55\)--\(1.45\) (one corner open); with
the standing, a strip, \(p_F\approx0.18\)--\(0.33\), \(p_S\approx0.9\)--\(1.45\), with H\(_b\) at its tip; at
\(\lambda_N=1\), the mixing held; the shape-neutral norm \(p_F=p_S=\lambda_N\) fails (\(111.6\)~GeV). With the first
point's neutrino inputs held, not joint with the neutrino side & \ref{sec:sign},
\ref{sec:supply}\\
% [R: DISPOSITIONS_WR l.14-33 and ADDENDUM 29 Nov]
SP\(^\dagger\)\newline 28~Nov & Which outputs stay put across the strip? & With the first point's neutrino inputs held
(the neutrino condition then fails at 7 of 9 points): STABLE, the two-loop labels, \(M_{Z'}/M_{W_R}\), the scalon and
sextet masses over \(M_{W_R}\), and the matched \(M_h\) that inflation needs (\(125.09\)--\(125.64\)~GeV, only just);
DEPENDENT, the absolute scales (\(M_{W_R}/m_R=1.14\)--\(1.63\)), the matched \(M_h\), the light doublet's curvature
coupling and the inflation verdict (survives at \(p_F\le0.27\), fails at \(0.33\)); the neutrino numbers are the fit's
inputs & \ref{sec:sign}\\
% [R: strip_predictions_sp_2026-11-28/DISPOSITIONS_SP.txt]
```

### B6. Table `src:table`: sources for B1-B5 (l. 5744-5745)

Anchor (two lines):
```
\file{N/inflation_ri_ihr_2026-11-24/}, each with its \file{NOTE.md}, read with its dated riders, and its dispositions file, which
takes precedence.\\
```
Replace with:
```latex
\file{N/inflation_ri_ihr_2026-11-24/}, each with its \file{NOTE.md}, read with its dated riders, and its dispositions file, which
takes precedence. For the sextet, the point H\(_b\) and its map (25--28~Nov): \file{N/fibre_group_start_2026-11-25/},
\file{N/benchmark_sextet_bs_2026-11-25/},
\file{N/benchmark_sextet_riders_2026-11-26/}, \file{N/weight_region_wr_2026-11-27/} (with its addendum of 29~Nov) and \file{N/strip_predictions_sp_2026-11-28/}, each with its dispositions file, which takes precedence.\\
```

### B7. Table `src:table`: a row for the new subsection (l. 5794) [S10]

Anchor:
```
\file{standalone_papers/S7_specification/DISPOSITIONS2_S7_2026-11-16.txt}.\\
```
Replace with:
```latex
\file{standalone_papers/S7_specification/DISPOSITIONS2_S7_2026-11-16.txt}.\\
Section~\ref{sup:sub:deeper} and Table~\ref{sup:tab:closures} & \file{N/entry_spec_2026-11-27/SPEC_ENTRY.md} with
\file{DISPOSITIONS_ENTRY.txt} and its addenda, which take precedence; \file{N/fibre_group_start_2026-11-25/},
\file{N/rotated_form_rf_2026-11-26/} (also for \file{N/top_down_planck_td_2026-11-26/}),
\file{N/curvature_coupling_xi_2026-11-26/}, \file{N/strong_sector_ss_2026-11-27/},
\file{N/low_gravity_scale_lg_2026-11-27/}, \file{N/weighted_square_sq_2026-11-27/} and
\file{N/bidoublet_weight_hb_2026-11-28/}, each refereed, with its dispositions file, which takes precedence;
\file{N/u16_start_test_2026-11-26/}, refereed, with \file{REFEREE_U16.txt} (no dispositions file); the notes of
26~Nov collected in \file{N/start_origin_round_2026-11-26/NOTE.md}, unrefereed.\\
```

### B8. New §`sup:sub:deeper` at the end of `sec:supply`, before the Conclusion (l. 5152) [S5, S6, S7, m4, m5, M3 (S10)]

*Placement:* after §`sup:sub:open`, so that 23.4 keeps its number.

Anchor:
```
\section{Conclusion}\label{sec:conclusion}
```
Replace with:
```latex
\subsection{What a deeper theory must supply}\label{sup:sub:deeper}

The gauge loops of Remark~\ref{sign:neutral} turn input~(i) into a premise on the start of the running, and the light-Higgs
benchmark built on them adds seven hard items. The record has turned the routes tried for that start into a screen of
necessary conditions, to be run before a new route is scoped~\cite{Record}. Like the conditions of
Section~\ref{sup:sub:conditions} it is an inference from the cases, drawn from the routes it is then checked against, and it
is not sufficient. Which conditions apply depends on the route: all ten for a route that supplies the start;
\ref{sup:S:weights}, \ref{sup:S:pq} and \ref{sup:S:history}--\ref{sup:S:count} for a route aimed at another of the
benchmark's items or at input~(v) or~(vii); \ref{sup:S:scale} for a framework that links the metric to the gauge sector at
or above the Planck mass, beside the entry test of Section~\ref{sup:sub:entry}.
% [R: entry_spec_2026-11-27/SPEC_ENTRY.md s.0 (scope by route class, referee M1), s.2; DISPOSITIONS_ENTRY.txt]

\begin{table}[tp]
\centering\footnotesize
\caption{Routes to the start of the gauge loops tried on 25--28~November, against the conditions above. \(^\ast\)Notes
not refereed; the grades are their headlines.}\label{sup:tab:closures}
\begin{tabularx}{\textwidth}{@{}>{\raggedright\arraybackslash}p{0.2\textwidth}>{\raggedright\arraybackslash}p{0.19\textwidth}
  >{\raggedright\arraybackslash}X>{\raggedright\arraybackslash}p{0.14\textwidth}@{}}
\toprule
\textbf{Route} & \textbf{What it gives} & \textbf{Why it falls short} & \textbf{Grade}\\
\midrule
The fibre group: the one bounded \(\SO(6,4)\)-invariant start on the \(\mathbf{126}\) & a start fixed by the group &
positive running on the whole flat cone, so no hierarchy and \(\SU(2)_L\) broken near \(\Lambda_b\); an invariant kinetic
term is indefinite, a ghost; the bidoublet, outside the \(\mathbf{126}\), keeps a free weight; \ref{sup:S:scale},
\ref{sup:S:weights} & partial as frozen; fails in substance\\\addlinespace[2pt]
% [R: DISPOSITIONS_FG_SX l.6-27]
The square of a \(\Spin(6,4)\)- or \(\UU(8,8)\)-invariant form & removes every shape term the compact group allows &
under the gauged \(\Z_3\), with the sextets' charges in \(\Sym^2\) of the half-spin module, only the \(\UU(8,8)\)
square survives, \(p_F=p_S=\lambda_N\), which fails (with H\(_b\)'s convention for the sextet \(p_F\) stays free, as
in the last row but one); the Peccei--Quinn couplings are forbidden; \ref{sup:S:shape}, \ref{sup:S:pq},
\ref{sup:S:charges} & no count change\\\addlinespace[2pt]
% [R: DISPOSITIONS_RF_TD l.6-33, SF-RF-3]
A start at the Planck mass, run down & a start where gravity sets it & the absolute shape and two
Peccei--Quinn-charged bidoublet directions are not suppressed by the running; \ref{sup:S:scale} & closed\\\addlinespace[2pt]
% [R: DISPOSITIONS_RF_TD l.35-45]
A start symmetric under \(\UU(16)\) on one family & D5 first over a range of the second invariant & where the scale is in
the band, D5 is at the edge of its selection; \ref{sup:S:shape} & does not relax the start\\\addlinespace[2pt]
% [R: start_origin_round_2026-11-26/NOTE.md l.24; u16_start_test_2026-11-26/REFEREE_U16.txt (no dispositions file)]
Curvature couplings other than \(\tfrac16\) & a small common coupling induces gravity and helps the history within its
uncertainty & \(\xi=\tfrac16\) has no source once the spectral action is closed; a minimal start run down fails at
fixed-order matching; \ref{sup:S:count} & undecided; count unchanged\\\addlinespace[2pt]
% [R: DISPOSITIONS_XI VERDICT l.29-32]
A strong sector between the Planck mass and \(\Lambda_b\) & a generator of the hierarchy & its hyperquark loop is a positive
single trace that makes D5 the worst direction; \ref{sup:S:sign} & closed; model building as a hierarchy only\\\addlinespace[2pt]
% [R: DISPOSITIONS_SS GRADES l.29-33]
Gravity's own scale at the start, with extra dimensions for gravity only & the geometry of the bridge & the per-multiplet
form only if the completion couples through the metric alone, which restates it; the weights become curvature couplings,
a swap; the Peccei--Quinn couplings are not supplied; one flat extra dimension invalidates the four-dimensional inflation
checks; \ref{sup:S:weights}, \ref{sup:S:pq}, \ref{sup:S:history}, \ref{sup:S:uv} & model building; one flat dimension
closed\\\addlinespace[2pt]
% [R: DISPOSITIONS_LG VERDICT and GRADES l.39-45]
A positive weighted square from auxiliary or constraint fields, exchanges, brane terms or running & a square & no mechanism
gives one of rank one with weights fixed by structure, portals of one and the right sign; a gauged \(\UU(1)\) under which
the bidoublet is charged forbids the Peccei--Quinn couplings; weights from Casimirs match at chance level;
\ref{sup:S:weights}, \ref{sup:S:pq} & closed\\\addlinespace[2pt]
% [R: DISPOSITIONS_SQ VERDICT l.32-40]
The bidoublet's weight from the fibre & \(p_S=\lambda_N\), portals one & \(p_F/\lambda_N\) is a free ratio of kinetic
constants; counted uniformly it is one; the one value in the strip, \(\tfrac14\), comes from counting the two pieces
differently, and the strip was mapped without the second sextet this structure brings; \ref{sup:S:shape},
\ref{sup:S:weights} & closed\\\addlinespace[2pt]
% [R: DISPOSITIONS_HB VERDICT l.31-36, S3]
Compositeness; one sector for vectors and scalars; an emergent metric; the convergent contour; holography\(^\ast\) & \(-\) &
the start is not produced, or only by assumption; the bidoublet and the decuplets come from different channels &
model building or closed; emergence ``born fair'' open only generically\\
% [R: start_origin_round_2026-11-26/NOTE.md l.20-25 (unrefereed rows); holographic_emergence_scoping_2026-11-26/NOTE.md s.0]
\bottomrule
\end{tabularx}
\end{table}

\begin{enumerate}[label=\textup{(S\arabic*)},ref=(S\arabic*)]
\item\label{sup:S:scale} \emph{Scale.} The start lies \(5.1\)--\(7.5\) e-folds below the reduced Planck mass, near
\(10^{15}\)--\(10^{16}\)~GeV, depending on \(\lambda_N\) and on whether the light Higgs is required. A route that starts at
the Planck mass must bridge this with numbers of order one, by an exponent, a volume or a count of species of that size
(the model has \(144\)--\(412\) states); a start that does not see the shape at the Planck mass does not survive the
running to \(\Lambda_b\).
% [R: SPEC_ENTRY S1 (5.1-7.5; 144-412); DISPOSITIONS_ENTRY S1; rotated_form_rf_2026-11-26/DISPOSITIONS_RF_TD.txt SF-TD-1]
\item\label{sup:S:sign} \emph{Sign and rank.} A quartic induced by a fermion loop that is blind to the \(\UU(16)\) of one
family's sixteen states is a positive single trace, which prefers maximal rank and makes D5 the worst direction; this is
proved near the critical coupling. A bosonic sector coupled to the scalars only through their norm induces the square of
the norm with the wrong sign, by an unrefereed scoping. A route must say which of these it evades, and how.
% [R: strong_sector_ss_2026-11-27/DISPOSITIONS_SS.txt l.12-16; SPEC_ENTRY S2 (bosonic statement unrefereed at source)]
\item\label{sup:S:shape} \emph{Shape.} Within each multiplet the start depends only on the norm, to the tolerance of
Remark~\ref{sign:neutral}. Across the multiplets the weights lie in the strip mapped there at \(\lambda_N=1\),
\(p_F/\lambda_N\approx0.18\)--\(0.33\) and \(p_S/\lambda_N\approx0.9\)--\(1.45\), or in the wider region of the flags with
the fit re-solved; both were mapped with the first point's neutrino inputs held, not jointly with the neutrino side, so a
joint re-fit may move their edges. The norm that does not see the multiplets, \(p_F=p_S=\lambda_N\), fails, and a start symmetric under
\(\UU(16)\) on one family keeps D5 first only where its scale is outside the band of \(M_{W_R}\), or at the edge of its
selection where the scale is in it.
% [R: DISPOSITIONS_WR l.18-33, CONSEQUENCES l.38-40 (at lambda_N = 1; lambda_N != 1 not run, l.42); SPEC_ENTRY S3-a
%     (tolerance 2.90e-3), S3-c; start_origin NOTE l.24]
\item\label{sup:S:weights} \emph{Weights by structure.} Weights carried by new free numbers, such as curvature couplings,
declared charges or a fitted portal, are a swap, and so is a number replaced by a condition. A coincidence counts only if
the same structure fixes the portals and the overall sign, and only against the chance rate for the list of numbers
actually tried; simple fractions such as \(\tfrac14\) and \(\tfrac12\) need a mechanism most of all.
% [R: SPEC_ENTRY S4 with the 28 Nov addendum (DISPOSITIONS_ENTRY l.38; DISPOSITIONS_HB S1)]
\item\label{sup:S:pq} \emph{The Peccei--Quinn couplings.} The light doublet uses two Peccei--Quinn-breaking couplings, one
that sets the up--down doublet mixing and one fixed by the masses of the third family. Every form invariant under
\(\Spin(6,4)\) forbids the second, and couplings through the metric alone supply neither. A route must supply them or leave
room for them without new items.
% [R: DISPOSITIONS_RF_TD SF-RF-1; DISPOSITIONS_LG l.42-43; SPEC_ENTRY S5]
\item\label{sup:S:charges} \emph{Discrete charges.} The gauged \(\Z_3\) of Remark~\ref{sign:neutral}, which forbids
\(\Delta B=1\) and~\(2\) at every dimension, and the conservation of sextet number that H\(_b\) assumes, are respected or
replaced. The \(\Z_3\) does not commute with the boosts of \(\Spin(6,4)\).
% [R: SPEC_ENTRY S6; DISPOSITIONS_RF_TD SF-RF-3; DISPOSITIONS_BS l.15-20]
\item\label{sup:S:mass} \emph{No tied mass.} A route that produces the square together with a scalar mass term breaks
classical scale invariance; one with a light scalaron must also meet rule R6.
% [R: SPEC_ENTRY S7; DISPOSITIONS_LG S1, S2]
\item\label{sup:S:history} \emph{Couplings and history.} The overall coupling is of order one at a start within a third of
an e-fold below its one-loop pole; \(\Lambda_b\) is fixed to the precision of the band of \(M_{W_R}\); parity is exact and
the couplings real, which a start symmetric under CP cannot give at the benchmark. A route that keeps the declared history
also needs no tower, modulus or radion below the Hubble rate of inflation, and an effective curvature coupling of the light
doublet no lower than survival requires; at H\(_b\) that requirement runs from about \(-0.05\) to \(0\) over the record's
matched Higgs masses (\(-0.013\) at \(125.35\)~GeV), against about \(-0.04\) on the declared history, which is why that
history is undecided.
% [R: DISPOSITIONS_RF_TD l.36 (pole 0.295-0.308 e-fold above Lambda_b); SPEC_ENTRY S8 and DISPOSITIONS_ENTRY M3 (range
%     -0.048 to +0.003 over the matched-M_h columns; -0.0132 at matched M_h 125.347; declared -0.0398; undecided);
%     DISPOSITIONS_XI l.9; cp_premise_scoping_cps_2026-11-25/DISPOSITIONS_CPS.txt; DISPOSITIONS_LG M1]
\item\label{sup:S:uv} \emph{Ultraviolet.} The strict reading excludes every supersymmetric completion and the type~II and
type~I constructions with branes (Section~\ref{sup:sub:conditions}). A route that draws the per-multiplet form from gravity
or another ultraviolet sector must say what protects that global symmetry to the tolerance of~\ref{sup:S:shape}.
% [R: SPEC_ENTRY S9; k2_uv_screen_2026-10-11/NOTE.md s.8 (as cited there)]
\item\label{sup:S:count} \emph{Count.} The route states what it removes and what it adds. Progress is a net fall, a
prediction that a generic left--right-symmetric Pati--Salam model with the same fields lacks, or a relation among
independently measured quantities that rests on no declared input; a swap is graded as a swap.
% [R: SPEC_ENTRY S10; referee WU M3]
\end{enumerate}

Of these, \ref{sup:S:shape} is the sharpest, and within it the weight of the bidoublet. The bidoublet lies in the
\(\mathbf{10}\) of \(\Sym^2\) of the half-spin module of \(\Spin(6,4)\), the decuplets and the
\((\mathbf{15},\mathbf2,\mathbf2)\) in the \(\mathbf{126}\), and no structure tested relates its weight to theirs. The
square of one form invariant under \(\Spin(6,4)\) gives \(p_S=\lambda_N\), inside the strip, with portals of one, but leaves
\(p_F/\lambda_N\) equal to a free ratio of the kinetic constants of the two pieces; counted uniformly that ratio is one,
outside the strip, and at the portals' edge both Peccei--Quinn couplings are forbidden. A route that gave
\(p_F/\lambda_N\) between about \(0.18\) and \(0.33\) (the strip as mapped, with the neutrino inputs held) by structure,
with the portals and the sign of a square, would be the
first to meet \ref{sup:S:shape} and~\ref{sup:S:weights} together; none of those tried does.
% [R: bidoublet_weight_hb_2026-11-28/DISPOSITIONS_HB.txt l.11-14, S2, MINOR, VERDICT l.31-36; DISPOSITIONS_FG_SX l.21-23;
%     DISPOSITIONS_RF_TD l.6-8; DISPOSITIONS_WR]

The routes tried on 25--28~November are in Table~\ref{sup:tab:closures}~\cite{Record}. None lowers the count: the inputs
of Table~\ref{led:tab:inputs} and the benchmark's seven hard items stand.

\section{Conclusion}\label{sec:conclusion}
```

### B9. §`sup:sub:open`, second problem (l. 5130)

Anchor:
```
wrong doublet sign, and a light up-type doublet at D5 only with added declared couplings (Remark~\ref{sign:neutral}). The third is flavour and the number of
```
Replace with:
```latex
wrong doublet sign, and a light up-type doublet at D5 only with added declared couplings (Remark~\ref{sign:neutral});
Section~\ref{sup:sub:deeper} states what such a start must deliver, the weight of the bidoublet first. The third is flavour and the number of
```

### B10. Remark `led:rem:kinds` (l. 4869)

Anchor:
```
so the list does not shorten.
```
Replace with:
```latex
so the list does not shorten. Mapping the region of weights on which they do so, with the neutrino inputs held
(Remark~\ref{sign:neutral}), does not change
this: it measures where the declared weights may lie and fixes none of them.
```

### B11. §`led:sub:predicted`: a pointer to the new subsection (l. 4922)

Anchor:
```
What a dynamics would have to supply to shorten Table~\ref{led:tab:inputs} is the subject of Section~\ref{sec:supply}.
```
Replace with:
```latex
What a dynamics would have to supply to shorten Table~\ref{led:tab:inputs} is the subject of Section~\ref{sec:supply}, and
what a start of the gauge loops would have to supply, of Section~\ref{sup:sub:deeper}.
```

### B12. Conclusion, after the "What is declared" paragraph (l. 5186) [S9, S6]

Anchor:
```
by a new theorem, and Appendix~\ref{app:doors} lists the doors still open.
```
Replace with:
```latex
by a new theorem, and Appendix~\ref{app:doors} lists the doors still open. For the start of the gauge loops the record
states the conditions in detail; the sharpest is a structural reason for the weight of the bidoublet in the boundary
quartic, which the benchmark needs between about \(0.18\) and \(0.33\) of the overall coupling, as mapped with that
coupling at one and the neutrino inputs held (Section~\ref{sup:sub:deeper}).
% [R: DISPOSITIONS_WR CONSEQUENCES l.38-40; l.42 (lambda_N != 1 not run)]
```

---

## 2. [THM2-DEPENDENT] edits (T1-T8)

*Apply after B1-B12, and only once the precondition of §0 is met and the author has decided to include the bound. Every
one of them reads it as the referee and the coordinator require: in effect the Standard Model's metastability during
inflation on a declared history, one-sided, shared by any model with that history, not a prediction. After Test SP the
edge is quoted as a band M_t ≤ M_t*(pF), 172.61-172.92 GeV over the sampled points and falling as pF rises, bounded above
by the SM minimal-coupling value (~172.90 GeV) at H_K1: never H_b's 172.63 alone and never 172.92 as a supremum. The
margins are provisional: 0.06 / 0.03 GeV at the first point, and 0.04 / 0.01 GeV at the lowest sampled edge, on PDG 2024
inputs / against BIG's PDG 2026 top mass.*

### T1. [THM2-DEPENDENT] Remark `sign:neutral`: a pointer after B2's qualifier [M1]

Anchor (created by B2):
```
two-loop Standard Model running the history fails at every scale
choice, and would need a top quark about \(0.2\)~GeV (\(0.7\sigma\)) lighter than the central value (Checks~IH
```
Replace with:
```latex
two-loop Standard Model running the history fails at every scale
choice, and would need a top quark about \(0.2\)~GeV (\(0.7\sigma\)) lighter than the central value; at higher order
the edge lies just above the central value (below) (Checks~IH
```

### T2. [THM2-DEPENDENT] §`br:sub:glnt`: the same pointer [M1]

Anchor (created by B3):
```
The top-quark statement is one of two-loop Standard Model running.
```
Replace with:
```latex
The top-quark statement is one of two-loop Standard Model running: at higher order the edge on the top-quark mass lies
just above its central value (Remark~\ref{sign:neutral}).
```

### T3. [THM2-DEPENDENT] Remark `sign:neutral`: the paragraph on the top-mass condition [M3, S4, m11 not applied]

Anchor (created by B4):
```
premise by another, and the map measures where the declared weights may lie without fixing them.
```
Replace with:
```latex
premise by another, and the map measures where the declared weights may lie without fixing them.

The benchmark's declared history also puts a condition on measured quantities. With the measured Higgs mass in place
of the matched one, the benchmark enters during inflation only through the light doublet's effective curvature coupling,
so survival becomes in effect the Standard Model's metastability during inflation at the history's Hubble rate. With
three-loop Standard Model running, the matching of~\cite{Buttazzo2013} and the computed four-loop QCD term of the relation
between the pole and \(\overline{\rm MS}\) top masses~\cite{Marquard2015}, it reads \(M_t\le M_t^*\). With the
curvature coupling of the first point the evaluation gives \(M_t^*=172.63+0.368\,(\alpha_s-0.1180)/0.001\)~GeV, with an
uncertainty of about \(0.16\)~GeV at fixed \(\alpha_s\), \(0.15\)~GeV of it theory, or \(0.36\)~GeV with the uncertainty
of \(\alpha_s\) at its world average (Test~THM2; an evaluation at two loops, Test~THM, was undecided)~\cite{Record}.
Since the curvature coupling moves with the weights, the edge is a band, not a number: across the strip, with the
neutrino inputs held and each point's own coupling, \(M_t^*\) runs from \(172.61\) to \(172.92\)~GeV at the points
sampled, falling as \(p_F\) rises, and within its uncertainty it is bounded above by the Standard Model's own value at
minimal curvature coupling and the history's Hubble rate, about \(172.90\)~GeV (Test~SP)~\cite{Record}. The low-\(p_F\)
edge of the strip was not sampled, and the error budget, built at the first point, is larger where the coupling is near
zero. So the condition reads \(M_t\le M_t^*(p_F)\). The measured mass lies below the edge at every point sampled: with the
inputs of PDG~2024~\cite{PDG2024}, which the evaluation used, the world average \(M_t=172.57\pm0.29\)~GeV lies
\(0.04\)~GeV below the lowest sampled edge, and PDG~2026's \(172.60\pm0.27\)~GeV~\cite{PDG2026} lies \(0.01\)~GeV below
it, before the edge is re-evaluated with PDG~2026's \(\alpha_s\) and \(M_h\); these margins are provisional and far inside
the uncertainty. The inflation verdicts quoted above for the strip use two-loop running and each point's matched Higgs
mass; the edge uses three-loop running and the measured one. This is a one-sided condition, not a value of \(M_t\) and
not a prediction. It rests on declared inputs, the history's Hubble rate \(H=6.75\times10^9\)~GeV, its class of
inflaton and sixty e-folds, not on the geometry; any model with the same history and curvature coupling shares it, and a
small-field inflaton whose mass is at least \(4.3\) times the Hubble rate removes it. The evaluation was refereed once,
and the referee's insertion of the computed four-loop term moved its central value by \(0.18\)~GeV. The data are
compatible with the condition, which confirms nothing, and the count does not fall.
% [R: test_thm_nnlo_2026-11-26/REFEREE_THM2.txt l.4-8 (central 172.63, slope 0.368, sigma_th ~0.15, sigma_tot ~0.36),
%     l.32 (sigma at fixed alpha_s: sqrt(0.149^2 + 0.061^2) = 0.16; alpha_s item 0.326), l.39-41 (M1: +0.18), l.58-62 (m1
%     PDG 2024 inputs; m2), l.63-67 (m3). strip_predictions_sp_2026-11-28/DISPOSITIONS_SP.txt RESULT (M_t* k=1
%     172.61-172.92 over the sampled points, falling as pF rises; measured M_t below at every point; bounded by SM
%     minimal-coupling ~172.90 at H_K1), S1 (172.92 not a supremum; low-pF edge unsampled; budget larger near xi = 0;
%     PDG M_h), S4/S5 (different running in IH-R and THM2), M1 (neutrino inputs held). Margins 0.04 / 0.01 GeV:
%     arithmetic, 172.61 - 172.57 and 172.61 - 172.60. REPORT_THM2.txt l.8-10 (scope; small-field inflaton).
%     REPORT_THM.txt l.6-14 (unrefereed). BIG l.4448 (PDG 2026: 172.60 +- 0.27).
%     NO DISPOSITIONS FILE FOR THM2; folder uncommitted (see the precondition in section 0).]
```

### T4. [THM2-DEPENDENT] Table `tests:table`: the THM row after the SP row of B5 [m2]

Anchor (created by B5; two lines):
```
coupling and the inflation verdict (survives at \(p_F\le0.27\), fails at \(0.33\)); the neutrino numbers are the fit's
inputs & \ref{sec:sign}\\
```
Replace with:
```latex
coupling and the inflation verdict (survives at \(p_F\le0.27\), fails at \(0.33\)); the neutrino numbers are the fit's
inputs & \ref{sec:sign}\\
THM, THM2\(^\dagger\)\newline 26~Nov & Does the benchmark's declared history bound the top-quark mass? & THM:
UNDECIDED at two loops (uncertainty \(0.67\)~GeV). THM2: PREDICTS (the frozen label; central value corrected by its
referee), \(M_t\le172.63+0.368\,(\alpha_s-0.1180)/0.001\)~GeV at the first point's curvature coupling, uncertainty about
\(0.36\)~GeV; across the strip (SP, neutrino inputs held) a band, \(M_t^*=172.61\)--\(172.92\)~GeV at the points sampled,
falling as \(p_F\) rises; in effect the Standard Model's metastability during inflation on the declared history, a
one-sided condition, not a prediction of the geometry & \ref{sec:sign}, \ref{sec:ledger}\\
% [R: test_thm_2026-11-26/REPORT_THM.txt l.6-14 (unrefereed); test_thm_nnlo_2026-11-26/REFEREE_THM2.txt l.4-8 (no
%     dispositions file); strip_predictions_sp_2026-11-28/DISPOSITIONS_SP.txt RESULT, S1]
```

### T5. [THM2-DEPENDENT] Table `src:table`: the THM sources, after B6

Anchor (created by B6; one line):
```
\file{N/benchmark_sextet_riders_2026-11-26/}, \file{N/weight_region_wr_2026-11-27/} (with its addendum of 29~Nov) and \file{N/strip_predictions_sp_2026-11-28/}, each with its dispositions file, which takes precedence.\\
```
Replace with:
```latex
\file{N/benchmark_sextet_riders_2026-11-26/}, \file{N/weight_region_wr_2026-11-27/} (with its addendum of 29~Nov) and \file{N/strip_predictions_sp_2026-11-28/}, each with its dispositions file, which takes precedence.
For the top-mass condition: \file{N/test_thm_2026-11-26/} and \file{N/test_thm_nnlo_2026-11-26/}, the latter with
\file{REFEREE_THM2.txt}, which supersedes its report's central value.\\
```

### T6. [THM2-DEPENDENT] §`led:sub:predicted`: the condition, before B11's sentence [M3]

Anchor (created by B11):
```
What a dynamics would have to supply to shorten Table~\ref{led:tab:inputs} is the subject of Section~\ref{sec:supply}, and
```
Replace with:
```latex
The light-Higgs benchmark of Remark~\ref{sign:neutral}, with its declared inflationary history, survives inflation only if
\(M_t\lesssim172.6\)--\(172.9\)~GeV at the central \(\alpha_s\), the edge depending on the weight of the bidoublet, a bound
the world average is compatible with. It is in effect the
Standard Model's metastability during inflation at that history's Hubble rate, with the benchmark entering through one
effective curvature coupling: a one-sided condition on declared inputs, shared by any model with the same history and
coupling, not a consequence of the geometry, and it lowers no count~\cite{Record}.
% [R: test_thm_nnlo_2026-11-26/REFEREE_THM2.txt l.6-7, m3 (no dispositions file); strip_predictions_sp_2026-11-28/DISPOSITIONS_SP.txt RESULT (band 172.61-172.92 over the sampled points)]
What a dynamics would have to supply to shorten Table~\ref{led:tab:inputs} is the subject of Section~\ref{sec:supply}, and
```

### T7. [THM2-DEPENDENT] Conclusion, "What it predicts" (l. 5192-5193) [M3]

Anchor (two lines):
```
global form has a falsifier, any \(R\)-odd state at any mass, such as a superpartner; it tests a declared input, not the
geometry.
```
Replace with:
```latex
global form has a falsifier, any \(R\)-odd state at any mass, such as a superpartner; it tests a declared input, not the
geometry. The light-Higgs benchmark built on the declared vacuum, with its added items and a declared inflationary
history, bounds the top-quark mass from above; the bound is in effect the Standard Model's metastability during
inflation at that history's Hubble rate, the world average is compatible with it, and it tests the declared history,
not the geometry.
```

### T8. [THM2-DEPENDENT] Bibliography: the four-loop reference cited in T3 [S4]

Anchor (the end of the `Buttazzo2013` bibitem, l. 5974):
```
\doi{10.1007/JHEP12(2013)089}.
```
Replace with:
```latex
\doi{10.1007/JHEP12(2013)089}.
\bibitem{Marquard2015} P.~Marquard, A.~V.~Smirnov, V.~A.~Smirnov, M.~Steinhauser, \emph{Quark mass relations to four-loop order in perturbative QCD}, Phys.\ Rev.\ Lett.\ 114 (2015) 142002, \arxiv{1502.01030}, \doi{10.1103/PhysRevLett.114.142002}.
```
*Not yet INSPIRE-checked (no network call made here). Before applying, run `tools/inspire_bib.py` and then
`tools/assemble_bib.py`, which re-sorts the list by first citation. The DOI follows the journal's standard pattern and
has not been verified.*

---

## 3. Not proposed (deliberately)

- Table `led:tab:inputs`, the abstract, §1 and the one-sentence summary: no input or count changes.
- The first paragraph of Remark `sign:neutral` ("and no sextet"): it describes the 1296-point grid, which was run without
  the sextet. B1 says where the sextet was computed.
- The VC/IH/IH-R row of `tests:table`: it records the frozen two-loop result and stays. Once T4 is applied the THM row
  sits two rows below it.
- Part V: unchanged here. The `decl:sub:benchmark` option is the author's call (§0).
- The 19-23 Nov items still not in BIG, and the vacuum-selection theorem: outside this brief.

## 4. Notes for the referee

1. B4's 9.7 % is BS1(a), at Λ_b = 1.5×10¹⁵ GeV. The window factors were computed at λ_N = 100; the windows at λ_N = 1 were
   not checked by FG_SX's referee.
2. B4's LD range 125.0-125.4 GeV combines the m_R pair with treatment (b) at 0.5 and 2 m_R. LD-RI 125.50/126.07/126.29 gives
   125.5-126.3.
3. B8 (S8): the requirement range (−0.048 to +0.003) and the undecided verdict are from SPEC_ENTRY S8 / DISPOSITIONS_ENTRY M3.
   125.347 GeV is called a matched mass, as DISPOSITIONS_XI has it.
4. Table `sup:tab:closures` sits in the source before the enumerate, so that it floats before the Conclusion.
5. B8's SPEC_ENTRY source has been modified in the working tree since the last commit (`git status`: M), with no
   referee re-read.

## 5. Checks done on this revision

- A script applied the edits to two scratch copies in the session's scratchpad. **Build A** used B1-B12 only. **Build B**
  used B1-B12, then T1-T8. Each anchor was unique when applied. Neither copy is in the repository.
- In both copies lines 1-2798 are byte-identical to `big.tex`: S8's ranges and the preamble are unaffected.
- Results: see `DISPOSITIONS_WU.txt`, section "Builds", which records both builds: pdflatex three times, errors, warnings,
  undefined references, overfull boxes, page counts.
