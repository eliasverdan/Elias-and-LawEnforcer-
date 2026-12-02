# Proposed edits to `big_paper/big.tex` (28 November 2026)

*DRAFT for the main session to apply after a referee read (BRIEF_WU.txt, deliverable 2). Nothing here has been applied;
`big.tex`, the S8/S8b sources and every other existing file are untouched. Each edit gives an exact anchor (a string that
occurs once in `big.tex` as of 28 Nov, 6004 lines; uniqueness checked with `grep -cF`) and the new LaTeX. Line numbers are
those of the current file and shift once earlier edits are applied: apply bottom-up, or match on the anchors only. Every
number carries a `% [R: file]` comment for the referee; paths are relative to `spectral_route_2026-09/notes/`.*

## 0. Placement, rules, and what S8 copies

**Where the benchmark lives.** The brief points to Part V (`sec:declared`, l. 4553 ff.). The light-Higgs benchmark is not
there: the 24 Nov scripts (`tools/apply_benchmark_2026-11-24.py`, `apply_benchmark_fixes_2026-11-24.py`) put it in Remark
`sign:neutral` (Part IV, l. 3989-4131), in §`br:sub:glnt` (l. 2775-2799), Table `tests:table` (rows RK/BV/RI/LD, AA/IC,
VC/IH/IH-R, l. 5529-5552), Table `src:table` (row of Remark `sign:neutral`, l. 5725-5745) and §`br:sub:pg` (one sentence).
Part V only describes the declared vacuum with exact parity, which the benchmark does not change. So edit (a) goes into
Remark `sign:neutral` and its table rows, and Part V needs no edit. (If the author prefers a Part V home, E2's three
paragraphs can become a subsection `decl:sub:benchmark` at the end of `sec:declared`, before `\subsection{What the data say}`,
with the Remark pointing to it; the text would not change.)

**Rules kept.** Own work is cited only as `\cite{Record}`; no author conviction; GU not cited (the only GU citation stays
the existing Weinstein credit, l. 347 and 1189, untouched). External citations use keys already in BIG's bibliography
(`PDG2024`, `Buttazzo2013`). Macros used, all in BIG's preamble (l. 1-75) or standard: `\SO`, `\Spin`, `\UU`, `\Z`, `\Sym`,
`\tr`, `\file`, `\overline{\rm MS}`, `\textsf`, booktabs, tabularx, longtable, enumitem. No new macro, package or label
outside the two new ones (`sup:sub:deeper`, `sup:tab:closures`).

**S8 and the other papers that copy from `big.tex`.**
- `standalone_papers/S8_why_metrics/tools/assemble.py` replaces each `%%BIG a-b%%` marker in `tools/S8_src.tex` by lines
  a..b of `big.tex`, takes BIG's preamble (lines before `\title`), and copies bibitems by key. The ranges now in
  `S8_src.tex` are **625-802, 803-825, 833-859, 863-1107, 1161-1233, 1251-1397, 1416, 1417-1495, 1760-1800** (re-based on
  18 Nov by `tools/rebase_big_ranges_2026-11-18.py`).
- `S8b_not_supplied/tools/assemble.py` takes BIG's preamble and bibitems (no line ranges); `short_paper_2026-11/tools/
  assemble_bib.py` takes bibitems only.
- **Every edit below lies after line 2775**, so lines 1-1800 stay byte-identical and **no S8 range moves or changes
  content**; the preamble is not touched; no bibitem is added or changed (the optional reference in E2 note 4 would be a
  new bibitem that S8, S8b and SHORT pick up only if they cite it, which they do not). After applying, re-run S8's
  `assemble.py` and diff `S8.tex` as on 18 and 24 Nov.

**Numbers.** All from the record's dispositions files, except the top-mass relation, which has **no dispositions file**: it
rests on `test_thm_nnlo_2026-11-26/REFEREE_THM2.txt`, whose corrected central value supersedes the report's 172.45 GeV; that
folder is another session's work and is **uncommitted**. The referee of these edits should see that file.

---

## (a) The benchmark update

### E1. Remark `sign:neutral`: the sextet was computed after all (l. 4002)

Anchor (unique):
```
Remark~\ref{sign:loops} enters through the sextet part of E; with the sextet the running was not computed. The
```
Replace with:
```latex
Remark~\ref{sign:loops} enters through the sextet part of E; with the sextet the running was computed only in the
record's running and at the points of the benchmark below, where D5 stays first (see below). The
```

### E2a. Remark `sign:neutral`: the IH-R top-quark sentence is a two-loop statement (l. 4117)

Anchor (unique):
```
choice, and would need a top quark about \(0.2\)~GeV (\(0.7\sigma\)) lighter than the central value (Checks~IH
```
Replace with:
```latex
choice, and with two-loop Standard Model running would need a top quark about \(0.2\)~GeV (\(0.7\sigma\)) lighter than
the central value, a statement that a later evaluation at higher order revises (below) (Checks~IH
```
*Reason: IH-R's 172.37 GeV used two-loop running; Test THM2 (three loops plus the computed four-loop QCD term) puts the
edge at 172.63 GeV, above the world average (E2b, third paragraph).*

### E2b. Remark `sign:neutral`: three new paragraphs after the inflation paragraph (l. 4121)

Anchor (unique):
```
threshold, or curvature couplings about \(20\%\) from \(\tfrac16\), would keep it. None of these checks lowers the count.
```
Replace with the anchor followed by (blank line, then):
```latex
threshold, or curvature couplings about \(20\%\) from \(\tfrac16\), would keep it. None of these checks lowers the count.

The record then dropped the premise that excludes the colour sextet \((\mathbf6,\mathbf1,\mathbf1)\), which with the two
decuplets and the \((\mathbf{15},\mathbf2,\mathbf2)\) fills a multiplet of dimension \(126\) of \(\SO(10)\), and put one
sextet in the decuplets' norm~\cite{Record}. D5 and its mirror stay the lowest pair found at every point run, and the
sextet is not tachyonic. What changes is the scale. At the benchmark's \(\Lambda_b\) the sextet raises \(M_{W_R}\) by
\(9.7\%\), and under the record's criterion for the band of \(M_{W_R}\) the window of starting scales moves down rigidly,
by a factor \(0.79\)--\(0.81\) with one sextet and \(0.65\)--\(0.67\) with one on each side. So excluding the sextet hid a
shift of scale, not a failure of the selection.
% [R: fibre_group_start_2026-11-25/DISPOSITIONS_FG_SX.txt l.32-47 (SEL-HOLDS, SX-SCALE-SHIFT, SX-2 table);
%     benchmark_sextet_bs_2026-11-25/DISPOSITIONS_BS.txt l.8-9 (BS1(a): +9.7 %, sextet at 0.820 M_WR, no tachyon)]
With \(\Lambda_b\) re-declared at \(1.375\times10^{15}\)~GeV the point keeps \(M_{W_R}=1.144\,m_R\), with D5 and its mirror
the lowest of \(127\) starts, a Higgs mass of \(124.95\)~GeV, \(123.99\)--\(125.90\)~GeV over the record's variation rows,
and the neutrino fit of the \(124.75\)~GeV point with its Majorana couplings unchanged; the margin at the top of the
scale row narrows from \(0.37\) to \(0.17\)~GeV. The record adopts this point, H\(_b\), as its benchmark. Its results
assume that sextet number is conserved, which keeps the quartic couplings linear in the sextet at zero; that replaces
the premise of no sextet by another premise, and no item is added: seven remain hard (Test~BS).
% [R: DISPOSITIONS_BS l.10, l.49-52 (H_b: Lambda_b 1.3750e15, BS2H-PASS, M_h 124.95, V0-V7 123.99-125.90, 127 starts,
%     M_WR 1.144 m_R, N6 to 0.013 %, scale row 128.03 GeV = 0.17 inside vs K1 0.37); l.15-20, l.46 (sextet number);
%     l.60-62 (no item beyond K1's; 7 hard). Hard count: added_items_reaudit_aar_2026-11-24/DISPOSITIONS_AAR.txt
%     (T_hard = 7, with the 25 Nov decision folding the rule setting into the mixing)]
At H\(_b\) the matchings beyond one loop hold as at the first point: \(123.3\)--\(125.2\)~GeV at fixed two-loop order
along the tree light direction, with the thinnest margin \(1.13\)~GeV, \(125.0\)--\(125.4\)~GeV along the one-loop light
direction, and \(124.8\)--\(126.0\)~GeV with the improved matching. The light doublet is again tachyonic during inflation,
and whether the history survives inflation is again undecided at the record's precision: the improved matching passes
at two of its three scale choices and fails at the third by \(0.14\)~GeV. That D5 survives the reheating, shown at the
first point, was not rechecked with the sextet~\cite{Record}.
% [R: benchmark_sextet_riders_2026-11-26/DISPOSITIONS_RIDERS.txt l.9-17 (BV-HOLDS 123.33-125.15, margin 1.13 at 2 m_R;
%     LD 125.04/125.35 at m_R, 125.28 at 0.5 m_R, 124.96 at 2 m_R; RI aligned 125.52/125.97/124.81; VC-H m^2/H^2 -0.410;
%     IH-MARGINAL; IHR-MARGINAL: k=1/2 fails by 0.136 GeV, k=1,2 pass by +0.47, +0.65); l.34 (VC-T-SAFE not verified)]

One point says little about how much the accommodation depends on its weights. Write the boundary quartic as
\((\sqrt{\lambda_N}\,A+\sqrt{p_F}\,F+\sqrt{p_S}\,S)^2\), with \(A\), \(F\) and \(S\) the squared norms of the decuplets,
the bidoublet and the \((\mathbf{15},\mathbf2,\mathbf2)\); at H\(_b\), \(\lambda_N=1\), \(p_F=0.3\) and \(p_S=0.9\). With
\(\lambda_N=1\), the up--down mixing held, the fit to the third family re-solved and the vacuum searched at each of \(160\)
points, the record mapped the plane of \(p_F\) and \(p_S\) (Test~WR)~\cite{Record}. Read by the benchmark's seven flags,
the point works on one connected region, about \(0.14\le p_F\le0.44\) and \(0.55\le p_S\le1.45\), with one corner the grid
did not close. Read by the stricter standing, with every variation row also inside the window, it works on a strip,
\(p_F\approx0.18\)--\(0.33\) for \(p_S\approx0.95\)--\(1.45\), narrowing to \(0.27\)--\(0.33\) at \(p_S=0.9\), with no point
below \(p_S\approx0.87\): about a quarter of the first region. H\(_b\) lies at the strip's lower tip, and the weight of the
bidoublet is the tight number; equal weights for the \((\mathbf{15},\mathbf2,\mathbf2)\) and the decuplets,
\(p_S=\lambda_N\), lie inside the strip. Equal weights for the bidoublet and the \((\mathbf{15},\mathbf2,\mathbf2)\) can
pass the flags, with a Higgs mass of \(123.19\)~GeV at \(p_F=p_S=0.575\), but miss the standing there by \(4.8\)~GeV, and
the norm that does not see the multiplets at all, \(p_F=p_S=\lambda_N\), fails, with \(111.6\)~GeV. So the accommodation
holds on a region of declared weights rather than at one tuned point, and that region excludes the shape-neutral norm
over all the scalars. The map was made at \(\lambda_N=1\) with the portals at one, and the matchings beyond one loop, the
inflation checks and the neutrino side were not rerun on it.
% [R: H_b weights: status_summary_2026-11-25/NOTE.md l.48 and SPEC_ENTRY.md S3 for the form; DISPOSITIONS_WR l.14-33:
%     160 grid points; R-FLAGS ~pF 0.14-0.44 (to 0.5 at pS 0.7) x pS 0.55-1.45 + open corner (M1); R-STANDING pF ~0.18-0.33
%     for pS ~0.95-1.45, 0.27-0.33 at pS 0.9, floor ~0.87; H_b at tip, margin +0.17; area ratio 0.25-0.27 (upper bound);
%     tie (0.3, 1.0) WORKS-STANDING; (0.575, 0.575) WORKS-FLAGS, M_h 123.19, misses standing by 4.8 GeV; (1, 1) M_h 111.6;
%     l.41-42 NOT RUN list]

The benchmark's history gives one relation among measured quantities. During inflation the benchmark enters only
through the light doublet's effective curvature coupling, so survival becomes in effect the Standard Model's
metastability during inflation at the history's Hubble rate. With three-loop Standard Model running, the matching
of~\cite{Buttazzo2013}, the computed four-loop QCD term of the relation between the pole and \(\overline{\rm MS}\) top
masses, and the measured Higgs mass, it reads \(M_t\le M_t^*\), with
\(M_t^*=172.63+0.368\,(\alpha_s-0.1180)/0.001\)~GeV and an uncertainty of about \(0.36\)~GeV, of which \(0.15\)~GeV is
theory and most of the rest comes from \(\alpha_s\); the world average \(M_t=172.57\pm0.29\)~GeV~\cite{PDG2024} lies
\(0.06\)~GeV below the edge (Test~THM2; an evaluation at two loops, Test~THM, was undecided)~\cite{Record}. This is a
one-sided bound, not a value of \(M_t\). It holds on the declared history, with \(H=6.75\times10^9\)~GeV, sixty e-folds and
the effective curvature coupling of the first point, about \(-0.05\), not on the geometry, and a small-field inflaton whose
mass is at least \(4.3\) times the Hubble rate removes it. The evaluation was refereed once, and the referee's insertion
of the computed four-loop term moved its central value by \(0.18\)~GeV; it was not repeated with the curvature coupling
of H\(_b\). The data are compatible with the bound, which confirms nothing, and the count does not fall. Neither does it
with the sextet, which replaces one premise by another, or with the map, which measures where the declared weights may
lie without fixing them.
% [R: test_thm_nnlo_2026-11-26/REFEREE_THM2.txt l.4-8 (THM2-PREDICTS; M_t* = 172.63 + 0.368 (alpha_s - 0.1180)/0.001;
%     sigma_th ~0.15, sigma_tot ~0.36; M_t* - 172.57 = +0.06), l.29-33 (budget; alpha_s item 0.326), l.39-41 (M1: central
%     +0.18 GeV), l.58-59 (m1: PDG 2024 values), l.63-67 (m3: one-sided bound, conditional on H = 6.75e9, xi_eff ~ -0.05,
%     N_e = 60). NO DISPOSITIONS FILE; report REPORT_THM2.txt still says 172.45 (superseded); folder uncommitted.
%     Scope sentence and small-field inflaton: REPORT_THM2.txt l.8-10. THM: test_thm_2026-11-26/REPORT_THM.txt l.6-14
%     (THM-UNDECIDED, unrefereed). Benchmark enters only through xi_eff: REPORT_THM.txt l.27-31 (unrefereed).]
```

Notes on E2b for the referee:
1. "\(9.7\%\)" is BS1(a), at the old Λ_b = 1.5×10¹⁵ GeV; FG_SX's "about 9 %" (one point per Λ_b in the GL-W window) agrees.
2. "the matchings beyond one loop hold as at the first point" compares the riders' labels (BV-HOLDS, LD-HOLDS, RI-HOLDS) with
   K1's. The LD range 125.0-125.4 combines the m_R pair and treatment (b) at 0.5 and 2 m_R.
3. `PDG2024` is used because THM2 used the PDG 2024 averages (REFEREE_THM2 m1). BIG also carries `PDG2026`; if the 2026
   averages differ, the 0.06 GeV sentence must be recomputed, not just re-cited. **Unresolved here.**
4. Optional: cite the four-loop term at source, Marquard, Smirnov, Smirnov, Steinhauser, PRL 114 (2015) 142002,
   arXiv:1502.01030 (fetched and read by THM2's referee, REFEREE_THM2 V1). That needs a new bibitem, to be INSPIRE-checked
   with `tools/inspire_bib.py`; S8, S8b and SHORT would not pick it up (they copy only keys they cite).
5. H\(_b\) is a new name in BIG; the 124.75 GeV point stays unnamed ("the first point"), as BIG has it now.

### E3. §`br:sub:glnt`: one sentence for the sextet point (l. 2799)

Anchor (unique):
```
keep it (Checks~VC, IH and~IH-R)~\cite{Record}.
```
Replace with:
```latex
keep it (Checks~VC, IH and~IH-R)~\cite{Record}. At the point adopted after the colour sextet was included the same holds,
and on this history the measured masses put a one-sided bound on the top-quark mass (Remark~\ref{sign:neutral}).
```

### E4. Table `tests:table`: four rows after VC/IH/IH-R (l. 5552)

Anchor (unique; the last line of the VC/IH/IH-R row):
```
\ref{br:sec:thermal}, \ref{sec:sign}\\
```
Replace with the anchor followed by:
```latex
\ref{br:sec:thermal}, \ref{sec:sign}\\
V-6, BS\(^\dagger\)\newline 25--26~Nov & Does the selection survive the colour sextet; does the benchmark hold with it? &
V-6: SEL-HOLDS and SX-SCALE-SHIFT: D5 first at every point run; the window of \(\Lambda_b\) moves down by
\(\times0.79\)--\(0.81\) (one sextet) or \(\times0.65\)--\(0.67\) (one on each side). BS: BS-PASS, \(M_{W_R}\) \(+9.7\%\)
at the benchmark's \(\Lambda_b\), \(1.1445\,m_R\) at \(1.375\times10^{15}\)~GeV; there BS2H-PASS, joint with the neutrino
fit at once, \(124.95\)~GeV (H\(_b\), adopted); sextet number assumed & \ref{sec:sign}\\
% [R: DISPOSITIONS_FG_SX l.32-41; DISPOSITIONS_BS l.8-10, l.49-52]
BV, LD, RI, VC-H, IH, IH-R at H\(_b\)\(^\dagger\)\newline 26~Nov & Do the later checks hold with the sextet? & BV-HOLDS,
\(123.33\)--\(125.15\)~GeV; LD-HOLDS; RI-HOLDS; the light doublet tachyonic in inflation; IH-MARGINAL; IHR-MARGINAL,
one scale choice failing by \(0.14\)~GeV. No label changes against the first point; that D5 survives the reheating
was not rechecked & \ref{sec:sign}\\
% [R: DISPOSITIONS_RIDERS l.9-17, l.34]
WR\(^\dagger\)\newline 27~Nov & On which weights of the bidoublet and of the \((\mathbf{15},\mathbf2,\mathbf2)\) does H\(_b\)
work? & By the flags, one region, \(p_F\approx0.14\)--\(0.44\), \(p_S\approx0.55\)--\(1.45\) (one corner open); with
the standing, a strip, \(p_F\approx0.18\)--\(0.33\), \(p_S\approx0.9\)--\(1.45\), with H\(_b\) at its tip; at
\(\lambda_N=1\), the mixing held; the shape-neutral norm \(p_F=p_S=\lambda_N\) fails (\(111.6\)~GeV) & \ref{sec:sign},
\ref{sec:supply}\\
% [R: DISPOSITIONS_WR l.14-33]
THM, THM2\(^\dagger\)\newline 26~Nov & Does the benchmark's declared history bound the top-quark mass? & THM:
UNDECIDED at two loops (uncertainty \(0.67\)~GeV). THM2: PREDICTS as corrected by its referee,
\(M_t\le172.63+0.368\,(\alpha_s-0.1180)/0.001\)~GeV, uncertainty about \(0.36\)~GeV; a one-sided bound on the declared
history, not on the geometry & \ref{sec:sign}, \ref{sec:ledger}\\
% [R: test_thm_2026-11-26/REPORT_THM.txt l.6-14 (unrefereed); test_thm_nnlo_2026-11-26/REFEREE_THM2.txt l.4-8 (no
%     dispositions file)]
```
*Daggers: all four take from the fibre only what a generic left-right-symmetric Pati-Salam model has, like the other
gauge-loop rows. THM's date is its freeze (12:50Z), THM2's 13:02Z, both 26 Nov.*

### E5. Table `src:table`: sources for (a) and (b)

E5a. Anchor (unique; l. 5744-5745, two lines):
```
\file{N/inflation_ri_ihr_2026-11-24/}, each with its \file{NOTE.md}, read with its dated riders, and its dispositions file, which
takes precedence.\\
```
Replace with:
```latex
\file{N/inflation_ri_ihr_2026-11-24/}, each with its \file{NOTE.md}, read with its dated riders, and its dispositions file, which
takes precedence. For the sextet, the point H\(_b\), its map and the top-mass bound (25--28~Nov):
\file{N/fibre_group_start_2026-11-25/}, \file{N/benchmark_sextet_bs_2026-11-25/},
\file{N/benchmark_sextet_riders_2026-11-26/} and \file{N/weight_region_wr_2026-11-27/}, each with its dispositions file,
which takes precedence; \file{N/test_thm_2026-11-26/} and \file{N/test_thm_nnlo_2026-11-26/}, the latter with
\file{REFEREE_THM2.txt}, which supersedes its report's central value.\\
```

E5b. Anchor (unique; l. 5794):
```
\file{standalone_papers/S7_specification/DISPOSITIONS2_S7_2026-11-16.txt}.\\
```
Replace with the anchor followed by:
```latex
\file{standalone_papers/S7_specification/DISPOSITIONS2_S7_2026-11-16.txt}.\\
Section~\ref{sup:sub:deeper} and Table~\ref{sup:tab:closures} & \file{N/entry_spec_2026-11-27/SPEC_ENTRY.md} with
\file{DISPOSITIONS_ENTRY.txt} and its addenda, which take precedence; \file{N/fibre_group_start_2026-11-25/},
\file{N/rotated_form_rf_2026-11-26/} (also for \file{N/top_down_planck_td_2026-11-26/}),
\file{N/u16_start_test_2026-11-26/}, \file{N/curvature_coupling_xi_2026-11-26/}, \file{N/strong_sector_ss_2026-11-27/},
\file{N/low_gravity_scale_lg_2026-11-27/}, \file{N/weighted_square_sq_2026-11-27/} and
\file{N/bidoublet_weight_hb_2026-11-28/}, each refereed, with its dispositions file, which takes precedence; the notes of
26~Nov collected in \file{N/start_origin_round_2026-11-26/NOTE.md}, unrefereed.\\
```

---

## (b) New subsection in `sec:supply`: "What a deeper theory must supply"

### E6. Insert at the end of `sec:supply`, after §`sup:sub:open` and before `\section{Conclusion}` (l. 5152)

*Placement constraint:* SHORT cites `\cite[Sec.~23.4]{Big}` for §`sup:sub:open` (short_paper_2026-11/short.tex, "breaking
in one step, which is an open premise"). Inserting the new subsection before §`sup:sub:open` would renumber it 23.5 and
break that citation; inserting it after keeps 23.4 and makes the new one 23.5. The new table becomes Table 11 and moves
`tests:table` and `src:table` from 12, 13 to 13, 14; no other paper cites those two by number (checked: SHORT, S7, S8,
S8b cite only Tables 1 and 10).

Anchor (unique):
```
\section{Conclusion}\label{sec:conclusion}
```
Replace with the following block, then the anchor unchanged:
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
under the gauged \(\Z_3\) only the \(\UU(8,8)\) square survives, \(p_F=p_S=\lambda_N\), which fails; the
Peccei--Quinn couplings are forbidden; \ref{sup:S:shape}, \ref{sup:S:pq}, \ref{sup:S:charges} & no count
change\\\addlinespace[2pt]
% [R: DISPOSITIONS_RF_TD l.6-33]
A start at the Planck mass, run down & a start where gravity sets it & the absolute shape and two
Peccei--Quinn-charged bidoublet directions are not suppressed by the running; \ref{sup:S:scale} & closed\\\addlinespace[2pt]
% [R: DISPOSITIONS_RF_TD l.35-45]
A start symmetric under \(\UU(16)\) on one family & D5 first over a range of the second invariant & where the scale is in
the band, D5 is at the edge of its selection; \ref{sup:S:shape} & does not relax the start\\\addlinespace[2pt]
% [R: start_origin_round_2026-11-26/NOTE.md l.24 (U16 refereed, corrections applied)]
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
differently; \ref{sup:S:shape}, \ref{sup:S:weights} & closed\\\addlinespace[2pt]
% [R: DISPOSITIONS_HB VERDICT l.31-36]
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
\item\label{sup:S:sign} \emph{Sign and rank.} A quartic induced by a fermion loop that is blind to the flavour of a family is
a positive single trace, which prefers maximal rank and makes D5 the worst direction; this is proved near the critical
coupling. A bosonic sector coupled to the scalars only through their norm induces the square of the norm with the wrong
sign, by an unrefereed scoping. A route must say which of these it evades, and how.
% [R: strong_sector_ss_2026-11-27/DISPOSITIONS_SS.txt l.12-16; SPEC_ENTRY S2 (bosonic statement unrefereed at source)]
\item\label{sup:S:shape} \emph{Shape.} Within each multiplet the start depends only on the norm, to the tolerance of
Remark~\ref{sign:neutral}. Across the multiplets the weights lie in the strip mapped there,
\(p_F/\lambda_N\approx0.18\)--\(0.33\) and \(p_S/\lambda_N\approx0.9\)--\(1.45\), or in the wider region of the flags with
the fit re-solved. The norm that does not see the multiplets, \(p_F=p_S=\lambda_N\), fails, and a start symmetric under
\(\UU(16)\) on one family keeps D5 first only where its scale is outside the band of \(M_{W_R}\), or at the edge of its
selection where the scale is in it.
% [R: DISPOSITIONS_WR l.18-33 and CONSEQUENCES l.38-40 (pF/lambda_N ~0.18-0.33, pS/lambda_N ~0.9-1.45, at lambda_N = 1);
%     SPEC_ENTRY S3-a (tolerance 2.90e-3), S3-c; u16_start_test_2026-11-26/REPORT_U16.txt via start_origin NOTE l.24]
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
doublet no lower than survival requires, about \(-0.013\) at H\(_b\)'s fixed-order Higgs mass, where the declared history
has about \(-0.04\).
% [R: DISPOSITIONS_RF_TD l.36 (pole 0.295-0.308 e-fold above Lambda_b); SPEC_ENTRY S8 (incl. xi_req -0.0132 at
%     M_h 125.347, declared -0.0398); cp_premise_scoping_cps_2026-11-25/DISPOSITIONS_CPS.txt; DISPOSITIONS_LG M1;
%     curvature_coupling_xi_2026-11-26/DISPOSITIONS_XI.txt l.9]
\item\label{sup:S:uv} \emph{Ultraviolet.} The strict reading excludes every supersymmetric completion and the type~II and
type~I constructions with branes (Section~\ref{sup:sub:conditions}). A route that draws the per-multiplet form from gravity
or another ultraviolet sector must say what protects that global symmetry to the tolerance of~\ref{sup:S:shape}.
% [R: SPEC_ENTRY S9; k2_uv_screen_2026-10-11/NOTE.md s.8 (as cited there)]
\item\label{sup:S:count} \emph{Count.} The route states what it removes and what it adds. Progress is a net fall, a
prediction that a generic left--right-symmetric Pati--Salam model with the same fields lacks, or a relation among
independently measured quantities; a swap is graded as a swap.
% [R: SPEC_ENTRY S10]
\end{enumerate}

Of these, \ref{sup:S:shape} is the sharpest, and within it the weight of the bidoublet. The bidoublet lies in the
\(\mathbf{10}\) of \(\Sym^2\) of the half-spin module of \(\Spin(6,4)\), the decuplets and the
\((\mathbf{15},\mathbf2,\mathbf2)\) in the \(\mathbf{126}\), and no structure tested relates its weight to theirs. The
square of one form invariant under \(\Spin(6,4)\) gives \(p_S=\lambda_N\), inside the strip, with portals of one, but leaves
\(p_F/\lambda_N\) equal to a free ratio of the kinetic constants of the two pieces; counted uniformly that ratio is one,
outside the strip, and at the portals' edge both Peccei--Quinn couplings are forbidden. A route that gave
\(p_F/\lambda_N\) between about \(0.18\) and \(0.33\) by structure, with the portals and the sign of a square, would be the
first to meet \ref{sup:S:shape} and~\ref{sup:S:weights} together; none of those tried does.
% [R: bidoublet_weight_hb_2026-11-28/DISPOSITIONS_HB.txt l.11-14, S2, MINOR (PQ forbidden at the edge), VERDICT l.31-36;
%     DISPOSITIONS_FG_SX l.21-23 (Phi in the 10, not the 126); DISPOSITIONS_RF_TD (Sym^2(16) = 10 + 126); DISPOSITIONS_WR]

The routes tried on 25--28~November are in Table~\ref{sup:tab:closures}~\cite{Record}. None lowers the count: the inputs
of Table~\ref{led:tab:inputs} and the benchmark's seven hard items stand.
```
Notes on E6 for the referee:
1. The ten conditions are condensed from SPEC_ENTRY.md, which was refereed once (3 MUST, 6 SHOULD, 9 MINOR, applied); the
   revision itself was not re-read (DISPOSITIONS_ENTRY l.3-4). SPEC_ENTRY §4 ("the joint region has never been measured")
   is stale since WR; S3-b already says so. The draft follows S3-b.
2. "(S8) ... about −0.013 at H_b's fixed-order Higgs mass": SPEC_ENTRY S8 attributes 125.347 GeV to H_b's fixed-order M_h
   and cites XI's note l.21; DISPOSITIONS_XI l.9 gives the requirement "at matched M_h 125.347 GeV (IH's own code)" without
   naming the point. XI's NOTE l.21 says "At the adopted point (M_h 125.347 GeV)" and l.103 runs H_b's own couplings, so
   the point is H_b; the value is confirmed by the dispositions, the point only by the note.
3. Condition (S9) cites §`sup:sub:conditions`, where BIG already states the K2 screen; it does not cite S7.
4. Table: `[tp]` like Table `led:tab:inputs`, placed in the source before the enumerate so that it floats to the page
   after the subsection's start and before the Conclusion (placed after the closing paragraph it drifted past the
   Conclusion's first page in the test build). The dash cell `\(-\)` can be "none".
5. The record's labels (FG, RF, TD, U16, XI, SS, LG, SQ, HB) are left out of the table to match BIG's style in prose; add
   them in brackets if the referee prefers traceability in the text itself.

---

## (c) Ledger, open questions and conclusion (count unchanged)

### E7. §`sup:sub:open`, second problem (l. 5130)

Anchor (unique):
```
wrong doublet sign, and a light up-type doublet at D5 only with added declared couplings (Remark~\ref{sign:neutral}). The third is flavour and the number of
```
Replace with:
```latex
wrong doublet sign, and a light up-type doublet at D5 only with added declared couplings (Remark~\ref{sign:neutral});
Section~\ref{sup:sub:deeper} states what such a start must deliver, the weight of the bidoublet first. The third is flavour and the number of
```

### E8. Remark `led:rem:kinds` (l. 4869)

Anchor (unique):
```
so the list does not shorten.
```
Replace with:
```latex
so the list does not shorten. Mapping the region of weights on which they do so (Remark~\ref{sign:neutral}) does not change
this: it measures where the declared weights may lie and fixes none of them.
```

### E9. §`led:sub:predicted` (l. 4922)

Anchor (unique):
```
What a dynamics would have to supply to shorten Table~\ref{led:tab:inputs} is the subject of Section~\ref{sec:supply}.
```
Replace with:
```latex
The light-Higgs benchmark of Remark~\ref{sign:neutral} adds one relation among measured quantities: for its declared history
to survive inflation the top quark must satisfy \(M_t\lesssim172.6\)~GeV at the central \(\alpha_s\), which the world average
meets. It is a one-sided bound that rests on the benchmark's added items and on a declared inflationary history, not a
consequence of the geometry, and it lowers no count~\cite{Record}.
% [R: test_thm_nnlo_2026-11-26/REFEREE_THM2.txt l.6-7, m3 (no dispositions file)]
What a dynamics would have to supply to shorten Table~\ref{led:tab:inputs} is the subject of Section~\ref{sec:supply}, and
what a start of the gauge loops would have to supply, of Section~\ref{sup:sub:deeper}.
```

### E10. Conclusion, "What is declared" (l. 5185)

Anchor (unique):
```
lower the count of declared inputs or predict what a generic model does not (Section~\ref{sec:supply}).
```
Replace with:
```latex
lower the count of declared inputs or predict what a generic model does not (Section~\ref{sec:supply}). For the start of
the gauge loops the record states the conditions in detail; the sharpest is a structural reason for the weight of the
bidoublet in the boundary quartic, which the benchmark needs between about \(0.18\) and \(0.33\) of the overall coupling
(Section~\ref{sup:sub:deeper}).
% [R: DISPOSITIONS_WR CONSEQUENCES l.38-40]
```

### E11. Conclusion, "What it predicts" (l. 5192-5193)

Anchor (unique; two lines):
```
global form has a falsifier, any \(R\)-odd state at any mass, such as a superpartner; it tests a declared input, not the
geometry.
```
Replace with:
```latex
global form has a falsifier, any \(R\)-odd state at any mass, such as a superpartner; it tests a declared input, not the
geometry. The light-Higgs benchmark built on the declared vacuum gives, on a declared history and with its added items, a
one-sided bound on the top-quark mass that the world average meets; it tests the benchmark, not the geometry.
```

### Not proposed (deliberately)

- Table `led:tab:inputs`, the abstract, §1 and the one-sentence summary: no input or count changes, so no edit. (The (i)
  row's "a light electroweak doublet only with added couplings" stays true.)
- Remark `sign:neutral`'s first paragraph ("and no sextet"): it describes the 1296-point grid, which was run without the
  sextet; E1 says where the sextet was computed.
- Part V (`sec:declared`): unchanged (see §0).
- The 19-23 Nov items the 24 Nov README lists as "not yet in BIG" (MP-SC, HSM, NP2, SO, the Higgs premise screen, HC, HA, CB,
  MD) and the vacuum-selection audit's theorem (tr M_V⁴ maximiser for 0 < g_R²/g_4² < 6; no dispositions file): outside
  this brief; a separate pass could add the theorem to Remark `sign:loops`.

## Checks done on this draft

- Every anchor above occurs exactly once in the current `big.tex` (checked by a script that applied all 13 edits, E1-E11
  with E2a/b and E5a/b, to a scratch copy in the session's scratchpad; the copy is not in the repository).
- Lines 1-2774 of the scratch copy are byte-identical to `big.tex`; S8's `%%BIG` ranges (max 1800) and BIG's preamble are
  unaffected; no bibitem changed.
- New labels: `sup:sub:deeper`, `sup:tab:closures`, `sup:S:scale` ... `sup:S:count` (ten); none exists in `big.tex` now.
- **Test build of the scratch copy** (`pdflatex` three times, MiKTeX): no errors, no LaTeX warnings, no undefined
  references, no overfull boxes; 126 pp (BIG now 121; the log of 24 Nov says 121). Numbering: §`sup:sub:open` stays 23.4
  (SHORT's citation holds), the new subsection is 23.5 (p. 99), Table `sup:tab:closures` is Table 11 on p. 100 before the
  Conclusion (p. 101), `tests:table` and `src:table` become 13 and 14. Remark `sign:neutral` stays 18.19 (S7/S8b cite
  "Rem. 18.19"; its content grows, its number does not). Pages 78-79 and 99-100 were inspected as rendered.
- In the table the condition references are written "; (S1), (S4)" to avoid double parentheses from `ref=(S\arabic*)`.
