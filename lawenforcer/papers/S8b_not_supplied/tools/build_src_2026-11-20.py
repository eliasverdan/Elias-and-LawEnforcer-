"""One-time builder of tools/S8b_src.tex (20 Nov 2026) from the blocks that tools/restructure_2026-11-20.py of S8
moved out of S8 (raw/*_conv.tex). After this run, tools/S8b_src.tex is the source to edit; do not re-run over edits.
Every replacement below must match exactly once; the script stops otherwise.
Run: py -3.11 tools/build_src_2026-11-20.py   (from the S8b folder)
"""
import pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
RAW = ROOT / 'raw'
S8SRC = (ROOT.parent / 'S8_why_metrics' / 'tools' / 'S8_src.tex').read_text(encoding='utf-8')


def blk(name):
    return (RAW / f'{name}_conv.tex').read_text(encoding='utf-8')


def rep(text, old, new, regex=False, count=1):
    if regex:
        n = len(re.findall(old, text))
        if n != count:
            print('REGEX matched', n, 'times:', old[:70]); sys.exit(1)
        return re.sub(old, new, text)
    n = text.count(old)
    if n != count:
        print('STRING matched', n, 'times:', old[:70]); sys.exit(1)
    return text.replace(old, new)


ref_pat = re.compile(r'(\w+)~\\ref\{([^}]+)\}((?:\([ivx]+\))?)')


def conv_s8(text, keep=()):
    return ref_pat.sub(lambda m: m.group(0) if m.group(2) in keep else
                       f'{m.group(1)}~%%S8:{m.group(2)}%%{m.group(3)} of~\\cite{{SEight}}', text)


VERT = '%%S8:scope:prop:vertical%%'

# ---- blocks with their context fixes ----
B1 = blk('B1_connection')
B1 = rep(B1, 'The fourth step can be made precise for the bundle of metrics itself.',
         'The fourth of the steps that separate a symmetry of the fibre from a gauge theory~\\cite[Sec.~'
         '%%S8:scope:sub:gauge%%]{SEight}, that the connection and its dynamics are not part of the metric, can be made '
         'precise for the bundle of metrics itself.')

B2 = blk('B2_readings')
B2 = rep(B2, 'supplies the flux, by~(vi).', 'supplies the flux, by Proposition~\\ref{cmp:prop:vertical}(vi).')
B2 = rep(B2, 'What is shown here is that', 'What~\\cite{SEight} shows is that')
B2 = rep(B2, 'by the results quoted in the previous subsection the metric', 'by Section~\\ref{sec:connection} the metric')
B2 = rep(B2, r'Parts \(i\)--\(iii\) and~\(v\) of the proposition were suggested by a reader\s+of an earlier draft\. '
             r'The statements about an independent connection are standard; the reading is ours\. The\s+proposition '
             r'and the table of eight structures have had one independent check~\\cite\{Record\}\.',
         r'The statements about an independent connection are standard; the reading is ours. The table of eight '
         r'structures has had one independent check~\\cite{Record}.', regex=True)

B3 = blk('B3_fermion_remarks')
parts = [p for p in re.split(r'(?=\\begin\{remark\}\[)', B3) if p.strip()]
if len(parts) != 4:
    print('B3 split into', len(parts)); sys.exit(1)
R_OP, R_SEL, R_FREE, R_WL = parts
R_OP = rep(R_OP, f'This is the reading\nof Proposition~{VERT} of~\\cite{{SEight}} with the induced connection',
           'This is the reading\nof Section~\\ref{sub:readings} with the induced connection') \
    if f'This is the reading\nof Proposition~{VERT}' in R_OP else \
    rep(R_OP, f'This is the reading of Proposition~{VERT} of~\\cite{{SEight}} with the induced connection',
        'This is the reading of Section~\\ref{sub:readings} with the induced connection')
R_WL = rep(R_WL, 'the one of the reading above in which', 'the one of the reading of Section~\\ref{sub:readings} in which')
R_WL = rep(R_WL, r'the fourteen-dimensional arena of the preceding paragraph on the combined Clifford\s+structure',
           r'the fourteen-dimensional arena of the combined Clifford structure of~\\cite[Sec.~%%S8:scope:sub:bridge%%]{SEight}',
           regex=True)

B4 = blk('B4_vacuum_families')
parts4 = [p for p in re.split(r'(?=\\begin\{remark\}\[)', B4) if p.strip()]
if len(parts4) != 2:
    print('B4 split into', len(parts4)); sys.exit(1)
R_VAC, R_FAM = parts4
for nm in ('R_VAC', 'R_FAM'):
    t = globals()[nm]
    t = t.replace(f'Proposition~{VERT}(iv) of~\\cite{{SEight}}', 'Proposition~\\ref{cmp:prop:vertical}(iv)')
    globals()[nm] = t

B5 = blk('B5_anomalies')
B5 = rep(B5, 'The uniqueness below\ndimension \\(32\\) is therefore unchanged',
         'The uniqueness below\ndimension \\(32\\) of~\\cite[Remark~%%S8:scope:rem:minimal%%]{SEight} is therefore unchanged')
R_ANOM = ('\\begin{remark}[Global anomalies]\\label{cmp:rem:anomalies}\n'
          'The generation has no perturbative anomaly and no global \\(\\SU(2)\\) anomaly~\\cite[Remark~'
          '%%S8:scope:rem:minimal%%]{SEight}. ' + B5.rstrip('\n') + '\n\\end{remark}\n\n')

# ---- the vertical spinor bundle, recalled from S8 ----
a = S8SRC.index('\\begin{proposition}[The vertical spinor bundle]\\label{scope:prop:vertical}')
b = S8SRC.index('\\end{proposition}', a) + len('\\end{proposition}')
PVERT = S8SRC[a:b].replace('\\label{scope:prop:vertical}', '\\label{cmp:prop:vertical}')
PVERT = conv_s8(PVERT)
PVERT = PVERT.replace('\\begin{proposition}[The vertical spinor bundle]',
                      '\\begin{proposition}[The vertical spinor bundle; Proposition~%%S8:scope:prop:vertical%% of~\\cite{SEight}]', 1)

# ---- the statement on generative AI, adapted ----
a = S8SRC.index('\\section*{Use of generative AI}')
b = S8SRC.index('\\appendix', a)
AI = S8SRC[a:b]
AI = rep(AI, 'This paper was\nalso read by such a referee.',
         'Most of the text of this note\nwas read by such a referee as part of~\\cite{SEight}; its connecting text was not.') \
    if 'This paper was\nalso read by such a referee.' in AI else \
    rep(AI, 'This paper was also read by such a referee.',
        'Most of the text of this note was read by such a referee as part of~\\cite{SEight}; its connecting text was not.')
AI = rep(AI, 'content of this\npaper', 'content of this\nnote') if 'content of this\npaper' in AI else \
    rep(AI, 'content of this paper', 'content of this note')

FRONT = r"""%%PREAMBLE%%
\hypersetup{pdftitle={What the space of metrics does not supply}, pdfauthor={L. McCurrach}}
\title{What the space of metrics does not supply:\\
a connection, the fermionic operator, the vacuum and the number of families}
\author{L. McCurrach\\[2pt]
\small Independent researcher}
\date{Draft, 20 November 2026. Companion to~\cite{SEight}}

\begin{document}
\maketitle

\begin{abstract}
The companion paper characterises the internal space of one Standard Model generation as the space of metric
variations at a point of a four-dimensional Lorentzian spacetime, under stated premises. This note gives in full the
negative results that the paper states in summary. No rule defined on every spacetime makes the bundle of Lorentzian
metrics supply a Pati--Salam connection: natural fibre connections with holonomy \(\so(6,4)\) restate the DeWitt form
and do not reach spacetime from the metric alone, and connections built with added fields, an observer field included,
are composites of the metric and those fields. The metric distinguishes one fermionic operator, which is not admissible
on a general curved spacetime; consistency bounds the uniqueness of the fermion module at a dimension only; and
asymptotic freedom selects it up to multiplicity but is not met by the complete account. No principle tested makes the
vacuum pure without a ghost or a declared item, and the number of families is declared. The premise that the fermions
are spinors of this space is not derived.
\end{abstract}

\tableofcontents

\section{Introduction}\label{sec:intro}

The companion paper~\cite{SEight} shows that, under stated premises, and for a bosonic finite-dimensional internal space
at a flat point, the space of metric variations is the only internal space that a four-dimensional Lorentzian
spacetime supplies for one generation. Its Section~%%S8:sec:scope%% records what that characterisation does not do. A
reader of an earlier version asked, among other things, whether the bundle of metrics supplies the Pati--Salam
connection, whether the purity of the vacuum follows from a principle natural on the space of metrics, and whether
three families arise as an index of a structure that the bundle motivates. This note gives the answers in full,
together with the results on the fermionic operator and on what consistency leaves of the fermion module;
\cite{SEight} states them in summary. Section~\ref{sec:connection} concerns the connection, Section~\ref{sec:fermions}
the fermions, Section~\ref{sec:vacuum} the vacuum and Section~\ref{sec:families} the number of families.

All the answers are negative for the classes examined, and we record them as such. Nothing here is a claim that the
bundle of metrics is how nature fixes the Standard Model, and premise (A2) of~\cite{SEight}, that the fermions are
sections of the corresponding spinor bundle, remains an assumption. Each result was obtained in a research
record~\cite{Record} and read there by at least one independent reader; Appendix~\ref{app:sources} lists the folders.
The text of Sections~\ref{sec:connection} to~\ref{sec:families} was written for~\cite{SEight} and read there by its
referees, except Remark~\ref{scope:rem:worldline}, which was read by its drafter only; the connecting text of this note
has not been read by a referee.

\subsection{Notation}

We use the notation of~\cite{SEight}. \(X\) is an oriented, time-oriented Lorentzian four-manifold and
\(\eta=\diag(1,-1,-1,-1)\). The fibre of the bundle of metrics is the space \(V=\Sym^2T^*_xX\) of metric variations,
with the DeWitt forms \(G_\lambda\); \(G=G_{-1/2}\) has signature \((6,4)\), and \(E=\Sym^2T^*X\) is the corresponding
vector bundle. A polarisation of \((V,G)\) is a \(G\)-orthogonal splitting \(V=V_+\oplus V_-\) into a positive and a
negative definite part. An observer, a future-directed unit timelike vector \(u\), supplies one: in its frame \(V_-\) is
spanned by the three shifts \(h_{0i}\) and the conformal mode \(g\), and \(V_+\) by the five traceless spatial modes and
the lapse-like mode~\cite[Definition~%%S8:type:polarisation%%]{SEight}. The stabiliser of a polarisation is
\(\mathfrak k=\so(V_+)\oplus\so(V_-)\), of compact type Pati--Salam, and \(K=G_{\PS}=(\Spin(6)\times\Spin(4))/
\langle(-1,-1)\rangle\) is the Pati--Salam group. A half-spin module of the Clifford algebra of \((V,G)\) restricts to
\(G_{\PS}\) as \(\mathbf{16}=(\mathbf4,\mathbf2,\mathbf1)\oplus(\bar{\mathbf4},\mathbf1,\mathbf2)\), one
generation~\cite[Proposition~%%S8:prop:sixteen%%]{SEight}. The fermions are sections of a bundle with structure group
\(G_F=(\Spin(1,3)\times G_{\PS})/\langle(-1,c)\rangle\), where the central element \(c\) acts as \(-1\) on every
fermion~\cite[Proposition~%%S8:prop:spinps%%]{SEight}. ``The complete account'' is~\cite{Big}, and ``the record''
is~\cite{Record}, in which a dispositions file takes precedence over the reports beside it.

\section{A connection from the bundle of metrics}\label{sec:connection}

"""

SEC3 = r"""
\section{From the bosonic geometry to the fermions}\label{sec:fermions}

\subsection{The vertical spinor bundle, read three ways}\label{sub:readings}

The geometry supplies a spinor bundle of its own. We recall its description from~\cite{SEight}, where the proof is
given.

""" + PVERT + "\n\n" + B2 + r"""
\subsection{The fermionic operator}

""" + R_OP + r"""
\subsection{What consistency leaves}

""" + R_ANOM + R_SEL + R_FREE + r"""
\subsection{A first-quantised form}

""" + R_WL

SEC45 = r"""
\section{The vacuum}\label{sec:vacuum}

""" + R_VAC + r"""
\section{The number of families}\label{sec:families}

""" + R_FAM

CONCL = r"""
\section{Conclusion}\label{sec:conclusion}

Each question asked here of the bundle of metrics has a negative answer for the classes examined. The geometry supplies
the type of the gauge algebra, a bundle of the kind the fermions need and the Clifford module of one generation. It
does not supply the connection, a physical fermionic operator without that connection, a selection of the fermion
module among its consistent rivals, the purity of the vacuum or the number of families. Where a structure examined does
supply one of these, it carries it as a new declared item. Except where a proposition says so, these are statements
about the classes examined, not theorems that no principle exists.

"""

APP = r"""
\appendix

\section{Sources in the research record}\label{app:sources}

\begin{center}
\small
\begin{tabularx}{\linewidth}{>{\raggedright\arraybackslash}p{0.3\linewidth}X}
\toprule
Result & Record folder (under \file{spectral_route_2026-09/notes/})\\
\midrule
Section~\ref{sec:connection} & \file{minimal_structure_2026-11-20/} (the proposition: protocol, reports, scripts, referee
report, dispositions); \file{fibre_holonomy_2026-11-20/} (the fibre's curvature); \file{observer_composite_2026-11-20/}
(composites built with an observer)\\
Section~\ref{sub:readings} & \file{vertical_spinor_bundle_2026-11-17/} (note, scripts, referee report, dispositions);
\file{observer_composite_2026-11-20/} (the curvature of the observer's rotation connection)\\
Remark~\ref{scope:rem:operator} & \file{stage2_canonical_operator_2026-11-20/} (protocol, reports, scripts, referee report,
dispositions)\\
Remark~\ref{cmp:rem:anomalies} & \file{stage1_nonspin_anomaly_2026-11-20/} (the same)\\
Remark~\ref{scope:rem:selection} & \file{stage3_selection_2026-11-20/} (the same)\\
Remark~\ref{scope:rem:freedom} & \file{stage3_selection_2026-11-20/} and \file{composite_breaking_2026-11-20/} (the same)\\
Remark~\ref{scope:rem:worldline} & \file{worldline_fermions_2026-11-18/} and \file{field_space_susy_2026-11-18/} (notes,
scripts, referee reports, dispositions)\\
Remark~\ref{scope:rem:vacuum} & \cite[Secs.~16--19 and~23]{Big}; \file{state_structures_2026-11-14/} and
\file{emergence_complex_structure_2026-11-15/} (notes, referee reports, dispositions); \file{deeper_theories_2026-11-15/}
(not refereed); \file{s8_priorities_2026-11-20/} (script and output for the rotations)\\
Remark~\ref{scope:rem:families} & \file{three_from_space_2026-11-18/} (the file \file{DISPOSITIONS_TFS.txt} with its rider
of 20 November, sections 0--7 of the note with their scripts, \file{working/REFEREE_TFS.txt}; for the index statements
\file{working/kindex/}, section~2 of \file{working/evenform/REPORT_EVENFORM.txt} with \file{ef_chirality.py},
\file{working/referee_kq/} and the refereed block at the end of \file{DISPOSITIONS_Q.txt});
\file{family_number_scan_2026-11-11/} (report, referee report, dispositions); \file{family_upper_bound_2026-11-19/} (not
refereed)\\
The text as written for~\cite{SEight} & \file{S8\_why\_metrics/referee7/} and \file{S8\_why\_metrics/referee8/} in the
papers folder (referee reports on the text)\\
\bottomrule
\end{tabularx}
\end{center}

%%BIBLIOGRAPHY%%

\end{document}
"""

src = FRONT + B1 + SEC3 + SEC45 + CONCL + AI + APP
(HERE / 'S8b_src.tex').write_text(src, encoding='utf-8', newline='\n')
left = re.findall(r'\\ref\{([^}]+)\}', src)
print('S8b_src.tex written:', len(src.splitlines()), 'lines; internal refs:', sorted(set(left)))
print('S8 placeholders:', sorted(set(re.findall(r'%%S8:([^%]+)%%', src))))
