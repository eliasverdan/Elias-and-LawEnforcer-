"""Restructure S8 Section 8 (author, 20 Nov 2026: "do s8 as you recommend" = option 2 of
spectral_route_2026-09/notes/handoff_2026-11-20/PROPOSAL_S8_STRUCTURE_2026-11-20.txt).

Moves five blocks of tools/S8_src.tex VERBATIM into the companion note (standalone_papers/S8b_not_supplied/raw/) and
puts short summaries in their place. Pre-copy: tools/S8_src_pre_restructure_2026-11-20.tex.
Each anchor must occur exactly once; the script stops otherwise. Run once, from anywhere:
    py -3.11 tools/restructure_2026-11-20.py
Also writes raw/*_conv.tex: the same blocks with every reference to a label that STAYS in S8 rewritten as
"<Word>~%%S8:label%% of~\\cite{SEight}" (resolved later from S8.aux by the companion's assembler).
"""
import pathlib, re, sys

HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / 'S8_src.tex'
RAW = HERE.parent.parent / 'S8b_not_supplied' / 'raw'
RAW.mkdir(parents=True, exist_ok=True)
s = SRC.read_text(encoding='utf-8')

BLOCKS = [
    ('B5_anomalies', 'For the graviton case the remaining global anomalies have been examined',
     '\\end{remark}\n\n\\begin{remark}[Other spacetime dimensions]'),
    ('B1_connection', 'The fourth step can be made precise for the bundle of metrics itself.',
     '\\begin{remark}[The gauge fields are not further directions of the internal space]'),
    ('B2_readings', 'What the geometry supplies depends on three things that are easy to run together',
     '\\emph{The combined Clifford structure.}'),
    ('B3_fermion_remarks', '\\begin{remark}[What fixes the fermionic operator]',
     '\\subsection{The vacuum and the number of families}'),
    ('B4_vacuum_families', '\\begin{remark}[Why the vacuum should be pure]',
     '\\section{Comparison with other frameworks}'),
]

SUMMARY = {}

SUMMARY['B5_anomalies'] = r"""For the graviton case the global anomalies on oriented spacetimes that need not be spin have also been examined,
for the structure group \(G_F\) of Proposition~\ref{prop:spinps}. The generation carries none, and the conditions they
impose on fermions of spin \(\tfrac12\) reduce to \(c=-1\) and the cancellation of the cubic anomaly of \(\SU(4)\), so the
uniqueness below dimension \(32\) is unchanged; this is a statement of consistency and selects
nothing~\cite{WangYou2022}. The details are in~\cite[Sec.~3]{SEightB}.
"""

SUMMARY['B1_connection'] = r"""The fourth step can be made precise for the bundle of metrics itself, and the companion note~\cite[Sec.~2]{SEightB}
does so, with proofs and computations in the record. In brief: no rule defined on every spacetime assigns to a
Lorentzian metric a Pati--Salam connection on the frames of its fibre. Connections natural on the fibre include ones
whose holonomy is all of \(\so(6,4)\), among them the Levi-Civita connection of DeWitt's densitised supermetric; this
restates the form \(G\), selects no copy of the compact algebra, and, built from the metric alone, does not reach
spacetime. With added fields, such as an observer field, one obtains composite connections, some with a field strength
linear in the fluctuations about a vacuum that breaks the Lorentz group; these are gravity and the added fields, not a
further gauge field. At linear order about a Lorentz-invariant vacuum, a gauge field whose fluctuations in all \(21\)
directions are linear, without derivatives, in those of the added fields needs at least the content of \(21\) covector
fields. That the added structure must be a connection is not shown.

"""

SUMMARY['B2_readings'] = r"""What the geometry supplies here depends on whether one asks for a bundle, a connection on it, or an identification
with the fibre. As bundles, the two DeWitt blocks give a Pati--Salam bundle and, with a spin structure on \(X\), a
\(G_F\)-structure; so a fermion bundle with the content of one generation, with its flux, can be taken associated to
the frame bundle, and on a globally hyperbolic spacetime it is trivial. With only the connection that the metric
induces, the theory is not physical: the internal index is transported by the rotations of an observer, and the
Pati--Salam group, kept as a symmetry, would act on the graviton polarisations. With an independent connection the
fermions are sixteen fields of spin \(\tfrac12\) in the usual sense, and the link to the fibre is an isomorphism class
only. So there is no topological obstruction between the geometry and a fermion bundle; what the geometry does not
supply is the Pati--Salam connection, and why the fermions of nature should be sections of such a bundle remains
premise (A2). The eight structures built from the observer's frame bundle, their fluxes and spins, and these three
readings are set out in~\cite[Sec.~3]{SEightB}. Parts (i)--(iii) and~(v) of the proposition were suggested by a reader
of an earlier draft; the proposition has had one independent check~\cite{Record}.

"""

SUMMARY['B3_fermion_remarks'] = r"""\emph{A first-quantised form.} Premise (A2) can be restated for a spinning particle whose worldline carries ten
further odd coordinates with values in the bundle of metric variations: the supercharge is then the Dirac operator
twisted by the internal spinor bundle. This is a restatement. The projections to one family, the connection and the
form are inputs, and nothing found forces the ten odd coordinates~\cite[Sec.~3]{SEightB}.

"""

SUMMARY['B4_vacuum_families'] = r"""\begin{remark}[Why the vacuum should be pure]\label{scope:rem:vacuum}
A pure vacuum in the right-handed carrier leaves the Standard Model (Corollary~\ref{cor:pure-sm}). For the principles and
dynamics that the complete account examined, none gives a pure vacuum at the right-handed scale, under perturbative
control, without a ghost or a declared item~\cite[Secs.~16--19 and~23]{Big}. Purity is equivalent to a point datum on
the fibre, a right-handed pure spinor line, which breaks the Pati--Salam group by hand and which the fibre does not
supply. By Proposition~\ref{scope:prop:vertical}(iv) no spinor line of the fibre is invariant under the rotations of an
observer, so a pure vacuum cannot be built from the metric and an observer alone. Purity is therefore a declared input.
These are negative results for the classes examined, not a theorem that no principle exists; the details and their
sources are in~\cite[Sec.~4]{SEightB}.
\end{remark}

\begin{remark}[Why three families]\label{scope:rem:families}
The record finds no index or topological invariant of a structure motivated by the bundle of metrics that does more
than restate a count already known. The fibre's spinor module has no family symmetry, and a three that carries a spatial
index transforms under the rotations. The space of unoriented two-planes in the six positive directions has Euler
number three, but it counts chiral families only if fermions are declared on spacetime times that space, a
twelve-dimensional space that the framework does not contain, with a declared field content; and the three is
\(\dim V_+/2\), the count of colours read again. The anomalies examined vanish for every number of families, and
asymptotic freedom allows one to five copies of the generation. So the number of families is declared~\cite{Big}; the
details and their sources are in~\cite[Sec.~5]{SEightB}.
\end{remark}

"""

moved_text = {}
for name, a, b in BLOCKS:
    na, nb = s.count(a), s.count(b)
    if na != 1 or nb != 1:
        print(f'{name}: anchor counts {na}, {nb}; stopping'); sys.exit(1)
    i, j = s.index(a), s.index(b)
    if j <= i:
        print(f'{name}: end before start; stopping'); sys.exit(1)
    moved_text[name] = s[i:j]
    s = s[:i] + SUMMARY[name] + s[j:]

# labels defined inside the moved blocks stay internal to the companion
moved_labels = set()
for t in moved_text.values():
    moved_labels |= set(re.findall(r'\\label\{([^}]+)\}', t))
print('labels moved:', sorted(moved_labels))

ref_pat = re.compile(r'(\w+)~\\ref\{([^}]+)\}((?:\([ivx]+\))?)')
unconverted = []
for name, t in moved_text.items():
    (RAW / f'{name}.tex').write_text(t, encoding='utf-8', newline='\n')

    def conv(m):
        word, lab, part = m.group(1), m.group(2), m.group(3)
        if lab in moved_labels:
            return m.group(0)
        return f'{word}~%%S8:{lab}%%{part} of~\\cite{{SEight}}'
    c = ref_pat.sub(conv, t)
    for lab in re.findall(r'\\ref\{([^}]+)\}', c):
        if lab not in moved_labels:
            unconverted.append((name, lab))
    (RAW / f'{name}_conv.tex').write_text(c, encoding='utf-8', newline='\n')
    print(f'{name}: {len(t.splitlines())} lines moved; S8 refs converted: '
          f'{len(re.findall("%%S8:", c))}')
if unconverted:
    print('UNCONVERTED refs to S8 labels (fix by hand):', unconverted)

SRC.write_text(s, encoding='utf-8', newline='\n')
print('S8_src.tex rewritten:', len(s.splitlines()), 'lines')
