"""Referee helper (20 Nov 2026): line numbers of the passages cited in the report, in the sources and the built files.
Run: py -3.11 r_lines.py > r_lines_out.txt   (from this folder)
"""
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
S8B = HERE.parent
S8D = S8B.parent / 'S8_why_metrics'
FILES = {
    'S8_src': S8D / 'tools' / 'S8_src.tex',
    'S8.tex': S8D / 'S8.tex',
    'S8b_src': S8B / 'tools' / 'S8b_src.tex',
    'S8b.tex': S8B / 'S8b.tex',
}
PHRASES = [
    'Several answers are given here in summary',
    'For the graviton case the global anomalies on oriented',
    'nothing~\\cite{WangYou2022}. The details are in',
    'In brief: no rule defined on every spacetime',
    'With added fields, such as an observer field, one obtains',
    'given a Pati--Salam flux that cancels',
    'So with \\(V_6=E_+\\) and \\(V_4=E_-\\)',
    'What the geometry supplies here depends on whether',
    'with its flux, can be taken associated to',
    'we record what is known along four routes',
    'Under several readings of',
    'The one condition we know that does select',
    'elementary scalar that breaks Pati--Salam',
    '\\emph{A first-quantised form.} Premise (A2)',
    'with values in the bundle of metric variations',
    'so a pure vacuum cannot be built from the metric and an observer alone. Purity',
    'shares with the fibre its Clifford module and',
    'an isomorphism class and nothing else',
    'the companion note~\\cite{SEightB}, whose appendix',
    '\\bibitem{SEightB}',
    '\\date{',
    'No rule defined on every spacetime makes',
    'No principle tested makes the vacuum pure',
    'Each result was obtained in a research',
    'The text of Sections~\\ref{sec:connection} to',
    'The combined module is the state space',
    'For the graviton case the remaining global anomalies',
    '(Proposition~8.4 of~\\cite{SEight})',
    '(Proposition~%%S8:scope:prop:vertical%% of~\\cite{SEight})',
    'and no anomaly',
    'The anomalies examined vanish for every number of families',
    'Where a structure examined does supply one of these',
    'preparing this paper',
    'The text as written for',
    'All the answers are negative',
    'a connection, the fermionic operator, the vacuum',
    'the conformal mode \\(g\\)',
    'apart from the reading',
    '\\subsection{What consistency leaves}',
    'numbers of results refer to the draft of 20 November',
]
for tag, p in FILES.items():
    lines = p.read_text(encoding='utf-8').split('\n')
    for ph in PHRASES:
        hits = [i + 1 for i, l in enumerate(lines) if ph in l]
        if hits:
            print(f'{tag:8s} {hits}  {ph}')
