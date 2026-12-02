# 18 Nov 2026 (author: "Add the credit"). Credits Weinstein beside Austermann for the identification of (6,4) with
# Pati-Salam and one generation, in big.tex and short.tex, with the wording and the reference S8 uses.
# No line is added or removed, so the line ranges that S8 copies from big.tex do not move.
import io, os, sys
here = os.path.dirname(os.path.abspath(__file__))
big_dir = os.path.dirname(here); repo = os.path.dirname(big_dir)
def edit(p, pairs):
    s = io.open(p, encoding='utf-8', newline='').read()
    n0 = s.count('\n')
    for a, b in pairs:
        if s.count(a) != 1:
            print(p, 'anchor count', s.count(a), a[:60]); sys.exit(1)
        s = s.replace(a, b, 1)
    assert s.count('\n') == n0
    io.open(p, 'w', encoding='utf-8', newline='').write(s)
first = (r"""one chiral family of sixteen was published by
Austermann~\cite{Austermann}, who has since""",
         r"""one chiral family of sixteen was observed by
Weinstein~\cite{WeinsteinGU} and published by Austermann~\cite{Austermann}, who has since""")
edit(os.path.join(big_dir, 'big.tex'), [first,
     (r"""The compact type and the generation were noted by Austermann~\cite{Austermann}; the proofs follow the""",
      r"""The compact type and the generation were noted by Weinstein~\cite{WeinsteinGU} and by Austermann~\cite{Austermann}; the proofs follow the""")])
edit(os.path.join(repo, "SHORT_what_metrics_select/short.tex"), [first])
p = os.path.join(here, 'refs_verified.tex')
r = io.open(p, encoding='utf-8').read()
entry = r"\bibitem{WeinsteinGU} E.~Weinstein, \emph{Geometric Unity: Author's Working Note}, draft released 1 April 2021, \url{https://geometricunity.org}."
if '{WeinsteinGU}' not in r:
    io.open(p, 'a', encoding='utf-8', newline='\n').write(('' if r.endswith('\n') else '\n') + entry + '\n')
print('ok')
