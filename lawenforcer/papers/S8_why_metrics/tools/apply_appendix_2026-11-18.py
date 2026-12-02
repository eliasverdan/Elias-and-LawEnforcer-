# 18 Nov 2026. Inserts appendix_2026-11-18/APPENDIX.tex into S8_src.tex as Appendix A (the sources table becomes B),
# and points the main text at it (the journal report's point 3.5).
import io, os, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
app = io.open(os.path.join(here, '..', 'appendix_2026-11-18', 'APPENDIX.tex'), encoding='utf-8').read().replace('\r\n', '\n').strip('\n')
src = os.path.join(here, 'S8_src.tex')
pre = os.path.join(here, 'S8_src_pre_appendix_2026-11-18.tex')
if not os.path.exists(pre):
    shutil.copyfile(src, pre)
s = io.open(src, encoding='utf-8', newline='').read()
nl = '\r\n' if '\r\n' in s else '\n'
s = s.replace('\r\n', '\n')
def rep1(a, b):
    global s
    if s.count(a) != 1:
        print('anchor count', s.count(a), ':', a[:80]); sys.exit(1)
    s = s.replace(a, b, 1)
rep1("\\appendix\n\n\\section{Sources in the research record}\\label{app:sources}",
     "\\appendix\n\n" + app + "\n\n\\section{Sources in the research record}\\label{app:sources}")
rep1(r"""Lemmas~\ref{wn:lem:R1}--\ref{wn:lem:L} and Proposition~\ref{wn:prop:U}, whose computation is in the record. Where a statement does, it says""",
     r"""Lemmas~\ref{wn:lem:R1}--\ref{wn:lem:L} and Proposition~\ref{wn:prop:U}, which is proved in full in
Appendix~\ref{app:comp}. That appendix also gives the tables behind Theorem~\ref{wn:thm:six}, the bounds of
Theorem~\ref{wn:thm:feynman} and the intertwiners of Lemma~\ref{wn:lem:reach}. Where a statement does, it says""")
rep1(r"""\(\lambda=-1/2\). The computation is exact and is in the record~\cite{Record}. On \(\Sym^2V_1\) this is the uniqueness""",
     r"""\(\lambda=-1/2\). The full proof is in Appendix~\ref{app:U}. A form \(a\,G_\lambda\) carries such a structure exactly
when \(\lambda<-1/4\), and then it carries two, exchanged by \(E_{-1}\) (Remark~\ref{app:rem:two}); the isomorphism
\(E\) of Theorem~\ref{wn:thm:feynman} absorbs the choice. On \(\Sym^2V_1\) this is the uniqueness""")
io.open(src, 'w', encoding='utf-8', newline='').write(s.replace('\n', nl))
print('ok')
