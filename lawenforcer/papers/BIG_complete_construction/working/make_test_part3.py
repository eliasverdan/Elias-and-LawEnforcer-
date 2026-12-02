"""Build working/test_part3/: a copy of big.tex with draft_part3.tex input before the Part containing sec:gauge.

The two new references of working/part3_new_refs.txt are added to the test copy's bibliography only, so that the
test build has no undefined citations. big.tex itself is not touched.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import io, os, shutil

W = str(_REPO / "papers/BIG_complete_construction/working")
SRC = os.path.join(os.path.dirname(W), 'big.tex')
T = os.path.join(W, 'test_part3')
os.makedirs(T, exist_ok=True)
shutil.copy(os.path.join(W, 'draft_part3.tex'), os.path.join(T, 'draft_part3.tex'))

s = io.open(SRC, encoding='utf-8').read()
lines = s.split('\n')
idx = [i for i, l in enumerate(lines) if l.startswith(r'\part{')]
gauge = [i for i, l in enumerate(lines) if r'\label{sec:gauge}' in l][0]
target = max(i for i in idx if i < gauge)
lines.insert(target, r'\input{draft_part3}')
s = '\n'.join(lines)

NEW = r"""\bibitem{FradkinShenker1979} E.~Fradkin, S.~H.~Shenker, \emph{Phase diagrams of lattice gauge theories with Higgs fields}, Phys.\ Rev.\ D 19 (1979) 3682, \doi{10.1103/PhysRevD.19.3682}.
\bibitem{HallHarigaya2018} L.~J.~Hall, K.~Harigaya, \emph{Implications of Higgs discovery for the strong CP problem and unification}, JHEP 10 (2018) 130, \arxiv{1803.08119}, \doi{10.1007/JHEP10(2018)130}.
"""
assert s.count(r'\end{thebibliography}') == 1
s = s.replace(r'\end{thebibliography}', NEW + r'\end{thebibliography}')
io.open(os.path.join(T, 'big.tex'), 'w', encoding='utf-8', newline='\n').write(s)
print('inserted before line', target + 1, ':', lines[target + 1][:60])
