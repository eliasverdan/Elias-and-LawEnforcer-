from pathlib import Path
P=Path('../../archive/papers/reading_A')
f=P/'sec4_lorentzian.tex';t=f.read_text();t=t.replace(r'\gFJ_F',r'\gF J_F');t=t.replace('The \\(\\mathbf{120}\\) contains no Standard-Model singlet,',r'''The \(\mathbf{120}\) contains no Standard-Model singlet: its bidoublets
are weak-left doublets, its \(6\)'s have no colour singlet, and the colour
singlets in \((10,1,1)\), \((\overline{10},1,1)\) have hypercharges
\(-1,+1\), respectively. Thus''');f.write_text(t)
f=P/'sec3_triple.tex';t=f.read_text().replace('Complexifying the represented algebra gives','Taking the complex linear span of the represented algebra in \\(\\End S\\) gives');f.write_text(t)
f=P/'sec8_status.tex';t=f.read_text().replace('composite running scenario below','composite running scenario in Section~\\ref{sec:spectral}');f.write_text(t)
# Keep the user's baseline inventory verbatim and repeat its newly explicit
# framework/phenomenology qualifications wherever that inventory appears.
f=P/'main.tex';t=f.read_text();marker='\\newcommand{\\gF}'
clar=r'''\newcommand{\InputConventions}{Within these choices, the fermionic prescription used here is the
unrestricted Weyl Grassmann bilinear. The composite scalar restriction
used for the running scenario is an additional ansatz; neither follows
from the finite fluctuation dimensions.}

'''
t=t.replace(marker,clar+marker,1)
needle='Euclidean spectral action on spacetime.\nNo gauge connection'
t=t.replace(needle,'Euclidean spectral action on spacetime.\n\\InputConventions\nNo gauge connection')
t=t.replace('readings and identify the symmetric one-family Dirac menu in reading A.','readings and identify the symmetric one-family Dirac menu in reading A.\nBlock proofs establish the first-order algebra reduction and fluctuation\ndimensions. The unrestricted Weyl Grassmann bilinear retains kinetic,\nDirac and Majorana terms; its claimed equivalence with a reconstructed\nsesquilinear action fails under the coefficient conventions tested here.')
f.write_text(t)
for name in ('sec1_intro.tex','sec3_triple.tex','sec8_status.tex'):
 f=P/name;t=f.read_text().replace('\\InputInventory\n','\\InputInventory\n\\InputConventions\n');f.write_text(t)
print('Corrected LaTeX macro separator and complex-span terminology; repeated input qualifications.')
