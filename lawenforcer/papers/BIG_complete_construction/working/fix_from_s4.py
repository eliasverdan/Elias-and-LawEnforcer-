"""Three precision fixes to big.tex found while drafting S4 (13 Nov). Run from big_paper/."""
p = "big.tex"
s = open(p, encoding="utf-8", newline="").read()
reps = [
 (r"Its admissible operators are \(D_F=\gF D_E(\phi,H)\).",
  r"Its admissible operators are \(D_F=\gF D_E\), with \(D_E\) any operator of the Euclidean menu; the Dirac"
  "\n"
  r"operators \(D_E(\phi,H)\) of the spectral Pati--Salam model are among them."),
 (r"and the rest-frame mass shells are real exactly on its anti-Hermitian part~\cite{Record}.",
  r"and an operator that is purely Hermitian or purely anti-Hermitian has real rest-frame mass shells exactly when it is"
  "\n"
  r"anti-Hermitian; a mixed operator need not be normal~\cite{Record}."),
 (r"branch \(\lambda<-1/4\) and not on \(\lambda>-1/4\).",
  r"branch \(\lambda<-1/4\) and not on \(\lambda>-1/4\), whose inertia \((7,3)\) admits only KO-dimension four. (The"
  "\n"
  r"statement is about a Lorentzian base: with a Euclidean one the inertia is \((9,1)\) or \((10,0)\), and only the"
  "\n"
  r"second admits KO-dimension six.)"),
]
for a, b in reps:
    assert s.count(a) == 1, a
    s = s.replace(a, b)
open(p, "w", encoding="utf-8", newline="").write(s)
print("ok")
