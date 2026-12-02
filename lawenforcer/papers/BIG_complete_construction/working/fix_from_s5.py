"""Two precision fixes to big.tex found while drafting S5 (13 Nov). Run from big_paper/."""
p = "big.tex"
s = open(p, encoding="utf-8", newline="").read()
reps = [
 ("differentiable at the flat metric, the first-order perturbation of\n\\(\\omega\\) around Minkowski space is ",
  "differentiable at the flat metric, the first-order perturbation of\n\\(\\omega\\) around Minkowski space is, up to a "
  "first-order gauge transformation, "),
 ("premise or on a lemma refereed once: Lemmas~\\ref{gauge:lemG} and~\\ref{gauge:lemF}, the lemma that",
  "premise or on a lemma refereed once or twice: Lemmas~\\ref{gauge:lemG} and~\\ref{gauge:lemF} (two rounds), the lemma that"),
]
for a, b in reps:
    assert s.count(a) == 1, a
    s = s.replace(a, b)
open(p, "w", encoding="utf-8", newline="").write(s)
print("ok")
