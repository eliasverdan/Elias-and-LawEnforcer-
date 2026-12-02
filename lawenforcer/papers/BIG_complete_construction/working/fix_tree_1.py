p = "working/draft_tree.tex"
s = open(p, encoding="utf-8").read()
reps = [
 (r"""The ten scalars of \(\SO(10)\) pass only if Lorentz
transformations act trivially. \hfill\textsf{T} \\""",
  r"""With positivity for irreducibility, the ten scalars of \(\SO(10)\) pass unless Lorentz
transformations must act nontrivially. \hfill\textsf{T} \\"""),
 ("Other irreducible bundles: no net\nchirality.", "Other irreducible bundles: their\nspinors do not carry it."),
 (r"""the ten scalars of \(\SO(10)\) also pass unless Lorentz transformations act nontrivially.""",
  r"""the ten scalars of \(\SO(10)\) also pass unless Lorentz transformations are required to act
nontrivially on the internal space."""),
 (r"""Elementary, with declared kinetic terms: input~(vii).
\hfill\textsf{T}; \textsf{D}""",
  r"""Elementary, declared kinetic terms: input~(vii).
\hfill\textsf{T}; \textsf{D}"""),
]
for a, b in reps:
    assert s.count(a) == 1, a
    s = s.replace(a, b)
# move the figure ahead of the grade list
i = s.index(r"\begin{figure}[p]")
j = s.index(r"\end{figure}") + len(r"\end{figure}") + 1
fig = s[i:j]
s = s[:i] + s[j:]
anchor = "Each node carries one or more of the following grades."
k = s.index(anchor)
s = s[:k] + fig.replace(r"\begin{figure}[p]", r"\begin{figure}[!p]") + "\n" + s[k:]
open(p, "w", encoding="utf-8").write(s)
print("ok")
