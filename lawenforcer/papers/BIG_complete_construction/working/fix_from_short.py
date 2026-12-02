"""Two precision fixes to big.tex's introduction found while drafting SHORT (13 Nov). Run from big_paper/."""
p = "big.tex"
s = open(p, encoding="utf-8", newline="").read()
reps = [
 ("uncertain by a few per cent from the inputs and by a factor of up to about \\(1.7\\) either way from the unknown masses of\n"
  "the heavy states~\\cite{Record}.",
  "uncertain by a few per cent from the inputs and, with one-loop matching, by a factor of about \\(0.6\\) to \\(1.7\\)\n"
  "(a \\(90\\%\\) range) from the unknown masses of the heavy states (Remark~\\ref{decl:rem:scale})~\\cite{Record}."),
 ("parity composed with CPT, so imposing it adds nothing beyond left--right parity~\\cite{Record}.",
  "parity composed with CPT, so imposing it adds nothing beyond left--right parity (Proposition~\\ref{type:time})."),
]
for a, b in reps:
    assert s.count(a) == 1, a
    s = s.replace(a, b)
open(p, "w", encoding="utf-8", newline="").write(s)
print("ok")
