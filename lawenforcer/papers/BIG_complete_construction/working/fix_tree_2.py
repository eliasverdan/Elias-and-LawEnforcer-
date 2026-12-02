p = "working/draft_tree.tex"
s = open(p, encoding="utf-8").read()
B = chr(92)
reps = [
 ("|[path]| " + B + "textbf{D. The type.} A unitary gauge algebra lies in the compact part, Pati--Salam (gauging it: premise K1);",
  "|[path]| " + B + "textbf{D. The type.} Unitary gauging stays in the compact part, Pati--Salam (gauging it: premise K1);"),
 ("parity and\n" + B + "(T" + B + ") is " + B + "(P" + B + ") composed with " + B + "(CPT" + B + ").",
  "parity,\n" + B + "(T=P" + B + "cdot CPT" + B + ")."),
 ("inputs and a type-II term, as it would in any left--right-symmetric Pati--Salam model.",
  "inputs and a type-II term, as in any left--right-symmetric Pati--Salam model."),
 (B + "begingroup" + B + "small\n" + B + "setlength{" + B + "LTcapwidth}",
  B + "clearpage\n" + B + "begingroup" + B + "small\n" + B + "setlength{" + B + "LTcapwidth}"),
]
for a, b in reps:
    assert s.count(a) == 1, a
    s = s.replace(a, b)
open(p, "w", encoding="utf-8").write(s)
print("ok")
