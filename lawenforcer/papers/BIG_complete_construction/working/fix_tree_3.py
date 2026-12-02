p = "working/draft_tree.tex"
s = open(p, encoding="utf-8").read()
B = chr(92)
s = s.replace(B + "clearpage\n" + B + "begingroup", B + "begingroup", 1)
i = s.index(B + "begin{figure}[!p]"); j = s.index(B + "end{figure}") + len(B + "end{figure}") + 1
fig = s[i:j]; s = s[:i] + s[j:]
k = s.index(B + "section{The construction as a decision tree}")
s = s[:k] + fig + "\n" + s[k:]
open(p, "w", encoding="utf-8").write(s)
print("ok")
