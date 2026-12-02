"""Restructure big.tex from the crux's three Parts into BIG's planned Parts (13 Nov).

I   part:select   The kinematic selection            (sec:fibre, sec:why, sec:type)
II  part:finite   The finite geometry and the global form (sec:finite, sec:global)
III part:branch   The branchings                      (drafted separately; inserted before Part IV)
IV  part:limits   What no dynamics tested supplies   (sec:gauge ... sec:rigid)
V   part:declared What declaring the vacuum gives    (sec:numbers, sec:declared)
VI  part:ledger   The ledger                          (sec:ledger, sec:supply, sec:conclusion)

Run from big_paper/. Keeps a copy in working/big_before_parts.tex. Every anchor must match exactly once.
"""
import shutil

p = "big.tex"
s = open(p, encoding="utf-8", newline="").read()
shutil.copy(p, "../../archive/papers/BIG_complete_construction_superseded/working/big_before_parts.tex")


def rep(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)


rep(r"\part{What the space of metrics selects}\label{part:select}",
    r"\part{The kinematic selection}\label{part:select}")
rep("\\section{The finite geometry}\\label{sec:finite}",
    "%======================================================================\n"
    "\\part{The finite geometry and the global form}\\label{part:finite}\n\n"
    "\\section{The finite geometry}\\label{sec:finite}")
rep(r"\part{What it does not supply}\label{part:limits}",
    "% Part III, The branchings (part:branch), is inserted immediately above this line.\n"
    r"\part{What no dynamics tested supplies}\label{part:limits}")
rep("\\section{The numbers}\\label{sec:numbers}",
    "%======================================================================\n"
    "\\part{What declaring the vacuum gives}\\label{part:declared}\n\n"
    "\\section{The numbers}\\label{sec:numbers}")
rep("\\part{The ledger}\\label{part:ledger}\n\n\\section{What declaring the vacuum gives}",
    "\\section{What declaring the vacuum gives}")
rep("\\section{What is declared, what was removed, what is predicted}\\label{sec:ledger}",
    "%======================================================================\n"
    "\\part{The ledger}\\label{part:ledger}\n\n"
    "\\section{What is declared, what was removed, what is predicted}\\label{sec:ledger}")

old_read = (r"Part~\ref{part:select} (Sections~\ref{sec:fibre}--\ref{sec:global}) gives the selection, Part~\ref{part:limits}" "\n"
            r"(Sections~\ref{sec:gauge}--\ref{sec:numbers}) what the geometry does not supply, Part~\ref{part:ledger}" "\n"
            r"(Sections~\ref{sec:declared}--\ref{sec:supply}) the ledger, and Appendix~\ref{app:doors} every route we treated as a" "\n"
            r"door, with its status.")
new_read = (r"Section~\ref{sec:tree} draws the construction as a decision tree and serves as an index. Part~\ref{part:select}" "\n"
            r"(Sections~\ref{sec:fibre}--\ref{sec:type}) gives the kinematic selection, Part~\ref{part:finite}" "\n"
            r"(Sections~\ref{sec:finite}--\ref{sec:global}) the finite geometry and the global form, Part~\ref{part:limits}" "\n"
            r"(Sections~\ref{sec:gauge}--\ref{sec:rigid}) what no dynamics we tested supplies, Part~\ref{part:declared}" "\n"
            r"(Sections~\ref{sec:numbers}--\ref{sec:declared}) what declaring the vacuum gives, Part~\ref{part:ledger}" "\n"
            r"(Sections~\ref{sec:ledger}--\ref{sec:supply}) the ledger, and Appendix~\ref{app:doors} every route we treated as a" "\n"
            r"door, with its status." "\n"
            r"% When Part III (part:branch) is merged, add it to this list.")
rep(old_read, new_read)

open(p, "w", encoding="utf-8", newline="").write(s)
print("restructured")
