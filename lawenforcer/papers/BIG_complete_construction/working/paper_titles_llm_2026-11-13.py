"""Set the final titles (author: "you can choose the titles") and replace every paper's statement on the use of
large language models with one disclosure in current journal/arXiv style (13 Nov 2026). Run from the repo root.

Titles chosen:
  BIG   The space of Lorentzian metrics and the Standard Model: the complete construction, its branchings and what it
        leaves to be declared
  SHORT What the space of Lorentzian metrics selects in the Standard Model, and what it leaves to be declared
        (the crux's title; the crux itself is not posted)
  S3    A gauge-kinetic lock on the Majorana vacuum of the spectral Pati--Salam model
"""
import re

BIG_T = ("The space of Lorentzian metrics and the Standard Model: the complete construction, its branchings and what "
         "it leaves to be declared")
SHORT_T = "What the space of Lorentzian metrics selects in the Standard Model, and what it leaves to be declared"
S3_T = "A gauge-kinetic lock on the Majorana vacuum of the spectral Pati--Salam model"


def disclosure(kind, record_clause, scripts_clause):
    return (
        "\\section*{Use of generative AI}\n"
        f"Generative AI tools were used extensively in preparing this {kind}. Large language models of the Claude family\n"
        "(Anthropic), used through the Claude Code environment in 2026, helped to derive and check calculations, to write\n"
        "and run the verification scripts, to search and summarise the literature, and to draft and edit the text. They\n"
        f"also served as referees: {record_clause} These model-based reads are not a substitute for independent peer\n"
        f"review. {scripts_clause} Bibliographic entries were checked against INSPIRE-HEP, arXiv or Crossref where these\n"
        "list them. The models are not authors. The author directed the research, made the decisions recorded in it, and\n"
        "takes full responsibility for the content of this paper, including any remaining errors.\n"
    )


REC = ("each result entered the research record~\\cite{Record} only after a read by a separate model instance that had "
       "not produced it, and the reports and their dispositions are archived with the record.")

papers = {
    "BIG_complete_construction/big.tex": dict(kind="paper", rec=REC,
        scr="The numerical claims are reproduced by the scripts listed in Appendix~\\ref{app:sources}.",
        title=("\\title{The space of Lorentzian metrics and the Standard Model:\\\\\n"
               "the complete construction, its branchings and what it leaves to be declared}"),
        pdftitle=BIG_T, date="\\date{13 November 2026}"),
    "SHORT_what_metrics_select/short.tex": dict(kind="paper", rec=REC,
        scr="The numerical claims are reproduced by the scripts of the research record.",
        title=("\\title{What the space of Lorentzian metrics selects\\\\\n"
               "in the Standard Model, and what it leaves to be declared}"),
        pdftitle=SHORT_T, date=None),
    "S2_lms_contour/S2.tex": dict(kind="paper", rec=REC + " This paper was also read by such a referee.",
        scr="The numerical claims are reproduced by the scripts of Appendix~\\ref{app:scripts}.",
        title=None, pdftitle=None, date=None),
    "S2b_cone_angle_note/S2b.tex": dict(kind="note", rec=REC,
        scr="The numerical claims are reproduced by the scripts of Appendix~\\ref{app:scripts}.",
        title=None, pdftitle=None, date=None),
    "S3_lock/S3.tex": dict(kind="paper", rec=REC + " This paper was also read by such a referee.",
        scr="The checks of Appendix~\\ref{app:num} are reproduced by the scripts named there.",
        title=("\\title{A gauge-kinetic lock on the Majorana vacuum\\\\\n"
               "of the spectral Pati--Salam model}"),
        pdftitle="A gauge-kinetic lock on the Majorana vacuum of the spectral Pati-Salam model", date=None),
    "S4_lorentzian_real_structure/S4.tex": dict(kind="paper", rec=REC + " This paper was also read by such a referee.",
        scr="The statements checked numerically are reproduced by the script of Appendix~\\ref{app:script}.",
        title=None, pdftitle=None, date=None),
    "S5_naturality/S5.tex": dict(kind="paper", rec=REC + " This paper was also read by such a referee.",
        scr="The computational checks are reproduced by the scripts in the ancillary folder.",
        title=None, pdftitle=None, date=None),
}

for path, d in papers.items():
    s = open(path, encoding="utf-8", newline="").read()
    # replace the LLM section: from its heading to the next \appendix or \begin{thebibliography}
    m = re.search(r"\\section\*\{Use of large language models\}.*?(?=\\appendix|\\begin\{thebibliography\})", s, re.S)
    assert m, path
    s = s[:m.start()] + disclosure(d["kind"], d["rec"], d["scr"]) + "\n" + s[m.end():]
    if d["title"]:
        t = re.search(r"\\title\{.*?\}\n(?=\\author)", s, re.S)
        assert t, path
        s = s[:t.start()] + d["title"] + "\n" + s[t.end():]
    if d["pdftitle"]:
        s, n = re.subn(r"pdftitle=\{[^}]*\}", "pdftitle={" + d["pdftitle"].replace("\\", "\\\\") + "}", s)
        assert n == 1, path
    if d["date"]:
        s, n = re.subn(r"\\date\{[^}]*\}", d["date"].replace("\\", "\\\\"), s)
        assert n == 1, path
    # the Big bibitem in SHORT and S3
    s = re.sub(r"(\\bibitem\{Big\} L\.~McCurrach, \\emph\{)[^}]*(\})", lambda mm: mm.group(1) + BIG_T + mm.group(2), s)
    open(path, "w", encoding="utf-8", newline="").write(s)
    print("done", path)
