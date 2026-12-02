"""V2 item 6: spot-check Ub's file:line trace entries (P-1, F-1, L-6, L-7, L-9, K-2) and the DW citation.

Each entry: (label, path, first line, last line, phrase). PASS if the phrase occurs (whitespace-normalised,
case-insensitive) within the stated lines. CONTROL: every entry is re-tested with the line window shifted by +60
lines, which must FAIL (else the phrase is too generic to discriminate a wrong line number).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import re, pathlib

ROOT = pathlib.Path(str(_REPO))
SR = ROOT / "code"
RS = ROOT / "archive/papers/restatement_paper/restatement.tex"
RA = SR / "../archive/papers/reading_A"
SPL = SR / "../archive/papers/reading_A_split_2026-10-22"
SH = ROOT / "archive/record/START_HERE.md"
PP = ROOT / "archive/record/PAPERS.md"
CTX = ROOT / "archive/record/context/spectral_route.md"

E = [
    ("P-1", RS, 2552, 2552, r"M_t=181.7\pm0.6"),
    ("P-1", RS, 2561, 2561, r"M_t=176.9\pm0.8"),
    ("P-1", RS, 2564, 2564, r"M_t=186.2"),
    ("P-1", RA / "appA_numerics.tex", 907, 908, r"M_t=181.7402"),
    ("P-1", RA / "appA_numerics.tex", 912, 913, r"a miss of \(13.6\) GeV"),
    ("P-1", RA / "sec8_status.tex", 208, 208, r"M_t=186.2\) GeV (A.37, DEAD)"),
    ("P-1", SH, 1604, 1604, "predicts M_t = 181.7"),
    ("P-1", PP, 219, 220, "181.7 GeV"),
    ("F-1", RA / "sec3b_correlated.tex", 178, 178, "no nonzero stationary point"),
    ("F-1", RA / "sec3b_correlated.tex", 189, 190, r"strictly decreasing whenever \(D_F\ne0\)"),
    ("F-1", RA / "sec3b_correlated.tex", 198, 199, "No cutoff function supports a finite tree vacuum"),
    ("F-1", RA / "sec8_status.tex", 50, 52, "no cutoff\nfunction supports a finite tree vacuum"),
    ("F-1", RA / "main.tex", 111, 113, "monotone in the finite"),
    ("L-6", RA / "sec7_spectral.tex", 613, 620, "cutoff function of either sign"),
    ("L-6", RA / "main.tex", 127, 130, "for any cutoff a preference"),
    ("L-6", RS, 1691, 1692, "a cutoff of either\nsign can keep the gauge sector healthy"),
    ("L-6", SH, 1153, 1161, "for every cutoff function F"),
    ("L-7", RS, 134, 136, "extensions of Theorem"),
    ("L-7", SPL / "lock" / "conclusion.tex", 14, 15, "extensions to curved and flat gauge backgrounds"),
    ("L-7", PP, 214, 215, "extension to curved and compact backgrounds"),
    ("L-7", CTX, 37, 37, "curved and compact backgrounds"),
    ("L-7", SH, 2152, 2152, "covers every flat connection"),
    ("L-9", RA / "sec7_spectral.tex", 672, 675, "sixteen of forty random sign-changing"),
    ("L-9", RA / "appA_numerics.tex", 462, 466, "sixteen of forty random sign-changing"),
    ("L-9", SH, 1162, 1163, "16 of 40 random sign-changing"),
    ("K-2", RA / "sec4_lorentzian.tex", 505, 511, "removes the doubling"),
    ("K-2", RA / "sec6_dirac.tex", 77, 82, "removes the doubling"),
    ("K-2", SPL / "fg" / "sec4_lorentzian.tex", 514, 519, "removes the doubling"),
    ("K-2", SPL / "fg" / "sec6_dirac.tex", 81, 81, "removes the doubling"),
    ("DW", RS, 2729, 2731, "2012.00712"),
]


def norm(s):
    return re.sub(r"\s+", " ", s).strip().lower()


out = []
npass = nctrl = 0
for lab, path, a, b, phrase in E:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    win = norm(" ".join(lines[a - 1:b]))
    ok = norm(phrase) in win
    sh = norm(" ".join(lines[a - 1 + 60:b + 60]))
    ctrl_fail = norm(phrase) not in sh
    npass += ok
    nctrl += ctrl_fail
    out.append("%-4s %-60s l.%d-%d  %s  | control(+60) %s | %s"
               % (lab, str(path.relative_to(ROOT))[-60:], a, b, "PASS" if ok else "FAIL",
                  "fails as required" if ctrl_fail else "DID NOT FAIL", " ".join(lines[a - 1:b])[:150]))
out.append("")
out.append("entries %d: PASS %d ; controls failing as required %d" % (len(E), npass, nctrl))
print("\n".join(out))
with open(__file__.replace(".py", "_output.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(out) + "\n")
