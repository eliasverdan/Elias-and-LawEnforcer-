"""Second round on the restatement and its submission copy: the referee's fixes (../referee_papers.txt, 31 Oct).

    python apply_rs_round2.py [--check]

Run after apply_rs.py. Items: R1 (n at mu = M_t), R6 (the hybrid is an estimate), R7 ("class by class"), R11 and
R12 (all couplings read at mu = M_t; one erratum style), R13 (rem:local's order and the K symbol), R19 (the proper-time
argument in rem:lockscope (iii)) and R20 (one more headline copy without phi = 0).
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[5]
FILES = {
    'RS': ROOT / "archive/papers/restatement_paper/restatement.tex",
    'RSsub': ROOT / "archive/papers/restatement_paper/submission_draft_2026-10-22/restatement.tex",
}
BOTH = ('RS', 'RSsub')
EDITS = [
    ('R1 n at mu = M_t', BOTH, r"""The Higgs mass fixes \(n=1.98\).""", r"""The Higgs mass fixes \(n=1.97\)."""),
    ('R6 hybrid estimate', BOTH, r"""time, at best \(M_t=185.6\)~GeV (A17).""",
     r"""time, at best \(M_t\approx185.6\)~GeV (A17)."""),
    ('R7 class by class', BOTH, r"""cutoffs, the extensions of Theorem~\ref{thm:lock} to curved and to flat gauge
backgrounds,""", r"""cutoffs, the extensions of Theorem~\ref{thm:lock} to curved and, class by class,
to flat gauge backgrounds,"""),
    ('R11 protocol', BOTH, r"""\cite{Buttazzo}, the top Yukawa coupling read at \(\mu=M_t\).""",
     r"""\cite{Buttazzo} and the couplings read at \(\mu=M_t\)."""),
    ('R11/R12 A12 row', BOTH,
     r"""; the top masses read \(y_t\) at \(\mu=M_t\), the runs' self-consistent lines (erratum of 30 October 2026 in the RESULTS file)\\""",
     r"""; the top masses read the couplings at \(\mu=M_t\), the runs' self-consistent lines (erratum, 30 Oct 2026)\\"""),
    ('R11/R12 A17 row', BOTH, r"""; its best \(M_t\) reads \(y_t\) at \(\mu=M_t\) (erratum of 30 Oct 2026)\\""",
     r"""; its best \(M_t\) reads the couplings at \(\mu=M_t\) (erratum, 30 Oct 2026)\\"""),
    ('R13 rem:local', BOTH, r"""have mass squared, in units where the scalar
kinetic term is \(K=\tfrac12\Tr(D_\mu D)^2\) (the spectral action's own kinetic
term is \(2c_4K\), so a physical mass squared is the value divided by \(2c_4\)),
\(-2c_2+4c_4\bigl(m(e_R)^2+m(u_R)^2\bigr)\).""", r"""have mass squared
\(-2c_2+4c_4\bigl(m(e_R)^2+m(u_R)^2\bigr)\), in units where the scalar kinetic term
is \(\mathcal K=\tfrac12\Tr(D_\mu D)^2\); the spectral action's own kinetic term is
\(2c_4\mathcal K\), so a physical mass squared is this value divided by \(2c_4\)."""),
    ('R19 proper time', BOTH, r"""reduces, for every real-part
rule, to the theorem with a real cutoff.""", r"""reduces, by the proper-time
argument with imaginary \(\tau\), for every real-part rule, to the theorem with a
real cutoff."""),
    ('R20 prior work', BOTH, r"""fields in flat space, Theorem~\ref{thm:lock} explains why its Majorana-shape
part cannot be repaired within the spectral action, and""", r"""fields in flat space with the bidoublet off, Theorem~\ref{thm:lock} explains why
its Majorana-shape part cannot be repaired within the spectral action without a
gauge ghost, and"""),
]


def main():
    check = '--check' in sys.argv
    texts = {k: p.read_bytes().decode('ascii') for k, p in FILES.items()}
    bad = []
    for label, files, old, new in EDITS:
        for f in files:
            n = texts[f].count(old)
            print(f'{label:22s} {f:6s} count={n}')
            if n != 1:
                bad.append((label, f, n))
            elif not check:
                texts[f] = texts[f].replace(old, new)
    if bad:
        print('FAILED:', bad)
        sys.exit(1)
    if not check:
        for k, p in FILES.items():
            p.write_bytes(texts[k].encode('ascii'))
        print('applied', sum(len(f) for _, f, _, _ in EDITS), 'edits')


if __name__ == '__main__':
    main()
