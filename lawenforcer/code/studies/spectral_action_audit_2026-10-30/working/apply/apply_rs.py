"""Apply the spectral-action audit's corrections (NOTE.md sec. 4) to the restatement and its submission copy.

    python apply_rs.py            apply; every edit must match exactly once in each file it names
    python apply_rs.py --check    report the counts only, write nothing

RS = restatement_paper/restatement.tex, RSsub = restatement_paper/submission_draft_2026-10-22/restatement.tex.
Each edit names the files it applies to. The submission copy's abstract already carries the phi = 0 qualifier.
Finding labels refer to NOTE.md sec. 3 (P-1, F-2, L-2, L-6, L-7, L-8, U1-f, the Lorentzian condition).
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[5]
FILES = {
    'RS': ROOT / "archive/papers/restatement_paper/restatement.tex",
    'RSsub': ROOT / "archive/papers/restatement_paper/submission_draft_2026-10-22/restatement.tex",
}
BOTH = ('RS', 'RSsub')
EDITS = []


def E(label, files, old, new):
    EDITS.append((label, files, old, new))


# L-2: the abstract drops phi = 0 and one family (the submission copy is fixed).
E('L-2 abstract', ('RS',), r"""action, disfavours the Standard Model vacuum: in the simplest setting, flat space
with constant Majorana fields, favouring it for any admissible cutoff would
require a ghost,""", r"""action, disfavours the Standard Model vacuum: in the simplest setting, one family
in flat space with constant Majorana fields and the bidoublet off, favouring it
for any admissible cutoff would require a ghost,""")

# L-7: the curved and flat-connection extensions hold for completely monotone cutoffs.
E('L-7 fuller draft', BOTH, r"""draft of this paper \cite{RSFull} also proves the extensions of
Theorem~\ref{thm:lock} to curved and to flat gauge backgrounds,""", r"""draft of this paper \cite{RSFull} also proves, for completely monotone
cutoffs, the extensions of Theorem~\ref{thm:lock} to curved and to flat gauge
backgrounds,""")

# L-6: "It cannot" is proved for admissible cutoffs.
E('L-6 It cannot', BOTH, r"""keep the gauge sector healthy and still reverse the shape. It cannot.""",
  r"""keep the gauge sector healthy and still reverse the shape. For an admissible
cutoff, defined below, it cannot.""")

# L-2: the lock's scope remark.
E('L-2 lockscope', BOTH, r"""The theorem holds for flat Euclidean space, constant finite fields, one""",
  r"""The theorem holds for flat Euclidean space, constant finite fields with the
bidoublet off (\(\phi=0\)), one""")

# The Lorentzian lock class needs the profile to vanish to second order at t = 0.
E('Lorentzian condition', BOTH, r"""cutoff class of \cite{DangWrochna} reduces, for every real-part rule, to the
theorem with a real cutoff.""", r"""cutoff class of \cite{DangWrochna}, whose profile \(\varphi\) in
\(f(x)=\int_0^\infty\varphi(t)e^{-itx}\,dt\) vanishes to second order at \(t=0\)
(otherwise the constant-mass density diverges), reduces, for every real-part
rule, to the theorem with a real cutoff.""")

# U1-f: Li's coefficients are renamed, so that c_2 is not also the spectral a_2 coefficient.
E('U1-f Li 1', BOTH, r"""\(-c_1\tr[(H^\dagger H)^2]+c_2(\tr H^\dagger H)^2\) with \(c_2>c_1>0\) has""",
  r"""\(-\ell_1\tr[(H^\dagger H)^2]+\ell_2(\tr H^\dagger H)^2\) with \(\ell_2>\ell_1>0\) has""")
E('U1-f Li 2', BOTH, r"""\((\alpha,\eta,\kappa)=(c_2-c_1,4c_1,-4c_1)\)""",
  r"""\((\alpha,\eta,\kappa)=(\ell_2-\ell_1,4\ell_1,-4\ell_1)\)""")
E('U1-f Li 3', BOTH, r"""\(\eta=4c_1>0\) and \(\eta+\kappa/4=3c_1>0\)""",
  r"""\(\eta=4\ell_1>0\) and \(\eta+\kappa/4=3\ell_1>0\)""")
E('U1-f Li 4', BOTH, r"""\((c_2-c_1)(\tr H^\dagger H)^2\) on the whole linear field.""",
  r"""\((\ell_2-\ell_1)(\tr H^\dagger H)^2\) on the whole linear field.""")

# L-8: prop:notree holds for a positive cutoff, below the cutoff.
E('L-8 radially', BOTH, r"""radially the exact action has none""",
  r"""radially, for a positive cutoff, the exact action has none below the cutoff""")

# F-2: rem:local's mass squared is in the units of K = (1/2) Tr (D_mu D)^2.
E('F-2 rem:local', BOTH, r"""directions of an aligned vacuum have mass squared""",
  r"""directions of an aligned vacuum have mass squared, in units where the scalar
kinetic term is \(K=\tfrac12\Tr(D_\mu D)^2\) (the spectral action's own kinetic
term is \(2c_4K\), so a physical mass squared is the value divided by \(2c_4\)),""")

# P-1: the top masses with y_t read at mu = M_t, as the NNLO pole-mass fit requires.
E('P-1 protocol', BOTH, r"""with NNLO pole masses
\cite{Buttazzo}.""", r"""with NNLO pole masses
\cite{Buttazzo}, the top Yukawa coupling read at \(\mu=M_t\).""")
E('P-1 Test A', BOTH, r"""\(M_t=181.7\pm0.6\)~GeV, against""", r"""\(M_t=181.3\pm0.6\)~GeV, against""")
E('P-1 Test C.1', BOTH, r"""\(M_t=176.9\pm0.8\)~GeV""", r"""\(M_t=176.7\pm0.8\)~GeV""")
E('P-1 hybrid', BOTH, r"""time, at best \(M_t=186.2\)~GeV (A17).""", r"""time, at best \(M_t=185.6\)~GeV (A17).""")
E('P-1 A12 row', BOTH, r"""the computation report \texttt{results/pt\_AC\_report.txt}\\""",
  r"""the computation report \texttt{results/pt\_AC\_report.txt}; the top masses read \(y_t\) at \(\mu=M_t\), the runs' self-consistent lines (erratum of 30 October 2026 in the RESULTS file)\\""")
E('P-1 A17 row', BOTH, r"""\texttt{hyb\_run.py}, \texttt{hfh\_run.py}\\""",
  r"""\texttt{hyb\_run.py}, \texttt{hfh\_run.py}; its best \(M_t\) reads \(y_t\) at \(\mu=M_t\) (erratum of 30 Oct 2026)\\""")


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
    if check:
        return
    for k, p in FILES.items():
        t = texts[k]
        t.encode('ascii')
        p.write_bytes(t.encode('ascii'))
    print('applied', sum(len(f) for _, f, _, _ in EDITS), 'edits')


if __name__ == '__main__':
    main()
