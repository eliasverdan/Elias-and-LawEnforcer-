"""Apply the audit's phi = 0 and completely-monotone corrections (findings L-2, L-7) to the lock paper's new text.

    python apply_lock_new_text.py [--check]

The lock paper's abstract, introduction and conclusion are written in
spectral_route_2026-09/paper_reading_A_split_2026-10-22/new_text/ and assembled by tools/split.py; its other
corrections are in tools/cleanup_lock.py (block "30 October 2026: spectral-action audit"). Runs on the committed
new text. Revised on 31 Oct after the referee (../referee_papers.txt): phi = 0 now governs the Majorana reading and
the lock, not Schur convexity in the finite spectrum, which holds at any constant D_F (R4); the flat-background
extension holds class by class (R7).
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[5]
NEW = ROOT / "archive/papers/reading_A_split_2026-10-22/new_text"
EDITS = [
    # The arXiv abstract must stay within 1,920 characters (tools/abstracts.py), hence the short forms.
    ('lock_front.tex', r"""In flat space with constant
fields the obstruction is one inequality:""", r"""In flat space with constant
fields (bidoublet off) the obstruction is one inequality:"""),
    ('lock_front.tex', r"""A physical outside phase at a boundary does not
select the Standard Model vacuum either.""", r"""A physical outside phase at a boundary does not
select that vacuum either."""),
    ('lock_intro.tex', r"""In flat space with constant fields, for a positive cutoff the
action is Schur-convex in the finite spectrum, so a rank-one spectrum, on the composite cone the Standard Model line up
to gauge, is its fixed-norm maximum (Proposition~\ref{prop:schur}); for an admissible cutoff of either sign, a
preference""", r"""In flat space with constant fields, for a positive cutoff the
action is Schur-convex in the finite spectrum, so with the bidoublet off a rank-one Majorana spectrum, on the composite
cone the Standard Model line up to gauge, is its fixed-norm maximum (Proposition~\ref{prop:schur}); for an admissible
cutoff of either sign, again with the bidoublet off, a preference"""),
    ('lock_intro.tex', r"""The results hold for one
family, in flat space with constant finite fields, unless a remark states otherwise.""", r"""The results hold for one
family, in flat space with constant finite fields, unless a remark states otherwise; read on the Majorana
block, Proposition~\ref{prop:schur} and Theorem~\ref{thm:lock} also take the bidoublet off (\(\phi=0\))."""),
    ('lock_conclusion.tex', r"""fixed-norm maximum of the action, and for an admissible cutoff of either sign a
preference""", r"""fixed-norm maximum of the action, and with the bidoublet off, for an admissible cutoff of either sign, a
preference"""),
    ('lock_conclusion.tex', r"""flat space with constant finite fields, one family,
and the gauge form factor""", r"""flat space with constant finite fields, the bidoublet off for the lock, one family,
and the gauge form factor"""),
    ('lock_conclusion.tex', r"""and records the extensions to curved and flat gauge backgrounds.""",
     r"""and records the extensions, for completely monotone cutoffs, to curved and, class by class, to flat gauge
backgrounds."""),
]


def main():
    check = '--check' in sys.argv
    texts = {}
    bad = []
    for name, old, new in EDITS:
        t = texts.setdefault(name, (NEW / name).read_bytes().decode('ascii'))
        n = t.count(old)
        print(f'{name:22s} count={n}')
        if n != 1:
            bad.append((name, n))
        else:
            texts[name] = t.replace(old, new)
    if bad:
        print('FAILED:', bad)
        sys.exit(1)
    if not check:
        for name, t in texts.items():
            (NEW / name).write_bytes(t.encode('ascii'))
        print('applied', len(EDITS), 'edits')


if __name__ == '__main__':
    main()
