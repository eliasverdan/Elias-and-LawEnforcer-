"""START_HERE.md (CRLF): correct the Test S-nu entry's tail-boundary statement (14 Oct scoping) and point to the
scoping of the tail-boundary follow-up.  Byte-level, newline-preserving; every anchor must occur exactly once."""
import pathlib

P = pathlib.Path(__file__).resolve().parents[3] / 'archive/record/START_HERE.md'
raw = P.read_bytes()
assert b'\r\n' in raw
s = raw.decode('utf-8').replace('\r\n', '\n')
R = [
    ("""    have σ ≥ σ_hi (up to 87 and 53), all at M_WR = 1.0e13–2.4e13 GeV, carried by L-II's untuned sub-scan (X-parity P)
    with the producing state at the tail boundary. Stage R0 reproduced Test BAU-L exactly; the result holds in every
    precision variant and with Test BAU's literal reheating temperature.""",
     """    have σ ≥ σ_hi (up to 87 and 53), all at M_WR = 1.0e13–2.4e13 GeV, carried by L-II's untuned sub-scan (X-parity P).
    The grid-cell carriers have their producing state at the tail boundary (z = 3); the exact fixed points mostly inside
    it (z = 2.06–2.98; corrected 14 Oct, the results' Observation 2 had said all at z = 3). Stage R0 reproduced Test
    BAU-L exactly; the result holds in every precision variant and with Test BAU's literal reheating temperature."""),
    ("""  - The restatement records it (14 Oct): the W_B sector is a declared alternative in Remark rem:principles and the
    Conclusion, no longer undecided (`restatement_paper/checks/wb_sector_2026-10-14_apply.py`, 40 pp).""",
     """  - The restatement records it (14 Oct): the W_B sector is a declared alternative in Remark rem:principles and the
    Conclusion, no longer undecided (`restatement_paper/checks/wb_sector_2026-10-14_apply.py`, 40 pp).
  - Tail-boundary follow-up (14 Oct, scoped and dry-run, not frozen;
    `spectral_route_2026-09/notes/test_s_nu_tail_2026-10-14/`). Because the tail threshold enters only through the tail
    set, the OVERLAP already survives thresholds of 2.9 and 3/1.4 with no new evaluation. Test BAU-E's thresholds 2
    and 1 remain open; a draft test (Test S-nu-T: carriers re-evaluated plus a grid re-search at k3–k7, decisive at
    z_tail = 2) is ready for the author's decisions."""),
]
for a, b in R:
    n = s.count(a)
    assert n == 1, (n, a[:80])
    s = s.replace(a, b)
P.write_bytes(s.replace('\n', '\r\n').encode('utf-8'))
chk = P.read_bytes()
assert chk.count(b'\r\n') == chk.count(b'\n'), 'mixed newlines'
print('START_HERE updated (%d anchors); CRLF preserved' % len(R))
