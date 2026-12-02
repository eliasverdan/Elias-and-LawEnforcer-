"""START_HERE.md (CRLF): the Test S-nu entry (13 Oct) and a pointer from Test S.  Byte-level, newline-preserving;
every anchor must occur exactly once."""
import pathlib

P = pathlib.Path(__file__).resolve().parents[3] / 'archive/record/START_HERE.md'
raw = P.read_bytes()
assert b'\r\n' in raw
s = raw.decode('utf-8').replace('\r\n', '\n')

R = [
    ("## Where things stand (12 October 2026)", "## Where things stand (13 October 2026)"),
    ("### Since 27 September (28 Sep – 12 Oct)", "### Since 27 September (28 Sep – 13 Oct)"),
    ("""  - Test S (`…_testS_superselected_D5.md`): MARGINAL.
    - The twisted gap of L(3,1) reaches the D5 shape tachyon (σ = 1.01–1.11) only for the lightest
      doublet-content spectra.
    - No entry reaches the margin σ ≥ 2.04.
    - Label B FAIL; P_U INCONCLUSIVE.""",
     """  - Test S (`…_testS_superselected_D5.md`): MARGINAL.
    - The twisted gap of L(3,1) reaches the D5 shape tachyon (σ = 1.01–1.11) only for the lightest
      doublet-content spectra.
    - No entry reaches the margin σ ≥ 2.04.
    - Label B FAIL; P_U INCONCLUSIVE.
    - Decided under the spectral link on 13 Oct by Test S-nu (below): OVERLAP."""),
    ("""- **Housekeeping.** Git now ignores the `*_checkpoint.jsonl` run checkpoints (`.gitignore`). They""",
     """- **The last undecided vacuum mechanism: Test S under the spectral link (13 Oct, pre-registered, refereed, run).**
  (`spectral_route_2026-09/notes/test_s_nu_2026-10-13/`: scoping, build report, referee report and dispositions;
  Test S-nu, `spectral_route_2026-09/RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md`, frozen e49ee447, run 1;
  uncommitted.)
  - Test S was MARGINAL because its near-threshold spectra had their leptogenesis computed at M_WR = m_R, a W_R mass
    the spectral link does not give them. Test S-nu reruns Test BAU-L's cone cards on a grid of W_R masses
    (m_R × 1.25^−k, k = 0–7) and follows every strict pass to the W_R mass where its leptogenesis W_R mass equals its
    link mass √(ΣM²/8).
  - **OVERLAP; P_U SUPERSELECTED.** 116 L1-consistent strict entries. 17 grid-cell entries and 25 exact fixed points
    have σ ≥ σ_hi (up to 87 and 53), all at M_WR = 1.0e13–2.4e13 GeV, carried by L-II's untuned sub-scan (X-parity P)
    with the producing state at the tail boundary. Stage R0 reproduced Test BAU-L exactly; the result holds in every
    precision variant and with Test BAU's literal reheating temperature.
  - So D5 is kinematically stabilisable in the W_B sector for these spectra: a metastable choice of sector, not
    dynamics, and the input count does not fall. Under X-parity P∘Z₂ᴸ the OVERLAP rests on one grid-cell entry whose
    exact fixed point is not a strict pass (fragile); under P it is robust.
- **Housekeeping.** Git now ignores the `*_checkpoint.jsonl` run checkpoints (`.gitignore`). They"""),
]
for a, b in R:
    n = s.count(a)
    assert n == 1, (n, a[:80])
    s = s.replace(a, b)
P.write_bytes(s.replace('\n', '\r\n').encode('utf-8'))
chk = P.read_bytes()
assert chk.count(b'\r\n') == chk.count(b'\n'), 'mixed newlines'
print('START_HERE updated (%d anchors); CRLF preserved' % len(R))
