"""START_HERE.md (CRLF): the tail-boundary follow-up bullet becomes Test S-nu-T's result (15 Oct).  Byte-level,
newline-preserving; the anchor must occur exactly once."""
import pathlib

P = pathlib.Path(__file__).resolve().parents[3] / 'archive/record/START_HERE.md'
raw = P.read_bytes()
assert b'\r\n' in raw
s = raw.decode('utf-8').replace('\r\n', '\n')
old = """  - Tail-boundary follow-up (14 Oct, scoped and dry-run, not frozen;
    `spectral_route_2026-09/notes/test_s_nu_tail_2026-10-14/`). Because the tail threshold enters only through the tail
    set, the OVERLAP already survives thresholds of 2.9 and 3/1.4 with no new evaluation. Test BAU-E's thresholds 2
    and 1 remain open; a draft test (Test S-nu-T: carriers re-evaluated plus a grid re-search at k3–k7, decisive at
    z_tail = 2) is ready for the author's decisions."""
new = """  - **The tail edge: Test S-nu-T (14–15 Oct, pre-registered, refereed, run; EDGE-ROBUST).**
    (`spectral_route_2026-09/RESULTS_2026-10-14_testS-nu-T_tail_rule.md`, frozen 077846e2, run 1; notes in
    `spectral_route_2026-09/notes/test_s_nu_tail_2026-10-14/`.) Because the tail threshold enters only through the tail
    set, the record already kept the OVERLAP at thresholds 2.9 and 3/1.4. Test S-nu-T lowered the threshold to Test
    BAU-E's 2 (decisive) and 1 (recorded), re-searched grid points 2–7 and followed every pass to its fixed point.
    - At z_tail = 2: 12 grid-cell entries and 8 exact fixed points clear σ_hi (σ up to 35 and 25; fixed points at
      1.26e13–2.32e13 GeV), 6 of them with interior producers. At z_tail = 1: four fixed points (σ 4.7–15.1) whose
      producers are relativistic at the start (z_start ≤ 0.71). The first stage reproduced Test S-nu exactly (1298
      points); the carriers are TEMPERATURE-ROBUST.
    - So the tail-edge caveat is retired: the OVERLAP is "edge-robust at z_tail = 2 and 1". P_U SUPERSELECTED is cited
      under X-parity P; under P∘Z₂ᴸ the stricter rule leaves only MARGINAL fixed points. Test S-nu's own carriers do
      not survive the stricter rule; new passes and fixed points carry it."""
n = s.count(old)
assert n == 1, n
s = s.replace(old, new)
P.write_bytes(s.replace('\n', '\r\n').encode('utf-8'))
chk = P.read_bytes()
assert chk.count(b'\r\n') == chk.count(b'\n'), 'mixed newlines'
print('START_HERE updated; CRLF preserved')
