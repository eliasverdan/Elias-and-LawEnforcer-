"""Append a dated cross-reference to Test S-nu-T below Test S-nu's results (Test S-nu's prefix is checked before and
after)."""
import hashlib
import pathlib

SR = pathlib.Path(__file__).resolve().parents[2]
P = SR / 'RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED = 'f62556eb38337cd220961196f4e5cb43f360b2a00202ada664928866a74666c1'
data = P.read_bytes()
assert hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest() == EXPECTED
assert b'### Addendum (15 October 2026)' not in data
text = """
### Addendum (15 October 2026): Test S-nu-T, the tail rule

- Test S-nu-T (SR/RESULTS_2026-10-14_testS-nu-T_tail_rule.md, frozen 077846e2, refereed, run 1) lowered Test BAU's
  tail threshold from z_start = 3 to 2 (decisive) and 1 (recorded), re-searched grid points 2-7 and followed every pass
  to its fixed point. Verdict: EDGE-ROBUST, qualifier "edge-robust at z_tail = 2 and 1".
  - At z_tail = 2: 12 cells and 8 fixed points at or above sigma_hi (sigma up to 35 and 25; fixed points at
    1.26e13-2.32e13 GeV), 6 of them with interior producers.
  - At z_tail = 1: four fixed points at or above sigma_hi (sigma 4.7-15.1), their producers relativistic at the start
    (z_start <= 0.71).
- So Observation 2's caveat (the tail edge) is retired. P_U SUPERSELECTED is cited under X-parity P; under P o Z2^L
  the stricter rule leaves only fixed points below sigma_hi (MARGINAL), as Observation 1 anticipated.
- The carriers of this run do not themselves survive the stricter rule (none stays strict at z_tail 2 or 1); the
  OVERLAP survives through new passes and fixed points. The verdict and every label above are unchanged.
"""
text.encode('ascii')
P.write_bytes(data + text.encode('ascii'))
d2 = P.read_bytes()
assert hashlib.sha256(d2[:d2.index(MARKER) + len(MARKER)]).hexdigest() == EXPECTED
print('appended %d bytes; prefix intact' % len(text))
