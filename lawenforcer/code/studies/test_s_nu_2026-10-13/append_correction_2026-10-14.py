"""Append a dated correction of Observation 2 below the results of Test S-nu (the prefix is checked before and after)."""
import hashlib
import pathlib

SR = pathlib.Path(__file__).resolve().parents[2]
P = SR / 'RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED = 'f62556eb38337cd220961196f4e5cb43f360b2a00202ada664928866a74666c1'
data = P.read_bytes()
assert hashlib.sha256(data[:data.index(MARKER) + len(MARKER)]).hexdigest() == EXPECTED
assert b'### Correction (14 October 2026)' not in data
text = """
### Correction (14 October 2026): Observation 2 overstated

- Observation 2 ("the passes at or above sigma_hi have their producing state at z = 3") holds for the 17 grid-cell
  carriers only: their largest non-tail state sits at z = M/T_c = 3.000 (the tail boundary), where Test BAU-L's search
  polishes. The 25 strict fixed points at or above sigma_hi have their producing state inside the boundary at their
  own link W_R mass: z = 2.06-2.98, 21 of them below 2.9 (the producing mass barely moves while T_c = M*/13 rises).
- Since the tail threshold enters the frozen evaluator only through the tail set (static audit: bau_common lines 1564
  and 1623), a carrier whose tail set does not change under a lower threshold keeps its strictness and its sigma. So
  the OVERLAP already survives a threshold of 2.9 (21 fixed points, sigma 2.24-52.7) and of 3/1.4 = 2.14, the H1 band
  edge (7 fixed points, sigma 6.97-19.5), with no new evaluation. Only Test BAU-E's thresholds 2 and 1 remain open:
  there every carrier's producer becomes a tail state.
- Source: the tail-boundary scoping of 14 Oct (SR/notes/test_s_nu_tail_2026-10-14/: SCOPING.txt, build_report.txt,
  builder_scratch/carriers_z.py and its output), arithmetic on this run's published spectra; no evaluation under a
  varied tail rule. The verdict and every label above are unchanged.
"""
text.encode('ascii')
P.write_bytes(data + text.encode('ascii'))
d2 = P.read_bytes()
assert hashlib.sha256(d2[:d2.index(MARKER) + len(MARKER)]).hexdigest() == EXPECTED
print('appended %d bytes; prefix intact' % len(text))
