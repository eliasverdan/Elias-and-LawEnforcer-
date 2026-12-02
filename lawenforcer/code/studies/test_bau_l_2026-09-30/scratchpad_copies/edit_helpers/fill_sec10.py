_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib
here = pathlib.Path(__file__).resolve().parent
t = (here / 'build_report_sec10.txt').read_text(encoding='ascii')
RUNS = """Dry runs on the final code (NOTES/dry/; the scripts of the final hashes below):
- baul_controls_run5_output.txt (746 s): ALL PASS. C0 PASS [DRY: the SR RESULTS file's marker unique]: the fifteen typed
  constants to <= 4.1e-16 (the five new ones exactly), 256 scan seeds disjoint, control seeds (with + 15) disjoint;
  C1 (a)-(c) as in run 4; C1 (d) (i) 0; (ii) as in run 4, and i P_total anticommutes with both real structures
  ([(1, True, True, True), (1, True, True, True)]); (iii) 6.4e-14, 4.0e-15, 2.9e-15, 2.3e-14, opposite sign >= 0.070;
  C2, C3 (a)-(h) and C4 as in run 4 (C4: 55 recorded points, deviation 0); C5 (a) sixteen tiny jobs (413 s wall), none
  failed, every per-job check true, F-L synthetic rows without recorded values, state restored; C5 (b) 24 of 24.
- baul_run_run5_output.txt (709 s: tables 278 s, sixteen jobs 430 s wall): the gate read the dry controls JSON of run 5;
  no job failed; the own, union and pooled labels, the doublet-content label with its flags, the R_pass bests and the
  verdict line (new format) assemble; JSON 2.9 MB with the sixteen job keys; verdict keys 'L-II', 'L-II+', 'V3-L',
  'V4-L', 'V-capG', 'V6-L', 'L-II-U', 'L-II-Y', 'L-II union', 'V3-L pooled', 'V-capG pooled', 'V6-L pooled', 'doublet
  content', 'bests'; card F-L synthetic (7 rows, 1 evaluated), no recorded value written.
  Synthetic labels (NOT T0 results): the union is PASS in both histories through L-II-U (strict records carry
  card 'L-II-U'); L-II-Y's own label FINE-TUNED-ONLY; every pooled label PASS (their own labels FINE-TUNED-ONLY, as
  in run 4); L-II+ THEORY-LIMITED; doublet content "PASS under X-parity P" with no flag; union strict Delta
  [3.71369701, 9.99999995] (1 of 2 with Delta <= 5) in H1 and [9.99999995, 9.99999995] (0 of 3) in H2, so TUNE-EDGE
  is not set (H1 has an interior pass) although H2 sits at the edge; best R_pass H1 13.6, H2 2.97."""
HASHES = """baul_common.py 2f23336930af20f467723f89c56a9949952b368e63617843019d86211bef4c38;
  baul_controls.py ed9615441548b610cf60a7e095c6f8ad30ebd73d41d1b52ccccbad0c171f2748;
  baul_run.py 506ed950ab17985bfbb6df55888493cb8c97bd2cc1803d9657cf9e94a9142e46
  (the dry runs 5 ran exactly these; the freeze changes baul_common.py's EXPECTED_L_SHA line and nothing else);
  protocol_draft_v4.txt 8c890eb5728ece8a96795b3a1c10a6011e2fb6622a3c30ab9f7fc543aa84385a (its last edit, the budget line,
  came after the dry runs; the dry-run C0 reads the SR RESULTS file's marker). The SR RESULTS file is unchanged
  (04a51b8c7ebc4ee798fe0606a3c225a4a6b33d9be05021ef9523d3711e72f977 = draft v3); at the freeze it must be replaced by
  the final draft's text."""
assert '@@RUNS@@' in t and '@@HASHES@@' in t
t = t.replace('@@RUNS@@', RUNS).replace('@@HASHES@@', HASHES)
old_note = """- On the synthetic texture (dry run 5, not T0) every pooled label equals the union's: the pooling changes labels only
  through the union, as intended."""
new_note = """- On the synthetic texture (dry run 5, not T0) every pooled label equals the union's (PASS), while the cards' own
  labels are FINE-TUNED-ONLY: the pooling removes the sub-scan asymmetry, as intended."""
assert t.count(old_note) == 1
t = t.replace(old_note, new_note)
assert '@@' not in t
t.encode('ascii')
p = pathlib.Path(str(_REPO / "code/studies/test_bau_l_2026-09-30/build_report.txt"))
old = p.read_bytes()
assert old.endswith(b'\n') and b'\r' not in old
p.write_bytes(old + t.encode('ascii'))
print('appended', len(t), len(old), '->', len(old) + len(t))
