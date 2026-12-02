_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import pathlib
here = pathlib.Path(__file__).resolve().parent
t = (here / 'build_report_sec9.txt').read_text(encoding='ascii')
RUNS = """Dry runs on the final code (NOTES/dry/; same scripts as the final hashes below):
- baul_controls_run4_output.txt (1192 s, with other sessions loading the CPU): ALL PASS.
  C0 PASS [DRY: the marker of the SR RESULTS file, still draft v2 with the author's header, is unique]; the ten typed
  constants to <= 4.1e-16; 256 scan seeds, disjoint (with the +7 offsets); control seeds disjoint.
  C1 (a) 7.4e-15, the opposite sign misses by >= 0.42; (b) 2.6e-14, + sign >= 0.016, conjugated form 2.6e-14 (real) and
  >= 0.006 (complex); (c) 1.4e-13, 3.8e-16, tadpole 3.4e-15 and rho > 0 at 400/400. C1 (d) (i) max dev 0; (ii) Clifford
  relations 0, P_total^2 = -1 (residual 0), [P_total, Gamma] 0, spacetime factor (g1 g2 g3) Gb = i g0, fibre-only lift
  squared +1, both real structures J^2 = +1 commuting with Gamma and P_total; (iii) the sign rule reproduces the light
  masses to 6.4e-14, 4.0e-15, 2.9e-15, 2.3e-14 for (P^2 on fermions, P^2 on X) = (-1,+1), (-1,-1), (+1,+1), (+1,-1),
  and the opposite sign misses by >= 0.070, 0.070, 0.079, 0.088.
  C2 (a) 0; (b) 12 vs 36 (H1) and 4 vs 12 (H2) configurations, R edges identical; (c) the audit, vt_chart( and _vt_mp(
  included, exactly the expected lines; (d) sanity run PASS.
  C3 (a) max |vt| 2.5194687065e-10 GeV against vt_ceil 2.5194687320e-10, y_t^PS at vt_ceil = sqrt(4 pi) to 5e-15;
  (b) 2000/2000 and 40/40; (c) 732 L-II+ chart points, 0 failures, 0 above the edge, 1997 points with
  w sigma_1^2/4 < vt_ceil; (d) 5.8e-13; (e) PASS; (f) 2000/2000, 0 above vt_ceil, mpmath 1.6e-13; (g) L-II-U: 1107 of
  2000 points with a chart value, all 8 branches at each, 0 above the edge, 0 TUNED, edge reached to 1.0e-8, mpmath
  3.1e-15, mpmath reconstruction untuned at 40/40; (h) L-II-Y: max |vt| 2.0231154868e-10 against 2.0231155069e-10,
  largest y_t^PS 0.99999998.
  C4 55 recorded run-1 points, deviation 0, no field mismatch. C5 (a) sixteen tiny jobs (48-613 s each, 843 s wall),
  none failed, every per-job check true, F-L synthetic rows without any recorded value, worker state restored; C5 (b)
  17 of 17 cases.
- baul_run_run4_output.txt (1229 s: tables 575 s under load, sixteen jobs 652 s wall, card F-L ~1 s): the control gate
  read the dry controls JSON of run 4; no job failed; every job scanned its classes with the rule-4 seeds and stayed
  within its chart ceiling; the labels, the unions, the doublet-content label, the bests and the verdict line assemble
  (the verdict line is identical to C5 (a)'s, as the code is deterministic); JSON 2.8 MB with the sixteen job keys; card
  F-L synthetic (7 rows, 1 evaluated, no recorded value written).
  Synthetic labels (NOT T0 results; printed only to show the plumbing): the main L-II scan is FINE-TUNED-ONLY but
  L-II-U is PASS, so the L-II union is PASS in both histories (strict passes at sin^2 0.16-0.19, y_t^PS ~0.50) and the
  doublet-content label reads "PASS under X-parity P"; L-II+ THEORY-LIMITED (H1 near-miss, H2 configuration); V4-L PASS
  (its H2 strict passes include the ceiling, sin^2 0.9832525 and y_t^PS 3.545; no CEILING flag, as its H1 passes are
  interior); V3-L, V-capG, V6-L and L-II-Y FINE-TUNED-ONLY (PASS under RV-TUNE100).
  Observation (disclosed in draft v3 sec. 0.3): L-II-U's accepted points reach its edge (max Delta 9.99999995; 8 and 14
  accepted points above 9.99 in H1 and H2), and its strict passes have Delta up to it. The polish goes to the untuned
  edge as it goes to vt_ceil; the TUNED boundary now plays the part the tail boundary played in Test BAU's run 1. The
  Delta range of the strict passes is already in the report; the author may want a count of strict passes near the
  edge (not added)."""
HASHES = """baul_common.py 667ed9307b17736463fa6424d994a089eaf37b0814d822ed4b108f8913d30749;
  baul_controls.py 03b2e0d6fa7608bbeb585cd344dd31ac46efd512fed33fba3465b7a84a9d40eb;
  baul_run.py ebeb42330ff9f7a4ad691e0d8fc51ca38d8076dd2832e666eff8fb65a65c5257
  (the dry runs 4 ran exactly these; the freeze changes baul_common.py's EXPECTED_L_SHA line and nothing else);
  protocol_draft_v3.txt 04a51b8c7ebc4ee798fe0606a3c225a4a6b33d9be05021ef9523d3711e72f977 (written after the dry runs;
  the dry-run C0 reads the marker of the SR RESULTS file, not the draft). SR/RESULTS_2026-09-30_testBAU-L_doublet_
  leptogenesis.md is unchanged (b916c9b4050f1b81dda49c7f774cc2965aa4dcfdad8d60435faddac1b1af592b)."""
assert '@@RUNS@@' in t and '@@HASHES@@' in t
t = t.replace('@@RUNS@@', RUNS).replace('@@HASHES@@', HASHES)
assert '@@' not in t
t.encode('ascii')
p = pathlib.Path(str(_REPO / "code/studies/test_bau_l_2026-09-30/build_report.txt"))
old = p.read_bytes()
assert old.endswith(b'\n') and b'\r' not in old
p.write_bytes(old + t.encode('ascii'))
(here / 'build_report_sec9_final.txt').write_text(t, encoding='ascii')
print('appended', len(t), 'chars;', len(old), '->', len(old) + len(t))
