"""Protocol draft v2 of Test S-nu-T: the builder's draft v1 with the author's decisions applied (by the orchestrator, on the
author's instruction "Full run (Recommended)", 14 Oct) and the priors written.  protocol_draft_v1.txt ->
protocol_draft_v2.txt.  Every anchor must occur exactly once."""
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
src = (HERE / 'protocol_draft_v1.txt').read_bytes().decode('ascii')
assert '\r' not in src
R = []

R.append(("""# Test S-nu-T: does Test S-nu's OVERLAP survive a stricter tail rule? -- protocol draft v1 (14 October 2026)

*Draft v1, written by the builder from the scoping note NOTES/SCOPING.txt, after Test S-nu
(SR/RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md, frozen e49ee447..., run 1 13 Oct: OVERLAP, P_U SUPERSELECTED;
its "Observations" item 2). NOT REFEREED, NOT FROZEN. The builder's proposed decisions are marked [AUTHOR DECISION Dn];
NOTES/build_report.txt lists them with their alternatives and costs; the priors (sec. 5) are left to the author. At the
freeze this text is copied to SR/RESULTS_2026-10-14_testS-nu-T_tail_rule.md (proposed name) and frozen at the prefix
sha256 recorded below the marker and in tst_common.EXPECTED_SHA. Everything above the marker line at the end is frozen at
the freeze; results are appended below it, verdict first, deviations recorded there. SR = spectral_route_2026-09/,
NOTES = SR/notes/test_s_nu_tail_2026-10-14/.*""",
"""# Test S-nu-T: does Test S-nu's OVERLAP survive a stricter tail rule? -- protocol (14 October 2026)

*Written by the builder from the scoping note NOTES/SCOPING.txt, after Test S-nu
(SR/RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md, frozen e49ee447..., run 1 13 Oct: OVERLAP, P_U SUPERSELECTED;
its "Observations" item 2 and the correction of 14 Oct below its results); the builder's draft is
NOTES/protocol_draft_v1.txt. Decisions are marked [decision Dn]; NOTES/build_report.txt lists them with their
alternatives and costs. The orchestrator applied them on the author's instruction ("Full run"): the builder's proposals
throughout, with the recorded threshold z_tail = 1 in stage B as well as stage A (D2); the priors (sec. 5) are the
orchestrator's. STATUS_LINE At the freeze this text is copied to SR/RESULTS_2026-10-14_testS-nu-T_tail_rule.md and
frozen at the prefix sha256 recorded below the marker and in tst_common.EXPECTED_SHA. Everything above the marker line at
the end is frozen at the freeze; results are appended below it, verdict first, deviations recorded there.
SR = spectral_route_2026-09/, NOTES = SR/notes/test_s_nu_tail_2026-10-14/.*"""))

R.append(("""- **Not computed before the freeze:** any evaluation of a T0 spectrum at a tail threshold other than 3 or at moved
  starting temperatures; any T0 search with a varied tail rule.""",
"""- **The orchestrator** (who applied the decisions and wrote the priors) wrote Test S-nu's results, including its
  Observation 2, and on 14 Oct appended the correction below them from the builder's sec. 1.4 (arithmetic on published
  spectra). It read the scoping note, this draft, the build report, the builder's carriers_z output and the
  development logs' verdict lines; it saw no evaluation of a T0 spectrum under a varied tail rule or temperature.
- **Not computed before the freeze:** any evaluation of a T0 spectrum at a tail threshold other than 3 or at moved
  starting temperatures; any T0 search with a varied tail rule."""))

i0 = src.index("[author] To be written by the author before the freeze (the builder's expectation is in sec. 0.2). Suggested rows:")
i1 = src.index("## 6. What the outcomes mean")
R.append((src[i0:i1],
"""Written by the orchestrator on the author's instruction, after reading sec. 1.4 and the disclosures (sec. 0.2), before
the freeze.

| outcome | prior |
|---|---|
| R0 PASS and reproduction PASS | 96 % |
| head EDGE-ROBUST / EDGE-DEPENDENT / INCONCLUSIVE / INCOMPLETE or INVALID | 68 % / 16 % / 7 % / 9 % |
| z_tail = 1 (recorded) OVERLAP or FULL | 45 % |
| some carrier strict at z_tail = 2 | 15 % |
| TEMPERATURE-ROBUST | 70 % |
| X-parity P o Z2^L label OVERLAP at z_tail = 2 | 15 % |

(Reasoning, not computed: at z_tail = 2 the polish moves the producer to two thirds of its z = 3 mass, and the CP
asymmetry falls roughly in proportion; the cell carriers' R_lo of 5-23 and the interior fixed points' 4.3-5.6 leave room.
The carriers themselves mostly lose their producer to the tail.)

"""))

out = src
for old, new in R:
    n = out.count(old)
    assert n == 1, (n, old[:120])
    out = out.replace(old, new)
n_ad = out.count('[AUTHOR DECISION ')
out = out.replace('[AUTHOR DECISION ', '[decision ')
assert 'AUTHOR DECISION' not in out and '[author]' not in out
out = out.replace('STATUS_LINE', 'NOT FROZEN.')
assert out.count('NOT FROZEN.') == 1
assert out.count('(Results follow below; nothing above this line was edited after the run.)') == 1
out.encode('ascii')
(HERE / 'protocol_draft_v2.txt').write_bytes(out.encode('ascii'))
print('anchors applied: %d ; [AUTHOR DECISION -> [decision: %d ; lines %d' % (len(R), n_ad, out.count('\n')))
